//! One target, many tools.
//!
//! Applying `n` tools one after another rebuilds the growing target `n`
//! times. Tools that are certified clear of each other can instead be laid
//! side by side as one operand with several lumps and applied in one pass.
//! Subtraction and union do not depend on the order of the tools, so any
//! partition of the tools into batches of pairwise clear ones gives the
//! same solid; [`batches`] colours the "not certified clear" relation
//! greedily in tool order.
//!
//! Two solids are certified clear when their exact extents along some
//! direction leave a gap well beyond the guard band. Extents are those of
//! the edges (a linear function over a plane, cylinder or cone face takes
//! its extremes on the boundary) and of whole spheres and tori. The
//! directions tried are the model axes, the axes of the solids' own
//! surfaces, and the line between the centres with its projections across
//! those axes (which separates parallel cylinders exactly when they are
//! disjoint). A pair no direction separates only ends up in different
//! batches.
//!
//! When a batch is refused the tools are applied one at a time in the given
//! order, and that outcome stands: the result exists whenever the sequence
//! has one, and a refusal names the tool the sequence stops at.

use super::cull::{Bx, Tree};
use super::model::{box_union, boxes_overlap};
use super::validate::validate;
use super::{BoolOp, BooleanError, Operand, boolean};
use crate::brep::{Brep, CurveIx, EdgeIx, EdgeSpan, FaceIx, SurfaceIx, VertexIx};
use crate::geom::{Fr, Surface};
use crate::geom_track::{Path, Track};
use crate::numeric::EPS_OFF;
use kgeom::vec::Vec3;

/// Refusal of an operation with many tools.
#[derive(Debug, Clone, PartialEq)]
pub struct ManyError {
    /// The tool at which applying the tools in order stops; `None` when the
    /// target itself is invalid.
    pub tool: Option<usize>,
    /// Why. [`Operand::A`] is the target with the earlier tools applied,
    /// [`Operand::B`] the tool.
    pub error: BooleanError,
}

impl core::fmt::Display for ManyError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self.tool {
            Some(i) => write!(f, "tool {i}: {}", self.error),
            None => write!(f, "target: {}", self.error),
        }
    }
}

impl std::error::Error for ManyError {}

/// Remove every tool from the target: `target ∖ (t₀ ∪ t₁ ∪ …)`.
///
/// Tools may overlap and touch each other. Tools certified clear of each
/// other are applied together, so many separate holes cost one pass over
/// the target instead of one each.
pub fn subtract_all(target: &Brep, tools: &[Brep]) -> Result<Brep, ManyError> {
    apply_all(target, tools, BoolOp::Subtract)
}

/// Unite every tool with the target: `target ∪ t₀ ∪ t₁ ∪ …`, batched like
/// [`subtract_all`].
pub fn unite_all(target: &Brep, tools: &[Brep]) -> Result<Brep, ManyError> {
    apply_all(target, tools, BoolOp::Unite)
}

fn apply_all(target: &Brep, tools: &[Brep], op: BoolOp) -> Result<Brep, ManyError> {
    let invalid = |b: &Brep, tool: Option<usize>, operand: Operand| {
        validate(b).map_err(|(reason, index)| ManyError {
            tool,
            error: BooleanError::InvalidOperand {
                operand,
                reason,
                index,
            },
        })
    };
    invalid(target, None, Operand::A)?;
    for (i, t) in tools.iter().enumerate() {
        invalid(t, Some(i), Operand::B)?;
    }
    let batches = batches(tools);
    if batches.len() < tools.len() {
        let mut out = target.clone();
        let done =
            batches.iter().all(
                |batch| match boolean(&out, &side_by_side(tools, batch), op) {
                    Ok(next) => {
                        out = next;
                        true
                    }
                    Err(_) => false,
                },
            );
        if done {
            return Ok(out);
        }
    }
    let mut out = target.clone();
    for (i, t) in tools.iter().enumerate() {
        out = boolean(&out, t, op).map_err(|error| ManyError {
            tool: Some(i),
            error,
        })?;
    }
    Ok(out)
}

/// Solids laid side by side in one form (they must not meet).
fn side_by_side(tools: &[Brep], batch: &[usize]) -> Brep {
    let mut out = Brep::default();
    for &i in batch {
        let t = &tools[i];
        let (c, s) = (out.curves.len(), out.surfaces.len());
        let (v, e, f) = (out.vertices.len(), out.edges.len(), out.faces.len());
        out.curves.extend(t.curves.iter().copied());
        out.surfaces.extend(t.surfaces.iter().copied());
        out.vertices.extend(t.vertices.iter().cloned());
        out.edges.extend(t.edges.iter().cloned().map(|mut x| {
            x.curve = CurveIx(x.curve.0 + c);
            if let EdgeSpan::Bounded { vertices, .. } = &mut x.span {
                *vertices = vertices.map(|y| VertexIx(y.0 + v));
            }
            x
        }));
        out.faces.extend(t.faces.iter().cloned().map(|mut x| {
            x.surface = SurfaceIx(x.surface.0 + s);
            for u in x.loops.iter_mut().flat_map(|l| &mut l.uses) {
                u.edge = EdgeIx(u.edge.0 + e);
            }
            x
        }));
        out.solids.extend(t.solids.iter().cloned().map(|mut x| {
            let shells = core::iter::once(&mut x.outer).chain(&mut x.cavities);
            for g in shells.flat_map(|h| &mut h.faces) {
                *g = FaceIx(g.0 + f);
            }
            x
        }));
    }
    out
}

/// Gap that certifies two solids clear of each other.
const CLEAR: f64 = 4.0 * EPS_OFF;
/// Surface frames per solid whose axes are tried as separating directions.
const FRAMES: usize = 6;

/// What bounds a solid, for exact extents.
struct Hull {
    curves: Vec<(Track, f64, f64, bool)>,
    closed: Vec<Surface>,
    frames: Vec<Fr>,
    bbox: Bx,
}

impl Hull {
    fn of(b: &Brep) -> Option<Hull> {
        let ext = super::supports::extent(&[b]);
        let mut curves = Vec::with_capacity(b.edges.len());
        for e in &b.edges {
            let c = Track::of(b.curves.get(e.curve.0)?, &ext)?;
            curves.push(match e.span {
                EdgeSpan::Ring => {
                    let (t0, t1) = c.window(&ext);
                    (c, t0, t1, true)
                }
                EdgeSpan::Bounded { range, .. } => (c, range.0, range.1, false),
            });
        }
        let surfs: Vec<Surface> = b.surfaces.iter().map(Surface::of).collect::<Option<_>>()?;
        let frames = surfs.iter().take(FRAMES).map(|s| *s.frame()).collect();
        let closed: Vec<Surface> = surfs.into_iter().filter(Surface::is_closed).collect();
        let mut h = Hull {
            curves,
            closed,
            frames,
            bbox: Default::default(),
        };
        h.bbox = h.extent(None)?;
        Some(h)
    }

    /// Exact box in the coordinates of `g` (model coordinates for `None`);
    /// `None` for an empty solid.
    fn extent(&self, g: Option<&Fr>) -> Option<Bx> {
        let edges = self.curves.iter().map(|(c, t0, t1, ring)| match g {
            Some(g) => c.bounds_in(g, *t0, *t1, *ring),
            None => c.bounds(*t0, *t1, *ring),
        });
        let whole = self.closed.iter().filter_map(|s| match g {
            Some(g) => s.closed_in_frame(g)?.closed_box(),
            None => s.closed_box(),
        });
        edges.chain(whole).reduce(box_union)
    }
}

/// Any right-handed frame with the given `z`.
fn frame_along(d: Vec3) -> Option<Fr> {
    let z = d.normalized()?;
    let hint = if z.x.abs() < 0.7 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let x = hint.cross(z).normalized()?;
    Some(Fr {
        o: Vec3::new(0.0, 0.0, 0.0),
        x,
        y: z.cross(x),
        z,
    })
}

/// Whether some direction certifies a gap of [`CLEAR`] between two solids.
fn clear(a: &Hull, b: &Hull) -> bool {
    let apart = |g: Option<&Fr>| match (a.extent(g), b.extent(g)) {
        (Some(x), Some(y)) => !boxes_overlap(x, y, 0.5 * CLEAR),
        _ => false,
    };
    if !boxes_overlap(a.bbox, b.bbox, 0.5 * CLEAR) {
        return true;
    }
    let between = (b.bbox.0 + b.bbox.1 - a.bbox.0 - a.bbox.1) * 0.5;
    let frames = || a.frames.iter().chain(&b.frames);
    frame_along(between).is_some_and(|f| apart(Some(&f)))
        || frames()
            .any(|f| frame_along(between - f.z * between.dot(f.z)).is_some_and(|g| apart(Some(&g))))
        || frames().any(|f| apart(Some(f)))
}

/// Partition the tools into batches of pairwise clear ones: each tool joins
/// the first batch holding no tool it is not certified clear of.
fn batches(tools: &[Brep]) -> Vec<Vec<usize>> {
    let hulls: Vec<Option<Hull>> = tools.iter().map(Hull::of).collect();
    let boxes = hulls
        .iter()
        .enumerate()
        .filter_map(|(i, h)| Some((i, h.as_ref()?.bbox)));
    let tree = Tree::new(boxes.collect());
    let mut out: Vec<Vec<usize>> = Vec::new();
    let mut batch_of: Vec<usize> = Vec::new();
    for (i, h) in hulls.iter().enumerate() {
        // An empty tool meets nothing.
        let mut taken = Vec::new();
        if h.is_none() && !tools[i].faces.is_empty() {
            // Nothing is known about it: a batch of its own.
            taken.extend(0..out.len());
        }
        if let Some(h) = h {
            for j in tree.query(|b| boxes_overlap(*b, h.bbox, CLEAR)) {
                if j < i && hulls[j].as_ref().is_some_and(|k| !clear(k, h)) {
                    taken.push(batch_of[j]);
                }
            }
        }
        let k = (0..).find(|k| !taken.contains(k)).unwrap_or(out.len());
        if k == out.len() {
            out.push(Vec::new());
        }
        out[k].push(i);
        batch_of.push(k);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::boolean::tests::fixtures::*;
    use kgeom::frame::Frame;

    const PI: f64 = core::f64::consts::PI;

    fn frames() -> [Frame; 2] {
        [
            world_at(v3(0.0, 0.0, 0.0)),
            frame(v3(1.3, -0.7, 2.1), v3(0.31, -0.52, 0.77), v3(0.9, 0.3, 0.1)),
        ]
    }

    fn sequence(target: &Brep, tools: &[Brep], op: BoolOp) -> Brep {
        tools
            .iter()
            .fold(target.clone(), |a, t| boolean(&a, t, op).expect("sequence"))
    }

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-10 * b.abs().max(1.0)
    }

    /// Batches against the sequence and closed forms, in both frames:
    /// separate holes (one batch), overlapping bores (several batches), a
    /// row of touching blocks, ribs crossing a plate.
    #[test]
    fn many_tools_equal_the_sequence_and_the_closed_forms() {
        for f in frames() {
            let at = |x: f64, y: f64, z: f64| f.with_origin(f.point_at(x, y, z));
            let n = 12;
            let plate = block_in(&at(0.0, 0.0, 0.0), f64::from(n), 2.0, 1.0);
            let holes: Vec<Brep> = (0..n)
                .map(|i| cyl_in(&at(f64::from(i) + 0.5, 1.0, -0.5), 0.3, 2.0))
                .collect();
            // Bores overlapping their neighbours: the union of discs of
            // radius r in a row at spacing 1.
            let r = 0.6_f64;
            let bores: Vec<Brep> = (0..n - 2)
                .map(|i| cyl_in(&at(f64::from(i) + 1.5, 1.0, -0.5), r, 2.0))
                .collect();
            let half = kcore::math::atan2((r * r - 0.25).sqrt(), 0.5);
            let lens = 2.0 * r * r * half - (r * r - 0.25).sqrt();
            let slot = f64::from(n - 2) * PI * r * r - f64::from(n - 3) * lens;
            let row: Vec<Brep> = (1..n)
                .map(|i| block_in(&at(f64::from(i), 0.0, 0.0), 1.0, 1.0, 1.0))
                .collect();
            let ribs: Vec<Brep> = (0..n)
                .map(|i| block_in(&at(f64::from(i) + 0.25, 0.5, 0.5), 0.5, 1.0, 1.0))
                .collect();
            let unit = block_in(&at(0.0, 0.0, 0.0), 1.0, 1.0, 1.0);
            let volume = 2.0 * f64::from(n);
            let cases = [
                (
                    "holes",
                    &plate,
                    &holes,
                    BoolOp::Subtract,
                    volume - 12.0 * PI * 0.09,
                    6 + 12,
                    1,
                ),
                (
                    "bores",
                    &plate,
                    &bores,
                    BoolOp::Subtract,
                    volume - slot,
                    // Two arcs per inner bore, one at each end.
                    6 + 18,
                    2,
                ),
                ("row", &unit, &row, BoolOp::Unite, 12.0, 6, 2),
                (
                    "ribs",
                    &plate,
                    &ribs,
                    BoolOp::Unite,
                    volume + 3.0,
                    6 + 60,
                    1,
                ),
            ];
            for (name, target, tools, op, expected, faces, passes) in cases {
                assert_eq!(batches(tools).len(), passes, "{name}");
                let all = apply_all(target, tools, op).expect(name);
                let one = sequence(target, tools, op);
                assert!(
                    close(vol(&all), expected),
                    "{name}: {} {expected}",
                    vol(&all)
                );
                assert!(close(vol(&one), expected), "{name}");
                assert!(close(area(&all), area(&one)), "{name}");
                assert_eq!(all.faces.len(), faces, "{name}");
                assert_eq!(one.faces.len(), faces, "{name}");
                assert_eq!(all.edges.len(), one.edges.len(), "{name}");
                assert_eq!(all.solids.len(), one.solids.len(), "{name}");
                crate::check::check_brep(&all, kcore::tolerance::Tolerances::default())
                    .expect(name);
            }
        }
    }

    /// Each curved class against its own copies at a gap and overlapping.
    #[test]
    fn clearance_is_certified_from_exact_extents() {
        for f in frames() {
            let at = |x: f64, y: f64, z: f64| f.with_origin(f.point_at(x, y, z));
            let make: [&dyn Fn(Frame) -> Brep; 5] = [
                &|g| cyl_in(&g, 1.0, 3.0),
                &|g| crate::build::sphere(&g, 1.0).unwrap(),
                &|g| crate::build::cone(&g, 1.0, 0.5, 2.0).unwrap(),
                &|g| crate::build::torus(&g, 0.8, 0.2).unwrap(),
                &|g| block_in(&g, 1.2, 1.2, 3.0),
            ];
            let (s, c) = kcore::math::sincos(0.7);
            for m in make {
                for (gap, expected) in [(2.0 + 1e-5, true), (1.1, false)] {
                    let two = [m(at(0.0, 0.0, 0.0)), m(at(gap * c, gap * s, 0.0))];
                    let two = two.map(|b| Hull::of(&b).unwrap());
                    assert_eq!(clear(&two[0], &two[1]), expected);
                    assert_eq!(clear(&two[1], &two[0]), expected);
                }
            }
        }
    }

    #[test]
    fn refusals_name_the_tool_and_empty_lists_change_nothing() {
        let plate = bx(0.0, 0.0, 0.0, 8.0, 4.0, 1.0);
        assert_eq!(subtract_all(&plate, &[]).unwrap(), plate);
        let hole = |x: f64| cyl(x, 2.0, -1.0, 0.5, 3.0);
        // The second tool crosses the first hole's place with an oblique
        // cylinder of another radius: an intersection curve.
        let skew = cyl_in(
            &frame(v3(2.0, 2.0, -1.0), v3(0.3, 0.0, 1.0), v3(1.0, 0.0, 0.0)),
            0.3,
            3.5,
        );
        let all = subtract_all(&plate, &[hole(2.0), skew.clone(), hole(6.0)]).unwrap();
        let one = [hole(2.0), skew, hole(6.0)]
            .iter()
            .fold(plate.clone(), |s, t| {
                boolean(&s, t, BoolOp::Subtract).unwrap()
            });
        assert!((vol(&all) - vol(&one)).abs() < 1e-9);
        // A torus across the hole has no certified intersection with it.
        let ring = crate::build::torus(
            &frame(v3(2.4, 2.0, 0.5), v3(0.0, 0.0, 1.0), v3(1.0, 0.0, 0.0)),
            0.4,
            0.2,
        )
        .unwrap();
        let e = subtract_all(&plate, &[hole(2.0), ring, hole(6.0)]).unwrap_err();
        assert_eq!(e.tool, Some(1));
        assert!(matches!(
            e.error,
            BooleanError::NonRepresentableIntersection { .. }
        ));
        let mut bad = hole(4.0);
        bad.faces.pop();
        let e = unite_all(&plate, &[hole(2.0), bad.clone()]).unwrap_err();
        assert_eq!(e.tool, Some(1));
        assert!(matches!(
            e.error,
            BooleanError::InvalidOperand {
                operand: Operand::B,
                ..
            }
        ));
        assert_eq!(subtract_all(&bad, &[hole(2.0)]).unwrap_err().tool, None);
    }
}
