//! Test-only oracles and builders, independent of the reader and writer:
//!
//! * [`check_conventions`] verifies the `kmodel::brep` conventions;
//! * [`measure`] integrates volume (divergence theorem, `V = ⅓∮ p·n dA`) and
//!   area of plane/cylinder faces bounded by line/arc edges exactly, using
//!   Green's theorem on each face. Its sign proves the orientation mapping.

use kcore::math;
use kgeom::curve::{Circle, Curve, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Cylinder, Plane};
use kgeom::vec::{Point3, Vec3};
use kmodel::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, BrepVertex,
    CurveIx, EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};
use ktopo::entity::Sense;

const TAU: f64 = core::f64::consts::TAU;

/// Volume and surface area.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Measure {
    pub volume: f64,
    pub area: f64,
}

fn curve_point(c: &BrepCurve, t: f64) -> Point3 {
    match c {
        BrepCurve::Line(l) => l.eval(t),
        BrepCurve::Circle(k) => k.eval(t),
        _ => panic!("unsupported carrier"),
    }
}

/// Parameter window of a use in traversal order.
fn use_window(e: &BrepEdge, u: EdgeUse) -> (f64, f64) {
    let (t0, t1) = match e.span {
        EdgeSpan::Bounded { range, .. } => range,
        EdgeSpan::Ring => (0.0, TAU),
    };
    match u.sense {
        Sense::Forward => (t0, t1),
        Sense::Reversed => (t1, t0),
    }
}

fn plane_face(b: &Brep, f: &BrepFace, plane: &Plane) -> Measure {
    let fr = plane.frame();
    let n = match f.sense {
        Sense::Forward => fr.z(),
        Sense::Reversed => -fr.z(),
    };
    let mut area_vector = Vec3::new(0.0, 0.0, 0.0);
    for l in &f.loops {
        for &u in &l.uses {
            let e = &b.edges[u.edge.0];
            let c = &b.curves[e.curve.0];
            let (ta, tb) = use_window(e, u);
            area_vector += match c {
                BrepCurve::Line(_) => curve_point(c, ta).cross(curve_point(c, tb)) * 0.5,
                BrepCurve::Circle(k) => {
                    let kf = k.frame();
                    let r = k.radius();
                    let rho = |t: f64| {
                        let (s, co) = math::sincos(t);
                        kf.x() * co + kf.y() * s
                    };
                    (kf.origin().cross(rho(tb) - rho(ta)) * r + kf.z() * (r * r * (tb - ta))) * 0.5
                }
                _ => panic!("unsupported carrier"),
            };
        }
    }
    let area = area_vector.dot(n);
    Measure {
        volume: n.dot(fr.origin()) * area / 3.0,
        area,
    }
}

fn cylinder_face(b: &Brep, f: &BrepFace, cyl: &Cylinder) -> Measure {
    let fr = cyl.frame();
    let r = cyl.radius();
    let (ox, oy) = (fr.origin().dot(fr.x()), fr.origin().dot(fr.y()));
    let sigma = match f.sense {
        Sense::Forward => 1.0,
        Sense::Reversed => -1.0,
    };
    let (mut flux, mut area) = (0.0, 0.0);
    for l in &f.loops {
        for &u in &l.uses {
            let e = &b.edges[u.edge.0];
            match &b.curves[e.curve.0] {
                BrepCurve::Line(line) => {
                    assert!(
                        line.dir().cross(fr.z()).norm() < 1e-9,
                        "line on a cylinder must be a ruling"
                    );
                }
                BrepCurve::Circle(k) => {
                    let (ta, tb) = use_window(e, u);
                    let start = fr.to_local(k.eval(ta));
                    let theta = math::atan2(start.y, start.x);
                    let h = start.z;
                    let delta = (tb - ta) * k.frame().z().dot(fr.z()).signum();
                    let (s0, c0) = math::sincos(theta);
                    let (s1, c1) = math::sincos(theta + delta);
                    let integral = r * (r * delta + ox * (s1 - s0) - oy * (c1 - c0));
                    flux += -h * integral;
                    area += sigma * (-h * r * delta);
                }
                _ => panic!("unsupported carrier"),
            }
        }
    }
    Measure {
        volume: flux / 3.0,
        area,
    }
}

/// Signed volume and area of every solid (cavities subtract).
pub fn measure(b: &Brep) -> Measure {
    let mut total = Measure {
        volume: 0.0,
        area: 0.0,
    };
    for s in &b.solids {
        for shell in core::iter::once(&s.outer).chain(&s.cavities) {
            for fx in &shell.faces {
                let f = &b.faces[fx.0];
                let m = match &b.surfaces[f.surface.0] {
                    BrepSurface::Plane(p) => plane_face(b, f, p),
                    BrepSurface::Cylinder(c) => cylinder_face(b, f, c),
                    _ => panic!("unsupported surface"),
                };
                total.volume += m.volume;
                total.area += m.area;
            }
        }
    }
    total
}

fn surface_distance(s: &BrepSurface, p: Point3) -> f64 {
    match s {
        BrepSurface::Plane(pl) => pl.frame().to_local(p).z.abs(),
        BrepSurface::Cylinder(c) => {
            let l = c.frame().to_local(p);
            ((l.x * l.x + l.y * l.y).sqrt() - c.radius()).abs()
        }
        _ => f64::INFINITY,
    }
}

/// Verify the `kmodel::brep` conventions with geometric tolerance `tol`.
pub fn check_conventions(b: &Brep, tol: f64) -> Result<(), String> {
    let mut face_shells = vec![0usize; b.faces.len()];
    let mut edge_solid: Vec<Option<usize>> = vec![None; b.edges.len()];
    for (si, s) in b.solids.iter().enumerate() {
        let mut uses = vec![(0usize, 0usize); b.edges.len()];
        for shell in core::iter::once(&s.outer).chain(&s.cavities) {
            if shell.faces.is_empty() {
                return Err("empty shell".into());
            }
            for fx in &shell.faces {
                let f = b.faces.get(fx.0).ok_or("face index")?;
                face_shells[fx.0] += 1;
                let mut in_face = Vec::new();
                for l in &f.loops {
                    check_loop(b, l, fx.0)?;
                    for u in &l.uses {
                        if in_face.contains(&u.edge) {
                            return Err(format!("edge {} used twice by face {}", u.edge.0, fx.0));
                        }
                        in_face.push(u.edge);
                        match u.sense {
                            Sense::Forward => uses[u.edge.0].0 += 1,
                            Sense::Reversed => uses[u.edge.0].1 += 1,
                        }
                        if *edge_solid[u.edge.0].get_or_insert(si) != si {
                            return Err(format!("edge {} in two solids", u.edge.0));
                        }
                        check_on_surface(b, u.edge, &b.surfaces[f.surface.0], tol)
                            .map_err(|d| format!("edge {} off face {} by {d:e}", u.edge.0, fx.0))?;
                    }
                }
                if f.loops.is_empty() {
                    return Err(format!("face {} has no loop", fx.0));
                }
            }
        }
        for (e, &(fw, rv)) in uses.iter().enumerate() {
            if fw + rv != 0 && (fw, rv) != (1, 1) {
                return Err(format!("edge {e} used ({fw} fwd, {rv} rev)"));
            }
        }
    }
    if let Some(f) = face_shells.iter().position(|&n| n != 1) {
        return Err(format!("face {f} in {} shells", face_shells[f]));
    }
    for (ix, e) in b.edges.iter().enumerate() {
        let c = &b.curves[e.curve.0];
        match e.span {
            EdgeSpan::Bounded { range, vertices } => {
                if range.0 >= range.1 {
                    return Err(format!("edge {ix} range not increasing"));
                }
                if vertices[0] == vertices[1] {
                    return Err(format!("edge {ix} closed bounded edge"));
                }
                if matches!(c, BrepCurve::Circle(_)) && range.1 - range.0 >= TAU {
                    return Err(format!("edge {ix} arc spans a full turn"));
                }
                for (t, v) in [(range.0, vertices[0]), (range.1, vertices[1])] {
                    let d = curve_point(c, t).dist(b.vertices[v.0].point);
                    if d > tol {
                        return Err(format!("edge {ix} vertex {} off by {d:e}", v.0));
                    }
                }
            }
            EdgeSpan::Ring => {
                if !matches!(c, BrepCurve::Circle(_)) {
                    return Err(format!("ring edge {ix} not on a circle"));
                }
            }
        }
    }
    Ok(())
}

fn use_ends(b: &Brep, u: EdgeUse) -> Option<(VertexIx, VertexIx)> {
    match b.edges[u.edge.0].span {
        EdgeSpan::Bounded { vertices, .. } => Some(match u.sense {
            Sense::Forward => (vertices[0], vertices[1]),
            Sense::Reversed => (vertices[1], vertices[0]),
        }),
        EdgeSpan::Ring => None,
    }
}

fn check_loop(b: &Brep, l: &BrepLoop, face: usize) -> Result<(), String> {
    let n = l.uses.len();
    if n == 0 {
        return Err(format!("empty loop in face {face}"));
    }
    for i in 0..n {
        match (use_ends(b, l.uses[i]), use_ends(b, l.uses[(i + 1) % n])) {
            (None, _) | (_, None) if n != 1 => return Err(format!("ring mixed in face {face}")),
            (Some((_, end)), Some((start, _))) if end != start => {
                return Err(format!("loop of face {face} does not chain"));
            }
            _ => {}
        }
    }
    Ok(())
}

fn check_on_surface(b: &Brep, e: EdgeIx, s: &BrepSurface, tol: f64) -> Result<(), f64> {
    let edge = &b.edges[e.0];
    let c = &b.curves[edge.curve.0];
    let (t0, t1) = use_window(
        edge,
        EdgeUse {
            edge: e,
            sense: Sense::Forward,
        },
    );
    for k in 0..=8 {
        let p = curve_point(c, t0 + (t1 - t0) * f64::from(k) / 8.0);
        let d = surface_distance(s, p);
        if d > tol {
            return Err(d);
        }
    }
    Ok(())
}

/// Topology counts `(faces, edges, vertices)`.
pub fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces.len(), b.edges.len(), b.vertices.len())
}

/// Concatenate B-reps into one (tables appended, indices offset).
pub fn concat(parts: &[Brep]) -> Brep {
    let mut out = Brep::default();
    for p in parts {
        let (s0, c0, v0, e0, f0) = (
            out.surfaces.len(),
            out.curves.len(),
            out.vertices.len(),
            out.edges.len(),
            out.faces.len(),
        );
        out.surfaces.extend_from_slice(&p.surfaces);
        out.curves.extend_from_slice(&p.curves);
        out.vertices.extend(p.vertices.iter().cloned());
        out.edges.extend(p.edges.iter().map(|e| BrepEdge {
            curve: CurveIx(e.curve.0 + c0),
            span: match e.span {
                EdgeSpan::Bounded { range, vertices } => EdgeSpan::Bounded {
                    range,
                    vertices: vertices.map(|v| VertexIx(v.0 + v0)),
                },
                EdgeSpan::Ring => EdgeSpan::Ring,
            },
            sources: e.sources.clone(),
        }));
        out.faces.extend(p.faces.iter().map(|f| {
            BrepFace {
                surface: SurfaceIx(f.surface.0 + s0),
                sense: f.sense,
                loops: f
                    .loops
                    .iter()
                    .map(|l| BrepLoop {
                        uses: l
                            .uses
                            .iter()
                            .map(|u| EdgeUse {
                                edge: EdgeIx(u.edge.0 + e0),
                                sense: u.sense,
                            })
                            .collect(),
                    })
                    .collect(),
                sources: f.sources.clone(),
            }
        }));
        let shell = |s: &BrepShell| BrepShell {
            faces: s.faces.iter().map(|f| FaceIx(f.0 + f0)).collect(),
        };
        out.solids.extend(p.solids.iter().map(|s| BrepSolid {
            outer: shell(&s.outer),
            cavities: s.cavities.iter().map(shell).collect(),
        }));
    }
    out
}

fn eu(edge: usize, forward: bool) -> EdgeUse {
    EdgeUse {
        edge: EdgeIx(edge),
        sense: if forward {
            Sense::Forward
        } else {
            Sense::Reversed
        },
    }
}

fn face(surface: usize, forward: bool, loops: Vec<Vec<EdgeUse>>) -> BrepFace {
    BrepFace {
        surface: SurfaceIx(surface),
        sense: if forward {
            Sense::Forward
        } else {
            Sense::Reversed
        },
        loops: loops.into_iter().map(|uses| BrepLoop { uses }).collect(),
        sources: Vec::new(),
    }
}

const BLOCK: [[usize; 4]; 6] = [
    [0, 2, 3, 1],
    [4, 5, 7, 6],
    [0, 1, 5, 4],
    [2, 6, 7, 3],
    [0, 4, 6, 2],
    [1, 3, 7, 5],
];

/// Axis-aligned block `[lo, lo + size]`; with `inward`, every face is
/// flipped (a cavity shell boundary).
pub fn block(lo: Point3, size: Vec3, inward: bool) -> Brep {
    let pts: Vec<Point3> = (0..8)
        .map(|i| {
            lo + Vec3::new(
                size.x * f64::from(i & 1),
                size.y * f64::from((i >> 1) & 1),
                size.z * f64::from((i >> 2) & 1),
            )
        })
        .collect();
    let mut b = Brep {
        vertices: pts
            .iter()
            .map(|&point| BrepVertex {
                point,
                source: None,
            })
            .collect(),
        ..Brep::default()
    };
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for cycle in BLOCK {
        let mut cycle = cycle.to_vec();
        if inward {
            cycle.reverse();
        }
        let (o, q1, q2) = (pts[cycle[0]], pts[cycle[1]], pts[cycle[2]]);
        let frame = Frame::new(o, (q1 - o).cross(q2 - q1), q1 - o).expect("frame");
        b.surfaces.push(BrepSurface::Plane(Plane::new(frame)));
        let mut uses = Vec::new();
        for i in 0..4 {
            let (from, to) = (cycle[i], cycle[(i + 1) % 4]);
            let key = (from.min(to), from.max(to));
            let k = match pairs.iter().position(|&p| p == key) {
                Some(k) => k,
                None => {
                    let (a, c) = (pts[key.0], pts[key.1]);
                    b.curves
                        .push(BrepCurve::Line(Line::new(a, c - a).expect("line")));
                    b.edges.push(BrepEdge {
                        curve: CurveIx(b.curves.len() - 1),
                        span: EdgeSpan::Bounded {
                            range: (0.0, (c - a).dot((c - a).normalized().expect("dir"))),
                            vertices: [VertexIx(key.0), VertexIx(key.1)],
                        },
                        sources: Vec::new(),
                    });
                    pairs.push(key);
                    pairs.len() - 1
                }
            };
            uses.push(eu(k, from < to));
        }
        b.faces.push(face(b.surfaces.len() - 1, true, vec![uses]));
    }
    b.solids = vec![BrepSolid {
        outer: BrepShell {
            faces: (0..6).map(FaceIx).collect(),
        },
        cavities: Vec::new(),
    }];
    b
}

/// Block with a block-shaped cavity (one solid, two shells).
pub fn block_with_cavity() -> Brep {
    let outer = block(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.3, 0.2, 0.1), false);
    let inner = block(
        Point3::new(0.1, 0.05, 0.02),
        Vec3::new(0.1, 0.1, 0.05),
        true,
    );
    let mut both = concat(&[outer, inner]);
    let cavity = both.solids.pop().expect("inner").outer;
    both.solids[0].cavities.push(cavity);
    both
}

/// Tube about `axis` through `origin`: outer radius `ro`, bore `ri`
/// (no bore when `ri` is zero), length `h`. Every circle is a ring edge.
pub fn tube(origin: Point3, axis: Vec3, ro: f64, ri: f64, h: f64) -> Brep {
    let bottom = Frame::from_z(origin, axis).expect("frame");
    let top = bottom.with_origin(origin + bottom.z() * h);
    let ring = |c: usize| BrepEdge {
        curve: CurveIx(c),
        span: EdgeSpan::Ring,
        sources: Vec::new(),
    };
    let mut b = Brep {
        surfaces: vec![
            BrepSurface::Cylinder(Cylinder::new(bottom, ro).expect("cyl")),
            BrepSurface::Plane(Plane::new(bottom)),
            BrepSurface::Plane(Plane::new(top)),
        ],
        curves: vec![
            BrepCurve::Circle(Circle::new(bottom, ro).expect("c")),
            BrepCurve::Circle(Circle::new(top, ro).expect("c")),
        ],
        edges: vec![ring(0), ring(1)],
        ..Brep::default()
    };
    b.faces = vec![
        face(0, true, vec![vec![eu(0, true)], vec![eu(1, false)]]),
        face(1, false, vec![vec![eu(0, false)]]),
        face(2, true, vec![vec![eu(1, true)]]),
    ];
    if ri > 0.0 {
        b.surfaces.push(BrepSurface::Cylinder(
            Cylinder::new(bottom, ri).expect("cyl"),
        ));
        b.curves
            .push(BrepCurve::Circle(Circle::new(bottom, ri).expect("c")));
        b.curves
            .push(BrepCurve::Circle(Circle::new(top, ri).expect("c")));
        b.edges.push(ring(2));
        b.edges.push(ring(3));
        b.faces[1].loops.push(BrepLoop {
            uses: vec![eu(2, true)],
        });
        b.faces[2].loops.push(BrepLoop {
            uses: vec![eu(3, false)],
        });
        b.faces
            .push(face(3, false, vec![vec![eu(2, false)], vec![eu(3, true)]]));
    }
    b.solids = vec![BrepSolid {
        outer: BrepShell {
            faces: (0..b.faces.len()).map(FaceIx).collect(),
        },
        cavities: Vec::new(),
    }];
    b
}

/// One manifest row of `fixtures/occt/manifest.tsv`.
#[derive(Debug, Clone)]
pub struct ManifestRow {
    pub name: String,
    pub solids: usize,
    pub volume: f64,
    pub area: f64,
    pub faces: usize,
    pub edges: usize,
    pub vertices: usize,
    pub seams: usize,
    pub seam_vertices: usize,
}

/// Rows of `manifest.tsv` (planes and cylinders only); [`manifest`] lists
/// them first, then the rows of `curved_manifest.tsv`.
pub const PLANE_CYLINDER_FIXTURES: usize = 13;

/// Both OCCT manifests: `manifest.tsv` rows, then `curved_manifest.tsv` rows.
pub fn manifest() -> Vec<ManifestRow> {
    let mut rows = parse_manifest(include_str!("../../tests/fixtures/occt/manifest.tsv"));
    assert_eq!(rows.len(), PLANE_CYLINDER_FIXTURES);
    rows.extend(parse_manifest(include_str!(
        "../../tests/fixtures/occt/curved_manifest.tsv"
    )));
    rows
}

fn parse_manifest(text: &str) -> Vec<ManifestRow> {
    text.lines()
        .skip(1)
        .filter(|l| !l.is_empty())
        .map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            let n = |i: usize| c[i].parse::<usize>().expect("count");
            ManifestRow {
                name: c[0].to_owned(),
                solids: n(2),
                volume: c[3].parse().expect("volume"),
                area: c[4].parse().expect("area"),
                faces: n(5),
                edges: n(6),
                vertices: n(7),
                seams: n(8),
                seam_vertices: n(9),
            }
        })
        .collect()
}

/// The OCCT fixtures by name.
pub fn fixture(name: &str) -> &'static str {
    match name {
        "box" => include_str!("../../tests/fixtures/occt/box.step"),
        "cylinder" => include_str!("../../tests/fixtures/occt/cylinder.step"),
        "box_through_hole" => include_str!("../../tests/fixtures/occt/box_through_hole.step"),
        "box_blind_hole" => include_str!("../../tests/fixtures/occt/box_blind_hole.step"),
        "l_prism" => include_str!("../../tests/fixtures/occt/l_prism.step"),
        "plate_boss" => include_str!("../../tests/fixtures/occt/plate_boss.step"),
        "tube" => include_str!("../../tests/fixtures/occt/tube.step"),
        "slot_prism" => include_str!("../../tests/fixtures/occt/slot_prism.step"),
        "box_cavity" => include_str!("../../tests/fixtures/occt/box_cavity.step"),
        "box_hole_mm" => include_str!("../../tests/fixtures/occt/box_hole_mm.step"),
        "l_prism_inch" => include_str!("../../tests/fixtures/occt/l_prism_inch.step"),
        "two_solids" => include_str!("../../tests/fixtures/occt/two_solids.step"),
        "assembly_moved" => include_str!("../../tests/fixtures/occt/assembly_moved.step"),
        "sphere" => include_str!("../../tests/fixtures/occt/sphere.step"),
        "torus" => include_str!("../../tests/fixtures/occt/torus.step"),
        "cone_frustum" => include_str!("../../tests/fixtures/occt/cone_frustum.step"),
        "cone_full" => include_str!("../../tests/fixtures/occt/cone_full.step"),
        "sphere_cap" => include_str!("../../tests/fixtures/occt/sphere_cap.step"),
        "sphere_zone" => include_str!("../../tests/fixtures/occt/sphere_zone.step"),
        "sphere_hole" => include_str!("../../tests/fixtures/occt/sphere_hole.step"),
        "capsule" => include_str!("../../tests/fixtures/occt/capsule.step"),
        "cylinder_oblique" => include_str!("../../tests/fixtures/occt/cylinder_oblique.step"),
        "plate_oblique_hole" => include_str!("../../tests/fixtures/occt/plate_oblique_hole.step"),
        "torus_half_axial" => include_str!("../../tests/fixtures/occt/torus_half_axial.step"),
        "torus_half_equator" => include_str!("../../tests/fixtures/occt/torus_half_equator.step"),
        "revolve_profile" => include_str!("../../tests/fixtures/occt/revolve_profile.step"),
        "fillet_block" => include_str!("../../tests/fixtures/occt/fillet_block.step"),
        "revolve_profile_mm_deg" => {
            include_str!("../../tests/fixtures/occt/revolve_profile_mm_deg.step")
        }
        _ => panic!("unknown fixture {name}"),
    }
}

/// Relative difference.
pub fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(f64::MIN_POSITIVE)
}
