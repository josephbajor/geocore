//! Operands that only touch tangentially, against closed forms.
//!
//! External contact (at a point or along a curve, no shared volume):
//! intersection is empty, difference leaves `A`, union is both solids side
//! by side (they share no edge, so the set is valid). Internal contact (one
//! operand inside the other, touching its boundary): union and intersection
//! are the larger and the smaller operand; the difference would be a cavity
//! or pocket touching the skin, which is non-manifold and refused.

use super::fixtures::{Lcg, frame, v3};
use super::revolved::{In, ball, frames, want};
use super::smooth::{each, solids};
use crate::boolean::{BoolOp, BooleanError, boolean};
use crate::brep::Brep;
use BoolOp::{Intersect, Subtract, Unite};
use std::f64::consts::PI;

fn empty(name: &str, r: &Result<Brep, BooleanError>) {
    match r {
        Ok(b) => assert!(
            b.faces.is_empty() && b.solids.is_empty(),
            "{name}: not empty"
        ),
        Err(e) => panic!("{name}: refused {e}"),
    }
}

fn refused_nonmanifold(name: &str, r: &Result<Brep, BooleanError>) {
    assert!(
        matches!(r, Err(BooleanError::NonManifoldResult { .. })),
        "{name}: {r:?}"
    );
}

type Pair = fn(&In) -> (Brep, Brep);

/// A case: name, operands, then volume, area and faces of each operand.
type Case = (&'static str, Pair, f64, f64, usize, f64, f64, usize);

#[test]
fn external_contacts_leave_two_solids() {
    let sv = ball(1.0);
    let sa = 4.0 * PI;
    // (name, operands, |A|, area A, faces A, |B|, area B, faces B)
    let cases: [Case; 4] = [
        (
            "sphere_on_block",
            |c| {
                (
                    c.sphere([0.0; 3], 1.0),
                    c.block([-2.0, -2.0, 1.0], [2.0, 2.0, 2.0]),
                )
            },
            sv,
            sa,
            1,
            16.0,
            2.0 * 16.0 + 4.0 * 4.0,
            6,
        ),
        (
            "spheres",
            |c| (c.sphere([0.0; 3], 1.0), c.sphere([2.0, 0.0, 0.0], 1.0)),
            sv,
            sa,
            1,
            sv,
            sa,
            1,
        ),
        (
            "cylinder_on_block",
            |c| {
                (
                    c.cyl([0.0; 3], [0.0, 0.0, 1.0], 1.0, 2.0),
                    c.block([1.0, -2.0, 0.5], [2.0, 2.0, 1.5]),
                )
            },
            2.0 * PI,
            2.0 * PI + 4.0 * PI,
            3,
            4.0,
            2.0 * (4.0 + 1.0 + 4.0),
            6,
        ),
        (
            "cylinders",
            |c| {
                (
                    c.cyl([0.0; 3], [0.0, 0.0, 1.0], 1.0, 2.0),
                    c.cyl([1.5, 0.0, 0.5], [0.0, 0.0, 1.0], 0.5, 1.0),
                )
            },
            2.0 * PI,
            6.0 * PI,
            3,
            0.25 * PI,
            0.5 * PI + PI,
            3,
        ),
    ];
    for (name, ops, va, aa, fa, vb, ab, fb) in cases {
        each(
            &format!("{name}_unite"),
            |c| {
                let (a, b) = ops(c);
                boolean(&a, &b, Unite)
            },
            &solids(want(va + vb, Some(aa + ab), fa + fb, 0), 2),
        );
        each(
            &format!("{name}_subtract"),
            |c| {
                let (a, b) = ops(c);
                boolean(&a, &b, Subtract)
            },
            &want(va, Some(aa), fa, 0),
        );
        for (fname, f) in frames() {
            let (a, b) = ops(&In(f));
            empty(
                &format!("{name}_intersect/{fname}"),
                &boolean(&a, &b, Intersect),
            );
        }
    }
}

#[test]
fn internal_contacts_refuse_only_the_pocket() {
    let sv = ball(1.0);
    let sa = 4.0 * PI;
    // (name, outer, inner, |outer|, area outer, faces outer, |inner|, area
    // inner, faces inner)
    let cases: [Case; 3] = [
        (
            "sphere_under_block_face",
            |c| {
                (
                    c.block([-2.0, -2.0, -2.0], [2.0, 2.0, 1.0]),
                    c.sphere([0.0; 3], 1.0),
                )
            },
            48.0,
            2.0 * 16.0 + 4.0 * 12.0,
            6,
            sv,
            sa,
            1,
        ),
        (
            "sphere_in_sphere",
            |c| (c.sphere([0.0; 3], 2.0), c.sphere([1.0, 0.0, 0.0], 1.0)),
            ball(2.0),
            16.0 * PI,
            1,
            sv,
            sa,
            1,
        ),
        (
            "cylinder_in_cylinder",
            |c| {
                (
                    c.cyl([0.0; 3], [0.0, 0.0, 1.0], 1.0, 2.0),
                    c.cyl([0.5, 0.0, 0.5], [0.0, 0.0, 1.0], 0.5, 1.0),
                )
            },
            2.0 * PI,
            6.0 * PI,
            3,
            0.25 * PI,
            1.5 * PI,
            3,
        ),
    ];
    for (name, ops, vo, ao, fo, vi, ai, fi) in cases {
        each(
            &format!("{name}_unite"),
            |c| {
                let (a, b) = ops(c);
                boolean(&a, &b, Unite)
            },
            &want(vo, Some(ao), fo, 0),
        );
        each(
            &format!("{name}_intersect"),
            |c| {
                let (a, b) = ops(c);
                boolean(&a, &b, Intersect)
            },
            &want(vi, Some(ai), fi, 0),
        );
        // The inner operand subtracted from the outer: a cavity touching
        // the skin. The outer from the inner: nothing is left.
        for (fname, f) in frames() {
            let (a, b) = ops(&In(f));
            refused_nonmanifold(
                &format!("{name}_subtract/{fname}"),
                &boolean(&a, &b, Subtract),
            );
            empty(
                &format!("{name}_reverse_subtract/{fname}"),
                &boolean(&b, &a, Subtract),
            );
        }
    }
    // A pocket through the outer cylinder touching its wall along a ruling.
    for (fname, f) in frames() {
        let c = In(f);
        refused_nonmanifold(
            &format!("through_pocket/{fname}"),
            &boolean(
                &c.cyl([0.0; 3], [0.0, 0.0, 1.0], 1.0, 2.0),
                &c.cyl([0.5, 0.0, -1.0], [0.0, 0.0, 1.0], 0.5, 4.0),
                Subtract,
            ),
        );
    }
}

fn ring(big: f64, small: f64) -> f64 {
    2.0 * PI * PI * big * small * small
}

fn ring_skin(big: f64, small: f64) -> f64 {
    4.0 * PI * PI * big * small
}

const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// A block `4 × 4 × 2` with a bore of radius 1 along z.
fn bored(c: &In) -> Brep {
    boolean(
        &c.block([-2.0, -2.0, -1.0], [2.0, 2.0, 1.0]),
        &c.cyl([0.0, 0.0, -2.0], UP, 1.0, 4.0),
        Subtract,
    )
    .unwrap()
}

/// Faces touching along a whole circle from outside: a torus on a shaft
/// (inner equator), a torus in a bore (outer equator), a ball in a bore of
/// its own radius.
#[test]
fn circle_contacts_leave_two_solids() {
    let bv = 32.0 - 2.0 * PI;
    let ba = 32.0 - 2.0 * PI + 32.0 + 4.0 * PI;
    let cases: [Case; 3] = [
        (
            "torus_on_shaft",
            |c| {
                (
                    c.cyl([0.0, 0.0, -1.0], UP, 1.0, 2.0),
                    c.torus([0.0, 0.0, 0.1], UP, 1.25, 0.25),
                )
            },
            2.0 * PI,
            6.0 * PI,
            3,
            ring(1.25, 0.25),
            ring_skin(1.25, 0.25),
            1,
        ),
        (
            "torus_in_bore",
            |c| (bored(c), c.torus([0.0, 0.0, 0.1], UP, 0.75, 0.25)),
            bv,
            ba,
            7,
            ring(0.75, 0.25),
            ring_skin(0.75, 0.25),
            1,
        ),
        (
            "ball_in_bore",
            |c| (bored(c), c.sphere([0.0, 0.0, 0.1], 1.0)),
            bv,
            ba,
            7,
            ball(1.0),
            4.0 * PI,
            1,
        ),
    ];
    for (name, ops, va, aa, fa, vb, ab, fb) in cases {
        // The bored block has one handle. The Euler count takes a face
        // without edges for a sphere, so a whole torus counts none.
        let genus = i64::from(fa == 7);
        each(
            &format!("{name}_unite"),
            |c| {
                let (a, b) = ops(c);
                boolean(&a, &b, Unite)
            },
            &solids(want(va + vb, Some(aa + ab), fa + fb, genus), 2),
        );
        each(
            &format!("{name}_subtract"),
            |c| {
                let (a, b) = ops(c);
                boolean(&a, &b, Subtract)
            },
            &want(va, Some(aa), fa, genus),
        );
        for (fname, f) in frames() {
            let (a, b) = ops(&In(f));
            empty(
                &format!("{name}_intersect/{fname}"),
                &boolean(&a, &b, Intersect),
            );
        }
    }
}

/// The same contacts from inside: union and intersection are the outer and
/// the inner operand; the difference touches itself along the circle.
#[test]
fn circle_contacts_from_inside_refuse_only_the_pocket() {
    let cases: [Case; 2] = [
        (
            "torus_in_shaft",
            |c| {
                (
                    c.cyl([0.0, 0.0, -1.0], UP, 1.0, 2.0),
                    c.torus([0.0, 0.0, 0.1], UP, 0.75, 0.25),
                )
            },
            2.0 * PI,
            6.0 * PI,
            3,
            ring(0.75, 0.25),
            ring_skin(0.75, 0.25),
            1,
        ),
        (
            "ball_in_shaft",
            |c| {
                (
                    c.cyl([0.0, 0.0, -2.0], UP, 1.0, 4.0),
                    c.sphere([0.0, 0.0, 0.1], 1.0),
                )
            },
            4.0 * PI,
            10.0 * PI,
            3,
            ball(1.0),
            4.0 * PI,
            1,
        ),
    ];
    for (name, ops, vo, ao, fo, vi, ai, fi) in cases {
        each(
            &format!("{name}_unite"),
            |c| {
                let (a, b) = ops(c);
                boolean(&a, &b, Unite)
            },
            &want(vo, Some(ao), fo, 0),
        );
        each(
            &format!("{name}_intersect"),
            |c| {
                let (a, b) = ops(c);
                boolean(&a, &b, Intersect)
            },
            &want(vi, Some(ai), fi, 0),
        );
        for (fname, f) in frames() {
            let (a, b) = ops(&In(f));
            refused_nonmanifold(
                &format!("{name}_subtract/{fname}"),
                &boolean(&a, &b, Subtract),
            );
            empty(
                &format!("{name}_reverse_subtract/{fname}"),
                &boolean(&b, &a, Subtract),
            );
        }
    }
}

/// A cone seated in a countersink of its own angle shares a face with it:
/// united they fill the block, and the plug subtracts nothing.
#[test]
fn a_cone_in_its_countersink_is_a_face_contact() {
    let cone_v = PI * (1.0 + 0.5 + 0.25) / 3.0;
    let slant = PI * 1.5 * 1.25f64.sqrt();
    let plug = |c: &In| c.cone([0.0; 3], UP, 0.5, 1.0, 1.0);
    let sunk = |c: &In| {
        boolean(
            &c.block([-2.0, -2.0, -1.0], [2.0, 2.0, 1.0]),
            &plug(c),
            Subtract,
        )
        .unwrap()
    };
    let (v, a) = (32.0 - cone_v, 64.0 - PI + 0.25 * PI + slant);
    each("sunk", |c| Ok(sunk(c)), &want(v, Some(a), 8, 0));
    each(
        "plugged",
        |c| boolean(&sunk(c), &plug(c), Unite),
        &want(32.0, Some(64.0), 6, 0),
    );
    each(
        "unplugged",
        |c| boolean(&sunk(c), &plug(c), Subtract),
        &want(v, Some(a), 8, 0),
    );
    for (fname, f) in frames() {
        let c = In(f);
        empty(
            &format!("plug_intersect/{fname}"),
            &boolean(&sunk(&c), &plug(&c), Intersect),
        );
    }
}

/// Solids whose union or difference would hang together only along an edge
/// one of the faces passes through: that face is united over the edge from
/// two cells, which must not hide the contact.
#[test]
fn a_face_through_an_edge_is_nonmanifold() {
    for f in frames() {
        // A plate with a hole, and a cone plug touching only the hole's rim.
        let plate = |c: &In| {
            boolean(
                &c.block([-20.0, -20.0, -5.0], [20.0, 20.0, 5.0]),
                &c.cyl([0.0, 0.0, -6.0], [0.0, 0.0, 1.0], 8.0, 12.0),
                Subtract,
            )
            .unwrap()
        };
        let c = In(f.1);
        let plug = c.cone([0.0, 0.0, -15.0], [0.0, 0.0, 1.0], 5.0, 8.0, 20.0);
        refused_nonmanifold("cone plug", &boolean(&plate(&c), &plug, Unite));
        // An L-shaped step cut by a wedge through its inner edge.
        let step = boolean(
            &c.block([0.0, 0.0, 0.0], [4.0, 3.0, 5.0]),
            &c.block([2.0, 1.0, -1.0], [5.0, 4.0, 6.0]),
            Subtract,
        )
        .unwrap();
        let wedge = |reach: f64| {
            let outline =
                super::fixtures::poly(&[[-1.0, -1.0], [reach + 1.0, -1.0], [-1.0, reach + 1.0]]);
            super::fixtures::prism(&c.at([0.0, 0.0, -1.0], [0.0, 0.0, 1.0]), &[outline], 7.0)
        };
        refused_nonmanifold("wedge", &boolean(&step, &wedge(3.0), Subtract));
        // On either side of the edge the difference is a solid, or two.
        for (reach, solids) in [(2.5, 1), (3.5, 2)] {
            let r = boolean(&step, &wedge(reach), Subtract).unwrap();
            assert_eq!(r.solids.len(), solids);
        }
    }
}

/// A rounded block and the same block with its top loop chamfered: the
/// flanks' hyperbolas with the far walls lie outside the faces. The
/// difference is the ring the chamfer took off: a triangle of legs 0.2 along
/// 9.2 of straight edges, and at the corners a cylinder less a frustum.
#[test]
fn a_rounded_block_less_its_chamfered_self() {
    use crate::blend::{EdgeBlend, blend_edges};
    use crate::brep::EdgeIx;
    let corner = PI * 0.2 * (0.36 - (0.36 + 0.24 + 0.16) / 3.0);
    each(
        "chamfered_ring",
        |c| {
            let edges = |b: &Brep, keep: &dyn Fn([f64; 3]) -> bool| -> Vec<EdgeIx> {
                (0..b.edges.len())
                    .filter(|&e| {
                        let crate::brep::EdgeSpan::Bounded { vertices, .. } = b.edges[e].span
                        else {
                            return false;
                        };
                        vertices
                            .iter()
                            .all(|v| keep(c.0.to_local(b.vertices[v.0].point).to_array()))
                    })
                    .map(EdgeIx)
                    .collect()
            };
            let block = c.block([0.0; 3], [4.0, 3.0, 2.0]);
            let upright: Vec<EdgeIx> = edges(&block, &|_| true)
                .into_iter()
                .filter(|e| {
                    let crate::brep::EdgeSpan::Bounded {
                        vertices: [a, b], ..
                    } = block.edges[e.0].span
                    else {
                        return false;
                    };
                    let d = block.vertices[a.0].point - block.vertices[b.0].point;
                    d.dot(c.0.z()).abs() > 1.0
                })
                .collect();
            let round = blend_edges(&block, &upright, EdgeBlend::Fillet { radius: 0.6 }).unwrap();
            let top = edges(&round, &|p| (p[2] - 2.0).abs() < 1e-9);
            assert_eq!(top.len(), 8);
            let cut = blend_edges(&round, &top, EdgeBlend::Chamfer { distance: 0.2 }).unwrap();
            boolean(&round, &cut, Subtract)
        },
        &want(0.02 * 9.2 + corner, None, 17, 1),
    );
}

/// Shells of a block rounded along all edges: crossing fillets a wall apart.
#[test]
fn a_rounded_block_is_hollowed() {
    use crate::blend::{EdgeBlend, blend_edges};
    use crate::brep::EdgeIx;
    let rounded = |x: f64, y: f64, z: f64, r: f64| {
        let (a, b, c) = (x - 2.0 * r, y - 2.0 * r, z - 2.0 * r);
        a * b * c
            + 2.0 * r * (a * b + b * c + c * a)
            + PI * r * r * (a + b + c)
            + 4.0 / 3.0 * PI * r * r * r
    };
    for (name, f) in frames() {
        let c = In(f);
        let block = c.block([0.0; 3], [4.0, 3.0, 2.0]);
        let all: Vec<EdgeIx> = (0..12).map(EdgeIx).collect();
        let solid = blend_edges(&block, &all, EdgeBlend::Fillet { radius: 0.5 }).unwrap();
        let hollow =
            crate::offset::shell(&solid, &[], 0.1).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let expected = rounded(4.0, 3.0, 2.0, 0.5) - rounded(3.8, 2.8, 1.8, 0.4);
        let found = crate::measure::volume(&hollow).unwrap();
        assert!(
            (found - expected).abs() < 1e-9 * expected,
            "{name}: {found} {expected}"
        );
        assert_eq!(hollow.solids[0].cavities.len(), 1, "{name}");
    }
}

/// The end of a blind hole touches a wall from inside in one point: the rim
/// circle, tilted by 45°, reaches the plane `y = −15` without crossing it.
/// A little deeper in it is a cavity, a little further out it breaks through.
#[test]
fn a_rim_touching_a_wall_from_inside_is_nonmanifold() {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    for (name, f) in frames() {
        let c = In(f);
        let block = c.block([-20.0, -15.0, -10.5], [20.0, 15.0, 10.5]);
        let cut = |shift: f64| {
            let y = -15.0 + 1.5 * h + shift;
            boolean(
                &block,
                &c.cyl([0.0, y, 7.0], [0.0, h, -h], 1.5, 20.0),
                Subtract,
            )
        };
        refused_nonmanifold(name, &cut(0.0));
        let inside = cut(1e-3).unwrap();
        assert_eq!(inside.solids[0].cavities.len(), 1, "{name}");
        let found = crate::measure::volume(&inside).unwrap();
        let expected = 40.0 * 30.0 * 21.0 - PI * 2.25 * 20.0;
        assert!(
            (found - expected).abs() < 1e-9 * expected,
            "{name}: {found}"
        );
        let through = cut(-1e-3).unwrap();
        assert!(through.solids[0].cavities.is_empty(), "{name}");
    }
}

/// Four parallel edges of a block rounded, in a frame a hundred units out
/// whose axes are thirds: where a tool's arc is tangent to a face, rounding
/// splits the double root into two crossings half a micron apart.
#[test]
fn a_touching_arc_far_from_the_origin_is_one_contact() {
    use crate::blend::{EdgeBlend, blend_edges};
    use crate::brep::{EdgeIx, EdgeSpan};
    let t = 1.0 / 3.0;
    let f = frame(
        v3(85.1, -29.6, 73.5),
        v3(t, 2.0 * t, 2.0 * t),
        v3(2.0 * t, t, -2.0 * t),
    );
    let size = [86.25, 31.5, 36.0];
    let block = crate::build::block(&f, size).unwrap();
    for (k, axis) in [f.x(), f.y(), f.z()].into_iter().enumerate() {
        let along = |e: &usize| {
            let EdgeSpan::Bounded { vertices, .. } = block.edges[*e].span else {
                return false;
            };
            let [a, b] = vertices.map(|v| block.vertices[v.0].point);
            (b - a).dot(axis).abs() > 1.0
        };
        let edges: Vec<EdgeIx> = (0..12).filter(along).map(EdgeIx).collect();
        assert_eq!(edges.len(), 4);
        let made = blend_edges(&block, &edges, EdgeBlend::Fillet { radius: 6.6 }).unwrap();
        let expected = size.iter().product::<f64>() - (4.0 - PI) * 6.6 * 6.6 * size[k];
        let found = crate::measure::volume(&made).unwrap();
        assert!(
            (found - expected).abs() < 1e-9 * expected,
            "axis {k}: {found} {expected}"
        );
    }
}

/// A cup with a sharp rim under a disc: the two solids touch in the rim
/// circle, which is allowed between solids. Joined by a stem they are one
/// solid that touches itself.
#[test]
fn a_sharp_rim_under_a_disc_is_a_second_solid() {
    for (name, f) in frames() {
        let c = In(f);
        let up = [0.0, 0.0, 1.0];
        let sink = c.cone([0.0; 3], [0.0, 0.0, -1.0], 1.0, 0.5, 0.5);
        let cup = boolean(&c.cyl([0.0, 0.0, -1.0], up, 1.0, 1.0), &sink, Subtract).unwrap();
        let disc = c.cyl([0.0; 3], up, 2.0, 1.0);
        let both = boolean(&cup, &disc, Unite);
        // The cone frustum has V = π·0.5/3·(1 + 0.5 + 0.25).
        let expected = PI * (1.0 - 0.875 / 3.0) + 4.0 * PI;
        let both = both.unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(both.solids.len(), 2, "{name}");
        let found = crate::measure::volume(&both).unwrap();
        assert!((found - expected).abs() < 1e-9, "{name}: {found}");
        let stem = c.cyl([0.0, 0.0, -0.6], up, 0.2, 1.0);
        let joined = boolean(&cup, &stem, Unite).unwrap();
        refused_nonmanifold(name, &boolean(&joined, &disc, Unite));
    }
}

/// A rounded rectangle swept through a quarter turn: the straight edges run
/// tangentially into the flat circles of the bend's tori, where the
/// distance grows with the fourth power.
#[test]
fn a_swept_rounded_bar_is_drilled() {
    use crate::build::{PathPiece, Profile, ProfileSegment, sweep_profile};
    use kgeom::vec::Point2;
    let (w, h, r) = (5.0, 3.5, 1.5);
    let mut outer = Vec::new();
    for (x, y, turned) in [(w, -h, false), (w, h, true), (-w, h, false), (-w, -h, true)] {
        let center = Point2::new(x - r * f64::signum(x), y - r * f64::signum(y));
        let (side, level) = (Point2::new(x, center.y), Point2::new(center.x, y));
        let (from, to) = if turned { (side, level) } else { (level, side) };
        outer.push(ProfileSegment::Line { to: from });
        outer.push(ProfileSegment::Arc {
            to,
            center,
            ccw: true,
        });
    }
    let profile = Profile {
        outer,
        holes: Vec::new(),
    };
    let path = [
        PathPiece::Line { length: 33.75 },
        PathPiece::Arc {
            radius: 17.25,
            angle: 0.5 * PI,
            toward: Point2::new(1.0, 0.0),
        },
        PathPiece::Line { length: 48.5 },
    ];
    let section = 4.0 * w * h - (4.0 - PI) * r * r;
    for (name, f) in frames() {
        let bar = sweep_profile(&f, &profile, &path).unwrap();
        let hole = In(f).cyl([0.5, 0.3, -1.0], [0.0, 0.0, 1.0], 1.0, 10.0);
        let made = boolean(&bar, &hole, Subtract).unwrap_or_else(|e| panic!("{name}: {e}"));
        // The profile's centroid runs along the path.
        let expected = section * (33.75 + 17.25 * 0.5 * PI + 48.5) - 9.0 * PI;
        let found = crate::measure::volume(&made).unwrap();
        assert!(
            (found - expected).abs() < 1e-9 * expected,
            "{name}: {found}"
        );
    }
}

/// The two test frames and six drawn at random.
fn placements() -> Vec<(String, kgeom::frame::Frame)> {
    let mut r = Lcg(7);
    let mut out: Vec<_> = frames().map(|(n, f)| (n.to_owned(), f)).into();
    for k in 0..6 {
        let mut v = |scale: f64| {
            let mut x = || scale * (2.0 * r.next() - 1.0);
            v3(x(), x(), x())
        };
        out.push((format!("drawn {k}"), frame(v(30.0), v(1.0), v(1.0))));
    }
    out
}

/// A plane touching a torus in one point of its outer equator, on either
/// side, and one parallel to the axis that cuts a loop off.
#[test]
fn planes_along_the_axis_of_a_torus() {
    let whole = 2.0 * PI * PI * 3.0 * 4.0;
    for (name, f) in placements() {
        let c = In(f);
        let torus = c.torus([0.0; 3], [0.0, 0.0, 1.0], 3.0, 2.0);
        for shift in [0.0, 1e-13, -1e-13] {
            let block = c.block([-35.0 + shift, -20.0, -20.0], [5.0 + shift, 20.0, 20.0]);
            let held = boolean(&block, &torus, Intersect);
            let held = held.unwrap_or_else(|e| panic!("{name} {shift}: {e}"));
            let found = crate::measure::volume(&held).unwrap();
            assert!((found - whole).abs() < 1e-9 * whole, "{name}: {found}");
        }
        // Through the inner equator the section crosses itself.
        let block = c.block([-39.0, -20.0, -20.0], [1.0, 20.0, 20.0]);
        let refused = boolean(&block, &torus, Intersect);
        assert!(
            matches!(refused, Err(BooleanError::TangentContact { .. })),
            "{name}: {refused:?}"
        );
        let block = c.block([-39.0, -20.0, -20.0], [1.5, 20.0, 20.0]);
        let held = boolean(&block, &torus, Intersect).unwrap_or_else(|e| panic!("{name}: {e}"));
        let kept = crate::measure::volume(&held).unwrap();
        let rest = crate::measure::volume(&boolean(&torus, &block, Subtract).unwrap()).unwrap();
        assert!(
            (kept + rest - whole).abs() < 1e-9 * whole,
            "{name}: {kept} {rest}"
        );
    }
}

/// Equal cylinders crossing at right angles, the ruling of one at the
/// height of the other's end face up to rounding.
#[test]
fn a_ruling_in_an_end_face_up_to_rounding() {
    for (name, f) in placements() {
        let c = In(f);
        let up = c.cyl([0.0, 0.0, -20.0], [0.0, 0.0, 1.0], 6.6, 20.0);
        for d in [
            0.0, 1e-14, -1e-14, 1e-13, -1e-13, 1e-12, -1e-12, 1e-10, 1e-9,
        ] {
            let along = c.cyl([-10.0, 0.0, -6.6 + d], [1.0, 0.0, 0.0], 6.6, 20.0);
            let both = boolean(&up, &along, Intersect);
            let both = both.unwrap_or_else(|e| panic!("{name} {d}: {e}"));
            let found = crate::measure::volume(&both).unwrap();
            // Two equal cylinders share V = 16 r³/3.
            let expected = 16.0 / 3.0 * 6.6f64.powi(3);
            assert!(
                (found - expected).abs() < 1e-6 * expected,
                "{name} {d}: {found}"
            );
        }
    }
}
