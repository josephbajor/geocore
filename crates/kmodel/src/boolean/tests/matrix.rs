//! Capability matrix: one table-driven test over feature-style Booleans
//! with closed-form expected volumes, face counts and Euler–Poincaré
//! consistency, plus the set-algebra identities on every row whose three
//! operations all succeed.

#![allow(clippy::disallowed_methods)]

use super::fixtures::*;
use super::occt::category;
use crate::boolean::BoolOp::{self, *};
use crate::boolean::validate::validate;
use crate::brep::Brep;
use core::f64::consts::PI;

pub enum Expect {
    /// volume, face count, genus, solid count
    Ok(f64, usize, i64, usize),
    Refuse(&'static str),
}

pub struct Row {
    pub name: &'static str,
    pub a: fn() -> Brep,
    pub b: fn() -> Brep,
    pub op: BoolOp,
    pub expect: Expect,
}

fn sqrt3() -> f64 {
    3.0f64.sqrt()
}

/// Area of the lens between circles of radii `r1`, `r2` at distance `d`.
fn lens(r1: f64, r2: f64, d: f64) -> f64 {
    let a1 = ((d * d + r1 * r1 - r2 * r2) / (2.0 * d * r1)).acos();
    let a2 = ((d * d + r2 * r2 - r1 * r1) / (2.0 * d * r2)).acos();
    let k = ((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2)).sqrt();
    r1 * r1 * a1 + r2 * r2 * a2 - 0.5 * k
}

/// Area of a disc of radius `r` inside the strip `|x| ≤ w`.
fn strip(r: f64, w: f64) -> f64 {
    2.0 * (w * (r * r - w * w).sqrt() + r * r * (w / r).asin())
}

pub fn hex(r: f64) -> Brep {
    let pts: Vec<[f64; 2]> = (0..6)
        .map(|k| {
            let a = PI / 3.0 * k as f64;
            [r * a.cos(), r * a.sin()]
        })
        .collect();
    prism(&world_at(v3(0.0, 0.0, 0.0)), &[poly(&pts)], 2.0)
}

pub fn l_prism() -> Brep {
    prism(
        &world_at(v3(0.0, 0.0, 0.0)),
        &[poly(&[
            [0.0, 0.0],
            [6.0, 0.0],
            [6.0, 2.0],
            [2.0, 2.0],
            [2.0, 6.0],
            [0.0, 6.0],
        ])],
        2.0,
    )
}

/// Stadium (slot) prism: straight sides tangent to end arcs, area 8 + π.
pub fn stadium(x: f64, y: f64, z0: f64, h: f64) -> Brep {
    let a = |cx: f64| Pe::Arc {
        center: [x + cx, y + 1.0],
        ccw: true,
    };
    prism(
        &world_at(v3(0.0, 0.0, z0)),
        &[PLoop::Poly(vec![
            ([x, y], Pe::Line),
            ([x + 4.0, y], a(4.0)),
            ([x + 4.0, y + 2.0], Pe::Line),
            ([x, y + 2.0], a(0.0)),
        ])],
        h,
    )
}

pub fn boss_plate() -> Brep {
    run(&plate(), &cyl(5.0, 4.0, 2.0, 1.5, 3.0), Unite).unwrap()
}

pub fn tilted_block() -> Brep {
    let (s, c) = (0.5f64.sin(), 0.5f64.cos());
    block_in(
        &frame(v3(2.0, 3.5, 1.2), v3(0.0, -s, c), v3(1.0, 0.0, 0.0)),
        6.0,
        1.5,
        1.5,
    )
}

/// Area of a convex polygon clipped to an axis-aligned rectangle
/// (Sutherland–Hodgman + shoelace): an oracle independent of the engine.
fn clip_area(poly: &[[f64; 2]], lo: [f64; 2], hi: [f64; 2]) -> f64 {
    let mut p: Vec<[f64; 2]> = poly.to_vec();
    for (axis, bound, keep_less) in [
        (0, lo[0], false),
        (0, hi[0], true),
        (1, lo[1], false),
        (1, hi[1], true),
    ] {
        let inside = |q: &[f64; 2]| {
            if keep_less {
                q[axis] <= bound
            } else {
                q[axis] >= bound
            }
        };
        let mut out = Vec::new();
        for i in 0..p.len() {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            let (ia, ib) = (inside(&a), inside(&b));
            if ia {
                out.push(a);
            }
            if ia != ib {
                let t = (bound - a[axis]) / (b[axis] - a[axis]);
                out.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
            }
        }
        p = out;
    }
    let mut s = 0.0;
    for i in 0..p.len() {
        let (a, b) = (p[i], p[(i + 1) % p.len()]);
        s += a[0] * b[1] - a[1] * b[0];
    }
    0.5 * s
}

fn tilted_section() -> Vec<[f64; 2]> {
    let (s, c) = (0.5f64.sin(), 0.5f64.cos());
    let o = [3.5, 1.2];
    let (u, v) = ([c * 1.5, s * 1.5], [-s * 1.5, c * 1.5]);
    vec![
        o,
        [o[0] + u[0], o[1] + u[1]],
        [o[0] + u[0] + v[0], o[1] + u[1] + v[1]],
        [o[0] + v[0], o[1] + v[1]],
    ]
}

fn tilted_in_plate() -> f64 {
    6.0 * clip_area(&tilted_section(), [0.0, 0.0], [8.0, 2.0])
}

pub fn rows() -> Vec<Row> {
    let hex_cut = {
        let (r, d) = (1.9f64, sqrt3());
        let seg = r * r * (d / r).acos() - d * (r * r - d * d).sqrt();
        2.0 * (PI * r * r - 6.0 * seg)
    };
    let wall_cut = 160.0 + 6.75 * PI - 0.5 * PI - 3.0 * lens(1.5, 0.5, 1.5);
    let slot_cut = 160.0 + 6.75 * PI - strip(1.5, 0.25);
    let tube_slot = 12.0 * PI - (strip(2.0, 0.25) - strip(1.0, 0.25));
    let tilt_vol = 6.0 * 1.5 * 1.5;
    vec![
        Row {
            name: "plate_unite_flush_block",
            a: plate,
            b: || bx(2.0, 2.0, 2.0, 5.0, 5.0, 4.0),
            op: Unite,
            expect: Expect::Ok(178.0, 11, 0, 1),
        },
        Row {
            name: "plate_unite_overlapping_block",
            a: plate,
            b: || bx(2.0, 2.0, 1.0, 5.0, 5.0, 4.0),
            op: Unite,
            expect: Expect::Ok(178.0, 11, 0, 1),
        },
        Row {
            name: "plate_subtract_blind_pocket",
            a: plate,
            b: || bx(2.0, 2.0, 1.0, 5.0, 5.0, 3.0),
            op: Subtract,
            expect: Expect::Ok(151.0, 11, 0, 1),
        },
        Row {
            name: "boss_plate_subtract_pocket",
            a: || run(&plate(), &bx(1.0, 1.0, 2.0, 4.0, 4.0, 4.0), Unite).unwrap(),
            b: || bx(2.0, 2.0, 3.0, 3.0, 3.0, 5.0),
            op: Subtract,
            expect: Expect::Ok(177.0, 16, 0, 1),
        },
        Row {
            name: "pocketed_plate_subtract_floor_hole",
            a: || run(&plate(), &bx(2.0, 2.0, 1.0, 6.0, 6.0, 3.0), Subtract).unwrap(),
            b: || cyl(4.0, 4.0, -1.0, 1.0, 4.0),
            op: Subtract,
            expect: Expect::Ok(144.0 - PI, 12, 1, 1),
        },
        Row {
            name: "l_subtract_block",
            a: l_prism,
            b: || bx(4.0, -1.0, -1.0, 7.0, 1.0, 3.0),
            op: Subtract,
            expect: Expect::Ok(36.0, 10, 0, 1),
        },
        Row {
            name: "l_unite_inner_corner_block",
            a: l_prism,
            b: || bx(2.0, 2.0, 0.0, 3.0, 3.0, 2.0),
            op: Unite,
            expect: Expect::Ok(42.0, 10, 0, 1),
        },
        Row {
            name: "l_subtract_through_cylinder",
            a: l_prism,
            b: || cyl(1.0, 1.0, -1.0, 0.5, 4.0),
            op: Subtract,
            expect: Expect::Ok(40.0 - 0.5 * PI, 9, 1, 1),
        },
        Row {
            name: "l_unite_overlapping_boss",
            a: l_prism,
            b: || cyl(1.0, 4.0, 1.0, 0.5, 3.0),
            op: Unite,
            expect: Expect::Ok(40.0 + 0.5 * PI, 10, 0, 1),
        },
        Row {
            name: "l_unite_flush_boss",
            a: l_prism,
            b: || cyl(1.0, 4.0, 2.0, 0.5, 2.0),
            op: Unite,
            expect: Expect::Ok(40.0 + 0.5 * PI, 10, 0, 1),
        },
        Row {
            name: "plate_unite_boss",
            a: plate,
            b: || cyl(5.0, 4.0, 2.0, 1.5, 3.0),
            op: Unite,
            expect: Expect::Ok(160.0 + 6.75 * PI, 8, 0, 1),
        },
        Row {
            name: "boss_subtract_coaxial_hole",
            a: boss_plate,
            b: || cyl(5.0, 4.0, -1.0, 0.5, 7.0),
            op: Subtract,
            expect: Expect::Ok(160.0 + 5.5 * PI, 9, 1, 1),
        },
        Row {
            name: "boss_subtract_offset_hole",
            a: boss_plate,
            b: || cyl(5.5, 4.0, -1.0, 0.5, 7.0),
            op: Subtract,
            expect: Expect::Ok(160.0 + 5.5 * PI, 9, 1, 1),
        },
        Row {
            name: "boss_subtract_hole_crossing_wall",
            a: boss_plate,
            b: || cyl(6.5, 4.0, -1.0, 0.5, 7.0),
            op: Subtract,
            expect: Expect::Ok(wall_cut, 9, 1, 1),
        },
        Row {
            name: "boss_subtract_slot",
            a: boss_plate,
            b: || bx(4.75, 2.0, 4.0, 5.25, 6.0, 6.0),
            op: Subtract,
            expect: Expect::Ok(slot_cut, 12, 0, 1),
        },
        Row {
            name: "plate_subtract_transverse_hole",
            a: plate,
            b: || {
                cyl_in(
                    &frame(v3(-1.0, 4.0, 1.0), v3(1.0, 0.0, 0.0), v3(0.0, 1.0, 0.0)),
                    0.5,
                    12.0,
                )
            },
            op: Subtract,
            expect: Expect::Ok(160.0 - 2.5 * PI, 7, 1, 1),
        },
        Row {
            name: "plate_unite_transverse_cylinder",
            a: plate,
            b: || {
                cyl_in(
                    &frame(v3(2.0, 4.0, 2.0), v3(1.0, 0.0, 0.0), v3(0.0, 1.0, 0.0)),
                    0.5,
                    6.0,
                )
            },
            op: Unite,
            expect: Expect::Ok(160.0 + 0.75 * PI, 9, 0, 1),
        },
        Row {
            name: "plate_subtract_half_round_groove",
            a: plate,
            b: || {
                cyl_in(
                    &frame(v3(-1.0, 4.0, 2.0), v3(1.0, 0.0, 0.0), v3(0.0, 1.0, 0.0)),
                    0.5,
                    12.0,
                )
            },
            op: Subtract,
            expect: Expect::Ok(160.0 - 1.25 * PI, 8, 0, 1),
        },
        Row {
            name: "plate_subtract_side_half_hole",
            a: plate,
            b: || cyl(10.0, 4.0, -1.0, 1.0, 4.0),
            op: Subtract,
            expect: Expect::Ok(160.0 - PI, 8, 0, 1),
        },
        Row {
            name: "plate_subtract_corner_quarter_notch",
            a: plate,
            b: || cyl(10.0, 8.0, -1.0, 1.0, 4.0),
            op: Subtract,
            expect: Expect::Ok(160.0 - 0.5 * PI, 7, 0, 1),
        },
        Row {
            name: "plate_intersect_corner_cylinder",
            a: plate,
            b: || cyl(10.0, 8.0, -1.0, 1.0, 4.0),
            op: Intersect,
            expect: Expect::Ok(0.5 * PI, 5, 0, 1),
        },
        Row {
            name: "cylinder_subtract_coaxial_tube",
            a: || cyl(0.0, 0.0, 0.0, 2.0, 4.0),
            b: || cyl(0.0, 0.0, -1.0, 1.0, 6.0),
            op: Subtract,
            expect: Expect::Ok(12.0 * PI, 4, 1, 1),
        },
        Row {
            name: "cylinder_unite_stacked_flush",
            a: || cyl(0.0, 0.0, 0.0, 2.0, 4.0),
            b: || cyl(0.0, 0.0, 4.0, 1.0, 2.0),
            op: Unite,
            expect: Expect::Ok(18.0 * PI, 5, 0, 1),
        },
        Row {
            name: "cylinder_unite_flange",
            a: || cyl(0.0, 0.0, 0.0, 1.0, 6.0),
            b: || cyl(0.0, 0.0, 1.0, 3.0, 1.0),
            op: Unite,
            expect: Expect::Ok(14.0 * PI, 7, 0, 1),
        },
        Row {
            name: "tube_subtract_slot",
            a: || {
                run(
                    &cyl(0.0, 0.0, 0.0, 2.0, 4.0),
                    &cyl(0.0, 0.0, -1.0, 1.0, 6.0),
                    Subtract,
                )
                .unwrap()
            },
            b: || bx(-3.0, -0.25, 3.0, 3.0, 0.25, 5.0),
            op: Subtract,
            expect: Expect::Ok(tube_slot, 11, 1, 1),
        },
        Row {
            name: "cylinder_unite_square_base",
            a: || cyl(0.0, 0.0, 2.0, 1.0, 3.0),
            b: || bx(-2.0, -2.0, 0.0, 2.0, 2.0, 2.0),
            op: Unite,
            expect: Expect::Ok(32.0 + 3.0 * PI, 8, 0, 1),
        },
        Row {
            name: "plate_subtract_tilted_block",
            a: plate,
            b: tilted_block,
            op: Subtract,
            expect: Expect::Ok(160.0 - tilted_in_plate(), 11, 0, 1),
        },
        Row {
            name: "plate_unite_tilted_block",
            a: plate,
            b: tilted_block,
            op: Unite,
            expect: Expect::Ok(160.0 + tilt_vol - tilted_in_plate(), 11, 0, 1),
        },
        Row {
            name: "plate_subtract_tilted_cylinder",
            a: plate,
            b: || {
                cyl_in(
                    &frame(v3(5.0, 4.0, -1.0), v3(0.3, 0.1, 1.0), v3(1.0, 0.0, 0.0)),
                    1.0,
                    4.0,
                )
            },
            op: Subtract,
            // Oblique hole: two elliptical rims; V = 160 − π r² t / cos θ
            // with cos θ = 1/√1.1 (axis (0.3, 0.1, 1)).
            expect: Expect::Ok(160.0 - core::f64::consts::TAU * 1.1f64.sqrt(), 7, 1, 1),
        },
        Row {
            name: "cross_drilled_plate_subtract_vertical_hole",
            a: || {
                run(
                    &plate(),
                    &cyl_in(
                        &frame(v3(-1.0, 4.0, 1.0), v3(1.0, 0.0, 0.0), v3(0.0, 1.0, 0.0)),
                        0.5,
                        12.0,
                    ),
                    Subtract,
                )
                .unwrap()
            },
            b: || cyl(5.0, 4.0, -1.0, 0.4, 4.0),
            op: Subtract,
            // The hole crosses the bore in intersection curves: V = 160 −
            // 2.5π − 0.32π + (4r² ∫ cos²θ √(R² − r² sin²θ) dθ over [0, π],
            // R = 0.5, r = 0.4).
            expect: Expect::Ok(151.5990103524899, 9, 3, 1),
        },
        Row {
            name: "hex_subtract_center_hole",
            a: || hex(2.0),
            b: || cyl(0.0, 0.0, -1.0, 0.5, 4.0),
            op: Subtract,
            expect: Expect::Ok(12.0 * sqrt3() - 0.5 * PI, 9, 1, 1),
        },
        Row {
            name: "hex_intersect_larger_cylinder",
            a: || hex(2.0),
            b: || cyl(0.0, 0.0, -1.0, 3.0, 4.0),
            op: Intersect,
            expect: Expect::Ok(12.0 * sqrt3(), 8, 0, 1),
        },
        Row {
            name: "hex_intersect_corner_cutting_cylinder",
            a: || hex(2.0),
            b: || cyl(0.0, 0.0, -1.0, 1.9, 4.0),
            op: Intersect,
            expect: Expect::Ok(hex_cut, 14, 0, 1),
        },
        Row {
            name: "slot_subtract_coaxial_end_hole",
            a: || stadium(0.0, 0.0, 0.0, 2.0),
            b: || cyl(4.0, 1.0, -1.0, 0.5, 4.0),
            op: Subtract,
            expect: Expect::Ok(2.0 * (8.0 + PI) - 0.5 * PI, 7, 1, 1),
        },
        Row {
            name: "slot_subtract_half",
            a: || stadium(0.0, 0.0, 0.0, 2.0),
            b: || bx(2.0, -1.0, -1.0, 10.0, 3.0, 3.0),
            op: Subtract,
            expect: Expect::Ok(2.0 * (2.0 * 2.0 + 0.5 * PI), 6, 0, 1),
        },
        Row {
            name: "plate_subtract_through_slot_cut",
            a: plate,
            b: || stadium(3.0, 3.0, -1.0, 4.0),
            op: Subtract,
            expect: Expect::Ok(160.0 - 2.0 * (8.0 + PI), 10, 1, 1),
        },
        Row {
            name: "slot_unite_flush_side_block",
            a: || stadium(0.0, 0.0, 0.0, 2.0),
            b: || bx(1.0, 2.0, 0.0, 3.0, 3.0, 2.0),
            op: Unite,
            expect: Expect::Ok(2.0 * (8.0 + PI) + 4.0, 10, 0, 1),
        },
        Row {
            name: "block_subtract_identical",
            a: || bx(0.0, 0.0, 0.0, 2.0, 2.0, 2.0),
            b: || bx(0.0, 0.0, 0.0, 2.0, 2.0, 2.0),
            op: Subtract,
            expect: Expect::Ok(0.0, 0, 0, 0),
        },
        Row {
            name: "block_unite_identical",
            a: || bx(0.0, 0.0, 0.0, 2.0, 2.0, 2.0),
            b: || bx(0.0, 0.0, 0.0, 2.0, 2.0, 2.0),
            op: Unite,
            expect: Expect::Ok(8.0, 6, 0, 1),
        },
        Row {
            name: "block_intersect_disjoint",
            a: || bx(0.0, 0.0, 0.0, 1.0, 1.0, 1.0),
            b: || bx(3.0, 0.0, 0.0, 4.0, 1.0, 1.0),
            op: Intersect,
            expect: Expect::Ok(0.0, 0, 0, 0),
        },
        Row {
            name: "block_unite_disjoint",
            a: || bx(0.0, 0.0, 0.0, 1.0, 1.0, 1.0),
            b: || bx(3.0, 0.0, 0.0, 4.0, 1.0, 1.0),
            op: Unite,
            expect: Expect::Ok(2.0, 12, 0, 2),
        },
        Row {
            name: "block_subtract_interior_block",
            a: || bx(0.0, 0.0, 0.0, 4.0, 4.0, 4.0),
            b: || bx(1.0, 1.0, 1.0, 2.0, 2.0, 2.0),
            op: Subtract,
            expect: Expect::Ok(63.0, 12, 0, 1),
        },
        Row {
            name: "blocks_touching_along_edge_unite",
            a: || bx(0.0, 0.0, 0.0, 1.0, 1.0, 1.0),
            b: || bx(1.0, 1.0, 0.0, 2.0, 2.0, 1.0),
            op: Unite,
            expect: Expect::Refuse("non-manifold"),
        },
        Row {
            name: "blocks_sharing_face_unite",
            a: || bx(0.0, 0.0, 0.0, 2.0, 2.0, 2.0),
            b: || bx(2.0, 0.0, 0.0, 4.0, 2.0, 2.0),
            op: Unite,
            expect: Expect::Ok(16.0, 6, 0, 1),
        },
    ]
}

fn rel_close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * b.abs().max(1.0)
}

/// Assert a successful result against an expectation; returns a message
/// on mismatch.
pub fn check(
    name: &str,
    r: &Brep,
    vol_e: f64,
    faces: usize,
    genus: i64,
    solids: usize,
) -> Result<(), String> {
    let v = vol(r);
    let shells_n = shells(r);
    let mut err = Vec::new();
    if !rel_close(v, vol_e) {
        err.push(format!("volume {v} expected {vol_e}"));
    }
    if r.faces.len() != faces {
        err.push(format!("faces {} expected {faces}", r.faces.len()));
    }
    if r.solids.len() != solids {
        err.push(format!("solids {} expected {solids}", r.solids.len()));
    }
    if euler(r) != 2 * (shells_n - genus) {
        err.push(format!(
            "euler {} expected {}",
            euler(r),
            2 * (shells_n - genus)
        ));
    }
    if let Err(e) = validate(r) {
        err.push(format!("invalid {e:?}"));
    }
    if err.is_empty() {
        Ok(())
    } else {
        Err(format!("{name}: {}", err.join("; ")))
    }
}

#[test]
fn capability_matrix() {
    let mut failures = Vec::new();
    assert_eq!(rows().len(), 44);
    for row in rows() {
        let (a, b) = ((row.a)(), (row.b)());
        match (run(&a, &b, row.op), &row.expect) {
            (Ok(r), Expect::Ok(v, f, g, s)) => {
                if let Err(e) = check(row.name, &r, *v, *f, *g, *s) {
                    failures.push(e);
                }
            }
            (Err(e), Expect::Refuse(cat)) if category(&e) == *cat => {}
            (Ok(r), Expect::Refuse(cat)) => failures.push(format!(
                "{}: expected {cat} refusal, got volume {}",
                row.name,
                vol(&r)
            )),
            (Err(e), _) => failures.push(format!("{}: refused {e}", row.name)),
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

#[test]
fn set_algebra_identities() {
    let mut checked = 0;
    let mut failures = Vec::new();
    for row in rows() {
        let (a, b) = ((row.a)(), (row.b)());
        let (Ok(u), Ok(s), Ok(i)) = (
            run(&a, &b, Unite),
            run(&a, &b, Subtract),
            run(&a, &b, Intersect),
        ) else {
            continue;
        };
        checked += 1;
        let (va, vb) = (vol(&a), vol(&b));
        let (vu, vs, vi) = (vol(&u), vol(&s), vol(&i));
        let tol = 1e-9 * (va + vb).max(1.0);
        if (vu - (va + vb - vi)).abs() > tol {
            failures.push(format!("{}: union {vu} vs {}", row.name, va + vb - vi));
        }
        if (vs - (va - vi)).abs() > tol {
            failures.push(format!("{}: difference {vs} vs {}", row.name, va - vi));
        }
        for (op, r) in [(Unite, &u), (Intersect, &i)] {
            match run(&b, &a, op) {
                Ok(c) => {
                    if (vol(&c) - vol(r)).abs() > tol
                        || (area(&c) - area(r)).abs() > tol
                        || c.faces.len() != r.faces.len()
                    {
                        failures.push(format!("{}: {op:?} not commutative", row.name));
                    }
                }
                Err(e) => failures.push(format!("{}: commuted {op:?} refused {e}", row.name)),
            }
        }
        match run(&s, &i, Unite) {
            Ok(rec) => {
                if (vol(&rec) - va).abs() > tol {
                    failures.push(format!(
                        "{}: (A−B)∪(A∩B) volume {} vs {va}",
                        row.name,
                        vol(&rec)
                    ));
                }
            }
            Err(e) => failures.push(format!("{}: (A−B)∪(A∩B) refused {e}", row.name)),
        }
    }
    assert!(checked >= 25, "only {checked} rows checked");
    assert!(failures.is_empty(), "{failures:#?}");
}
