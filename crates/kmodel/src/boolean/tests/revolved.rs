//! Spheres, cones, tori and elliptical edges against closed forms.
//!
//! Every case runs in the world frame and in a general (tilted, offset)
//! frame. Results must pass the engine's validator and `check_brep`, carry
//! the expected face, solid and shell counts and Euler characteristic, and
//! match the closed-form volume (and area where one exists) exactly up to
//! rounding (measure integrates every class in closed form).

use super::fixtures::*;
use super::occt::category;
use crate::boolean::validate::validate;
use crate::boolean::{BoolOp, BooleanError, boolean, point_in_brep};
use crate::brep::{Brep, EdgeSpan};
use BoolOp::{Intersect, Subtract, Unite};
use kcore::math::atan2;
use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::vec::Vec3;
use std::f64::consts::{PI, TAU};

/// The two frames every case runs in.
pub(super) fn frames() -> [(&'static str, Frame); 2] {
    [
        ("world", world_at(v3(0.0, 0.0, 0.0))),
        (
            "tilted",
            frame(v3(0.3, -0.2, 0.1), v3(0.36, 0.48, 0.8), v3(0.8, -0.6, 0.0)),
        ),
    ]
}

/// Primitives placed in local coordinates of a frame.
pub(super) struct In(pub(super) Frame);

impl In {
    pub(super) fn p(&self, x: f64, y: f64, z: f64) -> Vec3 {
        self.0.point_at(x, y, z)
    }
    pub(super) fn d(&self, x: f64, y: f64, z: f64) -> Vec3 {
        self.0.x() * x + self.0.y() * y + self.0.z() * z
    }
    /// Frame at a local point with local axis `z`.
    pub(super) fn at(&self, o: [f64; 3], z: [f64; 3]) -> Frame {
        let zd = self.d(z[0], z[1], z[2]);
        let hint = if z[0].abs() < 0.9 {
            self.0.x()
        } else {
            self.0.y()
        };
        frame(self.p(o[0], o[1], o[2]), zd, hint)
    }
    /// Box `[x0,x1]×[y0,y1]×[z0,z1]` in local coordinates.
    pub(super) fn block(&self, lo: [f64; 3], hi: [f64; 3]) -> Brep {
        let f = frame(self.p(lo[0], lo[1], lo[2]), self.0.z(), self.0.x());
        block_in(&f, hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2])
    }
    pub(super) fn sphere(&self, c: [f64; 3], r: f64) -> Brep {
        crate::build::sphere(&self.at(c, [0.0, 0.0, 1.0]), r).unwrap()
    }
    pub(super) fn cyl(&self, base: [f64; 3], axis: [f64; 3], r: f64, h: f64) -> Brep {
        cyl_in(&self.at(base, axis), r, h)
    }
    pub(super) fn cone(&self, base: [f64; 3], axis: [f64; 3], rb: f64, rt: f64, h: f64) -> Brep {
        crate::build::cone(&self.at(base, axis), rb, rt, h).unwrap()
    }
    pub(super) fn torus(&self, c: [f64; 3], axis: [f64; 3], big: f64, small: f64) -> Brep {
        crate::build::torus(&self.at(c, axis), big, small).unwrap()
    }
}

pub(super) fn asin(x: f64) -> f64 {
    atan2(x, (1.0 - x * x).max(0.0).sqrt())
}

fn pow15(x: f64) -> f64 {
    x * x.sqrt()
}

fn acos(x: f64) -> f64 {
    atan2((1.0 - x * x).max(0.0).sqrt(), x)
}

/// Expected properties of a result.
pub(super) struct Want {
    pub(super) vol: f64,
    pub(super) area: Option<f64>,
    pub(super) faces: usize,
    pub(super) solids: usize,
    /// Total shells (outer + cavities).
    pub(super) shells: i64,
    /// Genus sum, for the Euler check (`None` skips it).
    pub(super) genus: Option<i64>,
}

pub(super) fn want(vol: f64, area: Option<f64>, faces: usize, genus: i64) -> Want {
    Want {
        vol,
        area,
        faces,
        solids: 1,
        shells: 1,
        genus: Some(genus),
    }
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * b.abs().max(1.0)
}

pub(super) fn check(name: &str, r: &Result<Brep, BooleanError>, w: &Want) {
    check_grid(name, r, w, 80);
}

/// [`check`] with an `n × n` quadrature grid (coarser grids keep many
/// cases cheap; the exact comparison does not depend on it).
pub(super) fn check_grid(name: &str, r: &Result<Brep, BooleanError>, w: &Want, n: usize) {
    let r = match r {
        Ok(r) => r,
        Err(e) => panic!("{name}: refused {e}"),
    };
    validate(r).unwrap_or_else(|e| panic!("{name}: invalid {e:?}"));
    crate::check::check_brep(r, Tolerances::default())
        .unwrap_or_else(|e| panic!("{name}: check_brep {e:?}"));
    let v = vol(r);
    assert!(close(v, w.vol), "{name}: volume {v} expected {}", w.vol);
    if let Some(a) = w.area {
        let got = area(r);
        assert!(close(got, a), "{name}: area {got} expected {a}");
    }
    assert_eq!(r.faces.len(), w.faces, "{name}: faces");
    assert_eq!(r.solids.len(), w.solids, "{name}: solids");
    assert_eq!(shells(r), w.shells, "{name}: shells");
    if let Some(g) = w.genus {
        assert_eq!(euler(r), 2 * (w.shells - g), "{name}: euler");
    }
    // Independent of measure: a coarse line quadrature of the engine's own
    // point location agrees with the closed form. It guards against gross
    // membership or orientation errors; the exact comparison is above.
    let q = qvol(r, n);
    assert!(
        (q - w.vol).abs() <= 2e-2 * w.vol.max(1.0),
        "{name}: quadrature {q} vs {}",
        w.vol
    );
}

pub(super) fn each(name: &str, case: impl Fn(&In) -> Result<Brep, BooleanError>, w: &Want) {
    for (fname, f) in frames() {
        check(&format!("{name}/{fname}"), &case(&In(f)), w);
    }
}

pub(super) fn ball(r: f64) -> f64 {
    4.0 / 3.0 * PI * r * r * r
}

/// Cap of height `h` on a sphere of radius `r`: `πh²(3r − h)/3`.
fn cap(r: f64, h: f64) -> f64 {
    PI * h * h * (3.0 * r - h) / 3.0
}

/// Frustum volume `πh(a² + ab + b²)/3`.
fn frustum(a: f64, b: f64, h: f64) -> f64 {
    PI * h * (a * a + a * b + b * b) / 3.0
}

#[test]
fn sphere_against_blocks() {
    let r = 1.3;
    // Contained: the whole sphere, one face without loops.
    each(
        "sphere_in_block",
        |c| {
            boolean(
                &c.sphere([0.0; 3], r),
                &c.block([-2.0; 3], [2.0; 3]),
                Intersect,
            )
        },
        &want(ball(r), Some(4.0 * PI * r * r), 1, 0),
    );
    // Cap removed by a half-space z ≥ 0.4: h = 0.9; the cut disc has
    // radius² = r² − 0.4².
    let h = 0.9;
    each(
        "sphere_cap",
        |c| {
            boolean(
                &c.sphere([0.0; 3], r),
                &c.block([-2.0, -2.0, 0.4], [2.0, 2.0, 3.0]),
                Subtract,
            )
        },
        &want(
            ball(r) - cap(r, h),
            Some(4.0 * PI * r * r - 2.0 * PI * r * h + PI * (r * r - 0.16)),
            2,
            0,
        ),
    );
    // Zone between z = −0.5 and z = 0.8: V = π[r²z − z³/3], lateral area
    // 2πr(z₂ − z₁).
    let zone = |z: f64| PI * (r * r * z - z * z * z / 3.0);
    each(
        "sphere_zone",
        |c| {
            boolean(
                &c.sphere([0.0; 3], r),
                &c.block([-2.0, -2.0, -0.5], [2.0, 2.0, 0.8]),
                Intersect,
            )
        },
        &want(
            zone(0.8) - zone(-0.5),
            Some(2.0 * PI * r * (0.8 + 0.5) + PI * (r * r - 0.25) + PI * (r * r - 0.64)),
            3,
            0,
        ),
    );
    // Cube [−1, 1]³: six disjoint caps of height 0.3 removed (r < √2).
    each(
        "sphere_six_caps",
        |c| {
            boolean(
                &c.sphere([0.0; 3], r),
                &c.block([-1.0; 3], [1.0; 3]),
                Intersect,
            )
        },
        &want(
            ball(r) - 6.0 * cap(r, r - 1.0),
            Some(4.0 * PI * r * r - 6.0 * 2.0 * PI * r * (r - 1.0) + 6.0 * PI * (r * r - 1.0)),
            7,
            0,
        ),
    );
}

#[test]
fn sphere_cutting_cube_edges() {
    // r = 1.6 with the cube [−1, 1]³: the sphere crosses every cube edge
    // (√2 < r < √3), so the cube's corners stick out. Each cube face keeps
    // a disc of radius √(r² − 1) clipped by its four edges, and the sphere
    // face splits into eight corner triangles. No elementary closed form:
    // the volume is pinned by the line quadrature (in `check`) and by the
    // set identity |A ∩ B| = |A| + |B| − |A ∪ B|.
    for (fname, f) in frames() {
        let c = In(f);
        let s = c.sphere([0.0; 3], 1.6);
        let b = c.block([-1.0; 3], [1.0; 3]);
        let i = boolean(&s, &b, Intersect).unwrap();
        let u = boolean(&s, &b, Unite).unwrap();
        let d = boolean(&b, &s, Subtract).unwrap();
        for (n, r) in [("i", &i), ("u", &u), ("d", &d)] {
            validate(r).unwrap_or_else(|e| panic!("{fname}/{n}: {e:?}"));
            crate::check::check_brep(r, Tolerances::default()).unwrap();
        }
        assert!(close(vol(&i), ball(1.6) + 8.0 - vol(&u)), "{fname}");
        assert!(close(vol(&d), 8.0 - vol(&i)), "{fname}");
        // Six clipped discs and eight spherical triangles.
        assert_eq!(i.faces.len(), 14, "{fname}");
        assert_eq!(d.solids.len(), 8, "{fname}: eight corners");
        assert_eq!(euler(&i), 2);
        let q = qvol(&i, 80);
        assert!((q - vol(&i)).abs() < 5e-3 * vol(&i), "{fname}: {q}");
    }
}

#[test]
fn sphere_with_cylinders_and_spheres() {
    // Napkin ring: V = (4/3)π(R² − r²)^{3/2}, independent of R for fixed
    // height; band of height H = 2√(R² − r²) on the sphere (2πR·H) and the
    // bore (2πr·H).
    let (big, small): (f64, f64) = (1.3, 0.5);
    let hh = 2.0 * (big * big - small * small).sqrt();
    each(
        "napkin_ring",
        |c| {
            boolean(
                &c.sphere([0.0; 3], big),
                &c.cyl([0.0, 0.0, -2.0], [0.0, 0.0, 1.0], small, 4.0),
                Subtract,
            )
        },
        &want(
            4.0 / 3.0 * PI * pow15(big * big - small * small),
            Some(2.0 * PI * big * hh + 2.0 * PI * small * hh),
            2,
            1,
        ),
    );
    // Two unit spheres 1.2 apart: lens V = π(4R + d)(2R − d)²/12, two caps
    // of height R − d/2.
    let d = 1.2;
    let lens = PI * (4.0 + d) * (2.0 - d) * (2.0 - d) / 12.0;
    let hcap = 1.0 - d / 2.0;
    each(
        "sphere_lens",
        |c| {
            boolean(
                &c.sphere([0.0; 3], 1.0),
                &c.sphere([d, 0.0, 0.0], 1.0),
                Intersect,
            )
        },
        &want(lens, Some(2.0 * 2.0 * PI * hcap), 2, 0),
    );
    each(
        "sphere_pair_union",
        |c| {
            boolean(
                &c.sphere([0.0; 3], 1.0),
                &c.sphere([d, 0.0, 0.0], 1.0),
                Unite,
            )
        },
        &want(
            2.0 * ball(1.0) - lens,
            Some(2.0 * (4.0 * PI - 2.0 * PI * hcap)),
            2,
            0,
        ),
    );
    // Off-centre nested sphere: a cavity shell; V = 4/3π(R³ − r³).
    each(
        "sphere_cavity",
        |c| {
            boolean(
                &c.sphere([0.0; 3], 1.3),
                &c.sphere([0.2, 0.1, 0.0], 0.6),
                Subtract,
            )
        },
        &Want {
            vol: ball(1.3) - ball(0.6),
            area: Some(4.0 * PI * (1.69 + 0.36)),
            faces: 2,
            solids: 1,
            shells: 2,
            genus: Some(0),
        },
    );
}

#[test]
fn frustum_with_cylinder_and_planes() {
    // Frustum r 1.2 → 0.6 over h = 2: ρ(z) = 1.2 − 0.3z. Coaxial cylinder
    // r = 0.8 over z ∈ [−0.5, 2.5] meets the cone at z = 4/3.
    let (rb, rt, h, rc) = (1.2, 0.6, 2.0, 0.8);
    let vf = frustum(rb, rt, h);
    let vc = PI * rc * rc * 3.0;
    let zm = 4.0 / 3.0;
    let vi = PI * rc * rc * zm + frustum(rc, rt, h - zm);
    let fr = |c: &In| c.cone([0.0; 3], [0.0, 0.0, 1.0], rb, rt, h);
    let cy = |c: &In| c.cyl([0.0, 0.0, -0.5], [0.0, 0.0, 1.0], rc, 3.0);
    each(
        "frustum_cyl_intersect",
        |c| boolean(&fr(c), &cy(c), Intersect),
        &want(vi, None, 4, 0),
    );
    each(
        "frustum_cyl_unite",
        |c| boolean(&fr(c), &cy(c), Unite),
        &want(vf + vc - vi, None, 6, 0),
    );
    each(
        "frustum_cyl_subtract",
        |c| boolean(&fr(c), &cy(c), Subtract),
        &want(vf - vi, None, 3, 1),
    );
    // Half frustum by the plane x = 0 through the axis: V = V_f / 2;
    // faces: half cone, two half discs, the cut plane.
    each(
        "frustum_half",
        |c| {
            boolean(
                &fr(c),
                &c.block([0.0, -2.0, -1.0], [2.0, 2.0, 3.0]),
                Intersect,
            )
        },
        &want(vf / 2.0, None, 4, 0),
    );
    // Slab z ∈ [0.5, 1.5]: radii 1.05 → 0.75.
    each(
        "frustum_slab",
        |c| {
            boolean(
                &fr(c),
                &c.block([-2.0, -2.0, 0.5], [2.0, 2.0, 1.5]),
                Intersect,
            )
        },
        &want(frustum(1.05, 0.75, 1.0), None, 3, 0),
    );
}

#[test]
fn frustum_oblique_cut_is_an_ellipse() {
    // The cone ρ = 0.3(4 − z) has its apex at z = 4. The plane through
    // (0, 0, 1) with normal n = (sin φ, 0, cos φ), φ = 0.3, meets the cone
    // in an ellipse (only the conical face is cut). Above the plane the
    // apex cone is an oblique cone over that ellipse: V = πab·H/3 with H
    // the apex–plane distance; its part above z = 2 is the small cone
    // π·0.6²·2/3. Semi-axes: the vertices lie on the generators x = ±0.3w
    // (w = 4 − z) in the xz plane; b² = ρ(z_c)² − x_c² at the centre.
    let phi: f64 = 0.3;
    let (s, co) = kcore::math::sincos(phi);
    // Points (x, z) on generators x = k·0.3(4 − z) with s·x + co·(z − 1) = 0.
    let vert = |k: f64| {
        let z = (co - s * k * 1.2) / (co - s * k * 0.3);
        (k * 0.3 * (4.0 - z), z)
    };
    let (p1, p2) = (vert(1.0), vert(-1.0));
    let a = 0.5 * ((p1.0 - p2.0).powi(2) + (p1.1 - p2.1).powi(2)).sqrt();
    let (xc, zc) = (0.5 * (p1.0 + p2.0), 0.5 * (p1.1 + p2.1));
    let b = ((0.3 * (4.0 - zc)).powi(2) - xc * xc).sqrt();
    let hd = co * 3.0; // distance from (0,0,4) to the plane
    let above = PI * a * b * hd / 3.0 - PI * 0.36 * 2.0 / 3.0;
    let vf = frustum(1.2, 0.6, 2.0);
    for (fname, f) in frames() {
        let c = In(f);
        let fr = c.cone([0.0; 3], [0.0, 0.0, 1.0], 1.2, 0.6, 2.0);
        // Half-space above the plane: a big block in the plane's frame.
        let pf = frame(c.p(0.0, 0.0, 1.0), c.d(s, 0.0, co), c.d(co, 0.0, -s));
        let hs = block_in(
            &frame(pf.point_at(-4.0, -4.0, 0.0), pf.z(), pf.x()),
            8.0,
            8.0,
            6.0,
        );
        let below = boolean(&fr, &hs, Subtract);
        check(
            &format!("frustum_oblique_below/{fname}"),
            &below,
            &want(vf - above, None, 3, 0),
        );
        let r = below.unwrap();
        assert!(
            r.curves
                .iter()
                .any(|c| matches!(c, crate::brep::BrepCurve::Ellipse(_))),
            "{fname}: elliptical edge"
        );
        check(
            &format!("frustum_oblique_above/{fname}"),
            &boolean(&fr, &hs, Intersect),
            &want(above, None, 3, 0),
        );
    }
}

#[test]
fn torus_cuts() {
    let (big, small) = (2.0, 0.5);
    let full = 2.0 * PI * PI * big * small * small;
    let to = |c: &In| c.torus([0.0; 3], [0.0, 0.0, 1.0], big, small);
    // Slab z ∈ [−0.2, 0.3]: V = 2πR·(disc segment area between the
    // planes) by Pappus; the segment is [z√(r² − z²) + r² asin(z/r)].
    let seg = |z: f64| z * (small * small - z * z).sqrt() + small * small * asin(z / small);
    each(
        "torus_slab",
        |c| {
            boolean(
                &to(c),
                &c.block([-3.0, -3.0, -0.2], [3.0, 3.0, 0.3]),
                Intersect,
            )
        },
        &want(2.0 * PI * big * (seg(0.3) - seg(-0.2)), None, 4, 1),
    );
    // Plane x = 0 contains the axis: half torus, V = π²Rr²; area half the
    // torus (2π²Rr) plus two tube discs.
    each(
        "torus_half",
        |c| {
            boolean(
                &to(c),
                &c.block([0.0, -3.0, -1.0], [3.0, 3.0, 1.0]),
                Intersect,
            )
        },
        &want(
            full / 2.0,
            Some(2.0 * PI * PI * big * small + 2.0 * PI * small * small),
            3,
            0,
        ),
    );
    // Coaxial cylinder ρ = R removes the inner half of the tube: Pappus
    // with the half disc's centroid at R + 4r/(3π).
    each(
        "torus_minus_cylinder",
        |c| {
            boolean(
                &to(c),
                &c.cyl([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], big, 2.0),
                Subtract,
            )
        },
        &want(
            PI * PI * big * small * small + 4.0 / 3.0 * PI * small.powi(3),
            None,
            2,
            1,
        ),
    );
    // Sphere |p| = S centred on the axis: in the meridian half plane the
    // region inside both is a lens of the tube disc (centre R, radius r)
    // and the disc of radius S, split by the radical line ρ₀ =
    // (S² − r² + R²)/(2R). V = 2π·(first moment about the axis), from the
    // S-disc segment beyond ρ₀ and the tube segment short of ρ₀.
    let sr = 2.0;
    let rho0 = (sr * sr - small * small + big * big) / (2.0 * big);
    let m1 = 2.0 / 3.0 * pow15(sr * sr - rho0 * rho0);
    let d2 = big - rho0;
    let a2 = small * small * acos(d2 / small) - d2 * (small * small - d2 * d2).sqrt();
    let m2 = big * a2 - 2.0 / 3.0 * pow15(small * small - d2 * d2);
    each(
        "torus_sphere_intersect",
        |c| boolean(&to(c), &c.sphere([0.0; 3], sr), Intersect),
        &want(2.0 * PI * (m1 + m2), None, 2, 1),
    );
}

#[test]
fn oblique_cuts_of_cylinders() {
    // Cylinder r = 1 over z ∈ [0, 4] cut by an oblique plane through the
    // axis point (0, 0, 2): by the cut's point symmetry V = πr²·2. The cut
    // face is an ellipse with semi-axes r/cos θ and r.
    let th: f64 = 0.4;
    let (s, co) = kcore::math::sincos(th);
    for (fname, f) in frames() {
        let c = In(f);
        let cy = c.cyl([0.0; 3], [0.0, 0.0, 1.0], 1.0, 4.0);
        let pf = frame(c.p(0.0, 0.0, 2.0), c.d(s, 0.0, co), c.d(co, 0.0, -s));
        let hs = block_in(
            &frame(pf.point_at(-3.0, -3.0, 0.0), pf.z(), pf.x()),
            6.0,
            6.0,
            5.0,
        );
        let ellipse_area = PI / co;
        check(
            &format!("cylinder_oblique/{fname}"),
            &boolean(&cy, &hs, Subtract),
            &want(2.0 * PI, Some(PI + ellipse_area + 2.0 * PI * 2.0), 3, 0),
        );
        // Oblique through hole in the 10 × 8 × 2 plate along (0.3, 0.1, 1):
        // V = 160 − πr²t/cos θ, cos θ = 1/√1.1.
        let plate = c.block([0.0; 3], [10.0, 8.0, 2.0]);
        let hole = c.cyl([4.7, 3.9, -1.0], [0.3, 0.1, 1.0], 1.0, 4.4);
        check(
            &format!("plate_oblique_hole/{fname}"),
            &boolean(&plate, &hole, Subtract),
            &want(160.0 - 2.0 * PI * 1.1f64.sqrt(), None, 7, 1),
        );
    }
}

#[test]
fn mixed_chain_feeds_results_back() {
    // Plate 10 × 8 × 2, then: dimple (−hemisphere), frustum boss, bore
    // through the boss, half-buried torus, the same bore again (coincident
    // supports, no change), trim x ≤ 9.5, and the full sphere back (fills
    // the dimple and adds the upper hemisphere).
    let vf = frustum(1.5, 0.8, 1.5);
    let bore = PI * 0.25 * 3.5;
    let torus_half = PI * PI * 0.8 * 0.09;
    let expect = 160.0 - 2.0 / 3.0 * PI + vf - bore + torus_half - 8.0 + 4.0 / 3.0 * PI;
    for (fname, f) in frames() {
        let c = In(f);
        let sph = c.sphere([2.0, 2.0, 2.0], 1.0);
        let boss = c.cone([7.0, 4.0, 2.0], [0.0, 0.0, 1.0], 1.5, 0.8, 1.5);
        let drill = c.cyl([7.0, 4.0, -1.0], [0.0, 0.0, 1.0], 0.5, 5.0);
        let ring = c.torus([2.0, 6.0, 2.0], [0.0, 0.0, 1.0], 0.8, 0.3);
        let trim = c.block([-1.0, -1.0, -1.0], [9.5, 9.0, 5.0]);
        let mut r = c.block([0.0; 3], [10.0, 8.0, 2.0]);
        let steps: [(&Brep, BoolOp); 7] = [
            (&sph, Subtract),
            (&boss, Unite),
            (&drill, Subtract),
            (&ring, Unite),
            (&drill, Subtract),
            (&trim, Intersect),
            (&sph, Unite),
        ];
        for (i, (b, op)) in steps.iter().enumerate() {
            r = boolean(&r, b, *op).unwrap_or_else(|e| panic!("{fname} step {i}: {e}"));
            validate(&r).unwrap_or_else(|e| panic!("{fname} step {i}: {e:?}"));
        }
        crate::check::check_brep(&r, Tolerances::default()).unwrap();
        assert!(close(vol(&r), expect), "{fname}: {} vs {expect}", vol(&r));
        let q = qvol(&r, 120);
        assert!(
            (q - expect).abs() < 2e-3 * expect,
            "{fname}: quadrature {q}"
        );
        // Point checks: bore empty, boss solid, torus top solid.
        let inside = |x, y, z| point_in_brep(&r, c.p(x, y, z)).unwrap();
        assert!(!inside(7.0, 4.0, 1.0));
        assert!(inside(7.0, 5.0, 2.5));
        assert!(inside(2.8, 6.0, 2.2));
        assert!(inside(2.0, 2.0, 2.9));
        assert!(!inside(9.7, 4.0, 1.0));
    }
}

#[test]
fn revolved_results_are_deterministic() {
    let c = In(frames()[1].1);
    let cases: Vec<(Brep, Brep, BoolOp)> = vec![
        (
            c.sphere([0.0; 3], 1.3),
            c.block([-1.0; 3], [1.0; 3]),
            Intersect,
        ),
        (
            c.cone([0.0; 3], [0.0, 0.0, 1.0], 1.2, 0.6, 2.0),
            c.cyl([0.0, 0.0, -0.5], [0.0, 0.0, 1.0], 0.8, 3.0),
            Unite,
        ),
        (
            c.torus([0.0; 3], [0.0, 0.0, 1.0], 2.0, 0.5),
            c.block([0.0, -3.0, -1.0], [3.0, 3.0, 1.0]),
            Subtract,
        ),
    ];
    for (a, b, op) in &cases {
        let r1 = boolean(a, b, *op).unwrap();
        let r2 = boolean(a, b, *op).unwrap();
        assert_eq!(r1, r2);
        assert_eq!(format!("{r1:?}"), format!("{r2:?}"));
    }
}

#[test]
fn corrupted_revolved_operands_are_typed_errors() {
    let c = In(frames()[0].1);
    let zone = boolean(
        &c.sphere([0.0; 3], 1.3),
        &c.block([-2.0, -2.0, -0.5], [2.0, 2.0, 0.8]),
        Intersect,
    )
    .unwrap();
    let plane_face = zone
        .faces
        .iter()
        .position(|f| {
            matches!(
                zone.surfaces[f.surface.0],
                crate::brep::BrepSurface::Plane(_)
            )
        })
        .unwrap();
    let sphere_face = zone
        .faces
        .iter()
        .position(|f| {
            matches!(
                zone.surfaces[f.surface.0],
                crate::brep::BrepSurface::Sphere(_)
            )
        })
        .unwrap();
    let mut bad: Vec<(&str, Brep)> = Vec::new();
    let mut m = |name: &'static str, f: &dyn Fn(&mut Brep)| {
        let mut b = zone.clone();
        f(&mut b);
        bad.push((name, b));
    };
    m("edge curve out of range", &|b| b.edges[0].curve.0 = 999);
    m("planar face without loops", &|b| {
        b.faces[plane_face].loops.clear()
    });
    m("sphere face loses a loop", &|b| {
        b.faces[sphere_face].loops.pop();
    });
    m("ring on a line", &|b| {
        let line = b.curves.len();
        b.curves.push(crate::brep::BrepCurve::Line(
            kgeom::curve::Line::new(v3(0.0, 0.0, 0.0), v3(1.0, 0.0, 0.0)).unwrap(),
        ));
        b.edges[0].curve.0 = line;
        assert!(matches!(b.edges[0].span, EdgeSpan::Ring));
    });
    m("shell face out of range", &|b| {
        b.solids[0].outer.faces.push(crate::brep::FaceIx(999))
    });
    m("inverted solid", &|b| {
        for f in &mut b.faces {
            f.sense = f.sense.flipped();
            for l in &mut f.loops {
                l.uses.reverse();
                for u in &mut l.uses {
                    u.sense = u.sense.flipped();
                }
            }
        }
    });
    let good = c.block([0.0; 3], [1.0; 3]);
    for (name, b) in &bad {
        for (x, y) in [(b, &good), (&good, b)] {
            match boolean(x, y, Unite) {
                Err(BooleanError::InvalidOperand { .. }) => {}
                other => panic!("{name}: expected InvalidOperand, got {other:?}"),
            }
        }
    }
}

/// Pairs that cross in no conic: all three results, against the shared
/// volume where it is a plain integral and inclusion–exclusion everywhere.
#[test]
fn pairs_crossing_outside_the_conics() {
    let mean = |f: &dyn Fn(f64) -> f64| {
        let n = 2000;
        (0..n)
            .map(|k| f(TAU * f64::from(k) / f64::from(n)))
            .sum::<f64>()
            / f64::from(n)
    };
    // Cylinders with crossing axes, radii 0.6 and 0.5: chord lengths.
    let cylinders = 2.0
        * TAU
        * 0.25
        * mean(&|t| {
            let (s, c) = kcore::math::sincos(t);
            c * c * (0.36 - 0.25 * s * s).sqrt()
        });
    // A cylinder of radius 0.5 at distance 0.4 from the centre of a ball of
    // radius 1.3: ∫ 2 √(R² − ρ²) over its disc, the radial integral by
    // Simpson's rule.
    let ball = TAU
        * mean(&|t| {
            let c = kcore::math::cos(t);
            let f = |q: f64| q * 2.0 * (1.69 - (q * q + 0.16 + 0.8 * q * c)).sqrt();
            let n = 200;
            let h = 0.5 / f64::from(n);
            (0..n)
                .map(|k| {
                    let a = h * f64::from(k);
                    (f(a) + 4.0 * f(a + 0.5 * h) + f(a + h)) * h / 6.0
                })
                .sum::<f64>()
        });
    for (fname, f) in frames() {
        let c = In(f);
        let cases: [(&str, Brep, Brep, Option<f64>); 4] = [
            (
                "crossing cylinders",
                c.cyl([0.0, 0.0, -2.0], [0.0, 0.0, 1.0], 0.6, 4.0),
                c.cyl([-2.0, 0.0, 0.3], [1.0, 0.0, 0.0], 0.5, 4.0),
                Some(cylinders),
            ),
            (
                "cylinder × sphere off centre",
                c.sphere([0.0; 3], 1.3),
                c.cyl([0.4, 0.0, -2.0], [0.0, 0.0, 1.0], 0.5, 4.0),
                Some(ball),
            ),
            (
                "plane × torus oblique",
                c.torus([0.0; 3], [0.0, 0.0, 1.0], 2.0, 0.5),
                {
                    let pf = c.at([0.0, 0.0, 0.1], [0.3, 0.0, 1.0]);
                    block_in(
                        &frame(pf.point_at(-4.0, -4.0, 0.0), pf.z(), pf.x()),
                        8.0,
                        8.0,
                        4.0,
                    )
                },
                None,
            ),
            (
                "plane × cone hyperbolic",
                c.cone([0.0; 3], [0.0, 0.0, 1.0], 1.2, 0.6, 2.0),
                c.block([0.5, -2.0, -1.0], [3.0, 2.0, 3.0]),
                None,
            ),
        ];
        for (name, a, b, shared) in &cases {
            let [u, s, i] = [Unite, Subtract, Intersect].map(|op| {
                let r = boolean(a, b, op).unwrap_or_else(|e| panic!("{fname}/{name}/{op:?}: {e}"));
                validate(&r).unwrap();
                vol(&r)
            });
            let (va, vb) = (vol(a), vol(b));
            let tol = 1e-9 * (va + vb);
            assert!((u + i - va - vb).abs() < tol, "{fname}/{name}: union");
            assert!((s + i - va).abs() < tol, "{fname}/{name}: difference");
            if let Some(shared) = shared {
                assert!((i - shared).abs() < tol, "{fname}/{name}: {i} {shared}");
            }
        }
    }
}

/// Tori against surfaces of revolution off their axis have no certified
/// intersection.
#[test]
fn uncertified_pairs_are_refused_with_a_type() {
    for (fname, f) in frames() {
        let c = In(f);
        let ring = c.torus([0.0; 3], [0.0, 0.0, 1.0], 2.0, 0.5);
        let tools = [
            c.cyl([2.0, 0.0, -1.0], [0.0, 0.0, 1.0], 0.2, 2.0),
            c.cone([2.0, 0.0, -1.0], [0.0, 0.0, 1.0], 0.3, 0.2, 2.0),
            c.torus([2.0, 0.0, 0.0], [0.0, 1.0, 0.0], 0.6, 0.2),
        ];
        for tool in &tools {
            for op in [Unite, Subtract, Intersect] {
                match boolean(&ring, tool, op) {
                    Err(e) => assert_eq!(category(&e), "non-representable", "{fname}/{op:?}: {e}"),
                    Ok(_) => panic!("{fname}/{op:?}: expected a refusal"),
                }
            }
        }
    }
}
