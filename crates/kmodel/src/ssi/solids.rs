//! Hand-built solids with intersection-curve edges: test fixtures.
//!
//! Every solid is assembled from [`super::components`] and explicit
//! topology, not by any modelling operation, and carries mass properties
//! computed here by quadrature of its set-theoretic definition (never the
//! kernel's integrator). They are what an operation producing the same
//! solids has to reproduce.
//!
//! Each constructor takes a placement; dimensions are in its coordinates.
//! Use orientation is derived from finite-difference surface normals and a
//! stated direction into the face, so it does not depend on the kernel's
//! orientation logic either.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use kcore::math::{cos, sin, sincos};
use kgeom::curve::{Circle, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
use kgeom::vec::{Point3, Vec3};
use ktopo::entity::Sense;

use super::tests::support::{gauss_legendre, normal};
use super::{Component, SsiCurve, components, query};
use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, BrepVertex,
    CurveIx, EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};

/// Mass properties by quadrature: volume, boundary area, centroid, and the
/// second moments `∫ (x − c)_i (x − c)_j dV` about the centroid.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Mass {
    pub volume: f64,
    pub area: f64,
    pub centroid: Vec3,
    pub central: [[f64; 3]; 3],
}

/// A fixture: a form and its independent mass properties.
#[derive(Debug, Clone)]
pub(crate) struct Solid {
    pub name: &'static str,
    pub brep: Brep,
    pub mass: Mass,
}

/// Weighted points of a volume quadrature, reduced to raw moments.
#[derive(Debug, Clone, Copy, Default)]
struct Moments {
    volume: f64,
    first: [f64; 3],
    second: [[f64; 3]; 3],
}

impl Moments {
    fn add(&mut self, weight: f64, p: [f64; 3]) {
        self.volume += weight;
        for i in 0..3 {
            self.first[i] += weight * p[i];
            for j in 0..3 {
                self.second[i][j] += weight * p[i] * p[j];
            }
        }
    }

    /// `self` with `other`'s region removed.
    fn without(mut self, other: &Moments) -> Moments {
        self.volume -= other.volume;
        for i in 0..3 {
            self.first[i] -= other.first[i];
            for j in 0..3 {
                self.second[i][j] -= other.second[i][j];
            }
        }
        self
    }

    /// A body symmetric about every coordinate plane.
    fn symmetric(volume: f64, second: [f64; 3]) -> Moments {
        let mut out = Moments {
            volume,
            ..Moments::default()
        };
        for (i, value) in second.into_iter().enumerate() {
            out.second[i][i] = value;
        }
        out
    }

    /// The properties in world coordinates of a body placed by `place`.
    fn placed(&self, area: f64, place: &Frame) -> Mass {
        let c = self.first.map(|m| m / self.volume);
        let axes = [place.x(), place.y(), place.z()].map(Vec3::to_array);
        let mut central = [[0.0; 3]; 3];
        for (i, row) in central.iter_mut().enumerate() {
            for (j, value) in row.iter_mut().enumerate() {
                for a in 0..3 {
                    for b in 0..3 {
                        let local = self.second[a][b] - self.volume * c[a] * c[b];
                        *value += axes[a][i] * local * axes[b][j];
                    }
                }
            }
        }
        Mass {
            volume: self.volume,
            area,
            centroid: place.point_at(c[0], c[1], c[2]),
            central,
        }
    }
}

/// Gauss–Legendre nodes per direction. Every integrand below is analytic on
/// its (transformed) interval; 40 nodes agree with 28 to `1e-13` relative
/// ([`tests::the_quadratures_have_converged`]).
const NODES: usize = 40;

/// Quadrature rules of the oracles.
struct Rule(Vec<(f64, f64)>);

impl Rule {
    fn of(nodes: usize) -> Rule {
        Rule(gauss_legendre(nodes))
    }

    /// `(x, weight)` for `∫_a^b`, in `panels` equal panels.
    fn on(&self, a: f64, b: f64, panels: u32) -> Vec<(f64, f64)> {
        let h = (b - a) / f64::from(panels);
        (0..panels)
            .flat_map(|k| {
                let mid = a + h * (f64::from(k) + 0.5);
                self.0
                    .iter()
                    .map(move |&(x, w)| (mid + 0.5 * h * x, 0.5 * h * w))
            })
            .collect()
    }

    /// `(x, weight)` for `∫_a^b` of a function with square-root behaviour at
    /// both ends: `x = mid + half·sin φ`.
    fn roots(&self, a: f64, b: f64, panels: u32) -> Vec<(f64, f64)> {
        let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
        self.on(-FRAC_PI_2, FRAC_PI_2, panels)
            .into_iter()
            .map(|(phi, w)| (mid + half * sin(phi), w * half * cos(phi)))
            .collect()
    }

    /// `(θ, weight)` of the trapezoid rule over a full turn.
    fn turn(&self) -> Vec<(f64, f64)> {
        let n = 8 * self.0.len();
        let h = TAU / n as f64;
        (0..n).map(|k| (h * k as f64, h)).collect()
    }
}

/// Assembles a form from local coordinates.
struct Builder<'a> {
    place: &'a Frame,
    brep: Brep,
}

/// One boundary use of a face: the edge, the outward normal of the solid on
/// that face and a direction into the face, both at the edge's middle.
type Side<'a> = (
    EdgeIx,
    &'a dyn Fn(Point3) -> Vec3,
    &'a dyn Fn(Point3) -> Vec3,
);

impl<'a> Builder<'a> {
    fn new(place: &'a Frame) -> Self {
        Builder {
            place,
            brep: Brep::default(),
        }
    }

    fn dir(&self, v: [f64; 3]) -> Vec3 {
        self.place.x() * v[0] + self.place.y() * v[1] + self.place.z() * v[2]
    }

    fn frame(&self, o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
        let origin = self.place.point_at(o[0], o[1], o[2]);
        Frame::new(origin, self.dir(z), self.dir(x)).unwrap()
    }

    fn surface(&mut self, surface: BrepSurface) -> SurfaceIx {
        self.brep.surfaces.push(surface);
        SurfaceIx(self.brep.surfaces.len() - 1)
    }

    fn vertex(&mut self, p: [f64; 3]) -> VertexIx {
        let point = self.place.point_at(p[0], p[1], p[2]);
        self.brep.vertices.push(BrepVertex {
            point,
            source: None,
        });
        VertexIx(self.brep.vertices.len() - 1)
    }

    fn edge(&mut self, curve: BrepCurve, span: EdgeSpan) -> EdgeIx {
        self.brep.curves.push(curve);
        self.brep.edges.push(BrepEdge {
            curve: CurveIx(self.brep.curves.len() - 1),
            span,
            sources: Vec::new(),
        });
        EdgeIx(self.brep.edges.len() - 1)
    }

    fn segment(&mut self, a: VertexIx, b: VertexIx) -> EdgeIx {
        let (p, q) = (self.brep.vertices[a.0].point, self.brep.vertices[b.0].point);
        let line = Line::new(p, q - p).unwrap();
        let range = (0.0, (q - p).norm());
        self.edge(
            BrepCurve::Line(line),
            EdgeSpan::Bounded {
                range,
                vertices: [a, b],
            },
        )
    }

    /// The arc of an intersection curve between two vertices that passes
    /// nearest `through`.
    fn arc(&mut self, curve: SsiCurve, ends: [VertexIx; 2], through: [f64; 3]) -> EdgeIx {
        let at = |v: VertexIx| {
            let t = query::param_of(&curve, self.brep.vertices[v.0].point).unwrap();
            (t, v)
        };
        let (mut a, mut b) = (at(ends[0]), at(ends[1]));
        if a.0 > b.0 {
            core::mem::swap(&mut a, &mut b);
        }
        assert!(curve.period().is_none(), "open branches only");
        let middle = curve.eval(0.5 * (a.0 + b.0));
        let wanted = self.place.point_at(through[0], through[1], through[2]);
        let size = (curve.eval(a.0) - curve.eval(b.0)).norm();
        assert!((middle - wanted).norm() < size);
        self.edge(
            BrepCurve::Intersection(curve),
            EdgeSpan::Bounded {
                range: (a.0, b.0),
                vertices: [a.1, b.1],
            },
        )
    }

    /// Add a face, orienting every use and chaining the uses into loops.
    fn face(&mut self, surface: SurfaceIx, sense: Sense, sides: &[Side<'_>]) {
        let mut uses: Vec<EdgeUse> = sides
            .iter()
            .map(|&(edge, outward, into)| {
                let record = &self.brep.edges[edge.0];
                let curve = &self.brep.curves[record.curve.0];
                let (lo, hi) = match record.span {
                    EdgeSpan::Bounded { range, .. } => range,
                    EdgeSpan::Ring => (0.0, curve.period().unwrap()),
                };
                let (t, h) = (0.5 * (lo + hi), 1e-5 * (hi - lo));
                let p = curve.eval(t);
                let along = curve.eval(t + h) - curve.eval(t - h);
                let left = outward(p).cross(along.normalized().unwrap());
                let side = left.dot(into(p).normalized().unwrap());
                assert!(side.abs() > 0.05, "undecided side {side}");
                EdgeUse {
                    edge,
                    sense: if side > 0.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                }
            })
            .collect();
        let ends = |u: &EdgeUse| crate::check::directed_ends(&self.brep, u.edge, u.sense);
        let mut loops = Vec::new();
        while let Some(first) = (!uses.is_empty()).then(|| uses.remove(0)) {
            let mut chain = vec![first];
            if let Some([start, mut end]) = ends(&first) {
                while end != start {
                    let next = uses
                        .iter()
                        .position(|u| ends(u).is_some_and(|e| e[0] == end))
                        .expect("open loop");
                    let found = uses.remove(next);
                    end = ends(&found).unwrap()[1];
                    chain.push(found);
                }
            }
            loops.push(BrepLoop { uses: chain });
        }
        self.brep.faces.push(BrepFace {
            surface,
            sense,
            loops,
            sources: Vec::new(),
        });
    }

    fn finish(mut self) -> Brep {
        self.brep.solids.push(BrepSolid {
            outer: BrepShell {
                faces: (0..self.brep.faces.len()).map(FaceIx).collect(),
            },
            cavities: Vec::new(),
        });
        self.brep
    }
}

/// The components of `a ∩ b` that are general curves.
fn curves(a: &BrepSurface, b: &BrepSurface) -> Vec<SsiCurve> {
    let section = components(a, b).unwrap();
    assert!(section.is_transversal(), "{:?}", section.singular);
    section
        .components
        .into_iter()
        .map(|c| match c {
            Component::Curve(curve) => curve,
            other => panic!("not a general curve: {other:?}"),
        })
        .collect()
}

/// A shaft with a round bore across it.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Bore {
    /// Shaft radius; its axis is the placement's `z`.
    pub shaft: f64,
    /// The shaft spans `|z| ≤ half`.
    pub half: f64,
    /// Bore radius.
    pub radius: f64,
    /// The bore axis passes through `(0, offset, 0)`.
    pub offset: f64,
    /// The bore runs along `(cos tilt, 0, sin tilt)`.
    pub tilt: f64,
}

/// `{x² + y² ≤ R², |z| ≤ H}` minus a cylinder across it: two closed
/// intersection edges for a bore through the shaft (`|offset| + r < R`), one
/// for a groove breaking out of its side.
///
/// Oracle: with `y` across both axes the removed region is, for each `y`, a
/// parallelogram `|x| ≤ √(R² − y²)`, `|z cos τ − x sin τ| ≤ √(r² − (y−e)²)`.
/// For the centred perpendicular bore the removed volume is also
/// `(8R/3)·[(R²+r²)E(r/R) − (R²−r²)K(r/R)]`.
pub(crate) fn bored_shaft(name: &'static str, place: &Frame, bore: Bore) -> Solid {
    let mut b = Builder::new(place);
    let (sin_t, cos_t) = sincos(bore.tilt);
    let (x, z) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let shaft = BrepSurface::Cylinder(Cylinder::new(b.frame([0.0; 3], z, x), bore.shaft).unwrap());
    let axis = b.frame(
        [0.0, bore.offset, 0.0],
        [cos_t, 0.0, sin_t],
        [0.0, 1.0, 0.0],
    );
    let hole = BrepSurface::Cylinder(Cylinder::new(axis, bore.radius).unwrap());
    let rings: Vec<EdgeIx> = curves(&shaft, &hole)
        .into_iter()
        .map(|c| b.edge(BrepCurve::Intersection(c), EdgeSpan::Ring))
        .collect();
    let through = bore.offset.abs() + bore.radius < bore.shaft;
    assert_eq!(rings.len(), if through { 2 } else { 1 });
    let (side, wall) = (b.surface(shaft), b.surface(hole));
    let ends: Vec<(EdgeIx, SurfaceIx, Vec3)> = [1.0, -1.0]
        .into_iter()
        .map(|up| {
            let cap = b.frame([0.0, 0.0, up * bore.half], [0.0, 0.0, up], x);
            let rim = b.edge(
                BrepCurve::Circle(Circle::new(cap, bore.shaft).unwrap()),
                EdgeSpan::Ring,
            );
            let plane = b.surface(BrepSurface::Plane(Plane::new(cap)));
            (rim, plane, cap.z())
        })
        .collect();

    let out_shaft = |p: Point3| normal(&shaft, p).unwrap();
    let out_hole = |p: Point3| normal(&hole, p).unwrap();
    let to_shaft = |p: Point3| -out_shaft(p);
    let to_hole = |p: Point3| -out_hole(p);
    let (top, bottom) = (ends[0].2, ends[1].2);
    let (up, down) = (|_: Point3| top, |_: Point3| bottom);
    let mut sides: Vec<Side<'_>> =
        vec![(ends[0].0, &out_shaft, &down), (ends[1].0, &out_shaft, &up)];
    sides.extend(
        rings
            .iter()
            .map(|&ring| -> Side<'_> { (ring, &out_shaft, &out_hole) }),
    );
    b.face(side, Sense::Forward, &sides);
    b.face(ends[0].1, Sense::Forward, &[(ends[0].0, &up, &to_shaft)]);
    b.face(ends[1].1, Sense::Forward, &[(ends[1].0, &down, &to_shaft)]);
    let sides: Vec<Side<'_>> = rings
        .iter()
        .map(|&ring| -> Side<'_> { (ring, &to_hole, &to_shaft) })
        .collect();
    b.face(wall, Sense::Reversed, &sides);
    Solid {
        name,
        brep: b.finish(),
        mass: bored_shaft_mass(place, bore, NODES),
    }
}

fn bored_shaft_mass(place: &Frame, bore: Bore, nodes: usize) -> Mass {
    let rule = Rule::of(nodes);
    let Bore {
        shaft: big,
        half,
        radius: r,
        offset,
        tilt,
    } = bore;
    let (sin_t, cos_t) = sincos(tilt);
    let (lo, hi) = ((offset - r).max(-big), (offset + r).min(big));
    let mut removed = Moments::default();
    let (mut patch, mut wall) = (0.0, 0.0);
    for (y, w) in rule.roots(lo, hi, 4) {
        let x_half = ((big - y) * (big + y)).sqrt();
        let b_half = ((r - (y - offset)) * (r + (y - offset))).sqrt();
        for &(s, ws) in &rule.0 {
            for &(t, wt) in &rule.0 {
                let (x, b) = (x_half * s, b_half * t);
                // z cos τ − x sin τ = b.
                let z = (b + x * sin_t) / cos_t;
                removed.add(w * ws * wt * x_half * b_half / cos_t, [x, y, z]);
            }
        }
        // Both sides of the shaft; both sides of the bore.
        patch += w * 2.0 * big / x_half * 2.0 * b_half / cos_t;
        wall += w * 2.0 * r / b_half * 2.0 * x_half / cos_t;
    }
    let volume = PI * big * big * 2.0 * half;
    let across = volume * big * big / 4.0;
    let whole = Moments::symmetric(volume, [across, across, volume * half * half / 3.0]);
    let area = TAU * big * big + TAU * big * 2.0 * half - patch + wall;
    whole.without(&removed).placed(area, place)
}

/// A cone frustum with one side cut off by a plane.
#[derive(Debug, Clone, Copy)]
pub(crate) struct CutCone {
    /// Radius of the base, at `z = 0`.
    pub base: f64,
    /// Radius of the top, smaller than the base.
    pub top: f64,
    /// Height.
    pub height: f64,
    /// Angle of the plane from the axis: the kept side is
    /// `x cos β + z sin β ≤ distance`.
    pub lean: f64,
    /// Distance of the plane from the placement's origin.
    pub distance: f64,
}

/// A frustum cut by a plane no steeper from the axis than its rulings (a
/// hyperbola; a parabola when the plane is parallel to a ruling): two open
/// intersection edges when the plane cuts both caps, one when it leaves the
/// top cap whole.
///
/// Oracle: circular segments `x ≤ (distance − z sin β)/cos β` of the discs
/// at every height, split where the plane leaves the cone.
pub(crate) fn cut_cone(name: &'static str, place: &Frame, cut: CutCone) -> Solid {
    let mut b = Builder::new(place);
    let (sin_l, cos_l) = sincos(cut.lean);
    let half_angle = kcore::math::atan2(cut.base - cut.top, cut.height);
    let (x, z, down) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, -1.0]);
    // The cone opens along its frame's z.
    let cone = Cone::new(
        b.frame([0.0, 0.0, cut.height], down, x),
        cut.top,
        half_angle,
    )
    .unwrap();
    let cone = BrepSurface::Cone(cone);
    let plane = BrepSurface::Plane(Plane::new(b.frame(
        [cut.distance * cos_l, 0.0, cut.distance * sin_l],
        [cos_l, 0.0, sin_l],
        [0.0, 1.0, 0.0],
    )));
    let chord = |z: f64| (cut.distance - z * sin_l) / cos_l;
    let level = |z: f64, r: f64| (chord(z), ((r - chord(z)) * (r + chord(z))).sqrt());
    let (x0, y0) = level(0.0, cut.base);
    let base = [b.vertex([x0, -y0, 0.0]), b.vertex([x0, y0, 0.0])];
    let through_top = chord(cut.height) < cut.top;
    let sheet = |p: Point3| {
        // The nappe of the frustum, by the distance along the axis.
        (p - place.origin()).dot(place.z())
            < cut.height + cut.top / (cut.base - cut.top) * cut.height
    };
    let branch = *curves(&cone, &plane)
        .iter()
        .find(|c| {
            let range = kgeom::curve::Curve::param_range(*c);
            sheet(c.eval(0.5 * (range.lo + range.hi)))
        })
        .expect("a branch on the frustum's nappe");
    // The kept arc of a cap circle runs from the chord's upper end through
    // −x to its lower end.
    let kept = |b: &mut Builder<'_>, z: f64, r: f64, [low, high]: [VertexIx; 2]| {
        let circle = Circle::new(b.frame([0.0, 0.0, z], [0.0, 0.0, 1.0], x), r).unwrap();
        let (cx, cy) = level(z, r);
        let start = kcore::math::atan2(cy, cx);
        b.edge(
            BrepCurve::Circle(circle),
            EdgeSpan::Bounded {
                range: (start, TAU - start),
                vertices: [high, low],
            },
        )
    };
    let base_arc = kept(&mut b, 0.0, cut.base, base);
    let base_chord = b.segment(base[0], base[1]);
    let mut hyperbolas = Vec::new();
    let mut top_chord = None;
    let top_rim = if through_top {
        let (x1, y1) = level(cut.height, cut.top);
        let top = [
            b.vertex([x1, -y1, cut.height]),
            b.vertex([x1, y1, cut.height]),
        ];
        for side in 0..2 {
            let y = [-1.0, 1.0][side] * 0.5 * (y0 + y1);
            let through = [0.5 * (x0 + x1), y, 0.5 * cut.height];
            hyperbolas.push(b.arc(branch, [base[side], top[side]], through));
        }
        top_chord = Some(b.segment(top[0], top[1]));
        kept(&mut b, cut.height, cut.top, top)
    } else {
        hyperbolas.push(b.arc(branch, base, [x0, 0.0, 0.0]));
        let circle = b.frame([0.0, 0.0, cut.height], z, x);
        b.edge(
            BrepCurve::Circle(Circle::new(circle, cut.top).unwrap()),
            EdgeSpan::Ring,
        )
    };
    let base_plane = BrepSurface::Plane(Plane::new(b.frame([0.0; 3], down, x)));
    let top_plane = BrepSurface::Plane(Plane::new(b.frame([0.0, 0.0, cut.height], z, x)));

    let out_cone = |p: Point3| normal(&cone, p).unwrap();
    let to_cone = |p: Point3| -out_cone(p);
    let (e_x, e_z, n) = (b.dir(x), b.dir(z), b.dir([cos_l, 0.0, sin_l]));
    let up = |_: Point3| e_z;
    let below = |_: Point3| -e_z;
    let back = |_: Point3| -e_x;
    let out_cut = |_: Point3| n;
    let from_cut = |_: Point3| -n;
    let mut on_cone: Vec<Side<'_>> = vec![(base_arc, &out_cone, &up), (top_rim, &out_cone, &below)];
    let mut on_cut: Vec<Side<'_>> = vec![(base_chord, &out_cut, &up)];
    for &edge in &hyperbolas {
        on_cone.push((edge, &out_cone, &from_cut));
        on_cut.push((edge, &out_cut, &to_cone));
    }
    let mut on_top: Vec<Side<'_>> = vec![(top_rim, &up, &to_cone)];
    if let Some(chord) = top_chord {
        on_cut.push((chord, &out_cut, &below));
        on_top.push((chord, &up, &back));
    }
    let [s_cone, s_cut, s_base, s_top] = [cone, plane, base_plane, top_plane].map(|s| b.surface(s));
    b.face(s_cone, Sense::Forward, &on_cone);
    b.face(s_cut, Sense::Forward, &on_cut);
    b.face(
        s_base,
        Sense::Forward,
        &[(base_arc, &below, &to_cone), (base_chord, &below, &back)],
    );
    b.face(s_top, Sense::Forward, &on_top);
    Solid {
        name,
        brep: b.finish(),
        mass: cut_cone_mass(place, cut, NODES),
    }
}

fn cut_cone_mass(place: &Frame, cut: CutCone, nodes: usize) -> Mass {
    let rule = Rule::of(nodes);
    let (sin_l, cos_l) = sincos(cut.lean);
    let slope = (cut.base - cut.top) / cut.height;
    let slant = (1.0 + slope * slope).sqrt();
    let radius = |z: f64| cut.base - slope * z;
    let chord = |z: f64| (cut.distance - z * sin_l) / cos_l;
    // Both are linear in z: the plane leaves the cone at one height.
    let gap = |z: f64| radius(z) - chord(z);
    let leaves = if gap(cut.height) > 0.0 {
        cut.height
    } else {
        cut.height * gap(0.0) / (gap(0.0) - gap(cut.height))
    };
    let mut stations: Vec<(f64, f64, bool)> = if leaves < cut.height {
        rule.roots(0.0, leaves, 4)
    } else {
        rule.on(0.0, leaves, 4)
    }
    .into_iter()
    .map(|(z, w)| (z, w, true))
    .collect();
    if leaves < cut.height {
        let above = rule.on(leaves, cut.height, 1);
        stations.extend(above.into_iter().map(|(z, w)| (z, w, false)));
    }
    let mut kept = Moments::default();
    let (mut side, mut section) = (0.0, 0.0);
    // Largest angle θ of `x = ρ sin θ` kept at a level, and half the chord.
    let limit = |z: f64, partial: bool| {
        if !partial {
            return (FRAC_PI_2, 0.0);
        }
        let (r, c) = (radius(z), chord(z));
        let half = (gap(z) * (r + c)).sqrt();
        (kcore::math::atan2(c, half), half)
    };
    let mut disc = |z: f64, w: f64, partial: bool| {
        let r = radius(z);
        let (end, _) = limit(z, partial);
        for (theta, wt) in rule.on(-FRAC_PI_2, end, 1) {
            let (s, c) = sincos(theta);
            for &(y, wy) in &rule.0 {
                kept.add(w * wt * r * c * wy * r * c, [r * s, r * c * y, z]);
            }
        }
    };
    for &(z, w, partial) in &stations {
        disc(z, w, partial);
        let (end, half) = limit(z, partial);
        side += w * radius(z) * (PI + 2.0 * end) * slant;
        section += w * 2.0 * half / cos_l;
    }
    let cap = |z: f64, partial: bool| {
        let (end, half) = limit(z, partial);
        radius(z) * radius(z) * (FRAC_PI_2 + end) + if partial { chord(z) * half } else { 0.0 }
    };
    let area = side + section + cap(0.0, true) + cap(cut.height, leaves >= cut.height);
    kept.placed(area, place)
}

/// The measures alone of a cut frustum, for planes of any obliquity: also
/// those steeper than the rulings, whose section is an ellipse.
pub(crate) fn cut_cone_measures(place: &Frame, cut: CutCone) -> Mass {
    cut_cone_mass(place, cut, NODES)
}

/// The ball `|p| ≤ ball` minus the cylinder of radius `radius` about the
/// line `x = offset, y = 0`: two closed intersection edges when the cylinder
/// passes inside the ball (`offset + radius < ball`), one when it breaks out
/// of its side.
///
/// Oracle: at every `x` the removed region is the part `|y| ≤ Y(x)` of a
/// disc of radius `√(ball² − x²)`.
pub(crate) fn drilled_ball(
    name: &'static str,
    place: &Frame,
    ball: f64,
    radius: f64,
    offset: f64,
) -> Solid {
    let mut b = Builder::new(place);
    let (x, z) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let sphere = BrepSurface::Sphere(Sphere::new(b.frame([0.0; 3], z, x), ball).unwrap());
    let drill =
        BrepSurface::Cylinder(Cylinder::new(b.frame([offset, 0.0, 0.0], z, x), radius).unwrap());
    let rings: Vec<EdgeIx> = curves(&sphere, &drill)
        .into_iter()
        .map(|c| b.edge(BrepCurve::Intersection(c), EdgeSpan::Ring))
        .collect();
    assert_eq!(rings.len(), if offset + radius < ball { 2 } else { 1 });
    let out_ball = |p: Point3| normal(&sphere, p).unwrap();
    let out_drill = |p: Point3| normal(&drill, p).unwrap();
    let to_ball = |p: Point3| -out_ball(p);
    let to_drill = |p: Point3| -out_drill(p);
    let (outside, wall) = (b.surface(sphere), b.surface(drill));
    let sides: Vec<Side<'_>> = rings
        .iter()
        .map(|&ring| -> Side<'_> { (ring, &out_ball, &out_drill) })
        .collect();
    b.face(outside, Sense::Forward, &sides);
    let sides: Vec<Side<'_>> = rings
        .iter()
        .map(|&ring| -> Side<'_> { (ring, &to_drill, &to_ball) })
        .collect();
    b.face(wall, Sense::Reversed, &sides);
    Solid {
        name,
        brep: b.finish(),
        mass: drilled_ball_mass(place, ball, radius, offset, NODES),
    }
}

fn drilled_ball_mass(place: &Frame, ball: f64, r: f64, offset: f64, nodes: usize) -> Mass {
    let rule = Rule::of(nodes);
    let mut removed = Moments::default();
    let (mut patch, mut wall) = (0.0, 0.0);
    // The two circles in the plane z = 0 meet where this vanishes.
    let clearance = |x: f64| ball * ball - r * r + offset * offset - 2.0 * offset * x;
    let meet = (ball * ball - r * r + offset * offset) / (2.0 * offset);
    let breaks_out = offset + r > ball;
    let end = if breaks_out { meet } else { offset + r };
    let mut slices: Vec<(f64, f64, bool)> = rule
        .roots(offset - r, end, 4)
        .into_iter()
        .map(|(x, w)| (x, w, true))
        .collect();
    if breaks_out {
        let beyond = rule.on(meet, ball, 1);
        slices.extend(beyond.into_iter().map(|(x, w)| (x, w, false)));
    }
    for (x, w, partial) in slices {
        let disc = ((ball - x) * (ball + x)).sqrt();
        let theta = if partial {
            let y = ((r - (x - offset)) * (r + (x - offset))).sqrt();
            let clear = clearance(x).max(0.0).sqrt();
            wall += w * 2.0 * r / y * 2.0 * clear;
            kcore::math::atan2(y, clear)
        } else {
            FRAC_PI_2
        };
        // Both caps: dA = R dθ dx on the sphere at (x, S sin θ, ±S cos θ).
        patch += w * 2.0 * ball * 2.0 * theta;
        for (t, wt) in rule.on(-theta, theta, 1) {
            let (s, c) = sincos(t);
            for &(z, wz) in &rule.0 {
                let height = disc * c;
                removed.add(w * wt * disc * c * wz * height, [x, disc * s, height * z]);
            }
        }
    }
    let volume = 4.0 / 3.0 * PI * ball * ball * ball;
    let second = volume * ball * ball / 5.0;
    let whole = Moments::symmetric(volume, [second; 3]);
    let area = 4.0 * PI * ball * ball - patch + wall;
    whole.without(&removed).placed(area, place)
}

/// The part of a torus about `z` below the plane `z cos β − x sin β =
/// height`, which cuts every meridian circle: the section is an annulus
/// between two closed intersection edges running around the axis.
///
/// Oracle: at every longitude, the part of the meridian disc below a line.
pub(crate) fn sliced_torus(
    name: &'static str,
    place: &Frame,
    (major, minor): (f64, f64),
    (lean, height): (f64, f64),
) -> Solid {
    let (sin_l, cos_l) = sincos(lean);
    assert!(major * sin_l.abs() + height.abs() < minor);
    let brep = split_torus(place, (major, minor), [-sin_l, 0.0, cos_l], height);
    Solid {
        name,
        brep,
        mass: sliced_torus_mass(place, (major, minor), (lean, height), NODES),
    }
}

/// The part of a torus about `z` on the side `x cos γ + z sin γ ≤ distance`
/// of a plane that cuts the tube twice: two disc-like sections, each bounded
/// by one closed intersection edge running around the tube.
///
/// Oracle: around the axis, the arc of every parallel on the kept side.
pub(crate) fn parted_torus(
    name: &'static str,
    place: &Frame,
    (major, minor): (f64, f64),
    (lean, distance): (f64, f64),
) -> Solid {
    let (sin_l, cos_l) = sincos(lean);
    assert!(distance.abs() + minor * sin_l.abs() < (major - minor) * cos_l);
    let brep = split_torus(place, (major, minor), [cos_l, 0.0, sin_l], distance);
    Solid {
        name,
        brep,
        mass: parted_torus_mass(place, (major, minor), (lean, distance), NODES),
    }
}

/// A torus cut by the plane `n·p = distance`, keeping `n·p ≤ distance`. Two
/// edges on the plane bound one annulus or two discs.
fn split_torus(place: &Frame, (major, minor): (f64, f64), n: [f64; 3], distance: f64) -> Brep {
    let mut b = Builder::new(place);
    let (x, z) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let torus = BrepSurface::Torus(Torus::new(b.frame([0.0; 3], z, x), major, minor).unwrap());
    let origin = n.map(|c| c * distance);
    let plane = BrepSurface::Plane(Plane::new(b.frame(origin, n, [0.0, 1.0, 0.0])));
    let found = curves(&torus, &plane);
    assert_eq!(found.len(), 2);
    let around_axis = |c: &SsiCurve| {
        let period = c.period().unwrap();
        let at = |k: u32| {
            let p = place.to_local(c.eval(period * f64::from(k) / 64.0));
            kcore::math::atan2(p.y, p.x)
        };
        let turn: f64 = (0..64)
            .map(|k| {
                let d = at(k + 1) - at(k);
                d - TAU * (d / TAU).round()
            })
            .sum();
        turn.abs() > PI
    };
    let annulus = found.iter().all(around_axis);
    let rings: Vec<EdgeIx> = found
        .into_iter()
        .map(|c| b.edge(BrepCurve::Intersection(c), EdgeSpan::Ring))
        .collect();
    let out_torus = |p: Point3| normal(&torus, p).unwrap();
    let to_torus = |p: Point3| -out_torus(p);
    let axis = b.dir(n);
    let (out_cut, from_cut) = (|_: Point3| axis, |_: Point3| -axis);
    let (tube, flat) = (b.surface(torus), b.surface(plane));
    let sides: Vec<Side<'_>> = rings
        .iter()
        .map(|&ring| -> Side<'_> { (ring, &out_torus, &from_cut) })
        .collect();
    b.face(tube, Sense::Forward, &sides);
    let sides: Vec<Side<'_>> = rings
        .iter()
        .map(|&ring| -> Side<'_> { (ring, &out_cut, &to_torus) })
        .collect();
    if annulus {
        b.face(flat, Sense::Forward, &sides);
    } else {
        for side in &sides {
            b.face(flat, Sense::Forward, &[*side]);
        }
    }
    b.finish()
}

fn sliced_torus_mass(
    place: &Frame,
    (major, minor): (f64, f64),
    (lean, height): (f64, f64),
    nodes: usize,
) -> Mass {
    let rule = Rule::of(nodes);
    let (sin_l, cos_l) = sincos(lean);
    let mut kept = Moments::default();
    let (mut side, mut section) = (0.0, 0.0);
    for (u, wu) in rule.turn() {
        let (su, cu) = sincos(u);
        // In the meridian half plane (ρ, z) the cut is the line
        // z cos β − ρ cos u sin β = height, with unit normal (a, b).
        let (nr, nz) = (-cu * sin_l, cos_l);
        let norm = (nr * nr + nz * nz).sqrt();
        let (a, c) = (nr / norm, nz / norm);
        let q = (height - major * nr) / norm;
        let half = ((minor - q) * (minor + q)).sqrt();
        let end = kcore::math::atan2(q, half);
        for (t, wt) in rule.on(-FRAC_PI_2, end, 1) {
            let (st, ct) = sincos(t);
            for &(s, ws) in &rule.0 {
                // Point q' n + s' t of the disc, t = (c, −a).
                let (across, along) = (minor * st, minor * ct * s);
                let rho = major + across * a + along * c;
                let z = across * c - along * a;
                let w = wu * wt * minor * ct * ws * minor * ct * rho;
                kept.add(w, [rho * cu, rho * su, z]);
            }
        }
        // The kept arc of the meridian circle is centred on −n and reaches
        // `end` past the quarter turns.
        let reach = FRAC_PI_2 + end;
        side += wu * minor * (2.0 * reach * major - minor * a * 2.0 * sin(reach));
        // Section area through its projection onto z = 0: ∫ ρ dρ / cos β.
        let mid = major + q * a;
        section += wu * 2.0 * mid * half * c / cos_l;
    }
    kept.placed(side + section, place)
}

fn parted_torus_mass(
    place: &Frame,
    (major, minor): (f64, f64),
    (lean, distance): (f64, f64),
    nodes: usize,
) -> Mass {
    let rule = Rule::of(nodes);
    let (sin_l, cos_l) = sincos(lean);
    let mut kept = Moments::default();
    let (mut side, mut section) = (0.0, 0.0);
    // The kept arc of the parallel (ρ, z): cos u ≤ k/ρ.
    let start = |rho: f64, z: f64| {
        let k = (distance - z * sin_l) / cos_l;
        let y = ((rho - k) * (rho + k)).sqrt();
        (kcore::math::atan2(y, k), y)
    };
    for (v, wv) in rule.turn() {
        let (sv, cv) = sincos(v);
        for (s, ws) in rule.on(0.0, minor, 1) {
            let (rho, z) = (major + s * cv, s * sv);
            let (u0, y) = start(rho, z);
            for (u, wu) in rule.on(u0, TAU - u0, 2) {
                let (su, cu) = sincos(u);
                kept.add(wv * ws * s * wu * rho, [rho * cu, rho * su, z]);
            }
            // y = ±√(ρ² − k²): dy dz = ρ/y dρ dz on each of the two discs.
            section += wv * ws * s * 2.0 * rho / y / cos_l;
        }
        let rho = major + minor * cv;
        side += wv * minor * rho * (TAU - 2.0 * start(rho, minor * sv).0);
    }
    kept.placed(side + section, place)
}

/// The placements fixtures are tested in: world, and two tilted frames.
pub(crate) fn placements() -> [Frame; 3] {
    [
        Frame::world(),
        Frame::new(
            Point3::new(0.4, -1.3, 2.1),
            Vec3::new(0.3, -0.5, 0.8),
            Vec3::new(0.9, 0.2, -0.1),
        )
        .unwrap(),
        Frame::new(
            Point3::new(-2.7, 0.6, -0.9),
            Vec3::new(-0.7, 0.1, -0.4),
            Vec3::new(0.2, 0.8, 0.5),
        )
        .unwrap(),
    ]
}

/// The fixture dimensions, one row per solid.
pub(crate) const BORES: [(&str, Bore); 4] = [
    ("cross hole, centred", bore(0.5, 0.0, 0.0)),
    ("cross hole, off axis", bore(0.4, 0.35, 0.0)),
    ("cross hole, oblique and off axis", bore(0.35, -0.3, 0.5)),
    ("side groove", bore(0.5, 0.8, 0.3)),
];

const fn bore(radius: f64, offset: f64, tilt: f64) -> Bore {
    Bore {
        shaft: 1.0,
        half: 2.0,
        radius,
        offset,
        tilt,
    }
}

/// Frustum base radius 2, top radius 1, height 2 (half angle `atan ½`).
pub(crate) const CUT_CONES: [(&str, CutCone); 5] = [
    ("cone cut parallel to its axis", cut(0.0, 0.6)),
    ("cone cut parallel to its axis below the top", cut(0.0, 1.3)),
    ("cone cut at a slant (hyperbola)", cut(0.2, 0.9)),
    ("cone cut leaning outward (hyperbola)", cut(-0.15, 0.5)),
    ("cone cut parallel to a ruling (parabola)", cut(RULING, 1.0)),
];

/// `atan(½)`: the frustum's half angle.
const RULING: f64 = 0.463_647_609_000_806_1;

const fn cut(lean: f64, distance: f64) -> CutCone {
    CutCone {
        base: 2.0,
        top: 1.0,
        height: 2.0,
        lean,
        distance,
    }
}

/// Every fixture in one placement.
pub(crate) fn all(place: &Frame) -> Vec<Solid> {
    let mut out: Vec<Solid> = BORES
        .iter()
        .map(|(name, bore)| bored_shaft(name, place, *bore))
        .collect();
    out.extend(
        CUT_CONES
            .iter()
            .map(|(name, cut)| cut_cone(name, place, *cut)),
    );
    out.push(drilled_ball("drilled ball", place, 1.5, 0.4, 0.7));
    out.push(drilled_ball("notched ball", place, 1.5, 0.6, 1.2));
    let torus = (2.0, 0.6);
    out.push(sliced_torus("sliced torus", place, torus, (0.2, 0.1)));
    out.push(parted_torus("parted torus", place, torus, (0.25, 0.4)));
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The oracles themselves: more nodes change nothing, and the centred
    /// cross hole has its closed form in complete elliptic integrals.
    #[test]
    fn the_quadratures_have_converged() {
        let place = Frame::world();
        let agree = |name: &str, a: Mass, b: Mass| {
            let close = |x: f64, y: f64| (x - y).abs() <= 2e-13 * (1.0 + y.abs());
            assert!(close(a.volume, b.volume), "{name} {a:?} {b:?}");
            assert!(close(a.area, b.area), "{name} {a:?} {b:?}");
            assert!((a.centroid - b.centroid).norm() < 2e-13, "{name}");
            for (x, y) in a.central.iter().flatten().zip(b.central.iter().flatten()) {
                assert!((x - y).abs() < 1e-11 * (1.0 + a.volume), "{name} {x} {y}");
            }
        };
        for (name, bore) in BORES {
            let at = |n| bored_shaft_mass(&place, bore, n);
            agree(name, at(28), at(NODES));
        }
        for (name, cut) in CUT_CONES {
            let at = |n| cut_cone_mass(&place, cut, n);
            agree(name, at(28), at(NODES));
        }
        for offset in [(0.4, 0.7), (0.6, 1.2)] {
            let at = |n| drilled_ball_mass(&place, 1.5, offset.0, offset.1, n);
            agree("ball", at(28), at(NODES));
        }
        let torus = (2.0, 0.6);
        let at = |n| sliced_torus_mass(&place, torus, (0.2, 0.1), n);
        agree("sliced", at(28), at(NODES));
        let at = |n| parted_torus_mass(&place, torus, (0.25, 0.4), n);
        agree("parted", at(28), at(NODES));

        // K and E from the arithmetic–geometric mean.
        let (big, r) = (1.0_f64, 0.5_f64);
        let k = r / big;
        let (mut a, mut b, mut sum, mut power) = (1.0, (1.0 - k * k).sqrt(), 0.5 * k * k, 1.0);
        for _ in 0..8 {
            let c = 0.5 * (a - b);
            sum += power * c * c;
            power *= 2.0;
            (a, b) = (0.5 * (a + b), (a * b).sqrt());
        }
        let first = FRAC_PI_2 / a;
        let second = first * (1.0 - sum);
        let removed =
            8.0 * big / 3.0 * ((big * big + r * r) * second - (big * big - r * r) * first);
        let expected = 4.0 * PI - removed;
        let got = bored_shaft_mass(&place, BORES[0].1, NODES).volume;
        assert!((got - expected).abs() < 1e-13, "{got} {expected}");
    }
}
