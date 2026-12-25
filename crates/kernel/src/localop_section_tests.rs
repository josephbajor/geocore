//! Offsets, drafts, moves and replaced faces of committed bodies whose edges
//! lie on intersection curves, against one-dimensional integrals of their
//! definition at the new dimensions.

use kcore::math::{atan2, sincos};

use crate::lower::tests::{Bench, PI, TAU, bored_shaft, cut_cone, periodic, places, simpson};
use crate::shell::tests::{close, facing, measure};
use crate::{
    AnalyticSurface, BodyId, CheckBodyRequest, CheckLevel, CheckOutcome, DraftFacesRequest,
    ExportStepRequest, FaceId, Frame, ImportStepRequest, LocalOpOutcome, MoveFacesRequest,
    OffsetFacesRequest, Point3, ReplaceFaceRequest, ShellBodyRequest, ShellOutcome, Transform,
};

/// A cross-drilled shaft: radius, height, bore radius, and the bore's
/// distance from the axis.
#[derive(Clone, Copy)]
struct Shaft {
    r: f64,
    h: f64,
    q: f64,
    e: f64,
}

impl Shaft {
    fn mass(self) -> (f64, f64) {
        let Shaft { r, h, q, e } = self;
        let half = |t: f64| {
            let y = e + q * sincos(t).0;
            (r * r - y * y).sqrt()
        };
        let cos2 = |t: f64| sincos(t).1.powi(2);
        let bore = periodic(|t| 2.0 * q * q * cos2(t) * half(t));
        let wall = periodic(|t| 2.0 * q * half(t));
        let mouths = periodic(|t| 2.0 * q * q * cos2(t) * r / half(t));
        (PI * r * r * h - bore, TAU * r * (r + h) + wall - mouths)
    }
}

/// A frustum of radii `a` and `b` and height `h`, kept where
/// `x ≤ d − z tan θ`; `lean` is `(tan θ, 1 / cos θ)`.
#[derive(Clone, Copy)]
struct Cut {
    a: f64,
    b: f64,
    h: f64,
    d: f64,
    lean: (f64, f64),
}

impl Cut {
    fn mass(self) -> (f64, f64) {
        let Cut { a, b, h, d, lean } = self;
        let slope = (a - b) / h;
        let slant = (1.0 + slope * slope).sqrt();
        let at = |z: f64| {
            let (r, x) = (a - slope * z, d - z * lean.0);
            let half = (r * r - x * x).sqrt();
            let arc = PI - atan2(half, x);
            (half, arc * r, arc * r * r + x * half)
        };
        let sides = simpson(h, |z| 2.0 * at(z).0 * lean.1 + 2.0 * at(z).1 * slant);
        (simpson(h, |z| at(z).2), at(0.0).2 + at(h).2 + sides)
    }
}

macro_rules! edit {
    ($bench:expr, $method:ident, $request:expr) => {{
        let part = $bench.part.clone();
        let mut edit = $bench.session.edit_part(part).unwrap();
        edit.$method($request).unwrap().into_result().unwrap()
    }};
}

fn face(bench: &Bench, body: &BodyId, keep: impl Fn(&AnalyticSurface) -> bool) -> FaceId {
    let part = bench.session.part(bench.part.clone()).unwrap();
    let view = part.body(body.clone()).unwrap();
    let mut found = view.faces().unwrap().filter(|face| {
        let surface = part.face(face.clone()).unwrap().surface();
        part.surface(surface)
            .unwrap()
            .analytic()
            .as_ref()
            .is_some_and(&keep)
    });
    found.next().expect("a face on such a surface")
}

fn round(radius: f64) -> impl Fn(&AnalyticSurface) -> bool {
    move |s| matches!(s, AnalyticSurface::Cylinder { radius: r, .. } if (r - radius).abs() < 1e-9)
}

/// The body made has these measures and no fault, and its STEP file reads
/// back with the same measures.
fn holds(bench: &mut Bench, body: &BodyId, (volume, area): (f64, f64), what: &str) {
    let (v, a) = measure(&bench.session, &bench.part, body);
    close(v, volume, what);
    close(a, area, what);
    let view = bench.session.part(bench.part.clone()).unwrap();
    let request = CheckBodyRequest::new(body.clone(), CheckLevel::Fast);
    let report = view.check_body(request).unwrap().into_result().unwrap();
    assert_eq!(report.outcome(), CheckOutcome::Valid, "{what}");
    let request = ExportStepRequest::new(vec![body.clone()]);
    let outcome = view.export_step(request).unwrap().into_result().unwrap();
    let written = outcome
        .written()
        .unwrap_or_else(|| panic!("{what}: {:?}", outcome.refusal()));
    let text = written.text().to_owned();
    let again = bench.session.create_part();
    let mut edit = bench.session.edit_part(again.clone()).unwrap();
    let read = edit
        .import_step(ImportStepRequest::new(text.as_bytes()))
        .unwrap();
    let read = read.into_result().unwrap();
    let imported = read
        .imported()
        .unwrap_or_else(|| panic!("{what}: {read:?}"));
    let [copy] = imported.bodies() else {
        panic!("{what}: one body expected");
    };
    let (v, a) = measure(&bench.session, &again, copy);
    close(v, volume, what);
    close(a, area, what);
}

fn made(outcome: LocalOpOutcome) -> BodyId {
    let created = outcome
        .created()
        .unwrap_or_else(|| panic!("{:?}", outcome.refusal()));
    created.bodies()[0].clone()
}

fn moved(outcome: ShellOutcome) -> BodyId {
    match outcome {
        ShellOutcome::Created(created) => created.bodies()[0].clone(),
        ShellOutcome::Refused(refusal) => panic!("{refusal:?}"),
    }
}

const BASE: Shaft = Shaft {
    r: 1.0,
    h: 4.0,
    q: 0.5,
    e: 0.0,
};

/// A committed cross-drilled shaft with its side, bore and top.
fn shaft(place: Frame) -> (Bench, BodyId, [FaceId; 3]) {
    let mut bench = Bench::new();
    let (body, _) = bench.commit(&bored_shaft(place).0);
    let side = face(&bench, &body, round(1.0));
    let bore = face(&bench, &body, round(0.5));
    let top = facing(&bench.session, &bench.part, &body, place.z());
    (bench, body, [side, bore, top])
}

fn shaft_grown(place: Frame) {
    let (mut bench, body, [side, bore, top]) = shaft(place);
    let base = BASE;
    let offsets = [
        (side, 0.2, Shaft { r: 1.2, ..base }),
        (bore, 0.2, Shaft { q: 0.3, ..base }),
        (top, 0.5, Shaft { h: 4.5, ..base }),
    ];
    offset(&mut bench, &body, offsets);
}

fn shaft_shrunk(place: Frame) {
    let (mut bench, body, [side, bore, top]) = shaft(place);
    let base = BASE;
    let offsets = [
        (side, -0.1, Shaft { r: 0.9, ..base }),
        (bore, -0.1, Shaft { q: 0.6, ..base }),
        (top, -0.5, Shaft { h: 3.5, ..base }),
    ];
    offset(&mut bench, &body, offsets);
}

fn offset(bench: &mut Bench, body: &BodyId, offsets: [(FaceId, f64, Shaft); 3]) {
    for (face, d, want) in offsets {
        let request = OffsetFacesRequest::new(body.clone(), vec![(face, d)]);
        let out = moved(edit!(bench, offset_faces, request));
        holds(bench, &out, want.mass(), "offset shaft");
    }
}

fn shaft_rebored(place: Frame) {
    let (mut bench, body, [_, bore, _]) = shaft(place);
    let base = BASE;
    let shift = |x: f64| Transform::translation(place.y() * x).unwrap();
    for (e, want) in [
        (0.3, Shaft { e: 0.3, ..base }.mass()),
        (2.0, (4.0 * PI, 5.0 * TAU)),
    ] {
        let request = MoveFacesRequest::new(body.clone(), vec![bore.clone()], shift(e));
        let out = made(edit!(bench, move_faces, request));
        holds(&mut bench, &out, want, "moved bore");
    }
    let centre = place.point_at(0.0, 0.0, 2.0);
    let surface = AnalyticSurface::Cylinder {
        frame: Frame::new(centre, place.x(), place.y()).unwrap(),
        radius: 0.35,
    };
    let request = ReplaceFaceRequest::new(body.clone(), bore.clone(), surface);
    let out = made(edit!(bench, replace_face, request));
    holds(
        &mut bench,
        &out,
        Shaft { q: 0.35, ..base }.mass(),
        "replaced bore",
    );
}

fn shaft_drafted(place: Frame) {
    let (mut bench, body, [side, ..]) = shaft(place);
    let (base, centre) = (BASE, place.point_at(0.0, 0.0, 2.0));
    // Drafted about the bore's axis plane: a cone of radius R(z), and the
    // bore's chord at height s above the axis leaves with it.
    let angle = 0.1;
    let (sin, cos) = sincos(angle);
    let neutral = Frame::new(centre, place.z(), place.x()).unwrap();
    let request = DraftFacesRequest::new(body.clone(), vec![side], place.z(), neutral, angle);
    let out = made(edit!(bench, draft_faces, request));
    let (low, high) = (1.0 + 2.0 * sin / cos, 1.0 - 2.0 * sin / cos);
    let whole = 4.0 * PI / 3.0 * (low * low + low * high + high * high);
    let polar = |rho: f64| {
        rho * periodic(|t| {
            let (s, c) = sincos(t);
            let r = 1.0 - rho * s * sin / cos;
            2.0 * (r * r - rho * rho * c * c).sqrt()
        })
    };
    // Simpson's rule in the radius, with fewer steps than `simpson`.
    let step = 0.5 / 128.0;
    let weight = |k: i32| {
        if k % 128 == 0 {
            1.0
        } else {
            f64::from(2 + 2 * (k % 2))
        }
    };
    let bored = (0..=128).map(|k| weight(k) * polar(step * f64::from(k)));
    let volume = whole - bored.sum::<f64>() * step / 3.0;
    close(
        measure(&bench.session, &bench.part, &out).0,
        volume,
        "drafted shaft",
    );

    // A shell is refused by type or right.
    let request = ShellBodyRequest::new(body, vec![], 0.1);
    let inner = Shaft {
        r: 0.9,
        h: 3.8,
        q: 0.6,
        e: 0.0,
    };
    match edit!(bench, shell_body, request) {
        ShellOutcome::Refused(refusal) => {
            assert_eq!(refusal, crate::ShellRefusal::BooleanRefused);
        }
        ShellOutcome::Created(created) => {
            let want = (
                base.mass().0 - inner.mass().0,
                base.mass().1 + inner.mass().1,
            );
            holds(&mut bench, &created.bodies()[0], want, "shelled shaft");
        }
    }
}

fn cone_case(place: Frame) {
    let mut bench = Bench::new();
    let (body, _) = bench.commit(&cut_cone(place).0);
    let base = Cut {
        a: 1.5,
        b: 1.0,
        h: 2.0,
        d: 0.6,
        lean: (0.0, 1.0),
    };
    let cone = face(&bench, &body, |s| matches!(s, AnalyticSurface::Cone { .. }));
    let flat = facing(&bench.session, &bench.part, &body, place.x());
    let slant = 1.0625_f64.sqrt();
    let wide = |d: f64| Cut {
        a: 1.5 + d * slant,
        b: 1.0 + d * slant,
        ..base
    };
    for (face, d, want) in [
        (flat.clone(), 0.2, Cut { d: 0.8, ..base }),
        (flat.clone(), -0.3, Cut { d: 0.3, ..base }),
        (cone.clone(), 0.2, wide(0.2)),
        (cone, -0.2, wide(-0.2)),
    ] {
        let request = OffsetFacesRequest::new(body.clone(), vec![(face, d)]);
        let out = moved(edit!(bench, offset_faces, request));
        holds(&mut bench, &out, want.mass(), "offset cut cone");
    }
    let shift = Transform::translation(place.x() * 0.1).unwrap();
    let request = MoveFacesRequest::new(body.clone(), vec![flat.clone()], shift);
    let out = made(edit!(bench, move_faces, request));
    holds(
        &mut bench,
        &out,
        Cut { d: 0.7, ..base }.mass(),
        "moved flat",
    );
    // Shallower and steeper than the rulings (1 in 4): hyperbola, ellipse.
    for angle in [0.1, 0.35] {
        let (sin, cos) = sincos(angle);
        let want = Cut {
            lean: (sin / cos, 1.0 / cos),
            ..base
        }
        .mass();
        let faces = vec![flat.clone()];
        let request = DraftFacesRequest::new(body.clone(), faces, place.z(), place, angle);
        let out = made(edit!(bench, draft_faces, request));
        holds(&mut bench, &out, want, "drafted flat");
        let origin: Point3 = place.point_at(0.6, 0.0, 0.0);
        let normal = place.x() * cos + place.z() * sin;
        let surface = AnalyticSurface::Plane {
            frame: Frame::new(origin, normal, place.y()).unwrap(),
        };
        let request = ReplaceFaceRequest::new(body.clone(), flat.clone(), surface);
        let out = made(edit!(bench, replace_face, request));
        holds(&mut bench, &out, want, "replaced flat");
    }
}

#[test]
fn a_cross_drilled_shaft_is_grown() {
    shaft_grown(places()[0]);
}

#[test]
fn a_cross_drilled_shaft_is_grown_in_a_tilted_frame() {
    shaft_grown(places()[1]);
}

#[test]
fn a_cross_drilled_shaft_is_shrunk() {
    shaft_shrunk(places()[0]);
}

#[test]
fn a_cross_drilled_shaft_is_shrunk_in_a_tilted_frame() {
    shaft_shrunk(places()[1]);
}

#[test]
fn a_cross_drilled_shaft_is_rebored() {
    shaft_rebored(places()[0]);
}

#[test]
fn a_cross_drilled_shaft_is_rebored_in_a_tilted_frame() {
    shaft_rebored(places()[1]);
}

#[test]
fn a_cross_drilled_shaft_is_drafted() {
    shaft_drafted(places()[0]);
}

#[test]
fn a_cross_drilled_shaft_is_drafted_in_a_tilted_frame() {
    shaft_drafted(places()[1]);
}

#[test]
fn faces_of_a_cut_cone_are_edited() {
    cone_case(places()[0]);
}

#[test]
fn faces_of_a_tilted_cut_cone_are_edited() {
    cone_case(places()[1]);
}
