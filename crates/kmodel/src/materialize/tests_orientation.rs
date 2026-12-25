//! Inside-out and inconsistently oriented forms are refused before any
//! allocation by the orientation gate ([`crate::check::check_orientation`]).
//!
//! The oracles are exact invariants: a sense flip on an open carrier
//! negates the face's Green area; reading a sphere or torus face as its
//! complement changes the shell volume by minus the carrier's volume; a
//! reversed shell negates its volume. Every refusal leaves the store's
//! census unchanged.

use kcore::tolerance::Tolerances;
use kgeom::curve::Circle;
use kgeom::frame::Frame;
use kgeom::surface::Sphere;
use ktopo::entity::{Body, Edge, Face, Fin, Loop, Sense, Vertex};
use ktopo::store::Store;

use super::tests_curved::{frames, torus_above, torus_wedge};
use super::tests_sphere_arcs::octant;
use super::tests_winding::Form;
use super::{MaterializeError, materialize_with_report};
use crate::brep::{Brep, BrepShell, BrepSurface, EdgeUse, FaceIx};
use crate::build::{block, cone, cylinder};
use crate::check::{BrepCheckError, check_brep, check_orientation};

fn census(store: &Store) -> [usize; 6] {
    [
        store.count::<Body>(),
        store.count::<Face>(),
        store.count::<Loop>(),
        store.count::<Fin>(),
        store.count::<Edge>(),
        store.count::<Vertex>(),
    ]
}

fn flip(sense: Sense) -> Sense {
    match sense {
        Sense::Forward => Sense::Reversed,
        Sense::Reversed => Sense::Forward,
    }
}

/// The error of lowering `brep` into a store already holding a body, after
/// asserting the refusal left the census unchanged.
fn refusal(brep: &Brep) -> BrepCheckError {
    let mut store = Store::new();
    ktopo::make::block(&mut store, &Frame::world(), [1.0, 1.0, 1.0]).unwrap();
    let mut transaction = store.transaction().unwrap();
    let before = census(transaction.store());
    let result = materialize_with_report(&mut transaction, brep, Tolerances::default());
    assert_eq!(
        census(transaction.store()),
        before,
        "refusal touched the store"
    );
    match result {
        Err(MaterializeError::Check(error)) => error,
        other => panic!("expected an orientation refusal, got {other:?}"),
    }
}

fn face_on(brep: &Brep, pick: impl Fn(&BrepSurface) -> bool) -> FaceIx {
    FaceIx(
        brep.faces
            .iter()
            .position(|face| pick(&brep.surfaces[face.surface.0]))
            .unwrap(),
    )
}

fn flipped(mut brep: Brep, face: FaceIx) -> Brep {
    brep.faces[face.0].sense = flip(brep.faces[face.0].sense);
    brep
}

/// Reverse a whole shell consistently: every face sense flipped and every
/// loop traversed backwards, so no face contradicts its loops.
fn reverse_shell(brep: &mut Brep, shell: &BrepShell) {
    for face in &shell.faces {
        let record = &mut brep.faces[face.0];
        record.sense = flip(record.sense);
        for loop_ in &mut record.loops {
            loop_.uses.reverse();
            for EdgeUse { sense, .. } in &mut loop_.uses {
                *sense = flip(*sense);
            }
        }
    }
}

/// A ball whose sphere is split into two hemisphere faces at a ring.
fn hemispheres(frame: &Frame, radius: f64) -> Brep {
    let mut form = Form::default();
    let sphere = form.surface(BrepSurface::Sphere(Sphere::new(*frame, radius).unwrap()));
    let equator = form.curve(crate::brep::BrepCurve::Circle(
        Circle::new(*frame, radius).unwrap(),
    ));
    let equator = form.ring(equator);
    form.face(sphere, Sense::Forward, &[&[(equator, Sense::Forward)]]);
    form.face(sphere, Sense::Forward, &[&[(equator, Sense::Reversed)]]);
    form.solid()
}

/// A block of side `outer` with a concentric block cavity of side `inner`,
/// the cavity shell given as `build` makes it (outward) unless `reverse`.
fn block_with_cavity(frame: &Frame, outer: f64, inner: f64, reverse: bool) -> Brep {
    let mut brep = block(frame, [outer; 3]).unwrap();
    let cavity = block(frame, [inner; 3]).unwrap();
    let offset = brep.faces.len();
    brep.append(&cavity);
    let shell = brep.solids.pop().unwrap().outer;
    if reverse {
        reverse_shell(&mut brep, &shell);
    }
    assert_eq!(shell.faces[0].0, offset);
    brep.solids[0].cavities.push(shell);
    brep
}

#[test]
fn inconsistent_orientations_are_refused_with_typed_errors() {
    use BrepCheckError::{FaceAreaNotPositive, FoldedFaces, ShellVolumeSign};
    for frame in frames() {
        let solid = block(&frame, [2.0, 3.0, 4.0]).unwrap();
        let cyl = cylinder(&frame, 1.25, 2.0).unwrap();
        let frustum = cone(&frame, 2.0, 0.75, 2.5).unwrap();
        let ball = octant(&frame, 1.2);
        let ring = torus_above(&frame, 2.5, 0.75, 0.3);
        let wedge = torus_wedge(&frame, 2.5, 0.75, 2.0);
        let band = |b: &Brep| face_on(b, |s| matches!(s, BrepSurface::Cylinder(_)));
        let conical = |b: &Brep| face_on(b, |s| matches!(s, BrepSurface::Cone(_)));
        let spherical = |b: &Brep| face_on(b, |s| matches!(s, BrepSurface::Sphere(_)));
        let toroidal = |b: &Brep| face_on(b, |s| matches!(s, BrepSurface::Torus(_)));
        let mut reversed = solid.clone();
        let outer = reversed.solids[0].outer.clone();
        reverse_shell(&mut reversed, &outer);
        let shell = |solid, shell| ShellVolumeSign { solid, shell };
        let cases: Vec<(&str, Brep, BrepCheckError)> = vec![
            (
                "planar face",
                flipped(solid.clone(), FaceIx(5)),
                FaceAreaNotPositive(FaceIx(5)),
            ),
            (
                "cylinder band",
                flipped(cyl.clone(), band(&cyl)),
                FaceAreaNotPositive(band(&cyl)),
            ),
            (
                "frustum band",
                flipped(frustum.clone(), conical(&frustum)),
                FaceAreaNotPositive(conical(&frustum)),
            ),
            (
                "sphere octant",
                flipped(ball.clone(), spherical(&ball)),
                shell(0, 0),
            ),
            (
                "torus above a plane",
                flipped(ring.clone(), toroidal(&ring)),
                shell(0, 0),
            ),
            (
                "torus wedge",
                flipped(wedge.clone(), toroidal(&wedge)),
                shell(0, 0),
            ),
            (
                "hemisphere of a ball",
                flipped(hemispheres(&frame, 1.5), FaceIx(1)),
                FoldedFaces(crate::brep::EdgeIx(0)),
            ),
            ("whole shell reversed", reversed, shell(0, 0)),
            (
                "outward cavity",
                block_with_cavity(&frame, 4.0, 1.0, false),
                shell(0, 1),
            ),
        ];
        for (name, brep, expected) in cases {
            // The corruption leaves every structural convention intact.
            check_brep(&brep, Tolerances::default()).unwrap_or_else(|e| panic!("{name}: {e:?}"));
            assert_eq!(refusal(&brep), expected, "{name}");
        }
        // The consistent forms pass the same gate.
        for brep in [
            solid,
            cyl,
            frustum,
            ball,
            ring,
            wedge,
            hemispheres(&frame, 1.5),
            block_with_cavity(&frame, 4.0, 1.0, true),
        ] {
            check_orientation(&brep, Tolerances::default()).unwrap();
        }
    }
}

/// The exact invariants behind the refusals, measured directly: a flipped
/// open-carrier face has exactly the negated area; a sphere face read as its
/// complement has the complementary area and shifts the shell volume by
/// minus the ball's volume.
#[test]
fn flips_change_the_boundary_integrals_by_exact_amounts() {
    use crate::measure::{face_terms, shell_volume};
    use core::f64::consts::PI;
    for frame in frames() {
        let cyl = cylinder(&frame, 1.25, 2.0).unwrap();
        let band = face_on(&cyl, |s| matches!(s, BrepSurface::Cylinder(_)));
        let before = face_terms(&cyl, band.0).unwrap().area;
        let after = face_terms(&flipped(cyl.clone(), band), band.0)
            .unwrap()
            .area;
        assert!((before - 2.0 * PI * 1.25 * 2.0).abs() < 1e-12 * before);
        assert!((after + before).abs() < 1e-12 * before);

        let r = 1.2;
        let ball = octant(&frame, r);
        let face = face_on(&ball, |s| matches!(s, BrepSurface::Sphere(_)));
        let wrong = flipped(ball.clone(), face);
        let sphere_area = 4.0 * PI * r * r;
        let complement = face_terms(&wrong, face.0).unwrap().area;
        assert!((complement - 7.0 / 8.0 * sphere_area).abs() < 1e-11 * sphere_area);
        let shell = &ball.solids[0].outer.faces;
        let shift = shell_volume(&wrong, shell).unwrap() - shell_volume(&ball, shell).unwrap();
        let ball_volume = 4.0 / 3.0 * PI * r * r * r;
        assert!((shift + ball_volume).abs() < 1e-11 * ball_volume, "{shift}");
    }
}
