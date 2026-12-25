//! Inertia, bounds and plane sections of regenerated bodies against closed
//! forms.

use kernel::{BodyInertia, PlaneSection, PlaneSectionRefusal, Vec3};

use super::blends::{block_face, params};
use super::{e, e3, tilted};
use crate::{
    BlockSide, BodyRef, Document, FaceName, FaceRef, FaceRole, FeatureFailure, FeatureId,
    FeatureKind, HoleDepth, Placement, PlacementBase, QueryError,
};

const PI: f64 = core::f64::consts::PI;

fn close(actual: f64, expected: f64, scale: f64) {
    assert!(
        (actual - expected).abs() <= 1e-11 * scale,
        "{actual} != {expected}"
    );
}

/// A block `L x W x H` centred on `placement`'s origin with a through hole
/// of radius `r` along its local `z` axis.
fn bored(doc: &mut Document, placement: Placement) -> (FeatureId, FeatureId) {
    let block = doc.add_feature(
        "block",
        FeatureKind::Block {
            placement: placement.clone(),
            size: e3("L", "W", "H"),
        },
    );
    // The placements used here have no offset of their own.
    let hole = doc.add_feature(
        "hole",
        FeatureKind::Hole {
            target: BodyRef::first(block),
            placement: placement.with_offset(e3("0", "0", "H / 2")),
            position: [e("0"), e("0")],
            diameter: e("2 * r"),
            depth: HoleDepth::ThroughAll,
        },
    );
    (block, hole)
}

const SETS: [[f64; 4]; 3] = [
    [4.0, 3.0, 2.0, 0.5],
    [1.0, 5.0, 0.5, 0.25],
    [0.12, 0.08, 0.02, 0.03],
];

fn set(doc: &mut Document, [l, w, h, r]: [f64; 4]) {
    params(doc, &[("L", l), ("W", w), ("H", h), ("r", r)]);
}

/// Block minus cylinder about the common centroid:
/// `Ixx = LWH (W^2 + H^2)/12 - m (3 r^2 + H^2)/12` with `m = pi r^2 H`,
/// `Iyy` with `L` for `W`, `Izz = LWH (L^2 + W^2)/12 - m r^2 / 2`. The
/// principal moments do not depend on the placement; about the world
/// origin the parallel-axis term `V (|c|^2 I - c c^T)` is added.
#[test]
fn inertia_of_a_bored_block() {
    for placement in [Placement::world(), tilted()] {
        let mut doc = Document::new();
        set(&mut doc, SETS[0]);
        let (_, hole) = bored(&mut doc, placement.clone());
        for sizes in SETS {
            set(&mut doc, sizes);
            let [l, w, h, r] = sizes;
            let model = doc.regenerate();
            let body = BodyRef::first(hole);
            let inertia: BodyInertia = model.inertia(body).expect("inertia");
            let (block, bore) = (l * w * h, PI * r * r * h);
            let ixx = block * (w * w + h * h) / 12.0 - bore * (3.0 * r * r + h * h) / 12.0;
            let iyy = block * (l * l + h * h) / 12.0 - bore * (3.0 * r * r + h * h) / 12.0;
            let izz = block * (l * l + w * w) / 12.0 - bore * r * r / 2.0;
            let mut principal = [ixx, iyy, izz];
            principal.sort_by(f64::total_cmp);
            for (found, expected) in inertia.principal_moments().into_iter().zip(principal) {
                close(found, expected, 10.0 * izz);
            }
            let frame = model.placement_frame(&placement).expect("frame");
            let axes = [frame.x(), frame.y(), frame.z()];
            let c = frame.origin().to_array();
            let square: f64 = c.iter().map(|x| x * x).sum();
            let v = block - bore;
            for i in 0..3 {
                for j in 0..3 {
                    let central: f64 = axes
                        .iter()
                        .zip([ixx, iyy, izz])
                        .map(|(axis, moment)| moment * axis.to_array()[i] * axis.to_array()[j])
                        .sum();
                    let delta = if i == j { square } else { 0.0 };
                    let shifted = central + v * (delta - c[i] * c[j]);
                    let scale = 10.0 * (izz + v * square);
                    close(inertia.about_centroid()[i][j], central, scale);
                    close(inertia.about_origin()[i][j], shifted, scale);
                }
            }
        }
    }
}

/// In its own frame the block is `[-L/2, L/2] x ..`; along the world axes a
/// block with axes `a_j` and centre `c` reaches
/// `c_i +- sum_j |a_j . e_i| s_j / 2`; seen from its top face it spans
/// `[-H, 0]` in depth.
#[test]
fn bounds_in_world_and_placement_frames() {
    for placement in [Placement::world(), tilted()] {
        let mut doc = Document::new();
        set(&mut doc, SETS[0]);
        let (block, hole) = bored(&mut doc, placement.clone());
        let body = BodyRef::first(hole);
        let on_top = Placement::on(PlacementBase::OnFace(FaceRef {
            body,
            face: block_face(block, BlockSide::PosZ),
        }));
        for sizes in SETS {
            set(&mut doc, sizes);
            let model = doc.regenerate();
            let half = [sizes[0] / 2.0, sizes[1] / 2.0, sizes[2] / 2.0];
            let own = model.bounds_in(body, &placement).expect("own frame");
            let frame = model.placement_frame(&placement).expect("frame");
            let world = model.bounds(body).expect("world");
            let axes = [frame.x(), frame.y(), frame.z()].map(Vec3::to_array);
            let c = frame.origin().to_array();
            for i in 0..3 {
                close(own.min().to_array()[i], -half[i], 10.0);
                close(own.max().to_array()[i], half[i], 10.0);
                let reach: f64 = (0..3).map(|j| axes[j][i].abs() * half[j]).sum();
                close(world.min().to_array()[i], c[i] - reach, 10.0);
                close(world.max().to_array()[i], c[i] + reach, 10.0);
            }
            let seen = model.bounds_in(body, &on_top).expect("face frame");
            close(seen.min().z, -2.0 * half[2], 10.0);
            close(seen.max().z, 0.0, 10.0);
        }
    }
}

/// Sections of the bored block: across the bore `LW - pi r^2` with
/// perimeter `2(L + W) + 2 pi r`; along the bore two rectangles
/// `(W/2 - r) x H`; through the centre tilted by `phi` about local `x` the
/// outline is `L x W / cos phi` less an ellipse `pi r^2 / cos phi`.
#[test]
fn plane_sections() {
    for placement in [Placement::world(), tilted()] {
        let mut doc = Document::new();
        set(&mut doc, SETS[0]);
        let (block, hole) = bored(&mut doc, placement.clone());
        let body = BodyRef::first(hole);
        let world = placement == Placement::world();
        // Along the bore: the plane of the +X face moved to the centre.
        let along = Placement::on(PlacementBase::OnFace(FaceRef {
            body,
            face: block_face(block, BlockSide::PosX),
        }))
        .with_offset(e3("0", "0", "-L / 2"));
        for sizes in SETS {
            set(&mut doc, sizes);
            let [l, w, h, r] = sizes;
            let model = doc.regenerate();
            let section = |plane: &Placement| -> PlaneSection {
                model.section(body, plane).expect("section")
            };
            let across = section(&placement);
            close(across.area(), l * w - PI * r * r, l * w);
            close(across.perimeter(), 2.0 * (l + w) + 2.0 * PI * r, l + w);
            let [region] = across.regions() else {
                panic!("one region");
            };
            assert_eq!(region.holes().len(), 1);
            let centroid = across.centroid().expect("centroid");
            assert!(centroid.x.abs() < 1e-11 && centroid.y.abs() < 1e-11);

            let split = section(&along);
            assert_eq!(split.regions().len(), 2);
            close(split.area(), (w - 2.0 * r) * h, w * h);
            close(split.perimeter(), 2.0 * (w - 2.0 * r) + 4.0 * h, w + h);

            let miss = section(&along.clone().with_offset(e3("0", "0", "1")));
            assert!(miss.regions().is_empty() && miss.centroid().is_none());
            assert_eq!(miss.area(), 0.0);

            if world {
                // tan phi = H / (2 W) keeps the cut inside the side walls.
                let tan = h / (2.0 * w);
                let tilted = Placement::on(PlacementBase::Explicit {
                    origin: e3("0", "0", "0"),
                    normal: e3("0", "-H / (2 * W)", "1"),
                    x_dir: e3("1", "0", "0"),
                });
                let stretch = (1.0 + tan * tan).sqrt();
                close(
                    section(&tilted).area(),
                    (l * w - PI * r * r) * stretch,
                    l * w,
                );
            }
        }
    }
}

#[test]
fn inquiry_failures_are_typed() {
    let mut doc = Document::new();
    set(&mut doc, SETS[0]);
    let (block, hole) = bored(&mut doc, Placement::world());
    let ball = doc.add_feature(
        "ball",
        FeatureKind::Sphere {
            placement: Placement::world().with_offset(e3("10", "0", "0")),
            radius: e("1"),
        },
    );
    let model = doc.regenerate();
    let body = BodyRef::first(hole);
    let on = |body: FeatureId, face: FaceName| {
        Placement::on(PlacementBase::OnFace(FaceRef {
            body: BodyRef::first(body),
            face,
        }))
    };
    let top = on(hole, block_face(block, BlockSide::PosZ));
    assert_eq!(
        model.section(body, &top),
        Err(QueryError::SectionRefused(
            PlaneSectionRefusal::CoincidentFace
        ))
    );
    let touching = Placement::world().with_offset(e3("0", "0", "1"));
    assert_eq!(
        model.section(BodyRef::first(ball), &touching),
        Err(QueryError::SectionRefused(
            PlaneSectionRefusal::TangentContact
        ))
    );
    let consumed = BodyRef::first(block);
    assert_eq!(model.bounds(consumed), Err(QueryError::NotLive(consumed)));
    assert_eq!(model.inertia(consumed), Err(QueryError::NotLive(consumed)));
    let on_consumed = on(block, block_face(block, BlockSide::PosZ));
    assert_eq!(
        model.bounds_in(body, &on_consumed),
        Err(QueryError::NotLive(consumed))
    );
    let unknown = BodyRef {
        feature: hole,
        output: 7,
    };
    assert_eq!(
        model.inertia(unknown),
        Err(QueryError::UnknownBody(unknown))
    );
    // The bore is not planar.
    let bore = on(hole, FaceName::new(hole, FaceRole::CylinderSide));
    assert!(matches!(
        model.placement_frame(&bore),
        Err(QueryError::Placement(failure))
            if matches!(*failure, FeatureFailure::PlacementFace(_))
    ));
    let undefined = Placement::world().with_offset(e3("0", "0", "missing"));
    assert!(matches!(
        model.section(body, &undefined),
        Err(QueryError::Placement(failure))
            if matches!(*failure, FeatureFailure::Expression { .. })
    ));
}
