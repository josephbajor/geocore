//! Role assignment for faces of freshly constructed primitive bodies.
//!
//! The facade's primitive, extrusion, and revolve constructors journal
//! created entities but no lineage, so roles are assigned from the
//! construction geometry the feature itself requested: outward normals in
//! the construction frame for caps and block sides, carrier class for the
//! curved faces of cylinders, cones, spheres, and tori, profile-edge
//! endpoints among a side face's vertices for extrusion sides, and
//! meridian-plane carriers for revolved faces ([`super::revolve`]). Every face
//! must receive exactly one role and every role at most one face, otherwise
//! classification fails closed.

use kernel::{BodyId, FaceId, Frame, Part, Point2};
use ksketch::{ProfileSegment, ProfileSource};

use super::revolve::{RevolveGeometry, revolve_role};
use super::{BlockSide, FaceName, FaceNames, FaceRole};
use crate::feature::FeatureId;
use crate::geom::{GeomError, Support, face_support, face_vertex_positions, tolerance};

/// Why a primitive's faces could not be named.
#[derive(Debug, Clone, PartialEq)]
pub enum ClassifyError {
    /// A facade geometry read failed.
    Geom(GeomError),
    /// Face number `face` (body face order) matched no role.
    Unmatched {
        /// Index in body face order.
        face: usize,
    },
    /// Two faces matched the same role.
    DuplicateRole(FaceRole),
}

impl From<GeomError> for ClassifyError {
    fn from(error: GeomError) -> Self {
        ClassifyError::Geom(error)
    }
}

/// Construction description of a primitive body.
#[derive(Debug, Clone, Copy)]
pub enum Construction<'a> {
    /// Block centered on `frame`.
    Block,
    /// Cylinder (or hole tool) based at `frame` along `+z` with `height`.
    Cylinder {
        /// Height along `+z`.
        height: f64,
    },
    /// Sketch-region sweep from local `z = start` to `z = end`; segment
    /// coordinates are local `(x, y)`.
    Region {
        /// Every loop (outer loops and holes) of the swept profile.
        loops: &'a [&'a [ProfileSegment]],
        /// Local `z` of the profile plane.
        start: f64,
        /// Local `z` of the far cap.
        end: f64,
    },
    /// Sphere centered on `frame`.
    Sphere {
        /// Radius (tolerance scale).
        radius: f64,
    },
    /// Cone frustum based at `frame` along `+z`.
    Cone {
        /// Largest dimension (tolerance scale).
        size: f64,
    },
    /// Torus about `frame`'s `z`.
    Torus {
        /// Outer radius (tolerance scale).
        size: f64,
    },
    /// Profile revolved about an axis in `frame`'s `(x, y)` plane.
    Revolve(RevolveGeometry<'a>),
    /// Polygon extrusion from local `z = start` to `z = end`.
    Extrude {
        /// Outer profile points in local `(x, y)`.
        outer: &'a [Point2],
        /// Hole profile points in local `(x, y)`.
        holes: &'a [Vec<Point2>],
        /// Local `z` of the profile plane.
        start: f64,
        /// Local `z` of the far cap.
        end: f64,
    },
}

/// Name every face of `body`, built by `feature` (instance `instance`) from
/// `construction` in `frame`.
pub fn classify(
    part: &Part<'_>,
    body: &BodyId,
    frame: &Frame,
    construction: Construction<'_>,
    feature: FeatureId,
    instance: u32,
) -> Result<FaceNames, ClassifyError> {
    let faces: Vec<FaceId> = part
        .body(body.clone())
        .map_err(GeomError::from)?
        .faces()
        .map_err(GeomError::from)?
        .collect();
    let scale = scale_of(frame, construction);
    let tol = tolerance(scale);
    let mut entries = Vec::with_capacity(faces.len());
    let mut used: Vec<FaceRole> = Vec::with_capacity(faces.len());
    for (index, face) in faces.into_iter().enumerate() {
        let support = face_support(part, &face)?;
        let role = match construction {
            Construction::Block => block_role(frame, support, tol),
            Construction::Cylinder { .. } => cylinder_role(frame, support, tol),
            Construction::Extrude {
                outer,
                holes,
                start,
                end,
            } => match support {
                Support::Plane { normal, point } if normal.dot(frame.z()).abs() > 1.0 - tol => {
                    let z = frame.to_local(point).z;
                    if (z - start).abs() <= tol {
                        Some(FaceRole::CapStart)
                    } else if (z - end).abs() <= tol {
                        Some(FaceRole::CapEnd)
                    } else {
                        None
                    }
                }
                Support::Plane { .. } => {
                    let local: Vec<Point2> = face_vertex_positions(part, &face)?
                        .into_iter()
                        .map(|p| {
                            let l = frame.to_local(p);
                            Point2::new(l.x, l.y)
                        })
                        .collect();
                    side_role(&local, outer, holes, tol)
                }
                _ => None,
            },
            Construction::Region { loops, start, end } => {
                region_role(part, &face, frame, support, loops, [start, end], tol)?
            }
            Construction::Sphere { .. }
            | Construction::Cone { .. }
            | Construction::Torus { .. } => primitive_role(frame, support, construction, tol),
            Construction::Revolve(geometry) => {
                revolve_role(part, &face, frame, support, geometry, tol)?
            }
        }
        .ok_or(ClassifyError::Unmatched { face: index })?;
        if used.contains(&role) {
            return Err(ClassifyError::DuplicateRole(role));
        }
        used.push(role);
        entries.push((
            face,
            Some(FaceName {
                feature,
                instance,
                role,
                path: Vec::new(),
            }),
        ));
    }
    Ok(FaceNames::new(entries))
}

fn scale_of(frame: &Frame, construction: Construction<'_>) -> f64 {
    let origin = frame.origin();
    let mut scale = origin.x.abs().max(origin.y.abs()).max(origin.z.abs());
    match construction {
        Construction::Block => {}
        Construction::Cylinder { height } => scale = scale.max(height.abs()),
        Construction::Sphere { radius: size }
        | Construction::Cone { size }
        | Construction::Torus { size } => scale = scale.max(size.abs()),
        Construction::Revolve(geometry) => {
            for segment in geometry.segments {
                let (points, radius) = segment.shape.extent_points();
                for p in points {
                    scale = scale.max(p[0].abs() + radius).max(p[1].abs() + radius);
                }
            }
            for p in geometry.axis {
                scale = scale.max(p[0].abs()).max(p[1].abs());
            }
        }
        Construction::Extrude {
            outer,
            holes,
            start,
            end,
        } => {
            for p in outer.iter().chain(holes.iter().flatten()) {
                scale = scale.max(p.x.abs()).max(p.y.abs());
            }
            scale = scale.max(start.abs()).max(end.abs());
        }
        Construction::Region { loops, start, end } => {
            for segment in loops.iter().flat_map(|l| l.iter()) {
                let (points, radius) = match *segment {
                    ProfileSegment::Line { start, end, .. } => ([start, end, end], 0.0),
                    ProfileSegment::Arc {
                        start,
                        end,
                        center,
                        radius,
                        ..
                    } => ([start, end, center], radius),
                    ProfileSegment::Circle { center, radius, .. } => ([center; 3], radius),
                    // Refused when the sketch is solved.
                    _ => ([[f64::NAN; 2]; 3], 0.0),
                };
                for p in points {
                    scale = scale.max(p[0].abs() + radius).max(p[1].abs() + radius);
                }
            }
            scale = scale.max(start.abs()).max(end.abs());
        }
    }
    scale
}

/// Role of one face of a swept sketch region: caps by plane height, line
/// sides by both segment endpoints among the face's vertices, arc and
/// circle sides by carrier center and radius (arcs sharing a carrier are
/// told apart by their endpoints).
fn region_role(
    part: &Part<'_>,
    face: &FaceId,
    frame: &Frame,
    support: Support,
    loops: &[&[ProfileSegment]],
    caps: [f64; 2],
    tol: f64,
) -> Result<Option<FaceRole>, GeomError> {
    let segments = loops.iter().flat_map(|l| l.iter());
    let local_vertices = || -> Result<Vec<Point2>, GeomError> {
        Ok(face_vertex_positions(part, face)?
            .into_iter()
            .map(|p| {
                let l = frame.to_local(p);
                Point2::new(l.x, l.y)
            })
            .collect())
    };
    let near = |a: [f64; 2], b: &Point2| (a[0] - b.x).abs() <= tol && (a[1] - b.y).abs() <= tol;
    let candidates: Vec<(ProfileSource, Option<[[f64; 2]; 2]>)> = match support {
        Support::Plane { normal, point } if normal.dot(frame.z()).abs() > 1.0 - tol => {
            let z = frame.to_local(point).z;
            return Ok(if (z - caps[0]).abs() <= tol {
                Some(FaceRole::CapStart)
            } else if (z - caps[1]).abs() <= tol {
                Some(FaceRole::CapEnd)
            } else {
                None
            });
        }
        Support::Plane { .. } => {
            let vertices = local_vertices()?;
            let has = |p: [f64; 2]| vertices.iter().any(|v| near(p, v));
            segments
                .filter_map(|segment| match *segment {
                    ProfileSegment::Line {
                        start, end, source, ..
                    } if has(start) && has(end) => Some((ProfileSource::Line(source), None)),
                    _ => None,
                })
                .collect()
        }
        Support::Cylinder {
            axis_point,
            axis,
            radius,
        } if axis.dot(frame.z()).abs() > 1.0 - tol => {
            let c = frame.to_local(axis_point);
            let on_carrier = |center: [f64; 2], r: f64| {
                near(center, &Point2::new(c.x, c.y)) && (r - radius).abs() <= tol
            };
            segments
                .filter_map(|segment| match *segment {
                    ProfileSegment::Arc {
                        start,
                        end,
                        center,
                        radius,
                        source,
                        ..
                    } if on_carrier(center, radius) => {
                        Some((ProfileSource::Arc(source), Some([start, end])))
                    }
                    ProfileSegment::Circle {
                        center,
                        radius,
                        source,
                        ..
                    } if on_carrier(center, radius) => Some((ProfileSource::Circle(source), None)),
                    _ => None,
                })
                .collect()
        }
        _ => Vec::new(),
    };
    let chosen: Vec<ProfileSource> = if candidates.len() > 1 {
        let vertices = local_vertices()?;
        candidates
            .into_iter()
            .filter(|(_, ends)| {
                ends.is_some_and(|ends| ends.iter().all(|p| vertices.iter().any(|v| near(*p, v))))
            })
            .map(|(source, _)| source)
            .collect()
    } else {
        candidates.into_iter().map(|(source, _)| source).collect()
    };
    Ok(match chosen.as_slice() {
        [source] => Some(FaceRole::SketchSide(*source)),
        _ => None,
    })
}

/// Roles of sphere, cone, and torus faces: the single closed face of a
/// sphere or torus, a cone's lateral face and its caps by normal.
fn primitive_role(
    frame: &Frame,
    support: Support,
    construction: Construction<'_>,
    tol: f64,
) -> Option<FaceRole> {
    let coaxial = |point: kernel::Point3, axis: kernel::Vec3| {
        let v = point - frame.origin();
        axis.dot(frame.z()).abs() > 1.0 - tol && (v - frame.z() * v.dot(frame.z())).norm() <= tol
    };
    match (construction, support) {
        (Construction::Sphere { .. }, Support::Sphere { center, .. })
            if (center - frame.origin()).norm() <= tol =>
        {
            Some(FaceRole::SphereFace)
        }
        (Construction::Torus { .. }, Support::Torus { center, axis, .. })
            if coaxial(center, axis) =>
        {
            Some(FaceRole::TorusFace)
        }
        (
            Construction::Cone { .. },
            Support::Cone {
                axis_point, axis, ..
            },
        ) if coaxial(axis_point, axis) => Some(FaceRole::ConeSide),
        (Construction::Cone { .. }, Support::Plane { .. }) => cylinder_role(frame, support, tol),
        _ => None,
    }
}

fn block_role(frame: &Frame, support: Support, tol: f64) -> Option<FaceRole> {
    let Support::Plane { normal, .. } = support else {
        return None;
    };
    let components = [
        normal.dot(frame.x()),
        normal.dot(frame.y()),
        normal.dot(frame.z()),
    ];
    let sides = [
        (BlockSide::NegX, BlockSide::PosX),
        (BlockSide::NegY, BlockSide::PosY),
        (BlockSide::NegZ, BlockSide::PosZ),
    ];
    components
        .iter()
        .zip(sides)
        .find(|(c, _)| c.abs() > 1.0 - tol)
        .map(|(c, (neg, pos))| FaceRole::BlockFace(if *c < 0.0 { neg } else { pos }))
}

fn cylinder_role(frame: &Frame, support: Support, tol: f64) -> Option<FaceRole> {
    match support {
        Support::Cylinder { axis, .. } if axis.dot(frame.z()).abs() > 1.0 - tol => {
            Some(FaceRole::CylinderSide)
        }
        Support::Plane { normal, .. } => {
            let c = normal.dot(frame.z());
            if c < -(1.0 - tol) {
                Some(FaceRole::CapStart)
            } else if c > 1.0 - tol {
                Some(FaceRole::CapEnd)
            } else {
                None
            }
        }
        _ => None,
    }
}

/// The unique profile edge whose two endpoints are both among the face's
/// vertices (in local `(x, y)`).
fn side_role(
    vertices: &[Point2],
    outer: &[Point2],
    holes: &[Vec<Point2>],
    tol: f64,
) -> Option<FaceRole> {
    let has = |p: &Point2| {
        vertices
            .iter()
            .any(|v| (v.x - p.x).abs() <= tol && (v.y - p.y).abs() <= tol)
    };
    let mut found = None;
    let mut matches = 0usize;
    let loops = core::iter::once((None, outer)).chain(
        holes
            .iter()
            .enumerate()
            .map(|(h, ring)| (Some(h), ring.as_slice())),
    );
    for (hole, ring) in loops {
        for (i, a) in ring.iter().enumerate() {
            let Some(b) = ring.get((i + 1) % ring.len()) else {
                continue;
            };
            if has(a) && has(b) {
                matches += 1;
                let edge = u32::try_from(i).ok()?;
                found = Some(match hole {
                    None => FaceRole::Side(edge),
                    Some(h) => FaceRole::HoleSide {
                        hole: u32::try_from(h).ok()?,
                        edge,
                    },
                });
            }
        }
    }
    (matches == 1).then_some(found).flatten()
}
