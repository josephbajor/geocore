//! Role assignment for faces of a profile swept along a path.
//!
//! `sweep_region` journals creations but no segment-to-face map, so faces
//! are classified geometrically. The path's piece frames are rebuilt from
//! the evaluated pieces exactly as the facade lays them out (a line moves
//! the profile frame along its `z`; an arc of radius `R` turning toward
//! `t` rotates it by the turned angle about the axis through
//! `origin + R t` along `z x t`). For each profile segment `k` and path
//! piece `j` the segment's midpoint and in-plane normal are carried to the
//! middle of the piece; a face is swept by `(k, j)` when that point lies
//! on its support and the support's normal there is parallel to the
//! carried normal. Faces of consecutive pieces on one surface are one face
//! (the facade merges them), so a face can be swept by several pieces: it
//! is named by the segment's role plus [`NameStep::Piece`] of the first.
//!
//! Several candidates can lie on one support: the tips of a channel's
//! flanges, or two parallel legs of a path that returns to its line. The
//! face's vertices decide between them: `(k, j)` is confirmed when both
//! ends of segment `k`, carried to the start or end frame of piece `j`,
//! are vertices of the face. When nothing is confirmed (a circle profile
//! has no corners) every candidate counts
//! and the first segment and piece give the name. The caps are the planar
//! faces in the planes of the start and end frames that have a profile
//! corner of that frame as a vertex; a cap without vertices (circles only)
//! goes to the end frame whose profile is nearest, which decides between
//! the coplanar caps of a U-bend because the caps are disjoint. A face
//! matched by nothing stays unnamed; two faces with one name get
//! [`NameStep::Split`] in geometric order.

use kernel::{BodyId, FaceId, Frame, Part, Point3, Vec3};

use super::propagate::discriminate;
use super::{FaceName, FaceNames, FaceRole, NameStep};
use crate::feature::FeatureId;
use crate::geom::{
    GeomError, Rigid, Support, face_point, face_support, face_vertex_positions, tolerance,
};

/// One profile segment: the role of its faces, its end points, its
/// midpoint, and its unit in-plane normal, in the profile plane's
/// `(x, y)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SweepSegment {
    /// Role of the faces it sweeps.
    pub role: FaceRole,
    /// Start and end points (equal for a full circle).
    pub ends: [[f64; 2]; 2],
    /// A point inside the segment.
    pub mid: [f64; 2],
    /// Unit normal of the segment at `mid`.
    pub normal: [f64; 2],
}

/// One evaluated path piece.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PathPiece {
    /// Straight run.
    Line {
        /// Length.
        length: f64,
    },
    /// Arc turning toward `toward` (profile-plane coordinates).
    Arc {
        /// Path radius.
        radius: f64,
        /// Turned angle, radians.
        angle: f64,
        /// Direction toward the arc's centre.
        toward: [f64; 2],
    },
}

/// Motion carrying piece `piece`'s start frame `start` by fraction `t` of
/// the piece.
fn motion(start: &Frame, piece: PathPiece, t: f64) -> Option<Rigid> {
    match piece {
        PathPiece::Line { length } => Some(Rigid::translation(start.z() * (t * length))),
        PathPiece::Arc {
            radius,
            angle,
            toward,
        } => {
            let toward = (start.x() * toward[0] + start.y() * toward[1]).normalized()?;
            let center = start.origin() + toward * radius;
            let axis = start.z().cross(toward).normalized()?;
            Some(Rigid::rotation(center, axis, t * angle))
        }
    }
}

/// Start frames of every piece plus the end frame.
pub fn piece_frames(start: Frame, pieces: &[PathPiece]) -> Option<Vec<Frame>> {
    let mut frames = vec![start];
    let mut current = start;
    for piece in pieces {
        current = motion(&current, *piece, 1.0)?.apply_frame(&current)?;
        frames.push(current);
    }
    Some(frames)
}

/// Signed distance from `p` to the support and the support's unit normal
/// at the nearest point (orientation not significant).
fn distance_and_normal(support: Support, p: Point3) -> Option<(f64, Vec3)> {
    match support {
        Support::Plane { point, normal } => Some(((p - point).dot(normal), normal)),
        Support::Cylinder {
            axis_point,
            axis,
            radius,
        } => {
            let v = p - axis_point;
            let radial = v - axis * v.dot(axis);
            let rho = radial.norm();
            Some((rho - radius, radial.normalized()?))
        }
        Support::Cone {
            axis_point,
            axis,
            radius,
            half_angle,
        } => {
            let (sin, cos) = kcore::math::sincos(half_angle);
            let v = p - axis_point;
            let h = v.dot(axis);
            let radial = (v - axis * h).normalized()?;
            let rho = (v - axis * h).norm();
            let expected = radius + h * sin / cos;
            Some(((rho - expected) * cos, radial * cos - axis * sin))
        }
        Support::Sphere { center, radius } => {
            let v = p - center;
            Some((v.norm() - radius, v.normalized()?))
        }
        Support::Torus {
            center,
            axis,
            major_radius,
            minor_radius,
        } => {
            let v = p - center;
            let radial = (v - axis * v.dot(axis)).normalized()?;
            let w = p - (center + radial * major_radius);
            Some((w.norm() - minor_radius, w.normalized()?))
        }
    }
}

/// Whether one of `vertices` is the point `(p[0], p[1])` of `frame`.
fn has_vertex(vertices: &[Point3], frame: &Frame, p: [f64; 2]) -> bool {
    let p = frame.point_at(p[0], p[1], 0.0);
    let tol = tolerance((p - Point3::new(0.0, 0.0, 0.0)).norm());
    vertices.iter().any(|v| (*v - p).norm() <= tol)
}

/// The cap role of a planar `face` on `support`, if it is a cap.
fn cap_role(
    part: &Part<'_>,
    face: &FaceId,
    support: Support,
    vertices: &[Point3],
    segments: &[SweepSegment],
    ends: &[(FaceRole, &Frame)],
) -> Result<Option<FaceRole>, GeomError> {
    let Support::Plane { point, normal } = support else {
        return Ok(None);
    };
    let tol = tolerance(support.scale());
    let candidates = ends.iter().filter(|(_, frame)| {
        normal.dot(frame.z()).abs() > 1.0 - 1e-9
            && (frame.origin() - point).dot(normal).abs() <= tol
    });
    if !vertices.is_empty() {
        return Ok(candidates
            .into_iter()
            .find(|(_, frame)| {
                segments
                    .iter()
                    .any(|segment| has_vertex(vertices, frame, segment.ends[0]))
            })
            .map(|(role, _)| *role));
    }
    let at = face_point(part, face)?;
    let nearest = |frame: &Frame| {
        segments
            .iter()
            .map(|s| (frame.point_at(s.mid[0], s.mid[1], 0.0) - at).norm())
            .fold(f64::INFINITY, f64::min)
    };
    Ok(candidates
        .into_iter()
        .map(|(role, frame)| (*role, nearest(frame)))
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .map(|(role, _)| role))
}

/// Name the faces of a body swept by feature `feature` (pattern instance
/// `instance`) from `start` along `pieces`.
pub fn name_sweep(
    part: &Part<'_>,
    body: &BodyId,
    start: Frame,
    segments: &[SweepSegment],
    pieces: &[PathPiece],
    (feature, instance): (FeatureId, u32),
) -> Result<FaceNames, GeomError> {
    let frames = piece_frames(start, pieces).ok_or(GeomError::Degenerate)?;
    // Carried midpoint and normal of every (segment, piece).
    let mut probes: Vec<(usize, usize, Point3, Vec3)> = Vec::new();
    for (j, (frame, piece)) in frames.iter().zip(pieces).enumerate() {
        let carry = motion(frame, *piece, 0.5).ok_or(GeomError::Degenerate)?;
        for (k, segment) in segments.iter().enumerate() {
            let p = frame.point_at(segment.mid[0], segment.mid[1], 0.0);
            let n = frame.x() * segment.normal[0] + frame.y() * segment.normal[1];
            probes.push((k, j, carry.apply_point(p), carry.apply_vector(n)));
        }
    }
    let ends: Vec<(FaceRole, &Frame)> = [
        (FaceRole::CapStart, frames.first()),
        (FaceRole::CapEnd, frames.last()),
    ]
    .into_iter()
    .filter_map(|(role, frame)| Some((role, frame?)))
    .collect();
    let name = |role: FaceRole, path: Vec<NameStep>| FaceName {
        feature,
        instance,
        role,
        path,
    };
    let faces: Vec<FaceId> = part.body(body.clone())?.faces()?.collect();
    let mut base = Vec::with_capacity(faces.len());
    for face in faces {
        let support = face_support(part, &face)?;
        let tol = tolerance(support.scale());
        let vertices = face_vertex_positions(part, &face)?;
        if let Some(role) = cap_role(part, &face, support, &vertices, segments, &ends)? {
            base.push((face, Some(name(role, Vec::new())), None));
            continue;
        }
        let hits: Vec<(usize, usize)> = probes
            .iter()
            .filter(|(_, _, p, n)| {
                distance_and_normal(support, *p)
                    .is_some_and(|(d, normal)| d.abs() <= tol && normal.dot(*n).abs() > 1.0 - 1e-7)
            })
            .map(|&(k, j, _, _)| (k, j))
            .collect();
        let confirmed = |&&(k, j): &&(usize, usize)| {
            segments.get(k).is_some_and(|segment| {
                frames.iter().skip(j).take(2).any(|frame| {
                    segment
                        .ends
                        .iter()
                        .all(|end| has_vertex(&vertices, frame, *end))
                })
            })
        };
        let chosen = hits
            .iter()
            .filter(confirmed)
            .min()
            .or_else(|| hits.iter().min());
        let named = chosen.and_then(|&(k, first)| {
            segments.get(k).map(|segment| {
                name(
                    segment.role,
                    vec![NameStep::Piece(u32::try_from(first).unwrap_or(u32::MAX))],
                )
            })
        });
        base.push((face, named, None));
    }
    discriminate(part, base, None)
}
