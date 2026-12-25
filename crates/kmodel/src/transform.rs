//! Similarity transforms of the neutral boundary form.
//!
//! A [`Transform`] is a plain value `p ↦ s·Q·p + t`: an orthogonal map `Q`
//! (a rotation, or a rotation composed with one reflection), a uniform
//! positive scale `s`, and a translation `t`. Rigid motions, reflections in
//! a plane, uniform scaling about a point and every composition of them are
//! representable. [`transform`] maps a whole [`Brep`] through one transform
//! and re-establishes every convention of [`crate::brep`] on the image.
//!
//! # Carrier re-framing
//!
//! Every carrier frame `(o, x, y, z)` maps to the right-handed frame
//! `(T o, Q x, (Q z) × (Q x), Q z)`. Under an orientation-preserving map the
//! middle axis is `Q y` and every carrier keeps its parameterization:
//! circle, ellipse, sphere, torus and cone parameters are unchanged and line
//! parameters scale by `s`. Under an orientation-reversing map the middle
//! axis is `−Q y`, so the image of the point at angle `u` is the point at
//! angle `−u` of the new carrier: circle and ellipse parameters, and the
//! longitude of cylinders, cones, spheres and tori, are negated. The axis
//! `z` is never flipped, so cone nappes and half-angles, sphere latitudes,
//! torus tube angles and plane normals carry over unchanged. Lines are
//! re-directed to `−Q d`, which negates their parameter as well. A general
//! intersection curve is the intersection of the images of its two surfaces;
//! its definition is mapped (see [`crate::ssi`]) and its parameter, which is
//! angular, behaves like a circle's.
//!
//! # Orientation
//!
//! The image of an outward normal is outward, and every natural surface
//! normal (a plane's `z`, away from an axis, centre or spine) maps to the
//! natural normal of the image carrier, so face senses never change. An
//! orientation-reversing map turns every counter-clockwise loop clockwise;
//! negating every carrier parameter reverses every edge (its range becomes
//! `(−hi, −lo)` and its vertices swap), and reversing the order of every
//! loop's uses while keeping their senses restores counter-clockwise loops
//! with every edge still used once in each direction. Arc ranges are shifted
//! by whole turns so that they start in `[0, 2π)`.
//!
//! Vertex, edge and face `sources` are carried over unchanged.

use core::fmt;
use std::sync::Arc;

use kcore::math::sincos;
use kgeom::curve::{Circle, Ellipse, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
use kgeom::vec::{Point3, Vec3};

use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepSurface, BrepVertex, EdgeSpan, SplineTable,
};
use crate::ssi::Similarity;

#[cfg(test)]
mod tests;
#[cfg(test)]
mod tests_mirror;

/// Why a transform could not be constructed or applied.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum TransformError {
    /// A point, vector or angle given to a constructor, or a composed
    /// translation, is not finite.
    NonFinite,
    /// A scale factor is not finite, not positive, or not a normal float, or
    /// a composition made it so.
    DegenerateScale,
    /// A reflection normal or a rotation axis has no usable length.
    ZeroDirection,
    /// An edge names a curve outside the curve table.
    DanglingIndex,
    /// The image of some carrier, vertex or edge range overflows, underflows
    /// to a zero radius, or collapses an edge range.
    ImageNotRepresentable,
}

impl fmt::Display for TransformError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NonFinite => "transform input is not finite",
            Self::DegenerateScale => "scale factor is not finite and positive",
            Self::ZeroDirection => "reflection normal or rotation axis has zero length",
            Self::DanglingIndex => "an edge names a curve outside the table",
            Self::ImageNotRepresentable => "transformed geometry is not representable",
        })
    }
}

impl core::error::Error for TransformError {}

/// A similarity `p ↦ s·Q·p + t`, possibly orientation-reversing.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Transform {
    /// Images of the world axes under `Q` (the columns of `Q`).
    axes: [Vec3; 3],
    /// Uniform scale `s > 0`.
    scale: f64,
    /// Translation `t`.
    offset: Vec3,
    /// Whether `Q` reverses orientation (determinant `−1`).
    reverses: bool,
}

fn finite(v: Vec3) -> bool {
    v.x.is_finite() && v.y.is_finite() && v.z.is_finite()
}

fn unit(direction: Vec3) -> Result<Vec3, TransformError> {
    if !finite(direction) {
        return Err(TransformError::NonFinite);
    }
    direction.normalized().ok_or(TransformError::ZeroDirection)
}

/// Finite, positive and normal (`is_normal` excludes zero, subnormals,
/// infinities and NaN).
fn valid_scale(scale: f64) -> bool {
    scale.is_normal() && scale > 0.0
}

impl Transform {
    /// The identity.
    pub const fn identity() -> Self {
        Self {
            axes: [
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            ],
            scale: 1.0,
            offset: Vec3::new(0.0, 0.0, 0.0),
            reverses: false,
        }
    }

    /// Translation by `offset`.
    pub fn translation(offset: Vec3) -> Result<Self, TransformError> {
        if !finite(offset) {
            return Err(TransformError::NonFinite);
        }
        Ok(Self {
            offset,
            ..Self::identity()
        })
    }

    /// The rigid motion taking world coordinates to `frame` coordinates:
    /// the world origin to `frame.origin()` and the world axes to the frame
    /// axes, as [`Frame::point_at`] does.
    pub fn placement(frame: &Frame) -> Result<Self, TransformError> {
        let parts = [frame.origin(), frame.x(), frame.y(), frame.z()];
        if !parts.into_iter().all(finite) {
            return Err(TransformError::NonFinite);
        }
        Ok(Self {
            axes: [frame.x(), frame.y(), frame.z()],
            scale: 1.0,
            offset: frame.origin(),
            reverses: false,
        })
    }

    /// Rotation by `angle` radians, right-handed about the axis through
    /// `point` along `axis`.
    pub fn rotation(point: Point3, axis: Vec3, angle: f64) -> Result<Self, TransformError> {
        if !finite(point) || !angle.is_finite() {
            return Err(TransformError::NonFinite);
        }
        let k = unit(axis)?;
        let (sin, cos) = sincos(angle);
        // Rodrigues: R v = v cos + (k × v) sin + k (k · v)(1 − cos).
        let rotate = |v: Vec3| v * cos + k.cross(v) * sin + k * (k.dot(v) * (1.0 - cos));
        let linear = Self {
            axes: [
                rotate(Vec3::new(1.0, 0.0, 0.0)),
                rotate(Vec3::new(0.0, 1.0, 0.0)),
                rotate(Vec3::new(0.0, 0.0, 1.0)),
            ],
            ..Self::identity()
        };
        Ok(linear.about(point))
    }

    /// Reflection in the plane through `point` with normal `normal`.
    pub fn reflection(point: Point3, normal: Vec3) -> Result<Self, TransformError> {
        if !finite(point) {
            return Err(TransformError::NonFinite);
        }
        let n = unit(normal)?;
        let reflect = |v: Vec3| v - n * (2.0 * n.dot(v));
        let linear = Self {
            axes: [
                reflect(Vec3::new(1.0, 0.0, 0.0)),
                reflect(Vec3::new(0.0, 1.0, 0.0)),
                reflect(Vec3::new(0.0, 0.0, 1.0)),
            ],
            reverses: true,
            ..Self::identity()
        };
        Ok(linear.about(point))
    }

    /// Uniform scaling by `factor` about `center`.
    pub fn scaling(center: Point3, factor: f64) -> Result<Self, TransformError> {
        if !finite(center) {
            return Err(TransformError::NonFinite);
        }
        if !valid_scale(factor) {
            return Err(TransformError::DegenerateScale);
        }
        let linear = Self {
            scale: factor,
            ..Self::identity()
        };
        Ok(linear.about(center))
    }

    /// This transform's linear part re-centred to fix `point`.
    fn about(mut self, point: Point3) -> Self {
        self.offset = point - self.linear(point);
        self
    }

    /// `s·Q·v`, without the translation.
    fn linear(&self, v: Vec3) -> Vec3 {
        (self.axes[0] * v.x + self.axes[1] * v.y + self.axes[2] * v.z) * self.scale
    }

    /// The composition that applies `self` first and then `next`.
    pub fn then(&self, next: &Transform) -> Result<Self, TransformError> {
        let scale = self.scale * next.scale;
        if !valid_scale(scale) {
            return Err(TransformError::DegenerateScale);
        }
        let composed = Self {
            axes: self.axes.map(|axis| next.direction(axis)),
            scale,
            offset: next.point(self.offset),
            reverses: self.reverses != next.reverses,
        };
        if !finite(composed.offset) || !composed.axes.into_iter().all(finite) {
            return Err(TransformError::NonFinite);
        }
        Ok(composed)
    }

    /// The inverse transform.
    pub fn inverse(&self) -> Result<Self, TransformError> {
        let scale = 1.0 / self.scale;
        if !valid_scale(scale) {
            return Err(TransformError::DegenerateScale);
        }
        // Qᵀ has the rows of Q as its columns.
        let [a, b, c] = self.axes;
        let axes = [
            Vec3::new(a.x, b.x, c.x),
            Vec3::new(a.y, b.y, c.y),
            Vec3::new(a.z, b.z, c.z),
        ];
        let mut inverse = Self {
            axes,
            scale,
            offset: Vec3::new(0.0, 0.0, 0.0),
            reverses: self.reverses,
        };
        inverse.offset = -inverse.linear(self.offset);
        if !finite(inverse.offset) {
            return Err(TransformError::NonFinite);
        }
        Ok(inverse)
    }

    /// Image of a point.
    pub fn point(&self, p: Point3) -> Point3 {
        self.offset + self.linear(p)
    }

    /// Image of a vector, scaled: `s·Q·v`.
    pub fn vector(&self, v: Vec3) -> Vec3 {
        self.linear(v)
    }

    /// Image of a direction under the orthogonal part alone: `Q·v`.
    pub fn direction(&self, v: Vec3) -> Vec3 {
        self.axes[0] * v.x + self.axes[1] * v.y + self.axes[2] * v.z
    }

    /// Uniform scale factor `s`.
    pub const fn scale(&self) -> f64 {
        self.scale
    }

    /// Translation `t`, the image of the origin.
    pub const fn offset(&self) -> Vec3 {
        self.offset
    }

    /// Whether the transform reverses orientation (mirrors).
    pub const fn reverses_orientation(&self) -> bool {
        self.reverses
    }

    /// Whether the transform is a rigid motion: scale one, no reflection.
    pub fn is_rigid(&self) -> bool {
        self.scale == 1.0 && !self.reverses
    }

    /// Image of a carrier frame: `(T o, Q x, (Q z) × (Q x), Q z)`.
    fn frame(&self, frame: &Frame) -> Result<Frame, TransformError> {
        let origin = self.point(frame.origin());
        if !finite(origin) {
            return Err(TransformError::ImageNotRepresentable);
        }
        Frame::new(origin, self.direction(frame.z()), self.direction(frame.x()))
            .map_err(|_| TransformError::ImageNotRepresentable)
    }

    /// Image of a positive length.
    fn length(&self, length: f64) -> Result<f64, TransformError> {
        let image = length * self.scale;
        if image.is_finite() && image > 0.0 {
            Ok(image)
        } else {
            Err(TransformError::ImageNotRepresentable)
        }
    }

    fn surface(&self, surface: &BrepSurface) -> Result<BrepSurface, TransformError> {
        let rejected = |_| TransformError::ImageNotRepresentable;
        Ok(match surface {
            BrepSurface::Plane(plane) => BrepSurface::Plane(Plane::new(self.frame(plane.frame())?)),
            BrepSurface::Cylinder(cylinder) => BrepSurface::Cylinder(
                Cylinder::new(
                    self.frame(cylinder.frame())?,
                    self.length(cylinder.radius())?,
                )
                .map_err(rejected)?,
            ),
            BrepSurface::Cone(cone) => BrepSurface::Cone(
                Cone::new(
                    self.frame(cone.frame())?,
                    self.length(cone.radius())?,
                    cone.half_angle(),
                )
                .map_err(rejected)?,
            ),
            BrepSurface::Sphere(sphere) => BrepSurface::Sphere(
                Sphere::new(self.frame(sphere.frame())?, self.length(sphere.radius())?)
                    .map_err(rejected)?,
            ),
            BrepSurface::Torus(torus) => {
                let major = self.length(torus.major_radius())?;
                let minor = self.length(torus.minor_radius())?;
                BrepSurface::Torus(
                    Torus::new(self.frame(torus.frame())?, major, minor).map_err(rejected)?,
                )
            }
            // The table is mapped as a whole; handles keep their index.
            BrepSurface::Spline(handle) => BrepSurface::Spline(*handle),
        })
    }

    /// Image of a carrier; a spline handle stands for the mapped table.
    pub(crate) fn curve(&self, curve: &BrepCurve) -> Result<BrepCurve, TransformError> {
        let rejected = |_| TransformError::ImageNotRepresentable;
        Ok(match curve {
            BrepCurve::Line(line) => {
                let origin = self.point(line.origin());
                let direction = self.direction(line.dir());
                let direction = if self.reverses { -direction } else { direction };
                if !finite(origin) {
                    return Err(TransformError::ImageNotRepresentable);
                }
                BrepCurve::Line(Line::new(origin, direction).map_err(rejected)?)
            }
            BrepCurve::Circle(circle) => BrepCurve::Circle(
                Circle::new(self.frame(circle.frame())?, self.length(circle.radius())?)
                    .map_err(rejected)?,
            ),
            BrepCurve::Ellipse(ellipse) => BrepCurve::Ellipse(
                Ellipse::new(
                    self.frame(ellipse.frame())?,
                    self.length(ellipse.major_radius())?,
                    self.length(ellipse.minor_radius())?,
                )
                .map_err(rejected)?,
            ),
            BrepCurve::Intersection(curve) => {
                let image = curve.image(&Similarity {
                    surface: &|surface| self.surface(surface),
                    frame: &|frame| self.frame(frame),
                    length: &|length| self.length(length),
                    reverses: self.reverses,
                })?;
                if !image.is_finite() {
                    return Err(TransformError::ImageNotRepresentable);
                }
                BrepCurve::Intersection(image)
            }
            // As for surfaces; the width of the domain, the period, is kept.
            BrepCurve::Spline(handle) => BrepCurve::Spline(*handle),
        })
    }

    /// Images of the splines, in order: control points are mapped; under a
    /// reflection the parameter of a curve and the first parameter of a
    /// surface change sign.
    fn splines(&self, table: &SplineTable) -> Result<SplineTable, TransformError> {
        let rejected = |_| TransformError::ImageNotRepresentable;
        let curves = table
            .curves
            .iter()
            .map(|c| c.image(|p| self.point(p), self.reverses).map(Arc::new))
            .collect::<Result<_, _>>()
            .map_err(rejected)?;
        let surfaces = table
            .surfaces
            .iter()
            .map(|s| s.image(|p| self.point(p), self.reverses).map(Arc::new))
            .collect::<Result<_, _>>()
            .map_err(rejected)?;
        Ok(SplineTable { curves, surfaces })
    }

    /// Image of an edge range on a carrier: a line's parameter is a length,
    /// every other one an angle that keeps its value; the image window of a
    /// closed carrier starts at a non-negative parameter.
    fn range(&self, curve: &BrepCurve, (lo, hi): (f64, f64)) -> Result<(f64, f64), TransformError> {
        let scale = match curve {
            BrepCurve::Line(_) => self.scale,
            _ => 1.0,
        };
        let (lo, hi) = if self.reverses {
            let (lo, hi) = (-hi * scale, -lo * scale);
            match curve.period() {
                Some(period) if lo < 0.0 => {
                    let turns = (-lo / period).ceil() * period;
                    (lo + turns, hi + turns)
                }
                _ => (lo, hi),
            }
        } else {
            (lo * scale, hi * scale)
        };
        if lo.is_finite() && hi.is_finite() && lo < hi {
            Ok((lo, hi))
        } else {
            Err(TransformError::ImageNotRepresentable)
        }
    }
}

/// Map every solid of `brep` through `transform`.
///
/// The image of a form that satisfies [`crate::check::check_brep`] satisfies
/// it as well, with every convention of [`crate::brep`] re-established (see
/// the module documentation). Table order and every index are preserved, so
/// face, edge and vertex `k` of the image are the images of those of the
/// input. The result is deterministic and the function never panics.
pub fn transform(brep: &Brep, transform: &Transform) -> Result<Brep, TransformError> {
    let surfaces = brep
        .surfaces
        .iter()
        .map(|surface| transform.surface(surface))
        .collect::<Result<Vec<_>, _>>()?;
    let curves = brep
        .curves
        .iter()
        .map(|curve| transform.curve(curve))
        .collect::<Result<Vec<_>, _>>()?;
    let vertices = brep
        .vertices
        .iter()
        .map(|vertex| {
            let point = transform.point(vertex.point);
            if finite(point) {
                Ok(BrepVertex {
                    point,
                    source: vertex.source,
                })
            } else {
                Err(TransformError::ImageNotRepresentable)
            }
        })
        .collect::<Result<Vec<_>, _>>()?;
    let edges = brep
        .edges
        .iter()
        .map(|edge| {
            let curve = brep
                .curves
                .get(edge.curve.0)
                .ok_or(TransformError::DanglingIndex)?;
            let span = match edge.span {
                EdgeSpan::Ring => EdgeSpan::Ring,
                EdgeSpan::Bounded {
                    range,
                    vertices: [start, end],
                } => EdgeSpan::Bounded {
                    range: transform.range(curve, range)?,
                    vertices: if transform.reverses {
                        [end, start]
                    } else {
                        [start, end]
                    },
                },
            };
            Ok(BrepEdge {
                curve: edge.curve,
                span,
                sources: edge.sources.clone(),
            })
        })
        .collect::<Result<Vec<_>, _>>()?;
    let faces = brep
        .faces
        .iter()
        .map(|face| BrepFace {
            surface: face.surface,
            sense: face.sense,
            loops: face
                .loops
                .iter()
                .map(|boundary| {
                    let mut uses = boundary.uses.clone();
                    if transform.reverses {
                        uses.reverse();
                    }
                    BrepLoop { uses }
                })
                .collect(),
            sources: face.sources.clone(),
        })
        .collect();
    Ok(Brep {
        surfaces,
        curves,
        vertices,
        edges,
        faces,
        solids: brep.solids.clone(),
        splines: transform.splines(&brep.splines)?,
    })
}
