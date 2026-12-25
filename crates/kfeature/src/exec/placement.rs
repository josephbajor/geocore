//! Evaluation of expressions, placements, and rigid motions.

use std::collections::BTreeMap;

use kernel::{Frame, PartId, Point3, Session, Vec3};

use super::{BuiltBody, Context};
use crate::expr::{Expr, Scope};
use crate::failure::{FeatureFailure, InputError};
use crate::feature::{BodyRef, Placement, PlacementBase, RigidMotion};
use crate::geom::{Rigid, Support, face_support};
use crate::naming::pieces::resolve_piece;

/// Largest accepted pattern count.
pub const MAX_PATTERN_COUNT: u32 = 1000;

/// Read-only evaluation of expressions and placements against the bodies
/// built so far; also serves queries on a regenerated model.
#[derive(Clone, Copy)]
pub(crate) struct View<'a> {
    pub session: &'a Session,
    pub part: &'a PartId,
    pub scope: &'a Scope,
    pub bodies: &'a BTreeMap<BodyRef, BuiltBody>,
}

impl View<'_> {
    fn eval(&self, expr: &Expr) -> Result<f64, FeatureFailure> {
        expr.eval(self.scope)
            .map_err(|error| FeatureFailure::Expression {
                source: expr.source().to_owned(),
                error,
            })
    }

    fn vec3(&self, exprs: &[Expr; 3]) -> Result<Vec3, FeatureFailure> {
        Ok(Vec3::new(
            self.eval(&exprs[0])?,
            self.eval(&exprs[1])?,
            self.eval(&exprs[2])?,
        ))
    }

    /// Evaluate a placement to a frame.
    pub(crate) fn frame(&self, placement: &Placement) -> Result<Frame, FeatureFailure> {
        let degenerate = |_| FeatureFailure::InvalidInput(InputError::DegenerateFrame);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let y = Vec3::new(0.0, 1.0, 0.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let zero = Point3::new(0.0, 0.0, 0.0);
        let base = match &placement.base {
            PlacementBase::WorldXY => Frame::world(),
            PlacementBase::WorldYZ => Frame::new(zero, x, y).map_err(degenerate)?,
            PlacementBase::WorldZX => Frame::new(zero, y, z).map_err(degenerate)?,
            PlacementBase::Explicit {
                origin,
                normal,
                x_dir,
            } => Frame::new(self.vec3(origin)?, self.vec3(normal)?, self.vec3(x_dir)?)
                .map_err(degenerate)?,
            PlacementBase::OnFace(face_ref) => {
                let body = self
                    .bodies
                    .get(&face_ref.body)
                    .ok_or(FeatureFailure::DanglingBody(face_ref.body))?;
                self.face_frame(body, face_ref)?
            }
        };
        let offset = self.vec3(&placement.offset)?;
        let angle = self.eval(&placement.rotation)?;
        let origin = base.point_at(offset.x, offset.y, offset.z);
        let (sin, cos) = kcore::math::sincos(angle);
        let x_dir = base.x() * cos + base.y() * sin;
        Frame::new(origin, base.z(), x_dir).map_err(degenerate)
    }

    fn face_frame(
        &self,
        body: &BuiltBody,
        face_ref: &crate::feature::FaceRef,
    ) -> Result<Frame, FeatureFailure> {
        let dangling = |error| FeatureFailure::DanglingFace {
            face: face_ref.clone(),
            error,
        };
        let part = self
            .session
            .part(self.part.clone())
            .map_err(crate::failure::kernel("part"))?;
        // A face split into coplanar pieces still defines one plane: accept
        // the pieces when every one lies on the same plane.
        let faces = match body.names.resolve(&face_ref.face) {
            Ok(face) => vec![face],
            Err(error @ crate::naming::NameError::Dangling(_)) => {
                let pieces = resolve_piece(&part, &body.names, &face_ref.face)?;
                if pieces.is_empty() {
                    return Err(dangling(error));
                }
                pieces
            }
            Err(error) => return Err(dangling(error)),
        };
        let mut plane: Option<(Point3, Vec3)> = None;
        for face in &faces {
            let support = face_support(&part, face).map_err(FeatureFailure::PlacementFace)?;
            let Support::Plane { point, normal } = support else {
                return Err(FeatureFailure::PlacementFace(
                    crate::geom::GeomError::UnsupportedSurface(crate::geom::CYLINDER_CLASS.into()),
                ));
            };
            match plane {
                None => plane = Some((point, normal)),
                Some((p0, n0)) => {
                    let tol = crate::geom::tolerance(p0.norm());
                    if (normal - n0).norm() > tol || (point - p0).dot(n0).abs() > tol {
                        return Err(dangling(crate::naming::NameError::Ambiguous {
                            name: face_ref.face.to_string(),
                            count: faces.len(),
                        }));
                    }
                }
            }
        }
        let Some((point, normal)) = plane else {
            return Err(dangling(crate::naming::NameError::Dangling(
                face_ref.face.to_string(),
            )));
        };
        let origin = normal * point.dot(normal);
        let hint = if normal.x.abs() < 0.5 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        Frame::new(origin, normal, hint)
            .map_err(|_| FeatureFailure::InvalidInput(InputError::DegenerateFrame))
    }
}

impl Context<'_> {
    /// Evaluate one expression.
    pub(crate) fn eval(&self, expr: &Expr) -> Result<f64, FeatureFailure> {
        self.view().eval(expr)
    }

    /// Evaluate an expression that must be strictly positive.
    pub(crate) fn positive(&self, expr: &Expr, input: &'static str) -> Result<f64, FeatureFailure> {
        let value = self.eval(expr)?;
        if value > 0.0 {
            Ok(value)
        } else {
            Err(InputError::NonPositive { input, value }.into())
        }
    }

    /// Evaluate a count: an integer in `1..=MAX_PATTERN_COUNT`.
    pub(crate) fn count(&self, expr: &Expr) -> Result<u32, FeatureFailure> {
        let value = self.eval(expr)?;
        if value.floor() == value && value >= 1.0 && value <= f64::from(MAX_PATTERN_COUNT) {
            // Exact: integral and in range.
            Ok(value as u32)
        } else {
            Err(InputError::InvalidCount(value).into())
        }
    }

    /// Evaluate a vector.
    pub(crate) fn vec3(&self, exprs: &[Expr; 3]) -> Result<Vec3, FeatureFailure> {
        self.view().vec3(exprs)
    }

    /// Evaluate a unit direction.
    pub(crate) fn direction(
        &self,
        exprs: &[Expr; 3],
        input: &'static str,
    ) -> Result<Vec3, FeatureFailure> {
        self.vec3(exprs)?
            .normalized()
            .ok_or(InputError::DegenerateDirection(input).into())
    }

    /// Evaluate a placement to a frame.
    pub(crate) fn frame(&self, placement: &Placement) -> Result<Frame, FeatureFailure> {
        self.view().frame(placement)
    }

    fn view(&self) -> View<'_> {
        View {
            session: self.session,
            part: &self.part,
            scope: self.scope,
            bodies: self.bodies,
        }
    }

    /// Evaluate a rigid motion.
    pub(crate) fn motion(&self, motion: &RigidMotion) -> Result<Rigid, FeatureFailure> {
        let translation = self.vec3(&motion.translation)?;
        let angle = self.eval(&motion.angle)?;
        let rotation = if angle == 0.0 {
            Rigid::identity()
        } else {
            let axis = self.direction(&motion.axis, "rotation axis")?;
            Rigid::rotation(Point3::new(0.0, 0.0, 0.0), axis, angle)
        };
        Ok(Rigid::translation(translation).compose(rotation))
    }
}
