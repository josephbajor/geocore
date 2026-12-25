//! Walks over the expression inputs of a feature.

use super::{
    ChamferShape, FaceSurface, FeatureKind, HoleDepth, PathSegment, PatternLayout, Placement,
    PlacementBase, Profile, RevolveAxis, RevolveExtent,
};
use crate::expr::Expr;

impl FeatureKind {
    /// Every expression input, in a fixed order.
    pub fn exprs(&self) -> Vec<&Expr> {
        let mut out = Vec::new();
        if let Some(placement) = self.placement() {
            placement_exprs(placement, &mut out);
        }
        match self {
            FeatureKind::Block { size, .. } => out.extend(size.iter()),
            FeatureKind::Cylinder { radius, height, .. } => out.extend([radius, height]),
            FeatureKind::Sphere { radius, .. } => out.push(radius),
            FeatureKind::Cone {
                base_radius,
                top_radius,
                height,
                ..
            } => out.extend([base_radius, top_radius, height]),
            FeatureKind::Torus {
                major_radius,
                minor_radius,
                ..
            } => out.extend([major_radius, minor_radius]),
            FeatureKind::Extrude {
                profile,
                distance,
                options,
                ..
            } => {
                profile_exprs(profile, &mut out);
                out.push(distance);
                options.exprs(&mut out);
            }
            FeatureKind::Revolve {
                profile,
                axis,
                extent,
                ..
            } => {
                profile_exprs(profile, &mut out);
                if let RevolveAxis::Points(points) = axis {
                    out.extend(points.iter().flatten());
                }
                if let RevolveExtent::Angle(angle) = extent {
                    out.push(angle);
                }
            }
            FeatureKind::Sketch(def) => out.extend(def.bindings.iter().map(|b| &b.value)),
            FeatureKind::Hole {
                position,
                diameter,
                depth,
                ..
            } => {
                out.extend(position.iter());
                out.push(diameter);
                if let HoleDepth::Blind(depth) = depth {
                    out.push(depth);
                }
            }
            FeatureKind::Boolean { .. } => {}
            FeatureKind::Pattern { layout, .. } => layout_exprs(layout, &mut out),
            FeatureKind::Transform { motion, .. } | FeatureKind::MoveFaces { motion, .. } => {
                out.extend(motion.translation.iter().chain(motion.axis.iter()));
                out.push(&motion.angle);
            }
            FeatureKind::Chamfer {
                distance, shape, ..
            } => {
                out.push(distance);
                match shape {
                    ChamferShape::Equal => {}
                    ChamferShape::Distances { other: size, .. }
                    | ChamferShape::Angle { angle: size, .. } => out.push(size),
                }
            }
            FeatureKind::Fillet { radius, .. } => out.push(radius),
            FeatureKind::Shell { thickness, .. } => out.push(thickness),
            FeatureKind::OffsetFaces { faces, .. } => out.extend(faces.iter().map(|(_, d)| d)),
            FeatureKind::Mirror { .. } => {}
            FeatureKind::Scale { center, factor, .. } => {
                out.extend(center.iter());
                out.push(factor);
            }
            FeatureKind::Sweep { profile, path, .. } => {
                profile_exprs(profile, &mut out);
                for piece in path {
                    match piece {
                        PathSegment::Line { length } => out.push(length),
                        PathSegment::Arc {
                            radius,
                            angle,
                            toward,
                        } => {
                            out.extend([radius, angle]);
                            out.extend(toward.iter());
                        }
                    }
                }
            }
            FeatureKind::BodyPattern { layout, .. } => layout_exprs(layout, &mut out),
            FeatureKind::Draft { angle, .. } => out.push(angle),
            FeatureKind::ReplaceFace { surface, .. } => match surface {
                FaceSurface::Plane => {}
                FaceSurface::Cylinder { radius } | FaceSurface::Sphere { radius } => {
                    out.push(radius);
                }
            },
        }
        out
    }

    /// Apply `f` to every expression input, in the order of [`Self::exprs`].
    pub fn exprs_mut(&mut self, f: &mut dyn FnMut(&mut Expr)) {
        if let Some(placement) = self.placement_mut() {
            placement_exprs_mut(placement, f);
        }
        match self {
            FeatureKind::Block { size, .. } => size.iter_mut().for_each(&mut *f),
            FeatureKind::Cylinder { radius, height, .. } => {
                f(radius);
                f(height);
            }
            FeatureKind::Sphere { radius, .. } => f(radius),
            FeatureKind::Cone {
                base_radius,
                top_radius,
                height,
                ..
            } => {
                f(base_radius);
                f(top_radius);
                f(height);
            }
            FeatureKind::Torus {
                major_radius,
                minor_radius,
                ..
            } => {
                f(major_radius);
                f(minor_radius);
            }
            FeatureKind::Extrude {
                profile,
                distance,
                options,
                ..
            } => {
                profile_exprs_mut(profile, f);
                f(distance);
                options.exprs_mut(f);
            }
            FeatureKind::Revolve {
                profile,
                axis,
                extent,
                ..
            } => {
                profile_exprs_mut(profile, f);
                if let RevolveAxis::Points(points) = axis {
                    points.iter_mut().flatten().for_each(&mut *f);
                }
                if let RevolveExtent::Angle(angle) = extent {
                    f(angle);
                }
            }
            FeatureKind::Sketch(def) => def.bindings.iter_mut().for_each(|b| f(&mut b.value)),
            FeatureKind::Hole {
                position,
                diameter,
                depth,
                ..
            } => {
                position.iter_mut().for_each(&mut *f);
                f(diameter);
                if let HoleDepth::Blind(depth) = depth {
                    f(depth);
                }
            }
            FeatureKind::Boolean { .. } => {}
            FeatureKind::Pattern { layout, .. } => layout_exprs_mut(layout, f),
            FeatureKind::Transform { motion, .. } | FeatureKind::MoveFaces { motion, .. } => {
                motion
                    .translation
                    .iter_mut()
                    .chain(motion.axis.iter_mut())
                    .for_each(&mut *f);
                f(&mut motion.angle);
            }
            FeatureKind::Chamfer {
                distance, shape, ..
            } => {
                f(distance);
                match shape {
                    ChamferShape::Equal => {}
                    ChamferShape::Distances { other: size, .. }
                    | ChamferShape::Angle { angle: size, .. } => f(size),
                }
            }
            FeatureKind::Fillet { radius, .. } => f(radius),
            FeatureKind::Shell { thickness, .. } => f(thickness),
            FeatureKind::OffsetFaces { faces, .. } => faces.iter_mut().for_each(|(_, d)| f(d)),
            FeatureKind::Mirror { .. } => {}
            FeatureKind::Scale { center, factor, .. } => {
                center.iter_mut().for_each(&mut *f);
                f(factor);
            }
            FeatureKind::Sweep { profile, path, .. } => {
                profile_exprs_mut(profile, f);
                for piece in path {
                    match piece {
                        PathSegment::Line { length } => f(length),
                        PathSegment::Arc {
                            radius,
                            angle,
                            toward,
                        } => {
                            f(radius);
                            f(angle);
                            toward.iter_mut().for_each(&mut *f);
                        }
                    }
                }
            }
            FeatureKind::BodyPattern { layout, .. } => layout_exprs_mut(layout, f),
            FeatureKind::Draft { angle, .. } => f(angle),
            FeatureKind::ReplaceFace { surface, .. } => match surface {
                FaceSurface::Plane => {}
                FaceSurface::Cylinder { radius } | FaceSurface::Sphere { radius } => f(radius),
            },
        }
    }
}

fn layout_exprs<'a>(layout: &'a PatternLayout, out: &mut Vec<&'a Expr>) {
    match layout {
        PatternLayout::Linear {
            direction,
            spacing,
            count,
        } => {
            out.extend(direction.iter());
            out.extend([spacing, count]);
        }
        PatternLayout::Circular {
            axis_origin,
            axis_direction,
            angle_step,
            count,
        } => {
            out.extend(axis_origin.iter().chain(axis_direction.iter()));
            out.extend([angle_step, count]);
        }
    }
}

fn layout_exprs_mut(layout: &mut PatternLayout, f: &mut dyn FnMut(&mut Expr)) {
    match layout {
        PatternLayout::Linear {
            direction,
            spacing,
            count,
        } => {
            direction.iter_mut().for_each(&mut *f);
            f(spacing);
            f(count);
        }
        PatternLayout::Circular {
            axis_origin,
            axis_direction,
            angle_step,
            count,
        } => {
            axis_origin
                .iter_mut()
                .chain(axis_direction.iter_mut())
                .for_each(&mut *f);
            f(angle_step);
            f(count);
        }
    }
}

fn profile_exprs<'a>(profile: &'a Profile, out: &mut Vec<&'a Expr>) {
    if let Profile::Polygon(polygon) = profile {
        for point in polygon.outer.iter().chain(polygon.holes.iter().flatten()) {
            out.extend(point.iter());
        }
    }
}

fn profile_exprs_mut(profile: &mut Profile, f: &mut dyn FnMut(&mut Expr)) {
    if let Profile::Polygon(polygon) = profile {
        for point in polygon
            .outer
            .iter_mut()
            .chain(polygon.holes.iter_mut().flatten())
        {
            point.iter_mut().for_each(&mut *f);
        }
    }
}

fn placement_exprs<'a>(placement: &'a Placement, out: &mut Vec<&'a Expr>) {
    if let PlacementBase::Explicit {
        origin,
        normal,
        x_dir,
    } = &placement.base
    {
        out.extend(origin.iter().chain(normal.iter()).chain(x_dir.iter()));
    }
    out.extend(placement.offset.iter());
    out.push(&placement.rotation);
}

fn placement_exprs_mut(placement: &mut Placement, f: &mut dyn FnMut(&mut Expr)) {
    if let PlacementBase::Explicit {
        origin,
        normal,
        x_dir,
    } = &mut placement.base
    {
        origin
            .iter_mut()
            .chain(normal.iter_mut())
            .chain(x_dir.iter_mut())
            .for_each(&mut *f);
    }
    placement.offset.iter_mut().for_each(&mut *f);
    f(&mut placement.rotation);
}
