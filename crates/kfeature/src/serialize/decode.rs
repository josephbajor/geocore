//! Canonical text to document, with typed positioned errors.

use super::sexpr::{Pos, SExpr, read_all};
use super::{MAGIC, OLDEST_VERSION, ParseError, ParseErrorKind, VERSION};
use crate::document::{CombineStrategy, Document};
use crate::expr::Expr;
use crate::feature::{
    BodyRef, BooleanOp, ChamferShape, CombineMode, ExtrudeDraft, ExtrudeExtent, ExtrudeOptions,
    ExtrudeWall, FaceRef, FaceSurface, Feature, FeatureId, FeatureKind, MirrorMode, PathSegment,
    PatternLayout, Placement, PlacementBase, PolygonProfile, Profile, RevolveAxis, RevolveExtent,
    RigidMotion, ShellSide,
};
use crate::naming::edges::EdgeRef;
use crate::naming::{BlockSide, FaceName, FaceRole, NameStep, PieceNames};
use crate::params::ParameterTable;

pub(super) type R<T> = Result<T, ParseError>;

pub(super) fn error(kind: ParseErrorKind, pos: Pos) -> ParseError {
    ParseError {
        kind,
        line: pos.line,
        column: pos.column,
    }
}

pub(super) fn expected(what: &'static str, node: &SExpr) -> ParseError {
    error(
        ParseErrorKind::Expected {
            expected: what,
            found: node.describe(),
        },
        node.pos(),
    )
}

/// Cursor over the arguments of one tagged list.
pub(super) struct Items<'a> {
    items: &'a [SExpr],
    index: usize,
    end: Pos,
}

impl<'a> Items<'a> {
    pub(super) fn next(&mut self, what: &'static str) -> R<&'a SExpr> {
        let item = self.items.get(self.index).ok_or_else(|| {
            error(
                ParseErrorKind::Expected {
                    expected: what,
                    found: "end of list".to_owned(),
                },
                self.end,
            )
        })?;
        self.index += 1;
        Ok(item)
    }

    pub(super) fn rest(&mut self) -> &'a [SExpr] {
        let rest = self.remaining();
        self.index = self.items.len();
        rest
    }

    /// The one item left, if any.
    pub(super) fn rest_one(&mut self, what: &'static str) -> R<Option<&'a SExpr>> {
        match self.remaining() {
            [] => Ok(None),
            _ => self.next(what).map(Some),
        }
    }

    /// Cursor over a whole list, its head included.
    pub(super) fn whole(node: &'a SExpr, what: &'static str) -> R<Items<'a>> {
        match node {
            SExpr::List(items, pos) => Ok(Items {
                items,
                index: 0,
                end: *pos,
            }),
            _ => Err(expected(what, node)),
        }
    }

    /// The next item if it is a list tagged `head`.
    pub(super) fn next_if(&mut self, head: &str) -> Option<&'a SExpr> {
        let item = self.items.get(self.index)?;
        let (found, _) = tagged(item, "list").ok()?;
        (found == head).then(|| {
            self.index += 1;
            item
        })
    }

    /// The remaining items, not consumed.
    fn remaining(&self) -> &'a [SExpr] {
        self.items.get(self.index..).unwrap_or_default()
    }

    pub(super) fn finish(self) -> R<()> {
        match self.items.get(self.index) {
            None => Ok(()),
            Some(extra) => Err(expected("end of list", extra)),
        }
    }
}

/// Split a list `(head args...)` into its head and argument cursor.
pub(super) fn tagged<'a>(node: &'a SExpr, what: &'static str) -> R<(&'a str, Items<'a>)> {
    let SExpr::List(items, pos) = node else {
        return Err(expected(what, node));
    };
    let Some(SExpr::Symbol(head, _)) = items.first() else {
        return Err(expected(what, node));
    };
    Ok((
        head.as_str(),
        Items {
            items: items.get(1..).unwrap_or_default(),
            index: 0,
            end: *pos,
        },
    ))
}

pub(super) fn tagged_as<'a>(node: &'a SExpr, head: &'static str) -> R<Items<'a>> {
    let (found, items) = tagged(node, head)?;
    if found == head {
        Ok(items)
    } else {
        Err(expected(head, node))
    }
}

pub(super) fn string<'a>(node: &'a SExpr, what: &'static str) -> R<&'a str> {
    match node {
        SExpr::Str(text, _) => Ok(text),
        _ => Err(expected(what, node)),
    }
}

pub(super) fn integer(node: &SExpr, what: &'static str) -> R<u64> {
    match node {
        SExpr::Symbol(text, _) if !text.is_empty() && text.chars().all(|c| c.is_ascii_digit()) => {
            text.parse().map_err(|_| expected(what, node))
        }
        _ => Err(expected(what, node)),
    }
}

pub(super) fn small(node: &SExpr, what: &'static str) -> R<u32> {
    u32::try_from(integer(node, what)?).map_err(|_| expected(what, node))
}

pub(super) fn boolean(node: &SExpr) -> R<bool> {
    match node {
        SExpr::Symbol(text, _) if text == "true" => Ok(true),
        SExpr::Symbol(text, _) if text == "false" => Ok(false),
        _ => Err(expected("true or false", node)),
    }
}

pub(super) fn expr(node: &SExpr) -> R<Expr> {
    let source = string(node, "expression string")?;
    Expr::parse(source).map_err(|e| error(ParseErrorKind::Expr(e), node.pos()))
}

pub(super) fn exprs<const N: usize>(node: &SExpr) -> R<[Expr; N]> {
    let SExpr::List(items, _) = node else {
        return Err(expected("expression list", node));
    };
    if items.len() != N {
        return Err(expected("expression list of the right length", node));
    }
    let parsed = items.iter().map(expr).collect::<R<Vec<_>>>()?;
    parsed
        .try_into()
        .map_err(|_| expected("expression list of the right length", node))
}

pub(super) fn body(node: &SExpr) -> R<BodyRef> {
    let mut items = tagged_as(node, "body")?;
    let feature = FeatureId::new(integer(items.next("feature id")?, "feature id")?);
    let output = small(items.next("output index")?, "output index")?;
    items.finish()?;
    Ok(BodyRef { feature, output })
}

pub(super) fn feature_id(items: &mut Items<'_>) -> R<FeatureId> {
    Ok(FeatureId::new(integer(
        items.next("feature id")?,
        "feature id",
    )?))
}

pub(super) fn face_name(node: &SExpr) -> R<FaceName> {
    let mut items = tagged_as(node, "face")?;
    let feature = FeatureId::new(integer(items.next("feature id")?, "feature id")?);
    let instance = small(items.next("instance")?, "instance")?;
    let role_node = items.next("face role")?;
    let (head, mut role_items) = tagged(role_node, "face role")?;
    let role = match head {
        "cap-start" => FaceRole::CapStart,
        "cap-end" => FaceRole::CapEnd,
        "cylinder-side" => FaceRole::CylinderSide,
        "cone-side" => FaceRole::ConeSide,
        "sphere-face" => FaceRole::SphereFace,
        "torus-face" => FaceRole::TorusFace,
        "side" => FaceRole::Side(small(role_items.next("edge index")?, "edge index")?),
        "blend" => FaceRole::Blend(small(role_items.next("edge index")?, "edge index")?),
        "hole-side" => FaceRole::HoleSide {
            hole: small(role_items.next("hole index")?, "hole index")?,
            edge: small(role_items.next("edge index")?, "edge index")?,
        },
        "sketch-side" => FaceRole::SketchSide(super::sketch::read_source(&mut role_items)?),
        "block-face" => {
            let side = role_items.next("block side")?;
            match side {
                SExpr::Symbol(text, _) => FaceRole::BlockFace(
                    BlockSide::from_name(text).ok_or_else(|| expected("block side", side))?,
                ),
                _ => return Err(expected("block side", side)),
            }
        }
        _ => super::shapes::read_role(head, &mut role_items)?
            .ok_or_else(|| expected("face role", role_node))?,
    };
    role_items.finish()?;
    let mut path = Vec::new();
    for step in items.rest() {
        let (head, mut step_items) = tagged(step, "name step")?;
        path.push(match head {
            "split" => NameStep::Split(small(step_items.next("piece")?, "piece")?),
            "copy" => NameStep::Copy(feature_id(&mut step_items)?),
            "mirror" => NameStep::Mirror(feature_id(&mut step_items)?),
            "shell" => NameStep::Shell(feature_id(&mut step_items)?),
            "piece" => NameStep::Piece(small(step_items.next("piece")?, "piece")?),
            "wall" => NameStep::Wall {
                inner: wall_side(step_items.next("wall side")?)?,
            },
            "corner" => NameStep::Corner,
            "beside" => NameStep::Beside(beside(step, step_items.rest())?),
            "instance" => NameStep::Instance {
                feature: feature_id(&mut step_items)?,
                instance: small(step_items.next("instance")?, "instance")?,
            },
            _ => return Err(expected("name step", step)),
        });
        step_items.finish()?;
    }
    Ok(FaceName {
        feature,
        instance,
        role,
        path,
    })
}

/// The faces a piece borders on, as the names that are given out have them:
/// at least one, ascending, themselves without piece steps.
fn beside(step: &SExpr, nodes: &[SExpr]) -> R<Vec<FaceName>> {
    let mut faces: Vec<FaceName> = Vec::with_capacity(nodes.len());
    for node in nodes {
        // Looked at before the name is read, so that names do not nest.
        let steps = Items::whole(node, "face name")?.items.iter();
        let mut steps = steps.filter_map(|step| tagged(step, "name step").ok());
        if steps.any(|(head, _)| matches!(head, "split" | "beside")) {
            return Err(expected("a face name without piece steps", node));
        }
        let face = face_name(node)?;
        if faces.last().is_some_and(|last| *last >= face) {
            return Err(expected("face names in ascending order", node));
        }
        faces.push(face);
    }
    if faces.is_empty() {
        return Err(expected("at least one face name", step));
    }
    Ok(faces)
}

/// Whether a wall face is on the inner side.
fn wall_side(node: &SExpr) -> R<bool> {
    match node {
        SExpr::Symbol(text, _) if text == "inner" => Ok(true),
        SExpr::Symbol(text, _) if text == "outer" => Ok(false),
        _ => Err(expected("wall side", node)),
    }
}

pub(super) fn placement(node: &SExpr) -> R<Placement> {
    let mut items = tagged_as(node, "placement")?;
    let base_node = items.next("placement base")?;
    let (head, mut base_items) = tagged(base_node, "placement base")?;
    let base = match head {
        "world-xy" => PlacementBase::WorldXY,
        "world-yz" => PlacementBase::WorldYZ,
        "world-zx" => PlacementBase::WorldZX,
        "explicit" => PlacementBase::Explicit {
            origin: exprs(base_items.next("origin")?)?,
            normal: exprs(base_items.next("normal")?)?,
            x_dir: exprs(base_items.next("x direction")?)?,
        },
        "on-face" => PlacementBase::OnFace(FaceRef {
            body: body(base_items.next("body")?)?,
            face: face_name(base_items.next("face")?)?,
        }),
        _ => return Err(expected("placement base", base_node)),
    };
    base_items.finish()?;
    let offset = exprs(items.next("offset")?)?;
    let rotation = expr(items.next("rotation")?)?;
    items.finish()?;
    Ok(Placement {
        base,
        offset,
        rotation,
    })
}

fn ring(items: &[SExpr]) -> R<Vec<[Expr; 2]>> {
    items.iter().map(exprs::<2>).collect()
}

fn profile(node: &SExpr) -> R<Profile> {
    let (head, mut items) = tagged(node, "profile")?;
    match head {
        "polygon" => {}
        "sketch-profile" => {
            let selected = super::sketch::read_profile(&mut items)?;
            items.finish()?;
            return Ok(Profile::Sketch(selected));
        }
        "path-profile" => return super::shapes::read_path_profile(&mut items).map(Profile::Path),
        _ => return Err(expected("profile", node)),
    }
    let outer = ring(tagged_as(items.next("outer")?, "outer")?.rest())?;
    let mut holes = Vec::new();
    for hole in tagged_as(items.next("holes")?, "holes")?.rest() {
        holes.push(ring(tagged_as(hole, "ring")?.rest())?);
    }
    items.finish()?;
    Ok(Profile::Polygon(PolygonProfile { outer, holes }))
}

fn mode(node: &SExpr) -> R<CombineMode> {
    let (head, mut items) = tagged(node, "combine mode")?;
    let mode = match head {
        "new-body" => CombineMode::NewBody,
        "add" => CombineMode::Add(body(items.next("target")?)?),
        "cut" => CombineMode::Cut(body(items.next("target")?)?),
        "intersect" => CombineMode::Intersect(body(items.next("target")?)?),
        _ => return Err(expected("combine mode", node)),
    };
    items.finish()?;
    Ok(mode)
}

fn revolve_axis(node: &SExpr) -> R<RevolveAxis> {
    let (head, mut items) = tagged(node, "revolve axis")?;
    let axis = match head {
        "axis-points" => RevolveAxis::Points([
            exprs(items.next("axis start")?)?,
            exprs(items.next("axis end")?)?,
        ]),
        "axis-line" => RevolveAxis::SketchLine(ksketch::LineId::from_raw(small(
            items.next("sketch line id")?,
            "sketch line id",
        )?)),
        _ => return Err(expected("revolve axis", node)),
    };
    items.finish()?;
    Ok(axis)
}

fn revolve_extent(node: &SExpr) -> R<RevolveExtent> {
    let (head, mut items) = tagged(node, "revolve extent")?;
    let extent = match head {
        "full-turn" => RevolveExtent::Full,
        "angle" => RevolveExtent::Angle(expr(items.next("angle")?)?),
        _ => return Err(expected("revolve extent", node)),
    };
    items.finish()?;
    Ok(extent)
}

fn op(node: &SExpr) -> R<BooleanOp> {
    match node {
        SExpr::Symbol(text, _) if text == "unite" => Ok(BooleanOp::Unite),
        SExpr::Symbol(text, _) if text == "subtract" => Ok(BooleanOp::Subtract),
        SExpr::Symbol(text, _) if text == "intersect" => Ok(BooleanOp::Intersect),
        _ => Err(expected("boolean operation", node)),
    }
}

fn layout(node: &SExpr) -> R<PatternLayout> {
    let (head, mut items) = tagged(node, "pattern layout")?;
    let read = match head {
        "linear" => PatternLayout::Linear {
            direction: exprs(items.next("direction")?)?,
            spacing: expr(items.next("spacing")?)?,
            count: expr(items.next("count")?)?,
        },
        "circular" => PatternLayout::Circular {
            axis_origin: exprs(items.next("axis origin")?)?,
            axis_direction: exprs(items.next("axis direction")?)?,
            angle_step: expr(items.next("angle step")?)?,
            count: expr(items.next("count")?)?,
        },
        _ => super::shapes::read_layout(head, &mut items, layout)?
            .ok_or_else(|| expected("pattern layout", node))?,
    };
    items.finish()?;
    Ok(read)
}

fn kind(node: &SExpr) -> R<FeatureKind> {
    /// Gives one arm its own frame. Unoptimized builds reserve every arm's
    /// temporaries at once, which came to 75 KiB.
    #[inline(never)]
    fn apart(read: impl FnOnce() -> R<FeatureKind>) -> R<FeatureKind> {
        read()
    }

    let (head, mut items) = tagged(node, "feature kind")?;
    let kind = match head {
        "sketch" => apart(|| {
            let sketch = super::sketch::read_sketch(&mut items)?;
            Ok(FeatureKind::Sketch(Box::new(sketch)))
        }),
        "block" => apart(|| {
            Ok(FeatureKind::Block {
                placement: placement(items.next("placement")?)?,
                size: exprs(items.next("size")?)?,
            })
        }),
        "cylinder" => apart(|| {
            Ok(FeatureKind::Cylinder {
                placement: placement(items.next("placement")?)?,
                radius: expr(items.next("radius")?)?,
                height: expr(items.next("height")?)?,
            })
        }),
        "sphere" => apart(|| {
            Ok(FeatureKind::Sphere {
                placement: placement(items.next("placement")?)?,
                radius: expr(items.next("radius")?)?,
            })
        }),
        "cone" => apart(|| {
            Ok(FeatureKind::Cone {
                placement: placement(items.next("placement")?)?,
                base_radius: expr(items.next("base radius")?)?,
                top_radius: expr(items.next("top radius")?)?,
                height: expr(items.next("height")?)?,
            })
        }),
        "torus" => apart(|| {
            Ok(FeatureKind::Torus {
                placement: placement(items.next("placement")?)?,
                major_radius: expr(items.next("major radius")?)?,
                minor_radius: expr(items.next("minor radius")?)?,
            })
        }),
        "revolve" => apart(|| {
            Ok(FeatureKind::Revolve {
                placement: placement(items.next("placement")?)?,
                profile: profile(items.next("profile")?)?,
                axis: revolve_axis(items.next("revolve axis")?)?,
                extent: revolve_extent(items.next("revolve extent")?)?,
                mode: mode(items.next("combine mode")?)?,
            })
        }),
        "extrude" => apart(|| {
            Ok(FeatureKind::Extrude {
                placement: placement(items.next("placement")?)?,
                profile: profile(items.next("profile")?)?,
                distance: expr(items.next("distance")?)?,
                mode: mode(items.next("combine mode")?)?,
                options: Box::new(extrude_options(items.rest())?),
            })
        }),
        "hole" => apart(|| {
            let target = body(items.next("target")?)?;
            let placement = placement(items.next("placement")?)?;
            let position = exprs(items.next("position")?)?;
            let diameter = expr(items.next("diameter")?)?;
            let depth = super::shapes::read_depth(items.next("depth")?)?;
            Ok(FeatureKind::Hole {
                target,
                placement,
                position,
                diameter,
                depth,
            })
        }),
        "boolean" => apart(|| {
            Ok(FeatureKind::Boolean {
                op: op(items.next("operation")?)?,
                target: body(items.next("target")?)?,
                tool: body(items.next("tool")?)?,
            })
        }),
        "pattern" => apart(|| {
            Ok(FeatureKind::Pattern {
                seed: FeatureId::new(integer(items.next("seed")?, "seed feature id")?),
                target: body(items.next("target")?)?,
                layout: layout(items.next("layout")?)?,
            })
        }),
        "transform" => apart(|| {
            Ok(FeatureKind::Transform {
                source: body(items.next("source")?)?,
                motion: motion(items.next("motion")?)?,
                keep_original: boolean(items.next("keep-original flag")?)?,
            })
        }),
        "chamfer" => apart(|| {
            Ok(FeatureKind::Chamfer {
                target: body(items.next("target")?)?,
                edges: edge_refs(items.next("edge list")?)?,
                distance: expr(items.next("chamfer distance")?)?,
                shape: match items.remaining() {
                    [] => ChamferShape::Equal,
                    _ => chamfer_shape(items.next("chamfer shape")?)?,
                },
            })
        }),
        "fillet" => apart(|| {
            Ok(FeatureKind::Fillet {
                target: body(items.next("target")?)?,
                edges: edge_refs(items.next("edge list")?)?,
                radius: expr(items.next("fillet radius")?)?,
            })
        }),
        "shell" => apart(|| {
            Ok(FeatureKind::Shell {
                target: body(items.next("target")?)?,
                open: face_names(items.next("open faces")?, "open")?,
                thickness: expr(items.next("shell thickness")?)?,
                side: {
                    let side = items.next("shell side")?;
                    match side {
                        SExpr::Symbol(text, _) if text == "inward" => ShellSide::Inward,
                        SExpr::Symbol(text, _) if text == "outward" => ShellSide::Outward,
                        _ => return Err(expected("inward or outward", side)),
                    }
                },
            })
        }),
        "offset-faces" => apart(|| {
            let target = body(items.next("target")?)?;
            let mut faces = Vec::new();
            for offset in tagged_as(items.next("offsets")?, "offsets")?.rest() {
                let mut parts = tagged_as(offset, "offset")?;
                let face = face_name(parts.next("face name")?)?;
                let distance = expr(parts.next("offset distance")?)?;
                parts.finish()?;
                faces.push((face, distance));
            }
            Ok(FeatureKind::OffsetFaces { target, faces })
        }),
        "mirror" => apart(|| {
            Ok(FeatureKind::Mirror {
                target: body(items.next("target")?)?,
                plane: placement(items.next("mirror plane")?)?,
                mode: {
                    let mode = items.next("mirror mode")?;
                    match mode {
                        SExpr::Symbol(text, _) if text == "image" => MirrorMode::Image,
                        SExpr::Symbol(text, _) if text == "copy" => MirrorMode::Copy,
                        SExpr::Symbol(text, _) if text == "unite" => MirrorMode::Unite,
                        _ => return Err(expected("image, copy, or unite", mode)),
                    }
                },
            })
        }),
        "scale" => apart(|| {
            Ok(FeatureKind::Scale {
                target: body(items.next("target")?)?,
                center: exprs(items.next("scale center")?)?,
                factor: expr(items.next("scale factor")?)?,
            })
        }),
        "sweep" => apart(|| {
            Ok(FeatureKind::Sweep {
                placement: placement(items.next("placement")?)?,
                profile: profile(items.next("profile")?)?,
                path: tagged_as(items.next("path")?, "path")?
                    .rest()
                    .iter()
                    .map(path_piece)
                    .collect::<R<Vec<_>>>()?,
                mode: mode(items.next("combine mode")?)?,
            })
        }),
        "body-pattern" => apart(|| {
            Ok(FeatureKind::BodyPattern {
                target: body(items.next("target")?)?,
                layout: layout(items.next("layout")?)?,
                unite: boolean(items.next("unite flag")?)?,
            })
        }),
        "draft" => apart(|| {
            Ok(FeatureKind::Draft {
                target: body(items.next("target")?)?,
                faces: face_names(items.next("drafted faces")?, "faces")?,
                neutral: placement(items.next("neutral plane")?)?,
                angle: expr(items.next("draft angle")?)?,
            })
        }),
        "move-faces" => apart(|| {
            Ok(FeatureKind::MoveFaces {
                target: body(items.next("target")?)?,
                faces: face_names(items.next("moved faces")?, "faces")?,
                motion: motion(items.next("motion")?)?,
            })
        }),
        "replace-face" => apart(|| {
            Ok(FeatureKind::ReplaceFace {
                target: body(items.next("target")?)?,
                face: face_name(items.next("face name")?)?,
                placement: placement(items.next("placement")?)?,
                surface: face_surface(items.next("face surface")?)?,
            })
        }),
        "delete-faces" => apart(|| {
            Ok(FeatureKind::DeleteFaces {
                target: body(items.next("target")?)?,
                faces: face_names(items.next("deleted faces")?, "faces")?,
            })
        }),
        "drill" => apart(|| super::shapes::read_drill(&mut items)),
        "split" => apart(|| super::shapes::read_split(&mut items)),
        _ => return Err(expected("feature kind", node)),
    }?;
    items.finish()?;
    Ok(kind)
}

fn motion(node: &SExpr) -> R<RigidMotion> {
    let mut items = tagged_as(node, "motion")?;
    let motion = RigidMotion {
        translation: exprs(items.next("translation")?)?,
        axis: exprs(items.next("axis")?)?,
        angle: expr(items.next("angle")?)?,
    };
    items.finish()?;
    Ok(motion)
}

/// `(head <face name> ...)`.
fn face_names(node: &SExpr, head: &'static str) -> R<Vec<FaceName>> {
    tagged_as(node, head)?
        .rest()
        .iter()
        .map(face_name)
        .collect()
}

fn face_surface(node: &SExpr) -> R<FaceSurface> {
    let (head, mut items) = tagged(node, "face surface")?;
    let surface = match head {
        "plane" => FaceSurface::Plane,
        "cylinder" => FaceSurface::Cylinder {
            radius: expr(items.next("radius")?)?,
        },
        "sphere" => FaceSurface::Sphere {
            radius: expr(items.next("radius")?)?,
        },
        _ => return Err(expected("face surface", node)),
    };
    items.finish()?;
    Ok(surface)
}

/// The options after an extrusion's combine mode, each at most once and in
/// the writer's order.
fn extrude_options(nodes: &[SExpr]) -> R<ExtrudeOptions> {
    let mut options = ExtrudeOptions::default();
    let mut last = 0;
    for node in nodes {
        let (head, mut items) = tagged(node, "extrude option")?;
        let place = match head {
            "symmetric" => {
                options.extent = ExtrudeExtent::Symmetric;
                1
            }
            "backward" => {
                let backward = expr(items.next("backward distance")?)?;
                options.extent = ExtrudeExtent::TwoSided { backward };
                1
            }
            "draft" => {
                let angle = expr(items.next("draft angle")?)?;
                let plane = items.next("draft plane")?;
                let folded = match plane {
                    SExpr::Symbol(text, _) if text == "folded" => true,
                    SExpr::Symbol(text, _) if text == "through" => false,
                    _ => return Err(expected("draft plane", plane)),
                };
                options.draft = Some(ExtrudeDraft { angle, folded });
                2
            }
            "offset" => {
                options.offset = Some(expr(items.next("profile offset")?)?);
                3
            }
            "wall" => {
                options.wall = Some(ExtrudeWall {
                    outward: expr(items.next("outward thickness")?)?,
                    inward: expr(items.next("inward thickness")?)?,
                });
                4
            }
            _ => {
                let extent = super::shapes::read_extent(head, &mut items)?;
                options.extent = extent.ok_or_else(|| expected("extrude option", node))?;
                1
            }
        };
        items.finish()?;
        if place <= last {
            return Err(expected("extrude options once each, in order", node));
        }
        last = place;
    }
    Ok(options)
}

fn chamfer_shape(node: &SExpr) -> R<ChamferShape> {
    let (head, mut items) = tagged(node, "chamfer shape")?;
    let shape = match head {
        "other-distance" => ChamferShape::Distances {
            other: expr(items.next("other distance")?)?,
            reference: face_name(items.next("reference face")?)?,
        },
        "angle" => ChamferShape::Angle {
            angle: expr(items.next("chamfer angle")?)?,
            reference: face_name(items.next("reference face")?)?,
        },
        _ => return Err(expected("chamfer shape", node)),
    };
    items.finish()?;
    Ok(shape)
}

fn path_piece(node: &SExpr) -> R<PathSegment> {
    let (head, mut items) = tagged(node, "path piece")?;
    let piece = match head {
        "line" => PathSegment::Line {
            length: expr(items.next("length")?)?,
        },
        "arc" => PathSegment::Arc {
            radius: expr(items.next("path radius")?)?,
            angle: expr(items.next("path angle")?)?,
            toward: exprs(items.next("arc direction")?)?,
        },
        _ => return Err(expected("path piece", node)),
    };
    items.finish()?;
    Ok(piece)
}

fn edge_refs(node: &SExpr) -> R<Vec<EdgeRef>> {
    let mut items = tagged_as(node, "edges")?;
    let mut out = Vec::new();
    for edge in items.rest() {
        let mut parts = tagged_as(edge, "edge")?;
        let a = face_name(parts.next("face name")?)?;
        let b = face_name(parts.next("face name")?)?;
        let rest = parts.rest();
        let reference = match rest {
            [] => EdgeRef::between(a, b),
            [nth] => EdgeRef::nth(a, b, small(nth, "edge ordinal")?),
            [_, extra, ..] => return Err(expected("end of edge reference", extra)),
        };
        out.push(reference);
    }
    items.finish()?;
    Ok(out)
}

fn feature(node: &SExpr, version: u32) -> R<Feature> {
    let mut items = tagged_as(node, "feature")?;
    let id = FeatureId::new(integer(items.next("feature id")?, "feature id")?);
    let name = string(items.next("feature name")?, "feature name")?.to_owned();
    let suppressed = boolean(items.next("suppressed flag")?)?;
    let kind_node = items.next("feature kind")?;
    let kind = kind(kind_node)?;
    items.finish()?;
    if let Some((construct, since)) = super::version::newer_construct(&kind, version) {
        return Err(error(
            ParseErrorKind::NewerConstruct { construct, since },
            kind_node.pos(),
        ));
    }
    Ok(Feature {
        id,
        name,
        suppressed,
        kind,
    })
}

/// Refuse a document-level list under a header without it.
fn check_list(construct: &'static str, version: u32, since: u32, node: &SExpr) -> R<()> {
    if version < since {
        return Err(error(
            ParseErrorKind::NewerConstruct { construct, since },
            node.pos(),
        ));
    }
    Ok(())
}

/// What a `(settings ...)` list says.
struct Settings {
    strategy: CombineStrategy,
    piece_names: PieceNames,
    /// Rollback marker, with its position.
    rollback: Option<(usize, Pos)>,
}

/// `(piece-names <rule>)`.
fn piece_names(node: &SExpr, version: u32) -> R<PieceNames> {
    let mut items = tagged_as(node, "piece-names")?;
    check_list("piece-names", version, super::version::PIECE_NAMES, node)?;
    let rule = items.next("piece name rule")?;
    let found = match rule {
        SExpr::Symbol(name, _) => PieceNames::from_name(name),
        _ => None,
    };
    items.finish()?;
    found.ok_or_else(|| expected("piece name rule", rule))
}

fn settings(node: &SExpr, version: u32) -> R<Settings> {
    let mut settings = tagged_as(node, "settings")?;
    let mut strategy_items = tagged_as(settings.next("combine strategy")?, "combine-strategy")?;
    let name_node = strategy_items.next("strategy name")?;
    let strategy = match name_node {
        SExpr::Symbol(name, _) => CombineStrategy::from_name(name),
        _ => None,
    }
    .ok_or_else(|| expected("combine strategy", name_node))?;
    strategy_items.finish()?;
    let piece_names = match settings.next_if("piece-names") {
        Some(node) => piece_names(node, version)?,
        None => PieceNames::ByPosition,
    };
    let mut rollback = None;
    if let [marker, ..] = settings.remaining() {
        let mut items = tagged_as(marker, "rollback")?;
        check_list("rollback", version, super::version::DOCUMENT_LISTS, marker)?;
        let count = small(items.next("number of active features")?, "feature count")?;
        items.finish()?;
        settings.next("rollback")?;
        rollback = usize::try_from(count).ok().map(|n| (n, marker.pos()));
    }
    settings.finish()?;
    Ok(Settings {
        strategy,
        piece_names,
        rollback,
    })
}

fn parameters(node: &SExpr) -> R<ParameterTable> {
    let mut parameters = ParameterTable::new();
    for param in tagged_as(node, "parameters")?.rest() {
        let mut items = tagged_as(param, "param")?;
        let name = string(items.next("parameter name")?, "parameter name")?;
        let source_node = items.next("parameter expression")?;
        let source = string(source_node, "parameter expression")?;
        items.finish()?;
        parameters
            .insert(name, source)
            .map_err(|e| error(ParseErrorKind::Param(e), param.pos()))?;
    }
    Ok(parameters)
}

fn configurations(node: &SExpr, document: &mut Document) -> R<()> {
    let fault = |node: &SExpr| {
        let pos = node.pos();
        move |e| error(ParseErrorKind::Document(e), pos)
    };
    for configuration in tagged_as(node, "configurations")?.rest() {
        let mut items = tagged_as(configuration, "configuration")?;
        let name = string(items.next("configuration name")?, "configuration name")?;
        document
            .add_configuration(name)
            .map_err(fault(configuration))?;
        for change in items.rest() {
            let mut parts = tagged_as(change, "set")?;
            let parameter = string(parts.next("parameter name")?, "parameter name")?;
            let source = string(parts.next("expression")?, "parameter expression")?;
            parts.finish()?;
            document
                .set_override(name, parameter, source)
                .map_err(fault(change))?;
        }
    }
    Ok(())
}

pub(super) fn parse(text: &str) -> R<Document> {
    let nodes = read_all(text)?;
    let start = Pos { line: 1, column: 1 };
    let bad_header = || error(ParseErrorKind::BadHeader, start);
    let mut nodes = nodes.iter();
    match nodes.next() {
        Some(SExpr::Symbol(magic, _)) if magic == MAGIC => {}
        _ => return Err(bad_header()),
    }
    let version_node = nodes.next().ok_or_else(bad_header)?;
    let version = match version_node {
        SExpr::Symbol(v, pos) => match v.parse::<u32>() {
            Ok(n) if (OLDEST_VERSION..=VERSION).contains(&n) && *v == n.to_string() => n,
            _ => return Err(error(ParseErrorKind::UnsupportedVersion(v.clone()), *pos)),
        },
        other => return Err(expected("format version", other)),
    };
    let end = Pos {
        line: text.lines().count().max(1),
        column: 1,
    };
    let missing = |what: &'static str| {
        error(
            ParseErrorKind::Expected {
                expected: what,
                found: "end of input".to_owned(),
            },
            end,
        )
    };
    let settings = if version >= 2 {
        settings(nodes.next().ok_or_else(|| missing("settings"))?, version)?
    } else {
        Settings {
            strategy: CombineStrategy::Certified,
            piece_names: PieceNames::ByPosition,
            rollback: None,
        }
    };
    let parameters = parameters(nodes.next().ok_or_else(|| missing("parameters"))?)?;
    let mut features_node = nodes.next().ok_or_else(|| missing("features"))?;
    let mut configurations_node = None;
    if matches!(tagged(features_node, "features"), Ok(("configurations", _))) {
        check_list(
            "configurations",
            version,
            super::version::DOCUMENT_LISTS,
            features_node,
        )?;
        configurations_node = Some(features_node);
        features_node = nodes.next().ok_or_else(|| missing("features"))?;
    }
    let features = tagged_as(features_node, "features")?
        .rest()
        .iter()
        .map(|node| feature(node, version))
        .collect::<R<Vec<_>>>()?;
    let next_node = nodes.next().ok_or_else(|| missing("next-id"))?;
    let mut next_items = tagged_as(next_node, "next-id")?;
    let next_id = integer(next_items.next("next id")?, "next id")?;
    next_items.finish()?;
    if let Some(extra) = nodes.next() {
        return Err(expected("end of input", extra));
    }
    let mut document = Document::from_parts(parameters, features, next_id)
        .map_err(|e| error(ParseErrorKind::Document(e), next_node.pos()))?;
    document.set_combine_strategy(settings.strategy);
    document.set_piece_names(settings.piece_names);
    document.format = version;
    if let Some(node) = configurations_node {
        configurations(node, &mut document)?;
    }
    if let Some((count, pos)) = settings.rollback {
        document
            .roll_back(count)
            .map_err(|e| error(ParseErrorKind::Document(e), pos))?;
    }
    Ok(document)
}
