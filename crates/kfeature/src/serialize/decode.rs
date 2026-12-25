//! Canonical text to document, with typed positioned errors.

use super::sexpr::{Pos, SExpr, read_all};
use super::{MAGIC, ParseError, ParseErrorKind, VERSION};
use crate::document::Document;
use crate::expr::Expr;
use crate::feature::{
    BodyRef, BooleanOp, CombineMode, FaceRef, Feature, FeatureId, FeatureKind, HoleDepth,
    PatternLayout, Placement, PlacementBase, PolygonProfile, Profile, RigidMotion,
};
use crate::naming::{BlockSide, FaceName, FaceRole, NameStep};
use crate::params::ParameterTable;

type R<T> = Result<T, ParseError>;

fn error(kind: ParseErrorKind, pos: Pos) -> ParseError {
    ParseError {
        kind,
        line: pos.line,
        column: pos.column,
    }
}

fn expected(what: &'static str, node: &SExpr) -> ParseError {
    error(
        ParseErrorKind::Expected {
            expected: what,
            found: node.describe(),
        },
        node.pos(),
    )
}

/// Cursor over the arguments of one tagged list.
struct Items<'a> {
    items: &'a [SExpr],
    index: usize,
    end: Pos,
}

impl<'a> Items<'a> {
    fn next(&mut self, what: &'static str) -> R<&'a SExpr> {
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

    fn rest(&mut self) -> &'a [SExpr] {
        let rest = self.items.get(self.index..).unwrap_or_default();
        self.index = self.items.len();
        rest
    }

    fn finish(self) -> R<()> {
        match self.items.get(self.index) {
            None => Ok(()),
            Some(extra) => Err(expected("end of list", extra)),
        }
    }
}

/// Split a list `(head args...)` into its head and argument cursor.
fn tagged<'a>(node: &'a SExpr, what: &'static str) -> R<(&'a str, Items<'a>)> {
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

fn tagged_as<'a>(node: &'a SExpr, head: &'static str) -> R<Items<'a>> {
    let (found, items) = tagged(node, head)?;
    if found == head {
        Ok(items)
    } else {
        Err(expected(head, node))
    }
}

fn string<'a>(node: &'a SExpr, what: &'static str) -> R<&'a str> {
    match node {
        SExpr::Str(text, _) => Ok(text),
        _ => Err(expected(what, node)),
    }
}

fn integer(node: &SExpr, what: &'static str) -> R<u64> {
    match node {
        SExpr::Symbol(text, _) if !text.is_empty() && text.chars().all(|c| c.is_ascii_digit()) => {
            text.parse().map_err(|_| expected(what, node))
        }
        _ => Err(expected(what, node)),
    }
}

fn small(node: &SExpr, what: &'static str) -> R<u32> {
    u32::try_from(integer(node, what)?).map_err(|_| expected(what, node))
}

fn boolean(node: &SExpr) -> R<bool> {
    match node {
        SExpr::Symbol(text, _) if text == "true" => Ok(true),
        SExpr::Symbol(text, _) if text == "false" => Ok(false),
        _ => Err(expected("true or false", node)),
    }
}

fn expr(node: &SExpr) -> R<Expr> {
    let source = string(node, "expression string")?;
    Expr::parse(source).map_err(|e| error(ParseErrorKind::Expr(e), node.pos()))
}

fn exprs<const N: usize>(node: &SExpr) -> R<[Expr; N]> {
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

fn body(node: &SExpr) -> R<BodyRef> {
    let mut items = tagged_as(node, "body")?;
    let feature = FeatureId::new(integer(items.next("feature id")?, "feature id")?);
    let output = small(items.next("output index")?, "output index")?;
    items.finish()?;
    Ok(BodyRef { feature, output })
}

fn face_name(node: &SExpr) -> R<FaceName> {
    let mut items = tagged_as(node, "face")?;
    let feature = FeatureId::new(integer(items.next("feature id")?, "feature id")?);
    let instance = small(items.next("instance")?, "instance")?;
    let role_node = items.next("face role")?;
    let (head, mut role_items) = tagged(role_node, "face role")?;
    let role = match head {
        "cap-start" => FaceRole::CapStart,
        "cap-end" => FaceRole::CapEnd,
        "cylinder-side" => FaceRole::CylinderSide,
        "side" => FaceRole::Side(small(role_items.next("edge index")?, "edge index")?),
        "hole-side" => FaceRole::HoleSide {
            hole: small(role_items.next("hole index")?, "hole index")?,
            edge: small(role_items.next("edge index")?, "edge index")?,
        },
        "block-face" => {
            let side = role_items.next("block side")?;
            match side {
                SExpr::Symbol(text, _) => FaceRole::BlockFace(
                    BlockSide::from_name(text).ok_or_else(|| expected("block side", side))?,
                ),
                _ => return Err(expected("block side", side)),
            }
        }
        _ => return Err(expected("face role", role_node)),
    };
    role_items.finish()?;
    let mut path = Vec::new();
    for step in items.rest() {
        let (head, mut step_items) = tagged(step, "name step")?;
        path.push(match head {
            "split" => NameStep::Split(small(step_items.next("piece")?, "piece")?),
            "copy" => NameStep::Copy(FeatureId::new(integer(
                step_items.next("feature id")?,
                "feature id",
            )?)),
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

fn placement(node: &SExpr) -> R<Placement> {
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
    let mut items = tagged_as(node, "polygon")?;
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
    let layout = match head {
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
        _ => return Err(expected("pattern layout", node)),
    };
    items.finish()?;
    Ok(layout)
}

fn kind(node: &SExpr) -> R<FeatureKind> {
    let (head, mut items) = tagged(node, "feature kind")?;
    let kind = match head {
        "block" => FeatureKind::Block {
            placement: placement(items.next("placement")?)?,
            size: exprs(items.next("size")?)?,
        },
        "cylinder" => FeatureKind::Cylinder {
            placement: placement(items.next("placement")?)?,
            radius: expr(items.next("radius")?)?,
            height: expr(items.next("height")?)?,
        },
        "extrude" => FeatureKind::Extrude {
            placement: placement(items.next("placement")?)?,
            profile: profile(items.next("profile")?)?,
            distance: expr(items.next("distance")?)?,
            mode: mode(items.next("combine mode")?)?,
        },
        "hole" => {
            let target = body(items.next("target")?)?;
            let placement = placement(items.next("placement")?)?;
            let position = exprs(items.next("position")?)?;
            let diameter = expr(items.next("diameter")?)?;
            let depth_node = items.next("depth")?;
            let (depth_head, mut depth_items) = tagged(depth_node, "hole depth")?;
            let depth = match depth_head {
                "blind" => HoleDepth::Blind(expr(depth_items.next("depth")?)?),
                "through-all" => HoleDepth::ThroughAll,
                _ => return Err(expected("hole depth", depth_node)),
            };
            depth_items.finish()?;
            FeatureKind::Hole {
                target,
                placement,
                position,
                diameter,
                depth,
            }
        }
        "boolean" => FeatureKind::Boolean {
            op: op(items.next("operation")?)?,
            target: body(items.next("target")?)?,
            tool: body(items.next("tool")?)?,
        },
        "pattern" => FeatureKind::Pattern {
            seed: FeatureId::new(integer(items.next("seed")?, "seed feature id")?),
            target: body(items.next("target")?)?,
            layout: layout(items.next("layout")?)?,
        },
        "transform" => {
            let source = body(items.next("source")?)?;
            let motion_node = items.next("motion")?;
            let mut motion_items = tagged_as(motion_node, "motion")?;
            let motion = RigidMotion {
                translation: exprs(motion_items.next("translation")?)?,
                axis: exprs(motion_items.next("axis")?)?,
                angle: expr(motion_items.next("angle")?)?,
            };
            motion_items.finish()?;
            FeatureKind::Transform {
                source,
                motion,
                keep_original: boolean(items.next("keep-original flag")?)?,
            }
        }
        _ => return Err(expected("feature kind", node)),
    };
    items.finish()?;
    Ok(kind)
}

fn feature(node: &SExpr) -> R<Feature> {
    let mut items = tagged_as(node, "feature")?;
    let id = FeatureId::new(integer(items.next("feature id")?, "feature id")?);
    let name = string(items.next("feature name")?, "feature name")?.to_owned();
    let suppressed = boolean(items.next("suppressed flag")?)?;
    let kind = kind(items.next("feature kind")?)?;
    items.finish()?;
    Ok(Feature {
        id,
        name,
        suppressed,
        kind,
    })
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
    let version = nodes.next().ok_or_else(bad_header)?;
    match version {
        SExpr::Symbol(v, _) if *v == VERSION.to_string() => {}
        SExpr::Symbol(v, pos) => {
            return Err(error(ParseErrorKind::UnsupportedVersion(v.clone()), *pos));
        }
        other => return Err(expected("format version", other)),
    }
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
    let mut parameters = ParameterTable::new();
    let params_node = nodes.next().ok_or_else(|| missing("parameters"))?;
    for param in tagged_as(params_node, "parameters")?.rest() {
        let mut items = tagged_as(param, "param")?;
        let name = string(items.next("parameter name")?, "parameter name")?;
        let source_node = items.next("parameter expression")?;
        let source = string(source_node, "parameter expression")?;
        items.finish()?;
        parameters
            .insert(name, source)
            .map_err(|e| error(ParseErrorKind::Param(e), param.pos()))?;
    }
    let features_node = nodes.next().ok_or_else(|| missing("features"))?;
    let features = tagged_as(features_node, "features")?
        .rest()
        .iter()
        .map(feature)
        .collect::<R<Vec<_>>>()?;
    let next_node = nodes.next().ok_or_else(|| missing("next-id"))?;
    let mut next_items = tagged_as(next_node, "next-id")?;
    let next_id = integer(next_items.next("next id")?, "next id")?;
    next_items.finish()?;
    if let Some(extra) = nodes.next() {
        return Err(expected("end of input", extra));
    }
    Document::from_parts(parameters, features, next_id)
        .map_err(|e| error(ParseErrorKind::Document(e), next_node.pos()))
}
