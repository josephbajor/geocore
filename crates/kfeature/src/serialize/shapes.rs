//! What format version 7 adds outside sketches: drilled holes, splits,
//! layouts by grid and sketch point, bands along paths, and extrusions that
//! end at something. See [`super`] for the syntax.

use ksketch::{PointId, ProfileSource};

use super::decode::{
    Items, R, body, expected, expr, exprs, face_name, feature_id, placement, small, tagged,
    tagged_as,
};
use super::encode::{
    body as body_node, expr as expr_node, exprs as exprs_node, face_name as face_node, number,
    placement as placement_node, small as small_node,
};
use super::sexpr::{SExpr, list, sym};
use super::sketch::{read_source, source};
use crate::feature::{
    DrillDef, ExtrudeExtent, FaceRef, FeatureKind, HoleDepth, HoleEntry, HolePositions,
    PathProfile, PatternLayout, SplitKeep,
};
use crate::naming::FaceRole;

pub(super) fn depth(depth: &HoleDepth) -> SExpr {
    match depth {
        HoleDepth::Blind(d) => list(vec![sym("blind"), expr_node(d)]),
        HoleDepth::ThroughAll => list(vec![sym("through-all")]),
    }
}

pub(super) fn read_depth(node: &SExpr) -> R<HoleDepth> {
    let (head, mut items) = tagged(node, "hole depth")?;
    let depth = match head {
        "blind" => HoleDepth::Blind(expr(items.next("depth")?)?),
        "through-all" => HoleDepth::ThroughAll,
        _ => return Err(expected("hole depth", node)),
    };
    items.finish()?;
    Ok(depth)
}

/// Feature kinds of format version 7.
pub(super) fn kind(k: &FeatureKind) -> Option<SExpr> {
    Some(match k {
        FeatureKind::Drill(def) => drill(def),
        FeatureKind::Split {
            target,
            plane,
            keep,
        } => list(vec![
            sym("split"),
            body_node(*target),
            placement_node(plane),
            sym(match keep {
                SplitKeep::Both => "both",
                SplitKeep::Above => "above",
                SplitKeep::Below => "below",
            }),
        ]),
        _ => return None,
    })
}

fn points(points: &[PointId]) -> impl Iterator<Item = SExpr> {
    points.iter().map(|point| small_node(point.raw()))
}

fn read_points(nodes: &[SExpr]) -> R<Vec<PointId>> {
    let point = |node| Ok(PointId::from_raw(small(node, "sketch point id")?));
    nodes.iter().map(point).collect()
}

fn drill(def: &DrillDef) -> SExpr {
    let mut items = vec![
        sym("drill"),
        body_node(def.target),
        placement_node(&def.placement),
        list(match &def.positions {
            HolePositions::At(positions) => std::iter::once(sym("at"))
                .chain(positions.iter().map(|p| exprs_node(p)))
                .collect(),
            HolePositions::SketchPoints { sketch, points: p } => {
                let head = [sym("at-points"), number(sketch.get())];
                head.into_iter().chain(points(p)).collect()
            }
        }),
        expr_node(&def.diameter),
        depth(&def.depth),
        list(match &def.entry {
            HoleEntry::Plain => vec![sym("plain")],
            HoleEntry::Counterbore { diameter, depth } => {
                vec![sym("counterbore"), expr_node(diameter), expr_node(depth)]
            }
            HoleEntry::Countersink { diameter, angle } => {
                vec![sym("countersink"), expr_node(diameter), expr_node(angle)]
            }
        }),
    ];
    if let Some(angle) = &def.tip {
        items.push(list(vec![sym("tip"), expr_node(angle)]));
    }
    list(items)
}

pub(super) fn read_drill(items: &mut Items<'_>) -> R<FeatureKind> {
    let target = body(items.next("target")?)?;
    let placement = placement(items.next("placement")?)?;
    let node = items.next("hole positions")?;
    let (head, mut it) = tagged(node, "hole positions")?;
    let positions = match head {
        "at" => HolePositions::At(it.rest().iter().map(exprs).collect::<R<_>>()?),
        "at-points" => HolePositions::SketchPoints {
            sketch: feature_id(&mut it)?,
            points: read_points(it.rest())?,
        },
        _ => return Err(expected("hole positions", node)),
    };
    let diameter = expr(items.next("diameter")?)?;
    let depth = read_depth(items.next("depth")?)?;
    let node = items.next("hole entry")?;
    let (head, mut it) = tagged(node, "hole entry")?;
    let entry = match head {
        "plain" => HoleEntry::Plain,
        "counterbore" => HoleEntry::Counterbore {
            diameter: expr(it.next("counterbore diameter")?)?,
            depth: expr(it.next("counterbore depth")?)?,
        },
        "countersink" => HoleEntry::Countersink {
            diameter: expr(it.next("countersink diameter")?)?,
            angle: expr(it.next("countersink angle")?)?,
        },
        _ => return Err(expected("hole entry", node)),
    };
    it.finish()?;
    let tip = match items.next_if("tip") {
        Some(node) => {
            let mut it = tagged_as(node, "tip")?;
            let angle = expr(it.next("tip angle")?)?;
            it.finish()?;
            Some(angle)
        }
        None => None,
    };
    Ok(FeatureKind::Drill(Box::new(DrillDef {
        target,
        placement,
        positions,
        diameter,
        depth,
        entry,
        tip,
    })))
}

pub(super) fn read_split(items: &mut Items<'_>) -> R<FeatureKind> {
    let target = body(items.next("target")?)?;
    let plane = placement(items.next("split plane")?)?;
    let node = items.next("kept side")?;
    let keep = match node {
        SExpr::Symbol(text, _) if text == "both" => SplitKeep::Both,
        SExpr::Symbol(text, _) if text == "above" => SplitKeep::Above,
        SExpr::Symbol(text, _) if text == "below" => SplitKeep::Below,
        _ => return Err(expected("both, above, or below", node)),
    };
    Ok(FeatureKind::Split {
        target,
        plane,
        keep,
    })
}

/// Layouts of format version 7. Nested [`PatternLayout::Skipping`]s, which
/// mean the same as one, are written as one.
pub(super) fn layout(layout: &PatternLayout, full: fn(&PatternLayout) -> SExpr) -> SExpr {
    match layout {
        PatternLayout::Grid {
            directions: [u, v],
            spacings,
            counts,
        } => list(vec![
            sym("grid"),
            exprs_node(u),
            exprs_node(v),
            exprs_node(spacings),
            exprs_node(counts),
        ]),
        PatternLayout::SketchPoints {
            sketch,
            points: p,
            count,
        } => {
            let mut items = vec![sym("sketch-points"), number(sketch.get())];
            items.push(list(points(p).collect()));
            items.extend(count.iter().map(expr_node));
            list(items)
        }
        PatternLayout::Skipping { .. } => list(vec![
            sym("skipping"),
            full(layout.full()),
            list(layout.skipped().into_iter().map(small_node).collect()),
        ]),
        PatternLayout::Linear { .. } | PatternLayout::Circular { .. } => full(layout),
    }
}

/// The items of a plain list.
fn plain<'a>(node: &'a SExpr, what: &'static str) -> R<&'a [SExpr]> {
    match node {
        SExpr::List(items, _) => Ok(items),
        _ => Err(expected(what, node)),
    }
}

/// The arguments of a layout tagged `head`, or `None` for another tag.
pub(super) fn read_layout(
    head: &str,
    items: &mut Items<'_>,
    full: fn(&SExpr) -> R<PatternLayout>,
) -> R<Option<PatternLayout>> {
    Ok(Some(match head {
        "grid" => PatternLayout::Grid {
            directions: [
                exprs(items.next("first direction")?)?,
                exprs(items.next("second direction")?)?,
            ],
            spacings: exprs(items.next("spacings")?)?,
            counts: exprs(items.next("counts")?)?,
        },
        "sketch-points" => PatternLayout::SketchPoints {
            sketch: feature_id(items)?,
            points: read_points(plain(items.next("points")?, "list of point ids")?)?,
            count: items.rest_one("count")?.map(expr).transpose()?,
        },
        "skipping" => {
            let node = items.next("pattern layout")?;
            if matches!(tagged(node, "pattern layout")?, ("skipping", _)) {
                return Err(expected("a layout that skips nothing", node));
            }
            let layout = full(node)?;
            let skip = plain(items.next("skipped instances")?, "list of instances")?;
            let skip = skip.iter().map(|node| small(node, "instance"));
            layout.skipping(skip.collect::<R<_>>()?)
        }
        _ => return Ok(None),
    }))
}

pub(super) fn path_profile(path: &PathProfile) -> SExpr {
    let segments = path.path.iter().map(|&segment| list(source(segment)));
    let head = [
        sym("path-profile"),
        number(path.sketch.get()),
        expr_node(&path.thickness),
    ];
    list(head.into_iter().chain(segments).collect())
}

pub(super) fn read_path_profile(items: &mut Items<'_>) -> R<PathProfile> {
    let sketch = feature_id(items)?;
    let thickness = expr(items.next("path thickness")?)?;
    let segment = |node: &SExpr| -> R<ProfileSource> {
        let mut it = Items::whole(node, "path segment")?;
        let segment = read_source(&mut it)?;
        it.finish()?;
        Ok(segment)
    };
    let path = items.rest().iter().map(segment).collect::<R<_>>()?;
    Ok(PathProfile {
        sketch,
        path,
        thickness,
    })
}

/// Extents of format version 7.
pub(super) fn extent(extent: &ExtrudeExtent) -> Option<SExpr> {
    match extent {
        ExtrudeExtent::ThroughAll { both } => Some(list(vec![
            sym("through-all"),
            sym(if *both { "both-ways" } else { "one-way" }),
        ])),
        ExtrudeExtent::UpToFace(face) => Some(list(vec![
            sym("up-to-face"),
            body_node(face.body),
            face_node(&face.face),
        ])),
        _ => None,
    }
}

pub(super) fn read_extent(head: &str, items: &mut Items<'_>) -> R<Option<ExtrudeExtent>> {
    Ok(Some(match head {
        "through-all" => {
            let ways = items.next("one-way or both-ways")?;
            let both = match ways {
                SExpr::Symbol(text, _) if text == "both-ways" => true,
                SExpr::Symbol(text, _) if text == "one-way" => false,
                _ => return Err(expected("one-way or both-ways", ways)),
            };
            ExtrudeExtent::ThroughAll { both }
        }
        "up-to-face" => ExtrudeExtent::UpToFace(FaceRef {
            body: body(items.next("body")?)?,
            face: face_name(items.next("face name")?)?,
        }),
        _ => return Ok(None),
    }))
}

/// Face roles of format version 7.
pub(super) fn role(role: FaceRole) -> SExpr {
    let mut items = vec![sym(match role {
        FaceRole::EntryWall => "entry-wall",
        FaceRole::EntryFloor => "entry-floor",
        FaceRole::DrillTip => "drill-tip",
        FaceRole::PathSide { right: false, .. } => "path-left",
        FaceRole::PathSide { right: true, .. } => "path-right",
        FaceRole::PathEnd { last: false } => "path-start",
        FaceRole::PathEnd { last: true } => "path-end",
        FaceRole::PathCorner(_) => "path-corner",
        _ => "unknown",
    })];
    if let FaceRole::PathSide { along: of, .. } | FaceRole::PathCorner(of) = role {
        items.extend(source(of));
    }
    list(items)
}

pub(super) fn read_role(head: &str, items: &mut Items<'_>) -> R<Option<FaceRole>> {
    Ok(Some(match head {
        "entry-wall" => FaceRole::EntryWall,
        "entry-floor" => FaceRole::EntryFloor,
        "drill-tip" => FaceRole::DrillTip,
        "path-left" | "path-right" => FaceRole::PathSide {
            along: read_source(items)?,
            right: head == "path-right",
        },
        "path-start" => FaceRole::PathEnd { last: false },
        "path-end" => FaceRole::PathEnd { last: true },
        "path-corner" => FaceRole::PathCorner(read_source(items)?),
        _ => return Ok(None),
    }))
}
