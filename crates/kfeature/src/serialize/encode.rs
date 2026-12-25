//! Document to canonical s-expression text.

use super::MAGIC;
use super::sexpr::{SExpr, list, print, string, sym};
use crate::document::Document;
use crate::expr::Expr;
use crate::feature::{
    BodyRef, BooleanOp, ChamferShape, CombineMode, ExtrudeDraft, ExtrudeExtent, ExtrudeOptions,
    ExtrudeWall, FaceSurface, Feature, FeatureKind, MirrorMode, PathSegment, PatternLayout,
    Placement, PlacementBase, Profile, RevolveAxis, RevolveExtent, RigidMotion, ShellSide,
};
use crate::naming::edges::EdgeRef;
use crate::naming::{FaceName, FaceRole, NameStep, PieceNames};

pub(super) fn write(document: &Document) -> String {
    let parameters = std::iter::once(sym("parameters"))
        .chain(
            document
                .parameters()
                .iter()
                .map(|param| list(vec![sym("param"), string(param.name()), expr(param.expr())])),
        )
        .collect();
    let features = std::iter::once(sym("features"))
        .chain(document.features().iter().map(feature))
        .collect();
    let version = super::version::of(document);
    let mut settings = vec![
        sym("settings"),
        list(vec![
            sym("combine-strategy"),
            sym(document.combine_strategy().name()),
        ]),
    ];
    if document.piece_names() != PieceNames::ByPosition {
        let rule = sym(document.piece_names().name());
        settings.push(list(vec![sym("piece-names"), rule]));
    }
    if let Some(active) = document.rollback() {
        settings.push(list(vec![sym("rollback"), sym(&active.to_string())]));
    }
    let mut nodes = Vec::new();
    if version >= 2 {
        nodes.push(list(settings));
    }
    nodes.push(list(parameters));
    if !document.configurations().is_empty() {
        nodes.push(tagged("configurations", document.configurations(), |c| {
            let mut items = vec![sym("configuration"), string(c.name())];
            items.extend(
                c.overrides()
                    .iter()
                    .map(|(name, e)| list(vec![sym("set"), string(name), expr(e)])),
            );
            list(items)
        }));
    }
    nodes.push(list(features));
    nodes.push(list(vec![sym("next-id"), number(document.next_id())]));
    let mut out = format!("{MAGIC} {version}\n");
    for node in nodes {
        print(&node, 0, &mut out);
        out.push('\n');
    }
    out
}

/// `(head item ...)`.
fn tagged<T>(head: &str, items: &[T], item: impl Fn(&T) -> SExpr) -> SExpr {
    list(
        std::iter::once(sym(head))
            .chain(items.iter().map(item))
            .collect(),
    )
}

pub(super) fn number(value: u64) -> SExpr {
    sym(&value.to_string())
}

pub(super) fn small(value: u32) -> SExpr {
    sym(&value.to_string())
}

pub(super) fn expr(e: &Expr) -> SExpr {
    string(e.source())
}

pub(super) fn exprs(items: &[Expr]) -> SExpr {
    list(items.iter().map(expr).collect())
}

pub(super) fn body(r: BodyRef) -> SExpr {
    list(vec![sym("body"), number(r.feature.get()), small(r.output)])
}

pub(super) fn face_name(name: &FaceName) -> SExpr {
    let role = match name.role {
        FaceRole::CapStart => list(vec![sym("cap-start")]),
        FaceRole::CapEnd => list(vec![sym("cap-end")]),
        FaceRole::Side(i) => list(vec![sym("side"), small(i)]),
        FaceRole::HoleSide { hole, edge } => list(vec![sym("hole-side"), small(hole), small(edge)]),
        FaceRole::CylinderSide => list(vec![sym("cylinder-side")]),
        FaceRole::ConeSide => list(vec![sym("cone-side")]),
        FaceRole::SphereFace => list(vec![sym("sphere-face")]),
        FaceRole::TorusFace => list(vec![sym("torus-face")]),
        FaceRole::Blend(i) => list(vec![sym("blend"), small(i)]),
        FaceRole::BlockFace(side) => list(vec![sym("block-face"), sym(side.name())]),
        FaceRole::SketchSide(source) => list(
            std::iter::once(sym("sketch-side"))
                .chain(super::sketch::source(source))
                .collect(),
        ),
        FaceRole::EntryWall
        | FaceRole::EntryFloor
        | FaceRole::DrillTip
        | FaceRole::PathSide { .. }
        | FaceRole::PathEnd { .. }
        | FaceRole::PathCorner(_) => super::shapes::role(name.role),
    };
    let mut items = vec![
        sym("face"),
        number(name.feature.get()),
        small(name.instance),
        role,
    ];
    for step in &name.path {
        items.push(match step {
            NameStep::Split(i) => list(vec![sym("split"), small(*i)]),
            NameStep::Copy(id) => list(vec![sym("copy"), number(id.get())]),
            NameStep::Mirror(id) => list(vec![sym("mirror"), number(id.get())]),
            NameStep::Shell(id) => list(vec![sym("shell"), number(id.get())]),
            NameStep::Piece(j) => list(vec![sym("piece"), small(*j)]),
            NameStep::Wall { inner } => list(vec![
                sym("wall"),
                sym(if *inner { "inner" } else { "outer" }),
            ]),
            NameStep::Corner => list(vec![sym("corner")]),
            NameStep::Beside(faces) => tagged("beside", faces, face_name),
            NameStep::Instance { feature, instance } => list(vec![
                sym("instance"),
                number(feature.get()),
                small(*instance),
            ]),
        });
    }
    list(items)
}

pub(super) fn placement(p: &Placement) -> SExpr {
    let base = match &p.base {
        PlacementBase::WorldXY => list(vec![sym("world-xy")]),
        PlacementBase::WorldYZ => list(vec![sym("world-yz")]),
        PlacementBase::WorldZX => list(vec![sym("world-zx")]),
        PlacementBase::Explicit {
            origin,
            normal,
            x_dir,
        } => list(vec![
            sym("explicit"),
            exprs(origin),
            exprs(normal),
            exprs(x_dir),
        ]),
        PlacementBase::OnFace(face) => {
            list(vec![sym("on-face"), body(face.body), face_name(&face.face)])
        }
    };
    list(vec![
        sym("placement"),
        base,
        exprs(&p.offset),
        expr(&p.rotation),
    ])
}

fn profile(p: &Profile) -> SExpr {
    let polygon = match p {
        Profile::Polygon(polygon) => polygon,
        Profile::Sketch(selected) => return super::sketch::write_profile(selected),
        Profile::Path(path) => return super::shapes::path_profile(path),
    };
    let outer = std::iter::once(sym("outer"))
        .chain(polygon.outer.iter().map(|point| exprs(point)))
        .collect();
    let holes = std::iter::once(sym("holes"))
        .chain(polygon.holes.iter().map(|ring| {
            list(
                std::iter::once(sym("ring"))
                    .chain(ring.iter().map(|point| exprs(point)))
                    .collect(),
            )
        }))
        .collect();
    list(vec![sym("polygon"), list(outer), list(holes)])
}

fn mode(m: CombineMode) -> SExpr {
    match m {
        CombineMode::NewBody => list(vec![sym("new-body")]),
        CombineMode::Add(target) => list(vec![sym("add"), body(target)]),
        CombineMode::Cut(target) => list(vec![sym("cut"), body(target)]),
        CombineMode::Intersect(target) => list(vec![sym("intersect"), body(target)]),
    }
}

pub(super) fn op_name(op: BooleanOp) -> &'static str {
    match op {
        BooleanOp::Unite => "unite",
        BooleanOp::Subtract => "subtract",
        BooleanOp::Intersect => "intersect",
    }
}

fn motion(m: &RigidMotion) -> SExpr {
    list(vec![
        sym("motion"),
        exprs(&m.translation),
        exprs(&m.axis),
        expr(&m.angle),
    ])
}

fn kind(k: &FeatureKind) -> SExpr {
    if let Some(node) = (kind_v4(k).or_else(|| kind_v5(k))).or_else(|| super::shapes::kind(k)) {
        return node;
    }
    match k {
        FeatureKind::Sketch(def) => super::sketch::write_sketch(def),
        FeatureKind::Block { placement: p, size } => {
            list(vec![sym("block"), placement(p), exprs(size)])
        }
        FeatureKind::Cylinder {
            placement: p,
            radius,
            height,
        } => list(vec![
            sym("cylinder"),
            placement(p),
            expr(radius),
            expr(height),
        ]),
        FeatureKind::Sphere {
            placement: p,
            radius,
        } => list(vec![sym("sphere"), placement(p), expr(radius)]),
        FeatureKind::Cone {
            placement: p,
            base_radius,
            top_radius,
            height,
        } => list(vec![
            sym("cone"),
            placement(p),
            expr(base_radius),
            expr(top_radius),
            expr(height),
        ]),
        FeatureKind::Torus {
            placement: p,
            major_radius,
            minor_radius,
        } => list(vec![
            sym("torus"),
            placement(p),
            expr(major_radius),
            expr(minor_radius),
        ]),
        FeatureKind::Revolve {
            placement: p,
            profile: pr,
            axis,
            extent,
            mode: m,
        } => list(vec![
            sym("revolve"),
            placement(p),
            profile(pr),
            match axis {
                RevolveAxis::Points([a, b]) => list(vec![sym("axis-points"), exprs(a), exprs(b)]),
                RevolveAxis::SketchLine(line) => list(vec![sym("axis-line"), small(line.raw())]),
            },
            match extent {
                RevolveExtent::Full => list(vec![sym("full-turn")]),
                RevolveExtent::Angle(angle) => list(vec![sym("angle"), expr(angle)]),
            },
            mode(*m),
        ]),
        FeatureKind::Extrude {
            placement: p,
            profile: pr,
            distance,
            options,
            mode: m,
        } => {
            let mut items = vec![
                sym("extrude"),
                placement(p),
                profile(pr),
                expr(distance),
                mode(*m),
            ];
            items.extend(extrude_options(options));
            list(items)
        }
        FeatureKind::Hole {
            target,
            placement: p,
            position,
            diameter,
            depth,
        } => list(vec![
            sym("hole"),
            body(*target),
            placement(p),
            exprs(position),
            expr(diameter),
            super::shapes::depth(depth),
        ]),
        FeatureKind::Boolean { op, target, tool } => list(vec![
            sym("boolean"),
            sym(op_name(*op)),
            body(*target),
            body(*tool),
        ]),
        FeatureKind::Pattern {
            seed,
            target,
            layout,
        } => list(vec![
            sym("pattern"),
            number(seed.get()),
            body(*target),
            pattern_layout(layout),
        ]),
        FeatureKind::Transform {
            source,
            motion: m,
            keep_original,
        } => list(vec![
            sym("transform"),
            body(*source),
            motion(m),
            sym(if *keep_original { "true" } else { "false" }),
        ]),
        FeatureKind::Chamfer {
            target,
            edges,
            distance,
            shape,
        } => {
            let mut items = vec![sym("chamfer"), body(*target), edge_list(edges)];
            items.push(expr(distance));
            match shape {
                ChamferShape::Equal => {}
                ChamferShape::Distances {
                    other: size,
                    reference,
                } => items.push(list(vec![
                    sym("other-distance"),
                    expr(size),
                    face_name(reference),
                ])),
                ChamferShape::Angle { angle, reference } => {
                    items.push(list(vec![sym("angle"), expr(angle), face_name(reference)]));
                }
            }
            list(items)
        }
        FeatureKind::Fillet {
            target,
            edges,
            radius,
        } => list(vec![
            sym("fillet"),
            body(*target),
            edge_list(edges),
            expr(radius),
        ]),
        FeatureKind::Shell { .. }
        | FeatureKind::OffsetFaces { .. }
        | FeatureKind::Mirror { .. }
        | FeatureKind::Scale { .. }
        | FeatureKind::Sweep { .. }
        | FeatureKind::BodyPattern { .. }
        | FeatureKind::Draft { .. }
        | FeatureKind::MoveFaces { .. }
        | FeatureKind::ReplaceFace { .. }
        | FeatureKind::DeleteFaces { .. }
        | FeatureKind::Drill(_)
        | FeatureKind::Split { .. } => list(vec![sym(k.label())]),
    }
}

fn pattern_layout(layout: &PatternLayout) -> SExpr {
    match layout {
        PatternLayout::Linear {
            direction,
            spacing,
            count,
        } => list(vec![
            sym("linear"),
            exprs(direction),
            expr(spacing),
            expr(count),
        ]),
        PatternLayout::Circular {
            axis_origin,
            axis_direction,
            angle_step,
            count,
        } => list(vec![
            sym("circular"),
            exprs(axis_origin),
            exprs(axis_direction),
            expr(angle_step),
            expr(count),
        ]),
        PatternLayout::Grid { .. }
        | PatternLayout::SketchPoints { .. }
        | PatternLayout::Skipping { .. } => super::shapes::layout(layout, pattern_layout),
    }
}

fn flag(value: bool) -> SExpr {
    sym(if value { "true" } else { "false" })
}

fn path_piece(piece: &PathSegment) -> SExpr {
    match piece {
        PathSegment::Line { length } => list(vec![sym("line"), expr(length)]),
        PathSegment::Arc {
            radius,
            angle,
            toward,
        } => list(vec![sym("arc"), expr(radius), expr(angle), exprs(toward)]),
    }
}

/// Feature kinds of format version 4.
fn kind_v4(k: &FeatureKind) -> Option<SExpr> {
    Some(match k {
        FeatureKind::Shell {
            target,
            open,
            thickness,
            side,
        } => list(vec![
            sym("shell"),
            body(*target),
            list(
                std::iter::once(sym("open"))
                    .chain(open.iter().map(face_name))
                    .collect(),
            ),
            expr(thickness),
            sym(match side {
                ShellSide::Inward => "inward",
                ShellSide::Outward => "outward",
            }),
        ]),
        FeatureKind::OffsetFaces { target, faces } => list(vec![
            sym("offset-faces"),
            body(*target),
            list(
                std::iter::once(sym("offsets"))
                    .chain(faces.iter().map(|(face, distance)| {
                        list(vec![sym("offset"), face_name(face), expr(distance)])
                    }))
                    .collect(),
            ),
        ]),
        FeatureKind::Mirror {
            target,
            plane,
            mode,
        } => list(vec![
            sym("mirror"),
            body(*target),
            placement(plane),
            sym(match mode {
                MirrorMode::Image => "image",
                MirrorMode::Copy => "copy",
                MirrorMode::Unite => "unite",
            }),
        ]),
        FeatureKind::Scale {
            target,
            center,
            factor,
        } => list(vec![
            sym("scale"),
            body(*target),
            exprs(center),
            expr(factor),
        ]),
        FeatureKind::Sweep {
            placement: p,
            profile: pr,
            path,
            mode: m,
        } => list(vec![
            sym("sweep"),
            placement(p),
            profile(pr),
            list(
                std::iter::once(sym("path"))
                    .chain(path.iter().map(path_piece))
                    .collect(),
            ),
            mode(*m),
        ]),
        FeatureKind::BodyPattern {
            target,
            layout,
            unite,
        } => list(vec![
            sym("body-pattern"),
            body(*target),
            pattern_layout(layout),
            flag(*unite),
        ]),
        _ => return None,
    })
}

/// Feature kinds of format versions 5 and 8 that edit faces.
fn kind_v5(k: &FeatureKind) -> Option<SExpr> {
    let mut items = vec![sym(k.label())];
    match k {
        FeatureKind::Draft {
            target,
            faces,
            neutral,
            angle,
        } => items.extend([
            body(*target),
            tagged("faces", faces, face_name),
            placement(neutral),
            expr(angle),
        ]),
        FeatureKind::MoveFaces {
            target,
            faces,
            motion: m,
        } => items.extend([body(*target), tagged("faces", faces, face_name), motion(m)]),
        FeatureKind::DeleteFaces { target, faces } => {
            items.extend([body(*target), tagged("faces", faces, face_name)]);
        }
        FeatureKind::ReplaceFace {
            target,
            face,
            placement: p,
            surface,
        } => items.extend([
            body(*target),
            face_name(face),
            placement(p),
            match surface {
                FaceSurface::Plane => list(vec![sym("plane")]),
                FaceSurface::Cylinder { radius } => list(vec![sym("cylinder"), expr(radius)]),
                FaceSurface::Sphere { radius } => list(vec![sym("sphere"), expr(radius)]),
            },
        ]),
        _ => return None,
    }
    Some(list(items))
}

fn edge_list(edges: &[EdgeRef]) -> SExpr {
    let head = std::iter::once(sym("edges"));
    list(head.chain(edges.iter().map(edge_ref)).collect())
}

/// The options an extrusion has, in their one order.
fn extrude_options(options: &ExtrudeOptions) -> Vec<SExpr> {
    let mut out = Vec::new();
    match &options.extent {
        ExtrudeExtent::OneSided => {}
        ExtrudeExtent::Symmetric => out.push(list(vec![sym("symmetric")])),
        ExtrudeExtent::TwoSided { backward } => {
            out.push(list(vec![sym("backward"), expr(backward)]));
        }
        ExtrudeExtent::ThroughAll { .. } | ExtrudeExtent::UpToFace(_) => {
            out.extend(super::shapes::extent(&options.extent));
        }
    }
    if let Some(ExtrudeDraft { angle, folded }) = &options.draft {
        let plane = sym(if *folded { "folded" } else { "through" });
        out.push(list(vec![sym("draft"), expr(angle), plane]));
    }
    if let Some(offset) = &options.offset {
        out.push(list(vec![sym("offset"), expr(offset)]));
    }
    if let Some(ExtrudeWall { outward, inward }) = &options.wall {
        out.push(list(vec![sym("wall"), expr(outward), expr(inward)]));
    }
    out
}

fn edge_ref(edge: &EdgeRef) -> SExpr {
    let [a, b] = &edge.faces;
    let mut items = vec![sym("edge"), face_name(a), face_name(b)];
    if let Some(nth) = edge.nth {
        items.push(small(nth));
    }
    list(items)
}

fn feature(f: &Feature) -> SExpr {
    list(vec![
        sym("feature"),
        number(f.id().get()),
        string(&f.name),
        sym(if f.suppressed { "true" } else { "false" }),
        kind(&f.kind),
    ])
}
