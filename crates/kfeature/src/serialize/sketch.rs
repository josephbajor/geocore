//! Text form of sketches, sketch profiles, and sketch face roles.
//!
//! ```text
//! (sketch (placement ...) (rule profile-determined)
//!   (points (p 0 0.0 0.0) ...)
//!   (lines (l 0 0 1 false) ...)
//!   (circles (c 0 4 0.004 false) ...)
//!   (arcs (a 0 5 6 7 false) ...)
//!   (constraints (k 0 (fix 0 0.0 0.0)) (k 1 (radius (circle 0) 0.004)) ...)
//!   (extended-constraints (k 2 (arc-length 0 0.01)) ...)
//!   (next 8 4 1 1 3)
//!   (bindings (bind 1 "R")))
//! ```
//!
//! Coordinates and dimension values are written with Rust's shortest
//! round-trip formatting, so a sketch reads back bit-identically; ids are
//! the sketch's own, and `next` lists the next point, line, circle, arc,
//! and constraint ids. The sketch is rebuilt with
//! [`ksketch::Sketch::from_snapshot`], which validates it like an edit.
//!
//! Version 4 adds the `extended-constraints` table (written only when the
//! sketch has one): `(point-on-arc p a)`, `(point-on-segment p l)`,
//! `(arc-length a v)`, `(equal-angle l1 l2 l3 l4)`,
//! `(signed-distance-point-line p l v)`, `(parallel-offset l1 l2 v)`,
//! `(tangent-line-curve-sided l (arc|circle id) left|right)`.
//!
//! Version 7 adds free-form geometry and what comes with it. Each list is
//! written only when it has something to say, in this order around the ones
//! above:
//!
//! ```text
//!   (extended-constraints ... (k 9 (tangent-at 4 (line 0) (spline 1))) ...)
//!   (ellipses (e 0 <center> <vertex> 0.005 false) ...)
//!   (elliptic-arcs (ea 0 <ellipse> <start> <end> false) ...)
//!   (splines (s 0 interpolated|control (1 2 3) <handle>|none <handle>|none false) ...)
//!   (driven (d 0 (length 3 0.0)) ...)
//!   (next ...)
//!   (next-free-form <ellipse> <elliptic arc> <spline> <driven>)
//!   (bindings ...)
//!   (measures (measure "name" <driven>) ...)
//!   (use layout)
//! ```
//!
//! and the constraints `(arc-sweep a v)`, `(direction l v)`,
//! `(radius-offset k1 k2 v)`, `(rotated c p q v)`, `(equal-offset a b c d)`,
//! `(midpoint-of p a b)`, `(point-on-ellipse p e)`,
//! `(point-on-elliptic-arc p a)`, `(point-on-spline p s)`,
//! `(semi-axis e v)`, `(minor-semi-axis e v)`, `(tangent-line-ellipse l e)`,
//! `(tangent-at p <entity> <entity>)`, `(curvature-at p <entity> <entity>)`,
//! where `<entity>` is `(line i)`, `(arc i)`, `(circle i)`, `(ellipse i)`,
//! `(elliptic-arc i)` or `(spline i)`.

use ksketch::{
    Arc, ArcId, Circle, CircleId, Constraint, ConstraintId, CurveId, EllipseId, EllipticArcId,
    Line, LineId, Point, PointId, ProfileSource, Sketch, SketchSnapshot, SplineId, TangencyKind,
};

use super::ParseErrorKind;
use super::decode::{
    Items, R, boolean, error, expected, expr, integer, placement, small, tagged, tagged_as,
};
use super::encode::{expr as expr_node, placement as placement_node};
use super::sexpr::{SExpr, list, sym};
use super::sketch_free::{
    extended, read_counters, read_entities, read_extended, read_measures, write_counters,
    write_entities, write_measures,
};
use crate::sketch::{
    ConstraintRule, DimensionBinding, ProfileSelection, SketchDef, SketchProfile, SketchPurpose,
};

pub(super) fn id(raw: u32) -> SExpr {
    sym(&raw.to_string())
}

pub(super) fn real(value: f64) -> SExpr {
    sym(&format!("{value:?}"))
}

pub(super) fn flag(value: bool) -> SExpr {
    sym(if value { "true" } else { "false" })
}

/// `(line 3)`, `(arc 1)`, `(circle 0)`.
pub(super) fn source(s: ProfileSource) -> Vec<SExpr> {
    match s {
        ProfileSource::Line(i) => vec![sym("line"), id(i.raw())],
        ProfileSource::Arc(i) => vec![sym("arc"), id(i.raw())],
        ProfileSource::Circle(i) => vec![sym("circle"), id(i.raw())],
        ProfileSource::Ellipse(i) => vec![sym("ellipse"), id(i.raw())],
        ProfileSource::EllipticArc(i) => vec![sym("elliptic-arc"), id(i.raw())],
        ProfileSource::Spline(i) => vec![sym("spline"), id(i.raw())],
    }
}

pub(super) fn curve(c: CurveId) -> SExpr {
    match c {
        CurveId::Circle(i) => list(vec![sym("circle"), id(i.raw())]),
        CurveId::Arc(i) => list(vec![sym("arc"), id(i.raw())]),
    }
}

pub(super) fn constraint(c: &Constraint) -> SExpr {
    let p = |p: PointId| id(p.raw());
    let l = |l: LineId| id(l.raw());
    let items = match *c {
        Constraint::Coincident { a, b } => vec![sym("coincident"), p(a), p(b)],
        Constraint::PointOnLine { point, line } => vec![sym("point-on-line"), p(point), l(line)],
        Constraint::PointOnCurve { point, curve: k } => {
            vec![sym("point-on-curve"), p(point), curve(k)]
        }
        Constraint::Midpoint { point, line } => vec![sym("midpoint"), p(point), l(line)],
        Constraint::Horizontal { line } => vec![sym("horizontal"), l(line)],
        Constraint::Vertical { line } => vec![sym("vertical"), l(line)],
        Constraint::HorizontalPoints { a, b } => vec![sym("horizontal-points"), p(a), p(b)],
        Constraint::VerticalPoints { a, b } => vec![sym("vertical-points"), p(a), p(b)],
        Constraint::Parallel { a, b } => vec![sym("parallel"), l(a), l(b)],
        Constraint::Perpendicular { a, b } => vec![sym("perpendicular"), l(a), l(b)],
        Constraint::Collinear { a, b } => vec![sym("collinear"), l(a), l(b)],
        Constraint::TangentLineCurve { line, curve: k } => {
            vec![sym("tangent-line-curve"), l(line), curve(k)]
        }
        Constraint::TangentCurves { a, b, kind } => vec![
            sym("tangent-curves"),
            curve(a),
            curve(b),
            sym(match kind {
                TangencyKind::External => "external",
                TangencyKind::Internal => "internal",
            }),
        ],
        Constraint::Concentric { a, b } => vec![sym("concentric"), curve(a), curve(b)],
        Constraint::EqualLength { a, b } => vec![sym("equal-length"), l(a), l(b)],
        Constraint::EqualRadius { a, b } => vec![sym("equal-radius"), curve(a), curve(b)],
        Constraint::Symmetric { a, b, axis } => vec![sym("symmetric"), p(a), p(b), l(axis)],
        Constraint::Fix { point, x, y } => vec![sym("fix"), p(point), real(x), real(y)],
        Constraint::Distance { a, b, value } => vec![sym("distance"), p(a), p(b), real(value)],
        Constraint::DistancePointLine { point, line, value } => {
            vec![sym("distance-point-line"), p(point), l(line), real(value)]
        }
        Constraint::HorizontalDistance { a, b, value } => {
            vec![sym("horizontal-distance"), p(a), p(b), real(value)]
        }
        Constraint::VerticalDistance { a, b, value } => {
            vec![sym("vertical-distance"), p(a), p(b), real(value)]
        }
        Constraint::Length { line, value } => vec![sym("length"), l(line), real(value)],
        Constraint::Angle { a, b, value } => vec![sym("angle"), l(a), l(b), real(value)],
        Constraint::Radius { curve: k, value } => vec![sym("radius"), curve(k), real(value)],
        Constraint::Diameter { curve: k, value } => vec![sym("diameter"), curve(k), real(value)],
    };
    list(items)
}

pub(super) fn table<T>(
    head: &str,
    rows: impl Iterator<Item = T>,
    row: impl Fn(T) -> SExpr,
) -> SExpr {
    list(std::iter::once(sym(head)).chain(rows.map(row)).collect())
}

/// `(sketch ...)` feature kind.
pub(super) fn write_sketch(def: &SketchDef) -> SExpr {
    let s = def.sketch.snapshot();
    let rule = match def.rule {
        ConstraintRule::ProfileDetermined => "profile-determined",
        ConstraintRule::AllowUnderConstrained => "allow-under-constrained",
    };
    let mut items = vec![
        sym("sketch"),
        placement_node(&def.placement),
        list(vec![sym("rule"), sym(rule)]),
        table("points", s.points.iter(), |(i, pt)| {
            list(vec![sym("p"), id(i.raw()), real(pt.x), real(pt.y)])
        }),
        table("lines", s.lines.iter(), |(i, ln)| {
            list(vec![
                sym("l"),
                id(i.raw()),
                id(ln.start.raw()),
                id(ln.end.raw()),
                flag(ln.construction),
            ])
        }),
        table("circles", s.circles.iter(), |(i, c)| {
            list(vec![
                sym("c"),
                id(i.raw()),
                id(c.center.raw()),
                real(c.radius),
                flag(c.construction),
            ])
        }),
        table("arcs", s.arcs.iter(), |(i, a)| {
            list(vec![
                sym("a"),
                id(i.raw()),
                id(a.center.raw()),
                id(a.start.raw()),
                id(a.end.raw()),
                flag(a.construction),
            ])
        }),
        table("constraints", s.constraints.iter(), |(i, c)| {
            list(vec![sym("k"), id(i.raw()), constraint(c)])
        }),
    ];
    if !s.extended_constraints.is_empty() {
        items.push(table(
            "extended-constraints",
            s.extended_constraints.iter(),
            |(i, c)| list(vec![sym("k"), id(i.raw()), extended(c)]),
        ));
    }
    write_entities(&s, &mut items);
    items.push(list(vec![
        sym("next"),
        id(s.next_point),
        id(s.next_line),
        id(s.next_circle),
        id(s.next_arc),
        id(s.next_constraint),
    ]));
    write_counters(&s, &mut items);
    items.push(table("bindings", def.bindings.iter(), |b| {
        list(vec![
            sym("bind"),
            id(b.constraint.raw()),
            expr_node(&b.value),
        ])
    }));
    write_measures(&def.measures, &mut items);
    if def.purpose == SketchPurpose::Layout {
        items.push(list(vec![sym("use"), sym("layout")]));
    }
    list(items)
}

/// `(sketch-profile <feature> all)` or `(... (containing line 3))`.
pub(super) fn write_profile(p: &SketchProfile) -> SExpr {
    let selection = match p.selection {
        ProfileSelection::All => sym("all"),
        ProfileSelection::Containing(entity) => list(
            std::iter::once(sym("containing"))
                .chain(source(entity))
                .collect(),
        ),
    };
    list(vec![
        sym("sketch-profile"),
        sym(&p.sketch.get().to_string()),
        selection,
    ])
}

pub(super) fn read_real(node: &SExpr, what: &'static str) -> R<f64> {
    match node {
        SExpr::Symbol(text, _) => match text.parse::<f64>() {
            Ok(value) if value.is_finite() => Ok(value),
            _ => Err(expected(what, node)),
        },
        _ => Err(expected(what, node)),
    }
}

/// The entity `kind raw`, if `kind` is one.
pub(super) fn source_of(kind: &str, raw: u32) -> Option<ProfileSource> {
    Some(match kind {
        "line" => ProfileSource::Line(LineId::from_raw(raw)),
        "arc" => ProfileSource::Arc(ArcId::from_raw(raw)),
        "circle" => ProfileSource::Circle(CircleId::from_raw(raw)),
        "ellipse" => ProfileSource::Ellipse(EllipseId::from_raw(raw)),
        "elliptic-arc" => ProfileSource::EllipticArc(EllipticArcId::from_raw(raw)),
        "spline" => ProfileSource::Spline(SplineId::from_raw(raw)),
        _ => return None,
    })
}

/// Source entity from `kind id` items.
pub(super) fn read_source(items: &mut Items<'_>) -> R<ProfileSource> {
    let kind = items.next("sketch entity kind")?;
    let raw = small(items.next("sketch entity id")?, "sketch entity id")?;
    match kind {
        SExpr::Symbol(text, _) => source_of(text, raw),
        _ => None,
    }
    .ok_or_else(|| expected("sketch entity kind", kind))
}

pub(super) fn read_curve(node: &SExpr) -> R<CurveId> {
    let (head, mut items) = tagged(node, "curve")?;
    let raw = small(items.next("curve id")?, "curve id")?;
    items.finish()?;
    match head {
        "circle" => Ok(CurveId::Circle(CircleId::from_raw(raw))),
        "arc" => Ok(CurveId::Arc(ArcId::from_raw(raw))),
        _ => Err(expected("(circle id) or (arc id)", node)),
    }
}

fn read_constraint(node: &SExpr) -> R<Constraint> {
    let (head, mut it) = tagged(node, "constraint")?;
    let c = constraint_args(head, &mut it)?.ok_or_else(|| expected("constraint", node))?;
    it.finish()?;
    Ok(c)
}

/// Arguments of constraint `head`, or `None` for an unknown head.
pub(super) fn constraint_args(head: &str, it: &mut Items<'_>) -> R<Option<Constraint>> {
    fn point(it: &mut Items<'_>) -> R<PointId> {
        Ok(PointId::from_raw(small(it.next("point id")?, "point id")?))
    }
    fn line(it: &mut Items<'_>) -> R<LineId> {
        Ok(LineId::from_raw(small(it.next("line id")?, "line id")?))
    }
    fn curve(it: &mut Items<'_>) -> R<CurveId> {
        read_curve(it.next("curve")?)
    }
    fn value(it: &mut Items<'_>) -> R<f64> {
        read_real(it.next("value")?, "finite number")
    }
    Ok(Some(match head {
        "coincident" => Constraint::Coincident {
            a: point(it)?,
            b: point(it)?,
        },
        "point-on-line" => Constraint::PointOnLine {
            point: point(it)?,
            line: line(it)?,
        },
        "point-on-curve" => Constraint::PointOnCurve {
            point: point(it)?,
            curve: curve(it)?,
        },
        "midpoint" => Constraint::Midpoint {
            point: point(it)?,
            line: line(it)?,
        },
        "horizontal" => Constraint::Horizontal { line: line(it)? },
        "vertical" => Constraint::Vertical { line: line(it)? },
        "horizontal-points" => Constraint::HorizontalPoints {
            a: point(it)?,
            b: point(it)?,
        },
        "vertical-points" => Constraint::VerticalPoints {
            a: point(it)?,
            b: point(it)?,
        },
        "parallel" => Constraint::Parallel {
            a: line(it)?,
            b: line(it)?,
        },
        "perpendicular" => Constraint::Perpendicular {
            a: line(it)?,
            b: line(it)?,
        },
        "collinear" => Constraint::Collinear {
            a: line(it)?,
            b: line(it)?,
        },
        "tangent-line-curve" => Constraint::TangentLineCurve {
            line: line(it)?,
            curve: curve(it)?,
        },
        "tangent-curves" => {
            let (a, b) = (curve(it)?, curve(it)?);
            let kind = it.next("tangency kind")?;
            let kind = match kind {
                SExpr::Symbol(text, _) if text == "external" => TangencyKind::External,
                SExpr::Symbol(text, _) if text == "internal" => TangencyKind::Internal,
                _ => return Err(expected("external or internal", kind)),
            };
            Constraint::TangentCurves { a, b, kind }
        }
        "concentric" => Constraint::Concentric {
            a: curve(it)?,
            b: curve(it)?,
        },
        "equal-length" => Constraint::EqualLength {
            a: line(it)?,
            b: line(it)?,
        },
        "equal-radius" => Constraint::EqualRadius {
            a: curve(it)?,
            b: curve(it)?,
        },
        "symmetric" => Constraint::Symmetric {
            a: point(it)?,
            b: point(it)?,
            axis: line(it)?,
        },
        "fix" => Constraint::Fix {
            point: point(it)?,
            x: value(it)?,
            y: value(it)?,
        },
        "distance" => Constraint::Distance {
            a: point(it)?,
            b: point(it)?,
            value: value(it)?,
        },
        "distance-point-line" => Constraint::DistancePointLine {
            point: point(it)?,
            line: line(it)?,
            value: value(it)?,
        },
        "horizontal-distance" => Constraint::HorizontalDistance {
            a: point(it)?,
            b: point(it)?,
            value: value(it)?,
        },
        "vertical-distance" => Constraint::VerticalDistance {
            a: point(it)?,
            b: point(it)?,
            value: value(it)?,
        },
        "length" => Constraint::Length {
            line: line(it)?,
            value: value(it)?,
        },
        "angle" => Constraint::Angle {
            a: line(it)?,
            b: line(it)?,
            value: value(it)?,
        },
        "radius" => Constraint::Radius {
            curve: curve(it)?,
            value: value(it)?,
        },
        "diameter" => Constraint::Diameter {
            curve: curve(it)?,
            value: value(it)?,
        },
        _ => return Ok(None),
    }))
}

/// The rows `(row ...)` of the table `(head ...)`, each read by `read`.
pub(super) fn read_table<T>(
    node: &SExpr,
    head: &'static str,
    row: &'static str,
    read: impl Fn(&mut Items<'_>) -> R<T>,
) -> R<Vec<T>> {
    tagged_as(node, head)?
        .rest()
        .iter()
        .map(|item| {
            let mut it = tagged_as(item, row)?;
            let value = read(&mut it)?;
            it.finish()?;
            Ok(value)
        })
        .collect()
}

pub(super) fn point_id(it: &mut Items<'_>) -> R<PointId> {
    Ok(PointId::from_raw(small(it.next("point id")?, "point id")?))
}

fn constraint_id(it: &mut Items<'_>) -> R<ConstraintId> {
    let raw = small(it.next("constraint id")?, "constraint id")?;
    Ok(ConstraintId::from_raw(raw))
}

pub(super) fn construction(it: &mut Items<'_>) -> R<bool> {
    boolean(it.next("construction flag")?)
}

fn read_point(it: &mut Items<'_>) -> R<(PointId, Point)> {
    let i = point_id(it)?;
    let x = read_real(it.next("x")?, "finite number")?;
    let y = read_real(it.next("y")?, "finite number")?;
    Ok((i, Point { x, y }))
}

fn read_line(it: &mut Items<'_>) -> R<(LineId, Line)> {
    let i = LineId::from_raw(small(it.next("line id")?, "line id")?);
    let line = Line {
        start: point_id(it)?,
        end: point_id(it)?,
        construction: construction(it)?,
    };
    Ok((i, line))
}

fn read_circle(it: &mut Items<'_>) -> R<(CircleId, Circle)> {
    let i = CircleId::from_raw(small(it.next("circle id")?, "circle id")?);
    let circle = Circle {
        center: point_id(it)?,
        radius: read_real(it.next("radius")?, "finite number")?,
        construction: construction(it)?,
    };
    Ok((i, circle))
}

fn read_arc(it: &mut Items<'_>) -> R<(ArcId, Arc)> {
    let i = ArcId::from_raw(small(it.next("arc id")?, "arc id")?);
    let arc = Arc {
        center: point_id(it)?,
        start: point_id(it)?,
        end: point_id(it)?,
        construction: construction(it)?,
    };
    Ok((i, arc))
}

fn read_rule(node: &SExpr) -> R<ConstraintRule> {
    let mut items = tagged_as(node, "rule")?;
    let value = items.next("constraint rule")?;
    let rule = match value {
        SExpr::Symbol(text, _) if text == "profile-determined" => ConstraintRule::ProfileDetermined,
        SExpr::Symbol(text, _) if text == "allow-under-constrained" => {
            ConstraintRule::AllowUnderConstrained
        }
        _ => return Err(expected("constraint rule", value)),
    };
    items.finish()?;
    Ok(rule)
}

/// The geometry and constraint tables, rebuilt into a sketch.
fn read_geometry(items: &mut Items<'_>) -> R<Sketch> {
    let mut snapshot = SketchSnapshot {
        points: read_table(items.next("points")?, "points", "p", read_point)?,
        lines: read_table(items.next("lines")?, "lines", "l", read_line)?,
        circles: read_table(items.next("circles")?, "circles", "c", read_circle)?,
        arcs: read_table(items.next("arcs")?, "arcs", "a", read_arc)?,
        constraints: read_table(items.next("constraints")?, "constraints", "k", |it| {
            Ok((constraint_id(it)?, read_constraint(it.next("constraint")?)?))
        })?,
        ..SketchSnapshot::default()
    };
    if let Some(node) = items.next_if("extended-constraints") {
        snapshot.extended_constraints = read_table(node, "extended-constraints", "k", |it| {
            let i = constraint_id(it)?;
            Ok((i, read_extended(it.next("extended constraint")?)?))
        })?;
    }
    read_entities(items, &mut snapshot)?;
    let next_node = items.next("next ids")?;
    let mut next = tagged_as(next_node, "next")?;
    snapshot.next_point = small(next.next("next point id")?, "next point id")?;
    snapshot.next_line = small(next.next("next line id")?, "next line id")?;
    snapshot.next_circle = small(next.next("next circle id")?, "next circle id")?;
    snapshot.next_arc = small(next.next("next arc id")?, "next arc id")?;
    snapshot.next_constraint = small(next.next("next constraint id")?, "next constraint id")?;
    next.finish()?;
    read_counters(items, &mut snapshot)?;
    Sketch::from_snapshot(&snapshot).map_err(|e| error(ParseErrorKind::Sketch(e), next_node.pos()))
}

/// Arguments of a `(sketch ...)` feature kind. Each table is read in its
/// own frame; one function for all of them took 33 KiB of stack in debug.
pub(super) fn read_sketch(items: &mut Items<'_>) -> R<SketchDef> {
    let placement = placement(items.next("placement")?)?;
    let rule = read_rule(items.next("rule")?)?;
    let sketch = read_geometry(items)?;
    let bindings = read_table(items.next("bindings")?, "bindings", "bind", |it| {
        Ok(DimensionBinding {
            constraint: constraint_id(it)?,
            value: expr(it.next("binding expression")?)?,
        })
    })?;
    Ok(SketchDef {
        placement,
        sketch,
        bindings,
        rule,
        measures: read_measures(items)?,
        purpose: read_purpose(items)?,
    })
}

/// `(use layout)`, when it is there.
fn read_purpose(items: &mut Items<'_>) -> R<SketchPurpose> {
    let Some(node) = items.next_if("use") else {
        return Ok(SketchPurpose::Profiles);
    };
    let mut it = tagged_as(node, "use")?;
    let purpose = it.next("layout")?;
    if !matches!(purpose, SExpr::Symbol(text, _) if text == "layout") {
        return Err(expected("layout", purpose));
    }
    it.finish()?;
    Ok(SketchPurpose::Layout)
}

/// Arguments of a `(sketch-profile ...)` profile.
pub(super) fn read_profile(items: &mut Items<'_>) -> R<SketchProfile> {
    let sketch = crate::FeatureId::new(integer(items.next("sketch feature id")?, "feature id")?);
    let node = items.next("profile selection")?;
    let selection = match node {
        SExpr::Symbol(text, _) if text == "all" => ProfileSelection::All,
        SExpr::List(..) => {
            let mut it = tagged_as(node, "containing")?;
            let entity = read_source(&mut it)?;
            it.finish()?;
            ProfileSelection::Containing(entity)
        }
        _ => return Err(expected("all or (containing ...)", node)),
    };
    Ok(SketchProfile { sketch, selection })
}
