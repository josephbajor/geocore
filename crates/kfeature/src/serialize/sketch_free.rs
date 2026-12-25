//! Text form of the sketch constructs of version 4 (the extended
//! constraints) and version 7: free-form entities, the constraints on them,
//! driven dimensions, and named measures. See [`super::sketch`] for the
//! tables they stand in.

use ksketch::{
    AnyConstraint, ArcId, CurveId, DrivenId, Ellipse, EllipseId, EllipticArc, EllipticArcId,
    ExtendedConstraint, LineId, LineSide, PointId, ProfileSource, SketchSnapshot, Spline, SplineId,
    SplineKind,
};

use super::decode::{Items, R, expected, small, string, tagged, tagged_as};
use super::sexpr::{SExpr, list, string as text, sym};
use super::sketch::{
    constraint, constraint_args, construction, curve, flag, id, point_id, read_curve, read_real,
    read_table, real, source, source_of, table,
};
use crate::sketch::{SketchDef, SketchMeasure, SketchPurpose};

/// Whether an extended constraint has been readable since version 4.
fn since_4(c: &ExtendedConstraint) -> bool {
    use ExtendedConstraint as X;
    matches!(
        c,
        X::PointOnArc { .. }
            | X::PointOnSegment { .. }
            | X::ArcLength { .. }
            | X::EqualAngle { .. }
            | X::SignedDistancePointLine { .. }
            | X::ParallelOffset { .. }
            | X::TangentLineCurveSided { .. }
    )
}

/// Whether a profile entity is one a version-7 text introduced.
pub(super) fn is_free_form(s: ProfileSource) -> bool {
    matches!(
        s,
        ProfileSource::Ellipse(_) | ProfileSource::EllipticArc(_) | ProfileSource::Spline(_)
    )
}

/// The free-form next-id counters: ellipse, elliptic arc, spline, driven.
fn counters(s: &SketchSnapshot) -> [u32; 4] {
    [
        s.next_ellipse,
        s.next_elliptic_arc,
        s.next_spline,
        s.next_driven,
    ]
}

/// The first version whose text can hold the sketch.
pub(super) fn sketch_since(def: &SketchDef) -> u32 {
    let s = def.sketch.snapshot();
    // An entity or driven dimension implies its counter.
    if counters(&s) != [0; 4]
        || !def.measures.is_empty()
        || def.purpose != SketchPurpose::Profiles
        || !s.extended_constraints.iter().all(|(_, c)| since_4(c))
    {
        7
    } else if !s.extended_constraints.is_empty() {
        4
    } else {
        2
    }
}

pub(super) fn extended(c: &ExtendedConstraint) -> SExpr {
    use ExtendedConstraint as X;
    let p = |p: PointId| id(p.raw());
    let l = |l: LineId| id(l.raw());
    let e = |e: EllipseId| id(e.raw());
    let on = |s: ProfileSource| list(source(s));
    let (head, args) = match *c {
        X::PointOnArc { point, arc } => ("point-on-arc", vec![p(point), id(arc.raw())]),
        X::PointOnSegment { point, line } => ("point-on-segment", vec![p(point), l(line)]),
        X::ArcLength { arc, value } => ("arc-length", vec![id(arc.raw()), real(value)]),
        X::EqualAngle { a, b, c, d } => ("equal-angle", vec![l(a), l(b), l(c), l(d)]),
        X::SignedDistancePointLine { point, line, value } => (
            "signed-distance-point-line",
            vec![p(point), l(line), real(value)],
        ),
        X::ParallelOffset { a, b, value } => ("parallel-offset", vec![l(a), l(b), real(value)]),
        X::TangentLineCurveSided {
            line,
            curve: k,
            side,
        } => {
            let side = match side {
                LineSide::Left => "left",
                LineSide::Right => "right",
            };
            (
                "tangent-line-curve-sided",
                vec![l(line), curve(k), sym(side)],
            )
        }
        X::ArcSweep { arc, value } => ("arc-sweep", vec![id(arc.raw()), real(value)]),
        X::Direction { line, value } => ("direction", vec![l(line), real(value)]),
        X::RadiusOffset { a, b, value } => ("radius-offset", vec![curve(a), curve(b), real(value)]),
        X::Rotated {
            center,
            point,
            image,
            value,
        } => ("rotated", vec![p(center), p(point), p(image), real(value)]),
        X::EqualOffset { a, b, c, d } => ("equal-offset", vec![p(a), p(b), p(c), p(d)]),
        X::MidpointOf { point, a, b } => ("midpoint-of", vec![p(point), p(a), p(b)]),
        X::PointOnEllipse { point, ellipse } => ("point-on-ellipse", vec![p(point), e(ellipse)]),
        X::PointOnEllipticArc { point, arc } => {
            ("point-on-elliptic-arc", vec![p(point), id(arc.raw())])
        }
        X::PointOnSpline { point, spline } => ("point-on-spline", vec![p(point), id(spline.raw())]),
        X::SemiAxis { ellipse, value } => ("semi-axis", vec![e(ellipse), real(value)]),
        X::MinorSemiAxis { ellipse, value } => ("minor-semi-axis", vec![e(ellipse), real(value)]),
        X::TangentLineEllipse { line, ellipse } => {
            ("tangent-line-ellipse", vec![l(line), e(ellipse)])
        }
        X::TangentAt { point, a, b } => ("tangent-at", vec![p(point), on(a), on(b)]),
        X::CurvatureAt { point, a, b } => ("curvature-at", vec![p(point), on(a), on(b)]),
    };
    list(std::iter::once(sym(head)).chain(args).collect())
}

/// The free-form entity and driven-dimension tables that are not empty.
pub(super) fn write_entities(s: &SketchSnapshot, items: &mut Vec<SExpr>) {
    if !s.ellipses.is_empty() {
        items.push(table("ellipses", s.ellipses.iter(), |(i, e)| {
            list(vec![
                sym("e"),
                id(i.raw()),
                id(e.center.raw()),
                id(e.vertex.raw()),
                real(e.minor),
                flag(e.construction),
            ])
        }));
    }
    if !s.elliptic_arcs.is_empty() {
        items.push(table("elliptic-arcs", s.elliptic_arcs.iter(), |(i, a)| {
            list(vec![
                sym("ea"),
                id(i.raw()),
                id(a.ellipse.raw()),
                id(a.start.raw()),
                id(a.end.raw()),
                flag(a.construction),
            ])
        }));
    }
    if !s.splines.is_empty() {
        items.push(table("splines", s.splines.iter(), |(i, spline)| {
            let handle = |h: Option<PointId>| h.map_or_else(|| sym("none"), |p| id(p.raw()));
            list(vec![
                sym("s"),
                id(i.raw()),
                sym(match spline.kind {
                    SplineKind::Interpolated => "interpolated",
                    SplineKind::Control => "control",
                }),
                list(spline.points.iter().map(|p| id(p.raw())).collect()),
                handle(spline.start_handle),
                handle(spline.end_handle),
                flag(spline.construction),
            ])
        }));
    }
    if !s.driven.is_empty() {
        items.push(table("driven", s.driven.iter(), |(i, c)| {
            let dimension = match c {
                AnyConstraint::Base(c) => constraint(c),
                AnyConstraint::Extended(c) => extended(c),
            };
            list(vec![sym("d"), id(i.raw()), dimension])
        }));
    }
}

/// `(next-free-form ...)` when any of its counters has moved.
pub(super) fn write_counters(s: &SketchSnapshot, items: &mut Vec<SExpr>) {
    let next = counters(s);
    if next != [0; 4] {
        let head = std::iter::once(sym("next-free-form"));
        items.push(list(head.chain(next.map(id)).collect()));
    }
}

/// `(measures (measure "name" 0) ...)` when there are any.
pub(super) fn write_measures(measures: &[SketchMeasure], items: &mut Vec<SExpr>) {
    if !measures.is_empty() {
        items.push(table("measures", measures.iter(), |m| {
            list(vec![sym("measure"), text(&m.name), id(m.dimension.raw())])
        }));
    }
}

fn line_id(it: &mut Items<'_>) -> R<LineId> {
    Ok(LineId::from_raw(small(it.next("line id")?, "line id")?))
}

fn arc_id(it: &mut Items<'_>) -> R<ArcId> {
    Ok(ArcId::from_raw(small(it.next("arc id")?, "arc id")?))
}

fn ellipse_id(it: &mut Items<'_>) -> R<EllipseId> {
    let raw = small(it.next("ellipse id")?, "ellipse id")?;
    Ok(EllipseId::from_raw(raw))
}

fn elliptic_arc_id(it: &mut Items<'_>) -> R<EllipticArcId> {
    let raw = small(it.next("elliptic arc id")?, "elliptic arc id")?;
    Ok(EllipticArcId::from_raw(raw))
}

fn spline_id(it: &mut Items<'_>) -> R<SplineId> {
    let raw = small(it.next("spline id")?, "spline id")?;
    Ok(SplineId::from_raw(raw))
}

fn driven_id(it: &mut Items<'_>) -> R<DrivenId> {
    let raw = small(it.next("driven dimension id")?, "driven dimension id")?;
    Ok(DrivenId::from_raw(raw))
}

fn value(it: &mut Items<'_>) -> R<f64> {
    read_real(it.next("value")?, "finite number")
}

fn curve_id(it: &mut Items<'_>) -> R<CurveId> {
    read_curve(it.next("curve")?)
}

/// `(line 3)`, `(spline 0)`, ... as one argument.
fn entity(it: &mut Items<'_>) -> R<ProfileSource> {
    let node = it.next("sketch entity")?;
    let (kind, mut args) = tagged(node, "sketch entity")?;
    let raw = small(args.next("sketch entity id")?, "sketch entity id")?;
    args.finish()?;
    source_of(kind, raw).ok_or_else(|| expected("sketch entity", node))
}

pub(super) fn read_extended(node: &SExpr) -> R<ExtendedConstraint> {
    let (head, mut it) = tagged(node, "extended constraint")?;
    let known = match args_since_4(head, &mut it)? {
        Some(c) => Some(c),
        None => args_since_7(head, &mut it)?,
    };
    let c = known.ok_or_else(|| expected("extended constraint", node))?;
    it.finish()?;
    Ok(c)
}

fn args_since_4(head: &str, it: &mut Items<'_>) -> R<Option<ExtendedConstraint>> {
    use ExtendedConstraint as X;
    Ok(Some(match head {
        "point-on-arc" => X::PointOnArc {
            point: point_id(it)?,
            arc: arc_id(it)?,
        },
        "point-on-segment" => X::PointOnSegment {
            point: point_id(it)?,
            line: line_id(it)?,
        },
        "arc-length" => X::ArcLength {
            arc: arc_id(it)?,
            value: value(it)?,
        },
        "equal-angle" => X::EqualAngle {
            a: line_id(it)?,
            b: line_id(it)?,
            c: line_id(it)?,
            d: line_id(it)?,
        },
        "signed-distance-point-line" => X::SignedDistancePointLine {
            point: point_id(it)?,
            line: line_id(it)?,
            value: value(it)?,
        },
        "parallel-offset" => X::ParallelOffset {
            a: line_id(it)?,
            b: line_id(it)?,
            value: value(it)?,
        },
        "tangent-line-curve-sided" => {
            let (line, curve) = (line_id(it)?, curve_id(it)?);
            let side = it.next("line side")?;
            let side = match side {
                SExpr::Symbol(text, _) if text == "left" => LineSide::Left,
                SExpr::Symbol(text, _) if text == "right" => LineSide::Right,
                _ => return Err(expected("left or right", side)),
            };
            X::TangentLineCurveSided { line, curve, side }
        }
        _ => return Ok(None),
    }))
}

fn args_since_7(head: &str, it: &mut Items<'_>) -> R<Option<ExtendedConstraint>> {
    use ExtendedConstraint as X;
    Ok(Some(match head {
        "arc-sweep" => X::ArcSweep {
            arc: arc_id(it)?,
            value: value(it)?,
        },
        "direction" => X::Direction {
            line: line_id(it)?,
            value: value(it)?,
        },
        "radius-offset" => X::RadiusOffset {
            a: curve_id(it)?,
            b: curve_id(it)?,
            value: value(it)?,
        },
        "rotated" => X::Rotated {
            center: point_id(it)?,
            point: point_id(it)?,
            image: point_id(it)?,
            value: value(it)?,
        },
        "equal-offset" => X::EqualOffset {
            a: point_id(it)?,
            b: point_id(it)?,
            c: point_id(it)?,
            d: point_id(it)?,
        },
        "midpoint-of" => X::MidpointOf {
            point: point_id(it)?,
            a: point_id(it)?,
            b: point_id(it)?,
        },
        "point-on-ellipse" => X::PointOnEllipse {
            point: point_id(it)?,
            ellipse: ellipse_id(it)?,
        },
        "point-on-elliptic-arc" => X::PointOnEllipticArc {
            point: point_id(it)?,
            arc: elliptic_arc_id(it)?,
        },
        "point-on-spline" => X::PointOnSpline {
            point: point_id(it)?,
            spline: spline_id(it)?,
        },
        "semi-axis" => X::SemiAxis {
            ellipse: ellipse_id(it)?,
            value: value(it)?,
        },
        "minor-semi-axis" => X::MinorSemiAxis {
            ellipse: ellipse_id(it)?,
            value: value(it)?,
        },
        "tangent-line-ellipse" => X::TangentLineEllipse {
            line: line_id(it)?,
            ellipse: ellipse_id(it)?,
        },
        "tangent-at" => X::TangentAt {
            point: point_id(it)?,
            a: entity(it)?,
            b: entity(it)?,
        },
        "curvature-at" => X::CurvatureAt {
            point: point_id(it)?,
            a: entity(it)?,
            b: entity(it)?,
        },
        _ => return Ok(None),
    }))
}

fn read_ellipse(it: &mut Items<'_>) -> R<(EllipseId, Ellipse)> {
    let i = ellipse_id(it)?;
    let ellipse = Ellipse {
        center: point_id(it)?,
        vertex: point_id(it)?,
        minor: read_real(it.next("second semi-axis")?, "finite number")?,
        construction: construction(it)?,
    };
    Ok((i, ellipse))
}

fn read_elliptic_arc(it: &mut Items<'_>) -> R<(EllipticArcId, EllipticArc)> {
    let i = elliptic_arc_id(it)?;
    let arc = EllipticArc {
        ellipse: ellipse_id(it)?,
        start: point_id(it)?,
        end: point_id(it)?,
        construction: construction(it)?,
    };
    Ok((i, arc))
}

fn read_spline(it: &mut Items<'_>) -> R<(SplineId, Spline)> {
    let i = spline_id(it)?;
    let kind = it.next("spline kind")?;
    let kind = match kind {
        SExpr::Symbol(text, _) if text == "interpolated" => SplineKind::Interpolated,
        SExpr::Symbol(text, _) if text == "control" => SplineKind::Control,
        _ => return Err(expected("interpolated or control", kind)),
    };
    let node = it.next("spline points")?;
    let SExpr::List(ids, _) = node else {
        return Err(expected("spline points", node));
    };
    let points = ids
        .iter()
        .map(|p| Ok(PointId::from_raw(small(p, "point id")?)))
        .collect::<R<Vec<_>>>()?;
    let handle = |it: &mut Items<'_>| match it.next("tangent handle")? {
        SExpr::Symbol(text, _) if text == "none" => Ok(None),
        node => small(node, "point id or none").map(|raw| Some(PointId::from_raw(raw))),
    };
    let spline = Spline {
        kind,
        points,
        start_handle: handle(it)?,
        end_handle: handle(it)?,
        construction: construction(it)?,
    };
    Ok((i, spline))
}

fn read_driven(it: &mut Items<'_>) -> R<(DrivenId, AnyConstraint)> {
    let i = driven_id(it)?;
    let node = it.next("driven dimension")?;
    let (head, mut args) = tagged(node, "driven dimension")?;
    let dimension = match constraint_args(head, &mut args)? {
        Some(base) => {
            args.finish()?;
            base.into()
        }
        None => read_extended(node)?.into(),
    };
    Ok((i, dimension))
}

/// The optional tables between the constraints and the id counters.
pub(super) fn read_entities(items: &mut Items<'_>, s: &mut SketchSnapshot) -> R<()> {
    if let Some(node) = items.next_if("ellipses") {
        s.ellipses = read_table(node, "ellipses", "e", read_ellipse)?;
    }
    if let Some(node) = items.next_if("elliptic-arcs") {
        s.elliptic_arcs = read_table(node, "elliptic-arcs", "ea", read_elliptic_arc)?;
    }
    if let Some(node) = items.next_if("splines") {
        s.splines = read_table(node, "splines", "s", read_spline)?;
    }
    if let Some(node) = items.next_if("driven") {
        s.driven = read_table(node, "driven", "d", read_driven)?;
    }
    Ok(())
}

pub(super) fn read_counters(items: &mut Items<'_>, s: &mut SketchSnapshot) -> R<()> {
    if let Some(node) = items.next_if("next-free-form") {
        let mut next = tagged_as(node, "next-free-form")?;
        for (slot, what) in [
            (&mut s.next_ellipse, "next ellipse id"),
            (&mut s.next_elliptic_arc, "next elliptic arc id"),
            (&mut s.next_spline, "next spline id"),
            (&mut s.next_driven, "next driven dimension id"),
        ] {
            *slot = small(next.next(what)?, what)?;
        }
        next.finish()?;
    }
    Ok(())
}

pub(super) fn read_measures(items: &mut Items<'_>) -> R<Vec<SketchMeasure>> {
    let Some(node) = items.next_if("measures") else {
        return Ok(Vec::new());
    };
    read_table(node, "measures", "measure", |it| {
        Ok(SketchMeasure {
            name: string(it.next("measure name")?, "measure name")?.to_owned(),
            dimension: driven_id(it)?,
        })
    })
}
