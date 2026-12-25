//! Chain recipes built as features and regenerated after changes of size.

use super::engine::{Engine, Measures, Verdict};
use super::recipe::{Operation, Selector, Solid};
use kernel::{
    BooleanOperation, Frame, PlanarRegion, Point2, Point3, RegionSegment, SweepPathSegment,
    Transform, Vec3,
};
use kfeature::ksketch::{ProfileSource, Sketch};
use kfeature::naming::edges::edges_between;
use kfeature::{
    BodyRef, BooleanOp, ChamferShape, CombineMode, ConstraintRule, Document, EdgeRef, Expr,
    ExtrudeDraft, ExtrudeExtent, ExtrudeOptions, ExtrudeWall, FaceName, FeatureId, FeatureKind,
    FeatureStatus, MirrorMode, PathSegment, PatternLayout, PieceNames, Placement, PlacementBase,
    PolygonProfile, Profile, ProfileSelection, RegenResult, Regenerator, RevolveAxis,
    RevolveExtent, RigidMotion, ShellSide, SketchDef, SketchProfile, parse_document,
    write_document,
};

fn n(v: f64) -> Expr {
    Expr::number(v)
}
fn v3(v: Vec3) -> [Expr; 3] {
    v.to_array().map(n)
}
fn p3(p: Point3) -> [Expr; 3] {
    p.to_array().map(n)
}
fn at(f: &Frame) -> Placement {
    Placement::on(PlacementBase::Explicit {
        origin: p3(f.origin()),
        normal: v3(f.z()),
        x_dir: v3(f.x()),
    })
}
fn plane(p: Point3, z: Vec3) -> R<Placement> {
    Ok(at(&Frame::from_z(p, z).map_err(|e| e.to_string())?))
}

/// Name of an operation, without what it acts on.
fn kind(op: &Operation) -> String {
    let text = format!("{op:?}");
    text.split(['(', ' '])
        .next()
        .unwrap_or_default()
        .to_lowercase()
}

/// The size of a step that a parameter drives.
fn size(op: &mut Operation) -> Option<&mut f64> {
    fn of(s: &mut Solid) -> Option<&mut f64> {
        Some(match s {
            Solid::Block(_, d) => &mut d[0],
            Solid::Cylinder(_, r, _)
            | Solid::Cone(_, r, _, _)
            | Solid::Sphere(_, r)
            | Solid::Torus(_, _, r) => r,
            Solid::Extrude(_, _, h)
            | Solid::ExtrudeBoth(_, _, [h, _], _)
            | Solid::Wall(_, _, h, _) => h,
            Solid::Revolve(_, _, _, kernel::RevolveExtent::Angle(a)) => a,
            Solid::Sweep(_, _, path) => match path.first_mut()? {
                SweepPathSegment::Line { length } => length,
                _ => return None,
            },
            _ => return None,
        })
    }
    match op {
        Operation::Base(s)
        | Operation::Boolean(_, s)
        | Operation::Linear(_, _, _, _, s)
        | Operation::Circular(_, _, _, _, _, s) => of(s),
        Operation::Fillet(r, _)
        | Operation::Chamfer(r, _)
        | Operation::Shell(_, r, _)
        | Operation::Offset(r, _)
        | Operation::Draft(r, ..) => Some(r),
        _ => None,
    }
}

struct Doc {
    doc: Document,
    body: BodyRef,
    ids: Vec<Vec<FeatureId>>,
}
type R<T> = Result<T, String>;

fn profile(
    doc: &mut Document,
    frame: &Frame,
    region: &PlanarRegion,
) -> R<(Placement, Profile, Option<FeatureId>)> {
    let loops: Vec<_> = std::iter::once(region.outer())
        .chain(region.holes().iter().map(Vec::as_slice))
        .collect();
    let end = |s: &RegionSegment| match s {
        RegionSegment::Line { to } | RegionSegment::Arc { to, .. } => *to,
        RegionSegment::Circle { center, .. } => *center,
        _ => Point2::new(f64::NAN, f64::NAN),
    };
    if loops
        .iter()
        .all(|l| l.iter().all(|s| matches!(s, RegionSegment::Line { .. })))
    {
        let points = |l: &[RegionSegment]| {
            l.iter()
                .map(|s| [n(end(s).x), n(end(s).y)])
                .collect::<Vec<_>>()
        };
        let p = PolygonProfile {
            outer: points(loops[0]),
            holes: loops[1..].iter().map(|l| points(l)).collect(),
        };
        return Ok((at(frame), Profile::Polygon(p), None));
    }
    let mut s = Sketch::new();
    let err = |e| format!("sketch:{e:?}");
    let mut first = None;
    for l in loops {
        if let [RegionSegment::Circle { center, radius }] = l {
            let c = s.add_point(center.x, center.y).map_err(err)?;
            let id = s.add_circle(c, *radius, false).map_err(err)?;
            first.get_or_insert(ProfileSource::Circle(id));
            continue;
        }
        let ids = l
            .iter()
            .map(|g| s.add_point(end(g).x, end(g).y))
            .collect::<Result<Vec<_>, _>>()
            .map_err(err)?;
        for (i, g) in l.iter().enumerate() {
            let (a, b) = (ids[(i + ids.len() - 1) % ids.len()], ids[i]);
            let id = match g {
                RegionSegment::Arc { center, ccw, .. } => {
                    let c = s.add_point(center.x, center.y).map_err(err)?;
                    let (a, b) = if *ccw { (a, b) } else { (b, a) };
                    ProfileSource::Arc(s.add_arc(c, a, b, false).map_err(err)?)
                }
                _ => ProfileSource::Line(s.add_line(a, b, false).map_err(err)?),
            };
            first.get_or_insert(id);
        }
    }
    let def = SketchDef::new(at(frame), s).with_rule(ConstraintRule::AllowUnderConstrained);
    let id = doc.add_feature("sketch", FeatureKind::Sketch(Box::new(def)));
    let selection = ProfileSelection::Containing(first.ok_or("empty")?);
    Ok((
        Placement::world(),
        Profile::Sketch(SketchProfile {
            sketch: id,
            selection,
        }),
        Some(id),
    ))
}

fn solid(doc: &mut Document, s: &Solid, p: Option<Expr>, ids: &mut Vec<FeatureId>) -> R<BodyRef> {
    let mode = CombineMode::NewBody;
    let or = |v: f64| p.clone().unwrap_or_else(|| n(v));
    let mut region = |doc: &mut Document, f: &Frame, r: &PlanarRegion| -> R<(Placement, Profile)> {
        let (a, b, id) = profile(doc, f, r)?;
        ids.extend(id);
        Ok((a, b))
    };
    let kind = match s {
        Solid::Block(f, d) => FeatureKind::Block {
            placement: at(f),
            size: [or(d[0]), n(d[1]), n(d[2])],
        },
        Solid::Cylinder(f, r, h) => FeatureKind::Cylinder {
            placement: at(f),
            radius: or(*r),
            height: n(*h),
        },
        Solid::Cone(f, a, b, h) => FeatureKind::Cone {
            placement: at(f),
            base_radius: or(*a),
            top_radius: n(*b),
            height: n(*h),
        },
        Solid::Sphere(f, r) => FeatureKind::Sphere {
            placement: at(f),
            radius: or(*r),
        },
        Solid::Torus(f, a, b) => FeatureKind::Torus {
            placement: at(f),
            major_radius: n(*a),
            minor_radius: or(*b),
        },
        Solid::Extrude(f, r, h) => {
            let (placement, profile) = region(doc, f, r)?;
            FeatureKind::Extrude {
                placement,
                profile,
                distance: or(*h),
                options: Box::default(),
                mode,
            }
        }
        Solid::ExtrudeBoth(f, r, [up, down], draft) => {
            let (placement, profile) = region(doc, f, r)?;
            let options = ExtrudeOptions {
                extent: ExtrudeExtent::TwoSided { backward: n(*down) },
                draft: draft.map(|d| ExtrudeDraft {
                    angle: n(d.angle),
                    folded: d.plane == kernel::DraftPlane::Split,
                }),
                ..ExtrudeOptions::default()
            };
            FeatureKind::Extrude {
                placement,
                profile,
                distance: or(*up),
                options: Box::new(options),
                mode,
            }
        }
        Solid::Wall(f, r, h, [outward, inward]) => {
            let (placement, profile) = region(doc, f, r)?;
            let wall = ExtrudeWall {
                outward: n(*outward),
                inward: n(*inward),
            };
            let options = ExtrudeOptions {
                wall: Some(wall),
                ..ExtrudeOptions::default()
            };
            FeatureKind::Extrude {
                placement,
                profile,
                distance: or(*h),
                options: Box::new(options),
                mode,
            }
        }
        Solid::Revolve(f, r, axis, extent) => {
            let (placement, profile) = region(doc, f, r)?;
            let point = |q: Point2| [n(q.x), n(q.y)];
            let extent = match extent {
                kernel::RevolveExtent::Angle(a) => RevolveExtent::Angle(or(*a)),
                _ => RevolveExtent::Full,
            };
            FeatureKind::Revolve {
                placement,
                profile,
                axis: RevolveAxis::Points(axis.map(point)),
                extent,
                mode,
            }
        }
        Solid::Sweep(f, r, path) => {
            let (placement, profile) = region(doc, f, r)?;
            let path = path
                .iter()
                .enumerate()
                .map(|(i, s)| {
                    Ok(match s {
                        SweepPathSegment::Line { length } => PathSegment::Line {
                            length: if i == 0 { or(*length) } else { n(*length) },
                        },
                        SweepPathSegment::Arc {
                            radius,
                            angle,
                            toward,
                        } => PathSegment::Arc {
                            radius: n(*radius),
                            angle: n(*angle),
                            toward: [n(toward.x), n(toward.y)],
                        },
                        _ => return Err("unsupported path piece".to_owned()),
                    })
                })
                .collect::<R<Vec<_>>>()?;
            FeatureKind::Sweep {
                placement,
                profile,
                path,
                mode,
            }
        }
        _ => return Err("unsupported solid".into()),
    };
    let id = doc.add_feature("solid", kind);
    ids.push(id);
    Ok(BodyRef::first(id))
}

fn combine(d: &mut Doc, op: BooleanOperation, tool: BodyRef, ids: &mut Vec<FeatureId>) {
    let op = match op {
        BooleanOperation::Unite => BooleanOp::Unite,
        BooleanOperation::Subtract => BooleanOp::Subtract,
        _ => BooleanOp::Intersect,
    };
    let id = d.doc.add_feature(
        "boolean",
        FeatureKind::Boolean {
            op,
            target: d.body,
            tool,
        },
    );
    ids.push(id);
    d.body = BodyRef::first(id);
}

/// Names of what the selectors choose on the document's last body.
fn names(
    d: &Doc,
    faces: Option<&[Selector]>,
    edges: Option<&[Selector]>,
) -> R<(Vec<FaceName>, Vec<EdgeRef>)> {
    let model = d.doc.regenerate();
    let table = model.face_names(d.body).ok_or("no body")?.clone();
    let body = model.body(d.body).ok_or("no body")?;
    if model.final_bodies().len() != 1 {
        return Err("several bodies".into());
    }
    let (session, part) = model.into_session();
    let mut engine = Engine::adopt(session, part, vec![body.clone()]);
    let bodies = [body.clone()];
    let mut out = (Vec::new(), Vec::new());
    let sel = |v: Verdict| format!("select {v:?}");
    if let Some(s) = faces {
        for f in engine.select_faces(&bodies, s).map_err(sel)?.1 {
            let name = table.name_of(&f).ok_or("UNNAMED face")?.clone();
            if table.resolve_pieces(&name).len() != 1 {
                return Err("name covers pieces".into());
            }
            out.0.push(name);
        }
    }
    if let Some(s) = edges {
        let chosen = engine.select_edges(&bodies, s).map_err(sel)?.1;
        let part = engine.view().map_err(sel)?;
        for e in chosen {
            let mut sides = Vec::new();
            for fin in part.edge(e.clone()).map_err(|e| e.to_string())?.fins() {
                let face = part
                    .loop_(part.fin(fin).map_err(|e| e.to_string())?.loop_())
                    .map_err(|e| e.to_string())?
                    .face();
                sides.push(table.name_of(&face).ok_or("UNNAMED face at edge")?.clone());
            }
            let [a, b] = <[FaceName; 2]>::try_from(sides).map_err(|_| "edge without two faces")?;
            let any = EdgeRef::between(a.clone(), b.clone());
            let all = edges_between(&part, &table, &any).map_err(|e| {
                format!(
                    "EDGEREF {}",
                    format!("{e:?}").split(['(', '{', ' ']).next().unwrap_or("")
                )
            })?;
            let at = all
                .iter()
                .position(|x| *x == e)
                .ok_or("EDGEREF edge not between its faces")?;
            out.1.push(if all.len() == 1 {
                any
            } else {
                EdgeRef::nth(a, b, at as u32)
            });
        }
    }
    Ok(out)
}

/// Append one step; `Err` when it has no counterpart or cannot be named.
fn append(d: &mut Doc, op: &Operation, index: usize) -> R<()> {
    let mut ids = Vec::new();
    let mut own = op.clone();
    let p = match size(&mut own) {
        Some(value) => {
            let name = format!("P{index}");
            d.doc
                .add_parameter(&name, n(*value).source())
                .map_err(|e| e.to_string())?;
            Some(Expr::param(&name).map_err(|e| e.to_string())?)
        }
        None => None,
    };
    let q = p.clone().unwrap_or_else(|| n(0.0));
    let target = d.body;
    let mut single = None;
    match op {
        Operation::Base(s) => d.body = solid(&mut d.doc, s, p, &mut ids)?,
        Operation::Boolean(op, s) => {
            let tool = solid(&mut d.doc, s, p, &mut ids)?;
            combine(d, *op, tool, &mut ids);
        }
        Operation::Tools(op, all) => {
            for s in all {
                let tool = solid(&mut d.doc, s, None, &mut ids)?;
                combine(d, *op, tool, &mut ids);
            }
        }
        Operation::Linear(op, _, _, count, s) | Operation::Circular(op, _, _, _, count, s) => {
            let layout = match operation_layout(own) {
                Some(l) => l,
                None => return Err("layout".into()),
            };
            let seed = solid(&mut d.doc, s, p, &mut ids)?;
            let copies = d.doc.add_feature(
                "row",
                FeatureKind::BodyPattern {
                    target: seed,
                    layout,
                    unite: false,
                },
            );
            ids.push(copies);
            combine(d, *op, seed, &mut ids);
            for i in 0..*count as u32 - 1 {
                combine(
                    d,
                    *op,
                    BodyRef {
                        feature: copies,
                        output: i,
                    },
                    &mut ids,
                );
            }
        }
        Operation::Fillet(_, e) => {
            single = Some(FeatureKind::Fillet {
                target,
                edges: names(d, None, Some(e))?.1,
                radius: q,
            })
        }
        Operation::Chamfer(_, e) => {
            single = Some(FeatureKind::Chamfer {
                target,
                edges: names(d, None, Some(e))?.1,
                distance: q,
                shape: ChamferShape::Equal,
            })
        }
        Operation::ChamferDistances([a, b], face, e) => {
            let (f, edges) = names(d, Some(&[Selector::At(*face)]), Some(e))?;
            single = Some(FeatureKind::Chamfer {
                target,
                edges,
                distance: n(*a),
                shape: ChamferShape::Distances {
                    other: n(*b),
                    reference: f[0].clone(),
                },
            });
        }
        Operation::ChamferAngle(a, b, face, e) => {
            let (f, edges) = names(d, Some(&[Selector::At(*face)]), Some(e))?;
            single = Some(FeatureKind::Chamfer {
                target,
                edges,
                distance: n(*a),
                shape: ChamferShape::Angle {
                    angle: n(*b),
                    reference: f[0].clone(),
                },
            });
        }
        Operation::Shell(out, _, f) => {
            let open = if f.is_empty() {
                Vec::new()
            } else {
                names(d, Some(f), None)?.0
            };
            single = Some(FeatureKind::Shell {
                target,
                open,
                thickness: q,
                side: if *out {
                    ShellSide::Outward
                } else {
                    ShellSide::Inward
                },
            });
        }
        Operation::Offset(_, f) => {
            single = Some(FeatureKind::OffsetFaces {
                target,
                faces: names(d, Some(f), None)?
                    .0
                    .into_iter()
                    .map(|f| (f, q.clone()))
                    .collect(),
            })
        }
        Operation::Draft(_, pull, point, f) => {
            single = Some(FeatureKind::Draft {
                target,
                faces: names(d, Some(f), None)?.0,
                neutral: plane(*point, *pull)?,
                angle: q,
            })
        }
        Operation::Move(t, f) => {
            single = Some(FeatureKind::MoveFaces {
                target,
                faces: names(d, Some(f), None)?.0,
                motion: RigidMotion::translation(v3(*t)),
            })
        }
        Operation::Mirror(p, z, unite) => {
            single = Some(FeatureKind::Mirror {
                target,
                plane: plane(*p, *z)?,
                mode: if *unite {
                    MirrorMode::Unite
                } else {
                    MirrorMode::Image
                },
            })
        }
        Operation::Scale(c, f) => {
            single = Some(FeatureKind::Scale {
                target,
                center: p3(*c),
                factor: n(*f),
            })
        }
        Operation::Copy(t, p, axis, angle) => {
            let turn = Transform::rotation(*p, *axis, *angle).map_err(|e| e.to_string())?;
            let shift = turn.point(Point3::new(0.0, 0.0, 0.0)) + *t;
            let motion = RigidMotion {
                translation: p3(shift),
                axis: v3(*axis),
                angle: n(*angle),
            };
            single = Some(FeatureKind::Transform {
                source: target,
                motion,
                keep_original: false,
            });
        }
        Operation::Reimport => {}
        Operation::Delete(f) => {
            single = Some(FeatureKind::DeleteFaces {
                target,
                faces: names(d, Some(f), None)?.0,
            })
        }
    }
    if let Some(kind) = single {
        let id = d.doc.add_feature("step", kind);
        ids.push(id);
        d.body = BodyRef::first(id);
    }
    d.ids.push(ids);
    Ok(())
}

fn operation_layout(op: Operation) -> Option<PatternLayout> {
    Some(match op {
        Operation::Linear(_, dir, spacing, count, _) => PatternLayout::Linear {
            direction: v3(dir),
            spacing: n(spacing),
            count: n(count as f64),
        },
        Operation::Circular(_, p, a, step, count, _) => PatternLayout::Circular {
            axis_origin: p3(p),
            axis_direction: v3(a),
            angle_step: n(step),
            count: n(count as f64),
        },
        _ => return None,
    })
}

type Sum = (usize, f64, f64, [f64; 3]);
/// Totals over the final bodies, or the first failure.
fn total(m: &RegenResult) -> Result<Sum, String> {
    if let Some(bad) = m
        .records()
        .iter()
        .find(|r| matches!(r.status, FeatureStatus::Failed(_)))
    {
        return Err(format!("{}:{:?}", bad.id.get(), bad.status)
            .chars()
            .take(900)
            .collect());
    }
    let mut t = (0, 0.0, 0.0, [0.0; 3]);
    for (_, r) in m.final_measurements() {
        let r = r.map_err(|e| format!("measure {e:?}"))?;
        t.0 += 1;
        t.1 += r.volume;
        t.2 += r.surface_area;
        for (s, c) in
            t.3.iter_mut()
                .zip(r.centroid.map_or([0.0; 3], |c| c.to_array()))
        {
            *s += c * r.volume;
        }
    }
    for c in &mut t.3 {
        *c /= t.1;
    }
    Ok(t)
}
fn same(a: &Sum, m: &Measures) -> bool {
    let len = m.area.sqrt();
    a.0 == m.counts[0]
        && (a.1 - m.volume).abs() <= 1e-9 * m.volume
        && (a.2 - m.area).abs() <= 1e-9 * m.area
        && a.3
            .iter()
            .zip(m.centroid)
            .all(|(x, y)| (x - y).abs() <= 1e-8 * len)
}

/// One outcome of [`run`].
#[derive(Debug, Clone)]
pub struct Row {
    /// Step of the recipe.
    pub step: usize,
    /// `build`, `names`, `text`, or the change of the step's size.
    pub check: String,
    /// What came out; one that starts with `WRONG` is a defect.
    pub class: &'static str,
    /// Values, or the refusal.
    pub detail: String,
}

/// Build a recipe as features next to the facade, step by step, and leave out
/// the steps either refuses. Then change every size by a parameter, up and
/// down, and compare with the facade's result for the changed recipe, with
/// a kept model and, for the original, with the document read from its text.
pub fn run(steps: &[Operation], rule: PieceNames) -> Vec<Row> {
    let mut rows = Vec::new();
    let mut say = |step: usize, check: &str, class: &'static str, detail: String| {
        let detail = detail.replace(['\n', '\t'], " ");
        rows.push(Row {
            step,
            check: check.to_owned(),
            class,
            detail,
        });
    };
    let mut d = Doc {
        doc: Document::new(),
        body: BodyRef::first(FeatureId::new(0)),
        ids: Vec::new(),
    };
    d.doc.set_piece_names(rule);
    let mut kept: Vec<Operation> = Vec::new();
    let mut kept_at = Vec::new();
    let mut engine = Engine::new();
    let (mut selected, mut unnamed) = (Vec::new(), 0);
    for (i, op) in steps.iter().enumerate() {
        if matches!(op, Operation::Reimport) {
            continue;
        }
        if engine.step(op) != Verdict::Committed {
            if i == 0 {
                return rows;
            }
            continue;
        }
        let own = engine.measure();
        if own.counts[0] != 1 {
            engine.undo();
            if i == 0 {
                return rows;
            }
            continue;
        }
        let mut next = Doc {
            doc: d.doc.clone(),
            body: d.body,
            ids: d.ids.clone(),
        };
        if let Err(why) = append(&mut next, op, kept.len()) {
            say(
                i,
                "build",
                if why.contains("UNNAMED") || why.contains("EDGEREF") {
                    "name"
                } else {
                    "skipped"
                },
                why,
            );
            engine.undo();
            if i == 0 {
                return rows;
            }
            continue;
        }
        let model = next.doc.regenerate();
        match total(&model) {
            Ok(t) if same(&t, &own) => say(i, "build", "agree", String::new()),
            Ok(t) => {
                say(i, "build", "WRONG", format!("{t:?} facade {own:?}"));
                engine.undo();
                if i == 0 {
                    return rows;
                }
                continue;
            }
            Err(e) => {
                say(i, "build", "refused", e);
                engine.undo();
                if i == 0 {
                    return rows;
                }
                continue;
            }
        }
        let table = model.face_names(next.body).unwrap();
        if table.unnamed_count() > unnamed {
            say(
                i,
                "names",
                "unnamed",
                format!("{} of {}", table.unnamed_count(), table.entries().len()),
            );
        }
        unnamed = table.unnamed_count();
        if !table.duplicated().is_empty() {
            say(
                i,
                "names",
                "WRONG duplicated",
                format!("{:?}", table.duplicated()),
            );
        }
        selected.push(engine.selected);
        d = next;
        kept.push(op.clone());
        kept_at.push(i);
    }
    let mut keeper = Regenerator::new();
    let Ok(before) = total(keeper.regenerate(&d.doc)) else {
        return rows;
    };
    let text = write_document(&d.doc);
    match parse_document(&text) {
        Ok(back) if write_document(&back) == text && total(&back.regenerate()) == Ok(before) => {}
        _ => say(0, "text", "WRONG", String::new()),
    }
    for (j, &i) in kept_at.iter().enumerate() {
        let Some(old) = size(&mut kept[j].clone()).copied() else {
            continue;
        };
        for factor in [1.03, 0.9] {
            let value = old * factor;
            let check = format!("P*{factor}");
            let pname = format!("P{j}");
            d.doc.set_parameter(&pname, n(value).source()).unwrap();
            let kept_model = total(keeper.regenerate(&d.doc));
            let fresh = d.doc.regenerate();
            let own = total(&fresh);
            if own != kept_model {
                say(
                    i,
                    &check,
                    "WRONG incremental",
                    format!("{kept_model:?} fresh {own:?}"),
                );
            }
            // The facade with the changed step, everything chosen by geometry again.
            let mut other = Engine::new();
            let mut lost = None;
            for (k, op) in kept.iter().enumerate() {
                let mut op = op.clone();
                if k == j {
                    *size(&mut op).unwrap() = value;
                }
                let verdict = other.step(&op);
                let split = verdict == Verdict::Committed && other.measure().counts[0] != 1;
                if verdict != Verdict::Committed || other.selected != selected[k] || split {
                    lost = Some(match verdict {
                        _ if split => format!("several bodies step {k}"),
                        Verdict::Committed => format!("selection step {k}"),
                        Verdict::Refused(l, _) if other.selected != selected[k] => {
                            format!("other selection step {k}, then {l}")
                        }
                        Verdict::Refused(l, _) => {
                            format!("refused step {k} {} {l}", kind(&kept[k]))
                        }
                        v => format!("unselected step {k} {v:?}"),
                    });
                    break;
                }
            }
            match (&own, &lost) {
                (Ok(t), None) if same(t, &other.measure()) => {
                    say(i, &check, "agree", String::new())
                }
                (Ok(t), None) => say(
                    i,
                    &check,
                    "WRONG",
                    format!("{t:?} facade {:?}", other.measure()),
                ),
                (Err(_), Some(l)) if l.starts_with("refused") => {
                    say(i, &check, "both refused", l.clone())
                }
                (Err(e), None) => say(i, &check, "refused", e.clone()),
                (Ok(t), Some(l)) if l.starts_with("refused") => {
                    say(i, &check, "built alone", format!("{t:?} facade {l}"))
                }
                (Ok(_), Some(l)) => say(i, &check, "alone", l.clone()),
                (Err(e), Some(l)) => say(i, &check, "alone refused", format!("{e} facade {l}")),
            }
            d.doc.set_parameter(&pname, n(old).source()).unwrap();
            let again = total(keeper.regenerate(&d.doc));
            if again != Ok(before) {
                say(
                    i,
                    &check,
                    "WRONG return",
                    format!("{again:?} before {before:?}"),
                );
            }
        }
    }
    rows
}
