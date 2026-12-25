//! The solids of a file in the coordinates of their own representations:
//! those it states, and those its loose faces close to.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};

use kcore::tolerance::{LINEAR_RESOLUTION, Tolerances};
use kmodel::brep::Brep;
use kmodel::check::{BrepCheckError, check_orientation};
use kmodel::measure::face_terms;
use kmodel::normalize::{NormalizeError, Normalized, normalize_traced};
use kmodel::sew::SewError;

use super::model::Model;
use super::placement::{Index, MAX_ASSEMBLY_DEPTH, Rigid, SURFACE_MODELS};
use super::soup::Sheet;
use super::topo::{self, SolidBuilder};
use super::units::{self, Units};
use super::{ReadOptions, StepNote, orient, repair, shells, soup};
use crate::error::{At, StepReadError};

/// A solid as read.
pub(super) struct Body {
    /// Instance the solid comes from.
    pub entity: u64,
    /// A representation holding it.
    pub rep: Option<u64>,
    pub tolerance: f64,
    pub brep: Brep,
    /// Instance of each face of `brep`.
    pub faces: Vec<u64>,
}

/// What is left of the reader's budgets.
struct Budget {
    reads: usize,
    points: usize,
}

/// Takes a solid; may add notes.
pub(super) type Sink<'a> = dyn FnMut(Body, &mut Vec<StepNote>) -> Result<(), StepReadError> + 'a;

/// Hand every solid of the file to `sink`, stated solids first, each kind in
/// instance-name order. An error of `sink` ends the reading.
///
/// Loose faces that do not close are a refusal in a file without any solid
/// and a note otherwise.
pub(super) fn bodies(
    m: &Model<'_>,
    index: &Index,
    options: &ReadOptions,
    notes: &mut Vec<StepNote>,
    sink: &mut Sink<'_>,
) -> Result<(), StepReadError> {
    let mut budget = Budget {
        reads: options.max_topology_reads,
        points: options.max_curve_points,
    };
    let mut found = 0usize;
    for (&solid, reps) in &index.solids {
        let (units, rep) = units_of(m, index, solid, reps, notes)?;
        let body = stated(m, solid, rep, &units, options, &mut budget, notes)?;
        found += 1;
        sink(body, notes)?;
    }
    let (closed, open) = loose(m, index, options, &mut budget, notes)?;
    for body in closed {
        found += 1;
        sink(body, notes)?;
    }
    if found == 0 {
        return Err(open
            .into_iter()
            .next()
            .map_or(StepReadError::NoSolids, |e| e.1));
    }
    notes.extend(open.into_iter().map(|(model, error)| StepNote::NotSewn {
        model,
        error: Box::new(error),
    }));
    Ok(())
}

/// Units of an item listed by `reps`, and the representation to place it by.
fn units_of(
    m: &Model<'_>,
    index: &Index,
    item: u64,
    reps: &[u64],
    notes: &mut Vec<StepNote>,
) -> Result<(Units, Option<u64>), StepReadError> {
    Ok(match reps {
        [] => match units::file_units(m)? {
            Some(u) => (u, None),
            None => {
                notes.push(StepNote::AssumedUnits { solid: item });
                (Units::METRE, None)
            }
        },
        [rep, rest @ ..] => {
            let u = index.rep_units(m, *rep)?;
            for r in rest {
                if index.group(*r) != index.group(*rep) || index.rep_units(m, *r)? != u {
                    return Err(StepReadError::Placement {
                        at: m.at(item),
                        reason: "solid belongs to several unrelated representations",
                    });
                }
            }
            (u, Some(*rep))
        }
    })
}

fn tolerance_of(units: &Units, options: &ReadOptions) -> f64 {
    units
        .uncertainty
        .unwrap_or(0.0)
        .max(options.min_tolerance)
        .max(LINEAR_RESOLUTION)
}

/// Run `read` on a builder that spends from `budget`.
fn build<'m, 'a>(
    m: &'m Model<'a>,
    units: &Units,
    options: &ReadOptions,
    budget: &mut Budget,
    read: impl FnOnce(&mut SolidBuilder<'m, 'a>) -> Result<(), StepReadError>,
) -> Result<SolidBuilder<'m, 'a>, StepReadError> {
    let tolerance = tolerance_of(units, options);
    let mut builder = SolidBuilder::new(m, units.length, units.angle, tolerance);
    builder.reads_left = budget.reads;
    builder.points_left = budget.points;
    let result = read(&mut builder).and_then(|()| builder.settle());
    budget.reads = builder.reads_left;
    budget.points = builder.points_left;
    match result {
        Ok(()) => Ok(builder),
        Err(StepReadError::LimitExceeded { what, limit }) => Err(StepReadError::LimitExceeded {
            what,
            limit: match what {
                topo::TOPOLOGY_READS => options.max_topology_reads,
                topo::CURVE_POINTS => options.max_curve_points,
                _ => limit,
            },
        }),
        Err(e) => Err(e),
    }
}

/// Read a `MANIFOLD_SOLID_BREP` or `BREP_WITH_VOIDS`.
fn stated(
    m: &Model<'_>,
    solid: u64,
    rep: Option<u64>,
    units: &Units,
    options: &ReadOptions,
    budget: &mut Budget,
    notes: &mut Vec<StepNote>,
) -> Result<Body, StepReadError> {
    let at = m.at(solid);
    let tolerance = tolerance_of(units, options);
    let mut builder = build(m, units, options, budget, |b| b.solid(solid, at))?;
    let body = |brep, faces| Body {
        entity: solid,
        rep,
        tolerance,
        brep,
        faces,
    };
    let error = match connected(m, &mut builder, at, tolerance, notes) {
        Ok(normalized) => {
            let id = |f: usize| {
                let origin = normalized.face_origin.get(f).map_or(0, |o| o.0);
                builder.face_ids.get(origin).copied().unwrap_or(solid)
            };
            let ids: Vec<u64> = (0..normalized.brep.faces.len()).map(id).collect();
            oriented(m, at, &normalized.brep, &ids, tolerance)?;
            return Ok(body(normalized.brep, ids));
        }
        Err(error) => error,
    };
    // An edge used by one face only: the faces may have edges of their own.
    if !matches!(
        error,
        StepReadError::Normalize {
            error: NormalizeError::UseCount { uses: 1, .. },
            ..
        }
    ) {
        return Err(error);
    }
    let mut sheets = [Sheet {
        builder,
        motion: Rigid::IDENTITY,
    }];
    let Sewing {
        bodies: mut parts,
        note,
    } = sewn(m, &mut sheets, at, rep, tolerance)?;
    notes.push(note);
    match (parts.pop(), parts.len()) {
        (Some(part), 0) => Ok(part),
        (_, others) => Err(StepReadError::DisconnectedShell {
            solid: at,
            pieces: others + 1,
        }),
    }
}

/// Normalize a solid whose faces share their edges.
fn connected(
    m: &Model<'_>,
    builder: &mut SolidBuilder<'_, '_>,
    at: At,
    tolerance: f64,
    notes: &mut Vec<StepNote>,
) -> Result<Normalized, StepReadError> {
    builder.recover_carriers().map_err(|e| match e {
        // The use count of an edge names the solid.
        StepReadError::Normalize { error, .. } => StepReadError::Normalize { solid: at, error },
        e => e,
    })?;
    // An edge used more than twice is never manifold. Refusing it here
    // keeps one edge listed very many times from reaching the
    // normalizer, whose cost grows with the square of the uses per edge.
    if let Some((edge, uses)) = shells::overused_edge(&builder.brep) {
        return Err(StepReadError::Normalize {
            solid: at,
            error: NormalizeError::UseCount { edge, uses },
        });
    }
    let reversed = repair::orient_bounds(&mut builder.brep);
    if reversed > 0 {
        notes.push(StepNote::ReversedBounds {
            solid: at.id,
            bounds: reversed,
        });
    }
    let normalized = normalize_traced(&builder.brep, tolerances(at, tolerance)?)
        .map_err(|error| StepReadError::Normalize { solid: at, error })?;
    for s in &normalized.brep.solids {
        for shell in core::iter::once(&s.outer).chain(&s.cavities) {
            let pieces = shells::pieces(&normalized.brep, shell);
            if pieces > 1 {
                return Err(StepReadError::DisconnectedShell {
                    solid: m.at(at.id),
                    pieces,
                });
            }
        }
    }
    Ok(normalized)
}

fn tolerances(at: At, linear: f64) -> Result<Tolerances, StepReadError> {
    Tolerances::with_linear(linear).map_err(|_| StepReadError::Units {
        at,
        reason: "tolerance is not finite",
    })
}

/// Refuse faces whose flags contradict their geometry.
fn oriented(
    m: &Model<'_>,
    solid: At,
    brep: &Brep,
    ids: &[u64],
    tolerance: f64,
) -> Result<(), StepReadError> {
    if brep.has_splines() {
        let tolerances = tolerances(solid, tolerance)?;
        return check_orientation(brep, tolerances).map_err(|error| match error {
            BrepCheckError::FaceAreaNotPositive(f) if f.0 < ids.len() => {
                StepReadError::InconsistentOrientation {
                    face: m.at(ids[f.0]),
                    area: face_terms(brep, f.0).map_or(f64::NAN, |t| t.area),
                }
            }
            error => StepReadError::NotOriented { solid, error },
        });
    }
    for (f, id) in brep.faces.iter().zip(ids) {
        let Some(area) = orient::face_area(brep, f) else {
            continue;
        };
        if area.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return Err(StepReadError::InconsistentOrientation {
                face: m.at(*id),
                area,
            });
        }
    }
    // A face covering a whole sphere or torus bounds material inside it
    // in an outer shell and outside it in a cavity shell.
    for s in &brep.solids {
        let shells = core::iter::once((&s.outer, 1.0)).chain(s.cavities.iter().map(|c| (c, -1.0)));
        for (shell, sign) in shells {
            for f in &shell.faces {
                let Some(face) = brep.faces.get(f.0) else {
                    continue;
                };
                if let Some(area) = orient::closed_face_sign(brep, face)
                    && area * sign <= 0.0
                {
                    return Err(StepReadError::InconsistentOrientation {
                        face: m.at(ids[f.0]),
                        area: area * sign,
                    });
                }
            }
        }
    }
    Ok(())
}

/// Surface models and bare shells by coordinate space, each with the
/// representations listing it; what stated solids already use is left out.
type Sheets = Vec<(Option<u64>, Vec<(u64, Vec<u64>)>)>;

fn sheets(m: &Model<'_>, index: &Index) -> Sheets {
    let mut by_space: BTreeMap<Option<u64>, Vec<(u64, Vec<u64>)>> = BTreeMap::new();
    let mut taken: BTreeSet<u64> = BTreeSet::new();
    for (&model, reps) in &index.sheets {
        // Malformed models are kept for `loose` to refuse.
        let shells = members(m, model).unwrap_or_else(|_| vec![model]);
        let mut fresh = false;
        for s in shells {
            fresh |= !m.is_visited(s) && taken.insert(s);
        }
        if fresh {
            let space = reps.first().map(|r| index.group(*r));
            by_space
                .entry(space)
                .or_default()
                .push((model, reps.clone()));
        }
    }
    let mut out: Sheets = by_space.into_iter().collect();
    out.sort_by_key(|(_, models)| models[0].0);
    out
}

/// The shells of a surface model; a shell is its own member.
fn members(m: &Model<'_>, id: u64) -> Result<Vec<u64>, StepReadError> {
    let Some(inst) = m.ex.data.get(&id) else {
        return Ok(vec![id]);
    };
    if !SURFACE_MODELS.iter().any(|n| inst.part(n).is_some()) {
        return Ok(vec![id]);
    }
    let rec = m.peek(id)?;
    rec.arity(2)?;
    rec.refs(1)
}

/// Loose faces to be sewn in one coordinate space.
struct Pool<'m, 'a> {
    first: u64,
    rep: Option<u64>,
    tolerance: f64,
    sheets: Vec<Sheet<'m, 'a>>,
}

impl<'m, 'a> Pool<'m, 'a> {
    /// Carry the faces into the space of `rep`.
    fn lift(&mut self, rep: u64, motion: &Rigid) {
        for s in &mut self.sheets {
            s.motion = motion.then_after(&s.motion);
        }
        self.rep = Some(rep);
    }

    fn join(&mut self, mut other: Pool<'m, 'a>) {
        self.first = self.first.min(other.first);
        self.rep = self.rep.or(other.rep);
        self.tolerance = self.tolerance.max(other.tolerance);
        self.sheets.append(&mut other.sheets);
    }

    fn sew(&mut self, m: &Model<'_>) -> Result<Sewing, StepReadError> {
        let at = m.at(self.first);
        sewn(m, &mut self.sheets, at, self.rep, self.tolerance)
    }
}

/// Solids sewn, with the note about them.
struct Sewing {
    bodies: Vec<Body>,
    note: StepNote,
}

/// Loose faces of one coordinate space and of the components placed there
/// and nowhere else.
#[derive(Default)]
struct Level<'m, 'a> {
    /// The space's own faces, with those of components that stay open.
    pool: Option<Pool<'m, 'a>>,
    /// Components that close by themselves.
    closed: Vec<(Pool<'m, 'a>, Sewing)>,
}

/// Solids of loose faces, and refusals by first model.
type Loose = (Vec<Body>, Vec<(u64, StepReadError)>);

/// Sew the loose faces of the file, those of one coordinate space together.
///
/// A system without solids may write every face of a part as a component.
/// Faces that stay open in a component placed once are therefore tried again
/// in the assembly, together with all its other loose components; and
/// components that close by themselves are joined where one turns out to be
/// the wall of a cavity in another.
fn loose<'m, 'a>(
    m: &'m Model<'a>,
    index: &Index,
    options: &ReadOptions,
    budget: &mut Budget,
    notes: &mut Vec<StepNote>,
) -> Result<Loose, StepReadError> {
    let mut depths = BTreeMap::new();
    // Deepest spaces first.
    let mut levels: BTreeMap<(Reverse<usize>, Option<u64>), Level<'m, 'a>> = BTreeMap::new();
    let mut open = Vec::new();
    for (space, models) in sheets(m, index) {
        let place = depth(m, index, space, &mut depths, 0);
        match place.and_then(|d| Ok((d, pool(m, index, space, &models, options, budget, notes)?))) {
            Ok((depth, pool)) => {
                let level = Level {
                    pool: Some(pool),
                    closed: Vec::new(),
                };
                levels.insert((Reverse(depth), space), level);
            }
            Err(e @ StepReadError::LimitExceeded { .. }) => return Err(e),
            Err(error) => open.push((models[0].0, error)),
        }
    }
    let mut done: Vec<Sewing> = Vec::new();
    while let Some(((_, space), level)) = levels.pop_first() {
        let (closed, failed) = close(m, level);
        let mut uses = index.uses(space.unwrap_or(0));
        let above = match (uses.next(), uses.len()) {
            (Some(only), 0) => {
                let parent = Some(index.group(only.parent));
                depth(m, index, parent, &mut depths, 0)
                    .and_then(|d| {
                        Ok(((Reverse(d), parent), only.parent, index.transform(m, only)?))
                    })
                    .ok()
            }
            _ => None,
        };
        let Some((key, rep, motion)) = above else {
            done.extend(closed.into_iter().map(|c| c.1));
            open.extend(failed.map(|(pool, error)| (pool.first, error)));
            continue;
        };
        let up = levels.entry(key).or_default();
        up.closed
            .extend(closed.into_iter().map(|(mut pool, sewing)| {
                pool.lift(rep, &motion);
                (pool, sewing)
            }));
        match failed {
            Some((mut pool, error)) if is_open(&error) => {
                pool.lift(rep, &motion);
                match &mut up.pool {
                    Some(whole) => whole.join(pool),
                    None => up.pool = Some(pool),
                }
            }
            Some((pool, error)) => open.push((pool.first, error)),
            None => {}
        }
    }
    let mut bodies = Vec::new();
    for sewing in done {
        bodies.extend(sewing.bodies);
        notes.push(sewing.note);
    }
    bodies.sort_by_key(|b| b.entity);
    open.sort_by_key(|(model, _)| *model);
    Ok((bodies, open))
}

fn is_open(error: &StepReadError) -> bool {
    matches!(error, StepReadError::Sewing { error, .. } if matches!(**error, SewError::Free(_)))
}

type Closed<'m, 'a> = Vec<(Pool<'m, 'a>, Sewing)>;

/// Sew what a level holds: the pools that close, and the one that does not.
fn close<'m, 'a>(
    m: &Model<'_>,
    level: Level<'m, 'a>,
) -> (Closed<'m, 'a>, Option<(Pool<'m, 'a>, StepReadError)>) {
    let Level { pool, mut closed } = level;
    let own = pool.as_ref().map_or(0, |p| p.sheets.len());
    let head = pool.as_ref().map(|p| (p.first, p.tolerance));
    if own == 0 && closed.len() < 2 {
        return (closed, None);
    }
    let mut parts: Closed<'m, 'a> = Vec::new();
    let mut all = pool;
    let mut counts = Vec::with_capacity(closed.len());
    for (part, sewing) in closed.drain(..) {
        counts.push((part.first, part.sheets.len(), sewing));
        match &mut all {
            Some(all) => all.join(part),
            None => all = Some(part),
        }
    }
    let Some(mut all) = all else {
        return (parts, None);
    };
    let joint = all.sew(m);
    let cavities = |s: &Sewing| {
        let count = |b: &Body| {
            b.brep
                .solids
                .iter()
                .map(|s| s.cavities.len())
                .sum::<usize>()
        };
        s.bodies.iter().map(count).sum::<usize>()
    };
    let before: usize = counts.iter().map(|(_, _, s)| cavities(s)).sum();
    let error = match joint {
        Ok(sewing) if own > 0 || cavities(&sewing) > before => {
            parts.push((all, sewing));
            return (parts, None);
        }
        Ok(_) => None,
        Err(error) => Some(error),
    };
    // Apart again.
    let mut rest = all.sheets.split_off(own);
    for (first, count, sewing) in counts {
        let after = rest.split_off(count);
        let sheets = core::mem::replace(&mut rest, after);
        let part = Pool {
            first,
            rep: all.rep,
            tolerance: all.tolerance,
            sheets,
        };
        parts.push((part, sewing));
    }
    if let Some(head) = head {
        (all.first, all.tolerance) = head;
    }
    let failed = match error {
        Some(error) if own > 0 => {
            if parts.is_empty() {
                Some((all, error))
            } else {
                match all.sew(m) {
                    Ok(sewing) => {
                        parts.push((all, sewing));
                        None
                    }
                    Err(error) => Some((all, error)),
                }
            }
        }
        _ => None,
    };
    (parts, failed)
}

/// Longest chain of assemblies around a coordinate space.
fn depth(
    m: &Model<'_>,
    index: &Index,
    space: Option<u64>,
    known: &mut BTreeMap<u64, usize>,
    level: usize,
) -> Result<usize, StepReadError> {
    let Some(space) = space else { return Ok(0) };
    if let Some(d) = known.get(&space) {
        return Ok(*d);
    }
    if level > MAX_ASSEMBLY_DEPTH {
        return Err(StepReadError::NestingTooDeep {
            line: m.at(space).line,
            limit: MAX_ASSEMBLY_DEPTH,
        });
    }
    let mut own = 0;
    for t in index.uses(space) {
        let above = depth(m, index, Some(index.group(t.parent)), known, level + 1)?;
        own = own.max(above + 1);
    }
    known.insert(space, own);
    Ok(own)
}

/// Read the loose faces of one coordinate space.
fn pool<'m, 'a>(
    m: &'m Model<'a>,
    index: &Index,
    space: Option<u64>,
    models: &[(u64, Vec<u64>)],
    options: &ReadOptions,
    budget: &mut Budget,
    notes: &mut Vec<StepNote>,
) -> Result<Pool<'m, 'a>, StepReadError> {
    let (first, reps) = &models[0];
    let (units, rep) = units_of(m, index, *first, reps, notes)?;
    let mut shells = Vec::new();
    let mut listed = BTreeSet::new();
    for (model, reps) in models {
        if let Some(item) = reps.iter().find_map(|r| index.mapped.get(r)) {
            return Err(StepReadError::Unsupported {
                at: m.at(*item),
                entity: "MAPPED_ITEM".into(),
            });
        }
        for r in reps {
            if Some(index.group(*r)) != space || index.rep_units(m, *r)? != units {
                return Err(StepReadError::Placement {
                    at: m.at(*model),
                    reason: "surface model belongs to several unrelated representations",
                });
            }
        }
        m.touch(*model);
        for s in members(m, *model)? {
            if !m.is_visited(s) && listed.insert(s) {
                shells.push((s, m.at(*model)));
            }
        }
    }
    let builder = build(m, &units, options, budget, |b| {
        shells.iter().try_for_each(|(s, from)| b.sheet(*s, *from))
    })?;
    Ok(Pool {
        first: *first,
        rep,
        tolerance: tolerance_of(&units, options),
        sheets: vec![Sheet {
            builder,
            motion: Rigid::IDENTITY,
        }],
    })
}

/// Sew `sheets` into bodies.
fn sewn(
    m: &Model<'_>,
    sheets: &mut [Sheet<'_, '_>],
    at: At,
    rep: Option<u64>,
    tolerance: f64,
) -> Result<Sewing, StepReadError> {
    let soup::Soup {
        sewn,
        ids: given,
        reversed,
    } = soup::sewn(m, sheets, at, tolerance)?;
    let mut ids = vec![0; sewn.brep.faces.len()];
    for (f, id) in sewn.faces.iter().zip(&given).rev() {
        ids[f.0] = *id;
    }
    let parts = soup::separate(&sewn.brep);
    let note = StepNote::Sewn {
        model: at.id,
        faces: given.len(),
        solids: parts.len(),
        flipped: sewn.flipped.len(),
        reversed,
        deviation: sewn.deviation,
    };
    let body = |(brep, faces): (Brep, Vec<usize>)| Body {
        entity: at.id,
        rep,
        tolerance,
        brep,
        faces: faces.into_iter().map(|f| ids[f]).collect(),
    };
    let bodies: Vec<Body> = parts.into_iter().map(body).collect();
    for b in bodies.iter().filter(|b| b.brep.has_splines()) {
        oriented(m, at, &b.brep, &b.faces, tolerance)?;
    }
    Ok(Sewing { bodies, note })
}
