//! Applying many tools to one body.
//!
//! The meaning of a feature with many tools is the sequence: each tool is
//! combined into the result of the ones before it, every intermediate result
//! is one body, and names pass through every step. Runs of tools whose
//! sequence has the same outcome in one Boolean are applied together
//! (`boolean_tools`), which costs one pass over the body instead of one per
//! tool. The rest, and everything under the certified strategies, goes one
//! by one.
//!
//! # When a run equals its sequence
//!
//! *Clear tools* (every pair has a gap): what one tool does to the body is
//! out of reach of the others. A face or body that a tool separates into
//! parts keeps all of them to the end, because removing or covering a part
//! takes a tool that reaches the separating one. So the sequence splits a
//! face, or the body, or is refused, exactly where the final result shows
//! it. Named by source ([`PieceNames::BySource`]), the pieces of a face
//! have the names the finished body gives them either way, and a joined face
//! has the least of the names that went into it. Named by position they can
//! differ: pieces are numbered at every step, and a separated face can be
//! joined again around the tool by a flush face of another. There a result
//! with a split or a merged face is given up.
//!
//! In place of a run that was given up its halves are tried, each of them
//! again a run of clear tools, down to single tools.
//!
//! *A chain* ([`Chain`]: copies of the body at equal steps, each clear of
//! all but its neighbours): every step meets what an earlier one met, one
//! step further along. The first copies are applied one by one; when they
//! leave one body and split no face, neither do the later ones. Their faces
//! may merge: a merged face carries the least of the names that went into
//! it, in whatever order they did.

use std::collections::{BTreeSet, HashMap, HashSet};

use kernel::{
    BodyId, BooleanResult, BooleanToolsOutcome, BooleanToolsRequest, EdgeId, FaceId, Part,
};

use super::clear::Extents;
use super::{BuiltBody, Context, combine_step, delete_bodies};
use crate::document::CombineStrategy;
use crate::failure::{FeatureFailure, kernel};
use crate::feature::BooleanOp;
use crate::geom::GeomError;
use crate::naming::pieces::name_families;
use crate::naming::propagate::propagate;
use crate::naming::{FaceName, FaceNames, PieceNames};

#[cfg(test)]
thread_local! {
    /// Tools this thread applied together with others.
    pub(crate) static TOGETHER: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// One tool of a feature.
pub(super) struct Step {
    tool: BuiltBody,
    /// Pattern instance it belongs to (0 outside patterns).
    pub(super) instance: u32,
    /// Position among the tools of its instance.
    profile: usize,
}

/// The tools of one instance, in order.
pub(super) fn steps(instance: u32, tools: Vec<BuiltBody>) -> impl Iterator<Item = Step> {
    (tools.into_iter().enumerate()).map(move |(profile, tool)| Step {
        tool,
        instance,
        profile,
    })
}

/// Marks tools that are copies of the target at equal steps.
#[derive(Clone, Copy)]
pub(super) struct Chain;

/// Copies of a chain applied one by one before the rest: one that meets the
/// body alone, one that meets a copy, and one that meets a copy which met a
/// copy.
const CHAIN_START: usize = 3;

/// Combine the tools into `target` in order. Every step but the last must
/// leave exactly one body. The tools and all intermediate bodies are
/// deleted; `target` stays.
pub(super) fn apply(
    ctx: &mut Context<'_>,
    op: BooleanOp,
    target: BuiltBody,
    steps: Vec<Step>,
    chain: Option<Chain>,
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    let runs = runs(ctx, op, &target, &steps, chain)?;
    let mut state = Progress {
        original: target.body.clone(),
        current: vec![target],
        last: 0,
        families: BTreeSet::new(),
    };
    let mut settled = true;
    let mut rest = steps.as_slice();
    for length in runs {
        let Some((run, after)) = rest.split_at_checked(length) else {
            break;
        };
        rest = after;
        // Parts of the run still to be applied, the next one last. A part
        // that has to go one by one as a whole is tried by halves, which
        // leaves the tools at fault alone after a few tries.
        let mut parts = vec![run];
        let mut tries = most_tries(run.len());
        while let Some(part) = parts.pop() {
            if part.len() > 1 && settled && tries > 0 {
                if !state.together(ctx, op, part, chain)? {
                    tries -= 1;
                    let (first, second) = part.split_at(part.len() / 2);
                    parts.extend([second, first]);
                }
                continue;
            }
            for step in part {
                let splits = state.one(ctx, op, step)?;
                settled &= chain.is_none() || !splits;
            }
        }
    }
    // Pieces are named by the finished body, not by those on the way.
    if steps.len() > 1 && !state.families.is_empty() {
        let part = ctx.session.part(ctx.part.clone()).map_err(kernel("part"))?;
        for built in &mut state.current {
            let mut entries = built.names.entries().to_vec();
            name_families(&part, &mut entries, &state.families)?;
            built.names = FaceNames::new(entries);
        }
    }
    Ok(state.current)
}

/// How many parts of a run of `tools` may be refused before the rest of it
/// goes one by one: enough to single out two tools, few beside the run.
fn most_tries(tools: usize) -> u32 {
    2 * tools.checked_ilog2().unwrap_or(0)
}

struct Progress {
    original: BodyId,
    current: Vec<BuiltBody>,
    /// Instance of the last tool applied.
    last: u32,
    /// Faces whose pieces were named on the way.
    families: BTreeSet<FaceName>,
}

impl Progress {
    /// The one body the next step works on.
    fn body(&self, step: &Step) -> Result<&BuiltBody, FeatureFailure> {
        let count = self.current.len();
        match self.current.as_slice() {
            [body] => Ok(body),
            _ if step.profile > 0 => Err(FeatureFailure::ProfileBodyCount {
                profile: step.profile,
                count,
            }),
            _ => Err(FeatureFailure::PatternBodyCount {
                instance: self.last,
                count,
            }),
        }
    }

    /// Bodies to delete once `tools` are combined into `body`.
    fn consumed<'a>(&self, body: &'a BuiltBody, tools: &'a [Step]) -> Vec<&'a BodyId> {
        let own = (body.body != self.original).then_some(&body.body);
        tools
            .iter()
            .map(|step| &step.tool.body)
            .chain(own)
            .collect()
    }

    /// Apply one tool; says whether a face was split.
    fn one(
        &mut self,
        ctx: &mut Context<'_>,
        op: BooleanOp,
        step: &Step,
    ) -> Result<bool, FeatureFailure> {
        let body = self.body(step)?;
        let consumed = self.consumed(body, std::slice::from_ref(step));
        let (next, families) = combine_step(ctx, op, body, &step.tool, step.instance, &consumed)?;
        let known = known_names([body, &step.tool]);
        let splits = next.iter().any(|built| !all_known(built, &known));
        self.current = next;
        self.families.extend(families);
        self.last = step.instance;
        Ok(splits)
    }

    /// Apply a run in one Boolean, if its result is that of the sequence.
    fn together(
        &mut self,
        ctx: &mut Context<'_>,
        op: BooleanOp,
        run: &[Step],
        chain: Option<Chain>,
    ) -> Result<bool, FeatureFailure> {
        let [body] = self.current.as_slice() else {
            return Ok(false);
        };
        let tools = run.iter().map(|step| step.tool.body.clone()).collect();
        let request = match op {
            BooleanOp::Unite => BooleanToolsRequest::unite(body.body.clone(), tools),
            BooleanOp::Subtract => BooleanToolsRequest::subtract(body.body.clone(), tools),
            BooleanOp::Intersect => return Ok(false),
        };
        let mut edit = ctx
            .session
            .edit_part(ctx.part.clone())
            .map_err(kernel("edit_part"))?;
        let outcome = edit
            .boolean_tools(request)
            .map_err(kernel("boolean_tools"))?
            .into_result()
            .map_err(kernel("boolean_tools"))?;
        // The sequence says which tool a refusal is about, and why.
        let BooleanToolsOutcome::Success(BooleanResult::Created(created)) = outcome else {
            return Ok(false);
        };
        let rule = ctx.document.piece_names();
        let accepted = if let [result] = created.bodies() {
            let part = edit.as_part();
            let operands: Vec<_> = std::iter::once(&body.names)
                .chain(run.iter().map(|step| &step.tool.names))
                .collect();
            let named = propagate(&part, rule, result, created.journal(), &operands, None)?;
            let merged = named.merged;
            let built = BuiltBody {
                body: result.clone(),
                names: named.names,
            };
            let known = known_names(std::iter::once(body).chain(run.iter().map(|s| &s.tool)));
            // Named by source, pieces have the names of the sequence.
            let same_names = if chain.is_none() && rule == PieceNames::BySource {
                built.names.unnamed_count() == 0
            } else {
                all_known(&built, &known) && (chain.is_some() || merged == 0)
            };
            (same_names && !has_rings_alike(&part, result)?).then_some((built, named.families))
        } else {
            None
        };
        let Some((built, families)) = accepted else {
            let made: Vec<&BodyId> = created.bodies().iter().collect();
            delete_bodies(ctx.session, &ctx.part, &made)?;
            return Ok(false);
        };
        let consumed = self.consumed(body, run);
        delete_bodies(ctx.session, &ctx.part, &consumed)?;
        self.current = vec![built];
        self.families.extend(families);
        self.last = run.last().map_or(self.last, |step| step.instance);
        #[cfg(test)]
        TOGETHER.with(|count| count.set(count.get() + run.len()));
        Ok(true)
    }
}

/// Lengths of the runs `steps` are applied in, in order.
fn runs(
    ctx: &mut Context<'_>,
    op: BooleanOp,
    target: &BuiltBody,
    steps: &[Step],
    chain: Option<Chain>,
) -> Result<Vec<usize>, FeatureFailure> {
    let start = chain.map_or(0, |Chain| CHAIN_START);
    let alone = ctx.one_by_one
        || ctx.strategy != CombineStrategy::General
        || op == BooleanOp::Intersect
        || steps.len() < start + 2;
    if alone {
        return Ok(vec![1; steps.len()]);
    }
    let part = ctx.session.part(ctx.part.clone()).map_err(kernel("part"))?;
    let extents = std::iter::once(target)
        .chain(steps.iter().map(|step| &step.tool))
        .map(|built| Extents::of(&part, &built.body))
        .collect::<Result<Vec<_>, _>>()?;
    let mut out: Vec<usize> = vec![1; start];
    let mut first = start;
    for at in start..steps.len() {
        // `extents[i + 1]` is tool `i`; `extents[0]` the target.
        let joins = at > first
            && extents.get(at + 1).is_some_and(|tool| {
                let others = match chain {
                    // Everything but the copy before.
                    Some(Chain) => extents.get(..at),
                    None => extents.get(first + 1..=at),
                };
                others.is_some_and(|others| others.iter().all(|other| tool.clear_of(other)))
            });
        match out.last_mut() {
            Some(length) if joins => *length += 1,
            _ => {
                out.push(1);
                first = at;
            }
        }
    }
    Ok(out)
}

fn known_names<'a>(operands: impl IntoIterator<Item = &'a BuiltBody>) -> HashSet<&'a FaceName> {
    (operands.into_iter())
        .flat_map(|built| built.names.entries())
        .filter_map(|(_, name)| name.as_ref())
        .collect()
}

/// Whether every face carries a name an operand had: none is unnamed, and
/// none is a piece of a face that was split.
fn all_known(built: &BuiltBody, known: &HashSet<&FaceName>) -> bool {
    (built.names.entries().iter())
        .all(|(_, name)| name.as_ref().is_some_and(|name| known.contains(name)))
}

/// Whether several edges without vertices lie between the same faces. Their
/// names count them in body order, which is the engine's.
fn has_rings_alike(part: &Part<'_>, body: &BodyId) -> Result<bool, GeomError> {
    let mut seen: HashMap<Vec<FaceId>, EdgeId> = HashMap::new();
    for edge in part.body(body.clone())?.edges()? {
        let view = part.edge(edge.clone())?;
        if view.vertices().iter().any(Option::is_some) {
            continue;
        }
        let faces = view
            .fins()
            .map(|fin| Ok(part.loop_(part.fin(fin)?.loop_())?.face()))
            .collect::<Result<Vec<_>, kernel::Error>>()?;
        let reversed = faces.iter().rev().cloned().collect::<Vec<_>>();
        if seen.contains_key(&reversed) || seen.insert(faces, edge).is_some() {
            return Ok(true);
        }
    }
    Ok(false)
}
