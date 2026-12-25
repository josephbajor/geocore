//! Comparing two regenerated models by what they are called and where it is.
//!
//! Two ways of building one part agree on more than its volume: every
//! status, and for every final body the same names on the same geometry.
//! They need not agree on the order in which a body lists its faces, which
//! is the engine's, nor on the last bits of a coordinate.

use std::collections::BTreeMap;
use std::fmt::Display;

use kernel::Part;

use crate::failure::FeatureFailure;
use crate::feature::BodyRef;
use crate::geom::{face_point, face_support, lexicographic, tolerance};
use crate::naming::propagate::same_support;
use crate::regen::{FeatureStatus, QueryError, RegenResult};

/// Relative difference allowed between measures.
const MEASURE: f64 = 1e-10;

impl RegenResult {
    /// The first difference between two models of the same document, or
    /// `None` when they have
    ///
    /// - the same statuses, a failure being compared by its kind and by the
    ///   instance and reason it gives, and the same final bodies;
    /// - on every final body the same face, edge and vertex names, each on
    ///   the same surface or at the same vertices;
    /// - the same volume, surface area and centroid;
    /// - STEP files with as many faces and edges on carriers of every type,
    ///   as many loops and shells, and the same vertex points. How many
    ///   faces share the record of one plane, and which point of a carrier is
    ///   its origin, are the engine's choice and may differ.
    ///
    /// Lengths are compared to a billionth of the coordinates and measures
    /// to `1e-10` of themselves.
    pub fn difference(&self, other: &RegenResult) -> Option<String> {
        let ours = self.records().iter().map(|r| (r.id, outcome(&r.status)));
        let theirs = other.records().iter().map(|r| (r.id, outcome(&r.status)));
        if let Some((a, b)) = ours.zip(theirs).find(|(a, b)| a != b) {
            return Some(format!("{a:?} against {b:?}"));
        }
        if self.records().len() != other.records().len() {
            return Some("different histories".to_owned());
        }
        if self.final_bodies() != other.final_bodies() {
            let (a, b) = (self.final_bodies(), other.final_bodies());
            return Some(format!("final bodies {a:?} against {b:?}"));
        }
        let bodies = self.final_bodies().iter();
        let mut found = bodies.map(|&body| match body_difference(self, other, body) {
            Ok(found) => found,
            Err(error) => Some(format!("{body:?}: {error}")),
        });
        found.find_map(|found| found).or_else(|| {
            match (self.export_final_step(), other.export_final_step()) {
                (Ok(ours), Ok(theirs)) => step_difference(&ours, &theirs),
                (ours, theirs) => (ours.is_ok() != theirs.is_ok())
                    .then(|| "only one of the models exports as STEP".to_owned()),
            }
        })
    }
}

/// A status without the parts that hold entity handles or coordinates.
fn outcome(status: &FeatureStatus) -> String {
    match status {
        FeatureStatus::Failed(FeatureFailure::GeneralBooleanRefused {
            op,
            instance,
            reason,
            ..
        }) => format!("{op:?} refused at instance {instance}: {reason:?}"),
        FeatureStatus::Failed(FeatureFailure::BooleanRefused { op, instance, .. }) => {
            format!("{op:?} refused at instance {instance}")
        }
        FeatureStatus::Failed(failure) => {
            let text = format!("{failure:?}");
            let end = text.find(", at:").or_else(|| text.find("refusal:"));
            text.get(..end.unwrap_or(text.len()))
                .unwrap_or_default()
                .to_owned()
        }
        other => format!("{other:?}"),
    }
}

fn body_difference(
    a: &RegenResult,
    b: &RegenResult,
    body: BodyRef,
) -> Result<Option<String>, QueryError> {
    let parts = (
        a.session().part(a.part_id())?,
        b.session().part(b.part_id())?,
    );
    let faces = (named_faces(a, body)?, named_faces(b, body)?);
    if faces.0.len() != faces.1.len() {
        let counts = (faces.0.len(), faces.1.len());
        return Ok(Some(format!("{body:?}: {counts:?} faces")));
    }
    for ((name_a, face_a), (name_b, face_b)) in faces.0.into_iter().zip(faces.1) {
        if name_a != name_b {
            return Ok(Some(format!("{body:?}: {name_a} against {name_b}")));
        }
        let supports = (
            face_support(&parts.0, &face_a),
            face_support(&parts.1, &face_b),
        );
        let same = match supports {
            (Ok(a), Ok(b)) => same_support(a, b, tolerance(a.scale())),
            // A spline surface: the same middle.
            (Err(_), Err(_)) => {
                let (a, b) = (
                    face_point(&parts.0, &face_a)?,
                    face_point(&parts.1, &face_b)?,
                );
                (a - b).norm() <= tolerance(a.norm())
            }
            _ => false,
        };
        if !same {
            return Ok(Some(format!("{body:?}: {name_a} on another surface")));
        }
    }
    let edges = |model: &RegenResult, part: &Part<'_>| {
        let mut out = Vec::new();
        for (edge, name) in model.edge_names(body)? {
            let mut ends = Vec::new();
            for vertex in part.edge(edge)?.vertices().into_iter().flatten() {
                ends.push(part.vertex(vertex)?.position()?.to_array());
            }
            ends.sort_by(lexicographic);
            out.push((label(name.as_ref()), ends));
        }
        Ok::<_, QueryError>(out)
    };
    let vertices = |model: &RegenResult, part: &Part<'_>| {
        (model.vertex_names(body)?.into_iter())
            .map(|(vertex, name)| {
                let at = part.vertex(vertex)?.position()?.to_array();
                Ok((label(name.as_ref()), vec![at]))
            })
            .collect::<Result<Vec<_>, QueryError>>()
    };
    let found = placed_difference(edges(a, &parts.0)?, edges(b, &parts.1)?)
        .or(placed_difference(
            vertices(a, &parts.0)?,
            vertices(b, &parts.1)?,
        ))
        .map(|found| format!("{body:?}: {found}"));
    if found.is_some() {
        return Ok(found);
    }
    let (ours, theirs) = match (a.measure(body), b.measure(body)) {
        (Ok(ours), Ok(theirs)) => (ours, theirs),
        (Err(QueryError::MeasureRefused(_)), Err(QueryError::MeasureRefused(_))) => {
            return Ok(None);
        }
        (Err(error), _) | (_, Err(error)) => return Err(error),
    };
    let close = |x: f64, y: f64| (x - y).abs() <= MEASURE * x.abs().max(y.abs());
    let centers = match (ours.centroid, theirs.centroid) {
        (Some(p), Some(q)) => (p - q).norm() <= tolerance(p.norm()),
        (p, q) => p.is_some() == q.is_some(),
    };
    let same = close(ours.volume, theirs.volume)
        && close(ours.surface_area, theirs.surface_area)
        && centers;
    Ok((!same).then(|| format!("{body:?}: {ours:?} against {theirs:?}")))
}

/// Number of entities by type and type of carrier.
type Census<'a> = BTreeMap<(&'a str, &'a str), usize>;

/// Topological entities of a STEP text by type and type of carrier, and its
/// vertex points.
fn step_contents(text: &str) -> (Census<'_>, Vec<[f64; 3]>) {
    let records: BTreeMap<&str, (&str, &str)> = (text.split(';'))
        .filter_map(|record| {
            let (id, entity) = record.trim().split_once('=')?;
            let (kind, values) = entity.split_once('(')?;
            Some((id.trim(), (kind.trim(), values)))
        })
        .collect();
    let mut types = BTreeMap::new();
    let mut vertices = Vec::new();
    for (kind, values) in records.values() {
        // The last entity a face, an edge or a vertex refers to is what it
        // lies on.
        let carrier = (values.split(|c: char| "(),".contains(c)))
            .map(str::trim)
            .rfind(|value| value.starts_with('#'))
            .and_then(|id| records.get(id));
        let carrier = match (*kind, carrier) {
            ("ADVANCED_FACE" | "EDGE_CURVE", Some((carrier, _))) => carrier,
            ("VERTEX_POINT", Some((_, point))) => {
                let numbers = point.split(|c: char| "(),".contains(c));
                let mut numbers = numbers.filter_map(|number| number.trim().parse().ok());
                let mut next = || numbers.next().unwrap_or(0.0);
                vertices.push([next(), next(), next()]);
                continue;
            }
            (
                "EDGE_LOOP"
                | "VERTEX_LOOP"
                | "CLOSED_SHELL"
                | "MANIFOLD_SOLID_BREP"
                | "BREP_WITH_VOIDS",
                _,
            ) => "",
            _ => continue,
        };
        *types.entry((*kind, carrier)).or_insert(0) += 1;
    }
    vertices.sort_by(lexicographic);
    (types, vertices)
}

/// Whether two STEP texts differ in the entities they are made of. The
/// order and the numbering of entities are those of the faces in the body.
fn step_difference(a: &str, b: &str) -> Option<String> {
    let ((types_a, points_a), (types_b, points_b)) = (step_contents(a), step_contents(b));
    if types_a != types_b {
        return Some(format!("STEP entities {types_a:?} against {types_b:?}"));
    }
    let size = points_a
        .iter()
        .flatten()
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    let near = tolerance(size);
    let mut used = vec![false; points_b.len()];
    let missing = points_a.iter().find(|p| {
        // Sorted by the first coordinate, to within its last bits.
        let from = points_b.partition_point(|q| q[0] < p[0] - near);
        let found = (from..points_b.len())
            .take_while(|&i| points_b[i][0] <= p[0] + near)
            .find(|&i| !used[i] && (0..3).all(|k| (points_b[i][k] - p[k]).abs() <= near));
        found.map(|i| used[i] = true).is_none()
    });
    missing.map(|point| format!("STEP vertex {point:?} has no counterpart"))
}

fn label(name: Option<&impl Display>) -> String {
    name.map_or("?".to_owned(), ToString::to_string)
}

/// Displayed names and faces, by name.
fn named_faces(
    model: &RegenResult,
    body: BodyRef,
) -> Result<Vec<(String, kernel::FaceId)>, QueryError> {
    let mut out: Vec<_> = (model.built(body)?.names.entries().iter())
        .map(|(face, name)| (label(name.as_ref()), face.clone()))
        .collect();
    out.sort_by(|a, b| a.0.cmp(&b.0));
    Ok(out)
}

type Placed = (String, Vec<[f64; 3]>);

/// The first of the named points that differs between two lists.
fn placed_difference(mut a: Vec<Placed>, mut b: Vec<Placed>) -> Option<String> {
    let first = |placed: &Placed| placed.1.first().copied().unwrap_or_default();
    let order =
        |a: &Placed, b: &Placed| (a.0.cmp(&b.0)).then_with(|| lexicographic(&first(a), &first(b)));
    a.sort_by(order);
    b.sort_by(order);
    if a.len() != b.len() {
        return Some(format!("{} edges or vertices against {}", a.len(), b.len()));
    }
    let near = |p: &[f64; 3], q: &[f64; 3]| {
        p.iter().zip(q).all(|(x, y)| {
            (x - y).abs() <= tolerance(p.iter().fold(0.0, |scale, x| x.abs().max(scale)))
        })
    };
    (a.into_iter().zip(b))
        .find(|(a, b)| {
            let same = a.1.len() == b.1.len() && a.1.iter().zip(&b.1).all(|(p, q)| near(p, q));
            a.0 != b.0 || !same
        })
        .map(|(a, b)| format!("{a:?} against {b:?}"))
}

#[cfg(test)]
mod tests {
    use super::step_difference;

    /// The comparison itself sees a moved vertex, a missing entity and two
    /// vertices in one place, but no change of order, numbering or of a
    /// point that is no vertex.
    #[test]
    fn step_texts_are_compared_by_their_entities() {
        let text = "DATA;\n#1=CARTESIAN_POINT('',(0.,1.,2.));\n\
                    #2=CARTESIAN_POINT('',(3.,0.,0.));\n#3=VERTEX_POINT('',#1);\n\
                    #4=VERTEX_POINT('',#2);\n#5=CARTESIAN_POINT('',(5.,5.,5.));\n\
                    #6=LINE('',#5,#5);\n#7=EDGE_CURVE('',#3,#4,#6,.T.);\nENDSEC;";
        let turned = "DATA;\n#7=CARTESIAN_POINT('',(3.,0.,0.));\n\
                      #8=VERTEX_POINT('',#9);\n#9=CARTESIAN_POINT('',(1.E-12,1.,2.));\n\
                      #6=CARTESIAN_POINT('',(6.,5.,5.));\n#5=VERTEX_POINT('',#7);\n\
                      #1=LINE('',#6,#6);\n#2=EDGE_CURVE('',#5,#8,#1,.T.);\nENDSEC;";
        assert_eq!(step_difference(text, turned), None);
        for (from, to) in [
            ("(3.,0.,0.)", "(3.,0.,1.E-3)"),
            ("(3.,0.,0.)", "(0.,1.,2.)"),
            ("#5=VERTEX_POINT", "#5=OTHER"),
            ("#1=LINE", "#1=CIRCLE"),
        ] {
            let changed = turned.replace(from, to);
            assert!(step_difference(text, &changed).is_some(), "{to}");
        }
    }
}
