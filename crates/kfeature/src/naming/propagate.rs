//! Name propagation through facade operations that journal face lineage.
//!
//! Observed facade journals (probe in this crate's tests):
//!
//! - `create_block`, `create_cylinder`, `extrude_profile`: creations only, no
//!   lineage; names come from [`super::classify`].
//! - `copy_body_rigid`: one exact `DerivedFrom` per copied entity (faces,
//!   edges, vertices, geometry).
//! - `boolean_bodies`: one `DerivedFrom { derived: Face, source: Face }` per
//!   result face (source in either operand); no edge or vertex lineage.
//!
//! `Split`, `Merge`, and `Replaced` face events are honored as well. When a
//! result face has no face lineage at all, a documented geometric fallback
//! matches it to the operand faces whose supporting surface coincides with
//! its own (same plane up to orientation; same axis line and radius for
//! cylinders; same axis, widening direction, and meridian line for cones;
//! same center and radii for spheres and tori); a unique match supplies the name, otherwise the face stays
//! unnamed and resolving it reports a dangling name.

use std::collections::{BTreeSet, HashMap};

use kernel::{BodyId, ChangeJournal, FaceId, JournalEntity, LineageView, Part, Point3, Vec3};

use super::pieces::{collisions, name_families};
use super::{FaceName, FaceNames, NameStep, PieceNames};
use crate::geom::{GeomError, Support, face_sort_key, face_support, lexicographic, tolerance};

/// Outcome of naming one result body.
#[derive(Debug, Clone)]
pub struct Propagation {
    /// Names of the result body's faces.
    pub names: FaceNames,
    /// Faces named from journal lineage.
    pub from_lineage: usize,
    /// Faces named by the geometric fallback.
    pub from_geometry: usize,
    /// Faces that several operand faces went into.
    pub merged: usize,
    /// Faces of the operands whose pieces were named anew
    /// ([`PieceNames::BySource`]).
    pub(crate) families: BTreeSet<FaceName>,
}

pub(crate) struct Edge {
    pub(crate) result: FaceId,
    pub(crate) source: FaceId,
    pub(crate) split_index: Option<u32>,
}

pub(crate) fn face_lineage(journal: &ChangeJournal) -> Vec<Edge> {
    let mut out = Vec::new();
    for event in journal.lineage() {
        match event {
            LineageView::DerivedFrom {
                derived: JournalEntity::Face(result),
                source: JournalEntity::Face(source),
            }
            | LineageView::Replaced {
                old: JournalEntity::Face(source),
                new: JournalEntity::Face(result),
            } => out.push(Edge {
                result,
                source,
                split_index: None,
            }),
            LineageView::Split {
                source: JournalEntity::Face(source),
                pieces,
            } => {
                for (index, piece) in pieces.enumerate() {
                    if let JournalEntity::Face(result) = piece {
                        out.push(Edge {
                            result,
                            source: source.clone(),
                            split_index: u32::try_from(index).ok(),
                        });
                    }
                }
            }
            LineageView::Merge {
                sources,
                result: JournalEntity::Face(result),
            } => {
                for source in sources {
                    if let JournalEntity::Face(source) = source {
                        out.push(Edge {
                            result: result.clone(),
                            source,
                            split_index: None,
                        });
                    }
                }
            }
            _ => {}
        }
    }
    out
}

fn lookup<'a>(operands: &[&'a FaceNames], face: &FaceId) -> Option<&'a FaceName> {
    operands.iter().find_map(|names| names.name_of(face))
}

pub(crate) fn same_support(a: Support, b: Support, tol: f64) -> bool {
    let same_point = |p: Point3, q: Point3| (p - q).norm() <= tol;
    // Same axis line (either direction).
    let same_axis = |pa: Point3, aa: Vec3, pb: Point3, ab: Vec3| {
        let offset = pb - pa;
        let off_axis = offset - aa * offset.dot(aa);
        aa.dot(ab).abs() > 1.0 - tol && off_axis.norm() <= tol
    };
    match (a, b) {
        (
            Support::Plane {
                point: pa,
                normal: na,
            },
            Support::Plane {
                point: pb,
                normal: nb,
            },
        ) => na.dot(nb).abs() > 1.0 - tol && (pb - pa).dot(na).abs() <= tol,
        (
            Support::Cylinder {
                axis_point: pa,
                axis: aa,
                radius: ra,
            },
            Support::Cylinder {
                axis_point: pb,
                axis: ab,
                radius: rb,
            },
        ) => same_axis(pa, aa, pb, ab) && (ra - rb).abs() <= tol,
        (
            Support::Cone {
                axis_point: pa,
                axis: aa,
                radius: ra,
                half_angle: ha,
            },
            Support::Cone {
                axis_point: pb,
                axis: ab,
                radius: rb,
                half_angle: hb,
            },
        ) => {
            // Same widening direction and half-angle, and `b`'s reference
            // circle on `a`'s cone.
            let (sin, cos) = kcore::math::sincos(ha);
            let along = (pb - pa).dot(aa);
            same_axis(pa, aa, pb, ab)
                && aa.dot(ab) > 0.0
                && (ha - hb).abs() <= tol
                && (ra + along * sin / cos - rb).abs() <= tol
        }
        (
            Support::Sphere {
                center: ca,
                radius: ra,
            },
            Support::Sphere {
                center: cb,
                radius: rb,
            },
        ) => same_point(ca, cb) && (ra - rb).abs() <= tol,
        (
            Support::Torus {
                center: ca,
                axis: aa,
                major_radius: ma,
                minor_radius: na,
            },
            Support::Torus {
                center: cb,
                axis: ab,
                major_radius: mb,
                minor_radius: nb,
            },
        ) => {
            same_point(ca, cb)
                && aa.dot(ab).abs() > 1.0 - tol
                && (ma - mb).abs() <= tol
                && (na - nb).abs() <= tol
        }
        _ => false,
    }
}

pub(crate) fn geometric_match(
    part: &Part<'_>,
    face: &FaceId,
    operands: &[&FaceNames],
) -> Result<Option<FaceName>, GeomError> {
    let Ok(target) = face_support(part, face) else {
        return Ok(None);
    };
    let tol = tolerance(target.scale());
    let mut found: Option<FaceName> = None;
    for names in operands {
        for (source, name) in names.entries() {
            let Some(name) = name else { continue };
            let Ok(support) = face_support(part, source) else {
                continue;
            };
            if same_support(target, support, tol) {
                match &found {
                    Some(existing) if existing != name => return Ok(None),
                    _ => found = Some(name.clone()),
                }
            }
        }
    }
    Ok(found)
}

/// Name the faces of `body`, produced by an operation whose journal is
/// `journal`, from the names of its operand bodies. `step` is appended to
/// every inherited name (used by copies that keep their original).
pub fn propagate(
    part: &Part<'_>,
    rule: PieceNames,
    body: &BodyId,
    journal: &ChangeJournal,
    operands: &[&FaceNames],
    step: Option<NameStep>,
) -> Result<Propagation, GeomError> {
    let lineage = face_lineage(journal);
    // Lookup only.
    let mut by_result: HashMap<&FaceId, Vec<&Edge>> = HashMap::new();
    for edge in &lineage {
        by_result.entry(&edge.result).or_default().push(edge);
    }
    let faces: Vec<FaceId> = part.body(body.clone())?.faces()?.collect();
    let mut base: Vec<(FaceId, Option<FaceName>, Option<u32>)> = Vec::with_capacity(faces.len());
    let (mut from_lineage, mut from_geometry, mut merged) = (0, 0, 0);
    let mut joined = BTreeSet::new();
    for face in faces {
        let edges = by_result.get(&face).map_or(&[][..], Vec::as_slice);
        merged += usize::from(
            edges
                .iter()
                .any(|e| Some(&e.source) != edges.first().map(|f| &f.source)),
        );
        let mut names: Vec<&FaceName> = edges
            .iter()
            .filter_map(|e| lookup(operands, &e.source))
            .collect();
        names.sort();
        names.dedup();
        // Sorted, the pieces of one face are next to each other.
        let pairs = names.windows(2).filter_map(|pair| match pair {
            [a, b] => Some((a.whole(), b)),
            _ => None,
        });
        joined.extend(pairs.filter_map(|(face, b)| b.is_piece_of(&face).then_some(face)));
        let split_index = edges.iter().find_map(|e| e.split_index);
        let name = if let Some(first) = names.first() {
            from_lineage += 1;
            Some((*first).clone())
        } else if edges.is_empty() {
            let matched = geometric_match(part, &face, operands)?;
            from_geometry += usize::from(matched.is_some());
            matched
        } else {
            None
        };
        base.push((face, name, split_index));
    }
    let (names, families) = discriminate(part, rule, base, joined, step)?;
    Ok(Propagation {
        names,
        from_lineage,
        from_geometry,
        merged,
        families,
    })
}

/// Tell the faces apart that got one name, by the document's rule, and
/// append `step` to every name. Under [`PieceNames::BySource`] that names
/// anew the families that have such faces and those in `joined`; they are
/// returned.
pub(crate) fn discriminate(
    part: &Part<'_>,
    rule: PieceNames,
    base: Vec<(FaceId, Option<FaceName>, Option<u32>)>,
    joined: BTreeSet<FaceName>,
    step: Option<NameStep>,
) -> Result<(FaceNames, BTreeSet<FaceName>), GeomError> {
    if rule == PieceNames::ByPosition {
        return Ok((by_position(part, base, step)?, BTreeSet::new()));
    }
    let mut entries: Vec<_> = (base.into_iter())
        .map(|(face, name, _)| (face, name))
        .collect();
    let mut families = collisions(&entries);
    families.extend(joined);
    name_families(part, &mut entries, &families)?;
    if let Some(step) = step {
        for name in entries.iter_mut().filter_map(|(_, name)| name.as_mut()) {
            name.path.push(step.clone());
        }
    }
    Ok((FaceNames::new(entries), families))
}

/// Append [`NameStep::Split`] to names carried by several faces: the
/// journal's split order when every piece has one, else the faces'
/// geometric sort key order.
fn by_position(
    part: &Part<'_>,
    base: Vec<(FaceId, Option<FaceName>, Option<u32>)>,
    step: Option<NameStep>,
) -> Result<FaceNames, GeomError> {
    let mut assigned: Vec<Option<FaceName>> = vec![None; base.len()];
    // Lookup only: carriers of each name, in face order.
    let mut groups: HashMap<&FaceName, Vec<usize>> = HashMap::new();
    for (index, (_, name, _)) in base.iter().enumerate() {
        if let Some(name) = name {
            groups.entry(name).or_default().push(index);
        }
    }
    for (index, (_, name, _)) in base.iter().enumerate() {
        let Some(name) = name else { continue };
        // Each group is dealt with at its first face.
        let group = groups.get(name).map_or(&[][..], Vec::as_slice);
        if group.first() != Some(&index) {
            continue;
        }
        let named = |name: FaceName| match &step {
            Some(step) => name.with_step(step.clone()),
            None => name,
        };
        if group.len() == 1 {
            if let Some(slot) = assigned.get_mut(index) {
                *slot = Some(named(name.clone()));
            }
            continue;
        }
        let journal_order = (group.iter()).all(|&i| matches!(base.get(i), Some((_, _, Some(_)))));
        let mut keyed = Vec::with_capacity(group.len());
        for &i in group {
            let Some((face, _, split)) = base.get(i) else {
                continue;
            };
            let place = if journal_order {
                [0.0; 3]
            } else {
                face_sort_key(part, face)?
            };
            keyed.push((i, *split, place));
        }
        if journal_order {
            keyed.sort_by_key(|(_, split, _)| *split);
        } else {
            keyed.sort_by(|a, b| lexicographic(&a.2, &b.2));
        }
        for (ordinal, (i, _, _)) in keyed.into_iter().enumerate() {
            let piece = u32::try_from(ordinal).unwrap_or(u32::MAX);
            if let Some(slot) = assigned.get_mut(i) {
                *slot = Some(named(name.with_step(NameStep::Split(piece))));
            }
        }
    }
    let faces = base.into_iter().map(|(face, _, _)| face);
    Ok(FaceNames::new(faces.zip(assigned).collect()))
}
