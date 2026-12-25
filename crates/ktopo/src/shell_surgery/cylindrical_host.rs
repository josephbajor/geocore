//! Discovery-only adapter for convex planar hosts with circular product sweeps.
//!
//! This module inspects live geometry and topology and proposes one role
//! assignment: the only one the parent theorem can accept. It does not call
//! proof predicates and cannot construct a shell verdict; the parent theorem
//! independently re-verifies every proposed field.

use super::*;
use crate::entity::FinId;

pub(super) fn discover(store: &Store, shell_id: ShellId) -> Result<Vec<ShellSurgeryEvidence>> {
    let shell = store.get(shell_id)?;
    if !shell.edges.is_empty() || shell.vertex.is_some() {
        return Ok(Vec::new());
    }
    let mut planar = Vec::new();
    let mut cylinders = Vec::new();
    for &face_id in &shell.faces {
        let face = store.get(face_id)?;
        if face.shell != shell_id {
            return Ok(Vec::new());
        }
        match store.get(face.surface)? {
            SurfaceGeom::Plane(_) => planar.push(face_id),
            SurfaceGeom::Cylinder(cylinder) => cylinders.push((face_id, *cylinder)),
            _ => return Ok(Vec::new()),
        }
    }
    if cylinders.is_empty() {
        return Ok(Vec::new());
    }

    let mut facets = Vec::new();
    for face_id in planar {
        let face = store.get(face_id)?;
        let mut outer_candidates = Vec::new();
        for &loop_id in &face.loops {
            let loop_ = store.get(loop_id)?;
            if loop_.fins.len() < 3 {
                continue;
            }
            let mut vertices = Vec::with_capacity(loop_.fins.len());
            let mut complete = true;
            for &fin in &loop_.fins {
                match store.fin_tail(fin)? {
                    Some(vertex) => vertices.push(vertex),
                    None => {
                        complete = false;
                        break;
                    }
                }
            }
            if complete {
                outer_candidates.push((loop_id, vertices));
            }
        }
        if let [(outer_loop, vertices)] = outer_candidates.as_slice() {
            facets.push(PlanarFacetEvidence {
                face: face_id,
                outer_loop: *outer_loop,
                vertices: vertices.clone(),
            });
        }
    }
    if facets.len() < 4 {
        return Ok(Vec::new());
    }
    let base = PlanarBaseEvidence { facets };

    let mut features = Vec::with_capacity(cylinders.len());
    for (side_face, cylinder) in cylinders {
        let face = store.get(side_face)?;
        let [first_loop, second_loop] = face.loops.as_slice() else {
            return Ok(Vec::new());
        };
        let Some(first) = discover_attachment(store, &base, *first_loop)? else {
            return Ok(Vec::new());
        };
        let Some(second) = discover_attachment(store, &base, *second_loop)? else {
            return Ok(Vec::new());
        };
        let profiles = [first, second];
        let translation = second.profile.frame().origin() - first.profile.frame().origin();
        let interval = profiles.map(|profile| {
            (profile.profile.frame().origin() - cylinder.frame().origin()).dot(cylinder.frame().z())
        });
        let supports = base
            .facets
            .iter()
            .map(|facet| {
                let side = profiles
                    .iter()
                    .enumerate()
                    .find_map(|(index, endpoint)| {
                        (endpoint.role == EndpointRole::Port && endpoint.planar_face == facet.face)
                            .then_some(SupportSide::IncidentAt(index))
                    })
                    .unwrap_or(SupportSide::StrictInterior);
                SupportReference {
                    face: facet.face,
                    side,
                }
            })
            .collect();
        features.push(ProductSweepEvidence {
            side_face,
            cylinder,
            profiles,
            translation,
            interval,
            supports,
            role: proposed_role(store, &profiles),
        });
    }

    let mut relations = Vec::new();
    let sweeps = features
        .iter()
        .map(|feature| {
            let centers = feature
                .profiles
                .map(|profile| profile.profile.frame().origin());
            (feature.cylinder, centers)
        })
        .collect::<Vec<_>>();
    for (first, second) in near_sweeps::pairs_to_separate(&sweeps) {
        let direction = features[first].cylinder.frame().z();
        let origin = features[first].profiles[0].profile.frame().origin();
        let range = |feature: &ProductSweepEvidence| {
            let values = feature
                .profiles
                .map(|profile| (profile.profile.frame().origin() - origin).dot(direction));
            [values[0].min(values[1]), values[0].max(values[1])]
        };
        let mut evidence = StrictSeparationEvidence {
            first,
            second,
            direction,
            origin,
            first_range: range(&features[first]),
            second_range: range(&features[second]),
        };
        if !(evidence.first_range[1] < evidence.second_range[0]
            || evidence.second_range[1] < evidence.first_range[0])
        {
            let direction = features[second].profiles[0].profile.frame().origin() - origin;
            let projected = |feature: &ProductSweepEvidence| {
                projected_sweep_range(
                    feature.cylinder,
                    feature
                        .profiles
                        .map(|profile| profile.profile.frame().origin()),
                    direction,
                    origin,
                )
            };
            if let (Some(first_range), Some(second_range)) =
                (projected(&features[first]), projected(&features[second]))
            {
                evidence = StrictSeparationEvidence {
                    first,
                    second,
                    direction,
                    origin,
                    first_range,
                    second_range,
                };
            }
        }
        relations.push(PairwiseRelationEvidence::Strict(evidence));
    }

    Ok(vec![ShellSurgeryEvidence {
        shell: shell_id,
        base,
        features,
        relations,
    }])
}

/// The one role the parent theorem can accept for a feature with these
/// endpoints.
///
/// The theorem derives each role itself and rejects any other, so listing
/// every assignment (three to the power of the feature count) only repeats
/// rejections. Two ports make a through sweep. One port and one cap make a
/// boss when the cap's centre is on the outward side of the port's plane and
/// a pocket when it is on the inward side; the theorem decides that side
/// with a certified sign and a resolution band and accepts neither role
/// inside the band, so the rounded sign proposes the accepted role whenever
/// there is one. Every other endpoint pair has no accepted role and keeps
/// `Through` for the theorem to reject.
fn proposed_role(store: &Store, profiles: &[AttachmentLoopEvidence; 2]) -> FeatureRole {
    let (port, cap) = match profiles.map(|profile| profile.role) {
        [EndpointRole::Port, EndpointRole::Cap] => (&profiles[0], &profiles[1]),
        [EndpointRole::Cap, EndpointRole::Port] => (&profiles[1], &profiles[0]),
        _ => return FeatureRole::Through,
    };
    let Ok(face) = store.get(port.planar_face) else {
        return FeatureRole::Through;
    };
    let Ok(SurfaceGeom::Plane(plane)) = store.get(face.surface) else {
        return FeatureRole::Through;
    };
    let outward = plane.frame().z() * sense_factor(face.sense);
    if outward.dot(cap.profile.frame().origin() - plane.frame().origin()) > 0.0 {
        FeatureRole::Boss
    } else {
        FeatureRole::Pocket
    }
}

fn discover_attachment(
    store: &Store,
    base: &PlanarBaseEvidence,
    side_loop: LoopId,
) -> Result<Option<AttachmentLoopEvidence>> {
    let loop_ = store.get(side_loop)?;
    let [side_fin] = loop_.fins.as_slice() else {
        return Ok(None);
    };
    let fin = store.get(*side_fin)?;
    let edge = store.get(fin.edge)?;
    let [first, second] = edge.fins.as_slice() else {
        return Ok(None);
    };
    let peer: FinId = if first == side_fin {
        *second
    } else if second == side_fin {
        *first
    } else {
        return Ok(None);
    };
    let peer_fin = store.get(peer)?;
    let planar_loop = peer_fin.parent;
    let planar_face = store.get(planar_loop)?.face;
    let Some(curve) = edge.curve else {
        return Ok(None);
    };
    let CurveGeom::Circle(circle) = store.get(curve)? else {
        return Ok(None);
    };
    let role = if base.facets.iter().any(|facet| facet.face == planar_face) {
        EndpointRole::Port
    } else {
        EndpointRole::Cap
    };
    Ok(Some(AttachmentLoopEvidence {
        side_loop,
        planar_face,
        planar_loop,
        edge: fin.edge,
        profile: *circle,
        role,
    }))
}
