//! Branch and contact publication for one certified finite-window topology.
//!
//! The certificates handled here are kilobytes each. Every step that builds
//! one runs in its own non-inlined function and hands it back boxed, so the
//! publishing frame that stays live under the proofs holds only pointers.

use super::*;
use kgraph::{
    PersistentSkewCylinderFiniteWindowFamilyCertificate,
    PersistentSkewCylinderFiniteWindowRootEventKind as FamilyEventKind,
};

#[allow(clippy::too_many_arguments)]
pub(super) fn publish_finite_window_topology(
    strict_positive: SkewCylinderStrictPositiveTwoSheetAdmissionCertificate,
    finite_topology: &SkewCylinderFiniteWindowTopologyCertificate,
    certified: &[Result<PairedSkewCylinderBranchResidualCertificate, IntersectionCertificateError>;
         2],
    cylinders: [Cylinder; 2],
    ranges: [[ParamRange; 2]; 2],
    reversed: bool,
    tolerance: f64,
    scope: &mut OperationScope<'_, '_>,
) -> GraphSurfaceIntersectionResult<CertifiedSkewCylinderIntersections> {
    let sheets = [SkewCylinderSheet::Lower, SkewCylinderSheet::Upper];
    let open_span_count = sheets
        .into_iter()
        .map(|sheet| match finite_topology.sheet(sheet) {
            SkewCylinderFiniteSheetTopology::Open(spans) => spans.len(),
            SkewCylinderFiniteSheetTopology::Outside | SkewCylinderFiniteSheetTopology::Whole => 0,
        })
        .sum::<usize>();
    let isolated_count = sheets
        .into_iter()
        .map(|sheet| {
            finite_topology
                .root_events(sheet)
                .iter()
                .filter(|event| event.kind() == SkewCylinderFiniteWindowRootEventKind::Isolated)
                .count()
        })
        .sum::<usize>();
    let through_contact_count = sheets
        .into_iter()
        .map(|sheet| {
            finite_topology
                .root_events(sheet)
                .iter()
                .filter(|event| event.kind() == SkewCylinderFiniteWindowRootEventKind::Contact)
                .count()
        })
        .sum::<usize>();
    if open_span_count > 0 {
        scope.ledger_mut().charge(
            SKEW_CYLINDER_OPEN_SPAN_WORK,
            SKEW_CYLINDER_OPEN_SPAN_EXACT_WORK_PER_BRANCH * open_span_count as u64,
        )?;
    }
    let whole_contact_recertification_count = sheets
        .into_iter()
        .zip(certified.iter())
        .filter(|(sheet, certificate)| {
            certificate.is_err()
                && matches!(
                    finite_topology.sheet(*sheet),
                    SkewCylinderFiniteSheetTopology::Whole
                )
                && finite_topology
                    .root_events(*sheet)
                    .iter()
                    .any(|event| event.kind() == SkewCylinderFiniteWindowRootEventKind::Contact)
        })
        .count();
    if whole_contact_recertification_count > 0 {
        scope.ledger_mut().charge(
            SKEW_CYLINDER_TWO_SHEET_WORK,
            SKEW_CYLINDER_THROUGH_CONTACT_EXACT_WORK_PER_BRANCH
                * whole_contact_recertification_count as u64,
        )?;
    }

    let mut branches = Vec::with_capacity(2 + open_span_count);
    let mut family_members = Vec::with_capacity(open_span_count);
    for (sheet, whole_certificate) in sheets.into_iter().zip(certified.iter()) {
        match finite_topology.sheet(sheet) {
            SkewCylinderFiniteSheetTopology::Outside => {}
            SkewCylinderFiniteSheetTopology::Whole => {
                let has_contact = finite_topology
                    .root_events(sheet)
                    .iter()
                    .any(|event| event.kind() == SkewCylinderFiniteWindowRootEventKind::Contact);
                let certificate = match whole_sheet_certificate(
                    whole_certificate,
                    has_contact,
                    cylinders,
                    ranges,
                    sheet,
                    reversed,
                    tolerance,
                ) {
                    Ok(certificate) => certificate,
                    Err(failure) => return Ok(single_branch_certificate_failure(&failure, scope)),
                };
                branches.push(CertifiedSkewCylinderBranch {
                    proof: CertifiedSkewCylinderBranchProof::TwoSheet(certificate),
                    endpoint_proofs: [None; 2],
                });
            }
            SkewCylinderFiniteSheetTopology::Open(spans) => {
                let has_contact = finite_topology
                    .root_events(sheet)
                    .iter()
                    .any(|event| event.kind() == SkewCylinderFiniteWindowRootEventKind::Contact);
                for span in spans.iter().copied() {
                    if span.sheet != sheet {
                        return Ok(CertifiedSkewCylinderIntersections {
                            raw: numeric_resolution(scope, SKEW_CYLINDER_AXIAL_CLIP_WORK),
                            strict_miss: None,
                            branches: None,
                            isolated_contacts: Vec::new(),
                            through_contacts: Vec::new(),
                            support_contacts: Vec::new(),
                            folded_support_curves: Vec::new(),
                            touching_support_curves: Vec::new(),
                        });
                    }
                    let open_span = match certify_open_span_pcurve_transport(
                        cylinders,
                        if has_contact {
                            contact_residual_ranges(ranges)
                        } else {
                            ranges
                        },
                        ranges[0][0],
                        span,
                        reversed,
                        tolerance,
                    ) {
                        Ok(certificate) => certificate,
                        Err(failure) => {
                            return Ok(open_span_certificate_failure(&failure, scope));
                        }
                    };
                    family_members.push(family_member_input(&open_span));
                    branches.push(CertifiedSkewCylinderBranch {
                        proof: CertifiedSkewCylinderBranchProof::OpenSpan(open_span),
                        endpoint_proofs: [span.start, span.end].map(graph_endpoint_proof),
                    });
                }
            }
        }
    }
    let mut isolated_contacts = Vec::with_capacity(isolated_count);
    let mut through_contacts = Vec::with_capacity(through_contact_count);
    if open_span_count > 0 || isolated_count > 0 || through_contact_count > 0 {
        let family =
            match certify_family(strict_positive, finite_topology, &family_members, tolerance) {
                Ok(family) => family,
                Err(failure) => return Ok(open_span_certificate_failure(&failure, scope)),
            };
        bind_open_spans(&family, &mut branches)?;
        bind_whole_contacts(&family, &mut branches)?;
        for sheet in sheets {
            for event_ordinal in 0..family.root_event_count(sheet) {
                let Some(event) = family.root_event(sheet, event_ordinal) else {
                    return Err(invalid_family());
                };
                match event.kind() {
                    FamilyEventKind::Isolated => {
                        push_isolated_contact(
                            &family,
                            sheet,
                            event_ordinal,
                            &mut isolated_contacts,
                        )?;
                    }
                    FamilyEventKind::Contact => {
                        push_through_contact(&family, sheet, event_ordinal, &mut through_contacts)?;
                    }
                    FamilyEventKind::Boundary => {}
                }
            }
        }
        if isolated_contacts.len() != isolated_count
            || through_contacts.len() != through_contact_count
        {
            return Err(invalid_family());
        }
    }
    publish_skew_topology(branches, isolated_contacts, through_contacts, Vec::new())
}

fn invalid_family() -> GraphSurfaceIntersectionError {
    GraphSurfaceIntersectionError::BranchCertificate(
        IntersectionCertificateError::InvalidTraceFamily,
    )
}

/// The full-cycle residual proof of one whole sheet in caller source order.
#[inline(never)]
fn whole_sheet_certificate(
    whole_certificate: &Result<
        PairedSkewCylinderBranchResidualCertificate,
        IntersectionCertificateError,
    >,
    has_contact: bool,
    cylinders: [Cylinder; 2],
    ranges: [[ParamRange; 2]; 2],
    sheet: SkewCylinderSheet,
    reversed: bool,
    tolerance: f64,
) -> Result<Box<PairedSkewCylinderBranchResidualCertificate>, IntersectionCertificateError> {
    let certificate = match whole_certificate {
        Ok(certificate) => *certificate,
        Err(_) if has_contact => certify_paired_skew_cylinder_branch_residuals(
            cylinders,
            contact_residual_ranges(ranges),
            sheet,
            tolerance,
        )?,
        Err(failure) => return Err(failure.clone()),
    };
    Ok(Box::new(if reversed {
        certificate.swapped()
    } else {
        certificate
    }))
}

#[inline(never)]
fn family_member_input(
    open_span: &SkewCylinderOpenSpanBranchCertificate,
) -> PersistentSkewCylinderFiniteWindowMemberInput {
    PersistentSkewCylinderFiniteWindowMemberInput {
        residual: open_span.residual_certificate(),
        root_corridors: open_span.root_corridors(),
    }
}

#[inline(never)]
fn certify_family(
    strict_positive: SkewCylinderStrictPositiveTwoSheetAdmissionCertificate,
    finite_topology: &SkewCylinderFiniteWindowTopologyCertificate,
    members: &[PersistentSkewCylinderFiniteWindowMemberInput],
    tolerance: f64,
) -> Result<Box<PersistentSkewCylinderFiniteWindowFamilyCertificate>, IntersectionCertificateError>
{
    certify_persistent_skew_cylinder_finite_window_family(
        strict_positive,
        finite_topology,
        members,
        tolerance,
    )
    .map(Box::new)
}

/// Attach every open span to its family member, in publication order.
#[inline(never)]
fn bind_open_spans(
    family: &PersistentSkewCylinderFiniteWindowFamilyCertificate,
    branches: &mut [CertifiedSkewCylinderBranch],
) -> GraphSurfaceIntersectionResult<()> {
    let mut ordinal = 0;
    for branch in branches {
        if let CertifiedSkewCylinderBranchProof::OpenSpan(certificate) = &mut branch.proof {
            let membership = family.membership(ordinal).ok_or_else(invalid_family)?;
            certificate
                .bind_finite_window_family(&membership)
                .map_err(GraphSurfaceIntersectionError::BranchCertificate)?;
            ordinal += 1;
        }
    }
    if ordinal != family.member_count() {
        return Err(invalid_family());
    }
    Ok(())
}

/// Promote every whole sheet that carries a contact event.
#[inline(never)]
fn bind_whole_contacts(
    family: &PersistentSkewCylinderFiniteWindowFamilyCertificate,
    branches: &mut [CertifiedSkewCylinderBranch],
) -> GraphSurfaceIntersectionResult<()> {
    for branch in branches {
        let CertifiedSkewCylinderBranchProof::TwoSheet(residual) = &branch.proof else {
            continue;
        };
        let sheet = residual.sheet();
        if (0..family.root_event_count(sheet)).any(|ordinal| {
            family
                .root_event(sheet, ordinal)
                .is_some_and(|event| event.kind() == FamilyEventKind::Contact)
        }) {
            let certificate = SkewCylinderWholeContactBranchCertificate::mint(**residual, *family)
                .map_err(GraphSurfaceIntersectionError::BranchCertificate)?;
            branch.proof = CertifiedSkewCylinderBranchProof::WholeContact(Box::new(certificate));
        }
    }
    Ok(())
}

#[inline(never)]
fn push_isolated_contact(
    family: &PersistentSkewCylinderFiniteWindowFamilyCertificate,
    sheet: SkewCylinderSheet,
    event_ordinal: usize,
    contacts: &mut Vec<SkewCylinderIsolatedContact>,
) -> GraphSurfaceIntersectionResult<()> {
    let certificate = family
        .isolated_point_certificate(sheet, event_ordinal)
        .ok_or_else(invalid_family)?;
    contacts.push(
        SkewCylinderIsolatedContact::mint(certificate)
            .map_err(GraphSurfaceIntersectionError::BranchCertificate)?,
    );
    Ok(())
}

#[inline(never)]
fn push_through_contact(
    family: &PersistentSkewCylinderFiniteWindowFamilyCertificate,
    sheet: SkewCylinderSheet,
    event_ordinal: usize,
    contacts: &mut Vec<SkewCylinderThroughContact>,
) -> GraphSurfaceIntersectionResult<()> {
    let certificate = family
        .through_contact_certificate(sheet, event_ordinal)
        .ok_or_else(invalid_family)?;
    contacts.push(
        SkewCylinderThroughContact::mint(certificate)
            .map_err(GraphSurfaceIntersectionError::BranchCertificate)?,
    );
    Ok(())
}

fn contact_residual_ranges(mut ranges: [[ParamRange; 2]; 2]) -> [[ParamRange; 2]; 2] {
    // The existing trusted residual theorem needs strict axial enclosure. The
    // exact finite-window family separately proves closed authored-window
    // occupancy, so this auxiliary proof uses one finite universal envelope
    // only for evaluator/residual certification; it never changes topology.
    let bound = f64::MAX / 4.0;
    for window in &mut ranges {
        window[1] = ParamRange::new(-bound, bound);
    }
    ranges
}

#[inline(never)]
fn certify_open_span_pcurve_transport(
    cylinders: [Cylinder; 2],
    residual_ranges: [[ParamRange; 2]; 2],
    authored_longitude: ParamRange,
    span: SkewCylinderOpenSpan,
    reversed: bool,
    tolerance: f64,
) -> Result<Box<SkewCylinderOpenSpanBranchCertificate>, IntersectionCertificateError> {
    let certificate = certify_paired_skew_cylinder_branch_subrange_residuals(
        cylinders,
        residual_ranges,
        span.range,
        span.sheet,
        tolerance,
    )?;
    let certificate = if reversed {
        certificate.swapped()
    } else {
        certificate
    };
    let [lower_root, upper_root] = span.root_longitude_intervals(authored_longitude).ok_or(
        IntersectionCertificateError::UnsupportedCarrierParameterization {
            reason: ROOT_CORRIDOR_REASON,
        },
    )?;
    let lower_corridor = certificate.certify_lower_pcurve_root_corridor(lower_root)?;
    let upper_corridor = certificate.certify_upper_pcurve_root_corridor(upper_root)?;
    SkewCylinderOpenSpanBranchCertificate::mint(certificate, [lower_corridor, upper_corridor])
        .map(Box::new)
}
