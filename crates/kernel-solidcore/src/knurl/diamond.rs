// SPDX-License-Identifier: Apache-2.0
//! Periodic stock reconstruction and checked unary history for cylindrical Diamond.

mod diamond_names;
mod indexed_sewing;
mod raised_history;
mod raised_roles;
mod recessed_assembly;
mod recessed_bounds;
mod recessed_history;
mod recessed_template;
mod seam_geometry;
mod tile_pipeline;

use std::sync::Arc;

use cad_geom::knurl::{Pattern, Plan, diamond::support::EndSupport};
use cad_geom::plane_geom::PlaneGeom;

use crate::history::BodyHistory;

use super::{Algorithm, Band, Body, Change, KnurlRequest, Knurled, Result, SimpleStock, check_cancelled, checked_knurl_volume, invalid};

fn operation_error(error: Box<dyn std::error::Error>) -> crate::KernelError {
    if crate::watch::cancelled() { crate::watch::cancelled_error("knurl") } else { invalid(error.to_string()) }
}

pub(super) fn cut(
    original: &Body,
    band: &Band,
    stock: &SimpleStock,
    ask: KnurlRequest,
    pattern: Pattern,
    plan: Plan,
    helix: f64,
    tolerance: f64,
) -> Result<Knurled> {
    check_cancelled()?;
    let [Some(family), Some(_)] = plan.families() else {
        return Err(invalid("Diamond knurling requires two helical groove families"));
    };
    let [Some(lower), Some(upper)] = band.rims.each_ref().map(|rim| match rim.edges.as_slice() {
        [edge] => Some(*edge),
        _ => None,
    }) else {
        return Err(invalid("Diamond knurling requires two complete, uniquely identified stock rims"));
    };
    let input_check = crate::validity::knurl_validity(original)?;
    if !input_check.ok() || !matches!(input_check.smlib, Some(crate::SmlibCheck::Valid)) {
        return Err(invalid("the Diamond input failed full geometry validation"));
    }

    let source = recessed_history::Source { wall: band.face, caps: stock.caps, rims: [lower, upper] };
    let extents = plan.band();
    let [lo, hi] = extents;
    let collars = [lo, band.height - hi];
    let included = ask.angle_deg.to_radians();
    let construction = solidcraft_profile::span("kernel", "knurl.diamond.construct");
    let (body, ancestry, bounds) = match pattern {
        Pattern::DiamondRaised => {
            let candidate = tile_pipeline::candidate(
                tile_pipeline::Geometry {
                    pattern,
                    radius: band.radius,
                    requested_pitch: ask.pitch,
                    depth: ask.depth,
                    included,
                    helix,
                    height: hi - lo,
                    collars,
                    tolerance,
                },
                band.frame.offset(lo),
                crate::watch::cancelled,
            )
            .map_err(operation_error)?;
            let history_pass = solidcraft_profile::span("kernel", "knurl.history");
            let history = raised_history::checked(
                original,
                &candidate,
                source,
                raised_history::Boundary { frame: band.frame, extents, collars, starts: family.count(), radius: band.radius, tolerance },
                crate::watch::cancelled,
            )
            .map_err(operation_error)?;
            drop(history_pass);
            (candidate.body, history, candidate.bounds)
        }
        Pattern::DiamondRecessed => {
            let candidate = recessed_assembly::build(
                recessed_assembly::DirectRequest {
                    radius: band.radius,
                    pitch: ask.pitch,
                    depth: ask.depth,
                    included,
                    helix,
                    height: band.height,
                    band: extents,
                    tolerance,
                    record_tolerance: original.record().tolerance,
                },
                band.frame,
                crate::watch::cancelled,
            )
            .map_err(operation_error)?;
            let history_pass = solidcraft_profile::span("kernel", "knurl.history");
            let history = recessed_history::checked(original, &candidate, source, family.count(), tolerance, crate::watch::cancelled)
                .map_err(operation_error)?;
            drop(history_pass);
            let bounds_pass = solidcraft_profile::span("kernel", "knurl.diamond.bounds");
            let bounds = if candidate.bounds_certificate {
                original.exact_bounds()?
            } else {
                recessed_bounds::bounds(&candidate, EndSupport {
                    frame: band.frame, radius: band.radius, height: band.height, band: extents,
                    rows: candidate.end_rows, tolerance,
                })?
            };
            drop(bounds_pass);
            (candidate.body, history, bounds)
        }
        _ => return Err(invalid("expected a Diamond pattern")),
    };
    drop(construction);
    body.seed_cached_measure(None, Some(bounds));

    check_cancelled()?;
    let volume = solidcraft_profile::span("kernel", "knurl.verify_volume");
    let before = checked_knurl_volume(original)?;
    let after = checked_knurl_volume(&body)?;
    if !(0.0 < after && after < before) {
        return Err(invalid("the Diamond candidate does not remove a positive volume"));
    }
    drop(volume);

    let mut sources = ancestry.face_sources(&[original]);
    for (source, face) in sources.iter_mut().zip(&ancestry.faces) {
        if face.change != Change::Kept && !matches!(source, Some(crate::FaceSource::Imported { .. })) {
            *source = None;
        }
    }
    let body = body.with_face_sources(Some(Arc::new(sources))).inherit_regularization_protection(original).with_history(ancestry, &[original])?;
    check_cancelled()?;
    Ok(Knurled {
        groove_faces: vec![None; body.face_count()],
        body,
        algorithm: Algorithm::Direct,
        groove_count: family.count(),
        effective_pitch: family.normal_pitch(),
        root_diameter: 2.0 * plan.root_radius(),
    })
}
