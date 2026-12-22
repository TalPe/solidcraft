//! Stock admission and exact lineage for the direct SolidCore diagonal operation.

use cad_geom::knurl::{Input, Pattern, Plan};
use solidcore_ops::knurl::Role;

use super::*;

const BACKING_FIT: f64 = 1e-6;

pub(super) fn build(body: &Body, face: usize, ask: KnurlRequest, left: bool, angle_deg: f64) -> Result<Knurled> {
    check_cancelled()?;
    let planning = solidcraft_profile::span("kernel", "knurl.plan");
    if body.is_mesh() || body.is_surface() || body.shell_count() != 1 || body.material_region_count() != 1 {
        return Err(invalid("select a cylindrical face on one closed solid"));
    }
    let cylinder =
        crate::topo::exact_cylinder_face(body, face).filter(|c| !c.internal).ok_or_else(|| invalid("select an exact external cylindrical face"))?;
    let tolerance = band_tolerance(body);
    let band = cylinder_band(body, face, tolerance, &cylinder)
        .ok_or_else(|| invalid("the selected cylinder must have two complete coaxial circular rims"))?;
    let stock = simple_stock(body, &band, tolerance)
        .filter(|s| s.bore.is_none())
        .ok_or_else(|| invalid("diagonal knurling requires clear solid cylindrical stock"))?;
    if ask.length.is_none() && ask.offset != 0.0 {
        return Err(invalid("full-length mode requires a zero axial offset"));
    }
    let [lo, hi] = axial_band(band.height, ask.offset, ask.length.unwrap_or(band.height), ask.reverse, tolerance)
        .map_err(|_| invalid("offset and length must fit within the cylindrical face"))?;
    let plan = Plan::new(Input {
        pattern: if left { Pattern::DiagonalLeft } else { Pattern::DiagonalRight },
        radius: band.radius,
        height: band.height,
        pitch: ask.pitch,
        depth: ask.depth,
        angle: ask.angle_deg.to_radians(),
        helix_angle: Some(angle_deg.to_radians()),
        offset: lo,
        length: hi - lo,
        phase: 0.0,
        protected_radius: 0.0,
        tolerance,
        max_grooves: cad_geom::knurl::diagonal::MAX_GROOVES,
        max_intersections: 0,
    })
    .map_err(|r| invalid(r.to_string()))?;
    let [Some(family), None] = plan.families() else { return Err(invalid("missing diagonal groove family")) };
    let count = family.count();
    drop(planning);
    let input_validity = crate::validity::knurl_validity(body)?;
    if !input_validity.ok() || !matches!(input_validity.smlib, Some(crate::SmlibCheck::Valid)) {
        return Err(invalid("the input body failed full geometry validation"));
    }
    check_cancelled()?;
    let construction = solidcraft_profile::span("kernel", "knurl.construct");
    let built =
        solidcore_ops::knurl::diagonal(plan, band.height, body.record().tolerance, BACKING_FIT, crate::watch::cancelled).map_err(|error| {
            if matches!(error, solidcore_ops::Error::Cancelled) { crate::watch::cancelled_error("knurl") } else { invalid(error.to_string()) }
        })?;
    let part = built.record.canonical().map_err(|error| invalid(error.to_string()))?;
    part.brep.validate_built().map_err(|error| invalid(error.to_string()))?;
    let local = Body::from_record(part.brep)?;
    let frame = band.frame;
    let placed = crate::transform_matrix(&local, solidcore_ops::affine::from_frame(frame.origin, [frame.x, frame.y, frame.normal()]))?;
    if placed.face_count() != local.face_count()
        || placed.edge_count() != local.edge_count()
        || !placed.history().is_some_and(|h| {
            h.faces.iter().enumerate().all(|(i, f)| f.origins == [FaceOrigin::Face { operand: 0, face: i }])
                && h.edges.iter().enumerate().all(|(i, edge)| edge.origins == [EdgeOrigin::Edge { operand: 0, edge: i }])
        })
    {
        return Err(invalid("rigid placement changed diagonal knurl topology"));
    }
    drop(construction);
    let naming = solidcraft_profile::span("kernel", "knurl.history");
    let mut face_history = Vec::with_capacity(part.faces.len());
    let mut roles = Vec::with_capacity(part.faces.len());
    for source in part.faces {
        let role = built.roles.get(source as usize).ok_or_else(|| invalid("missing diagonal face role"))?;
        let (origin, change, groove) = match *role {
            Role::Cylinder => (FaceOrigin::Face { operand: 0, face }, Change::Split, None),
            Role::Cap { upper, kept } => {
                (FaceOrigin::Face { operand: 0, face: stock.caps[usize::from(upper)] }, if kept { Change::Kept } else { Change::Modified }, None)
            }
            Role::Flank { index, second } => generated(count, index, if second { SideOfGroove::SecondFlank } else { SideOfGroove::FirstFlank }, left),
            Role::Termination { index, upper } => generated(count, index, if upper { SideOfGroove::End } else { SideOfGroove::Start }, left),
        };
        face_history.push(FaceProv { origins: vec![origin], change });
        roles.push(groove);
    }
    let mut edges = Vec::with_capacity(part.edges.len());
    for (i, raw) in part.edges.into_iter().enumerate() {
        let edge = placed.record().edges.get(i).ok_or_else(|| invalid("missing diagonal edge"))?;
        let mut adjacent: Vec<_> = edge.uses.iter().map(|u| u.face as usize).collect();
        adjacent.sort_unstable();
        adjacent.dedup();
        let mut origins = Vec::new();
        if let Some(end) = built.rims.iter().position(|rim| *rim == Some(raw)) {
            let [source] = band.rims[end].edges.as_slice() else { return Err(invalid("incomplete original rim")) };
            let actual = exact_circle(&placed, i).ok_or_else(|| invalid("the new rim lost its circular carrier"))?;
            if !circle_on(&band.frame, band.radius, tolerance, &actual)
                || (band.frame.height(actual.center) - band.rims[end].station).abs() > tolerance
                || !closed_rim(&placed, &[i], actual.angle.abs(), band.radius, tolerance)
            {
                return Err(invalid("diagonal knurl changed an unaffected circular rim"));
            }
            origins.push(EdgeOrigin::Edge { operand: 0, edge: *source });
        } else if let [a, b] = adjacent.as_slice() {
            let a = face_history[*a].origins[0];
            let b = face_history[*b].origins[0];
            if a != b {
                origins.push(EdgeOrigin::meet(a, b));
            }
        }
        edges.push(EdgeProv { faces: adjacent, origins });
    }
    for (end, rim) in built.rims.into_iter().enumerate() {
        let [source] = band.rims[end].edges.as_slice() else { return Err(invalid("incomplete original rim")) };
        let descendants = edges.iter().filter(|e| e.origins.contains(&EdgeOrigin::Edge { operand: 0, edge: *source })).count();
        if descendants != usize::from(rim.is_some()) {
            return Err(invalid("diagonal assembly lost one-to-one unaffected rim ancestry"));
        }
    }
    drop(naming);
    check_cancelled()?;
    let validation = solidcraft_profile::span("kernel", "knurl.validate");
    let validity = crate::validity::knurl_validity(&placed)?;
    if !validity.ok() || !matches!(validity.smlib, Some(crate::SmlibCheck::Valid)) || placed.lumps()?.len() != 1 {
        return Err(invalid(format!("diagonal construction did not produce one closed solid ({validity:?})")));
    }
    drop(validation);
    let volume = solidcraft_profile::span("kernel", "knurl.verify_volume");
    let before = checked_knurl_volume(body)?;
    let after = checked_knurl_volume(&placed)?;
    let expected = plan.one_family_removed_volume().ok_or_else(|| invalid("missing analytical removal volume"))?;
    let bound = cad_geom::knurl::diagonal::volume_error_budget(plan, BACKING_FIT, tolerance);
    if !(after > 0.0 && before > after && (before - after - expected).abs() <= bound) {
        return Err(invalid("diagonal construction removed an unexpected volume"));
    }
    drop(volume);
    let history = History { operands: 1, faces: face_history, edges };
    history.check(&placed, &[body])?;
    let mut sources = history.face_sources(&[body]);
    for (source, face) in sources.iter_mut().zip(&history.faces) {
        if face.change != Change::Kept && !matches!(source, Some(crate::FaceSource::Imported { .. })) {
            *source = None;
        }
    }
    let result = placed.with_face_sources(Some(Arc::new(sources))).inherit_regularization_protection(body).with_history(history, &[body])?;
    let root = plan.root_radius();
    Ok(Knurled {
        body: result,
        algorithm: Algorithm::Direct,
        groove_count: count,
        effective_pitch: family.normal_pitch(),
        root_diameter: Vec2::new(root, 0.0).dist(Vec2::new(-root, 0.0)),
        groove_faces: roles,
    })
}

fn generated(count: u32, index: u32, side: SideOfGroove, left: bool) -> (FaceOrigin, Change, Option<GrooveFace>) {
    let role = GrooveFace { count, index, side };
    // Reserve disjoint profile segments so changing the pattern or handedness
    // retires references to the old groove, even if it had the same count.
    let base = if left { 1_000_000 } else { 2_000_000 };
    (FaceOrigin::Profile { segment: base + role.segment() }, Change::Generated, Some(role))
}
