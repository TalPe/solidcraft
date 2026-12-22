//! Admission-independent validation and exact ancestry for the direct Cross route.

use cad_geom::knurl::{Pattern, Plan};
use solidcore_ops::knurl::cross::{self, Role};

use super::*;

pub(super) fn build(body: &Body, band: &Band, stock: &SimpleStock, plan: Plan, pattern: Pattern, angle: f64, tolerance: f64) -> Result<Knurled> {
    let [Some(axial), Some(rings)] = plan.families() else { return Err(invalid("missing Cross groove families")) };
    let input = crate::validity::knurl_validity(body)?;
    if !input.ok() || !matches!(input.smlib, Some(crate::SmlibCheck::Valid)) {
        return Err(invalid("input failed full geometry validation"));
    }
    check_cancelled()?;
    let construction = solidcraft_profile::span("kernel", "knurl.construct");
    let built = cross::build(pattern, plan, band.height, angle, body.record().tolerance, crate::watch::cancelled).map_err(|error| {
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
        return Err(invalid("rigid placement changed Cross topology"));
    }
    drop(construction);

    let naming = solidcraft_profile::span("kernel", "knurl.history");
    let base = profile_base(pattern, axial.count(), rings.count());
    let rows = rings.count() + 1;
    let faces = part
        .faces
        .iter()
        .map(|&raw| {
            let role = *built.roles.get(raw as usize).ok_or_else(|| invalid("missing Cross face role"))?;
            let (origin, change) = match role {
                Role::Wall => (FaceOrigin::Face { operand: 0, face: band.face }, Change::Split),
                Role::Cap { upper, kept } => {
                    (FaceOrigin::Face { operand: 0, face: stock.caps[usize::from(upper)] }, if kept { Change::Kept } else { Change::Modified })
                }
                _ => {
                    let slot = match role {
                        Role::Pocket { sector, row, side } => 6 * (rows * sector + row) + side,
                        Role::AxialFlank { sector, gap, side } => 6 * (rows * sector + gap) + side,
                        Role::RingFlank { sector, row, side } => 6 * (rows * sector + row) + 2 + side,
                        Role::Termination { sector, upper } => 6 * (rows * sector + rows - 1) + 4 + u32::from(upper),
                        _ => return Err(invalid("unexpected generated Cross face role")),
                    };
                    (FaceOrigin::Profile { segment: base + slot as usize }, Change::Generated)
                }
            };
            Ok(FaceProv { origins: vec![origin], change })
        })
        .collect::<Result<Vec<_>>>()?;

    let mut edges = Vec::with_capacity(part.edges.len());
    let mut rim_descendants = [0; 2];
    for (index, raw) in part.edges.into_iter().enumerate() {
        if index % 256 == 0 {
            check_cancelled()?;
        }
        let edge = placed.record().edges.get(index).ok_or_else(|| invalid("missing Cross edge"))?;
        let mut adjacent: Vec<_> = edge.uses.iter().map(|use_| use_.face as usize).collect();
        adjacent.sort_unstable();
        adjacent.dedup();
        let mut origins = Vec::new();
        if let Some(end) = built.rims.iter().position(|rim| *rim == Some(raw)) {
            let [source] = band.rims[end].edges.as_slice() else { return Err(invalid("incomplete original rim")) };
            let actual = exact_circle(&placed, index).ok_or_else(|| invalid("an unaffected rim lost its circular carrier"))?;
            if !circle_on(&band.frame, band.radius, tolerance, &actual)
                || (band.frame.height(actual.center) - band.rims[end].station).abs() > tolerance
                || !closed_rim(&placed, &[index], actual.angle.abs(), band.radius, tolerance)
            {
                return Err(invalid("Cross construction changed an unaffected circular rim"));
            }
            rim_descendants[end] += 1;
            origins.push(EdgeOrigin::Edge { operand: 0, edge: *source });
        } else if let [a, b] = adjacent.as_slice() {
            let origin = |&face: &usize| faces.get(face).and_then(|prov| prov.origins.first()).copied();
            let (Some(a), Some(b)) = (origin(a), origin(b)) else { return Err(invalid("invalid Cross edge incidence")) };
            if a != b {
                origins.push(EdgeOrigin::meet(a, b));
            }
        }
        edges.push(EdgeProv { faces: adjacent, origins });
    }
    if rim_descendants != built.rims.map(|rim| usize::from(rim.is_some())) {
        return Err(invalid("Cross assembly lost one-to-one unaffected rim ancestry"));
    }
    let history = History { operands: 1, faces, edges };
    history.check(&placed, &[body])?;
    let mut sources = history.face_sources(&[body]);
    for (source, face) in sources.iter_mut().zip(&history.faces) {
        if face.change != Change::Kept && !matches!(source, Some(crate::FaceSource::Imported { .. })) {
            *source = None;
        }
    }
    drop(naming);
    check_cancelled()?;

    let validation = solidcraft_profile::span("kernel", "knurl.validate");
    let validity = crate::validity::knurl_validity(&placed)?;
    if !validity.ok() || !matches!(validity.smlib, Some(crate::SmlibCheck::Valid)) || placed.lumps()?.len() != 1 {
        return Err(invalid(format!("Cross construction did not produce one closed solid ({validity:?})")));
    }
    drop(validation);
    let volume = solidcraft_profile::span("kernel", "knurl.verify_volume");
    let before = checked_knurl_volume(body)?;
    let after = checked_knurl_volume(&placed)?;
    if !(0.0 < after && after < before) {
        return Err(invalid("Cross construction removed no usable material"));
    }
    drop(volume);
    check_cancelled()?;
    let placed = placed.with_face_sources(Some(Arc::new(sources))).inherit_regularization_protection(body).with_history(history, &[body])?;
    let root = plan.root_radius();
    Ok(Knurled {
        groove_faces: vec![None; placed.face_count()],
        body: placed,
        algorithm: Algorithm::Direct,
        groove_count: axial.count(),
        effective_pitch: axial.normal_pitch(),
        root_diameter: Vec2::new(root, 0.0).dist(Vec2::new(-root, 0.0)),
    })
}

/// Reserve disjoint ordinals for the two patterns and every admitted count pair.
/// These namespace boundaries persist even if the construction later grows.
fn profile_base(pattern: Pattern, axial: u32, rings: u32) -> usize {
    const NAMED_RING_LIMIT: u32 = 500;
    const LEGACY_LIMIT: u32 = 8_000;
    const EXPANDED_LIMIT: u32 = 10_000;
    let raised = pattern == Pattern::CrossRaised;
    let preceding_rows = |count, through| 3 * count * through * (through + 3);
    let last_ring = |count: u32, limit: u32| (limit / count).min(NAMED_RING_LIMIT);
    if axial * rings <= LEGACY_LIMIT {
        let base = if raised { 20_000_000 } else { 1_000_000_000 };
        let earlier = (1..axial).map(|count| preceding_rows(count, last_ring(count, LEGACY_LIMIT))).sum::<u32>();
        return (base + earlier + preceding_rows(axial, rings - 1)) as usize;
    }
    // Expanded combinations use separate ordinals to preserve every saved name.
    let base = if raised { 2_500_000_000 } else { 3_000_000_000 };
    let earlier = (1..axial).map(|count| {
        preceding_rows(count, last_ring(count, EXPANDED_LIMIT)) - preceding_rows(count, last_ring(count, LEGACY_LIMIT))
    }).sum::<u32>();
    let within = preceding_rows(axial, rings - 1) - preceding_rows(axial, last_ring(axial, LEGACY_LIMIT));
    (base + earlier + within) as usize
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cross_profile_reservations_keep_legacy_names_and_are_disjoint() {
        let mut reservations = Vec::new();
        for (pattern, legacy_base) in [(Pattern::CrossRaised, 20_000_000), (Pattern::CrossRecessed, 1_000_000_000)] {
            let mut next = legacy_base;
            for axial in 1..=500_u32 {
                for ring in 1..=500.min(cross::MAX_INTERSECTIONS as u32 / axial) {
                    let start = profile_base(pattern, axial, ring);
                    let end = start + (6 * axial * (ring + 1)) as usize;
                    if axial * ring <= 8_000 {
                        assert_eq!(start, next);
                        next = end;
                    }
                    assert!(end < 2_000_000_000 || start >= 2_448_000_000);
                    assert!(u32::try_from(end).is_ok());
                    reservations.push((start, end));
                }
            }
        }
        reservations.sort_unstable();
        assert!(reservations.windows(2).all(|pair| pair[0].1 <= pair[1].0));
    }
}
