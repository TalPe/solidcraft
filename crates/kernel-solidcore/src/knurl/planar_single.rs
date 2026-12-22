//! Checked ancestry for direct strips and contained pockets on rectangular caps.

use std::sync::Arc;

use cad_geom::{
    knurl::{Pattern, planar::Plan},
    plane_geom::PlaneGeom,
    vec_geom::Vec3Geom,
};
use solidcore_ops::knurl::planar_single as direct;
use solidcore_record::{Plane, Region2, Vec2, Vec3};
use solidcraft_kernel_api::KnurlResult;

use super::{Body, BodyHistory, Change, EdgeOrigin, EdgeProv, FaceOrigin, FaceProv, History, Result, check_cancelled, checked_knurl_volume, invalid};

pub(super) struct Stock {
    outline: [Vec2; 4],
    bottom: usize,
    walls: [usize; 4],
    low: f64,
    pockets: Option<Vec<direct::Pocket>>,
}

pub(super) fn stock(body: &Body, face: usize, frame: Plane, regions: &[Region2], low: f64, tolerance: f64) -> Option<Stock> {
    let outline = direct::rectangle(regions, tolerance)?;
    let (bottom, walls) = stock_faces(body, face, frame, outline, tolerance)?;
    Some(Stock { outline, bottom, walls, low, pockets: None })
}

pub(super) fn with_contained_pockets(mut stock: Stock, plan: Plan, tolerance: f64) -> Result<Option<Stock>> {
    let pockets = direct::contained_pockets(stock.outline, plan, tolerance, crate::watch::cancelled).map_err(construction_error)?;
    let Some(pockets) = pockets else { return Ok(None) };
    stock.pockets = Some(pockets);
    Ok(Some(stock))
}

fn construction_error(error: solidcore_ops::Error) -> crate::KernelError {
    if matches!(error, solidcore_ops::Error::Cancelled) { crate::watch::cancelled_error("knurl") } else { invalid(error.to_string()) }
}

fn unique(mut possible: impl Iterator<Item = usize>) -> Option<usize> {
    let first = possible.next()?;
    possible.next().is_none().then_some(first)
}

fn stock_faces(body: &Body, face: usize, frame: Plane, corners: [Vec2; 4], tolerance: f64) -> Option<(usize, [usize; 4])> {
    if body.face_count() != 6 || body.edge_count() != 12 {
        return None;
    }
    let sides = (0..body.face_count()).map(|at| body.planar_face(at)).collect::<Option<Vec<_>>>()?;
    let bottom = unique((0..body.face_count()).filter(|&id| id != face && sides[id].normal().dot(frame.normal()) < -1. + 1e-9))?;
    let mut walls = [usize::MAX; 4];
    for (index, wall) in walls.iter_mut().enumerate() {
        let border = [corners[index], corners[(index + 1) % 4]].map(|p| frame.to_world(p));
        *wall = unique(
            (0..body.face_count()).filter(|&id| id != face && id != bottom && border.iter().all(|&p| sides[id].height(p).abs() <= tolerance)),
        )?;
    }
    let set = walls.into_iter().collect::<std::collections::BTreeSet<_>>();
    (set.len() == 4).then_some((bottom, walls))
}

fn apply_history(
    original: &Body,
    placed: &Body,
    canonical_faces: &[u32],
    roles: &[direct::FaceRole],
    pattern: Pattern,
    target: usize,
    stock: &Stock,
    frame: Plane,
    tol: f64,
) -> Result<History> {
    let pattern_base = match pattern {
        Pattern::Straight => 3_500_000_000_u32,
        Pattern::DiagonalLeft => 3_510_000_000,
        Pattern::DiagonalRight => 3_520_000_000,
        Pattern::CrossRecessed => 3_540_000_000,
        Pattern::DiamondRecessed => 3_810_000_000,
        _ => return Err(invalid("expected planar strips or recessed pockets")),
    };
    let inherited = |face, change| FaceProv { origins: vec![FaceOrigin::Face { operand: 0, face }], change };
    let profiles = canonical_faces
        .iter()
        .map(|&raw| {
            let role = roles.get(raw as usize).ok_or_else(|| invalid("missing constructed planar face role"))?;
            Ok(match *role {
                direct::FaceRole::Bottom => inherited(stock.bottom, Change::Kept),
                direct::FaceRole::Wall(index) => {
                    let change = if stock.pockets.is_some() { Change::Kept } else { Change::Modified };
                    inherited(*stock.walls.get(index).ok_or_else(|| invalid("missing original planar wall"))?, change)
                }
                direct::FaceRole::Land => inherited(target, if stock.pockets.is_some() { Change::Modified } else { Change::Split }),
                direct::FaceRole::Flank { groove, high } => {
                    let magnitude =
                        u32::try_from(groove.unsigned_abs()).map_err(|_| invalid("move the planar pattern origin closer to the target face"))?;
                    if magnitude >= 999_999 {
                        return Err(invalid("move the planar pattern origin closer to the target face"));
                    }
                    let segment = (pattern_base + 4 * magnitude + 2 * u32::from(groove < 0) + u32::from(high)) as usize;
                    FaceProv { origins: vec![FaceOrigin::Profile { segment }], change: Change::Generated }
                }
                direct::FaceRole::Pocket { indices, flank } => {
                    const SIDE: u32 = 8192;
                    let ordinal = |i: i64| u32::try_from(i + i64::from(SIDE / 2)).ok().filter(|&n| n < SIDE);
                    let (Some(row), Some(column)) = (ordinal(indices[0]), ordinal(indices[1])) else {
                        return Err(invalid("Move the planar pattern origin closer to the target face."));
                    };
                    let segment = (pattern_base + 4 * (row * SIDE + column) + flank) as usize;
                    FaceProv { origins: vec![FaceOrigin::Profile { segment }], change: Change::Generated }
                }
            })
        })
        .collect::<Result<Vec<_>>>()?;
    let before = original.edge_ends(tol)?;
    let after = placed.edge_ends(tol)?;
    let mut kept = vec![0; before.len()];
    let mut edges = Vec::with_capacity(after.len());
    for (index, edge) in placed.record().edges.iter().enumerate() {
        let mut faces = edge.uses.iter().map(|uses| uses.face as usize).collect::<Vec<_>>();
        faces.sort_unstable();
        faces.dedup();
        check_cancelled()?;
        let actual = *after.get(index).ok_or_else(|| invalid("missing constructed planar line ends"))?;
        let equal =
            |a: [Vec3; 2], b: [Vec3; 2]| (a[0].dist(b[0]) <= tol && a[1].dist(b[1]) <= tol) || (a[0].dist(b[1]) <= tol && a[1].dist(b[0]) <= tol);
        let mut origins = Vec::new();
        if let Some(source) = unique((0..before.len()).filter(|&s| equal(actual, before[s]))) {
            kept[source] += 1;
            origins.push(EdgeOrigin::Edge { operand: 0, edge: source });
        } else if let [a, b] = faces.as_slice() {
            let origin = |&face: &usize| profiles.get(face).and_then(|prov| prov.origins.first()).copied();
            let (Some(a), Some(b)) = (origin(a), origin(b)) else {
                return Err(invalid("missing planar edge incidence"));
            };
            if a != b {
                origins.push(EdgeOrigin::meet(a, b));
            }
        }
        edges.push(EdgeProv { faces, origins });
    }
    let bottom_edges = before.iter().enumerate().filter(|(_, e)| e.iter().all(|p| (frame.height(*p) - stock.low).abs() <= tol)).collect::<Vec<_>>();
    if bottom_edges.len() != 4
        || bottom_edges.iter().any(|(edge, _)| kept[*edge] != 1)
        || kept.iter().any(|&count| count > 1 || (stock.pockets.is_some() && count != 1))
    {
        return Err(invalid("direct planar knurl did not preserve the unaffected stock edges"));
    }
    let history = History { operands: 1, faces: profiles, edges };
    history.check(placed, &[original])?;
    Ok(history)
}

pub(super) fn cut(
    body: &Body,
    face: usize,
    frame: Plane,
    plan: Plan,
    pattern: Pattern,
    stock: &Stock,
    count: u32,
    tolerance: f64,
) -> Result<KnurlResult<Body>> {
    let construction = solidcraft_profile::span("kernel", "knurl.construct");
    let tolerance_record = body.record().tolerance;
    let built = match &stock.pockets {
        Some(pockets) => direct::build_pockets(stock.outline, pockets, stock.low, tolerance_record, crate::watch::cancelled),
        None => direct::build(stock.outline, plan, stock.low, tolerance_record, crate::watch::cancelled),
    }
    .map_err(construction_error)?;
    let canonical = built.record.canonical().map_err(|error| invalid(error.to_string()))?;
    canonical.brep.validate_built().map_err(|error| invalid(error.to_string()))?;
    let local = Body::from_record(canonical.brep)?;
    let placed = crate::transform_matrix(&local, solidcore_ops::affine::from_frame(frame.origin, [frame.x, frame.y, frame.normal()]))?;
    if placed.face_count() != local.face_count()
        || placed.edge_count() != local.edge_count()
        || !placed.history().is_some_and(|h| {
            h.faces.iter().enumerate().all(|(i, p)| p.origins == [FaceOrigin::Face { operand: 0, face: i }])
                && h.edges.iter().enumerate().all(|(i, p)| p.origins == [EdgeOrigin::Edge { operand: 0, edge: i }])
        })
    {
        return Err(invalid("rigid placement changed direct planar knurl topology"));
    }
    drop(construction);
    let recording = solidcraft_profile::span("kernel", "knurl.history");
    let history = apply_history(body, &placed, &canonical.faces, &built.roles, pattern, face, stock, frame, tolerance)?;
    drop(recording);
    let validation = solidcraft_profile::span("kernel", "knurl.validate");
    let checked = crate::validity::knurl_validity(&placed)?;
    if !checked.ok() || !matches!(checked.smlib, Some(crate::SmlibCheck::Valid)) || placed.lumps()?.len() != 1 {
        return Err(invalid(format!("direct planar knurl did not produce one valid closed solid ({checked:?})")));
    }
    drop(validation);
    let before = checked_knurl_volume(body)?;
    let after = checked_knurl_volume(&placed)?;
    if !(0. < after && after < before) {
        return Err(invalid("direct planar knurl removed no usable material"));
    }
    check_cancelled()?;
    let mut sources = history.face_sources(&[body]);
    for (source, face) in sources.iter_mut().zip(&history.faces) {
        if face.change != Change::Kept && !matches!(source, Some(crate::FaceSource::Imported { .. })) {
            *source = None;
        }
    }
    let body = placed.with_face_sources(Some(Arc::new(sources))).inherit_regularization_protection(body).with_history(history, &[body])?;
    Ok(KnurlResult { body, groove_count: count, effective_pitch: plan.pitch(), root_diameter: 0. })
}
