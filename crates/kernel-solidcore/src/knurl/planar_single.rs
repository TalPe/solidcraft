//! Checked ancestry for direct planar strips, pockets and crossed patterns.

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
    outline: Outline,
    bottom: usize,
    walls: Vec<usize>,
    low: f64,
    layout: Layout,
}

enum Outline {
    Rectangle([Vec2; 4]),
    Polygon { outside: Vec<Vec2>, holes: Vec<Vec<Vec2>> },
}

enum Layout {
    Strips,
    Pockets(Vec<direct::Pocket>),
    Crossings { depth: f64, recessed: bool },
}

pub(super) fn stock(body: &Body, face: usize, frame: Plane, regions: &[Region2], low: f64, tolerance: f64) -> Option<Stock> {
    let outline = direct::rectangle(regions, tolerance)?;
    let (bottom, walls) = stock_faces(body, face, frame, std::iter::once(outline.as_slice()), tolerance)?;
    Some(Stock { outline: Outline::Rectangle(outline), bottom, walls, low, layout: Layout::Strips })
}

pub(super) fn try_contained_pockets(stock: &mut Stock, plan: Plan, tolerance: f64) -> Result<bool> {
    let Outline::Rectangle(outline) = &stock.outline else { return Ok(false) };
    let pockets = direct::contained_pockets(*outline, plan, tolerance, crate::watch::cancelled).map_err(construction_error)?;
    let Some(pockets) = pockets else { return Ok(false) };
    stock.layout = Layout::Pockets(pockets);
    Ok(true)
}

/// Stage the separate, direct arrangement only for the measured full-stock family.
pub(super) fn with_crossings(
    mut stock: Stock, plan: Plan, count: u32, depth: f64, recessed: bool, tolerance: f64,
) -> Option<Stock> {
    // Keep the crossed arrangement in the reference qualification envelope.
    let Outline::Rectangle(outline) = &stock.outline else { return None };
    if count > 150 || direct::crossed::crossing_candidates(*outline, plan, tolerance).ok()? > 7_500 {
        return None;
    }
    stock.layout = Layout::Crossings { depth, recessed };
    Some(stock)
}

pub(super) fn polygon_stock(
    body: &Body, face: usize, frame: Plane, regions: &[Region2], low: f64, count: u32,
    crossings: u64, depth: f64, recessed: bool, tolerance: f64,
) -> Option<Stock> {
    if count > 150 || crossings > 7_500 {
        return None;
    }
    let mut loops = direct::crossed::straight_stock_loops(regions, tolerance)?.into_iter();
    let outside = loops.next()?;
    let holes = loops.collect::<Vec<_>>();
    let (bottom, walls) = stock_faces(
        body, face, frame, std::iter::once(outside.as_slice()).chain(holes.iter().map(Vec::as_slice)), tolerance,
    )?;
    Some(Stock {
        outline: Outline::Polygon { outside, holes }, bottom, walls, low, layout: Layout::Crossings { depth, recessed },
    })
}

fn construction_error(error: solidcore_ops::Error) -> crate::KernelError {
    if matches!(error, solidcore_ops::Error::Cancelled) { crate::watch::cancelled_error("knurl") } else { invalid(error.to_string()) }
}

fn unique(mut possible: impl Iterator<Item = usize>) -> Option<usize> {
    let first = possible.next()?;
    possible.next().is_none().then_some(first)
}

fn stock_faces<'a>(
    body: &Body, face: usize, frame: Plane, contours: impl Iterator<Item = &'a [Vec2]>, tolerance: f64,
) -> Option<(usize, Vec<usize>)> {
    let borders = contours.flat_map(|corners| corners.iter().zip(corners.iter().cycle().skip(1)))
        .map(|(&a, &b)| [frame.to_world(a), frame.to_world(b)]).collect::<Vec<_>>();
    if body.face_count() != borders.len() + 2 || body.edge_count() != 3 * borders.len() {
        return None;
    }
    let sides = (0..body.face_count()).map(|at| body.planar_face(at)).collect::<Option<Vec<_>>>()?;
    let bottom = unique((0..body.face_count()).filter(|&id| id != face && sides[id].normal().dot(frame.normal()) < -1. + 1e-9))?;
    let walls = borders.iter().map(|border| {
        unique((0..body.face_count()).filter(|&id| id != face && id != bottom && border.iter().all(|&p| sides[id].height(p).abs() <= tolerance)))
    }).collect::<Option<Vec<_>>>()?;
    let set = walls.iter().copied().collect::<std::collections::BTreeSet<_>>();
    (set.len() == borders.len()).then_some((bottom, walls))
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
        Pattern::Straight => Some(3_500_000_000_u32),
        Pattern::DiagonalLeft => Some(3_510_000_000),
        Pattern::DiagonalRight => Some(3_520_000_000),
        Pattern::CrossRecessed => Some(3_540_000_000),
        Pattern::DiamondRecessed => Some(3_810_000_000),
        Pattern::CrossRaised | Pattern::DiamondRaised => None,
    };
    let inherited = |face, change| FaceProv { origins: vec![FaceOrigin::Face { operand: 0, face }], change };
    let mut profiles = canonical_faces
        .iter()
        .map(|&raw| {
            let role = roles.get(raw as usize).ok_or_else(|| invalid("missing constructed planar face role"))?;
            Ok(match *role {
                direct::FaceRole::Bottom => inherited(stock.bottom, Change::Kept),
                direct::FaceRole::Wall(index) => {
                    let change = if matches!(stock.layout, Layout::Pockets(_)) { Change::Kept } else { Change::Modified };
                    inherited(*stock.walls.get(index).ok_or_else(|| invalid("missing original planar wall"))?, change)
                }
                direct::FaceRole::Land => inherited(target, if matches!(stock.layout, Layout::Pockets(_)) { Change::Modified } else { Change::Split }),
                direct::FaceRole::Flank { groove, high } => {
                    let magnitude =
                        u32::try_from(groove.unsigned_abs()).map_err(|_| invalid("move the planar pattern origin closer to the target face"))?;
                    if magnitude >= 999_999 {
                        return Err(invalid("move the planar pattern origin closer to the target face"));
                    }
                    let base = pattern_base.ok_or_else(|| invalid("unexpected strip face in crossed topology"))?;
                    let segment = (base + 4 * magnitude + 2 * u32::from(groove < 0) + u32::from(high)) as usize;
                    FaceProv { origins: vec![FaceOrigin::Profile { segment }], change: Change::Generated }
                }
                direct::FaceRole::Crossing { indices, family, rising } => {
                    // The axis and flank bits apply to the cell containing
                    // this support, independent of stock traversal order.
                    const SIDE: u32 = 1024;
                    // Reserve [3,465,000,000, 3,481,777,216), between
                    // the tilted witness and the established planar slots.
                    const BASE: u32 = 3_465_000_000;
                    let pattern = match pattern {
                        Pattern::CrossRaised => 0,
                        Pattern::CrossRecessed => 1,
                        Pattern::DiamondRaised => 2,
                        Pattern::DiamondRecessed => 3,
                        _ => return Err(invalid("expected a crossing pattern for a direct planar flank")),
                    };
                    let ordinal = |i: i64| i.checked_add(i64::from(SIDE / 2)).and_then(|i| u32::try_from(i).ok()).filter(|&n| n < SIDE);
                    let [Some(row), Some(column)] = indices.map(ordinal) else {
                        return Err(invalid("Move the planar pattern origin closer to the target face."));
                    };
                    let cell = pattern * SIDE * SIDE + row * SIDE + column;
                    let segment = (BASE + 4 * cell + 2 * u32::from(family) + u32::from(rising)) as usize;
                    FaceProv { origins: vec![FaceOrigin::Profile { segment }], change: Change::Generated }
                }
                direct::FaceRole::Pocket { indices, flank } => {
                    const SIDE: u32 = 8192;
                    let ordinal = |i: i64| i.checked_add(i64::from(SIDE / 2)).and_then(|i| u32::try_from(i).ok()).filter(|&n| n < SIDE);
                    let (Some(row), Some(column)) = (ordinal(indices[0]), ordinal(indices[1])) else {
                        return Err(invalid("Move the planar pattern origin closer to the target face."));
                    };
                    let base = pattern_base.ok_or_else(|| invalid("unexpected pocket face in raised topology"))?;
                    let segment = (base + 4 * (row * SIDE + column) + flank) as usize;
                    FaceProv { origins: vec![FaceOrigin::Profile { segment }], change: Change::Generated }
                }
            })
        })
        .collect::<Result<Vec<_>>>()?;
    if matches!(stock.outline, Outline::Polygon { .. }) {
        let mut counts = std::collections::BTreeMap::new();
        for profile in &profiles {
            if let [FaceOrigin::Profile { segment }] = profile.origins.as_slice() {
                *counts.entry(*segment).or_insert(0_u32) += 1;
            }
        }
        for profile in &mut profiles {
            if let [FaceOrigin::Profile { segment }] = profile.origins.as_slice()
                && counts.get(segment).is_some_and(|&count| count > 1)
            {
                // A cutout can disconnect a physical flank. Only assign a
                // stable generated name when its source still has one face.
                profile.origins.clear();
            }
        }
    }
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
            if let (Some(a), Some(b)) = (origin(a), origin(b))
                && a != b
            {
                origins.push(EdgeOrigin::meet(a, b));
            }
        }
        edges.push(EdgeProv { faces, origins });
    }
    let bottom_edges = before.iter().enumerate().filter(|(_, e)| e.iter().all(|p| (frame.height(*p) - stock.low).abs() <= tol)).collect::<Vec<_>>();
    if bottom_edges.len() != stock.walls.len()
        || bottom_edges.iter().any(|(edge, _)| kept[*edge] != 1)
        || kept.iter().any(|&count| count > 1 || (matches!(stock.layout, Layout::Pockets(_)) && count != 1))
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
    let crossing_options = |depth, recessed| direct::crossed::Options {
        depth, bottom: stock.low, recessed, merge: true, tolerance: tolerance_record,
    };
    let built = match (&stock.layout, &stock.outline) {
        (Layout::Pockets(pockets), Outline::Rectangle(outline)) =>
            direct::build_pockets(*outline, pockets, stock.low, tolerance_record, crate::watch::cancelled),
        (Layout::Strips, Outline::Rectangle(outline)) =>
            direct::build(*outline, plan, stock.low, tolerance_record, crate::watch::cancelled),
        (Layout::Crossings { depth, recessed }, Outline::Rectangle(outline)) => direct::crossed::rectangle(
            *outline, plan, crossing_options(*depth, *recessed), crate::watch::cancelled,
        ),
        (Layout::Crossings { depth, recessed }, Outline::Polygon { outside, holes }) => direct::crossed::polygonal(
            outside, holes, plan, crossing_options(*depth, *recessed), crate::watch::cancelled,
        ),
        _ => return Err(invalid("this direct planar layout has an unsupported stock boundary")),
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
