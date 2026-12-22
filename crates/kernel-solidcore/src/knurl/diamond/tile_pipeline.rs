// SPDX-License-Identifier: Apache-2.0
//! In-memory Diamond sector pipeline for qualification against the saved witnesses.

use super::indexed_sewing::{FaceSlot, Glue, Sewn};
use crate as kernel;
use cad_geom::{
    Aabb3,
    det::DetMath,
    knurl::diamond::periodic_layout::{self, Clip, Layout},
    knurl::{Family, Input, Pattern, Plan, crossing},
    plane_geom::PlaneGeom,
    vec_geom::Vec3Geom,
};
use kernel::{Body, BoolOp};
use solidcore_ops::sweep::{Curve, ScrewSweepOptions, ScrewWalls};
use solidcore_record::{Loop2, Plane, Region2, Seg2, Vec2, Vec3};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

#[derive(Clone, Copy, Debug)]
pub enum Source {
    Tile(FaceSlot),
    Collar { upper: bool },
}

pub struct PeriodicBand {
    pub body: Body,
    pub sources: Vec<Vec<Source>>,
    pub bounds: Aabb3,
}

fn one(mut parts: Vec<Body>) -> Result<Body> {
    if parts.len() != 1 {
        return Err("expected one solid component".into());
    }
    parts.pop().ok_or_else(|| "missing solid".into())
}

fn sector(radius: f64, from: f64, step: f64) -> Region2 {
    let point = |angle: f64| {
        let (s, c) = angle.det_sin_cos();
        Vec2::new(radius * c, radius * s)
    };
    let a = point(from);
    let b = point(from + step);
    Region2 {
        outer: Loop2 {
            segs: vec![
                Seg2::Line { a: Vec2::ZERO, b: a },
                Seg2::Arc { center: Vec2::ZERO, radius, start: from, sweep: step },
                Seg2::Line { a: b, b: Vec2::ZERO },
            ],
        },
        holes: Vec::new(),
    }
}

fn stock_sector(domain: &Region2, [start, end]: [f64; 2]) -> Result<Body> {
    let xy = Plane::new(Vec3::ZERO, Vec3::X, Vec3::Y).ok_or("stock sector plane")?;
    one(kernel::extrude(&xy, std::slice::from_ref(domain), start, end)?)
}

fn tool_family(plan: Plan, family: Family, clearance: f64, cancelled: &mut impl FnMut() -> bool) -> Result<Body> {
    let slope = family.slope().ok_or("expected helical family")?;
    let lead = family.lead().ok_or("expected nonzero helix lead")?;
    let count = i64::from(family.count());
    let mut starts = (-3_i64..=3).map(|i| i.rem_euclid(count) as u32).collect::<Vec<_>>();
    starts.sort_unstable();
    starts.dedup();
    let mut tools = Vec::new();
    for index in starts {
        if cancelled() {
            return Err("periodic knurl cancelled".into());
        }
        let section = crossing::angular_cutter(plan, family, index, clearance)?;
        let [one, root, last] = section.points;
        let profile = [
            Curve::Line { start: root, end: one },
            Curve::Arc {
                center: [0., 0., 0.],
                axis: [0., 0., 1.],
                reference: [1., 0., 0.],
                radius: section.radius,
                start: section.limits[0],
                end: section.limits[1],
            },
            Curve::Line { start: last, end: root },
        ];
        let hand = slope.signum();
        let swept = solidcore_ops::sweep::screw_sweep_with(
            &profile,
            [0., 0., 0.],
            [0., 0., hand],
            hand * lead,
            plan.band()[1] / lead,
            &ScrewSweepOptions { law: None, tolerance: 1e-6, walls: ScrewWalls::Joined },
        )?;
        tools.push(Body::from_record(swept.to_record()?.0)?);
    }
    kernel::join_apart(&tools)?.ok_or_else(|| "periodic groove tools overlap".into())
}

fn clip(tile: &Body, clip: Clip) -> Result<Body> {
    let plane = Plane::new(Vec3::new(0., 0., clip.plane), Vec3::X, Vec3::Y).ok_or("row end plane")?;
    let parts = kernel::split_by_plane(tile, &plane)?;
    let mut candidates = Vec::new();
    for part in parts {
        let bounds = part.exact_bounds()?;
        candidates.push((bounds.min.z, part));
    }
    if candidates.len() != 2 {
        return Err("the row did not split into two solids".into());
    }
    candidates.sort_by(|a, b| a.0.total_cmp(&b.0));
    candidates.into_iter().nth(usize::from(clip.keep_upper)).map(|part| part.1).ok_or_else(|| "missing clipped row".into())
}

fn skin(tile: &Body, bottom: bool, top: bool, tolerance: f64) -> Result<Body> {
    let bounds = tile.exact_bounds()?;
    let remove = (0..tile.face_count())
        .filter(|&index| {
            tile.planar_face(index).is_some_and(|face| {
                let n = face.normal();
                (n.z.abs() < 1e-8 && face.origin.dot(n).abs() < tolerance)
                    || (!bottom && n.z < -0.999999 && (face.origin.z - bounds.min.z).abs() < tolerance)
                    || (!top && n.z > 0.999999 && (face.origin.z - bounds.max.z).abs() < tolerance)
            })
        })
        .collect::<Vec<_>>();
    if remove.len() < 2 {
        return Err("could not identify both exact radial seams".into());
    }
    Ok(kernel::remove_faces(tile, &remove)?)
}

fn pose(frame: Plane, angle: f64, shift: f64) -> [[f64; 4]; 4] {
    let (sin, cos) = angle.det_sin_cos();
    let n = frame.normal();
    solidcore_ops::affine::from_frame(frame.origin + n * shift, [frame.x * cos + frame.y * sin, frame.y * cos - frame.x * sin, n])
}

/// Exact bounds of the union of rows. Each whole tile is measured only at its
/// first station, then translated to the last station along the same world axis.
fn repeated_bounds(runs: &[Row], layout: Layout, frame: Plane, tolerance: f64, cancelled: &mut impl FnMut() -> bool) -> Result<Aabb3> {
    let mut placed = Aabb3::EMPTY;
    let xyz = |p: Vec3| [p.x, p.y, p.z];
    let covered = |box_: Aabb3, outer: Aabb3| {
        xyz(box_.min).into_iter().zip(xyz(outer.min)).all(|(a, b)| a >= b) && xyz(box_.max).into_iter().zip(xyz(outer.max)).all(|(a, b)| a <= b)
    };
    let padding = Vec3::new(tolerance, tolerance, tolerance);
    for row in runs {
        let local = row.tile.exact_bounds()?;
        let delta = frame.normal() * (f64::from(row.count.saturating_sub(1)) * layout.whole.period);
        let translated = |b: Aabb3| Aabb3 { min: b.min + delta, max: b.max + delta };
        for index in 0..layout.sectors {
            if cancelled() {
                return Err("periodic knurl cancelled".into());
            }
            let angle = f64::from(index) * layout.angular_step;
            let transform = pose(frame, angle, row.first);
            let (lo, hi) = solidcore_ops::affine::transformed_box(&transform, xyz(local.min), xyz(local.max))?;
            let outer = Aabb3 { min: Vec3::from(lo) - padding, max: Vec3::from(hi) + padding };
            if covered(outer.union(&translated(outer)), placed) {
                continue;
            }
            let bounds = kernel::transform_matrix(&row.tile, transform)?.exact_bounds()?;
            placed = placed.union(&bounds).union(&translated(bounds));
        }
    }
    if placed.is_empty() {
        return Err("missing tight box for periodic rows".into());
    }
    Ok(placed)
}

#[derive(Clone)]
struct Row {
    tile: Body,
    first: f64,
    count: u32,
}

const STUB: f64 = cad_geom::knurl::diamond::COLLAR_OVERLAP;

fn stub_ends(rows: &mut Vec<Row>, domain: &Region2, collars: [f64; 2], end: f64, period: f64) -> Result<()> {
    if collars[0] != 0.0 {
        let mut low = rows.first().cloned().ok_or("missing first Diamond row")?;
        if low.count > 1 {
            rows[0].count -= 1;
            rows[0].first += period;
            low.count = 1;
            rows.insert(0, low);
        }
        let low = rows.first_mut().ok_or("missing first Diamond end")?;
        let stub = stock_sector(domain, [-STUB - low.first, -low.first])?;
        low.tile = kernel::union_all(&[&low.tile, &stub])?;
    }
    if collars[1] != 0.0 {
        let mut high = rows.last().cloned().ok_or("missing last Diamond row")?;
        if high.count > 1 {
            rows.last_mut().ok_or("missing last Diamond row")?.count -= 1;
            high.first += f64::from(high.count - 1) * period;
            high.count = 1;
            rows.push(high);
        }
        let high = rows.last_mut().ok_or("missing last Diamond end")?;
        let stub = stock_sector(domain, [end - high.first, end + STUB - high.first])?;
        high.tile = kernel::union_all(&[&high.tile, &stub])?;
    }
    Ok(())
}

fn align_extension(shared: f64, radius: f64, station: f64, thickness: f64, assembled: &Body, tolerance: f64) -> Result<Body> {
    use std::f64::consts::TAU;
    let cylinder = kernel::cylinder(Vec3::new(0., 0., station), Vec3::Z, radius, thickness)?;
    let cap = (0..cylinder.edge_count())
        .find_map(|edge| {
            if !matches!(cylinder.edge_curve_kind(edge), kernel::EdgeCurveKind::Circle { radius:r, span, .. }
            if (r-radius).abs() <= tolerance && (span.abs()-TAU).abs()*r <= tolerance)
            {
                return None;
            }
            let curve = cylinder.edge_curve(edge)?;
            let point = curve.point(curve.interval()[0])?;
            ((point.z - shared).abs() <= tolerance).then_some(point.y.det_atan2(point.x))
        })
        .ok_or("missing full collar circle")?;
    let mut breaks = assembled
        .record()
        .vertices
        .iter()
        .filter_map(|v| {
            let [x, y, z] = v.point;
            ((z - shared).abs() <= tolerance && (x.det_hypot(y) - radius).abs() <= tolerance).then(|| y.det_atan2(x).rem_euclid(TAU))
        })
        .collect::<Vec<_>>();
    breaks.sort_by(f64::total_cmp);
    breaks.dedup_by(|a, b| (*a - *b).abs() <= tolerance / radius);
    breaks.push(breaks.first().ok_or("missing periodic collar breakpoints")? + TAU);
    let largest = breaks.windows(2).max_by(|a, b| (a[1] - a[0]).total_cmp(&(b[1] - b[0]))).ok_or("missing clear collar seam interval")?;
    if (largest[1] - largest[0]) * radius * 0.5 <= tolerance {
        return Err("the collar has no clear seam interval".into());
    }
    Ok(kernel::transform(&cylinder, Vec3::ZERO, Vec3::ZERO, Vec3::Z, 0.5 * (largest[0] + largest[1]) - cap)?)
}

fn extend(sewn: Sewn, radius: f64, height: f64, collars: [f64; 2], tolerance: f64) -> Result<(Body, Vec<Vec<Source>>, Vec<Body>)> {
    use kernel::history::FaceOrigin;
    if collars == [0., 0.] {
        return Ok((sewn.body, sewn.face_slots.into_iter().map(|slot| vec![Source::Tile(slot)]).collect(), Vec::new()));
    }
    let mut extensions = Vec::new();
    let mut ends = Vec::new();
    for (end, extra) in collars.into_iter().enumerate() {
        if extra == 0. {
            continue;
        }
        let boundary = if end == 0 { -STUB } else { height + STUB };
        let base = if end == 0 { -extra } else { boundary };
        extensions.push(align_extension(boundary, radius, base, extra - STUB, &sewn.body, tolerance)?);
        ends.push(end == 1);
    }
    let operands = std::iter::once(&sewn.body).chain(extensions.iter()).collect::<Vec<_>>();
    let joined = kernel::union_all(&operands)?;
    let history = joined.history().ok_or("the union lost exact collar and tile ancestry")?;
    let mut sources = Vec::with_capacity(history.faces.len());
    for face in &history.faces {
        let mut traced = Vec::new();
        for origin in &face.origins {
            let FaceOrigin::Face { operand, face } = *origin else {
                continue;
            };
            let source = if operand == 0 {
                Source::Tile(*sewn.face_slots.get(face).ok_or("lost tile ancestry")?)
            } else {
                Source::Collar { upper: *ends.get(operand - 1).ok_or("unknown collar ancestor")? }
            };
            traced.push(source);
        }
        if traced.is_empty() {
            return Err("a collar result face lost all source ownership".into());
        }
        sources.push(traced);
    }
    Ok((joined, sources, extensions))
}

pub struct Geometry {
    pub pattern: Pattern,
    pub radius: f64,
    pub requested_pitch: f64,
    pub depth: f64,
    pub included: f64,
    pub helix: f64,
    pub height: f64,
    pub collars: [f64; 2],
    pub tolerance: f64,
}

/// Both polarities use the same angular and axial periods. The Recessed
/// quarter-phase variant is a candidate that still needs production qualification.
pub fn candidate(request: Geometry, frame: Plane, mut cancelled: impl FnMut() -> bool) -> Result<PeriodicBand> {
    let Geometry { pattern, radius, requested_pitch, depth, included, helix, height, collars, tolerance } = request;
    let recessed = match pattern {
        Pattern::DiamondRaised => false,
        Pattern::DiamondRecessed => true,
        _ => return Err("expected a Diamond pattern".into()),
    };
    if collars.into_iter().any(|length| !length.is_finite() || (length != 0. && length <= STUB + tolerance)) {
        return Err("the proposed cylindrical collar is too short for the qualified extension method".into());
    }
    let phase = if recessed { 0.25 } else { 0. };
    let fit = cad_geom::knurl::fit_pitch(radius, requested_pitch, helix)?;
    let layout = periodic_layout::layout(fit.count, radius, helix.det_tan(), height, phase, tolerance, cad_geom::knurl::diamond::MAX_TILES as u32)
        .ok_or("band extent or density exceeds the qualified Diamond tile layout")?;
    let domain = sector(radius, (phase - 0.5) * layout.angular_step, layout.angular_step);
    let planning_height = 3.0 * layout.whole.period;
    let plan = Plan::new(Input {
        pattern,
        radius,
        height: planning_height,
        pitch: requested_pitch,
        depth,
        angle: included,
        helix_angle: Some(helix),
        offset: 0.,
        length: planning_height,
        phase: 0.,
        protected_radius: 0.,
        tolerance,
        max_grooves: 500,
        max_intersections: u64::MAX,
    })?;
    let [Some(a), Some(b)] = plan.families() else {
        return Err("missing two helical families".into());
    };
    let seed = solidcraft_profile::span("kernel", "knurl.diamond.seed");
    let tile = stock_sector(&domain, layout.seed)?;
    let a = tool_family(plan, a, 4.0 * tolerance, &mut cancelled)?;
    let b = tool_family(plan, b, 6.0 * tolerance, &mut cancelled)?;
    let boolean = |x, y, op| kernel::boolean(x, y, op)?.ok_or(kernel::KernelError::Failed("empty periodic tile".into()));
    let whole = if recessed {
        boolean(&tile, &boolean(&a, &b, BoolOp::Intersect)?, BoolOp::Cut)?
    } else {
        boolean(&boolean(&tile, &a, BoolOp::Cut)?, &b, BoolOp::Cut)?
    };
    let tile_check = kernel::validity::knurl_validity(&whole)?;
    if !tile_check.ok() || !matches!(tile_check.smlib, Some(kernel::SmlibCheck::Valid)) || whole.lumps()?.len() != 1 {
        return Err("a Diamond seed failed mandatory validation".into());
    }
    let mut rows = Vec::new();
    if let Some(end) = layout.leading {
        rows.push(Row { tile: clip(&whole, end)?, first: end.shift, count: 1 });
    }
    rows.push(Row { tile: whole.clone(), first: layout.whole.first, count: layout.whole.count });
    if let Some(end) = layout.trailing {
        rows.push(Row { tile: clip(&whole, end)?, first: end.shift, count: 1 });
    }
    stub_ends(&mut rows, &domain, collars, height, layout.whole.period)?;
    drop(seed);
    let bounds_pass = solidcraft_profile::span("kernel", "knurl.diamond.bounds");
    let mut bounds = repeated_bounds(&rows, layout, frame, tolerance, &mut cancelled)?;
    drop(bounds_pass);
    let assembly = solidcraft_profile::span("kernel", "knurl.diamond.assemble");
    let row_count: u32 = rows.iter().map(|row| row.count).sum();
    let mut row_index = 0;
    let mut glue = Glue::new(tolerance, 1e-6_f64.min(tolerance));
    // Sew in the local cylinder chart. World poses need not preserve the
    // seam's coordinate-scale error budget through every intermediate piece.
    let local = Plane::new(Vec3::ZERO, Vec3::X, Vec3::Y).ok_or("local cylinder chart")?;
    for row in rows {
        let mut skins = [None, None, None, None];
        for index in 0..row.count {
            let start = row_index == 0;
            let end = row_index + 1 == row_count;
            let key = usize::from(start) + 2 * usize::from(end);
            if skins[key].is_none() {
                let open = skin(&row.tile, start, end, tolerance)?;
                let flanks = if recessed {
                    vec![None; open.face_count()]
                } else {
                    (0..open.face_count())
                        .map(|face| {
                            super::raised_roles::flank(&open, face, layout.sectors, radius, radius - depth, helix.det_tan(), tolerance)?
                                .map(|flank| flank.slot().ok_or_else(|| format!("unexpected exact Raised flank role {flank:?}").into()))
                                .transpose()
                        })
                        .collect::<Result<Vec<_>>>()?
                };
                let mut unique = std::collections::BTreeSet::new();
                if flanks.iter().flatten().any(|slot| !unique.insert(slot)) {
                    return Err("two faces share the same exact Raised flank and opposite cell".into());
                }
                skins[key] = Some((open, flanks));
            }
            let (row_skin, flanks) = skins[key].as_ref().ok_or("missing open row")?;
            let z = row.first + f64::from(index) * layout.whole.period;
            for sector in 0..layout.sectors {
                if cancelled() {
                    return Err("periodic knurl cancelled".into());
                }
                let angle = f64::from(sector) * layout.angular_step;
                let piece = kernel::transform_matrix(row_skin, pose(local, angle, z))?;
                glue.add(&piece, sector, row_index, flanks)?;
            }
            row_index += 1;
        }
    }
    let sewn = glue.finish()?;
    let (joined, sources, extensions) = extend(sewn, radius, height, collars, tolerance)?;
    let placement = pose(frame, 0., 0.);
    for extension in extensions {
        bounds = bounds.union(&kernel::transform_matrix(&extension, placement)?.exact_bounds()?);
    }
    let body = kernel::transform_matrix(&joined, placement)?;
    drop(assembly);
    let validation = solidcraft_profile::span("kernel", "knurl.validate");
    let check = kernel::validity::knurl_validity(&body)?;
    if !check.ok() || !matches!(check.smlib, Some(kernel::SmlibCheck::Valid)) || body.lumps()?.len() != 1 {
        return Err("the assembled Diamond body failed mandatory validation".into());
    }
    drop(validation);
    Ok(PeriodicBand { body, sources, bounds })
}
