//! Piecewise-affine patches for direct planar Knurl.

mod stock_slabs;

use super::{Builder, FaceRole, Made, support_boundaries::coalesce};
use crate::{Error, Result};
use cad_geom::{knurl::planar::Plan, vec_geom::Vec2Geom};
use solidcore_record::{Vec2, Vec3};
use std::collections::BTreeMap;

#[derive(Clone, Copy)]
struct Affine {
    gradient: Vec2,
    constant: f64,
}

impl Affine {
    fn value(self, p: Vec2) -> f64 {
        self.gradient.dot(p) + self.constant
    }

    fn reversed(self) -> Self {
        Self { gradient: -self.gradient, constant: -self.constant }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Phase {
    Rising,
    Falling,
    Land,
}

#[derive(Clone, Copy)]
struct Interval {
    bounds: [f64; 2],
    field: Affine,
    groove: i64,
    phase: Phase,
}

fn invalid(reason: &'static str) -> Error {
    Error::Unsupported(reason)
}

fn clip(polygon: &[Vec2], support: Affine, tolerance: f64) -> Vec<Vec2> {
    let Some(&last) = polygon.last() else { return Vec::new() };
    let mut output: Vec<Vec2> = Vec::with_capacity(polygon.len() + 1);
    let mut a = last;
    let mut d = support.value(a);
    let cut = |distance: f64| if distance.abs() <= tolerance { 0. } else { distance };
    for &b in polygon {
        let next = support.value(b);
        let [left, right] = [cut(d), cut(next)];
        if left * right < 0. {
            output.push(a + (b - a) * (d / (d - next)));
        }
        if right >= 0. {
            output.push(b);
        }
        (a, d) = (b, next);
    }
    output
}

fn slice(polygon: &[Vec2], normal: Vec2, [lo, hi]: [f64; 2], tolerance: f64) -> Vec<Vec2> {
    let lower = clip(polygon, Affine { gradient: normal, constant: -lo }, tolerance);
    clip(&lower, Affine { gradient: -normal, constant: hi }, tolerance)
}

fn extent(polygon: &[Vec2], normal: Vec2) -> [f64; 2] {
    polygon.iter().map(|p| p.dot(normal)).fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], value| [lo.min(value), hi.max(value)])
}

fn blocks(plan: Plan, normal: Vec2, [lo, hi]: [f64; 2], depth: f64) -> Result<Vec<Interval>> {
    let pitch = plan.pitch();
    let half = plan.half_mouth();
    let slope = depth / half;
    let first = (lo / pitch).floor();
    let last = (hi / pitch).ceil();
    if !first.is_finite() || !last.is_finite() || first.abs() > 1e7 || last.abs() > 1e7 || last - first > 502.0 {
        return Err(invalid("The planar crossing range is too large. Increase the pitch or move the pattern origin closer to the center of the face."));
    }
    let zero = Affine { gradient: Vec2::ZERO, constant: 0. };
    let mut output = Vec::new();
    for groove in (first as i64 - 1)..=(last as i64 + 1) {
        let root = groove as f64 * pitch;
        let next = (groove + 1) as f64 * pitch;
        let fields = [
            Interval {
                bounds: [root - half, root],
                field: Affine { gradient: normal * slope, constant: slope * (half - root) },
                groove,
                phase: Phase::Rising,
            },
            Interval {
                bounds: [root, root + half],
                field: Affine { gradient: normal * (-slope), constant: slope * (half + root) },
                groove,
                phase: Phase::Falling,
            },
            Interval { bounds: [root + half, next - half], field: zero, groove, phase: Phase::Land },
        ];
        output.extend(fields.into_iter().filter(|interval| interval.bounds[0] < hi && interval.bounds[1] > lo));
    }
    Ok(output)
}

struct Vertices {
    grid: BTreeMap<[i64; 2], Vec<(Vec2, u32)>>,
    span: f64,
}

impl Vertices {
    fn share(&mut self, builder: &mut Builder, plan: Plan, p: Vec2) -> Result<u32> {
        let cells = [p.x, p.y].map(|value| (value / self.span).floor());
        if cells.into_iter().any(|coordinate| !coordinate.is_finite() || coordinate.abs() > 9e18) {
            return Err(invalid("the planar crossing vertex is outside the indexing range"));
        }
        let [x, y] = cells.map(|coordinate| coordinate as i64);
        let candidate = (x - 1..=x + 1).flat_map(|a| (y - 1..=y + 1).map(move |b| [a, b]));
        for location in candidate {
            if let Some(bucket) = self.grid.get(&location) {
                if let Some(&(_, id)) = bucket.iter().find(|(old, _)| p.dist(*old) <= self.span) {
                    return Ok(id);
                }
            }
        }
        let depth = plan.removal_at(p).map_err(|_| invalid("could not evaluate the crossing height"))?;
        let id = builder.vertex(Vec3::new(p.x, p.y, -depth))?;
        self.grid.entry([x, y]).or_default().push((p, id));
        Ok(id)
    }

    fn planar_points(&self) -> impl Iterator<Item = (Vec2, u32)> + '_ {
        self.grid.values().flatten().copied()
    }
}

fn area(polygon: &[Vec2]) -> f64 {
    polygon.windows(2).map(|pair| pair[0].x * pair[1].y - pair[0].y * pair[1].x).sum::<f64>()
        + polygon.last().zip(polygon.first()).map_or(0., |(a, b)| a.x * b.y - a.y * b.x)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Support {
    Land,
    Flank { indices: [i64; 2], family: u8, rising: bool },
}

type Patches = BTreeMap<Support, Vec<Vec<u32>>>;

fn collect_cap(
    builder: &mut Builder,
    vertices: &mut Vertices,
    plan: Plan,
    polygon: &[Vec2],
    tol: f64,
    support: Support,
    patches: &mut Patches,
) -> Result<()> {
    if polygon.len() < 3 || area(polygon) <= tol * tol {
        return Ok(());
    }
    let mut cycle = Vec::with_capacity(polygon.len());
    for &p in polygon {
        let id = vertices.share(builder, plan, p)?;
        if cycle.last() != Some(&id) {
            cycle.push(id);
        }
    }
    if cycle.first() == cycle.last() {
        cycle.pop();
    }
    if cycle.len() >= 3 {
        patches.entry(support).or_default().push(cycle);
    }
    Ok(())
}

fn build_caps(builder: &mut Builder, patches: Patches, merge: bool, cancelled: &mut impl FnMut() -> bool) -> Result<()> {
    for (support, cells) in patches {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let role = match support {
            Support::Land => FaceRole::Land,
            Support::Flank { indices, family, rising } => FaceRole::Crossing { indices, family, rising },
        };
        let points = |id| builder.at(id).ok().map(|point| Vec2::new(point.x, point.y));
        let regions = if merge { coalesce(&cells, points) } else { None };
        if let Some(regions) = regions {
            for region in regions {
                builder.face_with_holes(&region.outer, &region.holes, role)?;
            }
        } else {
            for cycle in cells {
                builder.face(&cycle, role)?;
            }
        }
    }
    Ok(())
}

/// Inputs for an exact full-face reconstruction on a prismatic stock.
#[derive(Clone, Copy)]
pub struct Options {
    /// V-groove depth below the original cap.
    pub depth: f64,
    /// Coordinate of the opposite cap in the local stock frame.
    pub bottom: f64,
    /// Whether removal is confined to the intersection of the two groove families.
    pub recessed: bool,
    /// Combine adjacent coplanar cells on the same validated relief support.
    pub merge: bool,
    /// Stock geometry tolerance used for the boundary and shared vertices.
    pub tolerance: f64,
}

/// Count candidate groove overlaps by clipping each first-family mouth strip
/// to the stock before projecting it across the second family.
pub fn crossing_candidates(stock: [Vec2; 4], plan: Plan, tolerance: f64) -> Result<u64> {
    let [Some(first_axis), Some(second_axis)] = plan.normals() else {
        return Err(invalid("two planar groove families are required"));
    };
    let limit = super::MAX_GROOVES;
    let project = |points: &[Vec2], axis: Vec2| {
        let [lo, hi] = extent(points, axis);
        plan.indices([lo - tolerance, hi + tolerance], limit)
            .map_err(|_| invalid("the crossing index is outside the permitted range"))
    };
    let Some([first, last]) = project(&stock, first_axis)? else { return Ok(0) };
    let mut crossings = 0;
    for index in first..=last {
        let at = index as f64 * plan.pitch();
        let half = plan.half_mouth() + tolerance;
        let strip = slice(&stock, first_axis, [at - half, at + half], tolerance);
        if strip.is_empty() {
            continue;
        }
        if let Some([start, end]) = project(&strip, second_axis)? {
            crossings += (end - start + 1) as u64;
        }
    }
    Ok(crossings)
}

/// Builds one direct rectangular candidate sharing all analytical flank edges.
pub fn rectangle(stock: [Vec2; 4], plan: Plan, options: Options, cancelled: impl FnMut() -> bool) -> Result<Made> {
    assemble(&stock, &[], &[stock], plan, options, cancelled)
}

/// Ordered line boundaries of one simple, closed stock cap.
pub fn straight_stock_loops(regions: &[solidcore_record::Region2], tolerance: f64) -> Option<Vec<Vec<Vec2>>> {
    use cad_geom::profile::Loop2Geom;
    use solidcore_record::{Loop2, Seg2};
    let [region] = regions else { return None };
    let loops = std::iter::once(&region.outer).chain(&region.holes);
    if loops.clone().map(|boundary| boundary.segs.len()).sum::<usize>() > 128
        || !cad_geom::simple_region::proven_simple(region, tolerance)
    {
        return None;
    }
    loops.enumerate().map(|(index, boundary): (usize, &Loop2)| {
        let segments = boundary.segs.iter().map(|segment| match *segment {
            Seg2::Line { a, b } => Some([a, b]),
            _ => None,
        }).collect::<Option<Vec<_>>>()?;
        if segments.iter().zip(segments.iter().cycle().skip(1)).any(|(one, next)| one[1] != next[0]) {
            return None;
        }
        let mut outline = segments.into_iter().map(|[start, _]| start).collect::<Vec<_>>();
        if (boundary.signed_area() > 0.) != (index == 0) {
            outline.reverse();
        }
        Some(outline)
    }).collect()
}

/// Builds a candidate on exact straight-edged stock with disjoint internal holes.
pub fn polygonal(
    outer: &[Vec2],
    holes: &[Vec<Vec2>],
    plan: Plan,
    options: Options,
    mut cancelled: impl FnMut() -> bool,
) -> Result<Made> {
    let cells = stock_slabs::partition(outer, holes, &mut cancelled)?;
    assemble(outer, holes, &cells, plan, options, cancelled)
}

fn assemble(
    outer: &[Vec2],
    holes: &[Vec<Vec2>],
    partition: &[impl AsRef<[Vec2]>],
    plan: Plan,
    options: Options,
    mut cancelled: impl FnMut() -> bool,
) -> Result<Made> {
    let Options { depth, bottom, tolerance, recessed, merge } = options;
    if !bottom.is_finite() || bottom >= -depth || !tolerance.is_finite() || tolerance <= 0. {
        return Err(invalid("the relief needs positive bottom clearance"));
    }
    let [Some(n), Some(m)] = plan.normals() else {
        return Err(invalid("two planar groove families are required"));
    };
    let [a, b] = [n, m].map(|axis| blocks(plan, axis, extent(outer, axis), depth));
    let [a, b] = [a?, b?];
    // Count the candidate cells reached by strips clipped to the stock.
    // The full Cartesian product includes cells outside rotated outlines.
    let mut remaining_cells = 90_000_usize;
    let mut builder = Builder::new(tolerance);
    let mut underneath = Vec::new();
    let loops = std::iter::once(outer).chain(holes.iter().map(Vec::as_slice)).collect::<Vec<_>>();
    for contour in &loops {
        underneath.push(contour.iter().map(|p| builder.vertex(Vec3::new(p.x, p.y, bottom))).collect::<Result<Vec<_>>>()?);
    }
    let mut bottom_loops = underneath.iter().map(|cycle| cycle.iter().rev().copied().collect::<Vec<_>>());
    let bottom_outer = bottom_loops.next().ok_or_else(|| invalid("missing planar bottom boundary"))?;
    builder.face_with_holes(&bottom_outer, &bottom_loops.collect::<Vec<_>>(), FaceRole::Bottom)?;
    let precision = tolerance * 0.05;
    let mut vertices = Vertices { grid: BTreeMap::new(), span: precision };
    let mut patches = Patches::new();
    // Adjacent opposite-family roots bound each complete Raised flank
    // component. In Recessed, the opposite mouth bounds its pocket instead.
    let support = |first: &Interval, second: &Interval, family: u8| {
        let [own, other] = if family == 0 { [first, second] } else { [second, first] };
        if own.phase == Phase::Land || (recessed && other.phase == Phase::Land) {
            return Support::Land;
        }
        let opposite = if !recessed && other.phase == Phase::Rising { other.groove - 1 } else { other.groove };
        let indices = if family == 0 { [own.groove, opposite] } else { [opposite, own.groove] };
        Support::Flank { indices, family, rising: own.phase == Phase::Rising }
    };
    for part in partition {
        for first in &a {
            if cancelled() {
                return Err(Error::Cancelled);
            }
            let strip = slice(part.as_ref(), n, first.bounds, precision);
            if strip.len() < 3 {
                continue;
            }
            let [lo, hi] = extent(&strip, m);
            let first_crossing = b.partition_point(|interval| interval.bounds[1] <= lo);
            let last_crossing = b.partition_point(|interval| interval.bounds[0] < hi);
            let candidates = b.get(first_crossing..last_crossing)
                .ok_or_else(|| invalid("The planar crossing interval is invalid."))?;
            remaining_cells = remaining_cells
                .checked_sub(candidates.len())
                .ok_or_else(|| invalid("The planar crossing arrangement is too dense. Increase the pitch or reduce the extent."))?;
            for second in candidates {
                let cell = slice(&strip, m, second.bounds, precision);
                let difference =
                    Affine { gradient: first.field.gradient - second.field.gradient, constant: first.field.constant - second.field.constant };
                let positive = cell.iter().any(|&p| difference.value(p) > precision);
                let negative = cell.iter().any(|&p| difference.value(p) < -precision);
                let first_support = support(first, second, 0);
                let second_support = support(first, second, 1);
                let [high, low] = if recessed { [second_support, first_support] } else { [first_support, second_support] };
                if positive && negative {
                    collect_cap(&mut builder, &mut vertices, plan, &clip(&cell, difference, precision), precision, high, &mut patches)?;
                    collect_cap(&mut builder, &mut vertices, plan, &clip(&cell, difference.reversed(), precision), precision, low, &mut patches)?;
                } else {
                    let winner = if negative { low } else { high };
                    collect_cap(&mut builder, &mut vertices, plan, &cell, precision, winner, &mut patches)?;
                }
            }
        }
    }
    if patches.is_empty() {
        return Err(invalid("the crossing arrangement does not cover the stock"));
    }
    build_caps(&mut builder, patches, merge, &mut cancelled)?;
    let mut wall_ordinal = 0;
    for (contour, bottom_cycle) in loops.iter().zip(&underneath) {
        for side in 0..contour.len() {
            let next = (side + 1) % contour.len();
            let a = contour[side];
            let direction = contour[next] - a;
            let axis = direction.normalized().ok_or_else(|| invalid("degenerate stock wall"))?;
            let width = direction.length();
            let mut top = Vec::new();
            for (p, id) in vertices.planar_points() {
                let delta = p - a;
                let distance = delta.dot(axis);
                let normal_distance = (delta - axis * distance).length();
                if normal_distance <= precision && (-precision..=width + precision).contains(&distance) {
                    top.push((distance, id));
                }
            }
            top.sort_by(|(a, _), (b, _)| b.total_cmp(a));
            if top.len() < 2 {
                return Err(invalid("the arrangement did not reach a stock wall"));
            }
            let mut wall = vec![bottom_cycle[side], bottom_cycle[next]];
            wall.extend(top.into_iter().map(|(_, id)| id));
            builder.face(&wall, FaceRole::Wall(wall_ordinal))?;
            wall_ordinal += 1;
        }
    }
    let mut solid = builder.complete()?;
    if merge {
        let mut used = vec![false; solid.record.vertices.len()];
        for edge in &solid.record.edges {
            for vertex in edge.vertices {
                *used.get_mut(vertex as usize).ok_or_else(|| invalid("the merged cap lost a shared vertex"))? = true;
            }
        }
        let mut next = 0_u32;
        let mut remap = Vec::with_capacity(used.len());
        solid.record.vertices.retain(|_| {
            let retain = used[remap.len()];
            remap.push(next);
            next += u32::from(retain);
            retain
        });
        for edge in &mut solid.record.edges {
            edge.vertices = edge.vertices.map(|vertex| remap[vertex as usize]);
        }
    }
    // Both polarities use the same subdivision. Heights come from the
    // corresponding mathematical Plan and differ at each crossing.
    Ok(solid)
}
