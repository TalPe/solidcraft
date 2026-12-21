// SPDX-License-Identifier: Apache-2.0

//! Bounded, exact prismatic tools for a planar Knurl. Each family is built
//! from disjoint straight sweeps. The stock and history stay in the adapter.

use std::f64::consts::TAU;

use cad_geom::knurl::planar::Plan;
use cad_geom::plane_geom::PlaneGeom;
use cad_geom::vec_geom::Vec2Geom;
use solidcore_record::{Loop2, Plane, Region2, Seg2, Vec2};

use crate::{Error, Result, prism::region_extent_along};

/// Qualified maximum number of candidate grooves in one planar family.
pub const MAX_STARTS: u32 = 100;
/// Qualified work limit for the two grouped Raised cuts.
pub const MAX_RAISED_CELLS: u64 = 1_800;
/// Qualified work limit for intersecting the Recessed cutter families.
pub const MAX_RECESSED_CELLS: u64 = 512;

/// A group of parallel, independently tagged V-groove sections.
pub struct ToolFamily {
    /// V-profile chart, normal to the groove direction.
    pub plane: Plane,
    /// Sweep stations that overrun the target in both directions.
    pub extent: [f64; 2],
    /// V-profiles paired with their signed, stable groove indices.
    pub profiles: Vec<(i64, Region2)>,
}

fn refused(reason: &'static str) -> Error {
    Error::Unsupported(reason)
}

/// Recover a whole circle from a connected, monotone arc chain on one exact
/// carrier. A native circular trim can have more than one seam segment.
pub fn full_circle(boundary: &Loop2, tolerance: f64) -> Option<Seg2> {
    let Seg2::Arc { center, radius, start, sweep } = *boundary.segs.first()? else {
        return None;
    };
    if !center.is_finite() || !radius.is_finite() || !start.is_finite()
        || !tolerance.is_finite() || tolerance <= 0.0 || radius <= tolerance
    {
        return None;
    }
    // Bound phase error both in angle and on the actual carrier radius.
    let angular_tolerance = 1e-12_f64.min(tolerance / radius);
    let sense = sweep.signum();
    let phase_gap = |a: f64, b: f64| {
        let delta = (a.rem_euclid(TAU) - b.rem_euclid(TAU)).abs();
        delta.min(TAU - delta)
    };
    let mut end = start;
    let mut angle = 0.0;
    for &segment in &boundary.segs {
        let Seg2::Arc { center: at, radius: r, start: from, sweep: span } = segment else {
            return None;
        };
        if at != center || r != radius || !from.is_finite() || !span.is_finite()
            || !(0.0 < span.abs() && span.abs() <= TAU)
            || span.signum() != sense || phase_gap(from, end) > angular_tolerance
        {
            return None;
        }
        angle += span;
        end = from.rem_euclid(TAU) + span;
    }
    ((angle.abs() - TAU).abs() <= angular_tolerance && phase_gap(start, end) <= angular_tolerance)
        .then_some(Seg2::Arc { center, radius, start, sweep: sense * TAU })
}

fn bounds(regions: &[Region2], along: Vec2, tolerance: f64) -> Result<[f64; 2]> {
    let mut interval = [f64::INFINITY, f64::NEG_INFINITY];
    for region in regions {
        let (low, high) = region_extent_along(region, along, tolerance)
            .ok_or_else(|| refused("The planar trim has no exact projected extent"))?;
        interval = [interval[0].min(low), interval[1].max(high)];
    }
    if interval[1] - interval[0] <= tolerance || !interval.into_iter().all(f64::is_finite) {
        return Err(refused("The planar trim has no usable extent"));
    }
    Ok(interval)
}

/// Count the groove intervals that can enter the exact planar domain.
pub fn counts(plan: Plan, regions: &[Region2], tolerance: f64) -> Result<Vec<u32>> {
    plan.normals()
        .into_iter()
        .flatten()
        .map(|normal| {
            let extent = bounds(regions, normal, tolerance)?;
            let ids = plan
                .indices(extent, u32::MAX)
                .map_err(|_| refused("The planar groove indices are out of range"))?;
            ids.map_or(Ok(0), |[first, last]| {
                u32::try_from(last - first + 1)
                    .map_err(|_| refused("The planar groove count is out of range"))
            })
        })
        .collect()
}

/// Construct one family, including an overrun outside the stock's open face.
pub fn family(
    plan: Plan,
    normal: Vec2,
    frame: Plane,
    regions: &[Region2],
    depth: f64,
    clearance: f64,
    tolerance: f64,
) -> Result<ToolFamily> {
    let stations = bounds(regions, normal, tolerance)?;
    let indices = plan
        .indices(stations, MAX_STARTS)
        .map_err(|_| refused("The planar groove count exceeds the qualified limit"))?;
    let [first, last] =
        indices.ok_or_else(|| refused("No groove reaches the selected planar region"))?;
    let [low, high] = bounds(regions, -normal.perp(), tolerance)?;
    let plane = Plane::new(frame.origin, frame.dir_to_world(normal), frame.normal())
        .ok_or_else(|| refused("Invalid planar tool chart"))?;
    let mouth = plan.half_mouth() * (1.0 + clearance / depth);
    if !mouth.is_finite() || plan.pitch() - 2.0 * mouth <= tolerance {
        return Err(refused(
            "Leave more land between planar grooves. Increase pitch or reduce depth.",
        ));
    }
    let profiles = (first..=last)
        .map(|index| {
            let centre = index as f64 * plan.pitch();
            let profile = Region2 {
                outer: Loop2::polygon(&[
                    Vec2::new(centre, -depth),
                    Vec2::new(centre + mouth, clearance),
                    Vec2::new(centre - mouth, clearance),
                ]),
                holes: Vec::new(),
            };
            (index, profile)
        })
        .collect();
    Ok(ToolFamily {
        plane,
        extent: [low - clearance, high + clearance],
        profiles,
    })
}

/// Half-open scanline spans for drawing a line-and-arc trim. Each span has
/// two texels: y bounds and kind, then line x endpoints or arc center/radius.
pub fn relief_mask(regions: &[Region2]) -> Result<Vec<[[f32; 4]; 2]>> {
    use solidcore_record::Seg2;
    use std::f64::consts::{FRAC_PI_2, TAU};

    let mut mask = Vec::new();
    for region in regions {
        for contour in std::iter::once(&region.outer).chain(&region.holes) {
            for &segment in &contour.segs {
                match segment {
                    Seg2::Line { mut a, mut b } => {
                        if b.y < a.y {
                            std::mem::swap(&mut a, &mut b);
                        }
                        if (a.y as f32) < b.y as f32 {
                            mask.push([[a.y as f32, b.y as f32, 0., 0.], [a.x as f32, b.x as f32, 0., 0.]]);
                        }
                    }
                    Seg2::Arc { center, radius, start, sweep } if sweep.abs() <= TAU + 1e-12 => {
                        let start = start.rem_euclid(TAU);
                        let end = start + sweep;
                        let [lower, upper] = [start.min(end), start.max(end)];
                        let mut cuts = vec![lower, upper];
                        cuts.extend((-4..=8).map(|k| f64::from(k) * FRAC_PI_2).filter(|&x| lower < x && x < upper));
                        cuts.sort_by(f64::total_cmp);
                        for interval in cuts.windows(2) {
                            let [left, right] = [interval[0], interval[1]];
                            let y = [left, right].map(|angle| (center.y + radius * cad_geom::det::sin(angle)) as f32);
                            let [lo, hi] = [y[0].min(y[1]), y[0].max(y[1])];
                            if lo < hi {
                                let branch = cad_geom::det::cos((left + right) * 0.5).signum() as f32;
                                mask.push([[lo, hi, branch, 0.], [center.x as f32, center.y as f32, radius as f32, 0.]]);
                            }
                        }
                    }
                    _ => return Err(refused("A cosmetic inset requires straight or circular trim segments.")),
                }
            }
        }
    }
    if mask.is_empty() || mask.iter().flatten().flatten().any(|value| !value.is_finite()) {
        return Err(refused("The boundary offset cannot be displayed at these coordinates."));
    }
    Ok(mask)
}


#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn split_circles_require_one_exact_carrier_and_a_closed_ordered_turn() {
        let center = Vec2::new(12.0, 15.0);
        let arc = |radius, start, sweep| Seg2::Arc { center, radius, start, sweep };
        let tolerance = 1e-7;
        for (start, other, sweep) in [
            (0.6131 - PI, 0.6131, PI),
            (PI, 0.0, -PI),
        ] {
            let boundary = Loop2 { segs: vec![arc(29.0, start, sweep), arc(29.0, other, sweep)] };
            assert_eq!(full_circle(&boundary, tolerance), Some(arc(29.0, start, 2.0 * sweep)));
        }
        for arcs in [
            [arc(29.0, 0.0, PI), arc(29.1, PI, PI)],
            [arc(29.0, 0.0, PI), arc(29.0, PI + 1e-5, PI)],
            [arc(29.0, 0.0, PI), arc(29.0, PI, -PI)],
            [arc(29.0, 0.0, PI), arc(29.0, 0.0, PI)],
        ] {
            assert_eq!(full_circle(&Loop2 { segs: arcs.into() }, tolerance), None);
        }
    }
}
