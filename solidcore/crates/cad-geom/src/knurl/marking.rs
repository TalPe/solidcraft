//! Schematic centerlines and pockets for display. Samples lie on the crest
//! cylinder and are never used for modeling, selection, or export.

use cad_values::Vec3;

use super::{CylinderChart, Pattern, Plan};
use crate::vec_geom::Vec3Geom;

/// Evaluate line segments for one cosmetic band, within a display work budget.
pub fn segments(plan: Plan, chart: CylinderChart, limit: usize) -> Vec<[Vec3; 2]> {
    let mut strokes = Vec::new();
    let [lo, hi] = plan.band;
    let length = hi - lo;
    let mut line = |a: [f64; 2], b: [f64; 2], pieces: usize| {
        let (a, b) = if a[1] <= b[1] { (a, b) } else { (b, a) };
        if b[1] < lo || hi < a[1] {
            return;
        }
        let dz = b[1] - a[1];
        let [start, end] = if dz > 0.0 {
            [(lo.max(a[1]) - a[1]) / dz, (hi.min(b[1]) - a[1]) / dz]
        } else {
            [0.0, 1.0]
        };
        if end <= start {
            return;
        }
        let at = |i| {
            let t = start + (end - start) * i as f64 / pieces as f64;
            chart
                .to_world(a[0] + t * (b[0] - a[0]), a[1] + t * dz, plan.radius)
                .ok()
        };
        for i in 0..pieces {
            if strokes.len() >= limit {
                break;
            }
            if let (Some(a), Some(b)) = (at(i), at(i + 1)) {
                strokes.push([a, b]);
            }
        }
    };
    if matches!(
        plan.pattern,
        Pattern::DiamondRecessed | Pattern::CrossRecessed
    ) {
        let Some(second) = plan.second else {
            return strokes;
        };
        let stride = (plan.crossings as usize)
            .div_ceil((limit / 12).max(1))
            .max(1);
        for i in (0..plan.crossings).step_by(stride) {
            let Some([x, z]) = plan.intersection(i) else {
                break;
            };
            let a = plan.first.half_width;
            let b = second.half_width;
            let points = if let Some(slope) = second.slope() {
                let slope = slope.abs();
                let point = |first: f64, second: f64| {
                    [
                        x + (first + second) * 0.5,
                        z + (first - second) / (2.0 * slope),
                    ]
                };
                [point(-a, -b), point(a, -b), point(a, b), point(-a, b)]
            } else {
                [
                    [x - a, z - b],
                    [x + a, z - b],
                    [x + a, z + b],
                    [x - a, z + b],
                ]
            };
            for (&a, &b) in points.iter().zip(points.iter().cycle().skip(1)) {
                line(a, b, 3);
            }
        }
    } else {
        let family_budget = limit / (1 + usize::from(plan.second.is_some()));
        if family_budget == 0 {
            return strokes;
        }
        for family in plan.families().into_iter().flatten() {
            if let Some(slope) = family.slope() {
                let drift = slope * length;
                let samples = ((drift.abs() / plan.radius / 0.035)
                    .max(length)
                    .ceil()
                    .clamp(1.0, 512.0) as usize)
                    .min(family_budget);
                let stride = (family.count as usize)
                    .div_ceil((family_budget / samples).max(1))
                    .max(1);
                for index in (0..family.count).step_by(stride) {
                    let x = family.phase + f64::from(index) * family.pitch;
                    line([x, lo], [x + drift, hi], samples);
                }
            } else {
                let samples = 128.min(family_budget);
                let stride = (family.count as usize)
                    .div_ceil((family_budget / samples).max(1))
                    .max(1);
                for index in (0..family.count).step_by(stride) {
                    let z = lo + family.phase + f64::from(index) * family.pitch;
                    line([0.0, z], [plan.circumference, z], samples);
                }
            }
        }
    }
    strokes
}

/// Radial projection of a crest point onto the current display surface.
pub fn display_ray(axis_point: Vec3, axis: Vec3, radius: f64, p: Vec3) -> Option<(Vec3, Vec3)> {
    let offset = p - axis_point;
    let outward = (offset - axis * offset.dot(axis)).normalized()?;
    let clearance = (radius * 1e-4).max(1e-5);
    Some((p + outward * clearance, -outward))
}

/// Match an exact cylindrical surface to the intended cosmetic carrier.
pub fn same_cylinder(
    [origin, axis]: [Vec3; 2],
    radius: f64,
    [other_origin, other_axis]: [Vec3; 2],
    other_radius: f64,
    tolerance: f64,
) -> bool {
    let offset = other_origin - origin;
    axis.dot(other_axis).abs() >= 1.0 - 1e-8
        && (offset - axis * offset.dot(axis)).len() <= tolerance
        && (radius - other_radius).abs() <= tolerance
}
