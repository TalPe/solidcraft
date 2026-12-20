//! Exact sections for grouped cutting tools on the developed cylinder.

use cad_values::{Loop2, Region2, Seg2, Vec2};

use super::{Family, Plan, Refusal, Section, diagonal::polar};
use crate::det;

/// Maximum grooves in each certified crossing family.
pub const MAX_GROOVES: u32 = 24;

/// Maximum centerline intersections considered by the crossing construction.
pub const MAX_INTERSECTIONS: u64 = 400;

/// One angular cutter: two straight flanks and a circular overshoot.
/// Positive angular order goes from the first mouth to the second.
pub struct AngularCutter {
    /// First outer corner, root, and second outer corner.
    pub points: [[f64; 3]; 3],
    /// Ascending angular endpoints of the outer arc.
    pub limits: [f64; 2],
    /// Radius of the outer tool arc.
    pub radius: f64,
}

impl AngularCutter {
    /// A transverse tool suitable for an axial extrude.
    pub fn region(&self) -> Region2 {
        let [first, root, last] = self.points.map(|[x, y, _]| Vec2::new(x, y));
        Region2 {
            outer: Loop2 {
                segs: vec![
                    Seg2::Line { a: root, b: first },
                    Seg2::Arc {
                        center: Vec2::ZERO,
                        radius: self.radius,
                        start: self.limits[0],
                        sweep: self.limits[1] - self.limits[0],
                    },
                    Seg2::Line { a: last, b: root },
                ],
            },
            holes: Vec::new(),
        }
    }
}

/// Extend exactly the same two flank rays past the stock's crest. Refuse an
/// overshoot large enough to make neighboring cutters touch.
pub fn angular_cutter(
    plan: Plan,
    family: Family,
    index: u32,
    overshoot: f64,
) -> Result<AngularCutter, Refusal> {
    let Section::Angular {
        half_angle,
        sin_half,
        ..
    } = family.section
    else {
        return Err(Refusal::InvalidSize);
    };
    if index >= family.count || !(overshoot.is_finite() && overshoot > 0.0) {
        return Err(Refusal::InvalidSize);
    }
    let radius = plan.radius + overshoot;
    let delta = half_angle - det::asin(plan.root * sin_half / radius);
    if 2.0 * delta >= family.pitch / plan.radius {
        return Err(Refusal::Land);
    }
    let center = (family.phase + f64::from(index) * family.pitch) / plan.radius;
    let limits = [center - delta, center + delta];
    let z = plan.band[0];
    Ok(AngularCutter {
        points: [
            polar(radius, limits[0], z),
            polar(plan.root, center, z),
            polar(radius, limits[1], z),
        ],
        limits,
        radius,
    })
}

/// A revolved tool clipped to the selected axial band. Its longitudinal V
/// section uses the same radial depth rule as the mathematical planner.
pub fn ring_cutters(plan: Plan, family: Family, overshoot: f64) -> Result<Vec<Region2>, Refusal> {
    let Section::Ring {
        half_angle_tan: tangent,
    } = family.section
    else {
        return Err(Refusal::InvalidSize);
    };
    if !(overshoot.is_finite() && overshoot > 0.0) {
        return Err(Refusal::InvalidSize);
    }
    let outer = plan.radius + overshoot;
    let width = (outer - plan.root) * tangent;
    if 2.0 * width >= family.pitch {
        return Err(Refusal::Land);
    }
    let [lo, hi] = plan.band;
    // A ring may begin before its centre enters the band. One extra centre on
    // either side covers those clipped flanks without relying on the row count.
    let mut rings = Vec::new();
    for i in -1..=i64::from(family.count) {
        let center = lo + family.phase + i as f64 * family.pitch;
        let start = lo.max(center - width);
        let end = hi.min(center + width);
        if end <= start {
            continue;
        }
        let at = |z| Vec2::new((plan.root + f64::abs(z - center) / tangent).min(outer), z);
        let mut points = Vec::with_capacity(5);
        points.push(at(start));
        if start > center - width {
            points.push(Vec2::new(outer, start));
        }
        if end < center + width {
            points.push(Vec2::new(outer, end));
        }
        points.push(at(end));
        if start < center && center < end {
            points.push(Vec2::new(plan.root, center));
        }
        rings.push(Region2 {
            outer: Loop2::polygon(&points),
            holes: Vec::new(),
        });
    }
    Ok(rings)
}
