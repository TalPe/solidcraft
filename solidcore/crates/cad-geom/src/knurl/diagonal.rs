//! Analytic section and circle charts for a periodic single-family knurl.

use std::f64::consts::{FRAC_PI_2, TAU};

use crate::det;

/// Maximum number of grooves admitted to the direct diagonal path.
pub const MAX_GROOVES: u32 = 500;

const SEAM_ROUNDOFF: f64 = 1e-13;

/// A Z-up planar circle point.
#[must_use]
pub fn polar(r: f64, theta: f64, z: f64) -> [f64; 3] {
    [r * det::cos(theta), r * det::sin(theta), z]
}

/// The three homogeneous controls for an ascending minor arc of a circle.
#[must_use]
pub fn arc(r: f64, first: f64, last: f64, z: f64) -> [[f64; 4]; 3] {
    let w = det::cos((last - first) * 0.5);
    let [x, y, _] = polar(r, (first + last) * 0.5, z);
    let [a, b, _] = polar(r, first, z);
    let [c, d, _] = polar(r, last, z);
    [[a, b, z, 1.0], [x, y, z * w, w], [c, d, z, 1.0]]
}

/// Unweight the endpoint or control of a rational curve.
#[must_use]
pub fn point([x, y, z, w]: [f64; 4]) -> [f64; 3] {
    [x / w, y / w, z / w]
}

/// Angle, in radians, between successive groove centres.
#[must_use]
pub fn period(count: u32) -> f64 {
    TAU / f64::from(count)
}

/// Parameters for a screw motion with a positive turn about a signed axis.
#[must_use]
pub fn screw_motion(band: [f64; 2], lead: f64, slope: f64) -> (f64, f64, f64) {
    let hand = slope.signum();
    let length = band[1] - band[0];
    (hand, TAU * length / lead, hand * length)
}

/// A rotation about the local cylinder axis. Weighted spatial controls can use
/// the same rotation as Euclidean points because the translation is zero.
#[derive(Clone, Copy)]
pub struct Turn {
    cos: f64,
    sin: f64,
}

impl Turn {
    /// Rotate by the angular position of a groove index.
    #[must_use]
    pub fn sector(index: u32, count: u32) -> Self {
        let angle = f64::from(index) * period(count);
        Self {
            cos: det::cos(angle),
            sin: det::sin(angle),
        }
    }

    /// Rotate a point or weighted control about the stock axis.
    #[must_use]
    pub fn apply<const D: usize>(self, mut p: [f64; D]) -> [f64; D] {
        if let [x, y, ..] = p.as_mut_slice() {
            let xy = (*x * self.cos - *y * self.sin, *x * self.sin + *y * self.cos);
            (*x, *y) = xy;
        }
        p
    }
}

/// A complete circle using the usual four rational quadratic quarter spans.
#[must_use]
pub fn quarters(seam: [f64; 3], z: f64) -> (Vec<f64>, Vec<[f64; 4]>) {
    let [mut x, mut y, _] = seam;
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let mut controls = Vec::with_capacity(9);
    for _ in 0..4 {
        controls.extend([[x, y, z, 1.0], [w * (x - y), w * (y + x), z * w, w]]);
        (x, y) = (-y, x);
    }
    controls.push([x, y, z, 1.0]);
    (
        vec![0., 0., 0., 1., 1., 2., 2., 3., 3., 4., 4., 4.],
        controls,
    )
}

/// Stock circle frame at a rim or mouth station, given a point on the circle.
#[must_use]
pub fn circle_axes([x, y, _]: [f64; 3], r: f64) -> [[f64; 3]; 2] {
    [[x / r, y / r, 0.0], [-y / r, x / r, 0.0]]
}

/// Angular intervals in a complete consecutive ring starting at the chart seam.
#[must_use]
pub fn ring_intervals(vertices: &[[f64; 3]]) -> Option<Vec<[f64; 2]>> {
    let mut intervals = Vec::with_capacity(vertices.len());
    let mut start = 0.0;
    let snap = |angle: f64| {
        let quarter = (angle / FRAC_PI_2).round() * FRAC_PI_2;
        if (angle - quarter).abs() < SEAM_ROUNDOFF {
            quarter
        } else {
            angle
        }
    };
    for (a, b) in vertices.iter().zip(vertices.iter().cycle().skip(1)) {
        let angle = det::atan2(a[0] * b[1] - a[1] * b[0], a[0] * b[0] + a[1] * b[1]);
        if !(0.0 < angle && angle < std::f64::consts::PI) {
            return None;
        }
        intervals.push([snap(start), snap(start + angle)]);
        start += angle;
    }
    if (start - TAU).abs() >= 1e-12 {
        return None;
    }
    intervals.last_mut()?[1] = TAU;
    Some(intervals)
}

/// A rational linear pcurve in the four-quarter cylinder chart for a
/// rational minor arc on [0, 1]. Quarter crossings become pcurve knots.
#[must_use]
pub fn quarter_trim([first, last]: [f64; 2], z: f64) -> Option<(Vec<f64>, Vec<[f64; 3]>)> {
    if !(0.0 <= first && first < last && last <= TAU) {
        return None;
    }
    let middle = (first + last) * 0.5;
    let tangent = det::tan((last - first) * 0.25);
    let quarter_tangent = det::tan(FRAC_PI_2 * 0.25);
    let boundaries: Vec<_> = [first]
        .into_iter()
        .chain(
            (1..4)
                .map(|q| f64::from(q) * FRAC_PI_2)
                .filter(|&q| first < q && q < last),
        )
        .chain([last])
        .collect();
    let mut controls: Vec<[f64; 3]> = Vec::with_capacity(boundaries.len());
    let mut knots = vec![0.0];
    for pair in boundaries.windows(2) {
        let [lo, hi] = *pair else { return None };
        let q = ((lo + hi) / (2.0 * FRAC_PI_2)).floor().min(3.0);
        let shift = det::tan((middle - (q + 0.5) * FRAC_PI_2) * 0.5);
        let x = |angle| det::tan((angle - middle) * 0.5);
        let denominator = |x: f64| 1.0 - shift * x;
        let scale = controls.last().map_or(1.0, |p| p[2]) / denominator(x(lo));
        let u = |x: f64| {
            (q + (1.0 + (x + shift) / (denominator(x) * quarter_tangent)) * 0.5).clamp(0.0, 4.0)
        };
        if controls.is_empty() {
            controls.push([u(x(lo)), z, 1.0]);
            knots.push(0.0);
        }
        let weight = scale * denominator(x(hi));
        controls.push([u(x(hi)) * weight, z * weight, weight]);
        knots.push(if hi == last {
            1.0
        } else {
            (1.0 + x(hi) / tangent) * 0.5
        });
    }
    knots.push(1.0);
    Some((knots, controls))
}

/// The two flank sections and following land of the zero index.
pub fn section(
    crest: f64,
    root: f64,
    mouth_width: f64,
    count: u32,
    z: f64,
) -> ([[f64; 3]; 3], [[f64; 4]; 3]) {
    let delta = mouth_width / crest;
    (
        [
            polar(crest, -delta, z),
            polar(root, 0.0, z),
            polar(crest, delta, z),
        ],
        arc(crest, delta, period(count) - delta, z),
    )
}

/// The minor arc between the two mouths at the same axial station.
pub fn mouth_arc(a: [f64; 3], b: [f64; 3]) -> [[f64; 4]; 3] {
    let w = det::cos(det::atan2(a[0] * b[1] - a[1] * b[0], a[0] * b[0] + a[1] * b[1]) * 0.5);
    [
        [a[0], a[1], a[2], 1.0],
        [
            (a[0] + b[0]) / (2.0 * w),
            (a[1] + b[1]) / (2.0 * w),
            a[2] * w,
            w,
        ],
        [b[0], b[1], b[2], 1.0],
    ]
}

/// Lift the same rational circle controls to a ruled surface boundary.
pub fn at_station([x, y, _, w]: [f64; 4], z: f64) -> [f64; 4] {
    [x, y, z * w, w]
}

/// Allow the bounded screw lift over the band and the integration budget for
/// both volume measurements. The angular circle and radial controls are exact.
pub fn volume_error_budget(plan: super::Plan, backing: f64, measurement: f64) -> f64 {
    let outer = plan.crest_radius();
    let cross_section = std::f64::consts::PI * outer * outer;
    2.0 * (cross_section * backing + measurement)
}
