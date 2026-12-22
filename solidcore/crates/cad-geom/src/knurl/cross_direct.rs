//! Chart arithmetic and exact plane–cone junctions for direct Cross knurling.

use super::{Family, Pattern, Plan};
use crate::det::DetMath;
use std::f64::consts::{FRAC_PI_2, TAU};

/// Largest angular or ring family qualified by the direct Cross construction.
pub const MAX_GROOVES: u32 = 500;
/// A sector must subtend less than 180° to have positive quadratic weights.
pub const MIN_ANGULAR_GROOVES: u32 = 3;
/// Bound native topology by the intersections measured in optimized trials.
pub const MAX_INTERSECTIONS: u64 = 10_000;

/// Stock-shaped pockets that cross an axial band plane need different end topology.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Admission {
    /// The layout is inside the direct construction domain.
    Ready,
    /// A ring mouth touches or crosses an axial band plane.
    ClippedRing,
    /// The plan does not describe Cross grooves with an intersection.
    Empty,
    /// A circular chart would span at least a half-turn.
    WideSector,
    /// The family count or intersection count exceeds the tested budget.
    Density,
}

/// The same admission rule used by the editor and builder.
pub fn admit(pattern: Pattern, plan: Plan, tolerance: f64) -> Admission {
    if !matches!(pattern, Pattern::CrossRaised | Pattern::CrossRecessed) {
        return Admission::Empty;
    }
    let [Some(axial), Some(rings)] = plan.families() else {
        return Admission::Empty;
    };
    if rings.count() == 0 {
        return Admission::Empty;
    }
    if axial.count() < MIN_ANGULAR_GROOVES {
        return Admission::WideSector;
    }
    if axial.count() > MAX_GROOVES || rings.count() > MAX_GROOVES || plan.intersection_count() > MAX_INTERSECTIONS {
        return Admission::Density;
    }
    if ring_clearance(plan).is_some_and(|clearance| clearance > tolerance) { Admission::Ready } else { Admission::ClippedRing }
}

/// Minimum signed clearance between a ring mouth and a band end, in millimetres.
/// A negative distance means a mouth is cut by a band plane. The construction
/// also checks for a mouth from the first ring center outside the band.
pub fn ring_clearance(plan: Plan) -> Option<f64> {
    let [_, Some(rings)] = plan.families() else { return None };
    if rings.count() == 0 {
        return None;
    }
    let [start, end] = plan.band();
    let pitch = rings.normal_pitch();
    let r0 = start + rings.phase();
    let last = r0 + f64::from(rings.count() - 1) * pitch;
    let half = rings.mouth_half_width();
    Some((r0 - half - start).min(end - last - half).min(last + pitch - half - end))
}

/// Cartesian point at a specified angle and axial station.
pub fn radial(r: f64, a: f64, z: f64) -> [f64; 3] {
    [r * a.det_cos(), r * a.det_sin(), z]
}

/// Homogeneous controls for a circular arc shorter than a half-turn.
pub fn arc_controls(radius: f64, z: f64, [a, b]: [f64; 2]) -> [[f64; 4]; 3] {
    let m = (a + b) * 0.5;
    let w = ((b - a) * 0.5).det_cos();
    [
        [radius * a.det_cos(), radius * a.det_sin(), z, 1.],
        [radius * m.det_cos(), radius * m.det_sin(), z * w, w],
        [radius * b.det_cos(), radius * b.det_sin(), z, 1.],
    ]
}

/// Convert an angle to a rational quadratic arc chart parameter.
pub fn chart_at([a, b]: [f64; 2], theta: f64) -> f64 {
    let middle = (a + b) * 0.5;
    (0.5 + ((theta - middle) * 0.5).det_tan() / (2. * ((b - a) * 0.25).det_tan())).clamp(0., 1.)
}

// The Cartesian quadratic circle's X+W is constant in its mid-angle
// frame, so its Bezier parameter is linear in tan(delta/2).
fn angular_numerators([a, b]: [f64; 2], control: [[f64; 4]; 3], radius: [f64; 3]) -> [[f64; 2]; 3] {
    let (s, c) = ((a + b) * 0.5).det_sin_cos();
    let slope = 1. / (2. * ((b - a) * 0.25).det_tan());
    std::array::from_fn(|i| {
        let [x, y, _, _] = control[i];
        let w = radius[i] + c * x + s * y;
        [0.5 * w + slope * (c * y - s * x), w]
    })
}

fn product(a: [f64; 3], b: [f64; 3]) -> [f64; 5] {
    let small = [1., 2., 1.];
    let large = [1., 4., 6., 4., 1.];
    let mut result = [0.; 5];
    for i in 0..3 {
        for j in 0..3 {
            result[i + j] += a[i] * b[j] * small[i] * small[j] / large[i + j];
        }
    }
    result
}

/// Exact homogeneous pcurve for the shared plane–cone conic.
pub fn cone_trim(control: [[f64; 4]; 3], mouth: [f64; 2], root: f64, station: f64, slope: f64) -> [[f64; 3]; 5] {
    let w = control.map(|p| p[3]);
    let v = control.map(|p| p[2] - station * p[3]);
    let r = std::array::from_fn(|i| root * w[i] + slope * v[i]);
    let angular = angular_numerators(mouth, control, r);
    let den = angular.map(|p| p[1]);
    let u = product(angular.map(|p| p[0]), w);
    let v = product(v, den);
    let weights = product(w, den);
    std::array::from_fn(|i| [u[i], v[i], weights[i]])
}
/// Exact rational quadratic joining a pocket root to its mouth.
pub fn conic(radius: f64, root: f64, alpha: f64, theta: f64, ring_z: f64, sign: f64, end: f64) -> [[f64; 4]; 3] {
    let (sine, cosine) = alpha.det_sin_cos();
    let c = root * sine;
    let offset = root * cosine;
    let flank = (radius - root) * (radius + root) / ((radius * radius - c * c).sqrt() + offset);
    let t0 = offset / (root + c);
    let t1 = (offset + flank) / (radius + c);
    let (spin_y, spin_x) = theta.det_sin_cos();
    let weighted = |t: f64| {
        let w = 1. - t * t;
        let slope = 2. * c * t - offset * w;
        let r = c * (1. + t * t);
        let x = root * w + slope * cosine;
        let y = sign * slope * sine;
        [spin_x * x - spin_y * y, spin_y * x + spin_x * y, ring_z * w + end * (r - root * w) * alpha.det_tan(), w]
    };
    let p = weighted(t0);
    let m = weighted((t0 + t1) * 0.5);
    let q = weighted(t1);
    [p, std::array::from_fn(|i| 2. * m[i] - (p[i] + q[i]) * 0.5), q]
}

/// Periodic angular phase and the stations of complete rings.
pub struct Layout {
    /// Number of axial grooves.
    pub starts: u32,
    phase: f64,
    period: f64,
    /// Axial ring centers within the selected band.
    pub centers: Vec<f64>,
    /// Included angle divided by two.
    pub half_angle: f64,
}

impl Layout {
    /// Read both groove families from the periodic plan.
    pub fn new(plan: Plan, included_angle: f64) -> Option<Self> {
        let [Some(axial), Some(rings)] = plan.families() else { return None };
        let [start, _] = plan.band();
        Some(Self {
            starts: axial.count(),
            phase: axial.phase() / plan.crest_radius(),
            period: TAU / f64::from(axial.count()),
            centers: (0..rings.count()).map(|i| start + rings.phase() + f64::from(i) * rings.normal_pitch()).collect(),
            half_angle: included_angle / 2.,
        })
    }

    /// Canonical angle of an axial root or the next seam.
    pub fn start(&self, index: u32) -> f64 {
        self.phase + f64::from(index) * self.period
    }

    /// One angular sector, optionally centered on its corresponding axial root.
    pub fn sector(&self, index: u32, centered: bool) -> [f64; 2] {
        let first = if centered { self.phase + (f64::from(index) - 0.5) * self.period } else { self.start(index) };
        [first, first + self.period]
    }
}

/// Ring-flank chart with the station of its root as its local axial origin.
pub struct RingChart {
    /// Radial change per unit axial distance.
    pub slope: f64,
    /// Ordered local axial coordinates.
    pub range: [f64; 2],
    /// Radii aligned with the axial coordinates.
    pub radii: [f64; 2],
    /// Signed conical half-angle.
    pub angle: f64,
    /// Local axial coordinate of the groove mouth.
    pub mouth: f64,
}

/// Conical chart for one flank of a ring groove.
pub fn ring_chart(station: f64, [outer, root]: [f64; 2], alpha: f64, upper: bool, width: f64) -> RingChart {
    let [lo, hi] = centered(station, width);
    let side = if upper { 1. } else { -1. };
    let mouth = if upper { hi - station } else { lo - station };
    RingChart {
        slope: side / alpha.det_tan(),
        range: if upper { [0., mouth] } else { [mouth, 0.] },
        radii: if upper { [root, outer] } else { [outer, root] },
        angle: side * (FRAC_PI_2 - alpha),
        mouth,
    }
}

/// Full band between two collar stations outside all recessed pockets.
pub fn pocket_band(centers: &[f64], height: f64, half_mouth: f64) -> Option<[f64; 2]> {
    Some([0.5 * (centers.first()? - half_mouth), 0.5 * (height + centers.last()? + half_mouth)])
}

/// The angular half-mouth at a cylinder's crest.
pub fn angular_width(family: Family, radius: f64) -> f64 {
    family.mouth_half_width() / radius
}

/// Intersect a radial flank line with the outer circle, measured from its root.
pub fn flank_width(radius: f64, root: f64, alpha: f64) -> f64 {
    let distance = root * alpha.det_sin();
    (radius * radius - distance * distance).sqrt() - root * alpha.det_cos()
}

/// Ordered signed axial domain of a planar flank.
pub fn flank_height([lo, hi]: [f64; 2], upwards: bool) -> [f64; 2] {
    let gap = hi - lo;
    if upwards { [0., gap] } else { [-gap, 0.] }
}

/// Direction axes of the planar flank.
pub fn axial_axes(theta: f64, alpha: f64, sign: f64) -> [[f64; 3]; 2] {
    [radial(1., with_offset(theta, sign, alpha), 0.), [0., 0., sign]]
}

/// Orthogonal axes spanning a cylinder section at one azimuth.
pub fn azimuth_axes(angle: f64) -> [[f64; 3]; 2] {
    let (y, x) = angle.det_sin_cos();
    [[x, y, 0.], [-y, x, 0.]]
}

/// Axes of the whole-circle chart anchored at an existing rim point.
pub fn collar_axes([x, y, _]: [f64; 3], radius: f64) -> [[f64; 3]; 2] {
    [[x / radius, y / radius, 0.], [-y / radius, x / radius, 0.]]
}

/// Translate a homogeneous section point along the cylinder axis.
pub fn lift([x, y, z, w]: [f64; 4], station: f64) -> [f64; 4] {
    [x, y, z + station * w, w]
}

/// Project a homogeneous point to the selected planar cap frame.
pub fn cap_control([x, y, _, w]: [f64; 4], sign: f64) -> [f64; 3] {
    [x, sign * y, w]
}

/// Symmetric planar face domain.
pub fn symmetric(radius: f64) -> [f64; 2] {
    [-radius, radius]
}

/// Bounds at equal distance from a center.
pub fn centered(center: f64, width: f64) -> [f64; 2] {
    [center - width, center + width]
}

/// Offset one coordinate by a signed distance.
pub fn with_offset(center: f64, side: f64, width: f64) -> f64 {
    center + side * width
}

/// Reduce an angular sector by a half-mouth at each end.
pub fn inset([lo, hi]: [f64; 2], width: f64) -> [f64; 2] {
    [lo + width, hi - width]
}

/// The exact angular pcurve of a circular arc on a rational quarter chart.
pub fn arc_trim(arc: [f64; 2], chart: [f64; 2], height: f64) -> [[f64; 3]; 3] {
    let controls = arc_controls(1., 0., arc);
    angular_numerators(chart, controls, controls.map(|p| p[3])).map(|[u, w]| [u, height * w, w])
}

/// Convert Cartesian coordinates to the local planar chart.
pub fn project(point: [f64; 3], origin: [f64; 3], axes: [[f64; 3]; 2]) -> [f64; 2] {
    let [u, v, _] = project_weighted([point[0], point[1], point[2], 1.], origin, axes);
    [u, v]
}

/// Project homogeneous coefficients without changing their weights.
pub fn project_weighted([x, y, z, w]: [f64; 4], origin: [f64; 3], [u, v]: [[f64; 3]; 2]) -> [f64; 3] {
    let relative = std::array::from_fn::<_, 3, _>(|i| [x, y, z][i] - w * origin[i]);
    let dot = |axis| relative.into_iter().zip(axis).map(|(a, b)| a * b).sum();
    [dot(u), dot(v), w]
}
