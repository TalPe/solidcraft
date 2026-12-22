// SPDX-License-Identifier: Apache-2.0
//! Numerical support for shared Diamond trim curves.

use cad_values::Vec3;

use crate::{det::DetMath, vec_geom::Vec3Geom};

/// A point and its derivative with respect to the unit curve parameter.
pub type Sample = ([f64; 3], [f64; 3]);

/// Cubic Hermite interpolation through uniform parameter samples.
pub fn hermite(samples: &[Sample]) -> Option<(Vec<f64>, Vec<[f64; 3]>)> {
    let count = samples.len().checked_sub(1)?;
    if count == 0 {
        return None;
    }
    let mut points = vec![samples.first()?.0];
    let mut knots = vec![0.; 4];
    let third = 1. / (3. * count as f64);
    for (i, span) in samples.windows(2).enumerate() {
        let (a, ad) = span[0];
        let (b, bd) = span[1];
        points.extend([
            std::array::from_fn(|k| a[k] + third * ad[k]),
            std::array::from_fn(|k| b[k] - third * bd[k]),
            b,
        ]);
        let t = (i + 1) as f64 / count as f64;
        knots.extend(std::iter::repeat_n(t, if i + 1 == count { 4 } else { 3 }));
    }
    Some((knots, points))
}

/// Solve the two tangential components of a world-space vector in a regular chart.
pub fn chart_tangent(du: Vec3, dv: Vec3, tangent: Vec3) -> Option<[f64; 2]> {
    let [uu, uv, vv] = [du.dot(du), du.dot(dv), dv.dot(dv)];
    let [a, b] = [du.dot(tangent), dv.dot(tangent)];
    let determinant = uu * vv - uv * uv;
    if !determinant.is_finite() || determinant <= 0.0 {
        return None;
    }
    let result = [
        (vv * a - uv * b) / determinant,
        (uu * b - uv * a) / determinant,
    ];
    result.into_iter().all(f64::is_finite).then_some(result)
}

fn cross(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

/// Line generator of one screw flank, restricted to a radial ray.
pub struct RadialTrace {
    /// Root-to-mouth line endpoints in the same axial plane.
    pub endpoints: [[f64; 2]; 2],
    /// Axial station of those endpoints.
    pub station: f64,
    /// Signed radians per millimetre of axial travel.
    pub rate: f64,
    /// Unit radial direction of the cut plane in the cylinder frame.
    pub radial: [f64; 2],
}

impl RadialTrace {
    /// Position and axial derivative of the line–plane intersection.
    pub fn at(&self, z: f64) -> Option<Sample> {
        let [a, b] = self.endpoints;
        let (sin, cos) = ((z - self.station) * self.rate).det_sin_cos();
        let rotate = |p: [f64; 2]| [cos * p[0] - sin * p[1], sin * p[0] + cos * p[1]];
        let d = rotate([b[0] - a[0], b[1] - a[1]]);
        let a = rotate(a);
        let den = cross(self.radial, d);
        if !den.is_finite() || den.abs() <= 1e-13 {
            return None;
        }
        let span = cross(a, self.radial) / den;
        if !(-1e-6..=1. + 1e-6).contains(&span) {
            return None;
        }
        let r = cross(a, d) / den;
        let slope = -r * self.rate * (self.radial[0] * d[0] + self.radial[1] * d[1]) / den;
        if !(r > 0. && slope.is_finite()) {
            return None;
        }
        Some((
            [r * self.radial[0], r * self.radial[1], z],
            [slope * self.radial[0], slope * self.radial[1], 1.],
        ))
    }
}

/// Linear parameter map for uniform sampling of one resolved edge span.
pub struct EdgeParameters {
    start: f64,
    width: f64,
}

impl EdgeParameters {
    /// Use an increasing and finite edge interval.
    pub fn new([start, end]: [f64; 2]) -> Option<Self> {
        let width = end - start;
        (start.is_finite() && width.is_finite() && width > 0.).then_some(Self { start, width })
    }

    /// Map the normalized spline parameter into the original edge chart.
    pub fn at(&self, fraction: f64) -> f64 {
        self.start + self.width * fraction
    }

    /// Convert the edge-chart derivative to the normalized spline parameter.
    pub fn normalize_derivative(&self, derivative: [f64; 3]) -> Vec3 {
        Vec3::from(derivative) * self.width
    }
}

/// Uniform parameter samples including both endpoints.
pub fn uniform_parameters(spans: usize) -> impl Iterator<Item = f64> {
    (0..=spans).map(move |index| index as f64 / spans.max(1) as f64)
}

/// Mean chart value using the same accumulation order as the fitted samples.
pub fn mean_chart(samples: &[Sample]) -> [f64; 2] {
    let count = samples.len() as f64;
    samples.iter().fold([0., 0.], |[u, v], (p, _)| {
        [u + p[0] / count, v + p[1] / count]
    })
}

/// Add a tangent-plane correction to a face chart point.
pub fn translate_chart([u, v]: [f64; 2], [du, dv]: [f64; 2]) -> [f64; 2] {
    [u + du, v + dv]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn trace_intersects_the_ray_and_uses_the_axial_derivative() {
        let trace = RadialTrace {
            endpoints: [[2., -1.], [2., 1.]],
            station: 0.,
            rate: 0.25,
            radial: [1., 0.],
        };
        let (p, derivative) = trace.at(0.).unwrap();
        assert_eq!(p, [2., 0., 0.]);
        assert_eq!(derivative, [0., 0., 1.]);
        let station = 0.5;
        let step = 1e-5;
        let (p, derivative) = trace.at(station).unwrap();
        let (before, _) = trace.at(station - step).unwrap();
        let (after, _) = trace.at(station + step).unwrap();
        assert_eq!(p[1], 0.);
        assert!((derivative[0] - (after[0] - before[0]) / (2. * step)).abs() < 1e-10);
    }

    #[test]
    fn rejects_a_singular_or_nonfinite_chart() {
        assert!(chart_tangent(Vec3::X, Vec3::X, Vec3::Y).is_none());
        assert!(chart_tangent(Vec3::X, Vec3::Y, Vec3::new(f64::NAN, 0., 0.)).is_none());
        assert_eq!(
            chart_tangent(Vec3::X, Vec3::Y, Vec3::new(2., 4., 8.)),
            Some([2., 4.])
        );
        assert!(EdgeParameters::new([4., 3.]).is_none());
        assert_eq!(EdgeParameters::new([3., 5.]).unwrap().at(0.25), 3.5);
    }
}

/// Invert the axial and quarter-circle coordinates of a screw-backed cylinder.
/// The carrier's parameter speed comes from the exact seam curve.
pub fn inverse_screw_wall(
    height: f64,
    point: Vec3,
    seed: Option<[f64; 2]>,
    jet: impl Fn(f64) -> Option<(Vec3, Vec3)>,
    evaluate: impl Fn(f64) -> Option<Vec3>,
) -> Option<[f64; 2]> {
    use std::f64::consts::TAU;

    if !height.is_finite() || height <= 0. || !point.is_finite() {
        return None;
    }
    let mut v = (point.z / height).clamp(0., 1.);
    for _ in 0..8 {
        let (at, derivative) = jet(v)?;
        let error = at.z - point.z;
        if error.abs() < 1e-11 {
            break;
        }
        if !derivative.z.is_finite() || derivative.z.abs() <= f64::EPSILON {
            return None;
        }
        v = (v - error / derivative.z).clamp(0., 1.);
    }
    let at = evaluate(v)?;
    let polar = (point.y.det_atan2(point.x) - at.y.det_atan2(at.x)).rem_euclid(TAU);
    let quarter = TAU / 4.;
    let span = (polar / quarter).floor();
    let offset = polar - span * quarter - quarter / 2.;
    let u = span + 0.5 + (offset / 2.).det_tan() / (2. * (TAU / 16.).det_tan());
    let u = match seed {
        Some(reference) => u + ((reference[0] - u) / 4.).round() * 4.,
        None => u,
    };
    Some([u.clamp(0., 4.), v])
}
