// SPDX-License-Identifier: Apache-2.0
//! Analytical local Recessed Diamond pocket under the original cylinder.

use crate::det::DetMath;

use super::{polar_point, trim::Sample};

/// One pocket in a canonical axial chart. The two screw families share its tip
/// and the mouth lies on the original cylinder.
#[derive(Clone, Copy)]
pub struct PocketSection {
    radius: f64,
    root: f64,
    rate: f64,
    half_angle: f64,
    weight: f64,
    half_height: f64,
    carrier_height: f64,
}

impl PocketSection {
    /// Resolve the physical tip and axial extent from the depth and two angles.
    pub fn new(radius: f64, depth: f64, included: f64, helix: f64, tolerance: f64) -> Option<Self> {
        if ![radius, depth, included, helix, tolerance]
            .into_iter()
            .all(f64::is_finite)
            || !(0.0 < tolerance && tolerance < depth && depth < radius)
        {
            return None;
        }
        let root = radius - depth;
        let rate = helix.det_tan() / radius;
        let half_angle = ((included * 0.5).det_tan() * 1.0_f64.det_hypot(root * rate)).det_atan();
        let weight = root * half_angle.det_sin();
        let half_height = (half_angle - (weight / radius).det_asin()) / rate;
        // The rear and front trims stay one half-height clear of the
        // temporary screw carrier's ends. The physical pocket span is unchanged.
        let carrier_height = 4.0 * half_height;
        (half_height.is_finite() && half_height > tolerance && carrier_height.is_finite())
            .then_some(Self {
                radius,
                root,
                rate,
                half_angle,
                weight,
                half_height,
                carrier_height,
            })
    }

    /// Height of the local closed carrier used to obtain exact screw flanks.
    pub fn carrier_height(self) -> f64 {
        self.carrier_height
    }

    /// Pocket tip's axial station in the carrier.
    pub fn center(self) -> f64 {
        0.5 * self.carrier_height
    }

    /// Distance from the tip's station to the upper or lower mouth vertex.
    pub fn half_height(self) -> f64 {
        self.half_height
    }

    /// Choose a local pocket chart away from the cylindrical carrier seam.
    pub fn azimuth(self, [x, y, _]: [f64; 3]) -> f64 {
        y.det_atan2(x) + 0.6
    }

    /// Align one screw's root to the common pocket tip.
    pub fn rotation(self, azimuth: f64, hand: f64) -> f64 {
        azimuth - hand * self.rate * self.center()
    }

    /// Convert a developed half-mouth width to its angular extent on the cylinder.
    pub fn angular_mouth(self, width: f64) -> f64 {
        width / self.radius
    }

    /// Mouth vertices as azimuth and axial station, in positive loop order.
    pub fn corners(self, azimuth: f64, angular_mouth: f64) -> [[f64; 2]; 4] {
        let z = self.center();
        let half_height = angular_mouth / self.rate;
        [
            [azimuth + angular_mouth, z],
            [azimuth, z - half_height],
            [azimuth - angular_mouth, z],
            [azimuth, z + half_height],
        ]
    }

    /// A vertex on the original cylindrical mouth.
    pub fn mouth_point(self, [azimuth, station]: [f64; 2]) -> [f64; 3] {
        polar_point(azimuth, self.radius, station)
    }

    /// The intersection of both exact groove roots.
    pub fn tip(self, azimuth: f64) -> [f64; 3] {
        polar_point(azimuth, self.root, self.center())
    }

    /// Position and derivative of a pocket seam meeting one of the axial mouth vertices.
    pub fn spoke(self, [azimuth, end]: [f64; 2], angular_mouth: f64, t: f64) -> Sample {
        let angle = self.half_angle - angular_mouth * t;
        let r = self.weight / angle.det_sin();
        let dr = angular_mouth * r / angle.det_tan();
        let height = end - self.center();
        (
            polar_point(azimuth, r, self.center() + height * t),
            polar_point(azimuth, dr, height),
        )
    }

    /// Position and derivative of one shared screw trace on the crest cylinder.
    pub fn mouth_trace(self, [a, z]: [f64; 2], [b, w]: [f64; 2], t: f64) -> Sample {
        let angle = b - a;
        let theta = a + angle * t;
        let (sine, cosine) = theta.det_sin_cos();
        (
            self.mouth_point([theta, z + (w - z) * t]),
            [
                -self.radius * angle * sine,
                self.radius * angle * cosine,
                w - z,
            ],
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn axial_spoke_meets_the_same_tip_and_mouth_as_both_adjacent_traces() {
        let section = PocketSection::new(
            15.,
            0.3,
            std::f64::consts::FRAC_PI_2,
            std::f64::consts::FRAC_PI_6,
            1e-6,
        )
        .unwrap();
        let mouth = section.rate * section.half_height;
        let azimuth = section.azimuth([1., 0., 0.]);
        let corners = section.corners(azimuth, mouth);
        let close =
            |a: [f64; 3], b: [f64; 3]| a.into_iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-12);
        for index in [1, 3] {
            assert!(close(
                section.spoke(corners[index], mouth, 0.).0,
                section.tip(azimuth)
            ));
            let cap = section.spoke(corners[index], mouth, 1.).0;
            assert!(close(
                cap,
                section
                    .mouth_trace(corners[index - 1], corners[index], 1.)
                    .0
            ));
            assert!(close(
                cap,
                section
                    .mouth_trace(corners[index], corners[(index + 1) % 4], 0.)
                    .0
            ));
        }
    }
}
