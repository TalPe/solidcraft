// SPDX-License-Identifier: Apache-2.0
//! Support certificate for the trimmed ends of a periodic Recessed Diamond.

use cad_values::{Plane, Vec3};
use crate::{det::DetMath, plane_geom::PlaneGeom};
use super::EndRows;

/// Exact cylindrical envelope of the original stock and its repeated pockets.
#[derive(Clone, Copy)]
pub struct EndSupport {
    /// Original stock frame with its origin on the lower cap.
    pub frame: Plane,
    /// Original stock radius, in mm.
    pub radius: f64,
    /// Original stock height, in mm.
    pub height: f64,
    /// Axial limits of the knurled band in the original stock frame.
    pub band: [f64; 2],
    /// Axial pocket center spacing and profile half-height.
    pub rows: EndRows,
    /// Geometry tolerance used to separate the omitted support envelope.
    pub tolerance: f64,
}

impl EndSupport {
    fn slab(self) -> f64 {
        (2.0 * self.rows.axial_step).min(self.height * 0.5)
    }

    /// A pocket row may reach either end slab, including the trim tolerance.
    pub fn needs_row(self, row: u32) -> bool {
        let depth = self.slab();
        let center = self.band[0] + f64::from(row) * self.rows.axial_step;
        let reach = self.rows.pocket_half_height + self.tolerance;
        center - reach <= depth || center + reach >= self.height - depth
    }

    /// Accept measured extrema of the original cap and selected pocket faces
    /// only when no omitted geometry can improve any coordinate.
    pub fn certify(self, [low, high]: [Vec3; 2]) -> Option<[Vec3; 2]> {
        if !low.is_finite() || !high.is_finite()
            || ![self.radius, self.height, self.rows.axial_step, self.tolerance].into_iter().all(|value| value.is_finite() && value > 0.0)
        {
            return None;
        }
        let axis = self.frame.normal();
        let components = |p: Vec3| [p.x, p.y, p.z];
        let origin = components(self.frame.origin);
        let axis = components(axis);
        let x = components(self.frame.x);
        let y = components(self.frame.y);
        let mut low = components(low);
        let mut high = components(high);
        let depth = self.slab();
        for i in 0..3 {
            let radial = self.radius * x[i].det_hypot(y[i]);
            let repeat = 2.0 * self.rows.axial_step;
            let axial = axis[i];
            let projection = |height, radial_sign| origin[i] + axial * height + radial_sign * radial;
            let (low_end, high_end, toward_low, toward_high) = if axial < 0.0 {
                (self.height, 0.0, self.height - repeat, repeat)
            } else {
                (0.0, self.height, repeat, self.height - repeat)
            };
            let stock_low = projection(low_end, -1.0);
            let stock_high = projection(high_end, 1.0);
            if self.band[1] - self.band[0] >= repeat
                && stock_low == projection(toward_low, -1.0)
                && stock_high == projection(toward_high, 1.0)
            {
                // A fixed support azimuth visits an uncut land over each full
                // repeat, or remains on stock in a collar. If the rounded
                // projection is constant across that interval, the retained
                // land attains the stock support at floating-point precision.
                low[i] = stock_low;
                high[i] = stock_high;
                continue;
            }
            let a = origin[i] + axis[i] * depth;
            let b = origin[i] + axis[i] * (self.height - depth);
            // A nonzero axial derivative rules out an interior extremum on
            // the cylindrical wall. Its physical trim is on a retained face.
            // Any extrema on the artificial slab boundary must fit the stock box.
            if !(low[i] + self.tolerance < a.min(b) - radial && high[i] - self.tolerance > a.max(b) + radial) {
                return None;
            }
        }
        Some([low, high].map(Vec3::from))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_stock_envelope_rejects_an_uncertified_subset() {
        let frame = Plane::new(Vec3::ZERO, Vec3::new(0.8660254037844386, 0., 0.5), Vec3::Y).unwrap();
        let support = EndSupport {
            frame, radius: 6., height: 8.2, band: [0., 8.2], tolerance: 2e-5,
            rows: EndRows { count: 33, angular_period: 0.19, axial_step: 1.0, last: 8, cap_rise: Some(-0.2), last_interior: 7, pocket_half_height: 0.57 },
        };
        assert!(support.needs_row(0) && support.needs_row(8));
        assert!(!support.needs_row(4));
        let bounds = [Vec3::new(-9.296152422706633, -5.9, -3.0), Vec3::new(5.188206123062812, 5.9, 10.10024379106637)];
        let accepted = support.certify(bounds).unwrap();
        assert_eq!([accepted[0].y, accepted[1].y], [-6., 6.]);
        assert_eq!(accepted[0].x, bounds[0].x);
        assert_eq!(accepted[1].z, bounds[1].z);
        assert!(support.certify([bounds[0], Vec3::new(4., 5.9, 9.)]).is_none());
    }

    #[test]
    fn rounds_certified_land_support_for_native_cylinder_reconstructed_from_stock_frame() {
        let frame = Plane::new(
            Vec3::new(12., -3., 8.),
            Vec3::new(0.4983158776974492, -0.8178681931579773, 0.287702806130087),
            Vec3::new(0.7082946322220867, 0.575405612260174, 0.40893409657898877),
        ).unwrap();
        assert_ne!(frame.normal().y, 0.0);
        let support = EndSupport {
            frame, radius: 15., height: 28., band: [3., 28.], tolerance: 2e-5,
            rows: EndRows {
                count: 82, angular_period: std::f64::consts::TAU / 82., axial_step: 0.5,
                last: 50, cap_rise: Some(-0.01), last_interior: 49, pocket_half_height: 0.3,
            },
        };
        let measured = [Vec3::new(-14.99, -17.9, 0.5), Vec3::new(24.99, 11.9, 39.74)];
        let [low, high] = support.certify(measured).unwrap();
        assert!((low.y + 18.).abs() < 4e-15 && (high.y - 12.).abs() < 4e-15);
        assert_eq!(low.x, measured[0].x);
        assert_eq!(high.z, measured[1].z);

        let measurable_tilt = Plane::from_normal(
            frame.origin,
            frame.normal() + Vec3::Y * 1e-6,
        ).unwrap();
        assert!((EndSupport { frame: measurable_tilt, ..support }).certify(measured).is_none());
        assert!((EndSupport { band: [27.9, 28.], ..support }).certify(measured).is_none());
    }

}
