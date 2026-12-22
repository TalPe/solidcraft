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
            if axis[i] == 0.0 {
                if self.band[1] - self.band[0] < 2.0 * self.rows.axial_step {
                    return None;
                }
                // A fixed support azimuth visits an uncut land over one full
                // period. A Recessed pocket needs both families to remove stock.
                low[i] = origin[i] - radial;
                high[i] = origin[i] + radial;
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
}
