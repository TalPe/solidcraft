// SPDX-License-Identifier: Apache-2.0
//! Raised tile flank identity from the screw's exact generating line and motion.

use crate::Body;
use cad_geom::det::DetMath;
use solidcore_record::{
    Vec3,
    brep::{Curve, Surface, sweep::SweepMotion},
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct FlankKey {
    pub right: bool,
    pub high: bool,
    pub start: i32,
    pub opposite_cell: i32,
}

pub(super) fn ends(profile: &Curve) -> Option<[[f64; 3]; 2]> {
    match profile {
        Curve::Spline { points, .. } if points.len() == 2 => Some([points[0], points[1]]),
        Curve::RationalSpline { homogeneous, .. } if homogeneous.len() == 2 => {
            if homogeneous.iter().any(|p| p[3] <= 0.0) {
                return None;
            }
            Some([homogeneous[0], homogeneous[1]].map(|[x, y, z, w]| [x / w, y / w, z / w]))
        }
        _ => None,
    }
}

pub fn flank(body: &Body, index: usize, count: u32, radius: f64, root: f64, slope: f64, tolerance: f64) -> Result<Option<FlankKey>> {
    let face = body.record().faces.get(index).ok_or("missing Raised tile face")?;
    let Surface::Sweep { definition } = &face.surface else {
        return Ok(None);
    };
    let SweepMotion::Screw { pitch, axis, law, .. } = &definition.motion;
    if law.is_some() || axis[2].abs() < 1. - 1e-10 {
        return Err("a Raised flank has no constant axial screw family".into());
    }
    let [a, b] = ends(&definition.profile).ok_or("a Raised flank is missing its original generating line")?;
    let radial = |p: [f64; 3]| p[0].det_hypot(p[1]);
    let [low, high] = if radial(a) < radial(b) { [a, b] } else { [b, a] };
    if (radial(low) - root).abs() > tolerance || radial(high) < radius - tolerance {
        return Err("a Raised flank does not match the expected root and mouth".into());
    }
    let right = *pitch > 0.;
    let determinant = low[0] * high[1] - low[1] * high[0];
    let step = std::f64::consts::TAU / f64::from(count);
    let angle = low[1].det_atan2(low[0]);
    let root_phase = angle * radius - if right { slope * low[2] } else { -slope * low[2] };
    let change = (root_phase / (radius * step)).round();
    if (root_phase - change * radius * step).abs() > tolerance {
        return Err("the screw generating line does not belong to a planned Diamond start".into());
    }
    let q = body.point_inside_face(index)?;
    let Vec3 { x, y, z } = q;
    // Lift the small local tile across the same azimuth cut as its root.
    let raw = y.det_atan2(x);
    let winding = ((angle - raw) / std::f64::consts::TAU).round();
    let unwrapped = (raw + winding * std::f64::consts::TAU) * radius;
    let opposite = (unwrapped + if right { slope * z } else { -slope * z }) / (radius * step);
    if ![change, opposite, determinant].into_iter().all(f64::is_finite) || determinant == 0. {
        return Err("the Raised flank role could not be bounded".into());
    }
    let opposite_cell = opposite.floor();
    if !(f64::from(i32::MIN)..=f64::from(i32::MAX)).contains(&opposite_cell) {
        return Err("the Raised flank's opposite row index is out of range".into());
    }
    Ok(Some(FlankKey { right, high: determinant > 0., start: change as i32, opposite_cell: opposite_cell as i32 }))
}

/// The unshifted Raised wedge spans x/p in [-1/2,1/2] and
/// slope*z/p in [1,2]. It can meet only starts 1 and 2 of either
/// hand. A flank faces either one opposing cell or three. This
/// assignment stays fixed when a fragment appears or disappears.
impl FlankKey {
    pub fn slot(self) -> Option<u32> {
        let root = match (self.right, self.start) {
            (true, -1) | (false, 1) => 0,
            (true, -2) | (false, 2) => 1,
            _ => return None,
        };
        let high_as_right = if self.right { self.high } else { !self.high };
        let inner = (root == 0) == high_as_right;
        let cell = if self.right { self.opposite_cell } else { self.opposite_cell.checked_neg()?.checked_sub(1)? };
        let local = if inner {
            if cell != 1 {
                return None;
            }
            0
        } else {
            let cell = u32::try_from(cell).ok()?;
            if cell > 2 {
                return None;
            }
            cell + 1
        };
        Some(u32::from(self.right) * 8 + root * 4 + local)
    }
}
