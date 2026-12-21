// SPDX-License-Identifier: Apache-2.0

//! Linear groove families in a planar chart. The caller clips the relief against the exact face
//! and certifies the remaining stock. All distances are in millimetres, angles in radians.

use std::f64::consts::{FRAC_PI_2, PI};

use cad_values::{Plane, Vec2, Vec3};

use super::{Pattern, Refusal, distance_to_period, validate_land};
use crate::det::DetMath;
use crate::plane_geom::PlaneGeom;
use crate::vec_geom::{Vec2Geom, Vec3Geom};

/// Unclipped groove geometry at the specified chart origin.
#[derive(Clone, Copy, Debug)]
pub struct Plan {
    pattern: Pattern,
    normals: [Option<Vec2>; 2],
    pitch: f64,
    depth: f64,
    half_mouth: f64,
    tolerance: f64,
}

impl Plan {
    /// Pattern rotation is positive from chart x toward chart y around the exterior normal.
    /// Diagonal angle is relative to the rotated reference direction. Right turns toward
    /// positive chart y and left toward negative chart y, as seen from outside the stock.
    pub fn new(
        pattern: Pattern,
        pitch: f64,
        depth: f64,
        included_angle: f64,
        rotation: f64,
        diagonal_angle: Option<f64>,
        tolerance: f64,
    ) -> Result<Self, Refusal> {
        if ![pitch, depth, included_angle, rotation, tolerance]
            .into_iter()
            .all(f64::is_finite)
            || tolerance <= 0.0
            || pitch <= tolerance
            || depth <= tolerance
            || !(0.0 < included_angle && included_angle < PI)
        {
            return Err(Refusal::InvalidSize);
        }
        let oblique = matches!(
            pattern,
            Pattern::DiagonalLeft
                | Pattern::DiagonalRight
                | Pattern::DiamondRaised
                | Pattern::DiamondRecessed
        );
        let angle = match (oblique, diagonal_angle) {
            (false, None) => 0.0,
            (true, Some(angle)) if angle > 0.0 && angle < FRAC_PI_2 => angle,
            _ => return Err(Refusal::HelixAngle),
        };
        let rotation = rotation.rem_euclid(2.0 * PI);
        let normal = |direction: f64| {
            let (sine, cosine) = direction.det_sin_cos();
            Vec2::new(-sine, cosine)
        };
        let normals = match pattern {
            Pattern::Straight => [Some(normal(rotation)), None],
            Pattern::DiagonalLeft => [Some(normal(rotation - angle)), None],
            Pattern::DiagonalRight => [Some(normal(rotation + angle)), None],
            Pattern::DiamondRaised | Pattern::DiamondRecessed => [
                Some(normal(rotation - angle)),
                Some(normal(rotation + angle)),
            ],
            Pattern::CrossRaised | Pattern::CrossRecessed => {
                [Some(normal(rotation)), Some(normal(rotation + FRAC_PI_2))]
            }
        };
        let half_mouth = depth * (included_angle * 0.5).det_tan();
        validate_land(half_mouth, pitch, tolerance)?;
        if matches!(pattern, Pattern::DiamondRaised | Pattern::DiamondRecessed)
            && (2.0 * angle).det_sin() * pitch <= tolerance
        {
            return Err(Refusal::Land);
        }
        Ok(Self {
            pattern,
            normals,
            pitch,
            depth,
            half_mouth,
            tolerance,
        })
    }

    /// Unit normals to the groove families in chart coordinates. A family's groove centres
    /// are the lines where signed normal distance from the origin is an integer times pitch.
    pub fn normals(self) -> [Option<Vec2>; 2] {
        self.normals
    }

    /// Requested and actual normal pitch. Planar spacing has no integer closure adjustment.
    pub fn pitch(self) -> f64 {
        self.pitch
    }

    /// Half the width at which a groove meets the original surface.
    pub fn half_mouth(self) -> f64 {
        self.half_mouth
    }

    /// First and last groove indices whose mouths overlap an exact projected interval.
    /// Bounding intervals are for candidate enumeration only. The actual face clips the result.
    pub fn indices(self, [low, high]: [f64; 2], limit: u32) -> Result<Option<[i64; 2]>, Refusal> {
        if !low.is_finite() || !high.is_finite() || low > high {
            return Err(Refusal::InvalidSize);
        }
        let first = ((low - self.half_mouth + self.tolerance) / self.pitch).ceil();
        let last = ((high + self.half_mouth - self.tolerance) / self.pitch).floor();
        let maximum_index = 1.0 / f64::EPSILON;
        if first.abs() >= maximum_index || last.abs() >= maximum_index {
            return Err(Refusal::InvalidSize);
        }
        if first > last {
            return Ok(None);
        }
        if last - first + 1.0 > f64::from(limit) {
            return Err(Refusal::GrooveLimit);
        }
        Ok(Some([first as i64, last as i64]))
    }

    /// Positive inward depth from the source plane. Boundary and stock checks are separate.
    pub fn removal_at(self, point: Vec2) -> Result<f64, Refusal> {
        let removal = |normal: Vec2| {
            let position = point.dot(normal);
            if !position.is_finite() || (position / self.pitch).abs() >= 1.0 / f64::EPSILON {
                return Err(Refusal::InvalidSize);
            }
            let fraction = distance_to_period(position, self.pitch) / self.half_mouth;
            Ok(self.depth * (1.0 - fraction).max(0.0))
        };
        let [Some(first), second] = self.normals else {
            return Err(Refusal::Frame);
        };
        let first = removal(first)?;
        second.map_or(Ok(first), |normal| {
            Ok(self.pattern.combine_removal(first, removal(normal)?))
        })
    }
}

/// Orient a chart along an exact straight boundary edge, keeping its origin and exterior normal.
pub fn align_to_edge(frame: Plane, [start, end]: [Vec3; 2], tolerance: f64) -> Option<Plane> {
    if frame.height(start).abs() > tolerance || frame.height(end).abs() > tolerance {
        return None;
    }
    let local = frame.to_local(end) - frame.to_local(start);
    let direction = frame.dir_to_world(local.unit_above(tolerance)?);
    Plane::new(frame.origin, direction, frame.normal().cross(direction))
}
