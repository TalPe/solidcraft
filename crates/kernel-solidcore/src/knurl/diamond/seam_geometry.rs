// SPDX-License-Identifier: Apache-2.0
//! Boundary traces of a V flank on an exact radial seam plane.

use cad_geom::{
    knurl::diamond::trim::{RadialTrace, hermite},
    vec_geom::Vec3Geom,
};
use solidcore_record::{
    Vec3,
    brep::{Curve, Surface, sweep::SweepMotion},
};

use super::raised_roles::ends;

/// Derive the common radial trim from each original screw definition.
/// No fit is accepted when the two analytic flanks disagree at the seam.
pub fn radial_trace(a: &Surface, b: &Surface, points: [Vec3; 2], gap: f64) -> Option<Curve> {
    let radial = Vec3::new(points[0].x, points[0].y, 0.).normalized()?;
    if (radial.x * points[1].y - radial.y * points[1].x).abs() > gap || radial.dot(points[1]) <= 0. {
        return None;
    }
    let span = points[1].z - points[0].z;
    if span.abs() <= gap {
        return None;
    }
    let witness = |surface: &Surface| {
        let Surface::Sweep { definition } = surface else {
            return None;
        };
        let SweepMotion::Screw { origin, axis, pitch, law } = &definition.motion;
        if law.is_some() || axis[2].abs() < 1. - 1e-10 || origin[0].abs() > gap || origin[1].abs() > gap || pitch.abs() <= gap {
            return None;
        }
        let [[x, y, z], [xx, yy, zz]] = ends(&definition.profile)?;
        if (z - zz).abs() > gap {
            return None;
        }
        Some(RadialTrace { endpoints: [[x, y], [xx, yy]], station: z, rate: std::f64::consts::TAU / pitch, radial: [radial.x, radial.y] })
    };
    let first = witness(a)?;
    let second = witness(b)?;
    let sample = |i: usize, count: usize| {
        let z = points[0].z + span * (i as f64 / count as f64);
        let (p, d) = first.at(z)?;
        let (other, _) = second.at(z)?;
        let p3 = Vec3::from(p);
        if p3.dist(Vec3::from(other)) > gap * 0.25 {
            return None;
        }
        if (i == 0 && p3.dist(points[0]) > gap) || (i == count && p3.dist(points[1]) > gap) {
            return None;
        }
        Some((p, d.map(|x| x * span)))
    };
    let spans = 16;
    let samples = (0..=spans).map(|i| sample(i, spans)).collect::<Option<Vec<_>>>()?;
    let (knots, points) = hermite(&samples)?;
    let curve = Curve::Spline { knots, points };
    let prepared = solidcore_ops::eval_curve::ExactCurve::read(&curve).ok()?;
    for i in 0..=256 {
        let (expected, _) = sample(i, 256)?;
        let point = prepared.point(i as f64 / 256.)?;
        if point.dist(Vec3::from(expected)) > gap * 0.25 {
            return None;
        }
    }
    Some(curve)
}
