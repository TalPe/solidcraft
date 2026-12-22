//! Exact periodic cylindrical carrier with a screw chart for Diamond pockets.
use super::*;
use cad_geom::knurl::{cross_direct::azimuth_axes, diagonal::quarters};

fn axes(angle: f64, z: f64) -> Frame {
    let [x_axis, y_axis] = azimuth_axes(angle);
    Frame { origin: [0., 0., z], x_axis, y_axis }
}

/// Return the canonical capped carrier. Its cylindrical surface is analytical.
/// The screw backing puts the repeated pocket loops in one continuous chart.
pub fn helical_carrier(radius: f64, height: f64, phase: f64, twist: f64, tolerance: f64) -> Result<Brep> {
    let upper = cad_geom::knurl::diamond::end_phase(phase, twist);
    let circle = |phase, z| Curve::Circle { frame: axes(phase, z), radius };
    let point = cad_geom::knurl::diamond::polar_point;
    let (knots, controls) = quarters(point(phase, radius, 0.), 0.);
    let profile = KernelCurve::RationalSpline { knots, homogeneous: controls };
    let motion = Motion::Screw { point: [0., 0., 0.], axis: [0., 0., 1.], angle: twist, rise: height };
    let geometry = swept_volume::wall(&motion, &profile, [0., 4.], 1e-6).map_err(|e| refused(e.reason()))?;
    let net = solidcore_convert::record_surface(geometry).map_err(|e| Error::Record(e.to_string()))?;
    let Surface::RationalSpline { u_knots, v_knots, homogeneous } = &net else {
        return Err(refused("screw net is not rational"));
    };
    let first = homogeneous
        .iter()
        .map(|row| row.first().copied().ok_or_else(|| refused("empty lower carrier control")))
        .collect::<std::result::Result<Vec<_>, _>>()?;
    let last = homogeneous
        .iter()
        .map(|row| row.last().copied().ok_or_else(|| refused("empty upper carrier control")))
        .collect::<std::result::Result<Vec<_>, _>>()?;
    let seam =
        Curve::RationalSpline { knots: v_knots.clone(), homogeneous: homogeneous.first().ok_or_else(|| refused("empty carrier seam"))?.clone() };
    let rational = |control: &Vec<[f64; 4]>| Curve::RationalSpline { knots: u_knots.clone(), homogeneous: control.clone() };
    let edge = |curve, nurbs, vertices, interval| Edge { curve, nurbs, vertices, interval, uses: Vec::new(), tolerance };
    let edges = vec![
        edge(circle(phase, 0.), Some(rational(&first)), [0; 2], [0., 4.]),
        edge(circle(upper, height), Some(rational(&last)), [1; 2], [0., 4.]),
        edge(seam, None, [0, 1], [0., 1.]),
    ];
    let wall = Face {
        surface: Surface::Cylinder { frame: axes(phase, 0.), radius },
        nurbs: Some(net.clone()),
        domain: [[0., 4.], [0., 1.]],
        loops: vec![Loop::Edges {
            edges: vec![
                use_edge(0, true, param([0., 4.], [[0., 0.], [4., 0.]])),
                use_edge(2, true, param([0., 1.], [[4., 0.], [4., 1.]])),
                use_edge(1, false, param([0., 4.], [[0., 1.], [4., 1.]])),
                use_edge(2, false, param([0., 1.], [[0., 0.], [0., 1.]])),
            ],
        }],
    };
    let cap = |top: bool| {
        let (z, sign, controls) = if top { (height, 1., &last) } else { (0., -1., &first) };
        Face {
            surface: Surface::Plane { origin: [0., 0., z], u_axis: [1., 0., 0.], v_axis: [0., sign, 0.] },
            nurbs: None,
            domain: [[-radius, radius]; 2],
            loops: vec![Loop::Edges {
                edges: vec![use_edge(
                    u32::from(top),
                    top,
                    Curve2::RationalSpline {
                        knots: u_knots.clone(),
                        homogeneous: controls.iter().map(|p| [p[0], if top { p[1] } else { -p[1] }, p[3]]).collect(),
                    },
                )],
            }],
        }
    };
    let record = Brep {
        version: VERSION,
        tolerance,
        edges,
        vertices: vec![Vertex { point: point(phase, radius, 0.), tolerance }, Vertex { point: point(upper, radius, height), tolerance }],
        faces: vec![wall, cap(false), cap(true)],
        shells: vec![Shell::Faces { faces: (0..3).map(|face| OrientedFace { face, forward: true }).collect(), wires: Vec::new() }],
        regions: vec![Region { shells: vec![0], void: false }; 2],
    };
    record.canonical().map(|result| result.brep).map_err(|error| Error::Record(error.to_string()))
}

use crate::{
    eval_curve::ExactCurve,
    face_surface::{chart_parameters, eval_surface},
};
use cad_geom::{
    knurl::diamond::trim::{EdgeParameters, chart_tangent, hermite, mean_chart, translate_chart, uniform_parameters},
    vec_geom::Vec3Geom,
};
use solidcore_record::Vec3;

/// Project an exact boundary into a face chart and report its sampled spatial residual.
pub fn trim_seeded(
    edge: &ExactCurve,
    interval: [f64; 2],
    face: &Face,
    count: usize,
    projection_tolerance: f64,
    mut seed: Option<[f64; 2]>,
    inverse: Option<&dyn Fn(Vec3, Option<[f64; 2]>) -> Option<[f64; 2]>>,
) -> Result<(Curve2, [f64; 2], f64)> {
    if !(1..=512).contains(&count) {
        return Err(Error::Argument);
    }
    let support = face.nurbs.as_ref().unwrap_or(&face.surface);
    let (surface, _) = eval_surface(support, face.domain).map_err(|error| Error::Record(error.to_string()))?;
    let mut knots_and_derivatives = Vec::with_capacity(count + 1);
    let edge_parameters = EdgeParameters::new(interval).ok_or(Error::Argument)?;
    let parameter = |fraction| edge_parameters.at(fraction);
    for t in uniform_parameters(count) {
        let point = edge.point(parameter(t)).ok_or_else(|| refused("edge evaluation"))?;
        let mut uv = match inverse {
            Some(invert) => invert(point, seed),
            None => chart_parameters(&surface, point, seed, projection_tolerance.max(2e-6)),
        }
        .ok_or_else(|| Error::Record(format!("face chart({t}) cannot locate {point:?}, previous {seed:?}")))?;
        if inverse.is_none() && projection_tolerance < 2e-6 {
            for _ in 0..8 {
                let jet = surface.jet(uv[0], uv[1]).ok_or_else(|| refused("shared seam derivative"))?;
                let error = point - surface.eval(uv[0], uv[1]).0;
                let delta = chart_tangent(jet.du, jet.dv, error).ok_or_else(|| refused("singular shared seam projection"))?;
                let refined = translate_chart(uv, delta);
                if surface.eval(refined[0], refined[1]).0.dist(point) >= error.len() {
                    break;
                }
                uv = refined;
            }
        }
        seed = Some(uv);
        let jet = surface.jet(uv[0], uv[1]).ok_or_else(|| refused("face derivative"))?;
        let tangent = edge_parameters.normalize_derivative(edge.derivative(parameter(t)).ok_or_else(|| refused("edge derivative"))?);
        let [du, dv] = chart_tangent(jet.du, jet.dv, tangent).ok_or_else(|| refused("singular shared pcurve chart"))?;
        knots_and_derivatives.push(([uv[0], uv[1], 0.], [du, dv, 0.]));
    }
    let (knots, points) = hermite(&knots_and_derivatives).ok_or(Error::Argument)?;
    let evaluator =
        ExactCurve::new(&Curve::Spline { knots: knots.clone(), points: points.clone() }).map_err(|error| Error::Record(error.to_string()))?;
    let mut max: f64 = 0.;
    let checks = (4 * count).max(256);
    for t in uniform_parameters(checks) {
        let uv = evaluator.point(t).ok_or_else(|| refused("pcurve evaluation"))?;
        let point = surface.eval(uv.x, uv.y).0;
        let expected = edge.point(parameter(t)).ok_or_else(|| refused("common edge evaluation"))?;
        max = max.max(point.dist(expected));
    }

    Ok((
        Curve2::Spline { knots: knots.into_iter().map(parameter).collect(), points: points.into_iter().map(|p| [p[0], p[1]]).collect() },
        mean_chart(&knots_and_derivatives),
        max,
    ))
}
