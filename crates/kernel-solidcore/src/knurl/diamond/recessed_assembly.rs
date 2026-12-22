use super::recessed_template::{Pocket, clip_pocket, pocket};
use crate as kernel;
use cad_geom::knurl::diamond::trim::{chart_tangent, inverse_screw_wall};
use cad_geom::knurl::diamond::{EndRows, MAX_TILES, axis_aligned, rows};
use cad_geom::{
    det::DetMath,
    knurl::{Input, Pattern, Plan},
};
use cad_geom::{
    knurl::cross_direct::{arc_controls, azimuth_axes},
    knurl::diagonal::{quarter_trim, quarters},
    plane_geom::PlaneGeom,
};
use solidcore_ops::{eval_curve::ExactCurve, knurl::diamond::trim_seeded};
use solidcore_record::{
    Plane, Vec3,
    brep::{Brep, Curve, Curve2, Edge, Face, Frame, Loop, OrientedEdge, OrientedFace, Shell, Surface, Vertex},
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::TAU;

fn edge_ids(face: &Face) -> BTreeSet<u32> {
    face.loops
        .iter()
        .flat_map(|cycle| match cycle {
            Loop::Edges { edges } => edges.iter().map(|edge| edge.edge).collect::<Vec<_>>(),
            _ => Vec::new(),
        })
        .collect()
}

fn cylinder(record: &Brep) -> Result<usize> {
    record.faces.iter().position(|face| matches!(face.surface, Surface::Cylinder { .. })).ok_or_else(|| "no cylindrical wall".into())
}

fn caps(body: &kernel::Body) -> Result<[(usize, f64); 2]> {
    let mut caps = Vec::new();
    for id in 0..body.face_count() {
        if let Some(plane) = body.planar_face(id) {
            if plane.normal().z.abs() > 0.9999999 {
                caps.push((id, plane.origin.z));
            }
        }
    }
    caps.sort_by(|a, b| a.1.total_cmp(&b.1));
    caps.try_into().map_err(|_| "expected two axial caps".into())
}

fn walk(record: &Brep, ids: &BTreeSet<u32>, from: u32, to: u32) -> Result<Vec<(u32, bool)>> {
    let mut unused = ids.clone();
    let mut route = Vec::new();
    let mut vertex = from;
    while !unused.is_empty() {
        let edge = *unused.iter().find(|&&id| record.edges[id as usize].vertices.contains(&vertex)).ok_or("disconnected template edge path")?;
        let [a, b] = record.edges[edge as usize].vertices;
        route.push((edge, a == vertex));
        unused.remove(&edge);
        vertex = if a == vertex { b } else { a };
    }
    if vertex != to {
        return Err("clipped template path has wrong end".into());
    }
    Ok(route)
}

fn angle(point: [f64; 3]) -> f64 {
    point[1].det_atan2(point[0])
}

fn project_plane(data: &Edge, face: &Face) -> Option<Curve2> {
    let Surface::Plane { origin, u_axis, v_axis } = face.surface else { return None };
    let [o, u, v] = [origin, u_axis, v_axis].map(Vec3::from);
    let uv_for = |point: [f64; 3], weight: f64| chart_tangent(u, v, Vec3::from(point) - o * weight);
    let curve = data.nurbs.as_ref().unwrap_or(&data.curve);
    let full_domain = |knots: &[f64]| knots.first().copied() == Some(data.interval[0]) && knots.last().copied() == Some(data.interval[1]);
    match curve {
        Curve::Line { start, end } if data.interval == [0., 1.] => {
            Some(Curve2::Spline { knots: vec![0., 0., 1., 1.], points: vec![uv_for(*start, 1.)?, uv_for(*end, 1.)?] })
        }
        Curve::Spline { knots, points } if full_domain(knots) => {
            Some(Curve2::Spline { knots: knots.clone(), points: points.iter().map(|&p| uv_for(p, 1.)).collect::<Option<_>>()? })
        }
        Curve::RationalSpline { knots, homogeneous } if full_domain(knots) => Some(Curve2::RationalSpline {
            knots: knots.clone(),
            homogeneous: homogeneous
                .iter()
                .map(|&[x, y, z, w]| {
                    let [u, v] = uv_for([x, y, z], w)?;
                    Some([u, v, w])
                })
                .collect::<Option<_>>()?,
        }),
        _ => None,
    }
}

fn use_at(
    record: &Brep,
    route: &[(u32, bool)],
    face: &Face,
    seed: Option<[f64; 2]>,
    inverse: Option<&dyn Fn(Vec3, Option<[f64; 2]>) -> Option<[f64; 2]>>,
) -> Result<Vec<OrientedEdge>> {
    route
        .iter()
        .map(|&(edge, forward)| {
            let data = &record.edges[edge as usize];
            if inverse.is_none()
                && let Some(pcurve) = project_plane(data, face)
            {
                return Ok(OrientedEdge { edge, forward, pcurve });
            }
            let curve = ExactCurve::read(data.nurbs.as_ref().unwrap_or(&data.curve)).map_err(|error| format!("{error:?}"))?;
            let first = if data.nurbs.is_some() { 32 } else { 12 };
            let mut samples = first;
            let (mut pcurve, mid, gap) = loop {
                let candidate = trim_seeded(&curve, data.interval, face, samples, 2e-6, seed, inverse)?;
                if candidate.2 < 2.0e-6 || samples >= 512 {
                    break candidate;
                }
                samples *= 2;
            };
            if let Some(seed) = seed {
                let turn = face.domain[0][1] - face.domain[0][0];
                let chart_turn = ((seed[0] - mid[0]) / turn).round() * turn;
                if let Curve2::Spline { points, .. } = &mut pcurve {
                    points.iter_mut().for_each(|point| point[0] += chart_turn);
                }
            }
            if gap >= 2e-6 {
                return Err(format!("edge {edge} chart fit gap {gap:.12} mm after {samples} spans").into());
            }
            Ok(OrientedEdge { edge, forward, pcurve })
        })
        .collect()
}

fn arc(record: &mut Brep, slot: Option<u32>, radius: f64, z: f64, ends: [u32; 2], angles: [f64; 2]) -> Result<u32> {
    let [x_axis, y_axis] = azimuth_axes(angles[0]);
    let frame = Frame { origin: [0., 0., z], x_axis, y_axis };
    let edge = Edge {
        curve: Curve::Circle { frame, radius },
        nurbs: Some(Curve::RationalSpline { knots: vec![0., 0., 0., 1., 1., 1.], homogeneous: arc_controls(radius, z, angles).into() }),
        vertices: ends,
        interval: [0., 1.],
        uses: Vec::new(),
        tolerance: record.tolerance,
    };
    if let Some(id) = slot {
        record.edges[id as usize] = edge;
        return Ok(id);
    }
    let at = u32::try_from(record.edges.len())?;
    record.edges.push(edge);
    Ok(at)
}

fn substitute_loop(face: &mut Face, rim: u32, pieces: &[OrientedEdge]) -> Result<()> {
    for cycle in &mut face.loops {
        let Loop::Edges { edges } = cycle else { continue };
        if let Some(at) = edges.iter().position(|use_| use_.edge == rim) {
            let forward = edges[at].forward;
            let insert = if forward {
                pieces.to_vec()
            } else {
                pieces
                    .iter()
                    .rev()
                    .cloned()
                    .map(|mut edge| {
                        edge.forward = !edge.forward;
                        edge
                    })
                    .collect()
            };
            edges.splice(at..=at, insert);
            return Ok(());
        }
    }
    Err("bottom rim was not found in its carrier loop".into())
}

#[derive(Clone, Copy, Debug)]
pub enum FaceRole {
    StockWall,
    StockCap { upper: bool, kept: bool },
    Profile { row: u32, sector: u32, role: u32 },
}

struct Ownership {
    faces: BTreeMap<u32, FaceRole>,
}

impl Ownership {
    fn set(&mut self, index: usize, role: FaceRole) -> Result<()> {
        self.faces.insert(u32::try_from(index)?, role);
        Ok(())
    }

    fn pocket(&mut self, first: usize, template: &Pocket, plan: &CopyPlan, row: u32, sector: u32) -> Result<()> {
        for (index, &face) in plan.face_ids.iter().enumerate() {
            let role = template.roles.get(face).copied().flatten().ok_or("a replicated pocket flank lost its source role")?;
            self.set(first + index, FaceRole::Profile { row, sector, role })?;
        }
        Ok(())
    }
}

struct CopyPlan {
    face_ids: Vec<usize>,
    edges: BTreeSet<u32>,
    vertices: BTreeSet<u32>,
    ends: [u32; 2],
    wall: Vec<(u32, bool)>,
    cap: Vec<(u32, bool)>,
    center: f64,
}

fn prepare(template: &kernel::Body, lower_cap: usize, direction: f64) -> Result<CopyPlan> {
    let record = template.record();
    let wall = cylinder(record)?;
    let cap_ids = caps(template)?.map(|(face, _)| face);
    let face_ids = (0..record.faces.len()).filter(|face| *face != wall && !cap_ids.contains(face)).collect::<Vec<_>>();
    let edges = face_ids.iter().flat_map(|&face| edge_ids(&record.faces[face])).collect::<BTreeSet<_>>();
    let vertices = edges.iter().flat_map(|&edge| record.edges[edge as usize].vertices).collect::<BTreeSet<_>>();
    let wall_edges = edge_ids(&record.faces[wall]).intersection(&edges).copied().collect::<BTreeSet<_>>();
    let cap_edges = edge_ids(&record.faces[lower_cap]).intersection(&edges).copied().collect::<BTreeSet<_>>();
    let vertices_on = |family: &BTreeSet<u32>| family.iter().flat_map(|&edge| record.edges[edge as usize].vertices).collect::<BTreeSet<_>>();
    let ends = vertices_on(&wall_edges).intersection(&vertices_on(&cap_edges)).copied().collect::<Vec<_>>();
    let [a, b] = ends.as_slice() else {
        return Err("notch must have exactly two rim vertices".into());
    };
    let at = |vertex: u32| angle(record.vertices[vertex as usize].point);
    let delta = (at(*b) - at(*a)).rem_euclid(TAU);
    let signed = if delta > TAU / 2.0 { delta - TAU } else { delta };
    let center = at(*a) + signed * 0.5;
    let ends = if direction * signed > 0.0 { [*a, *b] } else { [*b, *a] };
    let wall = walk(record, &wall_edges, ends[0], ends[1])?;
    let cap = walk(record, &cap_edges, ends[0], ends[1])?;
    Ok(CopyPlan { face_ids, edges, vertices, ends, wall, cap, center })
}

fn replicate(
    record: &mut Brep,
    template: &kernel::Body,
    plan: &CopyPlan,
    rotation: f64,
    translation: f64,
) -> Result<([u32; 2], Vec<(u32, bool)>, Vec<(u32, bool)>)> {
    let instance = kernel::transform(template, Vec3::new(0., 0., translation), Vec3::ZERO, Vec3::Z, rotation)?;
    let source = instance.record();
    let mut vertices = BTreeMap::new();
    let mut edges = BTreeMap::new();
    for &raw in &plan.vertices {
        vertices.insert(raw, u32::try_from(record.vertices.len())?);
        record.vertices.push(source.vertices[raw as usize].clone());
    }
    for &raw in &plan.edges {
        edges.insert(raw, u32::try_from(record.edges.len())?);
        let mut edge = source.edges[raw as usize].clone();
        edge.vertices = edge.vertices.map(|vertex| vertices[&vertex]);
        edge.uses.clear();
        record.edges.push(edge);
    }
    let [Shell::Faces { faces: source_orientations, .. }] = source.shells.as_slice() else {
        return Err("invalid template shell".into());
    };
    for &raw in &plan.face_ids {
        let face_number = u32::try_from(record.faces.len())?;
        let mut face = source.faces[raw].clone();
        for cycle in &mut face.loops {
            let Loop::Edges { edges: uses } = cycle else {
                return Err("unsupported vertex loop in notch".into());
            };
            for edge in uses {
                edge.edge = edges[&edge.edge];
            }
        }
        record.faces.push(face);
        let source_face = source_orientations.iter().find(|face| face.face as usize == raw).ok_or("missing template orientation")?;
        let [Shell::Faces { faces, .. }] = record.shells.as_mut_slice() else {
            return Err("invalid assembly shell".into());
        };
        faces.push(OrientedFace { face: face_number, forward: source_face.forward });
    }
    let path = |route: &[(u32, bool)]| route.iter().map(|&(edge, forward)| (edges[&edge], forward)).collect::<Vec<_>>();
    Ok((plan.ends.map(|id| vertices[&id]), path(&plan.wall), path(&plan.cap)))
}

fn axes(angle: f64, z: f64) -> Frame {
    let (s, c) = angle.det_sin_cos();
    Frame { origin: [0., 0., z], x_axis: [c, s, 0.], y_axis: [-s, c, 0.] }
}
fn use_(edge: u32, forward: bool, pcurve: Curve2) -> OrientedEdge {
    OrientedEdge { edge, forward, pcurve }
}
fn line(interval: [f64; 2], points: [[f64; 2]; 2]) -> Curve2 {
    Curve2::Spline { knots: vec![interval[0], interval[0], interval[1], interval[1]], points: points.into() }
}

fn canonical_carrier(radius: f64, height: f64, phase: f64, twist: f64, tolerance: f64) -> Result<kernel::Body> {
    let record = solidcore_ops::knurl::diamond::helical_carrier(radius, height, phase, twist, tolerance)?;
    Ok(kernel::Body::from_record(record)?)
}

struct Band<'a> {
    radius: f64,
    height: f64,
    phase: f64,
    rate: f64,
    count: u32,
    inverse: &'a dyn Fn(Vec3, Option<[f64; 2]>) -> Option<[f64; 2]>,
}

fn wall_arc(id: u32, span: [f64; 2], seam: f64, v: f64) -> Result<OrientedEdge> {
    let interval = span.map(|angle| (angle - seam).clamp(0., TAU));
    let (knots, homogeneous) = quarter_trim(interval, v).ok_or("cannot chart the exact cap arc on the quarter cylinder")?;
    Ok(OrientedEdge { edge: id, forward: true, pcurve: Curve2::RationalSpline { knots, homogeneous } })
}

fn circle_face(station: f64, radius: f64, up: bool, edges: Vec<OrientedEdge>) -> Face {
    let sign = if up { 1. } else { -1. };
    Face {
        surface: Surface::Plane { origin: [0., 0., station], u_axis: [1., 0., 0.], v_axis: [0., sign, 0.] },
        nurbs: None,
        domain: [[-radius, radius]; 2],
        loops: vec![Loop::Edges { edges }],
    }
}

fn append_face(record: &mut Brep, face: Face) -> Result<()> {
    let id = u32::try_from(record.faces.len())?;
    record.faces.push(face);
    let [Shell::Faces { faces, .. }] = record.shells.as_mut_slice() else {
        return Err("missing collar shell".into());
    };
    faces.push(OrientedFace { face: id, forward: true });
    Ok(())
}

fn reverse(mut edges: Vec<OrientedEdge>) -> Vec<OrientedEdge> {
    edges.reverse();
    edges.iter_mut().for_each(|edge| edge.forward = !edge.forward);
    edges
}

fn attach_collar(
    record: &mut Brep,
    seam_id: u32,
    seam: f64,
    radius: f64,
    station: f64,
    outside: f64,
    interface: Vec<(u32, [f64; 2])>,
    replace_cap: Option<usize>,
) -> Result<()> {
    let top = outside > station;
    let ring_point = record.vertices[seam_id as usize].point;
    let [x, y, _] = ring_point;
    let outside_point = [x, y, outside];
    let outer = u32::try_from(record.vertices.len())?;
    record.vertices.push(Vertex { point: outside_point, tolerance: record.tolerance });
    let (knots, at_inner) = quarters(ring_point, station);
    let (_, at_outer) = quarters(outside_point, outside);
    let cap_edge = u32::try_from(record.edges.len())?;
    record.edges.push(Edge {
        curve: Curve::Circle { frame: axes(seam, outside), radius },
        nurbs: Some(Curve::RationalSpline { knots: knots.clone(), homogeneous: at_outer.clone() }),
        vertices: [outer; 2],
        interval: [0., 4.],
        uses: Vec::new(),
        tolerance: record.tolerance,
    });
    let (lo, hi, lo_id, hi_id, min_point, max_point, min_controls, max_controls) = if top {
        (station, outside, seam_id, outer, ring_point, outside_point, at_inner, at_outer)
    } else {
        (outside, station, outer, seam_id, outside_point, ring_point, at_outer, at_inner)
    };
    let seam_edge = u32::try_from(record.edges.len())?;
    record.edges.push(Edge {
        curve: Curve::Line { start: min_point, end: max_point },
        nurbs: None,
        vertices: [lo_id, hi_id],
        interval: [0., 1.],
        uses: Vec::new(),
        tolerance: record.tolerance,
    });
    let band = interface.into_iter().map(|(id, angles)| wall_arc(id, angles, seam, station)).collect::<Result<Vec<_>>>()?;
    let rim = vec![use_(cap_edge, true, line([0., 4.], [[0., outside], [4., outside]]))];
    let (lower, upper) = if top { (band, rim) } else { (rim, band) };
    let mut outline = vec![use_(seam_edge, false, line([0., 1.], [[0., lo], [0., hi]]))];
    outline.extend(lower);
    outline.push(use_(seam_edge, true, line([0., 1.], [[4., lo], [4., hi]])));
    outline.extend(reverse(upper));
    let backing = Surface::RationalSpline {
        u_knots: knots.clone(),
        v_knots: vec![lo, lo, hi, hi],
        homogeneous: min_controls.iter().zip(&max_controls).map(|(&a, &b)| vec![a, b]).collect(),
    };
    let wall = Face {
        surface: Surface::Cylinder { frame: axes(seam, 0.), radius },
        nurbs: Some(backing),
        domain: [[0., 4.], [lo, hi]],
        loops: vec![Loop::Edges { edges: outline }],
    };
    if let Some(cap) = replace_cap {
        *record.faces.get_mut(cap).ok_or("missing internal cap to replace")? = wall;
        let [Shell::Faces { faces, .. }] = record.shells.as_mut_slice() else {
            return Err("missing shell for a cleared cap".into());
        };
        faces.iter_mut().find(|face| face.face as usize == cap).ok_or("missing original cap orientation")?.forward = true;
    } else {
        append_face(record, wall)?;
    }
    let sign = if top { 1. } else { -1. };
    let controls = if top { max_controls } else { min_controls };
    let cap_trim = Curve2::RationalSpline { knots, homogeneous: controls.into_iter().map(|p| [p[0], p[1] * sign, p[3]]).collect() };
    append_face(record, circle_face(outside, radius, top, vec![use_(cap_edge, top, cap_trim)]))?;
    Ok(())
}

fn end_row(
    record: &mut Brep,
    side: usize,
    cap: usize,
    template: &Pocket,
    station: f64,
    row_center: f64,
    outside: Option<f64>,
    band: &Band,
    ownership: &mut Ownership,
    row: u32,
) -> Result<()> {
    let template_cap =
        caps(&template.body)?.into_iter().min_by(|a, b| (a.1 - station).abs().total_cmp(&(b.1 - station).abs())).ok_or("template cap")?.0;
    let plate = record.faces[cap].clone();
    let wall = record.faces[side].clone();
    let [rim] = edge_ids(&plate).into_iter().collect::<Vec<_>>().try_into().map_err(|_| "expected one circular end edge")?;
    let seam_vertex = record.edges[rim as usize].vertices[0];
    let seam = band.phase + band.rate * station;
    let period = TAU / f64::from(band.count);
    let relative = (band.rate * (row_center - station) + period / 2.).rem_euclid(period);
    let plan = prepare(&template.body, template_cap, 1.)?;
    let mut wall_outline = Vec::new();
    let mut interface = Vec::new();
    let mut cap_outline = Vec::new();
    let mut closing_faces = Vec::new();
    let mut previous = (seam_vertex, seam);
    let seed = |theta: f64| {
        let u_approx = (theta - seam) * 4. / TAU;
        Some([u_approx, station / band.height])
    };
    for sector in 0..band.count {
        let center = seam + relative + period * f64::from(sector);
        let start = record.faces.len();
        let (ends, mouth, notch) = replicate(record, &template.body, &plan, center - plan.center, 0.)?;
        ownership.pocket(start, template, &plan, row, sector)?;
        let place = |vertex: u32| {
            let actual = angle(record.vertices[vertex as usize].point);
            actual + ((center - actual) / TAU).round() * TAU
        };
        let [a, b] = ends.map(place);
        if !(a > previous.1 && b > a) {
            return Err("end notch crosses the carrier seam or overlaps an adjacent pocket".into());
        }
        let id = arc(record, (sector == 0).then_some(rim), band.radius, station, [previous.0, ends[0]], [previous.1, a])?;
        wall_outline.push(wall_arc(id, [previous.1, a], seam, station / band.height)?);
        wall_outline.extend(use_at(record, &mouth, &wall, seed(center), Some(band.inverse))?);
        if let Some(outside) = outside {
            interface.push((id, [previous.1, a]));
            let closing = arc(record, None, band.radius, station, ends, [a, b])?;
            interface.push((closing, [a, b]));
            let up = outside < station;
            let mut boundary = circle_face(station, band.radius, up, Vec::new());
            let mut trims = use_at(record, &[(closing, true)], &boundary, None, None)?;
            trims.extend(reverse(use_at(record, &notch, &boundary, None, None)?));
            if !up {
                trims = reverse(trims);
            }
            boundary.loops = vec![Loop::Edges { edges: trims }];
            closing_faces.push(boundary);
        } else {
            cap_outline.extend(use_at(record, &[(id, true)], &plate, None, None)?);
            cap_outline.extend(use_at(record, &notch, &plate, None, None)?);
        }
        previous = (ends[1], b);
    }
    let end = seam + TAU;
    if end <= previous.1 {
        return Err("the final pocket meets the carrier seam".into());
    }
    let id = arc(record, None, band.radius, station, [previous.0, seam_vertex], [previous.1, end])?;
    wall_outline.push(wall_arc(id, [previous.1, end], seam, station / band.height)?);
    substitute_loop(&mut record.faces[side], rim, &wall_outline)?;
    let Some(outside) = outside else {
        cap_outline.extend(use_at(record, &[(id, true)], &plate, None, None)?);
        substitute_loop(&mut record.faces[cap], rim, &cap_outline)?;
        return Ok(());
    };
    interface.push((id, [previous.1, end]));
    let mut faces = closing_faces.into_iter();
    record.faces[cap] = faces.next().ok_or("missing groove termination")?;
    let [Shell::Faces { faces: oriented, .. }] = record.shells.as_mut_slice() else {
        return Err("missing collar shell".into());
    };
    oriented.iter_mut().find(|f| f.face as usize == cap).ok_or("missing original cap")?.forward = true;
    let termination = if outside > station { 5 } else { 4 };
    ownership.set(cap, FaceRole::Profile { row, sector: 0, role: termination })?;
    for (sector, face) in faces.enumerate() {
        ownership.set(record.faces.len(), FaceRole::Profile { row, sector: u32::try_from(sector + 1)?, role: termination })?;
        append_face(record, face)?;
    }
    ownership.set(record.faces.len(), FaceRole::StockWall)?;
    ownership.set(record.faces.len() + 1, FaceRole::StockCap { upper: outside > station, kept: true })?;
    attach_collar(record, seam_vertex, seam, band.radius, station, outside, interface, None)?;
    Ok(())
}

fn complete_plan(template: &kernel::Body) -> Result<CopyPlan> {
    let record = template.record();
    let wall = cylinder(record)?;
    let cap_ids = caps(template)?.map(|(face, _)| face);
    let face_ids = (0..record.faces.len()).filter(|face| *face != wall && !cap_ids.contains(face)).collect::<Vec<_>>();
    let edges = face_ids.iter().flat_map(|&face| edge_ids(&record.faces[face])).collect::<BTreeSet<_>>();
    let vertices = edges.iter().flat_map(|&edge| record.edges[edge as usize].vertices).collect::<BTreeSet<_>>();
    let mouth = record.faces[wall]
        .loops
        .iter()
        .find_map(|cycle| match cycle {
            Loop::Edges { edges: uses } if uses.len() == 4 && uses.iter().all(|edge| edges.contains(&edge.edge)) => Some(uses),
            _ => None,
        })
        .ok_or("missing full pocket wall loop")?;
    let wall = mouth.iter().map(|edge| (edge.edge, edge.forward)).collect();
    let first = record.edges[mouth[0].edge as usize].vertices[0];
    let points = mouth.iter().map(|e| record.vertices[record.edges[e.edge as usize].vertices[0] as usize].point);
    let (x, y) = points.fold((0., 0.), |(x, y), point| (x + point[0], y + point[1]));
    Ok(CopyPlan { face_ids, edges, vertices, ends: [first; 2], wall, cap: Vec::new(), center: y.det_atan2(x) })
}

fn clear_upper(record: &mut Brep, cap: usize, band: &Band, outside: Option<f64>, ownership: &mut Ownership) -> Result<()> {
    let Some(outside) = outside else {
        return ownership.set(cap, FaceRole::StockCap { upper: true, kept: true });
    };
    let [rim] = edge_ids(record.faces.get(cap).ok_or("missing clear upper cap")?)
        .into_iter()
        .collect::<Vec<_>>()
        .try_into()
        .map_err(|_| "the clear cap must have exactly one complete circular rim")?;
    let vertex = record.edges.get(rim as usize).ok_or("missing clear upper rim")?.vertices[0];
    let seam = band.phase + band.rate * band.height;
    ownership.set(cap, FaceRole::StockWall)?;
    ownership.set(record.faces.len(), FaceRole::StockCap { upper: true, kept: true })?;
    attach_collar(record, vertex, seam, band.radius, band.height, outside, vec![(rim, [seam, seam + TAU])], Some(cap))
}

pub struct DirectRequest {
    pub radius: f64,
    pub pitch: f64,
    pub depth: f64,
    pub included: f64,
    pub helix: f64,
    pub height: f64,
    pub band: [f64; 2],
    pub tolerance: f64,
    pub record_tolerance: f64,
}

pub struct DirectBand {
    pub body: kernel::Body,
    pub bounds_certificate: bool,
    pub end_rows: EndRows,
    pub intact_rims: [Option<usize>; 2],
    pub faces: Vec<FaceRole>,
}

fn local_station(body: &kernel::Body) -> Result<f64> {
    Ok(caps(body)?[0].1)
}

fn untouched_circle(body: &kernel::Body, frame: Plane, radius: f64, station: f64, tolerance: f64) -> Result<usize> {
    let mut at = (0..body.edge_count()).filter(|&id| {
        matches!(body.edge_curve_kind(id), kernel::EdgeCurveKind::Circle { radius: r, span, .. }
            if (r-radius).abs() <= tolerance && (span.abs()-TAU).abs()*radius <= tolerance)
            && body.edge_curve(id).and_then(|curve| curve.point(curve.interval()[0])).is_some_and(|p| (frame.height(p) - station).abs() <= tolerance)
    });
    let edge = at.next().ok_or("a retained stock rim is missing")?;
    if at.next().is_some() {
        return Err("a retained stock rim is ambiguous".into());
    }
    Ok(edge)
}

/// Build exact cap/collar boundaries from clipped in-memory pocket templates.
/// This qualification route admits a single clipped pocket row at each end.
pub fn build(request: DirectRequest, frame: Plane, mut cancelled: impl FnMut() -> bool) -> Result<DirectBand> {
    let DirectRequest { radius, pitch, depth, included, helix, height, band, tolerance, record_tolerance } = request;
    let [lo, hi] = band;
    let length = hi - lo;
    let plan = Plan::new(Input {
        pattern: Pattern::DiamondRecessed,
        radius,
        height,
        pitch,
        depth,
        angle: included,
        helix_angle: Some(helix),
        offset: lo,
        length,
        phase: 0.,
        protected_radius: 0.,
        tolerance,
        max_grooves: 500,
        max_intersections: MAX_TILES,
    })?;
    let [lo, hi] = plan.band();
    let length = hi - lo;
    let end_rows = rows(plan, tolerance, 500, MAX_TILES).map_err(|why| format!("the proposed Diamond end geometry was refused: {why:?}"))?;
    let EndRows { count, angular_period: period, axial_step: row_height, last, cap_rise, last_interior, pocket_half_height } = end_rows;
    let template = solidcraft_profile::span("kernel", "knurl.diamond.seed");
    let rate = period / (2.0 * row_height);
    let (whole, center, half_span) = pocket(radius, depth, pitch, included, helix, tolerance, &mut cancelled)?;
    if (half_span - pocket_half_height).abs() > tolerance {
        return Err("the native pocket trim disagrees with its mathematical planner".into());
    }
    let a = clip_pocket(&whole, center, 0., half_span, tolerance)?;
    let lower_station = local_station(&a.body)?;
    let lower = a.moved(Vec3::new(0., 0., -lower_station), Vec3::Z, 0., false)?;
    // The two helical families are interchanged by reversing axial and
    // azimuthal coordinates, so this rigid half-turn gives the upper cut.
    let upper = if let Some(rise) = cap_rise {
        let clipped = clip_pocket(&whole, center, rise, half_span, tolerance)?;
        let upper_station = local_station(&clipped.body)?;
        Some(clipped.moved(Vec3::new(0., 0., length + upper_station), Vec3::X, TAU / 2., true)?)
    } else {
        None
    };
    let phase = -period * 0.5;
    let stock = canonical_carrier(radius, length, phase, rate * length, record_tolerance)?;
    let [(below, _), (above, _)] = caps(&stock)?;
    let side = cylinder(stock.record())?;
    let seam = stock.record().edges.iter().find(|edge| edge.vertices[0] != edge.vertices[1]).ok_or("carrier seam")?;
    let seam = ExactCurve::read(&seam.curve).map_err(|error| format!("{error:?}"))?;
    drop(template);
    let assembly = solidcraft_profile::span("kernel", "knurl.diamond.assemble");
    let inverse = |point, seed| inverse_screw_wall(length, point, seed, |v| seam.at([0., 1.], v), |v| seam.point(v));
    let data = Band { radius, height: length, phase, rate, count, inverse: &inverse };
    let mut record = stock.record().clone();
    let mut ownership = Ownership { faces: BTreeMap::new() };
    ownership.set(side, FaceRole::StockWall)?;
    ownership.set(below, FaceRole::StockCap { upper: false, kept: false })?;
    ownership.set(above, FaceRole::StockCap { upper: true, kept: false })?;
    let collar = [lo > tolerance, hi < height - tolerance];
    end_row(&mut record, side, below, &lower, 0., 0., collar[0].then_some(-lo), &data, &mut ownership, 0)?;
    let outside = collar[1].then_some(height - lo);
    if let Some(upper) = &upper {
        end_row(&mut record, side, above, upper, length, f64::from(last) * row_height, outside, &data, &mut ownership, last)?;
    } else {
        clear_upper(&mut record, above, &data, outside, &mut ownership)?;
    }
    let op = complete_plan(&whole.body)?;
    let wall = record.faces[side].clone();
    for row in 1..=last_interior {
        let z = f64::from(row) * row_height;
        for sector in 0..count {
            if cancelled() {
                return Err("periodic knurl cancelled".into());
            }
            let angle = phase + rate * z + (f64::from(sector) + 0.5) * period;
            let start = record.faces.len();
            let (_, mouth, _) = replicate(&mut record, &whole.body, &op, angle - op.center, z - center)?;
            ownership.pocket(start, &whole, &op, row, sector)?;
            let seed = Some([(f64::from(sector) + 0.5) * 4. / f64::from(count), z / length]);
            let hole = use_at(&record, &mouth, &wall, seed, Some(&inverse))?;
            record.faces[side].loops.push(Loop::Edges { edges: hole });
        }
    }
    let canonical = record.canonical()?;
    let faces = canonical
        .faces
        .iter()
        .map(|face| ownership.faces.get(face).copied().ok_or("a canonical Diamond face lost ownership"))
        .collect::<std::result::Result<Vec<_>, _>>()?;
    canonical.brep.validate_built()?;
    let local = kernel::Body::from_record(canonical.brep)?;
    let axis = frame.normal();
    let pose = solidcore_ops::affine::from_frame(frame.origin + axis * lo, [frame.x, frame.y, axis]);
    let body = kernel::transform_matrix(&local, pose)?;
    let placement = body.history().ok_or("rigid placement of the Diamond result lost its lineage")?;
    if placement.faces.len() != faces.len()
        || placement
            .faces
            .iter()
            .enumerate()
            .any(|(index, transfer)| transfer.origins != [kernel::history::FaceOrigin::Face { operand: 0, face: index }])
    {
        return Err("rigid placement reordered the Diamond faces".into());
    }
    drop(assembly);
    let validation = solidcraft_profile::span("kernel", "knurl.validate");
    let checked = kernel::validity::knurl_validity(&body)?;
    if !checked.ok() || !matches!(checked.smlib, Some(kernel::SmlibCheck::Valid)) || body.lumps()?.len() != 1 {
        return Err("direct Recessed Diamond failed full kernel validation".into());
    }
    drop(validation);
    let mut intact_rims = [None, None];
    for (end, station) in [0., height].into_iter().enumerate() {
        if collar[end] || (end == 1 && upper.is_none()) {
            intact_rims[end] = Some(untouched_circle(&body, frame, radius, station, tolerance)?);
        }
    }
    // Both full stock circles are sufficient for arbitrary pose; in an
    // exactly axis-aligned chart, an untouched land in one full helical
    // repeat suffices for every lateral support and retained cap centers
    // give exact axial support for either clipped band end.
    let axis_aligned = axis_aligned([axis.x, axis.y, axis.z]);
    let bounds_certificate = intact_rims.iter().all(Option::is_some) || (axis_aligned && length >= 2.0 * row_height);
    Ok(DirectBand { body, bounds_certificate, end_rows, intact_rims, faces })
}
