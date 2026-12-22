//! Schematic centerlines and pockets for display. Samples lie on the crest
//! cylinder and are never used for modeling, selection, or export.

use cad_values::Vec3;

use super::{CylinderChart, Pattern, Plan};
use crate::vec_geom::Vec3Geom;

/// Evaluate line segments for one cosmetic band, within a display work budget.
pub fn segments(plan: Plan, chart: CylinderChart, limit: usize) -> Vec<[Vec3; 2]> {
    let mut strokes = Vec::new();
    let [lo, hi] = plan.band;
    let length = hi - lo;
    let mut line = |a: [f64; 2], b: [f64; 2], pieces: usize| {
        let (a, b) = if a[1] <= b[1] { (a, b) } else { (b, a) };
        if b[1] < lo || hi < a[1] {
            return;
        }
        let dz = b[1] - a[1];
        let [start, end] = if dz > 0.0 {
            [(lo.max(a[1]) - a[1]) / dz, (hi.min(b[1]) - a[1]) / dz]
        } else {
            [0.0, 1.0]
        };
        if end <= start {
            return;
        }
        let at = |i| {
            let t = start + (end - start) * i as f64 / pieces as f64;
            chart
                .to_world(a[0] + t * (b[0] - a[0]), a[1] + t * dz, plan.radius)
                .ok()
        };
        for i in 0..pieces {
            if strokes.len() >= limit {
                break;
            }
            if let (Some(a), Some(b)) = (at(i), at(i + 1)) {
                strokes.push([a, b]);
            }
        }
    };
    if matches!(
        plan.pattern,
        Pattern::DiamondRecessed | Pattern::CrossRecessed
    ) {
        let Some(second) = plan.second else {
            return strokes;
        };
        let stride = (plan.crossings as usize)
            .div_ceil((limit / 12).max(1))
            .max(1);
        for i in (0..plan.crossings).step_by(stride) {
            let Some([x, z]) = plan.intersection(i) else {
                break;
            };
            let a = plan.first.half_width;
            let b = second.half_width;
            let points = if let Some(slope) = second.slope() {
                let slope = slope.abs();
                let point = |first: f64, second: f64| {
                    [
                        x + (first + second) * 0.5,
                        z + (first - second) / (2.0 * slope),
                    ]
                };
                [point(-a, -b), point(a, -b), point(a, b), point(-a, b)]
            } else {
                [
                    [x - a, z - b],
                    [x + a, z - b],
                    [x + a, z + b],
                    [x - a, z + b],
                ]
            };
            for (&a, &b) in points.iter().zip(points.iter().cycle().skip(1)) {
                line(a, b, 3);
            }
        }
    } else {
        let family_budget = limit / (1 + usize::from(plan.second.is_some()));
        if family_budget == 0 {
            return strokes;
        }
        for family in plan.families().into_iter().flatten() {
            if let Some(slope) = family.slope() {
                let drift = slope * length;
                let samples = ((drift.abs() / plan.radius / 0.035)
                    .max(length)
                    .ceil()
                    .clamp(1.0, 512.0) as usize)
                    .min(family_budget);
                let stride = (family.count as usize)
                    .div_ceil((family_budget / samples).max(1))
                    .max(1);
                for index in (0..family.count).step_by(stride) {
                    let x = family.phase + f64::from(index) * family.pitch;
                    line([x, lo], [x + drift, hi], samples);
                }
            } else {
                let samples = 128.min(family_budget);
                let stride = (family.count as usize)
                    .div_ceil((family_budget / samples).max(1))
                    .max(1);
                for index in (0..family.count).step_by(stride) {
                    let z = lo + family.phase + f64::from(index) * family.pitch;
                    line([0.0, z], [plan.circumference, z], samples);
                }
            }
        }
    }
    strokes
}

/// Match an exact cylindrical surface to the intended cosmetic carrier.
pub fn same_cylinder(
    [origin, axis]: [Vec3; 2],
    radius: f64,
    [other_origin, other_axis]: [Vec3; 2],
    other_radius: f64,
    tolerance: f64,
) -> bool {
    let offset = other_origin - origin;
    axis.dot(other_axis).abs() >= 1.0 - 1e-8
        && (offset - axis * offset.dot(axis)).len() <= tolerance
        && (radius - other_radius).abs() <= tolerance
}

/// A purely visual sample containing the original triangle position and normal.
#[derive(Clone, Copy)]
struct Vertex {
    point: Vec3,
    normal: Vec3,
    x: f64,
    z: f64,
}

impl Vertex {
    fn lerp(self, other: Self, t: f64) -> Self {
        Self {
            point: self.point + (other.point - self.point) * t,
            normal: self.normal + (other.normal - self.normal) * t,
            x: self.x + (other.x - self.x) * t,
            z: self.z + (other.z - self.z) * t,
        }
    }
}

/// Refine the raster mesh for a material effect on the selected cylindrical faces.
/// All new positions are inside existing triangles, including at the band ends.
/// This is a display buffer and is deliberately independent of the saved mesh and B-rep.
pub fn relief_mesh(
    mesh: &cad_mesh::Mesh, faces: &[(u32, Plan, CylinderChart)], limit: usize,
) -> Option<cad_mesh::Mesh> {
    if faces.is_empty() || mesh.triangle_count() > limit {
        return None;
    }
    // Coarsen all marked faces together if a complete representation hits the
    // work cap. Truncating the mesh here would leave an unmarked angular sector.
    let profiles = [
        &[-1.0, -0.58, 0.0, 0.58, 1.0][..],
        &[-1.0, -0.58, 0.58, 1.0][..],
        &[-0.58, 0.58][..],
    ];
    let crossings = faces.iter().map(|(_, plan, _)| plan.intersection_count()).fold(0_u64, u64::saturating_add);
    let quality = usize::from(crossings.saturating_mul(18) > limit as u64);
    for cuts in profiles.into_iter().skip(quality) {
        if let Some(result) = relief_mesh_at(mesh, faces, limit, cuts) {
            return Some(result);
        }
    }
    None
}

fn relief_mesh_at(mesh: &cad_mesh::Mesh, faces: &[(u32, Plan, CylinderChart)], limit: usize, cuts: &[f64]) -> Option<cad_mesh::Mesh> {
    use std::collections::BTreeMap;
    let mut carriers = BTreeMap::<u32, Vec<(Plan, CylinderChart)>>::new();
    for &(face, plan, chart) in faces {
        carriers.entry(face).or_default().push((plan, chart));
    }
    let mut out = cad_mesh::Mesh {
        positions: mesh.positions.clone(), normals: mesh.normals.clone(), edges: mesh.edges.clone(),
        edge_faces: mesh.edge_faces.clone(), seams: mesh.seams.clone(), smooth_edges: mesh.smooth_edges.clone(),
        sharp_edges: mesh.sharp_edges.clone(), display_only_edges: mesh.display_only_edges,
        ..Default::default()
    };
    for (&triangle, &face) in mesh.triangles.iter().zip(&mesh.tri_face) {
        let Some(marks) = carriers.get(&face) else {
            if out.triangles.len() >= limit { return None; }
            out.triangles.push(triangle);
            out.tri_face.push(face);
            continue;
        };
        let [a, b, c] = mesh.tri(&triangle)?;
        let [na, nb, nc] = triangle.map(|i| mesh.normals.get(i as usize).copied().unwrap_or_default());
        let raw = |point, normal| Vertex { point, normal, x: 0.0, z: 0.0 };
        let mut remaining = vec![vec![raw(a, na), raw(b, nb), raw(c, nc)]];
        // The latest feature controls an overlap. Other bands on the carrier
        // remain visible, because only the part inside a newer band is consumed.
        for &(plan, chart) in marks.iter().rev() {
            let [lo, hi] = plan.band();
            let mut outside = Vec::new();
            for mut polygon in remaining {
                develop_polygon(&mut polygon, chart, plan.circumference())?;
                for part in [clip(&polygon, lo, false), clip(&polygon, hi, true)] {
                    if part.len() >= 3 {
                        outside.push(part);
                    }
                }
                let inside = clip(&clip(&polygon, lo, true), hi, false);
                for first_strip in strips(inside, plan.first, lo, cuts, limit)? {
                    let both = if let Some(second) = plan.second {
                        strips(first_strip, second, lo, cuts, limit)?
                    } else {
                        vec![first_strip]
                    };
                    for piece in both {
                        for sides in piece.get(1..).unwrap_or_default().windows(2) {
                            emit(&mut out, [piece[0], sides[0], sides[1]], face, Some((plan, chart)), limit)?;
                        }
                    }
                }
            }
            remaining = outside;
        }
        for polygon in remaining {
            for sides in polygon.get(1..).unwrap_or_default().windows(2) {
                emit(&mut out, [polygon[0], sides[0], sides[1]], face, None, limit)?;
            }
        }
    }
    Some(out)
}

fn develop_polygon(polygon: &mut [Vertex], chart: CylinderChart, turn: f64) -> Option<()> {
    let origin = chart.from_world(polygon.first()?.point).ok()?.x;
    for vertex in polygon {
        let point = chart.from_world(vertex.point).ok()?;
        vertex.x = point.x - ((point.x - origin) / turn).round() * turn;
        vertex.z = point.z;
    }
    Some(())
}

fn section_coordinate(family: super::Family, v: Vertex, origin: f64) -> f64 {
    let z = v.z - origin;
    let station = family.slope().map_or(z, |slope| v.x - slope * z);
    station - family.phase
}

fn strips(
    polygon: Vec<Vertex>, family: super::Family, origin: f64, cuts: &[f64], limit: usize,
) -> Option<Vec<Vec<Vertex>>> {
    let coordinate = |v| section_coordinate(family, v, origin);
    let [lo, hi] = polygon.iter().map(|&v| coordinate(v)).fold(
        [f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], value| [lo.min(value), hi.max(value)],
    );
    if polygon.len() < 3 || lo == hi {
        return Some(vec![polygon]);
    }
    let first = ((lo - family.half_width) / family.pitch).floor() as i64;
    let last = ((hi + family.half_width) / family.pitch).ceil() as i64;
    if last.saturating_sub(first) > limit as i64 {
        return None;
    }
    let mut pieces = Vec::new();
    let mut remaining = polygon;
    for index in first..=last {
        for &cut in cuts {
            let level = index as f64 * family.pitch + cut * family.half_width;
            if lo < level && level < hi {
                let (lower, upper) = divide(&remaining, coordinate, level);
                if lower.len() >= 3 {
                    pieces.push(lower);
                }
                remaining = upper;
                if remaining.len() < 3 {
                    return Some(pieces);
                }
            }
        }
    }
    pieces.push(remaining);
    Some(pieces)
}

fn clip(vertices: &[Vertex], level: f64, keep_above: bool) -> Vec<Vertex> {
    let (below, above) = divide(vertices, |vertex| vertex.z, level);
    if keep_above { above } else { below }
}

fn divide(vertices: &[Vertex], coordinate: impl Fn(Vertex) -> f64, level: f64) -> (Vec<Vertex>, Vec<Vertex>) {
    let mut below = Vec::with_capacity(6);
    let mut above = Vec::with_capacity(6);
    for (&a, &b) in vertices.iter().zip(vertices.iter().cycle().skip(1)) {
        let a_value = coordinate(a);
        let b_value = coordinate(b);
        if a_value <= level {
            below.push(a);
        }
        if a_value >= level {
            above.push(a);
        }
        if (a_value < level && b_value > level) || (a_value > level && b_value < level) {
            let t = (level - a_value) / (b_value - a_value);
            let point = a.lerp(b, t);
            below.push(point);
            above.push(point);
        }
    }
    (below, above)
}

fn emit(out: &mut cad_mesh::Mesh, triangle: [Vertex; 3], face: u32, mark: Option<(Plan, CylinderChart)>, limit: usize) -> Option<()> {
    let [a, b, c] = triangle.map(|v| v.point);
    if (b - a).cross(c - a).len2() == 0.0 {
        return Some(());
    }
    if out.triangles.len() >= limit {
        return None;
    }
    let start = u32::try_from(out.positions.len()).ok()?;
    out.positions.extend([a, b, c]);
    out.normals.extend(triangle.map(|v| mark.map_or(v.normal, |(plan, chart)| relief_normal(plan, chart, v))));
    out.triangles.push([start, start + 1, start + 2]);
    out.tri_face.push(face);
    Some(())
}

fn relief_normal(plan: Plan, chart: CylinderChart, v: Vertex) -> Vec3 {
    use crate::det::DetMath;
    use crate::plane_geom::PlaneGeom;

    let [lo, _] = plan.band();
    let z = v.z - lo;
    let groove = |family: super::Family| {
        let (dx, dz) = family.slope().map_or((0.0, 1.0), |slope| (1.0, -slope));
        let phase = dx * v.x + dz * z - family.phase;
        let delta = phase - (phase / family.pitch).round() * family.pitch;
        if delta.abs() >= family.half_width {
            return (0.0, 0.0, 0.0);
        }
        // A rounded normal-map profile makes the flank visible under raster
        // lighting. No radial displacement is applied to raster positions.
        let angle = std::f64::consts::PI * delta / family.half_width;
        let (sin, cos) = angle.det_sin_cos();
        let gradient = -0.42 * plan.depth * sin / family.half_width;
        (1.0 + cos, gradient * dx, gradient * dz)
    };
    let first = groove(plan.first);
    let (_, du, dz) = if let Some(second) = plan.second {
        let second = groove(second);
        if matches!(plan.pattern, Pattern::DiamondRecessed | Pattern::CrossRecessed) {
            if first.0 <= second.0 { first } else { second }
        } else if first.0 >= second.0 { first } else { second }
    } else {
        first
    };
    let axis = chart.frame.normal();
    let tangent = axis.cross(v.normal).normalized().unwrap_or_default();
    (v.normal + tangent * du + axis * dz).normalized().unwrap_or(v.normal)
}
