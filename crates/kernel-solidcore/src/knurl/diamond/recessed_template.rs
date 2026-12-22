use crate as kernel;
use cad_geom::knurl::diamond::{pocket::PocketSection, trim::uniform_parameters};
use cad_geom::plane_geom::PlaneGeom;
use cad_geom::{
    knurl::{
        Input, Pattern, Plan,
        diamond::trim::{Sample, hermite},
    },
    vec_geom::Vec3Geom,
};
use solidcore_ops::{
    eval_curve::ExactCurve,
    knurl::{Role, diagonal},
};
use solidcore_record::{
    Plane, Vec3,
    brep::{Brep, Curve, Curve2, Edge, Face, Loop, OrientedEdge, OrientedFace, Shell, Surface, Vertex},
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

fn spline(knots: Vec<f64>, points: Vec<[f64; 3]>) -> Curve {
    Curve::Spline { knots, points }
}
fn trim(edge: &ExactCurve, face: &Face, count: usize) -> Result<(Curve2, [f64; 2], f64)> {
    let result = solidcore_ops::knurl::diamond::trim_seeded(edge, [0., 1.], face, count, 2e-6, None, None)?;
    if result.2 >= 2e-6 {
        return Err(format!("paired trim gap {:.12} mm exceeds the qualification limit", result.2).into());
    }
    Ok(result)
}

fn shell_add(record: &mut Brep, index: u32) -> Result<()> {
    let [Shell::Faces { faces, .. }] = record.shells.as_mut_slice() else {
        return Err("expected one stock shell".into());
    };
    faces.push(OrientedFace { face: index, forward: true });
    Ok(())
}

pub struct Pocket {
    pub body: kernel::Body,
    pub roles: Vec<Option<u32>>,
}

impl Pocket {
    /// The adapter expects rigid placement to preserve canonical face order.
    pub fn moved(self, translation: Vec3, axis: Vec3, angle: f64, upper: bool) -> Result<Self> {
        use kernel::history::FaceOrigin;
        let body = kernel::transform(&self.body, translation, Vec3::ZERO, axis, angle)?;
        let history = body.history().ok_or("a rigid pocket placement lost its ancestry")?;
        if history.faces.len() != self.roles.len()
            || !history.faces.iter().enumerate().all(|(index, face)| face.origins == [FaceOrigin::Face { operand: 0, face: index }])
        {
            return Err("a rigid pocket placement changed its face order".into());
        }
        let roles = self.roles.into_iter().map(|role| role.map(|label| if upper { (label + 2) % 4 } else { label })).collect();
        Ok(Self { body, roles })
    }
}

/// Make the analytic flank template in memory. The stock is a temporary
/// carrier for a single pocket; it never becomes an output operand.
pub fn pocket(
    radius: f64,
    depth: f64,
    pitch: f64,
    included: f64,
    angle: f64,
    tolerance: f64,
    mut cancelled: impl FnMut() -> bool,
) -> Result<(Pocket, f64, f64)> {
    let section = PocketSection::new(radius, depth, included, angle, tolerance)
        .ok_or("the Recessed Diamond pocket does not resolve at this depth and helix angle")?;
    let height = section.carrier_height();
    let stock = kernel::cylinder(Vec3::ZERO, Vec3::Z, radius, height)?;
    let mut record = stock.record().clone();
    let wall = record.faces.iter().position(|face| matches!(face.surface, Surface::Cylinder { .. })).ok_or("stock wall")?;
    let Surface::Cylinder { frame: cylinder, .. } = &record.faces[wall].surface else {
        return Err("not a cylinder".into());
    };
    let theta0 = section.azimuth(cylinder.x_axis);
    let mut flanks = Vec::new();
    let mut delta = 0.0;
    for (pattern, hand) in [(Pattern::DiagonalRight, 1.), (Pattern::DiagonalLeft, -1.)] {
        if cancelled() {
            return Err("periodic knurl cancelled".into());
        }
        let plan = Plan::new(Input {
            pattern,
            radius,
            height,
            pitch,
            depth,
            angle: included,
            helix_angle: Some(angle),
            offset: 0.,
            length: height,
            phase: 0.,
            protected_radius: 0.,
            tolerance,
            max_grooves: 500,
            max_intersections: 0,
        })
        .map_err(|e| e.to_string())?;
        delta = section.angular_mouth(plan.families()[0].ok_or("groove family")?.mouth_half_width());
        // A small backing error in one flank accumulates across thousands
        // of rotated pockets. Keep the template fit at 0.1 nm.
        let built = diagonal(plan, height, stock.tolerance(), 1e-7, &mut cancelled)?;
        let canonical = built.record.canonical()?;
        let raw = kernel::Body::from_record(canonical.brep)?;
        let rotation = section.rotation(theta0, hand);
        let moved = kernel::transform(&raw, Vec3::ZERO, Vec3::ZERO, Vec3::Z, rotation)?;
        for second in [false, true] {
            let original =
                built.roles.iter().position(|role| matches!(role,Role::Flank{index:0,second:side} if *side==second)).ok_or("missing flank")?;
            let canon = canonical.faces.iter().position(|&source| source as usize == original).ok_or("missing canonical role")?;
            let face = moved.record().faces.get(canon).ok_or("missing moved face")?.clone();
            if !matches!(face.surface, Surface::Sweep { .. }) {
                return Err("missing analytic screw flank".into());
            }
            flanks.push(face);
        }
    }
    let corners = section.corners(theta0, delta);
    let base = u32::try_from(record.vertices.len())?;
    for corner in corners {
        record.vertices.push(Vertex { point: section.mouth_point(corner), tolerance: stock.tolerance() });
    }
    record.vertices.push(Vertex { point: section.tip(theta0), tolerance: stock.tolerance() });
    let face_by_side = [1, 2, 0, 3]; // east–south, south–west, west–north, north–east
    let exact = |face: &Face| face.nurbs.as_ref().unwrap_or(&face.surface).clone();
    let mut spoke = Vec::new();
    let mut mouth = Vec::new();
    let mut hole = Vec::new();
    let mut errors = Vec::new();
    let add_edge = |record: &mut Brep, vertices: [u32; 2], surfaces: [Surface; 2], samples: Vec<Sample>| -> Result<(u32, ExactCurve)> {
        let (knots, points) = hermite(&samples).ok_or("the pocket edge has no spline spans")?;
        let leader = spline(knots, points);
        let curve = Curve::SurfaceIntersection { surfaces: surfaces.map(Box::new), leader: Box::new(leader.clone()), tolerance: 1e-6 };
        let eval = ExactCurve::read(&curve).map_err(|e| format!("{e:?}"))?;
        let id = u32::try_from(record.edges.len())?;
        let curve = {
            let support = ExactCurve::read(&leader).map_err(|e| format!("{e:?}"))?;
            let mut max_deviation: f64 = 0.;
            for j in 0..=256 {
                let t = f64::from(j) / 256.;
                let a = eval.point(t).ok_or("trace sample")?;
                let b = support.point(t).ok_or("backing sample")?;
                max_deviation = max_deviation.max(a.dist(b));
            }
            if max_deviation > 1e-6 {
                return Err("pocket backing curve exceeded the edge tolerance".into());
            }
            leader
        };
        record.edges.push(Edge { curve, nurbs: None, vertices, interval: [0., 1.], uses: Vec::new(), tolerance: stock.tolerance() });
        Ok((id, eval))
    };

    for (i, corner) in corners.into_iter().enumerate() {
        let side = face_by_side[i];
        let other = face_by_side[(i + 3) % 4];
        let samples = uniform_parameters(8).map(|t| section.spoke(corner, delta, t)).collect::<Vec<_>>();
        let vertices = [base + 4, base + i as u32];
        if i % 2 == 0 {
            let id = u32::try_from(record.edges.len())?;
            let p = record.vertices[vertices[0] as usize].point;
            let q = record.vertices[vertices[1] as usize].point;
            let line = Curve::Line { start: p, end: q };
            let eval = ExactCurve::read(&line).map_err(|e| format!("{e:?}"))?;
            record.edges.push(Edge { curve: line, nurbs: None, vertices, interval: [0., 1.], uses: Vec::new(), tolerance: stock.tolerance() });
            spoke.push((id, eval));
        } else {
            spoke.push(add_edge(&mut record, vertices, [exact(&flanks[side]), exact(&flanks[other])], samples)?);
        }
    }

    for (i, corner) in corners.into_iter().enumerate() {
        let next = corners[(i + 1) % 4];
        let side = face_by_side[i];
        let samples = uniform_parameters(8).map(|t| section.mouth_trace(corner, next, t)).collect::<Vec<_>>();
        let surfaces = [exact(&flanks[side]), exact(&record.faces[wall])];
        let (id, eval) = add_edge(&mut record, [base + i as u32, base + (i as u32 + 1) % 4], surfaces, samples)?;
        let (pcurve, _, gap) = trim(&eval, &record.faces[wall], 8)?;
        errors.push(gap);
        hole.push(OrientedEdge { edge: id, forward: true, pcurve });
        mouth.push((id, eval));
    }
    record.faces[wall].loops.push(Loop::Edges { edges: hole });
    let first_flank = record.faces.len();
    for (i, &side) in face_by_side.iter().enumerate() {
        let mut face = flanks[side].clone();
        let indices = [(&mouth[i], false), (&spoke[i], false), (&spoke[(i + 1) % 4], true)];
        let mut edges = Vec::new();
        for &((id, edge), forward) in &indices {
            let (trim, _, gap) = trim(edge, &face, 8)?;
            errors.push(gap);
            edges.push(OrientedEdge { edge: *id, forward, pcurve: trim });
        }
        face.loops = vec![Loop::Edges { edges }];
        let index = u32::try_from(record.faces.len())?;
        record.faces.push(face);
        shell_add(&mut record, index)?;
    }
    let peak = errors.into_iter().fold(0., f64::max);
    if peak >= 2e-6 {
        return Err("the exact Diamond pocket failed paired trim verification".into());
    }
    let canonical = record.canonical()?;
    canonical.brep.validate_built()?;
    let roles = canonical
        .faces
        .iter()
        .map(|&face| {
            let face = face as usize;
            (first_flank..first_flank + 4).contains(&face).then(|| (face - first_flank) as u32)
        })
        .collect();
    let pocket = kernel::Body::from_record(canonical.brep)?;
    let validity = kernel::validity::knurl_validity(&pocket)?;
    if !validity.ok() || !matches!(validity.smlib, Some(kernel::SmlibCheck::Valid)) || pocket.lumps()?.len() != 1 {
        return Err(format!("native pocket failed {validity:?}").into());
    }
    Ok((Pocket { body: pocket, roles }, section.center(), section.half_height()))
}

/// Keep the front half of one template when its entire pocket row touches
/// the termination. The upper end uses the mirrored result of this operation.
pub fn clip_pocket(template: &Pocket, center: f64, rise: f64, half_station: f64, tolerance: f64) -> Result<Pocket> {
    if !rise.is_finite() || rise.abs() >= half_station - tolerance {
        return Err("the requested cap does not clip a resolvable pocket row".into());
    }
    let cut = Plane::new(Vec3::new(0., 0., center + rise), Vec3::X, Vec3::Y).ok_or("cap plane")?;
    use kernel::history::FaceOrigin;
    let (part, _) = kernel::half_space(&template.body, &cut, true)?;
    let part = part.ok_or("the Diamond termination clipped an empty body")?;
    let checked = kernel::validity::knurl_validity(&part)?;
    if !checked.ok() || !matches!(checked.smlib, Some(kernel::SmlibCheck::Valid)) || part.lumps()?.len() != 1 {
        return Err(format!("local Diamond end trim failed {checked:?}").into());
    }
    let history = part.history().ok_or("local Diamond end trim lost its exact face history")?;
    let mut roles = Vec::with_capacity(history.faces.len());
    for face in &history.faces {
        let mut proven = face.origins.iter().filter_map(|origin| match *origin {
            FaceOrigin::Face { operand: 0, face } => template.roles.get(face).copied().flatten(),
            _ => None,
        });
        let role = proven.next();
        if proven.any(|other| Some(other) != role) {
            return Err("clipped Diamond flank has ambiguous origin".into());
        }
        roles.push(role);
    }
    Ok(Pocket { body: part, roles })
}
