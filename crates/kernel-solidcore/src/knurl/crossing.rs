//! Prototype crossing construction. A family is made from disjoint exact
//! tools. Raised uses the union of the two removal regions; recessed uses their
//! intersection, so crossing depth never stacks.

use std::f64::consts::TAU;

use cad_geom::knurl::{Family, Input, Pattern, Plan, crossing as cuts, diamond};
use solidcore_ops::knurl::cross as direct;
use solidcore_ops::sweep::{Curve, ScrewSweepOptions, ScrewWalls};

use super::*;

pub(super) fn build(body: &Body, face: usize, ask: KnurlRequest, pattern: Pattern, helix: Option<f64>) -> Result<Knurled> {
    check_cancelled()?;
    let planning = solidcraft_profile::span("kernel", "knurl.plan");
    if !matches!(pattern, Pattern::DiamondRaised | Pattern::DiamondRecessed | Pattern::CrossRaised | Pattern::CrossRecessed) {
        return Err(invalid("expected an intersecting groove pattern"));
    }
    if body.is_mesh() || body.is_surface() || body.shell_count() != 1 || body.material_region_count() != 1 {
        return Err(invalid("select a cylindrical face on one closed solid"));
    }
    let cylinder =
        crate::topo::exact_cylinder_face(body, face).filter(|c| !c.internal).ok_or_else(|| invalid("select an exact external cylindrical face"))?;
    let tolerance = band_tolerance(body);
    let band = cylinder_band(body, face, tolerance, &cylinder)
        .ok_or_else(|| invalid("the selected cylinder must have two complete coaxial circular rims"))?;
    let stock = simple_stock(body, &band, tolerance)
        .filter(|stock| stock.bore.is_none())
        .ok_or_else(|| invalid("intersecting knurling requires clear solid cylindrical stock"))?;
    let [lo, hi] = axial_band(band.height, ask.offset, ask.length.unwrap_or(band.height), ask.reverse, tolerance)
        .map_err(|_| invalid("offset and length must fit within the cylindrical face"))?;
    let reaches_rim = lo <= 0.0 || hi >= band.height;
    let make_plan = |max_grooves, max_intersections| {
        Plan::new(Input {
            pattern,
            radius: band.radius,
            height: band.height,
            pitch: ask.pitch,
            depth: ask.depth,
            angle: ask.angle_deg.to_radians(),
            helix_angle: helix.map(f64::to_radians),
            offset: lo,
            length: hi - lo,
            phase: 0.0,
            protected_radius: 0.0,
            tolerance,
            max_grooves,
            max_intersections,
        })
    };
    let legacy = make_plan(cuts::MAX_GROOVES, cuts::MAX_INTERSECTIONS);
    if matches!(pattern, Pattern::CrossRaised | Pattern::CrossRecessed) && (reaches_rim || legacy.is_err()) {
        let plan = make_plan(direct::MAX_GROOVES, direct::MAX_INTERSECTIONS).map_err(|error| invalid(error.to_string()))?;
        match direct::admit(pattern, plan, tolerance) {
            direct::Admission::Ready => {
                drop(planning);
                return super::cross_direct::build(body, &band, &stock, plan, pattern, ask.angle_deg.to_radians(), tolerance);
            }
            direct::Admission::ClippedRing => {
                return Err(invalid("a circumferential groove crosses a band end; adjust the pitch, depth or band length"));
            }
            direct::Admission::Empty => return Err(invalid("the band needs at least one intersection of the groove families")),
            direct::Admission::WideSector => {
                return Err(invalid(format!(
                    "direct Cross knurling needs at least {} angular grooves; decrease the pitch or use an interior band",
                    direct::MIN_ANGULAR_GROOVES
                )));
            }
            direct::Admission::Density => return Err(invalid("the Cross pattern exceeds the direct construction density")),
        }
    }
    if matches!(pattern, Pattern::DiamondRaised | Pattern::DiamondRecessed) && (reaches_rim || legacy.is_err()) {
        let plan = make_plan(diamond::MAX_STARTS, diamond::MAX_TILES).map_err(|error| invalid(error.to_string()))?;
        if plan.intersection_count() == 0 {
            return Err(invalid("the band needs at least one intersection of the groove families"));
        }
        let axis = band.frame.normal();
        let admission = diamond::admit(pattern, plan, [lo, band.height - hi], [axis.x, axis.y, axis.z], tolerance);
        if admission != diamond::Admission::Ready {
            return Err(invalid(admission.to_string()));
        }
        let helix = helix.ok_or_else(|| invalid("a Diamond helix angle is required"))?.to_radians();
        drop(planning);
        return super::diamond::cut(body, &band, &stock, ask, pattern, plan, helix, tolerance);
    }
    if reaches_rim {
        return Err(invalid("leave an axial collar at both ends for intersecting knurling"));
    }
    let plan = legacy.map_err(|e| invalid(e.to_string()))?;
    let [Some(first), Some(second)] = plan.families() else { return Err(invalid("missing crossing families")) };
    if plan.intersection_count() == 0 {
        return Err(invalid("the band needs at least one intersection of the groove families"));
    }
    drop(planning);
    let input = crate::validity::knurl_validity(body)?;
    if !input.ok() || !matches!(input.smlib, Some(crate::SmlibCheck::Valid)) {
        return Err(invalid("input failed full geometry validation"));
    }
    let frame = band.frame;
    let pose = solidcore_ops::affine::from_frame(frame.origin, [frame.x, frame.y, frame.normal()]);
    let profile_base = match pattern {
        Pattern::DiamondRaised => 3_000_000,
        Pattern::DiamondRecessed => 4_000_000,
        Pattern::CrossRaised => 5_000_000,
        Pattern::CrossRecessed => 6_000_000,
        _ => return Err(invalid("unexpected crossing pattern")),
    };
    // Keep indexed profiles distinct across patterns, families and count changes.
    // Each tool has at most 16 face roles and each count is at most 24.
    let count_pair = (first.count() * (cuts::MAX_GROOVES + 1) + second.count()) as usize;
    let family_base = profile_base + count_pair * 1024;
    let construction = solidcraft_profile::span("kernel", "knurl.construct");
    let [first_tool, second_tool] =
        [tool(plan, first, 4.0 * tolerance, family_base, pose)?, tool(plan, second, 6.0 * tolerance, family_base + 512, pose)?];
    drop(construction);
    check_cancelled()?;
    let result = if matches!(pattern, Pattern::DiamondRecessed | Pattern::CrossRecessed) {
        let pockets = crossed(&first_tool, &second_tool, BoolOp::Intersect)?;
        let mut history = genealogy(&pockets)?;
        history
            .substitute_all(&[&genealogy(&first_tool)?, &genealogy(&second_tool)?])
            .map_err(|_| invalid("could not compose crossing-tool ancestry"))?;
        let pockets = pockets.with_history(history, &[])?;
        remove(body, &pockets, None, body)?
    } else {
        let first_cut = remove(body, &first_tool, None, body)?;
        remove(&first_cut, &second_tool, first_cut.history(), body)?
    };
    check_cancelled()?;
    let validation = solidcraft_profile::span("kernel", "knurl.validate");
    let check = crate::validity::knurl_validity(&result)?;
    if !check.ok() || !matches!(check.smlib, Some(crate::SmlibCheck::Valid)) || result.lumps()?.len() != 1 {
        return Err(invalid(format!("crossing geometry failed full validation ({check:?})")));
    }
    let history = result.history().ok_or_else(|| invalid("missing crossing result ancestry"))?;
    for rim in &band.rims {
        let [source] = rim.edges.as_slice() else { return Err(invalid("expected a complete stock rim")) };
        let mut children = history.edges.iter().enumerate().filter(|(_, e)| e.origins.contains(&EdgeOrigin::Edge { operand: 0, edge: *source }));
        let Some((edge, _)) = children.next() else { return Err(invalid("the crossing cut lost a stock rim")) };
        let Some(circle) = exact_circle(&result, edge) else { return Err(invalid("the crossing cut changed a stock circle")) };
        if children.next().is_some() || !closed_rim(&result, &[edge], circle.angle.abs(), band.radius, tolerance) {
            return Err(invalid("the crossing cut split an unaffected stock rim"));
        }
    }
    drop(validation);
    let volume = solidcraft_profile::span("kernel", "knurl.verify_volume");
    let before = checked_knurl_volume(body)?;
    let after = checked_knurl_volume(&result)?;
    if !(0.0 < after && after < before) {
        return Err(invalid("the crossing cut removed no usable material"));
    }
    drop(volume);
    let root = plan.root_radius();
    Ok(Knurled {
        groove_faces: vec![None; result.face_count()],
        body: result,
        algorithm: Algorithm::CompoundCut,
        groove_count: first.count(),
        effective_pitch: first.normal_pitch(),
        root_diameter: Vec2::new(root, 0.0).dist(Vec2::new(-root, 0.0)),
    })
}

pub(super) fn genealogy(body: &Body) -> Result<History> {
    body.history().cloned().ok_or_else(|| invalid("the kernel did not provide exact crossing ancestry"))
}

pub(super) fn crossed(a: &Body, b: &Body, op: BoolOp) -> Result<Body> {
    crate::boolean(a, b, op)?.ok_or_else(|| invalid("the crossing regions did not yield a solid"))
}

pub(super) fn remove(input: &Body, cut: &Body, prior: Option<&History>, original: &Body) -> Result<Body> {
    let output = crossed(input, cut, BoolOp::Cut)?;
    let identity;
    let stock = if let Some(history) = prior {
        history
    } else {
        identity = History::identity(original);
        &identity
    };
    let _naming = solidcraft_profile::span("kernel", "knurl.history");
    let mut history = genealogy(&output)?;
    history.substitute_all(&[stock, &genealogy(cut)?]).map_err(|_| invalid("could not compose stock and tool ancestry"))?;
    output.with_history(history, &[original])
}

fn tool(plan: Plan, family: Family, clearance: f64, base: usize, pose: [[f64; 4]; 4]) -> Result<Body> {
    let mut tools = Vec::new();
    let range = plan.band();
    if let Some(slope) = family.slope() {
        for index in 0..family.count() {
            check_cancelled()?;
            let section = cuts::angular_cutter(plan, family, index, clearance).map_err(|error| invalid(error.to_string()))?;
            let body = if let Some(lead) = family.lead() {
                let [first, root, last] = section.points;
                let profile = [
                    Curve::Line { start: root, end: first },
                    Curve::Arc {
                        center: [0., 0., range[0]],
                        axis: [0., 0., 1.],
                        reference: [1., 0., 0.],
                        radius: section.radius,
                        start: section.limits[0],
                        end: section.limits[1],
                    },
                    Curve::Line { start: last, end: root },
                ];
                let hand = slope.signum();
                let options = ScrewSweepOptions { law: None, tolerance: 1e-6, walls: ScrewWalls::Joined };
                let swept = solidcore_ops::sweep::screw_sweep_with(
                    &profile,
                    [0., 0., range[0]],
                    [0., 0., hand],
                    hand * lead,
                    (range[1] - range[0]) / lead,
                    &options,
                )
                .map_err(|e| invalid(e.to_string()))?;
                Body::from_record(swept.to_record().map_err(|e| invalid(e.to_string()))?.0)?
            } else {
                let local = Plane::new(Vec3::ZERO, Vec3::X, Vec3::Y).ok_or_else(|| invalid("invalid axial tool plane"))?;
                extrude(&local, section.region(), range)?
            };
            tools.push(tag_tool(body, base + index as usize * 16, pose)?);
        }
    } else {
        let local = Plane::new(Vec3::ZERO, Vec3::X, Vec3::Z).ok_or_else(|| invalid("invalid ring tool plane"))?;
        for (index, section) in cuts::ring_cutters(plan, family, clearance).map_err(|e| invalid(e.to_string()))?.into_iter().enumerate() {
            check_cancelled()?;
            let mut made = crate::revolve(&local, &[section], Vec2::ZERO, Vec2::Y, TAU)?;
            if made.len() != 1 {
                return Err(invalid("ring cutter did not produce one solid"));
            }
            tools.push(tag_tool(made.pop().ok_or_else(|| invalid("empty ring cutter"))?, base + index * 16, pose)?);
        }
    }
    join_family(&tools)
}

pub(super) fn join_family(tools: &[Body]) -> Result<Body> {
    let compound = crate::join_apart(tools)?.ok_or_else(|| invalid("a groove family is empty or its tools overlap"))?;
    let tool_history = tools.iter().map(|body| body.history().ok_or_else(|| invalid("missing tool role"))).collect::<Result<Vec<_>>>()?;
    let mut history = genealogy(&compound)?;
    history.substitute_all(&tool_history).map_err(|_| invalid("could not compose the groove family ancestry"))?;
    compound.with_history(history, &[])
}

fn tag_tool(tool: Body, base: usize, pose: [[f64; 4]; 4]) -> Result<Body> {
    tag_generated_tool(crate::transform_matrix(&tool, pose)?, base)
}

pub(super) fn tag_generated_tool(tool: Body, base: usize) -> Result<Body> {
    if tool.face_count() > 16 {
        return Err(invalid("the crossing tool has unexpected split faces"));
    }
    let faces = (0..tool.face_count())
        .map(|index| FaceProv { origins: vec![FaceOrigin::Profile { segment: base + index }], change: Change::Generated })
        .collect();
    let edges = tool
        .record()
        .edges
        .iter()
        .map(|e| {
            let mut faces = e.uses.iter().map(|u| u.face as usize).collect::<Vec<_>>();
            faces.sort_unstable();
            faces.dedup();
            let origins = match faces.as_slice() {
                [a, b] => vec![EdgeOrigin::meet(FaceOrigin::Profile { segment: base + a }, FaceOrigin::Profile { segment: base + b })],
                _ => Vec::new(),
            };
            EdgeProv { faces, origins }
        })
        .collect();
    tool.with_history(History { operands: 0, faces, edges }, &[])
}
