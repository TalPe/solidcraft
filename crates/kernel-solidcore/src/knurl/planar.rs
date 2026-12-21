//! Bounded modeled Knurl on the cap of an exact prismatic body.

use cad_geom::knurl::{Pattern, planar::Plan};
use cad_geom::plane_geom::PlaneGeom;
use cad_geom::vector::square_or_parallel_to_any;
use solidcore_ops::knurl::planar_cuts;
use solidcore_record::{Loop2, Plane, Region2, Vec2};

use super::crossing::{crossed, genealogy, join_family, remove, tag_generated_tool};
use super::{Body, BodyHistory, BoolOp, Result, check_cancelled, checked_knurl_volume, invalid};
use solidcraft_kernel_api::KnurlResult;

struct Prepared {
    regions: Vec<Region2>,
    profile: Option<Region2>,
    count: u32,
    tolerance: f64,
}

fn recessed(pattern: Pattern) -> bool {
    matches!(pattern, Pattern::CrossRecessed | Pattern::DiamondRecessed)
}

// The general prism comparison requires a convex outside loop. A prismatic
// polygon may also be concave. Two matching opposite caps and only straight
// walls along their normal prove the uniform section for this narrower case.
fn matching_prism_caps(body: &Body, frame: &Plane, tolerance: f64) -> Result<Option<(f64, f64, Vec<Region2>)>> {
    if body.shell_count() != 1 {
        return Ok(None);
    }
    let read = crate::parallel_faces(body, frame)?;
    let [a, b] = read.faces.as_slice() else { return Ok(None) };
    let (top, bottom) = if a.up { (a, b) } else { (b, a) };
    let height = top.level - bottom.level;
    if bottom.up || !top.up || height <= tolerance || read.other != 0 || read.walls + 2 != body.face_count() {
        return Ok(None);
    }
    let components = |v: solidcore_record::Vec3| [v.x, v.y, v.z];
    let normal = components(frame.normal());
    let angular = tolerance / height.max(1.0);
    if !(0..body.face_count()).all(|index| {
        body.planar_face(index).is_some_and(|face| square_or_parallel_to_any(components(face.normal()), &[normal], angular))
    }) {
        return Ok(None);
    }
    for (left, right) in [(&top.regions, &bottom.regions), (&bottom.regions, &top.regions)] {
        if !crate::planar_regions_boolean(left, right, BoolOp::Cut, tolerance)?.is_empty() {
            return Ok(None);
        }
    }
    Ok(Some((bottom.level, top.level, top.regions.clone())))
}

fn prepare(body: &Body, face: usize, frame: Plane, plan: Plan, size: Option<Vec2>, pattern: Pattern, depth: f64) -> Result<Prepared> {
    if !super::supports_stock(body) || body.is_surface() || body.is_mesh() || body.material_region_count() != 1 {
        return Err(invalid("Select a planar cap on one closed SolidCore solid."));
    }
    let tolerance = super::band_tolerance(body);
    let (low, high, complete) = match crate::certified_prism_section(body, &frame)? {
        Some(stock) => (stock.lo, stock.hi, vec![stock.region]),
        None => matching_prism_caps(body, &frame, tolerance)?
            .ok_or_else(|| invalid("Select the end face of an exact prismatic solid to model planar knurling."))?,
    };
    if high.abs() > tolerance || low >= -depth - tolerance {
        return Err(invalid(format!("Depth {depth:.6} mm leaves too little stock. Use a depth below {:.6} mm.", (-low - tolerance).max(0.0))));
    }
    let target = crate::planar_faces_on(body, &frame, tolerance)?
        .into_iter()
        .find(|candidate| candidate.face == face)
        .ok_or_else(|| invalid("Select an exact planar stock cap."))?;
    let difference = crate::planar_regions_boolean(&complete, &target.regions, BoolOp::Cut, tolerance)?;
    if !difference.is_empty() {
        return Err(invalid("Select an unsplit cap so the pattern has a unique stock region."));
    }
    let profile = size.map(|size| {
        let half = size * 0.5;
        Region2 { outer: Loop2::polygon(&[-half, Vec2::new(half.x, -half.y), half, Vec2::new(-half.x, half.y)]), holes: Vec::new() }
    });
    let regions = if let Some(profile) = &profile {
        crate::planar_regions_boolean(&target.regions, std::slice::from_ref(profile), BoolOp::Intersect, tolerance)?
    } else {
        target.regions
    };
    if regions.is_empty() {
        return Err(invalid("The planar extent misses the face. Move the pattern origin or increase the extent."));
    }
    let counts = planar_cuts::counts(plan, &regions, tolerance).map_err(|error| invalid(error.to_string()))?;
    let count = counts.iter().copied().max().ok_or_else(|| invalid("No groove family is available for this pattern."))?;
    if counts.contains(&0) {
        return Err(invalid("A groove family misses the extent. Move the origin or increase the extent."));
    }
    if count > planar_cuts::MAX_STARTS {
        return Err(invalid(format!(
            "{count} planar grooves requested. The current Modeled limit is {} per family. Increase the pitch or reduce the extent.",
            planar_cuts::MAX_STARTS
        )));
    }
    if let [first, second] = counts.as_slice() {
        let requested = u64::from(*first) * u64::from(*second);
        let limit = if recessed(pattern) { planar_cuts::MAX_RECESSED_CELLS } else { planar_cuts::MAX_RAISED_CELLS };
        if requested > limit {
            return Err(invalid(format!(
                "{requested} candidate crossings. The current Modeled limit is {limit}. Increase the pitch or reduce the extent."
            )));
        }
    }
    Ok(Prepared { regions, profile, count, tolerance })
}

/// Check prismatic clearance and the qualified work envelope without making a cut.
pub fn assess_planar(body: &Body, face: usize, frame: Plane, plan: Plan, size: Option<Vec2>, pattern: Pattern, depth: f64) -> Result<u32> {
    Ok(prepare(body, face, frame, plan, size, pattern, depth)?.count)
}

/// Produce one checked solid, with ancestry over the original stock.
pub fn cut_planar(body: &Body, face: usize, frame: Plane, plan: Plan, size: Option<Vec2>, pattern: Pattern, depth: f64) -> Result<KnurlResult<Body>> {
    let prepared = prepare(body, face, frame, plan, size, pattern, depth)?;
    let input = crate::validity(body);
    if !input.ok() || !matches!(input.smlib, Some(crate::SmlibCheck::Valid)) {
        return Err(invalid("The planar stock failed full geometry validation."));
    }
    let base = pattern_base(pattern);
    let mut families = Vec::new();
    for (number, normal) in plan.normals().into_iter().flatten().enumerate() {
        check_cancelled()?;
        let clearance = (4.0 + 2.0 * number as f64) * prepared.tolerance;
        let family = planar_cuts::family(plan, normal, frame, &prepared.regions, depth, clearance, prepared.tolerance)
            .map_err(|error| invalid(error.to_string()))?;
        let mut tools = Vec::new();
        for (index, region) in family.profiles {
            check_cancelled()?;
            let slot = groove_slot(index).ok_or_else(|| invalid("Move the planar pattern origin nearer to the target face."))?;
            let tool = crate::extrude(&family.plane, &[region], family.extent[0], family.extent[1])?
                .pop()
                .ok_or_else(|| invalid("A planar groove tool is empty."))?;
            tools.push(tag_generated_tool(tool, base + number * 32_000_000 + slot)?);
        }
        families.push(join_family(&tools)?);
    }

    let clip = prepared
        .profile
        .map(|region| {
            let padding = 8.0 * prepared.tolerance;
            let stock = crate::extrude(&frame, &[region], -depth - padding, padding)?
                .pop()
                .ok_or_else(|| invalid("The planar partial extent has no volume."))?;
            tag_generated_tool(stock, base + 64_000_000 - 32)
        })
        .transpose()?;
    let bounded = |tool: &Body| -> Result<Body> {
        let Some(clip) = &clip else { return Ok(tool.clone()) };
        combine(tool, clip, BoolOp::Intersect)
    };

    let result = match families.as_slice() {
        [one] => remove(body, &bounded(one)?, None, body)?,
        [a, b] if recessed(pattern) => {
            let pockets = bounded(&combine(a, b, BoolOp::Intersect)?)?;
            remove(body, &pockets, None, body)?
        }
        [a, b] => {
            let first = remove(body, &bounded(a)?, None, body)?;
            remove(&first, &bounded(b)?, first.history(), body)?
        }
        _ => return Err(invalid("Invalid planar groove family count.")),
    };
    check_cancelled()?;
    let validity = crate::validity(&result);
    if !validity.ok() || !matches!(validity.smlib, Some(crate::SmlibCheck::Valid)) || result.lumps()?.len() != 1 {
        return Err(invalid(format!("Planar knurl did not produce one valid closed solid ({validity:?}).")));
    }
    let before = checked_knurl_volume(body)?;
    let after = checked_knurl_volume(&result)?;
    if !(0.0 < after && after < before) {
        return Err(invalid("The planar knurl did not remove usable material."));
    }
    let history = genealogy(&result)?;
    history.check(&result, &[body])?;
    check_cancelled()?;
    Ok(KnurlResult { body: result, groove_count: prepared.count, effective_pitch: plan.pitch(), root_diameter: 0.0 })
}

fn combine(a: &Body, b: &Body, op: BoolOp) -> Result<Body> {
    let result = crossed(a, b, op)?;
    let mut history = genealogy(&result)?;
    history.substitute_all(&[&genealogy(a)?, &genealogy(b)?]).map_err(|_| invalid("Could not compose the planar tool ancestry."))?;
    result.with_history(history, &[])
}

fn groove_slot(index: i64) -> Option<usize> {
    let magnitude = u32::try_from(index.unsigned_abs()).ok()?;
    (magnitude < 999_999).then(|| (2 * magnitude + u32::from(index.is_negative())) as usize * 16)
}

fn pattern_base(pattern: Pattern) -> usize {
    let number = match pattern {
        Pattern::Straight => 0,
        Pattern::DiagonalLeft => 1,
        Pattern::DiagonalRight => 2,
        Pattern::DiamondRaised => 3,
        Pattern::DiamondRecessed => 4,
        Pattern::CrossRaised => 5,
        Pattern::CrossRecessed => 6,
    };
    2_000_000_000 + number * 64_000_000
}
