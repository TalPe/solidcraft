//! Bounded modeled Knurl on the cap of an exact prismatic body.

use cad_geom::knurl::{Pattern, planar::Plan};
use cad_geom::plane_geom::PlaneGeom;
use cad_geom::vec_geom::Vec2Geom;
use cad_geom::vector::square_or_parallel_to_any;
use solidcore_ops::knurl::planar_cuts;
use solidcore_record::{Loop2, Plane, Region2, Seg2, Vec2};

use super::crossing::{crossed, genealogy, join_family, remove, tag_generated_tool};
use super::{Body, BodyHistory, BoolOp, Result, check_cancelled, checked_knurl_volume, invalid};
use solidcraft_kernel_api::KnurlResult;

struct Prepared {
    regions: Vec<Region2>,
    profile: Option<Region2>,
    count: u32,
    tolerance: f64,
    direct: Option<super::planar_single::Stock>,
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

/// Pack a checked setback's boundaries for display.
pub fn planar_relief_mask(regions: &[Region2]) -> Result<Vec<[[f32; 4]; 2]>> {
    planar_cuts::relief_mask(regions).map_err(|error| invalid(error.to_string()))
}

/// Apply a checked exact setback to every boundary, including holes.
pub fn inset_planar_regions(regions: Vec<Region2>, inset: f64, tolerance: f64) -> Result<Vec<Region2>> {
    if inset == 0.0 {
        return Ok(regions);
    }
    if !inset.is_finite() || inset <= tolerance {
        return Err(invalid("The boundary offset must be zero or greater than the geometry tolerance."));
    }
    let refusal = || invalid(format!("Boundary offset {inset:.6} mm collapses or crosses a loop. Reduce it or choose a simpler face."));
    let offset = |boundary: &Loop2| -> Result<Loop2> {
        let moved = crate::offset_loop(boundary, -inset).map_err(|_| refusal())?;
        if boundary.segs.iter().zip(&moved).any(|(source, offset)| {
            matches!((source, offset), (Seg2::Line { a, b }, Some(Seg2::Line { a: c, b: d })) if (*b - *a).dot(*d - *c) <= 0.0)
        }) {
            return Err(refusal());
        }
        let mut boundary = Loop2 { segs: moved.into_iter().flatten().collect() };
        if let Some(circle) = planar_cuts::full_circle(&boundary, tolerance) {
            boundary.segs = vec![circle];
        }
        Ok(boundary)
    };
    let mut output = Vec::with_capacity(regions.len());
    for source in regions {
        let inset_region = Region2 {
            outer: offset(&source.outer)?,
            holes: source.holes.iter().map(offset).collect::<Result<_>>()?,
        };
        if !cad_geom::simple_region::proven_simple(&inset_region, tolerance)
            || !crate::planar_regions_boolean(std::slice::from_ref(&inset_region), &[source], BoolOp::Cut, tolerance)?.is_empty()
        {
            return Err(refusal());
        }
        output.push(inset_region);
    }
    Ok(output)
}

fn prepare(body: &Body, face: usize, frame: Plane, plan: Plan, size: Option<Vec2>, inset: f64, pattern: Pattern, depth: f64) -> Result<Prepared> {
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
    let setback = inset != 0.0;
    let target = inset_planar_regions(target.regions, inset, tolerance)?;
    let rectangle = size.map(|size| {
        let half = size * 0.5;
        Region2 { outer: Loop2::polygon(&[-half, Vec2::new(half.x, -half.y), half, Vec2::new(-half.x, half.y)]), holes: Vec::new() }
    });
    let regions = if let Some(rectangle) = &rectangle {
        crate::planar_regions_boolean(&target, std::slice::from_ref(rectangle), BoolOp::Intersect, tolerance)?
    } else {
        target
    };
    let profile = if setback {
        let [region] = regions.as_slice() else {
            return Err(invalid("The inset and extent must leave one connected region. Reduce the boundary offset or move the extent."));
        };
        Some(region.clone())
    } else {
        rectangle
    };
    if regions.is_empty() {
        return Err(invalid("The planar extent misses the face. Move the pattern origin or increase the extent."));
    }
    let counts = planar_cuts::counts(plan, &regions, tolerance).map_err(|error| invalid(error.to_string()))?;
    let count = counts.iter().copied().max().ok_or_else(|| invalid("No groove family is available for this pattern."))?;
    if counts.contains(&0) {
        return Err(invalid("A groove family misses the extent. Move the origin or increase the extent."));
    }
    let crossing_limit = if recessed(pattern) { planar_cuts::MAX_RECESSED_CELLS } else { planar_cuts::MAX_RAISED_CELLS };
    let crossings = match counts.as_slice() {
        [first, second] => u64::from(*first) * u64::from(*second),
        _ => 0,
    };
    let needs_direct = count > planar_cuts::MAX_STARTS || crossings > crossing_limit;
    let rectangular = if needs_direct && size.is_none() && !setback {
        super::planar_single::stock(body, face, frame, &regions, low, tolerance)
    } else {
        None
    };
    let direct = match rectangular {
        Some(mut stock) if recessed(pattern) => {
            if super::planar_single::try_contained_pockets(&mut stock, plan, tolerance)? {
                Some(stock)
            } else {
                super::planar_single::with_crossings(stock, plan, count, depth, true, tolerance)
            }
        }
        Some(stock) if counts.len() == 1 => Some(stock),
        Some(stock) => super::planar_single::with_crossings(stock, plan, count, depth, false, tolerance),
        None => None,
    };
    let direct = direct.or_else(|| {
        if !needs_direct || counts.len() != 2 || size.is_some() || setback {
            return None;
        }
        super::planar_single::polygon_stock(
            body, face, frame, &regions, low, count, crossings, depth, recessed(pattern), tolerance,
        )
    });
    let limit = if direct.is_some() { solidcore_ops::knurl::planar_single::MAX_GROOVES } else { planar_cuts::MAX_STARTS };
    if count > limit {
        return Err(invalid(format!(
            "{count} planar grooves requested. The current Modeled limit for this face and extent is {limit} per family. Increase the pitch or reduce the extent."
        )));
    }
    if crossings > crossing_limit && direct.is_none() {
        let action = if recessed(pattern) && size.is_none() && !setback {
            " Increase the pitch. On rectangular stock you can also move the origin to keep the pockets clear of the boundary."
        } else {
            " Increase the pitch or reduce the extent."
        };
        return Err(invalid(format!(
            "{crossings} candidate crossings. The current Modeled limit for this face and extent is {crossing_limit}.{action}"
        )));
    }
    Ok(Prepared { regions, profile, count, tolerance, direct })
}

/// Check prismatic clearance and the qualified work envelope without making a cut.
pub fn assess_planar(body: &Body, face: usize, frame: Plane, plan: Plan, size: Option<Vec2>, inset: f64, pattern: Pattern, depth: f64) -> Result<u32> {
    Ok(prepare(body, face, frame, plan, size, inset, pattern, depth)?.count)
}

/// Produce one checked solid, with ancestry over the original stock.
pub fn cut_planar(body: &Body, face: usize, frame: Plane, plan: Plan, size: Option<Vec2>, inset: f64, pattern: Pattern, depth: f64) -> Result<KnurlResult<Body>> {
    let prepared = prepare(body, face, frame, plan, size, inset, pattern, depth)?;
    let input = crate::validity::knurl_validity(body)?;
    if !input.ok() || !matches!(input.smlib, Some(crate::SmlibCheck::Valid)) {
        return Err(invalid("The planar stock failed full geometry validation."));
    }
    if let Some(stock) = &prepared.direct {
        return super::planar_single::cut(body, face, frame, plan, pattern, stock, prepared.count, prepared.tolerance);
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
    let validity = crate::validity::knurl_validity(&result)?;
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
