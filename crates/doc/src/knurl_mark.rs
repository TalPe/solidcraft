//! Evaluated cosmetic Knurl markings. A marking carries the carrier
//! frame and pattern parameters; it never becomes a body or part of an export.

use cad_geom::knurl::{CylinderChart, Input, Plan, planar};
use cad_geom::plane_geom::PlaneGeom;
use cad_values::{Loop2, Plane, Region2, Vec2, Vec3};
use serde::{Deserialize, Serialize};
use solidcraft_kernel::{Body, KnurlRequest};

use crate::{DocError, KnurlReport, Mat, Result, knurl::KnurlPattern};

/// Cosmetic uses the same integer fit in the editor and evaluator.
pub const COSMETIC_KNURL_GROOVES: u32 = 500;

/// A display-only marking on a solid face.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct KnurlMark {
    /// The feature that created the marking.
    pub feature: u64,
    /// Name of the marked body in this state.
    pub body: String,
    frame: Plane,
    #[serde(flatten)]
    carrier: Carrier,
    pattern: KnurlPattern,
    pitch: f64,
    depth: f64,
    included: f64,
    helix: Option<f64>,
    tolerance: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
enum Carrier {
    Planar {
        planar_face: String,
        #[serde(default)]
        rotation: f64,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        extent: Option<Vec2>,
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        mask: Vec<[[f32; 4]; 2]>,
        #[serde(default, skip_serializing_if = "is_zero")]
        inset: f64,
    },
    Cylinder { height: f64, radius: f64, offset: f64, length: f64 },
}

fn is_zero(value: &f64) -> bool {
    *value == 0.0
}

pub(crate) struct PlanarPlacement {
    pub origin: Vec2,
    pub rotation: f64,
    pub reference: Option<usize>,
    pub width: Option<f64>,
}

impl KnurlMark {
    pub(crate) fn create(
        feature: u64,
        name: &str,
        body: &Body,
        (face, face_name): (usize, &str),
        pattern: KnurlPattern,
        ask: KnurlRequest,
        (helix, placement): (Option<f64>, PlanarPlacement),
    ) -> Result<(Self, KnurlReport)> {
        if body.is_surface() || body.is_mesh() || body.material_region_count() != 1 {
            return Err(DocError::Invalid("Select a face on one closed solid".into()));
        }
        #[cfg(feature = "solidcore")]
        let tolerance = solidcraft_kernel::knurl::band_tolerance(body);
        #[cfg(not(feature = "solidcore"))]
        let tolerance = 2.0 * body.tolerance();

        let (frame, carrier) = if body.planar_face(face).is_some() {
            let frame = planar_knurl_frame(body, face, placement.reference, placement.origin, tolerance)?;
            let extent = planar_knurl_extent(placement.width, ask.length, ask.offset, tolerance)?;
            let mask = if ask.offset == 0.0 {
                Vec::new()
            } else {
                let region = planar_knurl_regions(body, face, frame, None, ask.offset, tolerance)?;
                solidcraft_kernel::planar_knurl_relief_mask(&region)?
            };
            (frame, Carrier::Planar { planar_face: face_name.into(), rotation: placement.rotation, extent, mask, inset: ask.offset })
        } else {
            let cylinder = solidcraft_kernel::cylinder_between_rims(body, face)
                .filter(|c| !c.internal)
                .ok_or_else(|| DocError::Invalid("Select an external cylindrical face with two coaxial rims".into()))?;
            let height = cylinder.end - cylinder.start;
            let frame = Plane::from_normal(cylinder.axis_point, cylinder.axis.vec())
                .ok_or_else(|| DocError::Invalid("Invalid knurl cylinder frame".into()))?
                .offset(cylinder.start);
            (frame, Carrier::Cylinder { height, radius: cylinder.radius, offset: ask.offset, length: ask.length.unwrap_or(height) })
        };
        let mark = Self {
            feature,
            body: name.into(),
            frame,
            carrier,
            pattern,
            pitch: ask.pitch,
            depth: ask.depth,
            included: ask.angle_deg.to_radians(),
            helix: helix.map(f64::to_radians),
            tolerance,
        };
        if let Carrier::Planar { extent, inset, .. } = mark.carrier {
            let plan = mark.planar_profile().map_err(|error| DocError::Invalid(error.to_string()))?;
            let groove_count = planar_groove_count(body, face, frame, plan, extent, inset, tolerance)?;
            if groove_count > COSMETIC_KNURL_GROOVES {
                return Err(DocError::Invalid(format!(
                    "{groove_count} planar grooves requested. The limit is {COSMETIC_KNURL_GROOVES}. Increase the pitch."
                )));
            }
            return Ok((mark, KnurlReport { groove_count, effective_pitch: plan.pitch(), root_diameter: 0.0 }));
        }
        let plan = mark.plan().map_err(|error| DocError::Invalid(error.to_string()))?;
        let family = plan.families()[0].ok_or_else(|| DocError::Invalid("Missing knurl marking family".into()))?;
        Ok((mark, KnurlReport { groove_count: family.count(), effective_pitch: family.normal_pitch(), root_diameter: 2.0 * plan.root_radius() }))
    }

    fn plan(&self) -> std::result::Result<Plan, cad_geom::knurl::Refusal> {
        let Carrier::Cylinder { height, radius, offset, length } = self.carrier else { return Err(cad_geom::knurl::Refusal::Frame) };
        Plan::new(Input {
            pattern: self.pattern.mathematical(),
            radius,
            height,
            pitch: self.pitch,
            depth: self.depth,
            angle: self.included,
            helix_angle: self.helix,
            offset,
            length,
            phase: 0.0,
            protected_radius: 0.0,
            tolerance: self.tolerance,
            max_grooves: COSMETIC_KNURL_GROOVES,
            // Surface shading evaluates the families at one point. It does
            // not allocate or walk the crossing lattice.
            max_intersections: u64::MAX,
        })
    }

    /// Mathematical input for shading the current cylindrical carrier.
    pub fn relief(&self) -> Option<(Plan, CylinderChart)> {
        let Carrier::Cylinder { radius, .. } = self.carrier else { return None };
        let chart = CylinderChart::new(self.frame.origin, self.frame.normal(), self.frame.x, radius, self.tolerance).ok()?;
        Some((self.plan().ok()?, chart))
    }

    /// A planar carrier is bound to the feature's exact face name.
    pub fn planar_face(&self) -> Option<&str> {
        match &self.carrier {
            Carrier::Planar { planar_face, .. } => Some(planar_face),
            Carrier::Cylinder { .. } => None,
        }
    }

    fn planar_profile(&self) -> std::result::Result<planar::Plan, cad_geom::knurl::Refusal> {
        let Carrier::Planar { rotation, .. } = self.carrier else { return Err(cad_geom::knurl::Refusal::Frame) };
        planar::Plan::new(self.pattern.mathematical(), self.pitch, self.depth, self.included, rotation, self.helix, self.tolerance)
    }

    /// Fit the material's analytic response to the current feature.
    pub fn relief_shader_data(&self) -> Option<solidcraft_viewport::surface::SurfaceRelief> {
        use solidcraft_viewport::surface::{CylindricalRelief, PlanarRelief, ReliefFamily, SurfaceRelief};
        let recessed = matches!(self.pattern, KnurlPattern::DiamondRecessed | KnurlPattern::CrossRecessed);
        let Carrier::Cylinder { radius, .. } = self.carrier else {
            let Carrier::Planar { extent, ref mask, .. } = self.carrier else { return None };
            let plan = self.planar_profile().ok()?;
            return Some(SurfaceRelief::Planar(PlanarRelief {
                origin: self.frame.origin.to_f32(),
                normal: self.frame.normal().to_f32(),
                x: self.frame.x.to_f32(),
                family_normals: plan.normals().map(|normal| normal.map(|p| [p.x as f32, p.y as f32])),
                pitch: plan.pitch() as f32,
                extent: extent.map(|size| [size.x as f32, size.y as f32]),
                mask: std::sync::Arc::from(mask.as_slice()),
                depth: self.depth as f32,
                half_mouth: plan.half_mouth() as f32,
                recessed,
            }));
        };
        let plan = self.plan().ok()?;
        Some(CylindricalRelief {
            origin: self.frame.origin.to_f32(),
            axis: self.frame.normal().to_f32(),
            zero: self.frame.x.to_f32(),
            radius: radius as f32,
            band: plan.band().map(|z| z as f32),
            depth: self.depth as f32,
            families: plan.families().map(|family| family.map(|f| ReliefFamily {
                slope: f.slope().map(|slope| slope as f32),
                pitch: f.circumferential_pitch().unwrap_or_else(|| f.normal_pitch()) as f32,
                phase: f.phase() as f32,
                half_mouth: f.mouth_half_width() as f32,
            })),
            recessed,
        }.into())
    }

    pub(crate) fn cut_planar(&self, body: &Body, face: usize) -> Result<solidcraft_kernel::KnurlResult> {
        let Carrier::Planar { extent, inset, .. } = self.carrier else {
            return Err(DocError::Invalid("Select a planar target".into()));
        };
        let plan = self.planar_profile().map_err(|error| DocError::Invalid(error.to_string()))?;
        Ok(solidcraft_kernel::planar_knurl(body, face, self.frame, plan, extent, inset, self.pattern.mathematical(), self.depth)?)
    }

    /// Sample schematic strokes on the marked cylinder, subject to the caller's display limit.
    pub fn segments(&self, limit: usize) -> Vec<[Vec3; 2]> {
        let Some((plan, chart)) = self.relief() else { return Vec::new() };
        cad_geom::knurl::marking::segments(plan, chart, limit)
    }

    /// Whether the current CAD face carries this marking.
    pub fn matches_cylinder(&self, origin: Vec3, axis: Vec3, radius: f64) -> bool {
        let Carrier::Cylinder { radius: carrier_radius, .. } = self.carrier else { return false };
        cad_geom::knurl::marking::same_cylinder([self.frame.origin, self.frame.normal()], carrier_radius, [origin, axis], radius, self.tolerance)
    }

    pub(crate) fn moved(&self, transform: &Mat) -> Option<Self> {
        let frame = Plane::new(
            crate::apply_point(transform, self.frame.origin),
            crate::apply_vector(transform, self.frame.x),
            crate::apply_vector(transform, self.frame.y),
        )?;
        Some(Self { frame, ..self.clone() })
    }
}

fn planar_knurl_regions(body: &Body, face: usize, frame: Plane, extent: Option<Vec2>, inset: f64, tolerance: f64) -> Result<Vec<Region2>> {
    let carrier = solidcraft_kernel::planar_faces_on(body, &frame, tolerance)?
        .into_iter().find(|candidate| candidate.face == face)
        .ok_or_else(|| DocError::Invalid("The selected planar face has no exact boundary".into()))?;
    let inset = solidcraft_kernel::inset_planar_knurl(carrier.regions, inset, tolerance)?;
    let regions = if let Some(size) = extent {
        let half = size * 0.5;
        let rectangle = Region2 {
            outer: Loop2::polygon(&[-half, Vec2::new(half.x, -half.y), half, Vec2::new(-half.x, half.y)]),
            holes: Vec::new(),
        };
        solidcraft_kernel::planar_regions_boolean(&inset, &[rectangle], solidcraft_kernel::BoolOp::Intersect, tolerance)?
    } else {
        inset
    };
    if regions.is_empty() {
        return Err(DocError::Invalid("The partial extent misses the target face. Move the origin or increase the extent.".into()));
    }
    Ok(regions)
}

/// Count planar groove intervals over the exact projected face, using the
/// maximum per-family count as the summary reported to the editor.
pub fn planar_groove_count(body: &Body, face: usize, frame: Plane, plan: planar::Plan, extent: Option<Vec2>, inset: f64, tolerance: f64) -> Result<u32> {
    let regions = planar_knurl_regions(body, face, frame, extent, inset, tolerance)?;
    let mut maximum = 0;
    for direction in plan.normals().into_iter().flatten() {
        let mut interval = [f64::INFINITY, f64::NEG_INFINITY];
        for region in &regions {
            let (low, high) = solidcraft_kernel::affine::region_extent_along(region, direction, tolerance)
                .ok_or_else(|| DocError::Invalid("The planar face's groove extent cannot be measured".into()))?;
            interval = [interval[0].min(low), interval[1].max(high)];
        }
        let indices = plan.indices(interval, u32::MAX)
            .map_err(|error| DocError::Invalid(error.to_string()))?;
        if let Some([first, last]) = indices {
            maximum = maximum.max(u32::try_from(last - first + 1).map_err(|error| DocError::Invalid(error.to_string()))?);
        }
    }
    Ok(maximum)
}

/// Center the chart on the exact trim bounds, optionally aligning it to a named boundary edge.
pub fn planar_knurl_frame(body: &Body, face: usize, reference: Option<usize>, offset: Vec2, tolerance: f64) -> Result<Plane> {
    let mut frame = body.planar_face(face).ok_or_else(|| DocError::Invalid("Select a planar target face".into()))?;
    if let Some(reference) = reference {
        let refusal = || DocError::Invalid("Select a straight reference edge on the target face".into());
        if !solidcraft_kernel::face_edge_indices(body, face).contains(&reference)
            || body.edge_curve_kind(reference) != solidcraft_kernel::EdgeCurveKind::Line
        {
            return Err(refusal());
        }
        let endpoints = body.edge_ends(tolerance)?;
        frame = planar::align_to_edge(frame, endpoints.get(reference).copied().ok_or_else(refusal)?, tolerance).ok_or_else(refusal)?;
    }
    if !offset.is_finite() {
        return Err(DocError::Invalid("Enter a finite planar pattern origin".into()));
    }
    // Infinite support planes can have origins far from the trimmed face.
    // Use the extent in the chosen frame so a zero origin starts on the stock.
    let chart = solidcraft_kernel::planar_faces_on(body, &frame, tolerance)?
        .into_iter()
        .find(|candidate| candidate.face == face)
        .ok_or_else(|| DocError::Invalid("The selected planar face has no exact boundary".into()))?;
    let mid = |direction| {
        let mut lower = f64::INFINITY;
        let mut upper = f64::NEG_INFINITY;
        for region in &chart.regions {
            let (lo, hi) = solidcraft_kernel::affine::region_extent_along(region, direction, tolerance)?;
            lower = lower.min(lo);
            upper = upper.max(hi);
        }
        (lower.is_finite() && upper.is_finite()).then_some(0.5 * lower + 0.5 * upper)
    };
    let center = mid(Vec2::new(1.0, 0.0)).zip(mid(Vec2::new(0.0, 1.0)))
        .ok_or_else(|| DocError::Invalid("The selected planar face has no finite trim bounds".into()))?;
    Ok(Plane { origin: frame.to_world(Vec2::new(center.0, center.1) + offset), ..frame })
}

/// Require both dimensions for a partial extent. Planar positioning uses the planar origin.
pub fn planar_knurl_extent(width: Option<f64>, length: Option<f64>, inset: f64, tolerance: f64) -> Result<Option<Vec2>> {
    let error = || DocError::Invalid("Use the entire planar face or enter a positive width and length. Set the position with the planar origin.".into());
    if !inset.is_finite() || inset < 0.0 {
        return Err(DocError::Invalid("The boundary offset must be a nonnegative length".into()));
    }
    match (width, length) {
        (None, None) => Ok(None),
        (Some(width), Some(length)) if width.is_finite() && length.is_finite() && width > tolerance && length > tolerance => Ok(Some(Vec2::new(width, length))),
        _ => Err(error()),
    }
}

/// A planar reference must uniquely identify one current edge of the selected body.
pub fn planar_knurl_edge(names: &[String], wanted: &str) -> Option<usize> {
    if wanted.is_empty() {
        return None;
    }
    let mut matches = names.iter().enumerate().filter(|(_, name)| name.as_str() == wanted);
    let (index, _) = matches.next()?;
    matches.next().is_none().then_some(index)
}
