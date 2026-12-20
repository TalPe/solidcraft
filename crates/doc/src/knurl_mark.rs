//! Evaluated cosmetic Knurl markings. A marking carries only a cylindrical
//! frame and pattern parameters; it never becomes a body or part of an export.

use cad_geom::knurl::{CylinderChart, Input, Plan};
use cad_geom::plane_geom::PlaneGeom;
use cad_values::{Plane, Vec3};
use serde::{Deserialize, Serialize};
use solidcraft_kernel::{Body, KnurlRequest};

use crate::{DocError, KnurlReport, Mat, Result, knurl::KnurlPattern};

/// Cosmetic uses the same integer fit in the editor and evaluator.
pub const COSMETIC_KNURL_GROOVES: u32 = 500;

/// A display-only marking on a cylindrical face.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct KnurlMark {
    /// The feature that created the marking.
    pub feature: u64,
    /// Name of the marked body in this state.
    pub body: String,
    frame: Plane,
    height: f64,
    radius: f64,
    pattern: KnurlPattern,
    pitch: f64,
    depth: f64,
    included: f64,
    helix: Option<f64>,
    offset: f64,
    length: f64,
    tolerance: f64,
}

impl KnurlMark {
    pub(crate) fn create(
        feature: u64,
        name: &str,
        body: &Body,
        face: usize,
        pattern: KnurlPattern,
        ask: KnurlRequest,
        helix: Option<f64>,
    ) -> Result<(Self, KnurlReport)> {
        let cylinder = solidcraft_kernel::cylinder_between_rims(body, face)
            .filter(|c| !c.internal)
            .ok_or_else(|| DocError::Invalid("Select an external cylindrical face with two coaxial rims".into()))?;
        if body.is_surface() || body.is_mesh() || body.material_region_count() != 1 {
            return Err(DocError::Invalid("Select an external cylindrical face on one closed solid".into()));
        }
        let height = cylinder.end - cylinder.start;
        let frame = Plane::from_normal(cylinder.axis_point, cylinder.axis.vec())
            .ok_or_else(|| DocError::Invalid("Invalid knurl cylinder frame".into()))?
            .offset(cylinder.start);
        #[cfg(feature = "solidcore")]
        let tolerance = solidcraft_kernel::knurl::band_tolerance(body);
        #[cfg(not(feature = "solidcore"))]
        let tolerance = 2.0 * body.tolerance();
        let mark = Self {
            feature,
            body: name.into(),
            frame,
            height,
            radius: cylinder.radius,
            pattern,
            pitch: ask.pitch,
            depth: ask.depth,
            included: ask.angle_deg.to_radians(),
            helix: helix.map(f64::to_radians),
            offset: ask.offset,
            length: ask.length.unwrap_or(height),
            tolerance,
        };
        let plan = mark.plan().map_err(|error| DocError::Invalid(error.to_string()))?;
        let family = plan.families()[0].ok_or_else(|| DocError::Invalid("Missing knurl marking family".into()))?;
        Ok((mark, KnurlReport { groove_count: family.count(), effective_pitch: family.normal_pitch(), root_diameter: 2.0 * plan.root_radius() }))
    }

    fn plan(&self) -> std::result::Result<Plan, cad_geom::knurl::Refusal> {
        Plan::new(Input {
            pattern: self.pattern.mathematical(),
            radius: self.radius,
            height: self.height,
            pitch: self.pitch,
            depth: self.depth,
            angle: self.included,
            helix_angle: self.helix,
            offset: self.offset,
            length: self.length,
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
        let chart = CylinderChart::new(self.frame.origin, self.frame.normal(), self.frame.x, self.radius, self.tolerance).ok()?;
        Some((self.plan().ok()?, chart))
    }

    /// Fit the material's analytic cylindrical response to the current feature.
    pub fn relief_shader_data(&self) -> Option<solidcraft_viewport::surface::CylindricalRelief> {
        use solidcraft_viewport::surface::{CylindricalRelief, ReliefFamily};
        let plan = self.plan().ok()?;
        Some(CylindricalRelief {
            origin: self.frame.origin.to_f32(),
            axis: self.frame.normal().to_f32(),
            zero: self.frame.x.to_f32(),
            radius: self.radius as f32,
            band: plan.band().map(|z| z as f32),
            depth: self.depth as f32,
            families: plan.families().map(|family| family.map(|f| ReliefFamily {
                slope: f.slope().map(|slope| slope as f32),
                pitch: f.circumferential_pitch().unwrap_or_else(|| f.normal_pitch()) as f32,
                phase: f.phase() as f32,
                half_mouth: f.mouth_half_width() as f32,
            })),
            recessed: matches!(self.pattern, KnurlPattern::DiamondRecessed | KnurlPattern::CrossRecessed),
        })
    }

    /// Sample schematic strokes on the marked cylinder, subject to the caller's display limit.
    pub fn segments(&self, limit: usize) -> Vec<[Vec3; 2]> {
        let Ok(plan) = self.plan() else { return Vec::new() };
        let Ok(chart) = CylinderChart::new(self.frame.origin, self.frame.normal(), self.frame.x, self.radius, self.tolerance) else {
            return Vec::new();
        };
        cad_geom::knurl::marking::segments(plan, chart, limit)
    }

    /// Whether the current CAD face carries this marking.
    pub fn matches_cylinder(&self, origin: Vec3, axis: Vec3, radius: f64) -> bool {
        cad_geom::knurl::marking::same_cylinder([self.frame.origin, self.frame.normal()], self.radius, [origin, axis], radius, self.tolerance)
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
