//! Read-only measurements for a Knurl editor's current face and expressions.

#[cfg(not(feature = "solidcore"))]
use cad_geom::cylinder::full_turn_error;
use cad_geom::knurl::{Input, Plan, PitchFit, crossing, diagonal, fit_pitch, planar};
#[cfg(feature = "solidcore")]
use cad_geom::knurl::diamond;
use cad_geom::v_grooves::{Profile, Refusal, axial_band};
use cad_geom::vec_geom::Vec2Geom;
use cad_values::Vec2;
use serde_json::Value;
use solidcraft_doc::expr::Kind;
use solidcraft_doc::{COSMETIC_KNURL_GROOVES, Expr, KnurlReport, ModelBody, knurl::KnurlPattern};
use solidcraft_kernel::{Body, CylinderFace, FaceSurface, FaceSurfaceKind};
#[cfg(not(feature = "solidcore"))]
use solidcraft_kernel::EdgeCurveKind;
use solidcraft_ui_text::{format as localize, tr_by_id};

use super::features::{built_length, optional_expr};
use super::knurl::{CMD, pattern_from_params};
use crate::params::{bad, req_expr};
use crate::{EngineError, Result, Session};

/// An exact face in the current or upstream solid and its persistent command reference.
#[derive(Clone, Debug)]
pub struct KnurlFace {
    /// Displayed body name, including its occurrence if placed.
    pub body: String,
    /// Persistent face name for the command parameters.
    pub face: String,
    /// Cylinder diameter in millimetres.
    pub diameter: f64,
    /// Cylinder length in millimetres.
    pub length: f64,
    stock: Body,
    index: usize,
    cylinder: Option<CylinderFace>,
    planar_edges: Vec<String>,
    direct_stock: bool,
    bore_radius: Option<f64>,
}

fn diameter(radius: f64) -> f64 {
    Vec2::new(radius, 0.0).dist(Vec2::new(-radius, 0.0))
}

/// Identify a supported non-planar Knurl carrier for the editor and command.
pub(super) fn knurl_cylinder(stock: &Body, face: usize) -> Result<CylinderFace> {
    let cylinder = solidcraft_kernel::exact_cylinder_face(stock, face).ok_or_else(|| {
        let key = match solidcraft_kernel::face_surface_kind(stock, face) {
            FaceSurfaceKind::Analytic(FaceSurface::Cone { .. }) => "knurl.validation.surface_conical",
            FaceSurfaceKind::Analytic(FaceSurface::Sphere { .. }) => "knurl.validation.surface_spherical",
            FaceSurfaceKind::Analytic(FaceSurface::Torus { .. }) => "knurl.validation.surface_toroidal",
            FaceSurfaceKind::Spline => "knurl.validation.surface_freeform",
            _ => "knurl.validation.surface_unsupported",
        };
        surface_error(key)
    })?;
    if cylinder.internal {
        return Err(surface_error("knurl.validation.surface_internal"));
    }
    Ok(cylinder)
}

fn surface_error(key: &str) -> EngineError {
    bad(CMD, solidcraft_ui_text::format_with_shared_english(key, &[]))
}

/// Inspect the canonical B-rep face addressed by the viewport pick.
pub fn knurl_face(body: &ModelBody, face: usize) -> Result<KnurlFace> {
    let stock = &body.body;
    #[cfg(feature = "solidcore")]
    let supported = solidcraft_kernel::knurl::supports_stock(stock);
    #[cfg(not(feature = "solidcore"))]
    let supported = stock.held_body().is_none();
    if !supported || stock.is_mesh() || stock.is_surface() || stock.shell_count() != 1 || stock.material_region_count() != 1 {
        return Err(validation_error("knurl.validation.pick_solid"));
    }
    if face >= stock.face_count() {
        return Err(validation_error("knurl.validation.invalid_face_reference"));
    }
    let names = solidcraft_doc::naming::face_names(body);
    let name = names.get(face).filter(|name| !name.is_empty()).ok_or_else(|| validation_error("knurl.validation.invalid_face_reference"))?;
    if names.iter().filter(|other| *other == name).count() != 1 {
        return Err(validation_error("knurl.validation.invalid_face_reference"));
    }
    if stock.planar_face(face).is_some() {
        return Ok(KnurlFace {
            body: body.name.clone(), face: name.clone(), diameter: 0.0, length: 0.0, stock: stock.clone(),
            index: face, cylinder: None, planar_edges: solidcraft_doc::naming::edge_names(body), direct_stock: false, bore_radius: None,
        });
    }
    let cylinder = knurl_cylinder(stock, face)?;
    solidcraft_kernel::cylinder_between_rims(stock, face).ok_or_else(|| validation_error("knurl.validation.circular_rims"))?;
    #[cfg(feature = "solidcore")]
    let (direct_stock, bore_radius) = {
        use solidcraft_kernel::knurl::{CylindricalStock, cylindrical_stock};
        match cylindrical_stock(stock, face) {
            Some(CylindricalStock::Solid) => (true, None),
            Some(CylindricalStock::Hollow { bore_radius }) => (false, Some(bore_radius)),
            None => (false, None),
        }
    };
    #[cfg(not(feature = "solidcore"))]
    let (direct_stock, bore_radius) = {
        let face_count = stock.face_count();
        let planar_caps = (0..face_count).filter(|&index| index != face && stock.planar_face(index).is_some()).count();
        let simple_stock = matches!(face_count, 3 | 4)
            && planar_caps == 2
            && stock.split_lines().is_none_or(|lines| lines.is_empty())
            && solidcraft_kernel::revolution_axis(stock).is_ok_and(|axis| axis.is_some());
        let direct_stock = simple_stock && face_count == 3 && has_whole_cap_rims(stock, face);
        let bore_radius = (simple_stock && face_count == 4)
            .then(|| {
                (0..face_count)
                    .filter(|&index| index != face)
                    .find_map(|index| solidcraft_kernel::exact_cylinder_face(stock, index).filter(|bore| bore.internal).map(|bore| bore.radius))
            })
            .flatten();
        (direct_stock, bore_radius)
    };
    Ok(KnurlFace {
        body: body.name.clone(),
        face: name.clone(),
        diameter: diameter(cylinder.radius),
        length: Vec2::new(cylinder.end, 0.0).dist(Vec2::new(cylinder.start, 0.0)),
        stock: stock.clone(),
        index: face,
        cylinder: Some(cylinder),
        planar_edges: Vec::new(),
        direct_stock,
        bore_radius,
    })
}

#[cfg(not(feature = "solidcore"))]
/// Both planar caps must be bounded by exactly one circle of the selected wall.
fn has_whole_cap_rims(stock: &Body, wall: usize) -> bool {
    let wall_edges = solidcraft_kernel::face_edge_indices(stock, wall);
    (0..stock.face_count()).filter(|&face| face != wall).all(|cap| {
        let cap_edges = solidcraft_kernel::face_edge_indices(stock, cap);
        let [edge] = cap_edges.as_slice() else { return false };
        wall_edges.contains(edge)
            && matches!(stock.edge_curve_kind(*edge), EdgeCurveKind::Circle { radius, span, .. }
                if full_turn_error(span.abs(), radius) <= band_tolerance(stock))
    })
}

fn band_tolerance(stock: &Body) -> f64 {
    #[cfg(feature = "solidcore")]
    let tolerance = solidcraft_kernel::knurl::band_tolerance(stock);
    #[cfg(not(feature = "solidcore"))]
    let tolerance = 2.0 * stock.tolerance();
    tolerance
}

/// Independent editor readouts and all known blocking conditions for a Knurl request.
#[derive(Default)]
pub struct KnurlAssessment {
    /// Rounded primary groove count when the pitch and direction are known.
    pub groove_count: Option<u32>,
    /// Fitted normal pitch in millimetres.
    pub effective_pitch: Option<f64>,
    /// Root diameter in millimetres, when a usable depth is known.
    pub root_diameter: Option<f64>,
    /// Reasons the request cannot currently be applied.
    pub blocking: Vec<EngineError>,
}

fn collect<T>(result: Result<T>, blocking: &mut Vec<EngineError>) -> Option<T> {
    match result {
        Ok(value) => Some(value),
        Err(error) => {
            blocking.push(error);
            None
        }
    }
}

impl KnurlFace {
    /// Whether the current exact target lies on a plane.
    pub fn is_planar(&self) -> bool {
        self.cylinder.is_none()
    }

    /// Exact edge name on this target's stock, for a planar reference pick.
    pub fn planar_reference_name(&self, index: usize) -> Option<&str> {
        self.planar_edges.get(index).map(String::as_str)
    }

    /// Evaluate the request for UI readouts and report independent refusals.
    pub fn assess(&self, session: &Session, params: &Value) -> KnurlAssessment {
        let mut view = KnurlAssessment::default();
        let errors = &mut view.blocking;
        let tolerance = band_tolerance(&self.stock);
        let pattern = collect(pattern_from_params(params), errors);
        let pitch = collect(req_expr(CMD, params, "pitch").and_then(|expr| length(session, &expr, "knurl.ui.pitch"))
            .and_then(|value| {
                if value > 0.0 {
                    Ok(value)
                } else {
                    Err(bad(CMD, localize("knurl.validation.pitch_value", &[("requested", &diagnostic_length(&session.doc, value))])))
                }
            }), errors);
        let depth = collect(req_expr(CMD, params, "depth").and_then(|expr| length(session, &expr, "ui.depth"))
            .and_then(|value| {
                if value > tolerance {
                    Ok(value)
                } else {
                    Err(bad(CMD, localize("knurl.validation.depth_value", &[
                        ("requested", &diagnostic_length(&session.doc, value)), ("limit", &diagnostic_length(&session.doc, tolerance)),
                    ])))
                }
            }), errors);
        let angle_value = |field, key, default| {
            let expr = optional_expr(params, field, CMD)?.unwrap_or_else(|| Expr::new(default));
            session.doc.eval(&expr, Kind::Angle).map_err(|error| expression_error(key, &error))
        };
        let angle = collect(angle_value("angle", "knurl.ui.angle", "90 deg").and_then(|value| {
            (0.0 < value && value < std::f64::consts::PI).then_some(value).ok_or_else(|| bad(CMD,
                localize("knurl.validation.groove_range_value", &[("requested", &format!("{:.4}", value.to_degrees()))])))
        }), errors);
        let helix = collect(if pattern.is_some_and(KnurlPattern::uses_helix) {
            angle_value("helix_angle", "knurl.ui.helix_angle", "30 deg").and_then(|value| {
                (0.0 < value && value < std::f64::consts::FRAC_PI_2).then_some(value).ok_or_else(|| bad(CMD,
                    localize("knurl.validation.helix_range", &[("requested", &format!("{:.4}", value.to_degrees()))])))
            })
        } else { Ok(0.0) }, errors);
        let offset_label = if self.cylinder.is_some() { "ui.offset" } else { "knurl.ui.planar_inset" };
        let offset = collect(optional_expr(params, "offset", CMD).and_then(|expr| {
            expr.as_ref().map(|e| length(session, e, offset_label)).transpose().map(|value| value.unwrap_or(0.0))
        }), errors);
        let band_length = collect(optional_expr(params, "length", CMD).and_then(|expr| {
            expr.as_ref().map(|e| length(session, e, "ui.length")).transpose()
        }), errors);
        let full_length = params.get("full_length").and_then(Value::as_bool).unwrap_or(false);
        let Some(cylinder) = self.cylinder else {
            let value = |field, label| {
                optional_expr(params, field, CMD)?.as_ref().map(|expr| length(session, expr, label)).transpose()
            };
            let origin_x = collect(value("planar_origin_x", "knurl.ui.planar_origin_x"), errors);
            let origin_y = collect(value("planar_origin_y", "knurl.ui.planar_origin_y"), errors);
            let width = collect(value("planar_width", "ui.width"), errors);
            let extent = width.zip(band_length).zip(offset).and_then(|((width, length), offset)| {
                if full_length == length.is_some() {
                    errors.push(validation_error("knurl.validation.planar_full_face"));
                    None
                } else {
                    collect(solidcraft_doc::planar_knurl_extent(width, length, offset, tolerance)
                        .map_err(|_| {
                            if offset < 0.0 {
                                bad(CMD, localize("knurl.validation.planar_inset_nonnegative",
                                    &[("requested", &diagnostic_length(&session.doc, offset))]))
                            } else {
                                validation_error("knurl.validation.planar_full_face")
                            }
                        }), errors).map(|extent| (extent, offset))
                }
            });
            let cosmetic = params.get("representation").and_then(Value::as_str) == Some("cosmetic");
            view.effective_pitch = pitch;
            let rotation = collect(angle_value("planar_rotation", "knurl.ui.planar_rotation", "0 deg"), errors);
            let reference = collect(params.get("planar_reference").and_then(Value::as_str).map(|name| {
                solidcraft_doc::planar_knurl_edge(&self.planar_edges, name)
                    .ok_or_else(|| validation_error("knurl.validation.planar_reference"))
            }).transpose(), errors);
            let frame = reference.zip(origin_x).zip(origin_y).and_then(|((edge, x), y)| {
                let origin = Vec2::new(x.unwrap_or_default(), y.unwrap_or_default());
                collect(solidcraft_doc::planar_knurl_frame(&self.stock, self.index, edge, origin, tolerance)
                    .map_err(|_| validation_error("knurl.validation.planar_reference")), errors)
            });
            if let (Some(pitch), Some(depth), Some(angle), Some(pattern), Some(helix), Some(rotation)) = (pitch, depth, angle, pattern, helix, rotation)
                && let Some(plan) = collect(planar::Plan::new(pattern.mathematical(), pitch, depth, angle, rotation,
                    pattern.uses_helix().then_some(helix), tolerance).map_err(|reason| {
                        if reason == cad_geom::knurl::Refusal::Land {
                            bad(CMD, localize("knurl.validation.overlap_values", &[
                                ("pitch", &diagnostic_length(&session.doc, pitch)), ("depth", &diagnostic_length(&session.doc, depth)),
                            ]))
                        } else { validation_error("knurl.validation.size") }
                    }), errors)
                && let Some((frame, (extent, inset))) = frame.zip(extent)
            {
                view.groove_count = collect(solidcraft_doc::planar_groove_count(&self.stock, self.index, frame, plan, extent, inset, tolerance)
                    .map_err(|error| bad(CMD, error.to_string())), errors);
                if !cosmetic {
                    collect(solidcraft_kernel::assess_planar_knurl(&self.stock, self.index, frame, plan, extent, inset, pattern.mathematical(), depth)
                        .map_err(|error| bad(CMD, error.to_string())), errors);
                } else if let Some(requested) = view.groove_count.filter(|count| *count > COSMETIC_KNURL_GROOVES) {
                    errors.push(bad(CMD, localize("knurl.validation.planar_density", &[
                        ("requested", &requested.to_string()), ("limit", &COSMETIC_KNURL_GROOVES.to_string()),
                    ])));
                }
            }
            return view;
        };
        let band = offset.zip(band_length).and_then(|(offset, band_length)| {
            collect(if full_length == band_length.is_some() || (full_length && offset != 0.0) {
                Err(validation_error("knurl.validation.axial_extent"))
            } else {
                axial_band(self.length, offset, band_length.unwrap_or(self.length), false, tolerance)
                    .map_err(|_| {
                        let shown = |value| diagnostic_length(&session.doc, value);
                        bad(CMD, localize("knurl.validation.band_value", &[
                            ("offset", &shown(offset)), ("length", &shown(band_length.unwrap_or(self.length))), ("height", &shown(self.length)),
                        ]))
                    })
            }, errors)
        });
        let cosmetic = params.get("representation").and_then(Value::as_str) == Some("cosmetic");
        let crossing_pattern = pattern.is_some_and(|pattern| matches!(
            pattern, KnurlPattern::DiamondRaised | KnurlPattern::DiamondRecessed | KnurlPattern::CrossRaised | KnurlPattern::CrossRecessed
        ));
        #[cfg(feature = "solidcore")]
        let direct_cross = self.direct_stock && !cosmetic
            && pattern.is_some_and(|pattern| matches!(pattern, KnurlPattern::CrossRaised | KnurlPattern::CrossRecessed));
        #[cfg(not(feature = "solidcore"))]
        let direct_cross = false;
        #[cfg(feature = "solidcore")]
        let direct_diamond = self.direct_stock && !cosmetic && pattern.is_some_and(|pattern|
            matches!(pattern, KnurlPattern::DiamondRaised | KnurlPattern::DiamondRecessed));
        #[cfg(not(feature = "solidcore"))]
        let direct_diamond = false;
        let advanced = pattern.is_some_and(|pattern| pattern != KnurlPattern::Straight);
        let reaches_rim = band.is_some_and(|[lo, hi]| lo == 0.0 || hi == self.length);
        let full = band.is_some_and(|[lo, hi]| lo == 0.0 && hi == self.length);
        let direct = self.direct_stock && (!reaches_rim || full);
        if !cosmetic {
            if advanced && !self.direct_stock {
                errors.push(validation_error("knurl.validation.advanced_stock"));
            }
            if crossing_pattern && reaches_rim && !(direct_cross || direct_diamond) {
                errors.push(bad(CMD, localize("knurl.validation.crossing_extent", &[
                    ("clearance", &diagnostic_length(&session.doc, tolerance)),
                ])));
            } else if reaches_rim && !advanced && !self.direct_stock && self.bore_radius.is_none() {
                errors.push(validation_error("knurl.validation.rim_clearance"));
            }
        }
        let (limit, max_intersections) = if cosmetic { (COSMETIC_KNURL_GROOVES, u64::MAX) }
            else if direct_cross { direct_cross_limits() }
            else if direct_diamond { direct_diamond_limits() }
            else if crossing_pattern { (crossing::MAX_GROOVES, crossing::MAX_INTERSECTIONS) }
            else if advanced { (diagonal::MAX_GROOVES, 0) }
            else { (straight_limit(direct), 0) };
        let fit = pitch.zip(helix).and_then(|(pitch, helix)| {
            let fit = fit_pitch(cylinder.radius, pitch, helix).map_err(|error| match error {
                cad_geom::knurl::Refusal::GrooveLimit => bad(CMD, localize("knurl.validation.pitch_closure", &[
                    ("requested", &diagnostic_length(&session.doc, pitch)), ("limit", &limit.to_string()),
                ])),
                other => bad(CMD, other.to_string()),
            });
            collect(fit, errors)
        });
        view.groove_count = fit.map(|f| f.count);
        view.effective_pitch = fit.map(|f| f.effective_pitch);
        if let Some(fit) = fit.filter(|fit| fit.count > limit) {
            errors.push(density_error(&session.doc, fit, limit, cosmetic));
        }
        let depth = depth.and_then(|depth| {
            let root = cylinder.radius - depth;
            if root <= tolerance {
                errors.push(wall_error(&session.doc, cylinder.radius - tolerance, depth));
                return None;
            }
            view.root_diameter = Some(diameter(root));
            if !advanced && !cosmetic && let Some(bore) = self.bore_radius.filter(|&bore| root <= bore + tolerance) {
                errors.push(bad(CMD, localize("knurl.validation.bore_wall_values", &[
                    ("depth", &diagnostic_length(&session.doc, depth)),
                    ("limit", &diagnostic_length(&session.doc, cylinder.radius - bore - tolerance)),
                ])));
            }
            Some(depth)
        });
        if fit.is_none() {
            return view;
        }
        if advanced || cosmetic {
            let Some((pattern, pitch, beta, [lo, hi])) = (|| Some((pattern?, pitch?, helix?, band?)))() else { return view; };
            // Family and crossing counts describe the periodic layout even when
            // the requested depth or angle made its relief impossible.
            let input = |depth, angle| Input {
                pattern: pattern.mathematical(), radius: cylinder.radius, height: self.length,
                pitch, depth, angle, helix_angle: pattern.uses_helix().then_some(beta), offset: lo, length: hi - lo,
                phase: 0.0, protected_radius: 0.0, tolerance, max_grooves: u32::MAX, max_intersections: u64::MAX,
            };
            let plan = depth.zip(angle).and_then(|(depth, angle)| {
                collect(Plan::new(input(depth, angle)).map_err(|error| match error {
                    cad_geom::knurl::Refusal::Land => bad(CMD, localize("knurl.validation.overlap_values", &[
                        ("pitch", &diagnostic_length(&session.doc, pitch)),
                        ("depth", &diagnostic_length(&session.doc, depth)),
                    ])),
                    cad_geom::knurl::Refusal::Wall => wall_error(&session.doc, cylinder.radius - tolerance, depth),
                    cad_geom::knurl::Refusal::InvalidSize => validation_error("knurl.validation.size"),
                    other => bad(CMD, other.to_string()),
                }), errors)
            });
            #[cfg(feature = "solidcore")]
            let valid_relief = plan.is_some();
            // A shallow witness has the same grid and does not perform a cut.
            let plan = plan.or_else(|| {
                crossing_pattern.then(|| Plan::new(input(2.0 * tolerance, std::f64::consts::FRAC_PI_2)).ok()).flatten()
            });
            let Some(plan) = plan else { return view; };
            if let Some(family) = plan.families()[1].filter(|family| family.count() > limit && family.slope().is_none()) {
                errors.push(bad(CMD, localize("knurl.validation.ring_limit", &[
                    ("requested", &family.count().to_string()), ("limit", &limit.to_string()),
                ])));
            }
            let crossings = plan.intersection_count();
            #[cfg(feature = "solidcore")]
            if direct_cross && valid_relief && crossings != 0 {
                let ring_count = plan.families()[1].map_or(0, |rings| rings.count());
                let legacy = !reaches_rim && crossings <= crossing::MAX_INTERSECTIONS
                    && fit.is_some_and(|fit| fit.count <= crossing::MAX_GROOVES) && ring_count <= crossing::MAX_GROOVES;
                if !legacy {
                    if let Some(fit) = fit.filter(|fit| fit.count < solidcraft_kernel::knurl::CROSS_DIRECT_MIN_ANGULAR) {
                        let limit = solidcraft_kernel::knurl::CROSS_DIRECT_MIN_ANGULAR;
                        errors.push(bad(CMD, localize("knurl.validation.cross_wide_sector", &[
                            ("requested", &fit.count.to_string()), ("limit", &limit.to_string()),
                            ("pitch", &diagnostic_length(&session.doc, fit.pitch_for(limit))),
                        ])));
                    }
                    if let Some(clearance) = solidcraft_kernel::knurl::cross_ring_clearance(plan).filter(|&clearance| clearance <= tolerance) {
                        errors.push(bad(CMD, localize("knurl.validation.cross_ring_clipping", &[
                            ("clearance", &diagnostic_length(&session.doc, clearance)),
                            ("limit", &diagnostic_length(&session.doc, tolerance)),
                        ])));
                    }
                }
            }
            #[cfg(feature = "solidcore")]
            if direct_diamond && valid_relief && crossings != 0 && crossings <= max_intersections
                && let Some(fit) = fit.filter(|fit| fit.count <= limit)
            {
                let legacy = !reaches_rim && crossings <= crossing::MAX_INTERSECTIONS && fit.count <= crossing::MAX_GROOVES;
                if !legacy {
                    let axis = cylinder.axis.vec();
                    let admission = diamond::admit(pattern.mathematical(), plan, [lo, self.length - hi], [axis.x, axis.y, axis.z], tolerance);
                    let length = |value| diagnostic_length(&session.doc, value);
                    let message = match admission {
                        diamond::Admission::Ready => None,
                        diamond::Admission::Collars { requested, minimum } =>
                            Some(localize("knurl.validation.diamond_collars", &[("requested", &length(requested)), ("limit", &length(minimum))])),
                        diamond::Admission::TiltedEnd => Some(localize("knurl.validation.diamond_tilted", &[])),
                        diamond::Admission::RecessedEnd => Some(localize("knurl.validation.diamond_pocket_ends", &[])),
                        diamond::Admission::RecessedClipping { offset, half_height } => Some(localize(
                            "knurl.validation.diamond_pocket_clip", &[("offset", &length(offset)), ("half_height", &length(half_height))])),
                        diamond::Admission::RecessedBudget { requested, limit } => Some(localize(
                            "knurl.validation.diamond_tile_limit", &[("requested", &requested.to_string()), ("limit", &limit.to_string())])),
                        diamond::Admission::RepeatedRows => Some(localize("knurl.validation.diamond_seam_rows", &[])),
                    };
                    if let Some(message) = message {
                        errors.push(bad(CMD, message));
                    }
                }
            }
            if crossing_pattern && crossings == 0 && !cosmetic {
                errors.push(validation_error("knurl.validation.empty_crossings"));
            }
            if crossings > max_intersections {
                errors.push(bad(CMD, localize("knurl.validation.crossing_limit", &[
                    ("requested", &crossings.to_string()), ("limit", &max_intersections.to_string()),
                ])));
            }
        } else if let (Some(pitch), Some(depth), Some(angle)) = (pitch, depth, angle)
            && let Some(profile) = collect(Profile::new(cylinder.radius, pitch, depth, angle.to_degrees(), tolerance, u32::MAX).map_err(|error| {
                match error {
                    Refusal::Wall => wall_error(&session.doc, cylinder.radius - tolerance, depth),
                    Refusal::Land => bad(CMD, localize("knurl.validation.overlap_values", &[
                        ("pitch", &diagnostic_length(&session.doc, pitch)), ("depth", &diagnostic_length(&session.doc, depth)),
                    ])),
                    other => profile_error(other),
                }
            }), errors)
        {
            view.groove_count = Some(profile.count());
            view.effective_pitch = Some(profile.effective_pitch());
            view.root_diameter = Some(diameter(profile.root()));
            if !direct {
                collect(profile.cutter_envelope().map_err(profile_error), errors);
            }
        }
        view
    }

    /// Return the measured profile only when it is eligible for construction.
    pub fn measure(&self, session: &Session, params: &Value) -> Result<KnurlReport> {
        let view = self.assess(session, params);
        if let Some(error) = view.blocking.into_iter().next() {
            return Err(error);
        }
        let root = if self.is_planar() { Some(0.0) } else { view.root_diameter };
        match (view.groove_count, view.effective_pitch, root) {
            (Some(groove_count), Some(effective_pitch), Some(root_diameter)) => Ok(KnurlReport { groove_count, effective_pitch, root_diameter }),
            _ => Err(validation_error("knurl.validation.size")),
        }
    }
}

fn direct_cross_limits() -> (u32, u64) {
    #[cfg(feature = "solidcore")]
    let limits = (solidcraft_kernel::knurl::CROSS_DIRECT_LIMIT, solidcraft_kernel::knurl::CROSS_DIRECT_INTERSECTIONS);
    #[cfg(not(feature = "solidcore"))]
    let limits = (crossing::MAX_GROOVES, crossing::MAX_INTERSECTIONS);
    limits
}

fn straight_limit(direct: bool) -> u32 {
    #[cfg(feature = "solidcore")]
    let limits = (solidcraft_kernel::knurl::DIRECT_LIMIT, solidcraft_kernel::knurl::CUT_LIMIT);
    #[cfg(not(feature = "solidcore"))]
    let limits = (500, 100);
    if direct { limits.0 } else { limits.1 }
}

fn density_error(doc: &solidcraft_doc::Document, fit: PitchFit, limit: u32, cosmetic: bool) -> EngineError {
    let pitch = diagnostic_length(doc, fit.pitch_for(limit));
    let effective = diagnostic_length(doc, fit.effective_pitch);
    let key = if cosmetic { "knurl.validation.cosmetic_density_limit" } else { "knurl.validation.density_limit" };
    bad(CMD, localize(key, &[
        ("requested", &fit.count.to_string()), ("limit", &limit.to_string()), ("pitch", &pitch), ("effective", &effective),
    ]))
}

fn validation_error(key: &str) -> EngineError {
    bad(CMD, tr_by_id(key))
}

fn length(session: &Session, expr: &Expr, label: &str) -> Result<f64> {
    built_length(session, expr).map_err(|error| expression_error(label, &error))
}

fn expression_error(label: &str, error: &solidcraft_doc::DocError) -> EngineError {
    bad(CMD, localize("knurl.validation.expression", &[("field", tr_by_id(label)), ("reason", &error.to_string())]))
}

fn wall_error(doc: &solidcraft_doc::Document, limit: f64, depth: f64) -> EngineError {
    bad(CMD, localize("knurl.validation.wall_values", &[
        ("depth", &diagnostic_length(doc, depth)), ("limit", &diagnostic_length(doc, limit)),
    ]))
}

fn diagnostic_length(doc: &solidcraft_doc::Document, value: f64) -> String {
    solidcraft_doc::display_units::format_length(value, solidcraft_doc::expr::length_unit_or_mm(&doc.units), 6)
}

fn profile_error(error: Refusal) -> EngineError {
    match error {
        Refusal::InvalidSize => validation_error("knurl.validation.size"),
        Refusal::Count { limit } => bad(CMD, localize("knurl.validation.groove_count", &[("limit", &limit.to_string())])),
        Refusal::Wall => validation_error("knurl.validation.wall"),
        Refusal::Land => validation_error("knurl.validation.overlap"),
    }
}


fn direct_diamond_limits() -> (u32, u64) {
    #[cfg(feature = "solidcore")]
    let limits = (diamond::MAX_STARTS, diamond::MAX_TILES);
    #[cfg(not(feature = "solidcore"))]
    let limits = (crossing::MAX_GROOVES, crossing::MAX_INTERSECTIONS);
    limits
}
