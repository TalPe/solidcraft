//! The parametric knurl command, shared by the CLI and command API.

use serde_json::{Value, json};
use solidcraft_doc::expr::Kind;
use solidcraft_doc::knurl::{KnurlPattern, KnurlRepresentation};
use solidcraft_doc::{BodyName, Expr, FacePick, FeatureKind};

use super::CommandSpec;
use super::features::{add_feature_local, built_length};
use crate::params::{bad, req_expr, str_};
use crate::schema::knurl::{KnurlParams, KnurlResult, parse_pattern};
use crate::schema::{Contract, ParamCheck, TypedContract, output_schema_for};
use crate::{EngineError, Result, Session};

pub(crate) const CMD: &str = "solid.knurl";
const CONTRACT: TypedContract<KnurlParams> = TypedContract::new();

pub static COMMANDS: &[CommandSpec] = &[
    CommandSpec::new(CMD, "Knurl", crate::checked!("solid.knurl", knurl))
        .at("SOLID", "MODIFY")
        .icon("knurl")
        .begins_edit_when(|params| {
            // A refused pattern must not finish an active sketch before validation.
            params.get("pattern").is_none_or(|value| value.as_str().and_then(KnurlPattern::from_id).is_some_and(KnurlPattern::is_available))
        })
        .contract(&CONTRACT)
        .output(output_schema_for::<KnurlResult>)
        .params("face: point [x,y,z] in mm or name from model.faces; body?: body name; pattern?: a registered Knurl identifier (default straight); representation?: modeled (default) or cosmetic; pitch, depth: length expressions; helix_angle?: angle to the cylinder axis for helical patterns or planar diagonal direction (default 30 deg); planar_rotation?: rotate the planar pattern about the target face normal; planar_reference?: named straight boundary edge; planar_origin_x?, planar_origin_y?: origin in the face frame; planar_width: width of a partial planar rectangle; angle?: included V-groove profile angle expression (default 90 deg); offset?: axial offset on cylinders or inward boundary setback on planar faces (default 0); length: the band or partial rectangle length, or full_length: true for the entire target. Returns groove_count and effective_pitch (mm), plus root_diameter (mm) for modeled cylindrical Knurl."),
];

pub(super) fn pattern_from_params(params: &Value) -> Result<KnurlPattern> {
    Ok(params.get("pattern").map(parse_pattern).transpose().map_err(|error| bad(CMD, error))?.unwrap_or_default())
}

fn knurl(s: &mut Session, p: &Value) -> Result<Value> {
    if s.param_check != ParamCheck::Strict
        && let Some(issue) = CONTRACT.check(p).into_iter().next()
    {
        return Err(bad(CMD, issue.message));
    }
    let pattern = pattern_from_params(p)?;
    let representation: KnurlRepresentation = p.get("representation").cloned().map(serde_json::from_value).transpose()
        .map_err(|error| bad(CMD, format!("representation: {error}")))?.unwrap_or_default();
    let pick = p.get("face").ok_or_else(|| bad(CMD, "`face` is required: give a point or a face name from model.faces"))?;
    let pitch = req_expr(CMD, p, "pitch")?;
    let depth = req_expr(CMD, p, "depth")?;
    let angle = super::features::optional_expr(p, "angle", CMD)?.unwrap_or_else(|| Expr::new("90 deg"));
    let helix_angle = super::features::optional_expr(p, "helix_angle", CMD)?;
    let planar_rotation = super::features::optional_expr(p, "planar_rotation", CMD)?;
    let planar_reference = str_(p, "planar_reference").map(str::to_owned);
    let planar_origin_x = super::features::optional_expr(p, "planar_origin_x", CMD)?;
    let planar_origin_y = super::features::optional_expr(p, "planar_origin_y", CMD)?;
    let planar_width = super::features::optional_expr(p, "planar_width", CMD)?;
    if let Some(helix) = &helix_angle {
        if !pattern.uses_helix() {
            return Err(bad(CMD, "helix_angle is only available for helical patterns"));
        }
        let value = s.doc.eval(helix, Kind::Angle).map_err(|error| bad(CMD, format!("helix_angle: {error}")))?;
        if !(0.0 < value && value < std::f64::consts::FRAC_PI_2) {
            return Err(bad(CMD, "helix_angle must be greater than 0 and less than 90 degrees"));
        }
    }
    let offset = super::features::optional_expr(p, "offset", CMD)?.unwrap_or_else(|| Expr::new("0 mm"));
    let length = super::features::optional_expr(p, "length", CMD)?;
    let full_length = p.get("full_length").and_then(Value::as_bool).unwrap_or(false);
    match (full_length, length.as_ref()) {
        (true, Some(_)) => return Err(bad(CMD, "give `length` or `full_length: true`, not both")),
        (false, None) => return Err(bad(CMD, "give a band or planar rectangle `length`, or set `full_length: true`")),
        _ => {}
    }
    let length_value = |key, expr: &Expr| built_length(s, expr).map_err(|e| bad(CMD, format!("{key}: {e}")));
    for (key, expr) in [("pitch", &pitch), ("depth", &depth)].into_iter().chain(length.as_ref().map(|e| ("length", e))) {
        if length_value(key, expr)? <= 0.0 {
            return Err(bad(CMD, format!("`{key}` must be greater than zero")));
        }
    }
    let start = length_value("offset", &offset)?;
    if start < 0.0 {
        return Err(bad(CMD, "`offset` must be nonnegative"));
    }
    let included = s.doc.eval(&angle, Kind::Angle).map_err(|e| bad(CMD, format!("angle: {e}")))?;
    if !(0.0 < included && included < std::f64::consts::PI) {
        return Err(bad(CMD, "the included `angle` must be greater than 0 and less than 180 degrees"));
    }

    let input = s.model.state();
    let owner = super::face::single_face_owner(&input, pick, str_(p, "body"), CMD)?;
    let _local = crate::frames::local_geometry();
    let face = FacePick(super::face::face_ref(s, pick, Some(&owner.name), CMD)?);
    let index = owner.body.face_at_point(face.0).map_err(|error| bad(CMD, error.to_string()))?
        .ok_or_else(|| bad(CMD, "The picked point is not on a target face."))?;
    if owner.body.planar_face(index).is_none() {
        super::knurl_query::knurl_cylinder(&owner.body, index)?;
        if full_length && start != 0.0 {
            return Err(bad(CMD, "Use a zero axial offset for a full-length cylindrical band."));
        }
    }
    let body = BodyName(owner.definition_name().to_owned());
    let mut out = add_feature_local(s, p, FeatureKind::Knurl { body, face, pattern, representation, helix_angle, planar_rotation, planar_reference, planar_origin_x, planar_origin_y, planar_width, pitch, depth, angle, offset, length })?;
    if !s.construct_only {
        let id = out.get("feature").and_then(Value::as_u64).ok_or_else(|| EngineError::Internal(CMD.into(), "missing Knurl feature id".into()))?;
        let state = s.model.state();
        let metrics = state.knurl_reports.get(&id).ok_or_else(|| EngineError::Internal(CMD.into(), "missing Knurl measurements".into()))?;
        out["groove_count"] = json!(metrics.groove_count);
        out["effective_pitch"] = json!(metrics.effective_pitch);
        if representation.is_modeled() && metrics.root_diameter > 0.0 {
            out["root_diameter"] = json!(metrics.root_diameter);
        }
    }
    Ok(out)
}
