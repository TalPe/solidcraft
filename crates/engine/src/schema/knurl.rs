//! Input and result contracts for `solid.knurl`.

use schemars::{JsonSchema, Schema, SchemaGenerator, json_schema};
use serde::de::Error as _;
use serde::{Deserialize, Deserializer, Serialize};
use serde_json::Value;
use solidcraft_doc::knurl::{KnurlPattern, KnurlRepresentation};
use solidcraft_ui_text::{format as localize, tr_by_id};

use super::check::whole;

use super::features::FeatureResult;
use super::types::{AngleExpr, FaceRef, FeatureCommon, LengthExpr, feature_common};

/// Add an editable Modeled or Cosmetic knurl to an external cylindrical or planar face.
#[derive(Debug, Deserialize, JsonSchema)]
#[schemars(deny_unknown_fields)]
pub struct KnurlParams {
    /// A point in mm on the target face, or the face name shown by `model.faces`.
    pub face: FaceRef,
    /// The body the face is on, when the pick would otherwise be ambiguous.
    #[serde(default)]
    pub body: Option<String>,
    /// Knurling pattern. Defaults to straight.
    #[serde(default, deserialize_with = "deserialize_pattern")]
    #[schemars(schema_with = "pattern_schema")]
    pub pattern: KnurlPattern,
    /// Model the grooves or show cosmetic relief while preserving the stock. Default: modeled.
    #[serde(default)]
    #[schemars(schema_with = "representation_schema")]
    pub representation: KnurlRepresentation,
    /// Requested circumferential pitch for cylindrical Straight, or normal pitch for a helical or planar pattern.
    pub pitch: LengthExpr,
    /// Depth below the original surface, measured radially on a cylinder or normally to a plane.
    pub depth: LengthExpr,
    /// Included V-groove profile angle. Default: 90 degrees.
    #[serde(default)]
    pub angle: Option<AngleExpr>,
    /// Diagonal or Diamond family angle from the cylinder axis or planar pattern direction. Defaults to 30°.
    #[serde(default)]
    pub helix_angle: Option<AngleExpr>,
    /// Rotation about the exterior normal of a planar face, default zero.
    #[serde(default)]
    pub planar_rotation: Option<AngleExpr>,
    /// Name from model.edges of a straight boundary edge on the selected planar face.
    #[serde(default)]
    pub planar_reference: Option<String>,
    /// Pattern origin along the planar reference, relative to the face's frame.
    #[serde(default)]
    pub planar_origin_x: Option<LengthExpr>,
    /// Pattern origin perpendicular to the planar reference, in the face plane.
    #[serde(default)]
    pub planar_origin_y: Option<LengthExpr>,
    /// Width of a rectangular partial extent, centred on the planar origin.
    #[serde(default)]
    pub planar_width: Option<LengthExpr>,
    /// Axial offset on a cylinder or inward setback from all boundaries of a planar face. Default zero.
    #[serde(default)]
    pub offset: Option<LengthExpr>,
    /// Axial band length or planar rectangle length. For a partial planar extent, also give `planar_width`.
    #[serde(default)]
    pub length: Option<LengthExpr>,
    /// Cover the whole face within any planar setback. Omit `length` and `planar_width`. Cylinders require zero offset.
    #[serde(default)]
    pub full_length: bool,
    #[serde(flatten, deserialize_with = "feature_common")]
    pub common: FeatureCommon,
}

fn representation_schema(_: &mut SchemaGenerator) -> Schema {
    json_schema!({ "type": "string", "enum": ["modeled", "cosmetic"], "default": "modeled" })
}

fn pattern_schema(_: &mut SchemaGenerator) -> Schema {
    let patterns: Vec<_> = KnurlPattern::ALL.into_iter().filter(|pattern| pattern.is_available()).map(KnurlPattern::id).collect();
    json_schema!({ "type": "string", "enum": patterns, "default": KnurlPattern::default().id() })
}

pub(crate) fn parse_pattern(value: &Value) -> Result<KnurlPattern, String> {
    let id = value
        .as_str()
        .ok_or_else(|| pattern_diagnostic("knurl.pattern_type", &[], || "Invalid knurl pattern. Give a string pattern identifier.".into()))?;
    let pattern = KnurlPattern::from_id(id);
    if let Some(pattern) = pattern.filter(|pattern| pattern.is_available()) {
        return Ok(pattern);
    }
    let label = |pattern: KnurlPattern| {
        let key = pattern.label_key();
        let translated = tr_by_id(key);
        if translated == key { pattern.id() } else { translated }
    };
    let supported = KnurlPattern::ALL.into_iter().filter(|pattern| pattern.is_available()).map(label).collect::<Vec<_>>().join(", ");
    if let Some(pattern) = pattern {
        let name = label(pattern);
        Err(pattern_diagnostic("knurl.pattern_unavailable", &[("pattern", name), ("supported", &supported)], || {
            format!("{name} knurling is not implemented yet. Currently supported pattern: {supported}.")
        }))
    } else {
        let displayed_id: String = id.chars().take(64).collect();
        let displayed_id = format!("{displayed_id:?}");
        Err(pattern_diagnostic("knurl.pattern_invalid", &[("pattern", &displayed_id), ("supported", &supported)], || {
            format!("Invalid knurl pattern {displayed_id}. Currently supported pattern: {supported}.")
        }))
    }
}

fn pattern_diagnostic(key: &str, args: &[(&str, &str)], headless: impl FnOnce() -> String) -> String {
    if tr_by_id(key) == key { headless() } else { localize(key, args) }
}

fn deserialize_pattern<'de, D: Deserializer<'de>>(deserializer: D) -> Result<KnurlPattern, D::Error> {
    parse_pattern(&Value::deserialize(deserializer)?).map_err(|error| D::Error::custom(whole(error)))
}

/// The feature and the measurements of the knurl actually produced.
#[derive(Debug, Serialize, JsonSchema)]
pub struct KnurlResult {
    #[serde(flatten)]
    pub feature: FeatureResult,
    /// Cylindrical groove count or the largest planned planar groove-family count.
    pub groove_count: u32,
    /// Effective pitch in mm in the pattern's pitch convention.
    pub effective_pitch: f64,
    /// Diameter in mm at the bottom of modeled cylindrical grooves.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub root_diameter: Option<f64>,
}
