//! The native Knurl form. Its face and measurements come from the command's exact input state.

use crate::{
    SolveApp,
    dialogs::tool_body::ToolBody,
    dialogs::{Dialog, Kind, shown_expr},
    selection::{EDGES, FACES, SelInput, items},
    tool_form::{Content, Field},
};
use serde_json::{Value, json};
use solidcraft_engine::{
    EngineError, Sel, Session,
    cmd::{KnurlAssessment, KnurlFace, knurl_face},
    doc::{Feature, FeatureKind, expr::Kind as ValueKind, knurl::{KnurlPattern, KnurlRepresentation}},
};
use solidcraft_ui_intent::form::Quantity;
use std::cell::RefCell;

pub(crate) const COMMAND: &str = "solid.knurl";
const ONE_FACE: &str = "knurl.ui.select_target";
const REFERENCE: &str = "knurl.ui.planar_reference";
const PRESETS: [&str; 6] = ["0.5 mm", "0.6 mm", "0.8 mm", "1.0 mm", "1.2 mm", "1.6 mm"];

#[derive(Clone, Debug)]
pub struct Knurl {
    pub(crate) pattern: KnurlPattern,
    pub(crate) representation: KnurlRepresentation,
    pub(crate) pitch: String,
    pub(crate) depth: String,
    pub(crate) angle: String,
    pub(crate) helix_angle: String,
    planar_rotation: String,
    planar_origin_x: String,
    planar_origin_y: String,
    planar_width: String,
    pub(crate) full_length: bool,
    pub(crate) offset: String,
    pub(crate) length: String,
    preset: Option<usize>,
    length_initialized: bool,
    saved: Option<SavedExpressions>,
    face_check: RefCell<Option<FaceCheck>>,
}

/// Keep the unchanged input texts exactly as the native feature stored them, including bare
/// numbers and arithmetic saved in millimetres before the design switched display units.
#[derive(Clone, Debug)]
struct SavedExpressions {
    pitch: String,
    depth: String,
    angle: String,
    helix_angle: Option<String>,
    planar_rotation: Option<String>,
    planar_origin_x: Option<String>,
    planar_origin_y: Option<String>,
    planar_width: Option<String>,
    offset: String,
    length: Option<String>,
}

#[derive(Clone, Debug)]
struct FaceCheck {
    revision: u64,
    body: String,
    index: usize,
    language: &'static str,
    result: Result<KnurlFace, String>,
}

impl Default for Knurl {
    fn default() -> Self {
        Self {
            pattern: KnurlPattern::default(),
            representation: if cfg!(target_arch = "wasm32") {
                KnurlRepresentation::Modeled
            } else {
                KnurlRepresentation::Cosmetic
            },
            pitch: PRESETS[3].into(),
            depth: "0.3 mm".into(),
            angle: "90 deg".into(),
            helix_angle: "30 deg".into(),
            planar_rotation: "0 deg".into(),
            planar_origin_x: "0 mm".into(),
            planar_origin_y: "0 mm".into(),
            planar_width: "20 mm".into(),
            full_length: true,
            offset: "0 mm".into(),
            length: String::new(),
            preset: Some(3),
            length_initialized: false,
            saved: None,
            face_check: RefCell::default(),
        }
    }
}

pub(crate) fn start(id: &str) -> Option<(Kind, Vec<SelInput>)> {
    (id == COMMAND).then(|| (Kind::Knurl(Box::default()), vec![
        SelInput::new("knurl.ui.target_face", FACES, false).tip("knurl.ui.target_face_tip"),
        SelInput::new(REFERENCE, EDGES, false).tip("knurl.ui.planar_reference_tip").follows_control(),
    ]))
}

impl Knurl {
    /// The viewport uses exact face indices on the displayed world bodies. Inspect a face
    /// once per pick and revision, since both OK and the calculated rows ask for it.
    fn selected_face(&self, session: &Session, inputs: &[SelInput]) -> Result<KnurlFace, String> {
        let [Sel::Face { body, index, .. }] = items(inputs, 0) else {
            return Err(solidcraft_ui_text::tr_by_id(ONE_FACE).into());
        };
        let language = solidcraft_ui_text::language();
        let mut cached = self.face_check.borrow_mut();
        if let Some(cached) =
            cached.as_ref().filter(|c| c.revision == session.revision && c.body == *body && c.index == *index && c.language == language)
        {
            return cached.result.clone();
        }
        let state = crate::open_meshing::session_world(session);
        let result = state
            .body(body)
            .ok_or_else(|| tr!("knurl.ui.missing_face").to_string())
            .and_then(|owner| knurl_face(owner, *index).map_err(|error| message(&error)));
        *cached = Some(FaceCheck { revision: session.revision, body: body.clone(), index: *index, language, result: result.clone() });
        result
    }

    fn params(&self, session: &Session, face: &KnurlFace, inputs: &[SelInput]) -> Value {
        let expression = |text: &str, saved: Option<&str>, kind| {
            if let Some(saved) = saved.filter(|saved| shown_expr(saved, kind) == text) {
                return saved.to_owned();
            }
            crate::length_input::expression(&session.doc, text, kind)
        };
        let saved = self.saved.as_ref();
        let length = |text: &str, saved: Option<&str>| expression(text, saved, ValueKind::Length);
        let mut params = json!({
            "body": face.body,
            "face": face.face,
            "pattern": self.pattern.id(),
            "pitch": length(&self.pitch, saved.map(|s| s.pitch.as_str())),
            "depth": length(&self.depth, saved.map(|s| s.depth.as_str())),
            "angle": expression(&self.angle, saved.map(|s| s.angle.as_str()), ValueKind::Angle),
        });
        if !self.representation.is_modeled() {
            params["representation"] = json!("cosmetic");
        }
        if self.pattern.uses_helix() {
            params["helix_angle"] = json!(expression(&self.helix_angle, saved.and_then(|s| s.helix_angle.as_deref()), ValueKind::Angle));
        }
        if face.is_planar() {
            params["offset"] = json!(length(&self.offset, saved.map(|s| s.offset.as_str())));
            if self.full_length {
                params["full_length"] = json!(true);
            } else {
                params["planar_width"] = json!(length(&self.planar_width, saved.and_then(|s| s.planar_width.as_deref())));
                params["length"] = json!(length(&self.length, saved.and_then(|s| s.length.as_deref())));
            }
            params["planar_origin_x"] = json!(length(&self.planar_origin_x, saved.and_then(|s| s.planar_origin_x.as_deref())));
            params["planar_origin_y"] = json!(length(&self.planar_origin_y, saved.and_then(|s| s.planar_origin_y.as_deref())));
            params["planar_rotation"] = json!(expression(&self.planar_rotation, saved.and_then(|s| s.planar_rotation.as_deref()), ValueKind::Angle));
            if let [Sel::Edge { body, index, .. }] = items(inputs, 1) {
                let name = (body == &face.body).then(|| face.planar_reference_name(*index)).flatten();
                params["planar_reference"] = json!(name.unwrap_or_default());
            }
        } else if self.full_length {
            params["full_length"] = json!(true);
            params["offset"] = json!(saved.filter(|s| s.length.is_none()).map_or("0 mm", |s| s.offset.as_str()));
        } else {
            params["offset"] = json!(length(&self.offset, saved.map(|s| s.offset.as_str())));
            params["length"] = json!(if self.length.is_empty() && !self.length_initialized {
                format!("{} mm", face.length)
            } else {
                length(&self.length, saved.and_then(|s| s.length.as_deref()))
            });
        }
        params
    }

    fn check(&self, session: &Session, face: &KnurlFace, params: &Value) -> (KnurlAssessment, Vec<String>) {
        let assessment = face.assess(session, params);
        let mut issues: Vec<_> = assessment.blocking.iter().map(message).collect();
        if let Some(label) = self.pattern.unavailable_label_key() {
            issues.push(solidcraft_ui_text::tr_by_id(label).into());
        }
        let mut seen = std::collections::HashSet::with_capacity(issues.len());
        issues.retain(|issue| seen.insert(issue.clone()));
        (assessment, issues)
    }

    pub(crate) fn validation(&self, session: &Session, inputs: &[SelInput]) -> Vec<String> {
        match self.selected_face(session, inputs) {
            Ok(face) => self.check(session, &face, &self.params(session, &face, inputs)).1,
            Err(error) => vec![error],
        }
    }
}

fn message(error: &EngineError) -> String {
    match error {
        EngineError::BadParams { msg, .. } => msg.clone(),
        other => crate::i18n::tr_engine_error(&other.to_string()),
    }
}

pub(crate) fn commands(app: &SolveApp, draft: &Knurl, inputs: &[SelInput]) -> Result<Vec<(String, Value)>, String> {
    let face = draft.selected_face(&app.session, inputs)?;
    let params = draft.params(&app.session, &face, inputs);
    let (_, issues) = draft.check(&app.session, &face, &params);
    if !issues.is_empty() {
        return Err(issues.join("\n"));
    }
    Ok(vec![(COMMAND.into(), params)])
}

pub(crate) fn rows(app: &SolveApp, host: &mut impl ToolBody, draft: &mut Knurl, inputs: &[SelInput]) -> bool {
    let face = draft.selected_face(&app.session, inputs);
    let doc = &app.session.doc;
    let shown = |mm| solidcraft_engine::doc::display_units::format_length(mm, crate::length_input::unit(doc), app.preferences.length_decimals);
    let planar = face.as_ref().is_ok_and(KnurlFace::is_planar);
    let diameter = face.as_ref().map(|face| shown(face.diameter)).unwrap_or_default();
    if !planar {
        host.show([Field::value("knurl_diameter", "ui.diameter", &diameter).target("dialog:knurl_diameter")]);
    }

    let patterns = KnurlPattern::ALL.map(|pattern| {
        let text = solidcraft_ui_text::tr_by_id(pattern.label_key());
        let unavailable = pattern.unavailable_label_key().map(solidcraft_ui_text::tr_by_id);
        (pattern.id(), text, unavailable)
    });
    let mut pattern = KnurlPattern::ALL.iter().position(|p| *p == draft.pattern).unwrap_or_default();
    host.show([
        Field::content("knurl_pattern_group", Content::Heading(tr!("knurl.ui.pattern_group"))),
        Field::content("knurl_pattern", Content::AvailableChoice { label: tr!("knurl.ui.pattern"), selected: &mut pattern, options: &patterns, help: &[] })
            .target("dialog:knurl_pattern"),
        Field::content("knurl_geometry", Content::Heading(tr!("knurl.ui.geometry"))),
    ]);
    if let Some(&choice) = KnurlPattern::ALL.get(pattern).filter(|p| p.is_available()) {
        draft.pattern = choice;
    }

    let representations = [
        ("modeled", tr!("knurl.ui.modeled"), None),
        ("cosmetic", tr!("knurl.ui.cosmetic"), None),
    ];
    let help = [tr!("knurl.ui.modeled_tip"), tr!("knurl.ui.cosmetic_tip")];
    let mut representation = usize::from(!draft.representation.is_modeled());
    host.show([Field::content("knurl_representation", Content::AvailableChoice {
        label: tr!("knurl.ui.representation"), selected: &mut representation, options: &representations, help: &help,
    }).target("dialog:knurl_representation")]);
    draft.representation = if representation == 0 { KnurlRepresentation::Modeled } else { KnurlRepresentation::Cosmetic };

    let mut presets = PRESETS.to_vec();
    presets.push(tr!("knurl.ui.custom"));
    let mut preset = draft.preset.filter(|&p| PRESETS.get(p).is_some_and(|&s| s == draft.pitch)).unwrap_or(PRESETS.len());
    let mut picked = false;
    host.show([
        Field::pick_choice("knurl_pitch_preset", "knurl.ui.pitch_preset", &mut preset, &presets, &mut picked).target("dialog:knurl_pitch_preset")
    ]);
    if picked {
        draft.preset = PRESETS.get(preset).map(|&pitch| {
            draft.pitch = pitch.into();
            preset
        });
    }
    let mut enter = host.show([
        Field::expr("knurl_pitch", "knurl.ui.pitch", &mut draft.pitch, "")
            .with_quantity(Quantity::Length)
            .target("dialog:knurl_pitch")
            .with_help(if planar || draft.pattern.uses_helix() { tr!("knurl.ui.normal_pitch_tip") } else { tr!("knurl.ui.pitch_tip") }),
        Field::expr("knurl_depth", "ui.depth", &mut draft.depth, "")
            .with_quantity(Quantity::Length)
            .target("dialog:knurl_depth")
            .with_help(if planar { tr!("knurl.ui.planar_depth_tip") } else { tr!("knurl.ui.depth_tip") }),
        Field::expr("knurl_angle", "knurl.ui.angle", &mut draft.angle, "")
            .with_quantity(Quantity::Angle)
            .target("dialog:knurl_angle")
            .with_help(tr!("knurl.ui.angle_tip")),
    ]);
    if draft.pattern.uses_helix() {
        enter |= host.show([
            Field::expr("knurl_helix_angle", if planar { "knurl.ui.diagonal_angle" } else { "knurl.ui.helix_angle" }, &mut draft.helix_angle, "")
                .with_quantity(Quantity::Angle)
                .target("dialog:knurl_helix_angle")
                .with_help(if planar { tr!("knurl.ui.diagonal_angle_tip") } else { tr!("knurl.ui.helix_angle_tip") }),
        ]);
    }
    if planar {
        enter |= host.show([
            Field::expr("knurl_planar_rotation", "knurl.ui.planar_rotation", &mut draft.planar_rotation, "")
                .with_quantity(Quantity::Angle)
                .target("dialog:knurl_planar_rotation")
                .with_help(tr!("knurl.ui.planar_rotation_tip"))
                .reveals(&[REFERENCE]),
        ]);
    } else {
        host.hide_picks(&[REFERENCE]);
    }
    if draft.preset.is_some_and(|p| PRESETS.get(p).is_some_and(|&s| s != draft.pitch)) {
        draft.preset = None;
    }
    if planar {
        host.show([
            Field::expr("knurl_planar_origin_x", "knurl.ui.planar_origin_x", &mut draft.planar_origin_x, "")
                .with_quantity(Quantity::Length).target("dialog:knurl_planar_origin_x"),
            Field::expr("knurl_planar_origin_y", "knurl.ui.planar_origin_y", &mut draft.planar_origin_y, "")
                .with_quantity(Quantity::Length).target("dialog:knurl_planar_origin_y"),
            Field::expr("knurl_planar_inset", "knurl.ui.planar_inset", &mut draft.offset, "")
                .with_quantity(Quantity::Length).target("dialog:knurl_planar_inset")
                .with_help(tr!("knurl.ui.planar_inset_tip")),
            Field::toggle("knurl_full_face", "knurl.ui.full_face", &mut draft.full_length).target("dialog:knurl_full_face"),
        ]);
        if !draft.full_length {
            if draft.length.is_empty() && !draft.length_initialized {
                draft.length = "20 mm".into();
            }
            draft.length_initialized = true;
            enter |= host.show([
                Field::expr("knurl_planar_width", "ui.width", &mut draft.planar_width, "").with_quantity(Quantity::Length).target("dialog:knurl_planar_width"),
                Field::expr("knurl_length", "ui.length", &mut draft.length, "").with_quantity(Quantity::Length).target("dialog:knurl_length"),
            ]);
        }
    } else {
        host.show([
            Field::content("knurl_extent", Content::Heading(tr!("knurl.ui.extent"))),
            Field::toggle("knurl_full_length", "knurl.ui.full_length", &mut draft.full_length)
                .with_help(tr!("knurl.ui.full_length_tip"))
                .target("dialog:knurl_full_length"),
        ]);
        if !draft.full_length {
            if let Ok(face) = &face
                && !draft.length_initialized
            {
                if draft.length.is_empty() {
                    draft.length = format!("{} mm", face.length);
                }
                draft.length_initialized = true;
            }
            enter |= host.show([
                Field::expr("knurl_offset", "ui.offset", &mut draft.offset, "")
                    .with_quantity(Quantity::Length)
                    .target("dialog:knurl_offset")
                    .with_help(tr!("knurl.ui.offset_tip")),
                Field::expr("knurl_length", "ui.length", &mut draft.length, "").with_quantity(Quantity::Length).target("dialog:knurl_length"),
            ]);
            draft.length_initialized |= !draft.length.is_empty();
        }
    }

    let measured = face.map(|face| draft.check(&app.session, &face, &draft.params(&app.session, &face, inputs)).0).unwrap_or_default();
    let count = measured.groove_count.map_or_else(String::new, |count| count.to_string());
    let pitch = measured.effective_pitch.map(shown).unwrap_or_default();
    let root = measured.root_diameter.map(shown).unwrap_or_default();
    host.show([
        Field::content("knurl_calculated", Content::Heading(tr!("knurl.ui.calculated"))),
        Field::value("knurl_count", "knurl.ui.count", &count).target("dialog:knurl_count"),
        Field::value("knurl_effective_pitch", "knurl.ui.effective_pitch", &pitch).target("dialog:knurl_effective_pitch"),
    ]);
    if !planar && draft.representation.is_modeled() {
        host.show([Field::value("knurl_root_diameter", "knurl.ui.root_diameter", &root).target("dialog:knurl_root_diameter")]);
    }
    enter
}

/// Edit Feature rolls the marker back before calling this. A saved persistent name must resolve
/// on its own input body. Legacy point-only picks also resolve on that body alone.
pub(crate) fn reopen(dialog: &mut Dialog, session: &Session, feature: &Feature) {
    let FeatureKind::Knurl { body, face, pattern, representation, helix_angle, planar_rotation, planar_reference, planar_origin_x, planar_origin_y, planar_width, pitch, depth, angle, offset, length } = &feature.kind else { return };
    let Kind::Knurl(draft) = &mut dialog.kind else { return };
    let shown_length = |expr: &solidcraft_engine::doc::Expr| shown_expr(expr, ValueKind::Length);
    draft.pattern = *pattern;
    draft.representation = *representation;
    draft.pitch = shown_length(pitch);
    draft.preset = PRESETS.iter().position(|&p| p == draft.pitch);
    draft.depth = shown_length(depth);
    draft.angle = shown_expr(angle, ValueKind::Angle);
    draft.helix_angle = helix_angle.as_ref().map_or_else(|| "30 deg".into(), |value| shown_expr(value, ValueKind::Angle));
    draft.planar_rotation = planar_rotation.as_ref().map_or_else(|| "0 deg".into(), |value| shown_expr(value, ValueKind::Angle));
    draft.planar_origin_x = planar_origin_x.as_ref().map_or_else(|| "0 mm".into(), shown_length);
    draft.planar_origin_y = planar_origin_y.as_ref().map_or_else(|| "0 mm".into(), shown_length);
    draft.planar_width = planar_width.as_ref().map_or_else(|| "20 mm".into(), shown_length);
    draft.offset = shown_length(offset);
    draft.full_length = length.is_none();
    if let Some(length) = length {
        draft.length = shown_length(length);
        draft.length_initialized = true;
    }
    draft.saved = Some(SavedExpressions {
        pitch: pitch.to_string(),
        depth: depth.to_string(),
        angle: angle.to_string(),
        helix_angle: helix_angle.as_ref().map(ToString::to_string),
        planar_rotation: planar_rotation.as_ref().map(ToString::to_string),
        planar_origin_x: planar_origin_x.as_ref().map(ToString::to_string),
        planar_origin_y: planar_origin_y.as_ref().map(ToString::to_string),
        planar_width: planar_width.as_ref().map(ToString::to_string),
        offset: offset.to_string(),
        length: length.as_ref().map(ToString::to_string),
    });

    let state = session.model.state();
    let placed = session.placed_document();
    let restored = state.body(body).and_then(|owner| {
        let component = placed.model_body_component(owner);
        let path = session.active_occurrence_path.as_deref().filter(|_| session.active_component == component);
        let first_path = path.is_none().then(|| placed.first_path(component));
        let path = path.or(first_path.as_deref())?;
        let frame = placed.body_frame_at(owner, path).ok()?;
        let body = placed.world_body_name(&state, &owner.name, component, path);
        let (index, point) = match feature.face_names.first().filter(|n| !n.is_empty()) {
            Some(name) => solidcraft_engine::doc::naming::face_on_body(owner, name, face.0)?,
            None => (owner.body.face_at_point(face.0).ok().flatten()?, face.0),
        };
        let reference = planar_reference.as_ref().and_then(|name| {
            let index = solidcraft_engine::doc::planar_knurl_edge(&solidcraft_engine::doc::naming::edge_names(owner), name)?;
            let point = solidcraft_engine::kernel::edge_middle(&owner.body, index).ok().flatten()?;
            Some(Sel::Edge { body: body.clone(), index, point: solidcraft_engine::doc::apply_point(&frame, point) })
        });
        Some((Sel::Face { body, index, point: solidcraft_engine::doc::apply_point(&frame, point) }, reference))
    });
    if let Some((face, reference)) = restored {
        if let Some(input) = dialog.inputs.first_mut() {
            input.items = vec![face];
        }
        if let Some(input) = dialog.inputs.get_mut(1) {
            input.items = reference.into_iter().collect();
        }
    }
}
