// SPDX-License-Identifier: Apache-2.0
//! Map a qualified direct Recessed result back to one original stock operand.

use cad_geom::vec_geom::Vec3Geom;
use kernel::{
    Body, EdgeCurveKind,
    history::{BodyHistory, Change, EdgeOrigin, EdgeProv, FaceOrigin, FaceProv, History},
};

use crate as kernel;
use std::collections::BTreeSet;

use super::{
    diamond_names::{Polarity, profile},
    recessed_assembly::{DirectBand, FaceRole},
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

pub struct Source {
    pub wall: usize,
    pub caps: [usize; 2],
    pub rims: [usize; 2],
}

pub(super) fn same_circle(old: &Body, source: usize, new: &Body, edge: usize, tolerance: f64) -> bool {
    let carrier = |body: &Body, index| {
        let EdgeCurveKind::Circle { center, axis, radius, span } = body.edge_curve_kind(index) else {
            return None;
        };
        ((span.abs() - std::f64::consts::TAU).abs() * radius <= tolerance).then_some((center, axis.vec(), radius))
    };
    let (Some((p, u, a)), Some((q, v, b))) = (carrier(old, source), carrier(new, edge)) else {
        return false;
    };
    (a - b).abs() <= tolerance && p.dist(q) <= tolerance && u.cross(v).len() * a <= tolerance
}

pub fn checked(
    original: &Body,
    target: &DirectBand,
    source: Source,
    starts: u32,
    tolerance: f64,
    mut cancelled: impl FnMut() -> bool,
) -> Result<History> {
    let body = &target.body;
    if target.faces.len() != body.face_count() {
        return Err("the direct Diamond result lost canonical face ownership".into());
    }
    let inherited = |face, change| FaceProv { origins: vec![FaceOrigin::Face { operand: 0, face }], change };
    let mut distinct = BTreeSet::new();
    let mut faces = Vec::with_capacity(target.faces.len());
    for &role in &target.faces {
        let role = match role {
            FaceRole::StockWall => inherited(source.wall, Change::Split),
            FaceRole::StockCap { upper, kept } => inherited(source.caps[usize::from(upper)], if kept { Change::Kept } else { Change::Modified }),
            FaceRole::Profile { row, sector, role } => {
                let id = profile(Polarity::Recessed, starts, row, sector, role).ok_or("native Diamond role out of range")?;
                if !distinct.insert(id) {
                    return Err("ambiguous generated Recessed Diamond face".into());
                }
                FaceProv { origins: vec![FaceOrigin::Profile { segment: id as usize }], change: Change::Generated }
            }
        };
        faces.push(role);
    }
    checked_faces(original, body, faces, source.rims, target.intact_rims, tolerance, &mut cancelled)
}

pub(super) fn checked_faces(
    original: &Body,
    body: &Body,
    faces: Vec<FaceProv>,
    rims: [usize; 2],
    intact: [Option<usize>; 2],
    tolerance: f64,
    cancelled: &mut impl FnMut() -> bool,
) -> Result<History> {
    let matched = intact.into_iter().zip(rims).filter_map(|(result, source)| result.map(|edge| (edge, source))).collect::<Vec<_>>();
    for &(edge, ancestor) in &matched {
        if !same_circle(original, ancestor, body, edge, tolerance) {
            return Err("a preserved Diamond cap rim changed its complete exact carrier".into());
        }
    }
    let mut edges = Vec::with_capacity(body.edge_count());
    for (i, edge) in body.record().edges.iter().enumerate() {
        if i % 256 == 0 && cancelled() {
            return Err("periodic knurl cancelled".into());
        }
        let mut adjacent = edge.uses.iter().map(|trim| trim.face as usize).collect::<Vec<_>>();
        adjacent.sort_unstable();
        adjacent.dedup();
        let mut origins = Vec::new();
        if let Some(&(_, ancestor)) = matched.iter().find(|&&(edge, _)| edge == i) {
            origins.push(EdgeOrigin::Edge { operand: 0, edge: ancestor });
        } else if let [a, b] = adjacent.as_slice() {
            let origin = |index: usize| faces.get(index).and_then(|face| face.origins.first()).copied();
            let (Some(a), Some(b)) = (origin(*a), origin(*b)) else {
                return Err("a Diamond edge lost incident face ancestry".into());
            };
            if a != b {
                origins.push(EdgeOrigin::meet(a, b));
            }
        }
        edges.push(EdgeProv { faces: adjacent, origins });
    }
    let history = History { operands: 1, faces, edges };
    history.check(body, &[original])?;
    Ok(history)
}
