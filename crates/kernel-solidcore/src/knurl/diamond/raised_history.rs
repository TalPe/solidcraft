// SPDX-License-Identifier: Apache-2.0
//! Checked stock and generated face ancestry for the sewn Raised tile route.

use crate::{
    Body,
    history::{Change, FaceOrigin, FaceProv, History},
};
use cad_geom::{plane_geom::PlaneGeom, vec_geom::Vec3Geom};
use solidcore_record::{Plane, Vec3, brep::Surface};
use std::collections::BTreeSet;

use super::{
    diamond_names::{Polarity, profile},
    recessed_history::{Source as Stock, checked_faces, same_circle},
    tile_pipeline::{PeriodicBand, Source},
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

pub struct Boundary {
    pub frame: Plane,
    pub extents: [f64; 2],
    pub collars: [f64; 2],
    pub starts: u32,
    pub radius: f64,
    pub tolerance: f64,
}

pub fn checked(original: &Body, target: &PeriodicBand, stock: Stock, boundary: Boundary, mut cancelled: impl FnMut() -> bool) -> Result<History> {
    let Boundary { frame, extents, collars, starts, radius, tolerance } = boundary;
    let body = &target.body;
    let axis = frame.normal();
    if target.sources.len() != body.face_count() {
        return Err("missing Raised Diamond ancestry".into());
    }
    let stock_stations = [extents[0] - collars[0], extents[1] + collars[1]];
    let inherited = |face, change| FaceProv { origins: vec![FaceOrigin::Face { operand: 0, face }], change };
    let mut faces = Vec::with_capacity(body.face_count());
    let mut distinct = BTreeSet::new();
    let mut cap_counts = [0; 2];
    for (index, sources) in target.sources.iter().enumerate() {
        if index % 256 == 0 && cancelled() {
            return Err("periodic knurl cancelled".into());
        }
        let face = &body.record().faces[index];
        let planar = body.planar_face(index).filter(|plane| plane.normal().cross(axis).len() * radius <= tolerance);
        let cap = planar.as_ref().and_then(|plane| stock_stations.iter().position(|&end| (frame.height(plane.origin) - end).abs() <= tolerance));
        if let Some(end) = cap {
            if collars[end] > 0.0 && !sources.iter().any(|source| matches!(source, Source::Collar { upper } if usize::from(*upper) == end)) {
                return Err("an intact Raised Diamond cap lost its collar ancestry".into());
            }
            cap_counts[end] += 1;
            let change = if collars[end] > 0.0 { Change::Kept } else { Change::Split };
            faces.push(inherited(stock.caps[end], change));
            continue;
        }
        if let Surface::Cylinder { frame: cylinder, radius: r } = &face.surface {
            let center = Vec3::from(cylinder.origin) - frame.origin;
            let carrier = Vec3::from(cylinder.x_axis).cross(Vec3::from(cylinder.y_axis));
            if (*r - radius).abs() <= tolerance && axis.cross(center).len() <= tolerance && axis.cross(carrier).len() * radius <= tolerance {
                faces.push(inherited(stock.wall, Change::Split));
                continue;
            }
        }
        let terminating = planar.is_some_and(|plane| extents.iter().any(|&end| (frame.height(plane.origin) - end).abs() <= tolerance));
        let mut roles = BTreeSet::new();
        for source in sources {
            let Source::Tile(slot) = source else {
                continue;
            };
            let value = if terminating { Some(16) } else { slot.flank };
            if let Some(value) = value {
                roles.insert(
                    profile(Polarity::Raised, starts, slot.row, slot.sector, value).ok_or("a Raised Diamond role exceeds the native namespace")?,
                );
            }
        }
        let mut roles = roles.into_iter();
        let Some(segment) = roles.next() else {
            return Err(format!("Raised Diamond face {index} lost the groove or termination support").into());
        };
        if roles.next().is_some() || !distinct.insert(segment) {
            return Err(format!("ambiguous generated Raised Diamond face {index}").into());
        }
        faces.push(FaceProv { origins: vec![FaceOrigin::Profile { segment: segment as usize }], change: Change::Generated });
    }
    if cap_counts.into_iter().zip(collars).any(|(count, collar)| count == 0 || (collar > 0.0 && count != 1)) {
        return Err("an unaffected stock cap was split or lost".into());
    }
    let mut rims = [None; 2];
    for end in 0..2 {
        if collars[end] <= 0.0 {
            continue;
        }
        let mut found = (0..body.edge_count()).filter(|&edge| same_circle(original, stock.rims[end], body, edge, tolerance));
        let edge = found.next().ok_or("an unchanged stock rim was lost")?;
        if found.next().is_some() {
            return Err("an unchanged stock rim was split".into());
        }
        rims[end] = Some(edge);
    }
    checked_faces(original, body, faces, stock.rims, rims, tolerance, &mut cancelled)
}
