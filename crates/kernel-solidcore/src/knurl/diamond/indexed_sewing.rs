// SPDX-License-Identifier: Apache-2.0
//! Sewing for qualified closed-stock Diamond sector skins. Each generated
//! face keeps its original sector, row and local source through canonicalization.
use crate as kernel;
use cad_geom::vec_geom::Vec3Geom;
use solidcore_ops::{
    curve::closest_point_over,
    eval_curve::ExactCurve,
    pcurve::{EdgeUse, pcurves_within},
};
use solidcore_record::{
    Vec3,
    brep::{Brep, Curve, Curve2, Edge, Face, Loop, OrientedFace, Region, Shell, VERSION},
};
use std::collections::{HashMap, HashSet};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

#[derive(Clone, Copy, Debug)]
pub struct FaceSlot {
    pub sector: u32,
    pub row: u32,
    pub flank: Option<u32>,
}

pub struct Sewn {
    pub body: kernel::Body,
    pub face_slots: Vec<FaceSlot>,
}

struct OpenEdge {
    index: u32,
    face: u32,
    samples: [Vec3; 3],
}

#[derive(Clone, Copy)]
enum ChangeTrim {
    Keep,
    Affine { old: [f64; 2], new: [f64; 2], reverse: bool },
    Project,
}

fn support(edge: &Edge) -> &Curve {
    edge.nurbs.as_ref().unwrap_or(&edge.curve)
}

fn back_trace(a: &Edge, b: &Edge, gap: f64) -> Result<f64> {
    let curve = ExactCurve::read(support(a)).map_err(|error| format!("could not evaluate original seam: {error:?}"))?;
    let [lo, hi] = a.interval;
    let mut worst = 0.0_f64;
    for step in 0..=12 {
        let t = lo + (hi - lo) * f64::from(step) / 12.;
        let p = curve.point(t).ok_or("could not read an original seam point")?;
        let matched = closest_point_over(support(b), b.interval, [p.x, p.y, p.z], gap * 0.125)?.ok_or("could not project onto neighboring seam")?;
        worst = worst.max(Vec3::from(matched.point).dist(p));
    }
    Ok(worst)
}

fn reproject(face: &mut Face, record: &Brep, changed: &HashMap<u32, bool>, gap: f64) -> Result<()> {
    let mut loops = Vec::new();
    for boundary in &face.loops {
        let Loop::Edges { edges } = boundary else {
            return Err("cannot reproject a degenerate seam loop".into());
        };
        let uses = edges
            .iter()
            .map(|oriented| {
                let edge = record.edges.get(oriented.edge as usize).ok_or("missing retained seam edge")?;
                Ok(EdgeUse {
                    edge: oriented.edge,
                    curve: support(edge),
                    interval: edge.interval,
                    forward: oriented.forward,
                    tolerance: gap.min(edge.tolerance),
                    given: (!changed.contains_key(&oriented.edge)).then_some(&oriented.pcurve),
                })
            })
            .collect::<Result<Vec<_>>>()?;
        loops.push(uses);
    }
    let surface = face.nurbs.as_ref().unwrap_or(&face.surface);
    let trims = match pcurves_within(surface, &loops, gap, Some(face.domain)) {
        Ok(trims) => trims,
        Err(_) => face
            .loops
            .iter()
            .map(|boundary| {
                let Loop::Edges { edges } = boundary else {
                    return Err("cannot reproject a vertex loop".into());
                };
                edges
                    .iter()
                    .map(|oriented| {
                        let Some(&reverse) = changed.get(&oriented.edge) else {
                            return Ok(oriented.pcurve.clone());
                        };
                        let edge = record.edges.get(oriented.edge as usize).ok_or("missing common seam")?;
                        let curve = ExactCurve::read(support(edge)).map_err(|e| format!("unsupported shared seam curve: {e:?}"))?;
                        let end = |points: &[[f64; 2]]| (if reverse { points.last() } else { points.first() }).copied();
                        let seed = match &oriented.pcurve {
                            Curve2::Spline { points, .. } => end(points),
                            Curve2::RationalSpline { homogeneous, .. } => (if reverse { homogeneous.last() } else { homogeneous.first() })
                                .filter(|p| p[2] > 0.)
                                .map(|p| [p[0] / p[2], p[1] / p[2]]),
                        };
                        let mut best = f64::INFINITY;
                        for spans in [8, 16, 32, 64, 128] {
                            let (fit, _, error) =
                                solidcore_ops::knurl::diamond::trim_seeded(&curve, edge.interval, face, spans, gap * 0.0125, seed, None)?;
                            best = best.min(error);
                            if error <= gap {
                                return Ok(fit);
                            }
                        }
                        Err(format!("shared edge {} pcurve gap {best:.12} mm exceeds {gap:.12} mm", oriented.edge).into())
                    })
                    .collect::<Result<Vec<_>>>()
            })
            .collect::<Result<Vec<_>>>()?,
    };
    if trims.len() != face.loops.len() {
        return Err("the projected seam changed the number of loops".into());
    }
    for (boundary, trims) in face.loops.iter_mut().zip(trims) {
        let Loop::Edges { edges } = boundary else {
            return Err("missing reconstructed seam loop".into());
        };
        if edges.len() != trims.len() {
            return Err("reprojection changed the number of edge uses".into());
        }
        for (oriented, trim) in edges.iter_mut().zip(trims) {
            oriented.pcurve = trim;
        }
    }
    Ok(())
}

pub struct Glue {
    record: Brep,
    oriented: Vec<OrientedFace>,
    face_slots: Vec<FaceSlot>,
    vertices: HashMap<[i64; 3], Vec<u32>>,
    pending: HashMap<[u32; 2], OpenEdge>,
    resolved: HashSet<[u32; 2]>,
    revised: HashMap<u32, HashMap<u32, bool>>,
    gap: f64,
}

impl Glue {
    pub fn new(tolerance: f64, gap: f64) -> Self {
        Self {
            record: Brep {
                version: VERSION,
                tolerance,
                regions: vec![Region { shells: vec![0], void: false }; 2],
                shells: Vec::new(),
                faces: Vec::new(),
                edges: Vec::new(),
                vertices: Vec::new(),
            },
            oriented: Vec::new(),
            face_slots: Vec::new(),
            vertices: HashMap::new(),
            pending: HashMap::new(),
            resolved: HashSet::new(),
            revised: HashMap::new(),
            gap,
        }
    }

    pub fn add(&mut self, piece: &kernel::Body, sector: u32, row: u32, flanks: &[Option<u32>]) -> Result<()> {
        let source = piece.record();
        if source.faces.len() != flanks.len() {
            return Err("rigid placement lost the seed's source face map".into());
        }
        let at = u32::try_from(self.record.faces.len())?;
        let open_vertices: HashSet<_> = source.edges.iter().filter(|edge| edge.uses.len() == 1).flat_map(|edge| edge.vertices).collect();
        let mut vertices = Vec::with_capacity(source.vertices.len());
        for (i, vertex) in source.vertices.iter().enumerate() {
            let next = u32::try_from(self.record.vertices.len())?;
            if !open_vertices.contains(&(i as u32)) {
                self.record.vertices.push(vertex.clone());
                vertices.push(next);
                continue;
            }
            let point = Vec3::from(vertex.point);
            let key = vertex.point.map(|v| (v / self.gap).floor() as i64);
            let mut candidate = None;
            for a in -1..=1 {
                for b in -1..=1 {
                    for c in -1..=1 {
                        for &other in self.vertices.get(&[key[0] + a, key[1] + b, key[2] + c]).into_iter().flatten() {
                            if (Vec3::from(self.record.vertices[other as usize].point) - point).len() <= self.gap {
                                if candidate.replace(other).is_some() {
                                    return Err("ambiguous vertex on a periodic boundary".into());
                                }
                            }
                        }
                    }
                }
            }
            if let Some(mapped) = candidate {
                vertices.push(mapped);
            } else {
                self.record.vertices.push(vertex.clone());
                self.vertices.entry(key).or_default().push(next);
                vertices.push(next);
            }
        }
        let mut edges = Vec::with_capacity(source.edges.len());
        for (i, edge) in source.edges.iter().enumerate() {
            let mut placed = edge.clone();
            placed.vertices = placed.vertices.map(|vertex| vertices[vertex as usize]);
            placed.uses.clear();
            let next = u32::try_from(self.record.edges.len())?;
            if edge.uses.len() != 1 {
                self.record.edges.push(placed);
                edges.push((next, false, ChangeTrim::Keep));
                continue;
            }
            let mut key = placed.vertices;
            key.sort_unstable();
            if key[0] == key[1] || self.resolved.contains(&key) {
                return Err("closed or multiply matching periodic boundary edge".into());
            }
            let mut witness = [Vec3::ZERO; 3];
            let curve = piece.edge_curve(i).ok_or("boundary edge is not evaluable")?;
            let [lo, hi] = curve.interval();
            for (j, fraction) in [0.25, 0.5, 0.75].into_iter().enumerate() {
                witness[j] = curve.point(lo + fraction * (hi - lo)).ok_or("boundary curve evaluator refused a sample")?;
            }
            if let Some(open) = self.pending.remove(&key) {
                let other = &self.record.edges[open.index as usize];
                let reversed = other.vertices != placed.vertices;
                if reversed {
                    witness.reverse();
                }
                let affine_gap = witness.into_iter().zip(open.samples).map(|(current, boundary)| (current - boundary).len()).fold(0.0_f64, f64::max);
                let trim = if affine_gap <= self.gap {
                    ChangeTrim::Affine { old: edge.interval, new: other.interval, reverse: reversed }
                } else {
                    let located = back_trace(&placed, other, self.gap)?.max(back_trace(other, &placed, self.gap)?);
                    if located > self.gap {
                        return Err(format!(
                            "shared seam curves disagree by {located:.12} mm after exact projection (affine match {affine_gap:.12} mm)"
                        )
                        .into());
                    }
                    let use_ = edge.uses.first().ok_or("missing adjacent tile face")?;
                    let first = self.record.faces.get(open.face as usize).ok_or("missing original seam face")?;
                    let second = source.faces.get(use_.face as usize).ok_or("missing adjacent seam face")?;
                    let endpoints = other.vertices.map(|vertex| Vec3::from(self.record.vertices[vertex as usize].point));
                    if let Some(shared) = super::seam_geometry::radial_trace(&first.surface, &second.surface, endpoints, self.gap) {
                        let retained = self.record.edges.get_mut(open.index as usize).ok_or("missing retained seam curve")?;
                        retained.curve = shared;
                        retained.nurbs = None;
                        retained.interval = [0., 1.];
                        self.revised.entry(open.face).or_default().insert(open.index, false);
                    }
                    ChangeTrim::Project
                };
                self.resolved.insert(key);
                edges.push((open.index, reversed, trim));
            } else {
                let use_ = edge.uses.first().ok_or("missing pending seam use")?;
                self.pending.insert(key, OpenEdge { index: next, face: at + use_.face, samples: witness });
                self.record.edges.push(placed);
                edges.push((next, false, ChangeTrim::Keep));
            }
        }
        for shell in &source.shells {
            let Shell::Faces { faces, wires } = shell else {
                return Err("open skin did not consist of faces".into());
            };
            if !wires.is_empty() {
                return Err("unexpected wire on tile".into());
            }
            self.oriented.extend(faces.iter().map(|f| OrientedFace { face: at + f.face, forward: f.forward }));
        }
        for (local, face) in source.faces.iter().enumerate() {
            let mut face = face.clone();
            let mut changed = HashMap::new();
            for face_loop in &mut face.loops {
                match face_loop {
                    Loop::Vertex { vertex } => *vertex = vertices[*vertex as usize],
                    Loop::Edges { edges: uses } => {
                        for oriented in uses {
                            let (edge, reverse, trim) = edges[oriented.edge as usize];
                            oriented.edge = edge;
                            if reverse {
                                oriented.forward = !oriented.forward;
                            }
                            match trim {
                                ChangeTrim::Keep => {}
                                ChangeTrim::Affine { old, new, reverse } => reparam(&mut oriented.pcurve, old, new, reverse)?,
                                ChangeTrim::Project => {
                                    changed.insert(edge, reverse);
                                }
                            }
                        }
                    }
                }
            }
            if !changed.is_empty() {
                reproject(&mut face, &self.record, &changed, self.gap)?;
            }
            self.record.faces.push(face);
            self.face_slots.push(FaceSlot { sector, row, flank: flanks[local] });
        }
        Ok(())
    }

    pub fn finish(mut self) -> Result<Sewn> {
        if !self.pending.is_empty() {
            return Err(format!("{} edges remain open at the periodic seams", self.pending.len()).into());
        }
        for (index, trims) in self.revised {
            let mut face = self.record.faces.get(index as usize).ok_or("lost an original retained seam face")?.clone();
            reproject(&mut face, &self.record, &trims, self.gap)?;
            self.record.faces[index as usize] = face;
        }
        self.record.shells.push(Shell::Faces { faces: self.oriented, wires: Vec::new() });
        let canonical = self.record.canonical()?;
        let slots = canonical
            .faces
            .iter()
            .map(|&face| self.face_slots.get(face as usize).copied().ok_or("the sewn face lost its source role"))
            .collect::<std::result::Result<Vec<_>, _>>()?;
        canonical.brep.validate_built()?;
        Ok(Sewn { body: kernel::Body::from_record(canonical.brep)?, face_slots: slots })
    }
}

fn reparam(curve: &mut Curve2, [a, b]: [f64; 2], [c, d]: [f64; 2], reverse: bool) -> Result<()> {
    if ![a, b, c, d].into_iter().all(f64::is_finite) || b <= a || d <= c {
        return Err("cannot sew edges with degenerate parameter intervals".into());
    }
    let knots = match curve {
        Curve2::Spline { knots, points } => {
            if reverse {
                points.reverse();
            }
            knots
        }
        Curve2::RationalSpline { knots, homogeneous } => {
            if reverse {
                homogeneous.reverse();
            }
            knots
        }
    };
    if reverse {
        knots.reverse();
    }
    for knot in knots {
        let f = if reverse { (b - *knot) / (b - a) } else { (*knot - a) / (b - a) };
        *knot = c + f * (d - c);
    }
    Ok(())
}
