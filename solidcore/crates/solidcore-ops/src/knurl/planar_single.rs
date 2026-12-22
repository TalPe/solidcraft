// SPDX-License-Identifier: Apache-2.0

//! Exact one-family planar strips sharing all cap and wall boundary vertices.

use std::collections::BTreeMap;

use cad_geom::{
    knurl::planar::Plan,
    vec_geom::{Vec2Geom, Vec3Geom},
};
use solidcore_record::{
    Region2, Seg2, Vec2, Vec3,
    brep::{
        Brep, Curve, Curve2, Edge, Face, Loop, OrientedEdge, OrientedFace, Region, Shell, Surface,
        VERSION, Vertex,
    },
};

use crate::{Error, Result};

/// Highest qualified count on the rectangular direct construction.
pub const MAX_GROOVES: u32 = 500;

/// Qualified cross-section count for contained direct pockets.
pub const MAX_POCKETS: u64 = 5_000;

/// Topology ownership before canonicalization.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FaceRole {
    /// Original underside of the slab.
    Bottom,
    /// Original sidewall indexed by its rectangle boundary segment.
    Wall(usize),
    /// Remaining uncut land on the target cap.
    Land,
    /// One side of an axial V-profile strip.
    Flank {
        /// Signed groove index in the planar lattice.
        groove: i64,
        /// Whether this flank is on the positive normal side of the root.
        high: bool,
    },
    /// One side of the contained intersection of two groove families.
    Pocket {
        /// Signed groove index in each family.
        indices: [i64; 2],
        /// Canonical side of the pocket aperture.
        flank: u32,
    },
    /// An exposed flank of the crossed lattice, counted in both groove families.
    Crossing {
        /// Signed indices of the intersecting lattice cell.
        indices: [i64; 2],
        /// The groove family owning the flank.
        family: u8,
        /// Whether the flank rises along the owning family's normal.
        rising: bool,
    },
}

/// Exact local B-rep with one role per face.
pub struct Made {
    /// The locally assembled open-index B-rep record.
    pub record: Brep,
    /// Source role for each face in the record before canonicalization.
    pub roles: Vec<FaceRole>,
}

fn refused(context: &'static str) -> Error {
    Error::Unsupported(context)
}

fn index(value: usize) -> Result<u32> {
    u32::try_from(value).map_err(|_| refused("rectangle topology is too large"))
}

struct Builder {
    record: Brep,
    edges: BTreeMap<[u32; 2], u32>,
    roles: Vec<FaceRole>,
}

fn point(v: Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

impl Builder {
    fn new(tolerance: f64) -> Self {
        Self {
            record: Brep {
                version: VERSION,
                tolerance,
                regions: vec![
                    Region {
                        shells: vec![0],
                        void: false
                    };
                    2
                ],
                shells: Vec::new(),
                faces: Vec::new(),
                edges: Vec::new(),
                vertices: Vec::new(),
            },
            edges: BTreeMap::new(),
            roles: Vec::new(),
        }
    }

    fn vertex(&mut self, p: Vec3) -> Result<u32> {
        let id = index(self.record.vertices.len())?;
        self.record.vertices.push(Vertex {
            point: point(p),
            tolerance: self.record.tolerance,
        });
        Ok(id)
    }

    fn at(&self, id: u32) -> Result<Vec3> {
        let [x, y, z] = self
            .record
            .vertices
            .get(id as usize)
            .ok_or_else(|| refused("missing rectangle strip vertex"))?
            .point;
        Ok(Vec3::new(x, y, z))
    }

    fn edge(&mut self, a: u32, b: u32) -> Result<(u32, bool, [Vec3; 2])> {
        let key = if a < b { [a, b] } else { [b, a] };
        let [start, end] = [self.at(key[0])?, self.at(key[1])?];
        let id = if let Some(held) = self.edges.get(&key) {
            *held
        } else {
            let id = index(self.record.edges.len())?;
            self.edges.insert(key, id);
            self.record.edges.push(Edge {
                curve: Curve::Line {
                    start: point(start),
                    end: point(end),
                },
                nurbs: None,
                vertices: key,
                interval: [0., 1.],
                uses: Vec::new(),
                tolerance: self.record.tolerance,
            });
            id
        };
        Ok((id, a < b, [start, end]))
    }

    fn face(&mut self, vertices: &[u32], role: FaceRole) -> Result<()> {
        self.face_with_holes(vertices, &[], role)
    }

    fn face_with_holes(
        &mut self,
        vertices: &[u32],
        holes: &[Vec<u32>],
        role: FaceRole,
    ) -> Result<()> {
        let mut corners = vertices.iter().map(|&id| self.at(id));
        let a = corners
            .next()
            .ok_or_else(|| refused("missing rectangle strip vertex"))??;
        let b = corners
            .next()
            .ok_or_else(|| refused("missing rectangle strip vertex"))??;
        let u = (b - a)
            .normalized()
            .ok_or_else(|| refused("degenerate rectangle strip edge"))?;
        let n = corners
            .find_map(|point| point.ok().and_then(|p| u.cross(p - a).normalized()))
            .ok_or_else(|| refused("degenerate rectangle strip face"))?;
        // A concave boundary may start at a reflex corner. Derive the cap's
        // normal sign from the stock orientation, independently of that corner.
        let n = match role {
            FaceRole::Bottom if n.z > 0. => -n,
            FaceRole::Land | FaceRole::Flank { .. } | FaceRole::Pocket { .. } | FaceRole::Crossing { .. } if n.z < 0. => -n,
            _ => n,
        };
        let v = n.cross(u);
        let uv = |p: Vec3| [(p - a).dot(u), (p - a).dot(v)];
        let mut domain = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
        let mut loops = Vec::with_capacity(1 + holes.len());
        for cycle in std::iter::once(vertices).chain(holes.iter().map(Vec::as_slice)) {
            let mut edges = Vec::with_capacity(cycle.len());
            for (&start, &end) in cycle.iter().zip(cycle.iter().cycle().skip(1)) {
                let (edge, forward, points) = self.edge(start, end)?;
                let points = points.map(uv);
                for point in points {
                    for (axis, coordinate) in domain.iter_mut().zip(point) {
                        axis[0] = axis[0].min(coordinate);
                        axis[1] = axis[1].max(coordinate);
                    }
                }
                edges.push(OrientedEdge {
                    edge,
                    forward,
                    pcurve: Curve2::Spline {
                        knots: vec![0., 0., 1., 1.],
                        points: points.to_vec(),
                    },
                });
            }
            loops.push(Loop::Edges { edges });
        }
        self.record.faces.push(Face {
            surface: Surface::Plane {
                origin: point(a),
                u_axis: point(u),
                v_axis: point(v),
            },
            nurbs: None,
            domain,
            loops,
        });
        self.roles.push(role);
        Ok(())
    }

    fn complete(mut self) -> Result<Made> {
        self.record.shells.push(Shell::Faces {
            faces: (0..index(self.record.faces.len())?)
                .map(|face| OrientedFace {
                    face,
                    forward: true,
                })
                .collect(),
            wires: Vec::new(),
        });
        Ok(Made {
            record: self.record,
            roles: self.roles,
        })
    }
}

/// A four-sided prismatic section already accepted by the exact stock check.
pub fn rectangle(regions: &[Region2], tolerance: f64) -> Option<[Vec2; 4]> {
    let [region] = regions else { return None };
    if !region.holes.is_empty() {
        return None;
    }
    let [
        Seg2::Line { a, b },
        Seg2::Line { a: p, b: c },
        Seg2::Line { a: q, b: d },
        Seg2::Line { a: r, b: s },
    ] = region.outer.segs.as_slice()
    else {
        return None;
    };
    if [(*b - *p), (*c - *q), (*d - *r), (*s - *a)]
        .into_iter()
        .any(|gap| gap.length() > tolerance)
    {
        return None;
    }
    let (x, y) = (*b - *a, *c - *b);
    let lx = x.length();
    let ly = y.length();
    if lx <= tolerance
        || ly <= tolerance
        || x.dot(y).abs() > tolerance * lx.min(ly)
        || (*d - *a - y).length() > tolerance
        || x.x * y.y - x.y * y.x <= 0.
    {
        return None;
    }
    Some([*a, *b, *c, *d])
}

struct Node {
    id: u32,
    q: f64,
}

/// Build the frustum-free prismatic body below a single, exactly evaluated planar groove family.
pub fn build(
    outline: [Vec2; 4],
    plan: Plan,
    bottom: f64,
    tolerance: f64,
    mut cancelled: impl FnMut() -> bool,
) -> Result<Made> {
    let [Some(normal), None] = plan.normals() else {
        return Err(refused(
            "the direct planar strip requires one groove family",
        ));
    };
    let coordinates = outline.map(|p| p.dot(normal));
    let (min, max) = coordinates
        .into_iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(min, max), q| {
            (min.min(q), max.max(q))
        });
    let Some([first, last]) = plan
        .indices([min, max], MAX_GROOVES)
        .map_err(|_| refused("the direct planar groove count exceeds the qualified range"))?
    else {
        return Err(refused("no planar groove intersects the cap"));
    };
    let mut levels = vec![min, max];
    let pitch = plan.pitch();
    let mouth = plan.half_mouth();
    for groove in first..=last {
        let center = groove as f64 * pitch;
        levels.extend(
            [center - mouth, center, center + mouth]
                .into_iter()
                .filter(|&q| min + tolerance < q && q < max - tolerance),
        );
    }
    levels.sort_by(f64::total_cmp);
    if levels
        .windows(2)
        .any(|levels| levels[1] - levels[0] <= tolerance)
    {
        return Err(refused("planar groove stations are too close to resolve"));
    }
    let mut builder = Builder::new(tolerance);
    for point in outline {
        builder.vertex(Vec3::new(point.x, point.y, bottom))?;
    }
    builder.face(&[3, 2, 1, 0], FaceRole::Bottom)?;
    let mut boundary: [Vec<Node>; 4] = std::array::from_fn(|_| Vec::new());
    let mut top = |p: Vec2| -> Result<u32> {
        let depth = plan
            .removal_at(p)
            .map_err(|_| refused("cannot evaluate a direct planar groove vertex"))?;
        builder.vertex(Vec3::new(p.x, p.y, -depth))
    };
    for (edge, point) in outline.into_iter().enumerate() {
        boundary[edge].push(Node {
            id: top(point)?,
            q: coordinates[edge],
        });
    }
    for (edge, nodes) in boundary.iter_mut().enumerate() {
        let next = (edge + 1) % 4;
        let [a, b] = [outline[edge], outline[next]];
        let [qa, qb] = [coordinates[edge], coordinates[next]];
        let (start, end) = (
            levels.partition_point(|&q| q <= qa.min(qb) + tolerance),
            levels.partition_point(|&q| q < qa.max(qb) - tolerance),
        );
        if let Some(section) = levels.get(start..end) {
            let mut add = |&q: &f64| -> Result<()> {
                let p = a + (b - a) * ((q - qa) / (qb - qa));
                nodes.push(Node { id: top(p)?, q });
                Ok(())
            };
            if qa < qb {
                section.iter().try_for_each(&mut add)?;
            } else {
                section.iter().rev().try_for_each(&mut add)?;
            }
        }
    }
    for (edge, nodes) in boundary.iter().enumerate() {
        let next = (edge + 1) % 4;
        let end = boundary[next]
            .first()
            .ok_or_else(|| refused("missing corner of a direct planar wall"))?
            .id;
        let mut vertices = vec![index(edge)?, index(next)?, end];
        vertices.extend(nodes.iter().rev().map(|node| node.id));
        builder.face(&vertices, FaceRole::Wall(edge))?;
    }
    for strip in levels.windows(2) {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let [lo, hi] = [strip[0], strip[1]];
        let vertices = boundary
            .iter()
            .flatten()
            .filter(|node| node.q >= lo - tolerance && node.q <= hi + tolerance)
            .map(|node| node.id)
            .collect::<Vec<_>>();
        let mid = (lo + hi) / 2.;
        let groove = (mid / pitch).round() as i64;
        let offset = mid - groove as f64 * pitch;
        let role = if offset.abs() < mouth {
            FaceRole::Flank {
                groove,
                high: offset > 0.,
            }
        } else {
            FaceRole::Land
        };
        builder.face(&vertices, role)?;
    }
    builder.complete()
}

/// Exact aperture and apex of one isolated recessed crossing.
pub struct Pocket {
    indices: [i64; 2],
    mouth: [Vec2; 4],
    tip: Vec3,
}

fn extent(points: [Vec2; 4], along: Vec2) -> [f64; 2] {
    points
        .map(|p| p.dot(along))
        .into_iter()
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[low, high], q| {
            [low.min(q), high.max(q)]
        })
}

/// Certify a bounded set of disjoint pockets strictly inside one rectangular cap.
/// A mouth that meets a stock edge needs boundary topology and is refused here.
pub fn contained_pockets(
    outline: [Vec2; 4],
    plan: Plan,
    tolerance: f64,
    mut cancelled: impl FnMut() -> bool,
) -> Result<Option<Vec<Pocket>>> {
    let [Some(n), Some(m)] = plan.normals() else {
        return Ok(None);
    };
    let det = n.x * m.y - n.y * m.x;
    if det.abs() <= tolerance / plan.pitch() {
        return Ok(None);
    }
    let [x, y] = [outline[1] - outline[0], outline[3] - outline[0]];
    let Some(x) = x.normalized() else {
        return Ok(None);
    };
    let Some(y) = y.normalized() else {
        return Ok(None);
    };
    let [Some([lo_n, hi_n]), Some([lo_m, hi_m])] = [n, m].map(|axis| {
        plan.indices(extent(outline, axis), MAX_GROOVES)
            .ok()
            .flatten()
    }) else {
        return Ok(None);
    };
    let stock = [x, y, n, m].map(|axis| (axis, extent(outline, axis)));
    let mut result = Vec::new();
    let to_plane = |a: f64, b: f64| Vec2::new((a * m.y - n.y * b) / det, (n.x * b - a * m.x) / det);
    let w = plan.half_mouth();
    let pitch = plan.pitch();
    for i in lo_n..=hi_n {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        for j in lo_m..=hi_m {
            let [a, b] = [i as f64 * pitch, j as f64 * pitch];
            let mut mouth =
                [[-w, -w], [w, -w], [w, w], [-w, w]].map(|[u, v]| to_plane(a + u, b + v));
            if det < 0. {
                mouth.reverse();
            }
            // A convex rectangular cap and a convex mouth are separated iff
            // one of their four distinct edge normals separates their intervals.
            if stock.iter().any(|&(axis, [low, high])| {
                let [left, right] = extent(mouth, axis);
                right < low - tolerance || left > high + tolerance
            }) {
                continue;
            }
            if !stock[..2].iter().all(|&(axis, [low, high])| {
                let [left, right] = extent(mouth, axis);
                left > low + tolerance && right < high - tolerance
            }) || !(-4096..4096).contains(&i)
                || !(-4096..4096).contains(&j)
                || result.len() as u64 >= MAX_POCKETS
            {
                return Ok(None);
            }
            let root = to_plane(a, b);
            let depth = plan
                .removal_at(root)
                .map_err(|_| refused("cannot evaluate the recessed pocket root"))?;
            result.push(Pocket {
                indices: [i, j],
                mouth,
                tip: Vec3::new(root.x, root.y, -depth),
            });
        }
    }
    Ok((!result.is_empty()).then_some(result))
}

/// Build one rectangular prism with a single cap carrying independent exact pockets.
pub fn build_pockets(
    outline: [Vec2; 4],
    pockets: &[Pocket],
    bottom: f64,
    tolerance: f64,
    mut cancelled: impl FnMut() -> bool,
) -> Result<Made> {
    let mut builder = Builder::new(tolerance);
    for z in [bottom, 0.] {
        for corner in outline {
            builder.vertex(Vec3::new(corner.x, corner.y, z))?;
        }
    }
    builder.face(&[3, 2, 1, 0], FaceRole::Bottom)?;
    for (side, wall) in [[0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]]
        .iter()
        .enumerate()
    {
        builder.face(wall, FaceRole::Wall(side))?;
    }
    let mut mouths = Vec::with_capacity(pockets.len());
    for pocket in pockets {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let mut mouth = [0; 4];
        for (slot, p) in mouth.iter_mut().zip(pocket.mouth) {
            *slot = builder.vertex(Vec3::new(p.x, p.y, 0.))?;
        }
        let tip = builder.vertex(pocket.tip)?;
        for flank in 0..4 {
            let role = FaceRole::Pocket {
                indices: pocket.indices,
                flank: flank as u32,
            };
            builder.face(&[mouth[flank], mouth[(flank + 1) % 4], tip], role)?;
        }
        mouth.reverse();
        mouths.push(mouth.to_vec());
    }
    builder.face_with_holes(&[4, 5, 6, 7], &mouths, FaceRole::Land)?;
    builder.complete()
}

pub mod crossed;
mod support_boundaries;
