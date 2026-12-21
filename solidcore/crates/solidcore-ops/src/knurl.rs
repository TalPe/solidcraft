//! Direct topology of a single helical knurl family on clear cylindrical stock.

pub mod cross;
pub mod diamond;
pub mod planar_cuts;
pub mod planar_single;

use cad_geom::knurl::{Plan, diagonal as geom};
use solidcore::{
    eval::geometry::Curve as KernelCurve,
    sweep::swept_volume::{self, Motion},
};
use solidcore_record::brep::{
    Brep, Curve, Curve2, Edge, Face, Frame, Loop, OrientedEdge, OrientedFace, Region, Shell,
    Surface, VERSION, Vertex,
};

use crate::{Error, Result, swept_volume::screw_label};

const UNIT: [f64; 2] = [0.0, 1.0];
const TURN: [f64; 2] = [0.0, 4.0];
const ARC_KNOTS: [f64; 6] = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];

/// Construction origins, in the pre-canonical record order.
#[derive(Clone, Copy)]
pub enum Role {
    /// Remaining exterior stock, including cylindrical lands and collars.
    Cylinder,
    /// One flank of an indexed groove.
    Flank {
        /// Zero-based groove ordinal around the first station.
        index: u32,
        /// The flank on the ascending-angle side of the root.
        second: bool,
    },
    /// Planar groove closure at a stock collar.
    Termination {
        /// Zero-based groove ordinal around the first station.
        index: u32,
        /// Whether this is the upper station.
        upper: bool,
    },
    /// End face of the finished stock.
    Cap {
        /// Whether this is the upper end of the stock.
        upper: bool,
        /// Whether the stock rim and cap remained geometrically intact.
        kept: bool,
    },
}

/// Assembled canonical-axis solid and its construction identities.
pub struct Diagonal {
    /// The assembled body before placement.
    pub record: Brep,
    /// One role per original face index, before canonicalization.
    pub roles: Vec<Role>,
    /// Lower and upper unaffected circular edge indices, where a collar survives.
    pub rims: [Option<u32>; 2],
}

fn refused(reason: &'static str) -> Error {
    Error::Unsupported(reason)
}

fn param([lo, hi]: [f64; 2], points: [[f64; 2]; 2]) -> Curve2 {
    Curve2::Spline {
        knots: vec![lo, lo, hi, hi],
        points: points.into(),
    }
}

fn use_edge(edge: u32, forward: bool, pcurve: Curve2) -> OrientedEdge {
    OrientedEdge {
        edge,
        forward,
        pcurve,
    }
}

fn circle(p: [f64; 3], radius: f64, z: f64) -> Frame {
    let [x_axis, y_axis] = geom::circle_axes(p, radius);
    Frame {
        origin: [0.0, 0.0, z],
        x_axis,
        y_axis,
    }
}

fn rational(knots: Vec<f64>, homogeneous: Vec<[f64; 4]>) -> Curve {
    Curve::RationalSpline { knots, homogeneous }
}

struct Assembly {
    record: Brep,
    roles: Vec<Role>,
    radius: f64,
}

#[derive(Clone)]
struct Wall {
    label: Surface,
    net: Surface,
}

type Net<'a> = (&'a [f64], &'a [f64], &'a [Vec<[f64; 4]>]);

impl Wall {
    fn new(profile: KernelCurve, motion: &Motion, fit: f64) -> Result<Self> {
        let net =
            swept_volume::wall(motion, &profile, UNIT, fit).map_err(|r| refused(r.reason()))?;
        let net =
            solidcore_convert::record_surface(net).map_err(|e| Error::Record(e.to_string()))?;
        let definition = screw_label(motion, &profile, UNIT, fit)
            .ok_or_else(|| refused("uncertified screw wall"))?;
        if definition.bound > fit {
            return Err(refused("screw backing exceeds its fit budget"));
        }
        Ok(Self {
            label: Surface::Sweep {
                definition: Box::new(definition),
            },
            net,
        })
    }

    fn rotate(&self, turn: geom::Turn) -> Result<Self> {
        let mut wall = self.clone();
        let Surface::RationalSpline { homogeneous, .. } = &mut wall.net else {
            return Err(refused("missing screw backing"));
        };
        for control in homogeneous.iter_mut().flatten() {
            *control = turn.apply(*control);
        }
        let Surface::Sweep { definition } = &mut wall.label else {
            return Err(refused("missing screw definition"));
        };
        match &mut definition.profile {
            Curve::Spline { points, .. } => points.iter_mut().for_each(|p| *p = turn.apply(*p)),
            Curve::RationalSpline { homogeneous, .. } => {
                homogeneous.iter_mut().for_each(|p| *p = turn.apply(*p))
            }
            _ => return Err(refused("unsupported screw profile")),
        }
        Ok(wall)
    }

    fn net(&self) -> Result<Net<'_>> {
        let Surface::RationalSpline {
            u_knots,
            v_knots,
            homogeneous,
        } = &self.net
        else {
            return Err(refused("missing screw backing"));
        };
        Ok((u_knots, v_knots, homogeneous))
    }
}

impl Assembly {
    fn edge(
        &mut self,
        curve: Curve,
        nurbs: Option<Curve>,
        interval: [f64; 2],
        vertices: [u32; 2],
    ) -> u32 {
        let id = self.record.edges.len() as u32;
        self.record.edges.push(Edge {
            curve,
            nurbs,
            interval,
            vertices,
            tolerance: self.record.tolerance,
            uses: Vec::new(),
        });
        id
    }

    fn vertex(&mut self, point: [f64; 3]) -> u32 {
        let id = self.record.vertices.len() as u32;
        self.record.vertices.push(Vertex {
            point,
            tolerance: self.record.tolerance,
        });
        id
    }

    fn face(
        &mut self,
        surface: Surface,
        nurbs: Option<Surface>,
        domain: [[f64; 2]; 2],
        edges: Vec<OrientedEdge>,
        role: Role,
    ) {
        self.record.faces.push(Face {
            surface,
            nurbs,
            domain,
            loops: vec![Loop::Edges { edges }],
        });
        self.roles.push(role);
    }

    fn plane(&mut self, edges: &[(u32, bool)], up: bool, z: f64, role: Role) -> Result<()> {
        let project = |[x, y, _]: [f64; 3]| [x, if up { y } else { -y }];
        let trims = edges
            .iter()
            .map(|&(edge, forward)| {
                let e = self
                    .record
                    .edges
                    .get(edge as usize)
                    .ok_or_else(|| refused("missing plane edge"))?;
                let pc = match e.nurbs.as_ref().unwrap_or(&e.curve) {
                    Curve::Line { start, end } => {
                        param(e.interval, [project(*start), project(*end)])
                    }
                    Curve::RationalSpline { knots, homogeneous } => Curve2::RationalSpline {
                        knots: knots.clone(),
                        homogeneous: homogeneous
                            .iter()
                            .map(|&[x, y, z, w]| {
                                let [u, v] = project([x, y, z]);
                                [u, v, w]
                            })
                            .collect(),
                    },
                    _ => return Err(refused("unsupported plane edge")),
                };
                Ok(use_edge(edge, forward, pc))
            })
            .collect::<Result<Vec<_>>>()?;
        let surface = Surface::Plane {
            origin: [0., 0., z],
            u_axis: [1., 0., 0.],
            v_axis: if up { [0., 1., 0.] } else { [0., -1., 0.] },
        };
        self.face(surface, None, [[-self.radius, self.radius]; 2], trims, role);
        Ok(())
    }

    fn collar(
        &mut self,
        station: f64,
        end: f64,
        upper: bool,
        station_edges: &[[u32; 3]],
    ) -> Result<Option<u32>> {
        if station == end {
            let mut boundary: Vec<_> = station_edges
                .iter()
                .flatten()
                .map(|&id| (id, upper))
                .collect();
            if !upper {
                boundary.reverse();
            }
            self.plane(&boundary, upper, end, Role::Cap { upper, kept: false })?;
            return Ok(None);
        }
        let mut ring = Vec::with_capacity(station_edges.len() * 2);
        for (index, &[first, second, land]) in station_edges.iter().enumerate() {
            let [a_id, b_id] = [
                self.record.edges[first as usize].vertices[0],
                self.record.edges[second as usize].vertices[1],
            ];
            let [a, b] = [a_id, b_id].map(|v| self.record.vertices[v as usize].point);
            let arc = rational(ARC_KNOTS.into(), geom::mouth_arc(a, b).into());
            let label = Curve::Circle {
                frame: circle(a, self.radius, station),
                radius: self.radius,
            };
            let mouth = self.edge(label, Some(arc), UNIT, [a_id, b_id]);
            let boundary = if upper {
                [(first, true), (second, true), (mouth, false)]
            } else {
                [(mouth, true), (second, false), (first, false)]
            };
            self.plane(
                &boundary,
                !upper,
                station,
                Role::Termination {
                    index: index as u32,
                    upper,
                },
            )?;
            ring.extend([mouth, land]);
        }
        ring.rotate_left(1);
        let vertices: Vec<_> = ring
            .iter()
            .map(|&e| self.record.edges[e as usize].vertices[0])
            .collect();
        let positions: Vec<_> = vertices
            .iter()
            .map(|&v| self.record.vertices[v as usize].point)
            .collect();
        let seam = *positions
            .first()
            .ok_or_else(|| refused("empty collar ring"))?;
        let spans = geom::ring_intervals(&positions)
            .ok_or_else(|| refused("collar circle does not close"))?;
        let [x, y, _] = seam;
        let end_point = [x, y, end];
        let outer = self.vertex(end_point);
        let (knots, controls) = geom::quarters(seam, end);
        let rim = self.edge(
            Curve::Circle {
                frame: circle(seam, self.radius, end),
                radius: self.radius,
            },
            Some(rational(knots.clone(), controls.clone())),
            TURN,
            [outer; 2],
        );
        let (lo, hi, ids, ends) = if upper {
            (station, end, [vertices[0], outer], [seam, end_point])
        } else {
            (end, station, [outer, vertices[0]], [end_point, seam])
        };
        let join = self.edge(
            Curve::Line {
                start: ends[0],
                end: ends[1],
            },
            None,
            UNIT,
            ids,
        );
        let outline = ring
            .into_iter()
            .zip(spans)
            .map(|(edge, span)| {
                let (knots, homogeneous) = geom::quarter_trim(span, station)
                    .ok_or_else(|| refused("invalid collar chart"))?;
                Ok(use_edge(
                    edge,
                    true,
                    Curve2::RationalSpline { knots, homogeneous },
                ))
            })
            .collect::<Result<Vec<_>>>()?;
        let rim_trim = vec![use_edge(rim, true, param(TURN, [[0., end], [4., end]]))];
        let (low, high) = if upper {
            (outline, rim_trim)
        } else {
            (rim_trim, outline)
        };
        let mut chain = vec![use_edge(join, false, param(UNIT, [[0., lo], [0., hi]]))];
        chain.extend(low);
        chain.push(use_edge(join, true, param(UNIT, [[4., lo], [4., hi]])));
        chain.extend(high.into_iter().rev().map(|mut edge| {
            edge.forward = !edge.forward;
            edge
        }));
        let net = Surface::RationalSpline {
            u_knots: knots,
            v_knots: vec![lo, lo, hi, hi],
            homogeneous: controls
                .into_iter()
                .map(|p| vec![geom::at_station(p, lo), geom::at_station(p, hi)])
                .collect(),
        };
        self.face(
            Surface::Cylinder {
                frame: circle(seam, self.radius, 0.),
                radius: self.radius,
            },
            Some(net),
            [TURN, [lo, hi]],
            chain,
            Role::Cylinder,
        );
        self.plane(&[(rim, upper)], upper, end, Role::Cap { upper, kept: true })?;
        Ok(Some(rim))
    }
}

/// Construct the diagonal band in a canonical stock-local frame. The caller
/// admits the stock, restores its pose and validates the result and history.
pub fn diagonal(
    plan: Plan,
    height: f64,
    tolerance: f64,
    fit: f64,
    mut cancelled: impl FnMut() -> bool,
) -> Result<Diagonal> {
    let [Some(family), None] = plan.families() else {
        return Err(refused("expected one helical family"));
    };
    let count = family.count();
    let radius = plan.crest_radius();
    let band = plan.band();
    let [low, high] = band;
    if !(2..=geom::MAX_GROOVES).contains(&count) || !(0.0 <= low && low < high && high <= height) {
        return Err(refused("diagonal dimensions exceed the supported limits"));
    }
    let lead = family.lead().ok_or_else(|| refused("missing helix lead"))?;
    let slope = family
        .slope()
        .ok_or_else(|| refused("missing helix slope"))?;
    let (hand, angle, rise) = geom::screw_motion(band, lead, slope);
    let motion = Motion::Screw {
        point: [0., 0., low],
        axis: [0., 0., hand],
        angle,
        rise,
    };
    let ([a, b, c], arc) = geom::section(
        radius,
        plan.root_radius(),
        family.mouth_half_width(),
        count,
        low,
    );
    let masters = [
        Wall::new(KernelCurve::Line { start: a, end: b }, &motion, fit)?,
        Wall::new(KernelCurve::Line { start: b, end: c }, &motion, fit)?,
        Wall::new(
            KernelCurve::RationalSpline {
                knots: ARC_KNOTS.into(),
                homogeneous: arc.into(),
            },
            &motion,
            fit,
        )?,
    ];
    let mut acc = Assembly {
        radius,
        roles: Vec::new(),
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
    };
    let (mut walls, mut guides, mut vertices) = (Vec::new(), Vec::new(), Vec::new());
    for i in 0..count {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let turn = geom::Turn::sector(i, count);
        for master in &masters {
            let wall = master.rotate(turn)?;
            let (_, v, rows) = wall.net()?;
            let row = rows.first().ok_or_else(|| refused("empty wall"))?;
            let endpoints = row
                .first()
                .zip(row.last())
                .ok_or_else(|| refused("missing screw endpoints"))?;
            let ids = [endpoints.0, endpoints.1].map(|p| acc.vertex(geom::point(*p)));
            guides.push(acc.edge(rational(v.into(), row.clone()), None, UNIT, ids));
            vertices.push(ids);
            walls.push(wall);
        }
    }
    let (mut left, mut right) = (Vec::new(), Vec::new());
    let wall_count = walls.len();
    for (i, wall) in walls.into_iter().enumerate() {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let following = (i + 1) % wall_count;
        let land = i % 3 == 2;
        let (u, _, rows) = wall.net()?;
        let mut boundary = [0; 2];
        for (station, slot) in boundary.iter_mut().enumerate() {
            let controls = rows
                .iter()
                .map(|row| {
                    if station == 0 {
                        row.first()
                    } else {
                        row.last()
                    }
                })
                .collect::<Option<Vec<_>>>()
                .ok_or_else(|| refused("missing station control"))?;
            let ids = [vertices[i][station], vertices[following][station]];
            let curve = if land {
                rational(u.into(), controls.into_iter().copied().collect())
            } else {
                let [start, end] = ids.map(|v| acc.record.vertices[v as usize].point);
                Curve::Line { start, end }
            };
            *slot = acc.edge(curve, None, UNIT, ids);
        }
        left.push(boundary[0]);
        right.push(boundary[1]);
        let chain = vec![
            use_edge(boundary[0], true, param(UNIT, [[0., 0.], [1., 0.]])),
            use_edge(guides[following], true, param(UNIT, [[1., 0.], [1., 1.]])),
            use_edge(boundary[1], false, param(UNIT, [[0., 1.], [1., 1.]])),
            use_edge(guides[i], false, param(UNIT, [[0., 0.], [0., 1.]])),
        ];
        let (label, role) = if land {
            (
                Surface::Cylinder {
                    frame: circle(
                        acc.record.vertices[vertices[i][0] as usize].point,
                        radius,
                        0.,
                    ),
                    radius,
                },
                Role::Cylinder,
            )
        } else {
            (
                wall.label,
                Role::Flank {
                    index: (i / 3) as u32,
                    second: i % 3 == 1,
                },
            )
        };
        acc.face(label, Some(wall.net), [UNIT, UNIT], chain, role);
    }
    let [left_rim, right_rim] = [
        acc.collar(low, 0., false, left.as_chunks::<3>().0)?,
        acc.collar(high, height, true, right.as_chunks::<3>().0)?,
    ];
    acc.record.shells.push(Shell::Faces {
        faces: (0..acc.roles.len() as u32)
            .map(|face| OrientedFace {
                face,
                forward: true,
            })
            .collect(),
        wires: Vec::new(),
    });
    Ok(Diagonal {
        record: acc.record,
        roles: acc.roles,
        rims: [left_rim, right_rim],
    })
}
