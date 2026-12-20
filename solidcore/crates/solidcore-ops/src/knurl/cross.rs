//! Direct Cross topology on clear cylindrical stock.
//!
//! The angular flanks are planar and the ring flanks are conical. Their four
//! shared transitions at each intersection are exact rational quadratics.
//! The same homogeneous curves produce the paired trims. Collar charts carry
//! complete untouched circular rims with their original edge ancestry.

use cad_geom::knurl::cross_direct as geom;
use cad_geom::knurl::{Pattern, Plan};
use geom::{Layout, arc_controls, chart_at, conic, radial};
use solidcore_record::brep::{Brep, Curve, Curve2, Edge, Face, Frame, Loop, OrientedEdge, OrientedFace, Region, Shell, Surface, VERSION, Vertex};

use crate::{Error, Result};

pub use geom::{Admission, MAX_GROOVES, MAX_INTERSECTIONS, MIN_ANGULAR_GROOVES, admit, ring_clearance};

/// Construction identity in canonical face order.
#[derive(Clone, Copy)]
pub enum Role {
    /// An uncut piece of the selected cylindrical face.
    Wall,
    /// An axial end cap, with its survival status.
    Cap {
        /// The cap at the high axial station.
        upper: bool,
        /// The cap kept with its original rim.
        kept: bool,
    },
    /// A flank of an isolated recessed tooth.
    Pocket {
        /// Periodic sector index.
        sector: u32,
        /// Axial ring index.
        row: u32,
        /// Local flank index around the pocket.
        side: u32,
    },
    /// One planar flank between ring root stations.
    AxialFlank {
        /// Periodic sector index.
        sector: u32,
        /// Axial gap index.
        gap: u32,
        /// Which side of the axial root forms the flank.
        side: u32,
    },
    /// One conical flank between consecutive axial roots.
    RingFlank {
        /// Periodic sector index.
        sector: u32,
        /// Axial ring index.
        row: u32,
        /// Which side of the ring root forms the flank.
        side: u32,
    },
    /// The planar cut termination when a band ends inside the stock.
    Termination {
        /// Periodic sector index.
        sector: u32,
        /// The termination at the high axial station.
        upper: bool,
    },
}

/// The canonical direct Cross result and the stock-preserving construction roles.
pub struct Built {
    /// The complete direct B-rep.
    pub record: Brep,
    /// One role per face, in record order.
    pub roles: Vec<Role>,
    /// The complete unaffected rim at each axial end, if present.
    pub rims: [Option<u32>; 2],
}

fn refused(reason: &'static str) -> Error {
    Error::Unsupported(reason)
}
fn check_cancelled(cancelled: &mut impl FnMut() -> bool) -> Result<()> {
    if cancelled() { Err(Error::Cancelled) } else { Ok(()) }
}

/// Build either Cross variant and return canonical face and preserved rim identities.
/// The caller verifies geometry, restores the stock pose and publishes topology history.
pub fn build(pattern: Pattern, plan: Plan, height: f64, included_angle: f64, tolerance: f64, cancelled: impl FnMut() -> bool) -> Result<Built> {
    if admit(pattern, plan, tolerance) != Admission::Ready {
        return Err(refused("Cross knurl is outside the direct construction domain"));
    }
    let layout = Layout::new(plan, included_angle).ok_or_else(|| refused("missing Cross groove families"))?;
    let record = match pattern {
        Pattern::CrossRaised => raised(plan, height, tolerance, layout, cancelled)?,
        Pattern::CrossRecessed => recessed(plan, height, tolerance, layout, cancelled)?,
        _ => return Err(refused("expected a Cross pattern")),
    };
    Ok(record)
}
const KNOTS: [f64; 6] = [0., 0., 0., 1., 1., 1.];

fn curve(control: [[f64; 4]; 3]) -> Curve {
    Curve::RationalSpline { knots: KNOTS.into(), homogeneous: control.into() }
}

fn line_uv(a: [f64; 2], b: [f64; 2]) -> Curve2 {
    Curve2::Spline { knots: vec![0., 0., 1., 1.], points: vec![a, b] }
}

fn use_edge(e: u32, forward: bool, pcurve: Curve2) -> OrientedEdge {
    OrientedEdge { edge: e, forward, pcurve }
}

fn round_net(range: [f64; 2], stations: [f64; 2], radii: [f64; 2]) -> Surface {
    let ends = stations.into_iter().zip(radii).map(|(z, r)| arc_controls(r, z, range)).collect::<Vec<_>>();
    let [a, b] = stations;
    Surface::RationalSpline { u_knots: KNOTS.into(), v_knots: vec![a, a, b, b], homogeneous: (0..3).map(|i| vec![ends[0][i], ends[1][i]]).collect() }
}

fn cone_trim(control: [[f64; 4]; 3], angles: [f64; 2], root: f64, station: f64, slope: f64) -> Curve2 {
    Curve2::RationalSpline {
        knots: vec![0., 0., 0., 0., 0., 1., 1., 1., 1., 1.],
        homogeneous: geom::cone_trim(control, angles, root, station, slope).into(),
    }
}

fn cone_net(angles: [f64; 2], range: [f64; 2], radii: [f64; 2], station: f64) -> Surface {
    let mut net = round_net(angles, range, radii);
    if let Surface::RationalSpline { homogeneous, .. } = &mut net {
        homogeneous.iter_mut().flatten().for_each(|point| *point = geom::lift(*point, station));
    }
    net
}

fn frame(z: f64) -> Frame {
    Frame { origin: [0., 0., z], x_axis: [1., 0., 0.], y_axis: [0., 1., 0.] }
}

struct Builder {
    record: Brep,
    roles: Vec<Role>,
    rims: [Option<u32>; 2],
}
impl Builder {
    fn vertex(&mut self, point: [f64; 3]) -> u32 {
        let id = self.record.vertices.len() as u32;
        self.record.vertices.push(Vertex { point, tolerance: self.record.tolerance });
        id
    }
    fn edge(&mut self, c: Curve, nurbs: Option<Curve>, vertices: [u32; 2]) -> u32 {
        let id = self.record.edges.len() as u32;
        self.record.edges.push(Edge { curve: c, nurbs, vertices, interval: [0., 1.], uses: Vec::new(), tolerance: self.record.tolerance });
        id
    }
    fn face(&mut self, surface: Surface, nurbs: Option<Surface>, domain: [[f64; 2]; 2], loops: Vec<Vec<OrientedEdge>>, role: Role) {
        self.roles.push(role);
        self.record.faces.push(Face { surface, nurbs, domain, loops: loops.into_iter().map(|edges| Loop::Edges { edges }).collect() });
    }
    fn line(&mut self, a: u32, b: u32) -> u32 {
        self.edge(Curve::Line { start: self.record.vertices[a as usize].point, end: self.record.vertices[b as usize].point }, None, [a, b])
    }
    fn arc(&mut self, vertices: [u32; 2], radius: f64, z: f64, angles: [f64; 2]) -> u32 {
        let [x_axis, y_axis] = geom::azimuth_axes(angles[0]);
        let circle = Curve::Circle { frame: Frame { origin: [0., 0., z], x_axis, y_axis }, radius };
        self.edge(circle, Some(curve(arc_controls(radius, z, angles))), vertices)
    }
    fn collar(&mut self, radius: f64, station: f64, end: f64, ring: Vec<u32>, upper: bool) -> Result<()> {
        use cad_geom::knurl::diagonal as quarter;
        let vertices = ring.iter().map(|&edge| self.record.edges[edge as usize].vertices[0]).collect::<Vec<_>>();
        let positions = vertices.iter().map(|&v| self.record.vertices[v as usize].point).collect::<Vec<_>>();
        let seam = *positions.first().ok_or_else(|| refused("empty ring"))?;
        let [x, y, _] = seam;
        let end_seam = [x, y, end];
        let end_id = self.vertex(end_seam);
        let (knots, controls) = quarter::quarters(seam, end);
        let [x_axis, y_axis] = geom::collar_axes(seam, radius);
        let circle = |z: f64| Frame { origin: [0., 0., z], x_axis, y_axis };
        let rim = self.edge(
            Curve::Circle { frame: circle(end), radius },
            Some(Curve::RationalSpline { knots: knots.clone(), homogeneous: controls.clone() }),
            [end_id; 2],
        );
        self.record.edges[rim as usize].interval = [0., 4.];
        self.rims[usize::from(upper)] = Some(rim);
        let (lo, hi, ids) = if upper { (station, end, [vertices[0], end_id]) } else { (end, station, [end_id, vertices[0]]) };
        let seam_edge = self.line(ids[0], ids[1]);
        let spans = quarter::ring_intervals(&positions).ok_or_else(|| refused("invalid collar arcs"))?;
        let outline = ring
            .into_iter()
            .zip(spans)
            .map(|(id, span)| {
                let (knots, homogeneous) = quarter::quarter_trim(span, station).ok_or_else(|| refused("cannot chart an exact collar arc"))?;
                Ok(use_edge(id, true, Curve2::RationalSpline { knots, homogeneous }))
            })
            .collect::<Result<Vec<_>>>()?;
        let rim_trim = vec![use_edge(rim, true, Curve2::Spline { knots: vec![0., 0., 4., 4.], points: vec![[0., end], [4., end]] })];
        let (lower_arc, upper_arc) = if upper { (outline, rim_trim) } else { (rim_trim, outline) };
        let mut boundary = vec![use_edge(seam_edge, false, line_uv([0., lo], [0., hi]))];
        boundary.extend(lower_arc);
        boundary.push(use_edge(seam_edge, true, line_uv([4., lo], [4., hi])));
        boundary.extend(upper_arc.into_iter().rev().map(|mut e| {
            e.forward = !e.forward;
            e
        }));
        let net = Surface::RationalSpline {
            u_knots: knots.clone(),
            v_knots: vec![lo, lo, hi, hi],
            homogeneous: controls.iter().map(|&p| vec![quarter::at_station(p, lo), quarter::at_station(p, hi)]).collect(),
        };
        self.face(Surface::Cylinder { frame: circle(0.), radius }, Some(net), [[0., 4.], [lo, hi]], vec![boundary], Role::Wall);
        let sign = if upper { 1. } else { -1. };
        let cap =
            use_edge(rim, upper, Curve2::RationalSpline { knots, homogeneous: controls.into_iter().map(|p| geom::cap_control(p, sign)).collect() });
        self.face(
            Surface::Plane { origin: [0., 0., end], u_axis: [1., 0., 0.], v_axis: [0., sign, 0.] },
            None,
            [geom::symmetric(radius); 2],
            vec![vec![cap]],
            Role::Cap { upper, kept: true },
        );
        Ok(())
    }

    fn pocket(&mut self, plan: Plan, theta: f64, station: f64, alpha: f64, owner: [f64; 2], [sector, row]: [u32; 2]) -> Result<Vec<OrientedEdge>> {
        let radius = plan.crest_radius();
        let root = plan.root_radius();
        let [Some(axial), Some(ring)] = plan.families() else {
            return Err(refused("expected Cross groove families"));
        };
        let mouth = geom::centered(theta, geom::angular_width(axial, radius));
        let z = geom::centered(station, ring.mouth_half_width());
        let corner = [
            self.vertex(radial(radius, mouth[0], z[0])),
            self.vertex(radial(radius, mouth[1], z[0])),
            self.vertex(radial(radius, mouth[0], z[1])),
            self.vertex(radial(radius, mouth[1], z[1])),
        ];
        let junction = self.vertex(radial(root, theta, station));
        let arcs = [self.arc([corner[0], corner[1]], radius, z[0], mouth), self.arc([corner[2], corner[3]], radius, z[1], mouth)];
        let vertical = [self.line(corner[0], corner[2]), self.line(corner[1], corner[3])];
        let controls = [(-1., -1.), (1., -1.), (-1., 1.), (1., 1.)].map(|(x, v)| conic(radius, root, alpha, theta, station, x, v));
        let crosses = std::array::from_fn::<_, 4, _>(|i| self.edge(curve(controls[i]), None, [junction, corner[i]]));
        let wall_arc = |end: usize| Curve2::RationalSpline { knots: KNOTS.into(), homogeneous: geom::arc_trim(mouth, owner, z[end]).into() };
        let wall_line = |side: usize| {
            let u = chart_at(owner, mouth[side]);
            line_uv([u, z[0]], [u, z[1]])
        };
        let wall = vec![
            use_edge(vertical[0], true, wall_line(0)),
            use_edge(arcs[1], true, wall_arc(1)),
            use_edge(vertical[1], false, wall_line(1)),
            use_edge(arcs[0], false, wall_arc(0)),
        ];

        for side in 0..2 {
            let sense = if side == 0 { -1. } else { 1. };
            let origin = radial(root, theta, station);
            let [u, v] = geom::axial_axes(theta, alpha, sense);
            let trim = |id: usize| Curve2::RationalSpline {
                knots: KNOTS.into(),
                homogeneous: controls[id].map(|p| geom::project_weighted(p, origin, [u, v])).into(),
            };
            let [lo, hi] = [corner[side], corner[side + 2]].map(|id| geom::project(self.record.vertices[id as usize].point, origin, [u, v]));
            let domain = [[0., lo[0].max(hi[0])], [lo[1].min(hi[1]), lo[1].max(hi[1])]];
            let wall = use_edge(vertical[side], side != 0, line_uv(lo, hi));
            let low = use_edge(crosses[side], side != 0, trim(side));
            let high = use_edge(crosses[side + 2], side == 0, trim(side + 2));
            let edges = if side == 0 { vec![wall, low, high] } else { vec![wall, high, low] };
            self.face(Surface::Plane { origin, u_axis: u, v_axis: v }, None, domain, vec![edges], Role::Pocket { sector, row, side: side as u32 });
        }

        for band_end in 0..2 {
            let chart = geom::ring_chart(station, [radius, root], alpha, band_end != 0, ring.mouth_half_width());
            let trim = |id: usize| cone_trim(controls[id], mouth, root, station, chart.slope);
            let label = Surface::Cone { frame: frame(station), radius_at_origin: root, half_angle: chart.angle };
            let net = cone_net(mouth, chart.range, chart.radii, station);
            let arc = use_edge(arcs[band_end], band_end == 0, line_uv([0., chart.mouth], [1., chart.mouth]));
            let left = use_edge(crosses[2 * band_end], band_end == 0, trim(2 * band_end));
            let right = use_edge(crosses[2 * band_end + 1], band_end != 0, trim(2 * band_end + 1));
            let boundary = if band_end == 0 { vec![arc, right, left] } else { vec![arc, left, right] };
            self.face(label, Some(net), [[0., 1.], chart.range], vec![boundary], Role::Pocket { sector, row, side: 2 + band_end as u32 });
        }
        Ok(wall)
    }
}

impl Builder {
    fn new(tolerance: f64) -> Self {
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
            roles: Vec::new(),
            rims: [None; 2],
        }
    }
    fn finish(mut self) -> Result<Built> {
        self.record.shells.push(Shell::Faces {
            faces: (0..self.record.faces.len() as u32).map(|face| OrientedFace { face, forward: true }).collect(),
            wires: Vec::new(),
        });
        let canonical = self.record.canonical().map_err(|e| Error::Record(e.to_string()))?;
        let roles = canonical
            .faces
            .iter()
            .map(|&i| self.roles.get(i as usize).copied().ok_or_else(|| refused("missing Cross face role")))
            .collect::<Result<Vec<_>>>()?;
        let mut rims = [None; 2];
        for (i, source) in self.rims.into_iter().enumerate() {
            if let Some(source) = source {
                rims[i] = Some(
                    u32::try_from(canonical.edges.iter().position(|&edge| edge == source).ok_or_else(|| refused("missing Cross source rim"))?)
                        .map_err(|_| Error::Argument)?,
                );
            }
        }
        Ok(Built { record: canonical.brep, roles, rims })
    }
}
#[derive(Clone, Copy)]
struct Node {
    root: u32,
    corners: [u32; 4],
    blends: [u32; 4],
}

fn project_planar(edge: &Edge, origin: [f64; 3], u: [f64; 3], v: [f64; 3]) -> Result<Curve2> {
    match edge.nurbs.as_ref().unwrap_or(&edge.curve) {
        Curve::Line { start, end } => Ok(line_uv(geom::project(*start, origin, [u, v]), geom::project(*end, origin, [u, v]))),
        Curve::RationalSpline { knots, homogeneous } => Ok(Curve2::RationalSpline {
            knots: knots.clone(),
            homogeneous: homogeneous.iter().map(|&p| geom::project_weighted(p, origin, [u, v])).collect(),
        }),
        _ => Err(refused("unexpected nonplanar boundary curve")),
    }
}

fn recessed(plan: Plan, height: f64, tolerance: f64, layout: Layout, mut cancelled: impl FnMut() -> bool) -> Result<Built> {
    let count = layout.starts;
    let ring_rows = &layout.centers;
    let radius = plan.crest_radius();
    let alpha = layout.half_angle;
    let [_, Some(rings)] = plan.families() else {
        return Err(refused("missing ring family"));
    };
    let [lo, hi] = geom::pocket_band(ring_rows, height, rings.mouth_half_width()).ok_or_else(|| refused("empty pocket layout"))?;
    let mut b = Builder::new(tolerance);
    let perimeter = (0..count)
        .map(|i| {
            let theta = layout.sector(i, true)[0];
            [b.vertex(radial(radius, theta, lo)), b.vertex(radial(radius, theta, hi))]
        })
        .collect::<Vec<_>>();
    let seals = perimeter.iter().map(|v| b.line(v[0], v[1])).collect::<Vec<_>>();
    let mut near = Vec::new();
    let mut far = Vec::new();
    for i in 0..count {
        check_cancelled(&mut cancelled)?;
        let center = layout.start(i);
        let angle = layout.sector(i, true);
        let here = i as usize;
        let next = (here + 1) % count as usize;
        let bottom = b.arc([perimeter[here][0], perimeter[next][0]], radius, lo, angle);
        let top = b.arc([perimeter[here][1], perimeter[next][1]], radius, hi, angle);
        near.push(bottom);
        far.push(top);
        let boundary = vec![
            use_edge(bottom, true, line_uv([0., lo], [1., lo])),
            use_edge(seals[next], true, line_uv([1., lo], [1., hi])),
            use_edge(top, false, line_uv([0., hi], [1., hi])),
            use_edge(seals[here], false, line_uv([0., lo], [0., hi])),
        ];
        let mut rings = vec![boundary];
        for (ring, &station) in ring_rows.iter().enumerate() {
            check_cancelled(&mut cancelled)?;
            rings.push(b.pocket(plan, center, station, alpha, angle, [i, ring as u32])?);
        }
        b.face(
            Surface::Cylinder { frame: frame(0.), radius },
            Some(round_net(angle, [lo, hi], [radius; 2])),
            [[0., 1.], [lo, hi]],
            rings,
            Role::Wall,
        );
    }
    b.collar(radius, lo, 0., near, false)?;
    b.collar(radius, hi, height, far, true)?;
    b.finish()
}
fn raised(plan: Plan, height: f64, tolerance: f64, layout: Layout, mut cancelled: impl FnMut() -> bool) -> Result<Built> {
    let n = layout.starts as usize;
    let [Some(axial), Some(rings)] = plan.families() else {
        return Err(refused("missing Cross groove families"));
    };
    let radius = plan.crest_radius();
    let root = plan.root_radius();
    let a = geom::angular_width(axial, radius);
    let width = rings.mouth_half_width();
    let alpha = layout.half_angle;
    let [start, end] = plan.band();
    let mut levels = vec![start];
    levels.extend_from_slice(&layout.centers);
    levels.push(end);
    let last = levels.len() - 1;
    let is_cap = |j| j == 0 || j == last;
    let axial_mouth = |j, side| {
        if is_cap(j) { levels[j] } else { geom::centered(levels[j], width)[side] }
    };
    let mut b = Builder::new(tolerance);
    let mut nodes = Vec::new();
    for i in 0..n {
        check_cancelled(&mut cancelled)?;
        let theta = layout.start(i as u32);
        let mut column = Vec::new();
        for (j, &z) in levels.iter().enumerate() {
            check_cancelled(&mut cancelled)?;
            let center = b.vertex(radial(root, theta, z));
            let corner = |b: &mut Builder, side, end| b.vertex(radial(radius, geom::with_offset(theta, side, a), axial_mouth(j, end)));
            let left = corner(&mut b, -1., 0);
            let right = corner(&mut b, 1., 0);
            let (vertices, blends) = if is_cap(j) {
                let l = b.line(center, left);
                let r = b.line(center, right);
                ([left, right, left, right], [l, r, l, r])
            } else {
                let high_l = corner(&mut b, -1., 1);
                let high_r = corner(&mut b, 1., 1);
                let corners = [left, right, high_l, high_r];
                let signs = [(-1., -1.), (1., -1.), (-1., 1.), (1., 1.)];
                let curves = std::array::from_fn(|k| {
                    let (side, end) = signs[k];
                    b.edge(curve(conic(radius, root, alpha, theta, z, side, end)), None, [center, corners[k]])
                });
                (corners, curves)
            };
            column.push(Node { root: center, corners: vertices, blends });
        }
        nodes.push(column);
    }
    let mut axial_root = vec![vec![0; last]; n];
    let mut axial_lips = vec![vec![[0; 2]; last]; n];
    let mut ring_root = vec![vec![0; last + 1]; n];
    let mut ring_lips = vec![vec![[0; 2]; last + 1]; n];
    for i in 0..n {
        check_cancelled(&mut cancelled)?;
        let next = (i + 1) % n;
        let angles = layout.sector(i as u32, false);
        for j in 0..=last {
            let one = nodes[i][j];
            let after = nodes[next][j];
            if j < last {
                let up = nodes[i][j + 1];
                axial_root[i][j] = b.line(one.root, up.root);
                axial_lips[i][j] = [b.line(one.corners[2], up.corners[0]), b.line(one.corners[3], up.corners[1])];
            }
            if !is_cap(j) {
                ring_root[i][j] = b.arc([one.root, after.root], root, levels[j], angles);
            }
            let mouth = geom::inset(angles, a);
            ring_lips[i][j][0] = b.arc([one.corners[1], after.corners[0]], radius, axial_mouth(j, 0), mouth);
            ring_lips[i][j][1] =
                if is_cap(j) { ring_lips[i][j][0] } else { b.arc([one.corners[3], after.corners[2]], radius, axial_mouth(j, 1), mouth) };
        }
    }
    for i in 0..n {
        check_cancelled(&mut cancelled)?;
        let next = (i + 1) % n;
        let theta = layout.start(i as u32);
        let angles = layout.sector(i as u32, false);
        let land = geom::inset(angles, a);
        for j in 0..last {
            check_cancelled(&mut cancelled)?;
            let low = axial_mouth(j, 1);
            let high = axial_mouth(j + 1, 0);
            let pipe = vec![
                use_edge(ring_lips[i][j][1], true, line_uv([0., low], [1., low])),
                use_edge(axial_lips[next][j][0], true, line_uv([1., low], [1., high])),
                use_edge(ring_lips[i][j + 1][0], false, line_uv([0., high], [1., high])),
                use_edge(axial_lips[i][j][1], false, line_uv([0., low], [0., high])),
            ];
            b.face(
                Surface::Cylinder { frame: frame(0.), radius },
                Some(round_net(land, [low, high], [radius; 2])),
                [[0., 1.], [low, high]],
                vec![pipe],
                Role::Wall,
            );
            for (side, &lip) in axial_lips[i][j].iter().enumerate() {
                let sign = if side == 0 { -1.0 } else { 1.0 };
                let origin = radial(root, theta, levels[j]);
                let [u, v] = geom::axial_axes(theta, alpha, sign);
                let ends = [(nodes[i][j].blends[2 + side], true), (lip, true), (nodes[i][j + 1].blends[side], false), (axial_root[i][j], false)];
                let mut boundary = ends
                    .into_iter()
                    .map(|(index, forward)| Ok(use_edge(index, forward, project_planar(&b.record.edges[index as usize], origin, u, v)?)))
                    .collect::<Result<Vec<_>>>()?;
                if side == 0 {
                    boundary.reverse();
                    for edge in &mut boundary {
                        edge.forward = !edge.forward;
                    }
                }
                let half_len = geom::flank_width(radius, root, alpha);
                let vertical = geom::flank_height([levels[j], levels[j + 1]], side != 0);
                b.face(
                    Surface::Plane { origin, u_axis: u, v_axis: v },
                    None,
                    [[0., half_len], vertical],
                    vec![boundary],
                    Role::AxialFlank { sector: i as u32, gap: j as u32, side: side as u32 },
                );
            }
        }
        for j in 1..last {
            check_cancelled(&mut cancelled)?;
            let station = levels[j];
            for (side, &lip) in ring_lips[i][j].iter().enumerate() {
                let chart = geom::ring_chart(station, [radius, root], alpha, side != 0, width);
                let trim = Curve2::RationalSpline { knots: KNOTS.into(), homogeneous: geom::arc_trim(land, angles, chart.mouth).into() };
                let conic_trim = |index: u32| -> Result<Curve2> {
                    let Curve::RationalSpline { homogeneous, .. } = &b.record.edges[index as usize].curve else {
                        return Err(refused("missing exact conic"));
                    };
                    let [p, q, r] = homogeneous.as_slice() else {
                        return Err(refused("wrong conic degree"));
                    };
                    Ok(cone_trim([*p, *q, *r], angles, root, station, chart.slope))
                };
                let left_id = nodes[i][j].blends[1 + 2 * side];
                let right_id = nodes[next][j].blends[2 * side];
                let left = use_edge(left_id, side == 0, conic_trim(left_id)?);
                let right = use_edge(right_id, side != 0, conic_trim(right_id)?);
                let mouth = use_edge(lip, side == 0, trim);
                let tip = use_edge(ring_root[i][j], side != 0, line_uv([0., 0.], [1., 0.]));
                let boundary = if side == 0 { vec![mouth, right, tip, left] } else { vec![tip, right, mouth, left] };
                b.face(
                    Surface::Cone { frame: frame(station), radius_at_origin: root, half_angle: chart.angle },
                    Some(cone_net(angles, chart.range, chart.radii, station)),
                    [[0., 1.], chart.range],
                    vec![boundary],
                    Role::RingFlank { sector: i as u32, row: (j - 1) as u32, side: side as u32 },
                );
            }
        }
    }
    for j in [0, last] {
        let up = j != 0;
        let z = levels[j];
        let far = if up { height } else { 0. };
        let origin = [0., 0., z];
        let x = [1., 0., 0.];
        if z == far {
            let y = [0., if up { 1. } else { -1. }, 0.];
            let mut rim = Vec::new();
            for i in 0..n {
                check_cancelled(&mut cancelled)?;
                let node = nodes[i][j];
                for (index, forward) in [(node.blends[0], false), (node.blends[1], true), (ring_lips[i][j][0], true)] {
                    rim.push(use_edge(index, forward, project_planar(&b.record.edges[index as usize], origin, x, y)?));
                }
            }
            if !up {
                rim.reverse();
                for edge in &mut rim {
                    edge.forward = !edge.forward;
                }
            }
            b.face(
                Surface::Plane { origin, u_axis: x, v_axis: y },
                None,
                [geom::symmetric(radius); 2],
                vec![rim],
                Role::Cap { upper: up, kept: false },
            );
        } else {
            let y = [0., if up { -1. } else { 1. }, 0.];
            let mut circular = Vec::new();
            for i in 0..n {
                check_cancelled(&mut cancelled)?;
                let node = nodes[i][j];
                let theta = layout.start(i as u32);
                let gap = b.arc([node.corners[0], node.corners[1]], radius, z, geom::centered(theta, a));
                let mut boundary = [(node.blends[0], false), (node.blends[1], true), (gap, false)]
                    .into_iter()
                    .map(|(edge, forward)| Ok(use_edge(edge, forward, project_planar(&b.record.edges[edge as usize], origin, x, y)?)))
                    .collect::<Result<Vec<_>>>()?;
                if !up {
                    boundary.reverse();
                    for edge in &mut boundary {
                        edge.forward = !edge.forward;
                    }
                }
                b.face(
                    Surface::Plane { origin, u_axis: x, v_axis: y },
                    None,
                    [geom::symmetric(radius); 2],
                    vec![boundary],
                    Role::Termination { sector: i as u32, upper: up },
                );
                circular.extend([gap, ring_lips[i][j][0]]);
            }
            b.collar(radius, z, far, circular, up)?;
        }
    }
    b.finish()
}
