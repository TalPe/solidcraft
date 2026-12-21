//! Periodic knurl planning on a developed cylinder, without bodies or topology.
//!
//! Coordinates are millimetres and angles are radians. The reference radius is the
//! original cylindrical crest. The shallow and deep regions describe ideal sharp
//! subtractive profiles. They do not specify a rolling tool or certify a standard.

pub mod cross_direct;
pub mod crossing;
pub mod diagonal;
pub mod diamond;
pub mod marking;
pub mod planar;

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use cad_values::{Plane, Vec2, Vec3};

use crate::det::DetMath;
use crate::plane_geom::PlaneGeom;
use crate::v_grooves::{self, Profile};
use crate::vec_geom::Vec3Geom;

/// Distance around and along the reference cylinder and actual radial distance.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DevelopedPoint {
    /// Circumferential distance in [0, circumference).
    pub x: f64,
    /// Signed axial distance from the frame origin.
    pub z: f64,
    /// Distance from the cylinder axis.
    pub radius: f64,
}

/// A right-handed cylinder chart. Positive x turns about the positive axis by
/// the right-hand rule, starting in the projected radial direction.
#[derive(Clone, Copy, Debug)]
pub struct CylinderChart {
    frame: Plane,
    radius: f64,
    circumference: f64,
    tolerance: f64,
}

impl CylinderChart {
    /// Construct a chart using an axis and a radial direction off that axis.
    pub fn new(
        origin: Vec3,
        axis: Vec3,
        radial: Vec3,
        radius: f64,
        tolerance: f64,
    ) -> Result<Self, Refusal> {
        if ![origin, axis, radial].into_iter().all(Vec3::is_finite)
            || !tolerance.is_finite()
            || tolerance <= 0.0
            || radius <= tolerance
        {
            return Err(Refusal::InvalidSize);
        }
        let axis = axis.normalized().ok_or(Refusal::Frame)?;
        let radial = radial.normalized().ok_or(Refusal::Frame)?;
        let across = axis.cross(radial);
        let frame = Plane::new(origin, across.cross(axis), across).ok_or(Refusal::Frame)?;
        Ok(Self {
            frame,
            radius,
            circumference: circumference(radius)?,
            tolerance,
        })
    }

    /// Lift a chart point at the supplied radial distance, wrapping x by a full turn.
    pub fn to_world(self, x: f64, z: f64, radius: f64) -> Result<Vec3, Refusal> {
        if ![x, z, radius].into_iter().all(f64::is_finite) || radius <= self.tolerance {
            return Err(Refusal::InvalidSize);
        }
        let theta = wrap(x, self.circumference) / self.radius;
        let (sin, cos) = theta.det_sin_cos();
        let point =
            self.frame.to_world(Vec2::new(radius * cos, radius * sin)) + self.frame.normal() * z;
        point
            .is_finite()
            .then_some(point)
            .ok_or(Refusal::InvalidSize)
    }

    /// Develop a point and measure its radius. Near-axis points have no resolved angle.
    pub fn from_world(self, point: Vec3) -> Result<DevelopedPoint, Refusal> {
        let local = self.frame.to_local(point);
        let radius = local.x.det_hypot(local.y);
        let z = self.frame.height(point);
        if !radius.is_finite() || !z.is_finite() || radius <= self.tolerance {
            return Err(Refusal::InvalidSize);
        }
        Ok(DevelopedPoint {
            x: wrap(self.radius * local.y.det_atan2(local.x), self.circumference),
            z,
            radius,
        })
    }
}

/// Arrangement and polarity of the groove families. Straight is available here
/// for reference calculations. Its existing production path is independent.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pattern {
    /// Axially parallel grooves.
    Straight,
    /// One left-handed family, with x decreasing as z increases.
    DiagonalLeft,
    /// One right-handed family, with x increasing as z increases.
    DiagonalRight,
    /// Opposed helical channels surrounding high diamond lands.
    DiamondRaised,
    /// Pockets at the crossings of opposite helical families.
    DiamondRecessed,
    /// Axial and circumferential channels surrounding high lands.
    CrossRaised,
    /// Pockets at the crossings of axial and circumferential families.
    CrossRecessed,
}

impl Pattern {
    /// Combine the depths from two overlapping groove families.
    fn combine_removal(self, first: f64, second: f64) -> f64 {
        // A union leaves high islands. An intersection produces recesses only
        // where both families cut.
        match self {
            Self::DiamondRecessed | Self::CrossRecessed => first.min(second),
            _ => first.max(second),
        }
    }
}

/// Input to a periodic plan. Limits come from the caller before any allocation.
#[derive(Clone, Copy, Debug)]
pub struct Input {
    /// Orientation and polarity of the pattern.
    pub pattern: Pattern,
    /// Original cylinder radius.
    pub radius: f64,
    /// Usable axial height starting at zero.
    pub height: f64,
    /// Circumferential for Straight and Cross, normal to the crest helix otherwise.
    pub pitch: f64,
    /// Radial drop from the original cylinder to the root.
    pub depth: f64,
    /// Included V angle in the plane normal to each groove's root tangent.
    pub angle: f64,
    /// Positive angle to the axis for Diagonal and Diamond, absent otherwise.
    pub helix_angle: Option<f64>,
    /// Requested axial band start.
    pub offset: f64,
    /// Requested axial band length.
    pub length: f64,
    /// Circumferential shift measured at band start, shared by angular families.
    /// Cross ring phase is fixed at half the effective pitch from band start.
    pub phase: f64,
    /// A coaxial radius that must remain clear, or zero for solid stock.
    pub protected_radius: f64,
    /// Geometric resolution in millimetres.
    pub tolerance: f64,
    /// Largest accepted count of starts or ring centers per family.
    pub max_grooves: u32,
    /// Largest accepted number of clipped centerline crossings.
    pub max_intersections: u64,
}

/// Why a chart or plan cannot be represented with the supplied dimensions and limits.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Refusal {
    /// A dimension, coordinate or included angle is out of range.
    InvalidSize,
    /// The chart frame has a zero direction or parallel inputs.
    Frame,
    /// Axial clipping would leave an empty or out-of-stock band.
    Band,
    /// The helix angle is inapplicable, out of range or has no usable lead.
    HelixAngle,
    /// The count does not fit the caller's family limit or the represented row range.
    GrooveLimit,
    /// The intersection count exceeds the requested work limit.
    IntersectionLimit,
    /// The root would violate radial clearance.
    Wall,
    /// A mouth, land or distinction between families is below resolution.
    Land,
}

impl std::fmt::Display for Refusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::InvalidSize => "invalid knurl dimension or profile angle",
            Self::Frame => "degenerate cylinder reference frame",
            Self::Band => "knurl band falls outside the usable cylinder",
            Self::HelixAngle => "invalid helix angle for the selected knurl pattern",
            Self::GrooveLimit => "groove count exceeds the permitted range",
            Self::IntersectionLimit => "groove intersection count exceeds the permitted range",
            Self::Wall => "groove root enters the protected radius or its tolerance zone",
            Self::Land => "unresolved groove width, phase or remaining land",
        })
    }
}

impl std::error::Error for Refusal {}

#[derive(Clone, Copy, Debug)]
enum Section {
    Angular {
        slope: f64,
        half_angle: f64,
        sin_half: f64,
        lead: Option<f64>,
    },
    Ring {
        half_angle_tan: f64,
    },
}

/// A family of equal-pitch centerlines and its analytic groove section.
#[derive(Clone, Copy, Debug)]
pub struct Family {
    section: Section,
    count: u32,
    phase: f64,
    pitch: f64,
    normal_pitch: f64,
    half_width: f64,
}

impl Family {
    /// Starts around the cylinder or ring centers in the closed band.
    pub fn count(self) -> u32 {
        self.count
    }

    /// Pitch at fixed z on the original cylindrical surface, absent for rings.
    pub fn circumferential_pitch(self) -> Option<f64> {
        matches!(self.section, Section::Angular { .. }).then_some(self.pitch)
    }

    /// Pitch across the family on the crest. For rings it is axial spacing.
    pub fn normal_pitch(self) -> f64 {
        self.normal_pitch
    }

    /// Absolute axial advance of one start in a full turn, absent for axial grooves and rings.
    pub fn lead(self) -> Option<f64> {
        match self.section {
            Section::Angular { lead, .. } => lead,
            Section::Ring { .. } => None,
        }
    }

    /// Signed circumferential advance per axial millimetre, absent for rings.
    pub fn slope(self) -> Option<f64> {
        match self.section {
            Section::Angular { slope, .. } => Some(slope),
            Section::Ring { .. } => None,
        }
    }

    /// First centerline in [0, pitch) at band start, or first ring's axial offset.
    pub fn phase(self) -> f64 {
        self.phase
    }

    /// Distance from centerline to the mouth in the family's coordinate.
    /// Angular families measure x at fixed z, and rings measure z.
    pub fn mouth_half_width(self) -> f64 {
        self.half_width
    }

    fn removal(self, x: f64, z: f64, radius: f64, root: f64, depth: f64) -> f64 {
        match self.section {
            Section::Angular {
                slope,
                half_angle,
                sin_half,
                ..
            } => {
                let center = wrap(slope * z, self.pitch);
                let distance = distance_to_period(x - center - self.phase, self.pitch);
                if distance >= self.half_width {
                    return 0.0;
                }
                let flank = (half_angle - distance / radius).det_sin();
                (radius - root * (sin_half / flank)).max(0.0).min(depth)
            }
            Section::Ring { half_angle_tan } => {
                let distance = distance_to_period(z - self.phase, self.pitch);
                (depth - distance / half_angle_tan).max(0.0)
            }
        }
    }
}

/// An allocation-free plan for the radial amount removed inside a clipped band.
/// It describes the cylindrical side; closed end faces and B-rep seams are later work.
#[derive(Clone, Copy, Debug)]
pub struct Plan {
    pattern: Pattern,
    radius: f64,
    root: f64,
    depth: f64,
    requested_pitch: f64,
    circumference: f64,
    band: [f64; 2],
    first: Family,
    second: Option<Family>,
    row_start: f64,
    row_step: f64,
    crossings: u64,
}

impl Plan {
    /// Fit an integer number of angular starts without changing the requested depth or angle.
    /// Pitch rounding is nearest integer, with exact positive half-ties rounded up.
    pub fn new(input: Input) -> Result<Self, Refusal> {
        let Input {
            pattern,
            radius,
            height,
            pitch,
            depth,
            angle,
            helix_angle,
            offset,
            length,
            phase,
            protected_radius,
            tolerance,
            max_intersections,
            ..
        } = input;
        if ![
            radius,
            height,
            pitch,
            depth,
            angle,
            phase,
            protected_radius,
            tolerance,
        ]
        .into_iter()
        .all(f64::is_finite)
            || tolerance <= 0.0
            || height <= tolerance
            || pitch <= 0.0
            || depth <= tolerance
            || angle <= 0.0
            || angle >= PI
            || protected_radius < 0.0
        {
            return Err(Refusal::InvalidSize);
        }
        let root = radius - depth;
        if root - protected_radius <= tolerance {
            return Err(Refusal::Wall);
        }
        let circumference = circumference(radius)?;
        let band = v_grooves::axial_band(height, offset, length, false, tolerance)
            .map_err(|_| Refusal::Band)?;
        let [lo, hi] = band;
        let band_length = hi - lo;
        if !(radius * circumference * band_length).is_finite() {
            return Err(Refusal::InvalidSize);
        }

        let diagonal = matches!(pattern, Pattern::DiagonalLeft | Pattern::DiagonalRight);
        let diamond = matches!(pattern, Pattern::DiamondRaised | Pattern::DiamondRecessed);
        let cross = matches!(pattern, Pattern::CrossRaised | Pattern::CrossRecessed);
        let beta = match (diagonal || diamond, helix_angle) {
            (false, None) => 0.0,
            (true, Some(beta)) if beta > 0.0 && beta < FRAC_PI_2 => beta,
            _ => return Err(Refusal::HelixAngle),
        };
        let slope = beta.det_tan();
        if beta != 0.0
            && (!(circumference / slope).is_finite() || !(slope * band_length).is_finite())
        {
            return Err(Refusal::HelixAngle);
        }
        if diamond && 2.0 * slope * band_length <= tolerance {
            return Err(Refusal::Land);
        }
        let sign = if pattern == Pattern::DiagonalRight {
            1.0
        } else {
            -1.0
        };
        let first = angular_family(input, circumference, root, beta, sign * slope)?;
        let (row_start, row_step) = if diamond {
            (0.0, (first.pitch / slope) / 2.0)
        } else if cross {
            (first.pitch / 2.0, first.pitch)
        } else {
            (0.0, 0.0)
        };
        let rows = if diamond || cross {
            let row_limit = if cross { input.max_grooves } else { u32::MAX };
            count_rows(row_start, row_step, band_length, tolerance, row_limit)?
        } else {
            0
        };
        let crossings = u64::from(first.count) * u64::from(rows);
        if crossings > max_intersections {
            return Err(Refusal::IntersectionLimit);
        }
        let second = if diamond {
            let Section::Angular {
                half_angle,
                sin_half,
                lead,
                ..
            } = first.section
            else {
                return Err(Refusal::HelixAngle);
            };
            Some(Family {
                section: Section::Angular {
                    slope,
                    half_angle,
                    sin_half,
                    lead,
                },
                ..first
            })
        } else if cross {
            let half_angle_tan = (angle / 2.0).det_tan();
            let half_width = depth * half_angle_tan;
            validate_land(half_width, first.pitch, tolerance)?;
            if band_length - (row_start - half_width) <= tolerance {
                return Err(Refusal::Band);
            }
            Some(Family {
                section: Section::Ring { half_angle_tan },
                count: rows,
                phase: row_start,
                pitch: first.pitch,
                normal_pitch: first.pitch,
                half_width,
            })
        } else {
            None
        };
        Ok(Self {
            pattern,
            radius,
            root,
            depth,
            requested_pitch: pitch,
            circumference,
            band,
            first,
            second,
            row_start,
            row_step,
            crossings,
        })
    }

    /// Primary angular family followed, when applicable, by its opposing family or rings.
    pub fn families(self) -> [Option<Family>; 2] {
        [Some(self.first), self.second]
    }

    /// Ordered stations on the original cylinder after endpoint snapping.
    pub fn band(self) -> [f64; 2] {
        self.band
    }

    /// Nominal minimum radius of an unclipped profile.
    pub fn root_radius(self) -> f64 {
        self.root
    }

    /// Original stock radius at uncut crests.
    pub fn crest_radius(self) -> f64 {
        self.radius
    }

    /// Requested spacing before integer closure, in the pattern input direction.
    pub fn requested_pitch(self) -> f64 {
        self.requested_pitch
    }

    /// Full turn on the original cylindrical surface in millimetres.
    pub fn circumference(self) -> f64 {
        self.circumference
    }

    /// Evaluate the removed radial depth at a developed point. Both endpoints
    /// belong to the band, and the radial graph is undefined outside it.
    pub fn removal_at(self, x: f64, z: f64) -> Result<Option<f64>, Refusal> {
        if !x.is_finite() || !z.is_finite() {
            return Err(Refusal::InvalidSize);
        }
        let [lo, hi] = self.band;
        if z < lo || z > hi {
            return Ok(None);
        }
        let x = wrap(x, self.circumference);
        let z = z - lo;
        let first = self.first.removal(x, z, self.radius, self.root, self.depth);
        let result = match self.second {
            Some(family) => {
                let second = family.removal(x, z, self.radius, self.root, self.depth);
                self.pattern.combine_removal(first, second)
            }
            None => first,
        };
        Ok(Some(result))
    }

    /// Number of family-centerline crossings, including any on either band boundary.
    /// A clipped pocket can meet the band even when its center is outside it.
    pub fn intersection_count(self) -> u64 {
        self.crossings
    }

    /// A crossing, ordered by axial row and then by periodic column. Diamond
    /// rows alternate half a pitch in x. x is canonical at the chart seam.
    pub fn intersection(self, index: u64) -> Option<[f64; 2]> {
        if index >= self.crossings {
            return None;
        }
        let columns = u64::from(self.first.count);
        let row = index.checked_div(columns)? as u32;
        let col = index.checked_rem(columns)? as u32;
        let stagger = if matches!(
            self.pattern,
            Pattern::DiamondRaised | Pattern::DiamondRecessed
        ) {
            f64::from(row % 2) * (self.first.pitch / 2.0)
        } else {
            0.0
        };
        let [lo, hi] = self.band;
        let z = lo + (self.row_start + f64::from(row) * self.row_step);
        let x = self.first.phase + f64::from(col) * self.first.pitch + stagger;
        Some([wrap(x, self.circumference), z.min(hi)])
    }

    /// Exact integral of a single angular family's transverse sections. A screw
    /// motion rotates each section without changing its area.
    pub fn one_family_removed_volume(self) -> Option<f64> {
        if self.second.is_some() {
            return None;
        }
        let half_mouth = self.first.half_width / self.radius;
        let [lo, hi] = self.band;
        let area =
            self.radius * self.first.half_width - self.root * self.radius * half_mouth.det_sin();
        Some(f64::from(self.first.count) * area * (hi - lo))
    }
}

/// Circumferential integer closure, independent of band and cutting feasibility.
#[derive(Clone, Copy, Debug)]
pub struct PitchFit {
    /// Rounded number of starts requested around the cylinder.
    pub count: u32,
    /// Normal spacing after closure.
    pub effective_pitch: f64,
    normal_turn: f64,
}

impl PitchFit {
    /// A recommended requested pitch that produces this limit before half-tie rounding.
    pub fn pitch_for(self, limit: u32) -> f64 {
        self.normal_turn / f64::from(limit)
    }
}

/// Measure the requested angular pitch without running construction or checking profile depth.
pub fn fit_pitch(radius: f64, pitch: f64, helix: f64) -> Result<PitchFit, Refusal> {
    let circumference = circumference(radius)?;
    if !pitch.is_finite() || pitch <= 0.0 || !((0.0..FRAC_PI_2).contains(&helix)) {
        return Err(Refusal::InvalidSize);
    }
    let cos = helix.det_cos();
    let normal_turn = circumference * cos;
    let count = (normal_turn / pitch).round();
    if !(2.0..=f64::from(u32::MAX)).contains(&count) {
        return Err(Refusal::GrooveLimit);
    }
    Ok(PitchFit { count: count as u32, effective_pitch: (circumference / count) * cos, normal_turn })
}

fn angular_family(
    input: Input,
    circumference: f64,
    root: f64,
    beta: f64,
    slope: f64,
) -> Result<Family, Refusal> {
    let Input {
        radius,
        pitch,
        depth,
        angle,
        tolerance,
        max_grooves,
        phase,
        ..
    } = input;
    let cos_beta = beta.det_cos();
    let fit = fit_pitch(radius, pitch, beta)?;
    if fit.count > max_grooves {
        return Err(Refusal::GrooveLimit);
    }
    let count = f64::from(fit.count);
    let effective = circumference / count;
    let (half_angle, half_width) = if beta == 0.0 {
        let profile = Profile::new(
            radius,
            pitch,
            depth,
            angle.to_degrees(),
            tolerance,
            max_grooves,
        )
        .map_err(|refusal| match refusal {
            v_grooves::Refusal::InvalidSize => Refusal::InvalidSize,
            v_grooves::Refusal::Count { .. } => Refusal::GrooveLimit,
            v_grooves::Refusal::Wall => Refusal::Wall,
            v_grooves::Refusal::Land => Refusal::Land,
        })?;
        // The conversion follows the existing profile's degree input.
        (
            (angle.to_degrees().to_radians()) / 2.0,
            radius * profile.mouth(),
        )
    } else {
        // The normal gradient of θ - kz at the root adds the axial slope to
        // the transverse one. Calibrate the seed's included tangent angle.
        let stretch = 1.0_f64.det_hypot((root / radius) * slope);
        let half_angle = ((angle / 2.0).det_tan() * stretch).det_atan();
        let mouth = half_angle - ((root / radius) * half_angle.det_sin()).det_asin();
        (half_angle, radius * mouth)
    };
    if beta != 0.0 {
        validate_land(half_width * cos_beta, effective * cos_beta, tolerance)?;
        // For the shortest angular lift, the chord is at least 2/π times
        // its arc at the root radius. The transverse phase gradient in
        // that lower-bound metric is (πR/(2r₀), -slope).
        let gradient = (FRAC_PI_2 * (radius / root)).det_hypot(slope);
        if (effective - 2.0 * half_width) / gradient <= tolerance {
            return Err(Refusal::Land);
        }
    }
    if half_angle <= 0.0 || half_angle >= FRAC_PI_2 {
        return Err(Refusal::Land);
    }
    Ok(Family {
        section: Section::Angular {
            slope,
            half_angle,
            sin_half: half_angle.det_sin(),
            lead: (beta != 0.0).then(|| circumference / slope.abs()),
        },
        count: count as u32,
        phase: wrap(wrap(phase, circumference), effective),
        pitch: effective,
        normal_pitch: fit.effective_pitch,
        half_width,
    })
}

fn validate_land(half_width: f64, pitch: f64, tolerance: f64) -> Result<(), Refusal> {
    if !half_width.is_finite() || half_width <= tolerance || pitch - 2.0 * half_width <= tolerance {
        return Err(Refusal::Land);
    }
    Ok(())
}

fn count_rows(
    start: f64,
    step: f64,
    length: f64,
    tolerance: f64,
    limit: u32,
) -> Result<u32, Refusal> {
    if step <= tolerance || !step.is_finite() {
        return Err(Refusal::Land);
    }
    // Include a crossing within tolerance of the upper plane and snap it there
    // when returning the point. A step larger than tolerance gives one such row.
    let last = ((length - start + tolerance) / step).floor();
    let rows = (last + 1.0).max(0.0);
    if rows > f64::from(limit) {
        return Err(Refusal::GrooveLimit);
    }
    Ok(rows as u32)
}

fn circumference(radius: f64) -> Result<f64, Refusal> {
    let value = TAU * radius;
    (value.is_finite() && value > 0.0)
        .then_some(value)
        .ok_or(Refusal::InvalidSize)
}

fn wrap(value: f64, period: f64) -> f64 {
    let wrapped = value.rem_euclid(period);
    // Floating-point remainder can round up to period just below a negative seam.
    if wrapped >= period || wrapped == 0.0 {
        0.0
    } else {
        wrapped
    }
}

fn distance_to_period(value: f64, period: f64) -> f64 {
    let x = wrap(value, period);
    x.min(period - x)
}
