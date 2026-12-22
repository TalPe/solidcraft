// SPDX-License-Identifier: Apache-2.0
//! Constant-time qualification of periodic Diamond rows and end conditions.

pub mod periodic_layout;
pub mod pocket;
pub mod support;
pub mod trim;

use super::{Pattern, Plan};

/// Reason a Recessed Diamond band cannot be assembled with the available end templates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Refusal {
    /// The plan does not have two families with equal and opposite slopes.
    MissingFamily,
    /// The axial repeat or end station is degenerate or out of range.
    Bounds,
    /// The fitted groove count exceeds the certified family limit.
    Count {
        /// Fitted starts per family.
        actual: u32,
        /// Highest certified number of starts per family.
        permitted: u32,
    },
    /// The cap lies too close to a pocket tip or clips more than one row.
    RowsAtEnd {
        /// Last row center minus the band end station, in mm.
        requested_end_offset: f64,
        /// Axial distance from a pocket center to its tip, in mm.
        pocket_half_height: f64,
    },
    /// The complete and cut pocket rows exceed the certified work envelope.
    Tiles {
        /// Number of candidate sectors across the repeated rows.
        actual: u64,
        /// Highest certified number of repeated cells.
        permitted: u64,
    },
}

/// Staggered pocket rows and their axial end conditions.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EndRows {
    /// Starts in either family and pockets in each row.
    pub count: u32,
    /// Angular spacing between neighboring pockets in one row, in radians.
    pub angular_period: f64,
    /// Axial spacing between consecutive staggered rows, in mm.
    pub axial_step: f64,
    /// Row index nearest the upper band limit, with the leading row at zero.
    pub last: u32,
    /// Offset of the cap within the single row that it clips, if any.
    pub cap_rise: Option<f64>,
    /// Last pocket row assembled from an entirely unclipped pocket.
    pub last_interior: u32,
    /// Axial distance from a pocket center to its tip, in mm.
    pub pocket_half_height: f64,
}

/// Fit and classify the Recessed pocket rows and the upper end trim.
pub fn rows(
    plan: Plan,
    tolerance: f64,
    groove_limit: u32,
    tile_limit: u64,
) -> Result<EndRows, Refusal> {
    let [Some(a), Some(b)] = plan.families() else {
        return Err(Refusal::MissingFamily);
    };
    let slope = a
        .slope()
        .zip(b.slope())
        .filter(|&(a, b)| a != 0. && a == -b)
        .map(|(a, _)| a.abs())
        .ok_or(Refusal::MissingFamily)?;
    let [lo, hi] = plan.band();
    let length = hi - lo;
    let radius = plan.crest_radius();
    let count = a.count();
    if count > groove_limit {
        return Err(Refusal::Count {
            actual: count,
            permitted: groove_limit,
        });
    }
    let pitch = a.circumferential_pitch().ok_or(Refusal::MissingFamily)?;
    let angular_period = pitch / radius;
    let axial_step = 0.5 * pitch / slope;
    let pocket_half_height = a.mouth_half_width() / slope;
    if ![length, tolerance, axial_step, pocket_half_height]
        .into_iter()
        .all(f64::is_finite)
        || tolerance <= 0.
        || axial_step <= tolerance
        || pocket_half_height <= tolerance
    {
        return Err(Refusal::Bounds);
    }
    let last = (length / axial_step).round();
    if !(1.0..f64::from(u32::MAX)).contains(&last) {
        return Err(Refusal::Bounds);
    }
    let last = last as u32;
    let actual = u64::from(count) * (u64::from(last) + 1);
    if actual > tile_limit {
        return Err(Refusal::Tiles {
            actual,
            permitted: tile_limit,
        });
    }
    let cap_rise = f64::from(last) * axial_step - length;
    let distance = cap_rise.abs();
    if pocket_half_height >= axial_step - tolerance
        || axial_step - distance <= pocket_half_height + tolerance
        || (pocket_half_height - distance).abs() <= tolerance
    {
        return Err(Refusal::RowsAtEnd {
            requested_end_offset: cap_rise,
            pocket_half_height,
        });
    }
    let clips = distance < pocket_half_height - tolerance;
    let last_interior = if clips || cap_rise > 0. {
        last - 1
    } else {
        last
    };
    Ok(EndRows {
        count,
        angular_period,
        axial_step,
        last,
        cap_rise: clips.then_some(cap_rise),
        last_interior,
        pocket_half_height,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use cad_geom::knurl::{Input, Pattern};
    use std::f64::consts::{FRAC_PI_2, PI};

    #[test]
    fn kernel_admission_reports_the_same_clearance_and_tilt_constraints_as_the_editor() {
        let plan = |pattern| {
            Plan::new(Input {
                pattern,
                radius: 30.,
                height: 28.,
                pitch: 1.,
                depth: 0.3,
                angle: FRAC_PI_2,
                helix_angle: Some(PI / 6.),
                offset: 0.,
                length: 28.,
                phase: 0.,
                protected_radius: 0.,
                tolerance: 2e-5,
                max_grooves: MAX_STARTS,
                max_intersections: MAX_TILES,
            })
            .unwrap()
        };
        let raised = Pattern::DiamondRaised;
        assert_eq!(
            admit(raised, plan(raised), [0., 0.], [0., 0., 1.], 2e-5),
            Admission::Ready
        );
        assert!(
            matches!(admit(raised, plan(raised), [0.2, 0.], [0., 0., 1.], 2e-5),
            Admission::Collars { requested: 0.2, minimum } if minimum > 0.5)
        );
        let recessed = Pattern::DiamondRecessed;
        assert_eq!(
            admit(recessed, plan(recessed), [0., 0.], [0., 0., 1.], 2e-5),
            Admission::Ready
        );
        let tilted = std::f64::consts::FRAC_1_SQRT_2;
        assert_eq!(
            admit(
                recessed,
                plan(recessed),
                [0., 0.],
                [tilted, 0., tilted],
                2e-5
            ),
            Admission::Ready
        );
    }

    #[test]
    fn primary_full_and_partial_cylinders_use_one_clipped_row_per_end() {
        for (radius, count) in [(15., 82), (25., 136), (30., 163)] {
            for (offset, length) in [(0., 28.), (3., 20.)] {
                let input = Input {
                    pattern: Pattern::DiamondRecessed,
                    radius,
                    height: 28.,
                    pitch: 1.,
                    depth: 0.3,
                    angle: FRAC_PI_2,
                    helix_angle: Some(PI / 6.),
                    offset,
                    length,
                    phase: 0.,
                    protected_radius: 0.,
                    tolerance: 2e-5,
                    max_grooves: 500,
                    max_intersections: u64::MAX,
                };
                let plan = Plan::new(input).unwrap();
                let admitted = rows(plan, 2e-5, 163, 18_000).unwrap();
                assert_eq!(admitted.count, count);
                assert!(
                    admitted
                        .cap_rise
                        .is_some_and(|rise| rise.abs() < admitted.pocket_half_height)
                );
                assert!(
                    matches!(rows(plan,2e-5,24,18_000),Err(Refusal::Count {actual,permitted:24})if actual==count)
                );
                assert!(matches!(
                    rows(plan, 2e-5, 163, 50),
                    Err(Refusal::Tiles { permitted: 50, .. })
                ));
            }
        }
    }
    #[test]
    fn stock_end_on_clear_land_has_no_clipped_pocket_row() {
        let slope = (PI / 6.).tan();
        let step = PI * 30. / (82. * 2. * slope);
        let length = 14.3 * step;
        let input = Input {
            pattern: Pattern::DiamondRecessed,
            radius: 15.,
            height: length,
            pitch: 1.,
            depth: 0.05,
            angle: FRAC_PI_2,
            helix_angle: Some(PI / 6.),
            offset: 0.,
            length,
            phase: 0.,
            protected_radius: 0.,
            tolerance: 2e-5,
            max_grooves: 500,
            max_intersections: u64::MAX,
        };
        let result = rows(Plan::new(input).unwrap(), 2e-5, 163, 18_000).unwrap();
        assert!(result.cap_rise.is_none());
        assert_eq!(result.last, result.last_interior);
    }
}

/// Compute a point in a radial plane of a local cylindrical frame.
pub fn polar_point(angle: f64, radius: f64, z: f64) -> [f64; 3] {
    super::diagonal::polar(radius, angle, z)
}

/// Qualification envelope for periodic Diamond production.
pub const MAX_STARTS: u32 = 163;
/// Cap on physical crossings and repeated construction cells.
pub const MAX_TILES: u64 = 18_000;
/// Length of analytic stock overlap at a Raised interior end.
pub const COLLAR_OVERLAP: f64 = 0.5;

/// Reason the shared editor and kernel periodic admission did not qualify.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Admission {
    /// The layout can enter the periodic constructor.
    Ready,
    /// A nonzero Raised collar is too short for the exact overlap join.
    Collars {
        /// Shortest requested positive collar, in mm.
        requested: f64,
        /// The collar must be longer than this value, in mm.
        minimum: f64,
    },
    /// The Recessed layout lacks a certified exact stock bounds shortcut.
    TiltedEnd,
    /// The Recessed end row could not be resolved.
    RecessedEnd,
    /// An end crosses a row in an unsupported clipping phase.
    RecessedClipping {
        /// Signed position of the clip relative to the row, in mm.
        offset: f64,
        /// Axial distance from the row center to the pocket tip, in mm.
        half_height: f64,
    },
    /// The Recessed layout exceeds the cell budget.
    RecessedBudget {
        /// Candidate repeated cells.
        requested: u64,
        /// Certified repeated-cell limit.
        limit: u64,
    },
    /// The Raised layout lacks a usable periodic row or separate end clip.
    RepeatedRows,
}

/// Check the constraints imposed by each direct method before allocating topology.
pub fn admit(
    pattern: Pattern,
    plan: Plan,
    collars: [f64; 2],
    axis: [f64; 3],
    tolerance: f64,
) -> Admission {
    let [lo, hi] = plan.band();
    let length = hi - lo;
    match pattern {
        Pattern::DiamondRaised => {
            let minimum = COLLAR_OVERLAP + tolerance;
            if let Some(requested) = collars
                .into_iter()
                .filter(|&length| length != 0.0 && length <= minimum)
                .min_by(f64::total_cmp)
            {
                return Admission::Collars { requested, minimum };
            }
            let layout = plan.families()[0].and_then(|family| {
                periodic_layout::layout(
                    family.count(),
                    plan.crest_radius(),
                    family.slope()?,
                    length,
                    0.0,
                    tolerance,
                    MAX_TILES as u32,
                )
            });
            if layout.is_none() {
                Admission::RepeatedRows
            } else {
                Admission::Ready
            }
        }
        Pattern::DiamondRecessed => {
            let ends = match rows(plan, tolerance, MAX_STARTS, MAX_TILES) {
                Ok(ends) => ends,
                Err(Refusal::RowsAtEnd {
                    requested_end_offset,
                    pocket_half_height,
                }) => {
                    return Admission::RecessedClipping {
                        offset: requested_end_offset,
                        half_height: pocket_half_height,
                    };
                }
                Err(Refusal::Tiles { actual, permitted }) => {
                    return Admission::RecessedBudget {
                        requested: actual,
                        limit: permitted,
                    };
                }
                Err(_) => return Admission::RecessedEnd,
            };
            if collars.into_iter().all(|length| length > tolerance)
                || (axis.into_iter().all(f64::is_finite) && length >= 2.0 * ends.axial_step)
            {
                Admission::Ready
            } else {
                Admission::TiltedEnd
            }
        }
        _ => Admission::RepeatedRows,
    }
}

/// True when an unbroken helix repeat yields support on each lateral box axis.
pub fn axis_aligned(axis: [f64; 3]) -> bool {
    axis.into_iter()
        .filter(|&coordinate| coordinate == 0.0)
        .count()
        == 2
}

impl std::fmt::Display for Admission {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str(match self {
            Self::Ready => "the periodic Diamond layout is admissible",
            Self::Collars { requested, minimum } =>
                return write!(formatter, "the Raised Diamond collar is {requested:.6} mm. It must exceed {minimum:.6} mm or reach the rim"),
            Self::TiltedEnd => "Recessed Diamond needs at least one helical repeat or two uncut collars",
            Self::RecessedEnd => "the Recessed Diamond band needs a resolved pocket repeat",
            Self::RecessedClipping { offset, half_height } =>
                return write!(formatter, "Recessed Diamond cap offset {offset:.6} mm conflicts with pocket half-height {half_height:.6} mm. Adjust the band length, pitch or depth"),
            Self::RecessedBudget { requested, limit } =>
                return write!(formatter, "the Recessed Diamond band needs {requested} repeated pocket cells. The limit is {limit}"),
            Self::RepeatedRows => "the Raised Diamond band needs a complete repeat and end cuts clear of internal seams",
        })
    }
}

/// Final azimuth after applying a screw chart's twist.
pub fn end_phase(phase: f64, twist: f64) -> f64 {
    phase + twist
}
