// SPDX-License-Identifier: Apache-2.0
//! Periodic row layout for the exact cylindrical Diamond tile builder.

/// One axial seed, repeated rows, and optional independent end cuts.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Layout {
    /// Local wedge stock spans this half-open interval before clipping.
    pub seed: [f64; 2],
    /// Optional end rows and their translation into the band.
    pub leading: Option<Clip>,
    /// The upper cut of the final axial repeat.
    pub trailing: Option<Clip>,
    /// Whole seed rows, inclusive range of their first and last translations.
    pub whole: WholeRows,
    /// Number of times the wedge is rotated about the cylinder.
    pub sectors: u32,
    /// Angle between adjacent sectors, in radians.
    pub angular_step: f64,
}

/// A seed clipped in its own coordinates and then placed axially.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Clip {
    /// Seed-space axial cut plane, in mm.
    pub plane: f64,
    /// Axial translation from the seed into the finished band, in mm.
    pub shift: f64,
    /// Whether to keep the part above the cut station.
    pub keep_upper: bool,
}

/// Complete seed rows between the clipped ends.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WholeRows {
    /// Number of complete axial repeats.
    pub count: u32,
    /// Translation of the first seed, in mm.
    pub first: f64,
    /// Axial distance between repeated seeds, in mm.
    pub period: f64,
}

impl WholeRows {
    /// Axial translations that suffice for world-aligned support of repeated rows.
    pub fn extreme_shifts(self) -> [f64; 2] {
        [self.first, self.first + f64::from(self.count.saturating_sub(1)) * self.period]
    }
}

/// Lay out closed seed rows and independent end cuts within the tile budget.
pub fn layout(sectors: u32, radius: f64, slope: f64, height: f64, phase_rows: f64, tolerance: f64, max_tiles: u32) -> Option<Layout> {
    if sectors < 3
        || ![radius, slope, height, phase_rows, tolerance].into_iter().all(f64::is_finite)
        || radius <= 0.
        || slope == 0.
        || tolerance <= 0.
        || !(0.0..1.0).contains(&phase_rows)
    {
        return None;
    }
    let angular_step = std::f64::consts::TAU / f64::from(sectors);
    let period = angular_step * radius / slope.abs();
    if !period.is_finite() || period <= 4.0 * tolerance {
        return None;
    }
    let lead = phase_rows * period;
    let available = height - lead;
    let exact_count = available / period;
    let rows = exact_count.floor();
    if rows < 1.0 || rows > f64::from(max_tiles / sectors) {
        return None;
    }
    let count = rows as u32;
    let seed = [period + lead, 2.0 * period + lead];
    let remainder = available - rows * period;
    // Do not snap either physical termination to a sewing plane. Ask the
    // caller for another tile phase if a cut is too close to an interface.
    if (0.0 < lead && lead <= tolerance) || (0.0 < remainder && (remainder <= tolerance || period - remainder <= tolerance)) {
        return None;
    }
    let leading = (lead > tolerance).then_some(Clip { plane: 2.0 * period, shift: -2.0 * period, keep_upper: true });
    let trailing = (remainder > tolerance).then_some(Clip { plane: seed[0] + remainder, shift: lead + rows * period - seed[0], keep_upper: false });
    let tiles = count.checked_add(u32::from(leading.is_some()) + u32::from(trailing.is_some()))?.checked_mul(sectors)?;
    if tiles > max_tiles {
        return None;
    }
    Some(Layout { seed, leading, trailing, whole: WholeRows { count, first: lead - seed[0], period }, sectors, angular_step })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn certified_layout_covers_band_with_shared_stations() {
        for count in [82, 136, 163] {
            for height in [20., 28.] {
                for spin in [0., 0.25] {
                    let layout = layout(count, 30., 0.5773502691896257, height, spin, 2e-5, 18_000).unwrap();
                    let [first, last] = layout.whole.extreme_shifts();
                    let bottom = layout.seed[0] + first;
                    let top = layout.seed[1] + last;
                    let near = |a: f64, b: f64| assert!((a - b).abs() < 1e-10, "{a}, {b}");
                    if let Some(clip) = layout.leading {
                        near(clip.plane + clip.shift, 0.);
                        near(layout.seed[1] + clip.shift, bottom);
                    } else {
                        near(bottom, 0.);
                    }
                    if let Some(clip) = layout.trailing {
                        near(layout.seed[0] + clip.shift, top);
                        near(clip.plane + clip.shift, height);
                    } else {
                        near(top, height);
                    }
                }
            }
        }
        assert!(layout(500, 30., 0.57735, 300., 0., 2e-5, 18_000).is_none());
    }

    #[test]
    fn only_first_and_last_middle_tile_can_extremize_a_coordinate() {
        let rows = WholeRows { count: 19, first: -2., period: 1.87 };
        for component in [-0.61, 0., 0.72] {
            let support = |shifts: [f64; 2]| shifts.map(|z| z * component);
            let [a, b] = support(rows.extreme_shifts());
            for i in 0..rows.count {
                let z = rows.first + f64::from(i) * rows.period;
                assert!(a.min(b) - 1e-12 <= z * component && z * component <= a.max(b) + 1e-12);
            }
        }
    }
}
