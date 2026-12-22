// SPDX-License-Identifier: Apache-2.0
//! Reserved native profile identifiers for dense Diamond constructions.

const MAX_TILES: u32 = 18_000;
const MAX_STARTS: u32 = 500;
const RAISED_ROLES: u32 = 17;
const RECESSED_ROLES: u32 = 6;
const RAISED_FIRST: u32 = 4_080_000_000;
const RECESSED_FIRST: u32 = RAISED_FIRST + RAISED_ROLES * MAX_TILES * MAX_STARTS;

#[derive(Clone, Copy)]
pub enum Polarity {
    Raised,
    Recessed,
}

/// A role identifies regular analytic flank or termination ancestry within
/// the template. The accepted canonical face ordinal alone is insufficient.
pub fn profile(polarity: Polarity, starts: u32, row: u32, sector: u32, role: u32) -> Option<u32> {
    let (first, stride) = match polarity {
        Polarity::Raised => (RAISED_FIRST, RAISED_ROLES),
        Polarity::Recessed => (RECESSED_FIRST, RECESSED_ROLES),
    };
    if !(3..=MAX_STARTS).contains(&starts) || sector >= starts || role >= stride {
        return None;
    }
    let tile = row.checked_mul(starts)?.checked_add(sector)?;
    if tile >= MAX_TILES {
        return None;
    }
    first.checked_add(stride * MAX_TILES * (starts - 1))?.checked_add(tile * stride + role)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_families_fit_in_the_native_field_without_overlap() {
        let mut previous = 4_078_435_455;
        for (polarity, roles) in [(Polarity::Raised, RAISED_ROLES), (Polarity::Recessed, RECESSED_ROLES)] {
            for starts in 3..=500 {
                let first = profile(polarity, starts, 0, 0, 0).unwrap();
                let last = profile(polarity, starts, (MAX_TILES - 1) / starts, (MAX_TILES - 1) % starts, roles - 1).unwrap();
                assert!(first > previous);
                assert_eq!(last - first + 1, MAX_TILES * roles);
                previous = last;
            }
        }
        assert!(profile(Polarity::Recessed, 500, u32::MAX, 0, 0).is_none());
        assert!(profile(Polarity::Raised, 82, 0, 0, RAISED_ROLES).is_none());
    }
}
