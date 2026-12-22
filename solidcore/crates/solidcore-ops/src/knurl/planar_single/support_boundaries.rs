//! Extract boundary loops from planar cells sharing one analytical support.

use solidcore_record::Vec2;
use std::collections::{BTreeMap, BTreeSet};

pub struct Region {
    pub outer: Vec<u32>,
    pub holes: Vec<Vec<u32>>,
}

fn signed_area(cycle: &[u32], position: &impl Fn(u32) -> Option<Vec2>) -> Option<f64> {
    let mut twice = 0.;
    for (&a, &b) in cycle.iter().zip(cycle.iter().cycle().skip(1)) {
        let [a, b] = [position(a)?, position(b)?];
        twice += a.x * b.y - a.y * b.x;
    }
    Some(0.5 * twice)
}

fn strictly_contains(cycle: &[u32], point: Vec2, position: &impl Fn(u32) -> Option<Vec2>) -> Option<bool> {
    let mut inside = false;
    for (&a, &b) in cycle.iter().zip(cycle.iter().cycle().skip(1)) {
        let [a, b] = [position(a)?, position(b)?];
        if (a.y <= point.y) != (b.y <= point.y) {
            let boundary = a.x + (b.x - a.x) * (point.y - a.y) / (b.y - a.y);
            if point.x == boundary {
                return None;
            }
            if point.x < boundary {
                inside = !inside;
            }
        }
    }
    Some(inside)
}

/// Cancel oppositely oriented shared edges and assemble the unchanged exterior
/// boundaries. Retain the original cells when a support boundary is ambiguous.
pub fn coalesce(cells: &[Vec<u32>], position: impl Fn(u32) -> Option<Vec2>) -> Option<Vec<Region>> {
    let mut boundary = BTreeSet::new();
    for cycle in cells {
        for (&a, &b) in cycle.iter().zip(cycle.iter().cycle().skip(1)) {
            if a == b || (!boundary.remove(&[b, a]) && !boundary.insert([a, b])) {
                return None;
            }
        }
    }
    let mut next = BTreeMap::new();
    let mut seen = BTreeSet::new();
    for [a, b] in boundary {
        if next.insert(a, b).is_some() || !seen.insert(b) {
            return None;
        }
    }
    let mut regions = Vec::new();
    let mut holes = Vec::new();
    while let Some((start, first)) = next.pop_first() {
        let mut cycle = vec![start];
        let mut at = first;
        while at != start {
            cycle.push(at);
            at = next.remove(&at)?;
        }
        let area = signed_area(&cycle, &position)?;
        if !(area.is_finite() && area != 0.) || cycle.len() < 3 {
            return None;
        }
        if area > 0. {
            regions.push(Region { outer: cycle, holes: Vec::new() });
        } else {
            holes.push(cycle);
        }
    }
    for hole in holes {
        let first = position(*hole.first()?)?;
        let mut found = None;
        for (index, region) in regions.iter().enumerate() {
            if strictly_contains(&region.outer, first, &position)? && found.replace(index).is_some() {
                return None;
            }
        }
        regions.get_mut(found?)?.holes.push(hole);
    }
    (!regions.is_empty()).then_some(regions)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coalesces_a_square_ring_and_retains_its_hole() {
        let cells = vec![vec![0, 1, 5, 4], vec![1, 2, 6, 5], vec![2, 3, 7, 6], vec![3, 0, 4, 7]];
        let coordinates = [[-2., -2.], [2., -2.], [2., 2.], [-2., 2.], [-1., -1.], [1., -1.], [1., 1.], [-1., 1.]];
        let shape = coalesce(&cells, |id| coordinates.get(id as usize).map(|&[x, y]| Vec2::new(x, y))).unwrap();
        assert_eq!(shape.len(), 1);
        assert_eq!(shape[0].outer, [0, 1, 2, 3]);
        assert_eq!(shape[0].holes, vec![vec![4, 7, 6, 5]]);
    }
}
