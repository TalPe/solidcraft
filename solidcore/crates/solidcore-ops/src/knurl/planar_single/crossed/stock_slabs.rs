// SPDX-License-Identifier: Apache-2.0
//! Conforming cells along the exact line trims of a planar stock outline.

use solidcore_record::Vec2;

use super::{Error, Result, invalid};

#[derive(Clone, Copy)]
struct Boundary {
    left: Vec2,
    right: Vec2,
}

impl Boundary {
    fn at(self, x: f64) -> f64 {
        if x == self.left.x {
            self.left.y
        } else if x == self.right.x {
            self.right.y
        } else {
            let t = (x - self.left.x) / (self.right.x - self.left.x);
            self.left.y + t * (self.right.y - self.left.y)
        }
    }
}

pub(super) fn partition(outer: &[Vec2], holes: &[Vec<Vec2>], mut cancelled: impl FnMut() -> bool) -> Result<Vec<Vec<Vec2>>> {
    let mut boundaries = Vec::new();
    let mut stations = Vec::new();
    for contour in std::iter::once(outer).chain(holes.iter().map(Vec::as_slice)) {
        if contour.len() < 3 || contour.iter().any(|point| !point.x.is_finite() || !point.y.is_finite()) {
            return Err(invalid("invalid polygonal stock boundary"));
        }
        for (&a, &b) in contour.iter().zip(contour.iter().cycle().skip(1)) {
            if a == b {
                return Err(invalid("a stock boundary segment has no length"));
            }
            let (left, right) = if a.x <= b.x { (a, b) } else { (b, a) };
            boundaries.push(Boundary { left, right });
            stations.push(a.x);
        }
    }
    stations.sort_by(f64::total_cmp);
    stations.dedup();
    if stations.len().saturating_mul(boundaries.len()) > 16_384 {
        return Err(invalid("too many straight boundary intersections for the direct stock partition"));
    }

    let sections = stations.iter().map(|&x| {
        let mut heights = Vec::new();
        for &edge in &boundaries {
            if edge.left.x == x && edge.right.x == x {
                heights.extend([edge.left.y, edge.right.y]);
            } else if edge.left.x <= x && x <= edge.right.x {
                heights.push(edge.at(x));
            }
        }
        heights.sort_by(f64::total_cmp);
        heights.dedup();
        heights
    }).collect::<Vec<_>>();
    let mut cells = Vec::new();
    for (index, span) in stations.windows(2).enumerate() {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let (left, right) = (span[0], span[1]);
        let center = left + (right - left) * 0.5;
        if !(left < center && center < right) {
            return Err(invalid("stock boundary stations are too close to resolve"));
        }
        let mut crossing = boundaries.iter().copied()
            .filter(|edge| edge.left.x < center && center < edge.right.x)
            .collect::<Vec<_>>();
        crossing.sort_by(|a, b| a.at(center).total_cmp(&b.at(center)));
        if crossing.len() % 2 != 0 || crossing.windows(2).any(|pair| pair[0].at(center) >= pair[1].at(center)) {
            return Err(invalid("the stock outline has coincident or unresolved trimmed boundaries"));
        }
        for interval in crossing.chunks_exact(2) {
            let lower = interval[0];
            let upper = interval[1];
            let [low_left, high_left] = [lower.at(left), upper.at(left)];
            let [low_right, high_right] = [lower.at(right), upper.at(right)];
            if low_left > high_left || low_right > high_right {
                return Err(invalid("a straight stock boundary crosses inside one partition cell"));
            }
            let mut cell = vec![Vec2::new(left, low_left), Vec2::new(right, low_right)];
            let right_wall = sections[index + 1].iter().copied()
                .filter(|y| low_right < *y && *y < high_right);
            cell.extend(right_wall.map(|y| Vec2::new(right, y)));
            if high_right > low_right {
                cell.push(Vec2::new(right, high_right));
            }
            if high_left > low_left {
                cell.push(Vec2::new(left, high_left));
            }
            let left_wall = sections[index].iter().rev().copied()
                .filter(|y| low_left < *y && *y < high_left);
            cell.extend(left_wall.map(|y| Vec2::new(left, y)));
            cells.push(cell);
        }
    }
    if cells.is_empty() {
        return Err(invalid("the straight stock boundary has no interior cells"));
    }
    Ok(cells)
}
