//! Points within a radius of each other, by a hashed grid.

use std::collections::HashMap;

use kgeom::vec::Point3;

use crate::numeric::point_distance;

/// Groups of points linked by certified nearness.
#[derive(Debug, Clone, Default)]
pub(super) struct Clusters {
    /// Group of every point; groups are numbered by their first point.
    pub of: Vec<usize>,
    /// Mean of each group's points.
    pub points: Vec<Point3>,
}

/// Cells are this many radii wide, so most points look into one cell only.
const CELL: f64 = 8.0;

pub(super) fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

/// Join two sets; the smaller root stays. False when already one.
pub(super) fn union(parent: &mut [usize], a: usize, b: usize) -> bool {
    let (a, b) = (root(parent, a), root(parent, b));
    parent[a.max(b)] = a.min(b);
    a != b
}

/// Link every two points whose distance is certified at most `radius`.
///
/// Hash tables are only looked up, never iterated, so the result depends on
/// the input order alone.
pub(super) fn cluster(points: &[Point3], radius: f64) -> Clusters {
    // Equal points first: a vertex shared by many faces costs one lookup.
    let mut seen: HashMap<[u64; 3], usize> = HashMap::with_capacity(points.len());
    let mut distinct: Vec<Point3> = Vec::new();
    let copy: Vec<usize> = points
        .iter()
        .map(|p| {
            *seen
                .entry(p.to_array().map(|c| (c + 0.0).to_bits()))
                .or_insert_with(|| {
                    distinct.push(*p);
                    distinct.len() - 1
                })
        })
        .collect();
    let size = CELL * radius;
    let cell = |c: f64| (c / size).floor() as i64;
    let mut grid: HashMap<[i64; 3], Vec<usize>> = HashMap::with_capacity(distinct.len());
    let mut parent: Vec<usize> = (0..distinct.len()).collect();
    for (i, p) in distinct.iter().enumerate() {
        let c = p.to_array();
        let reach = 1.01 * radius;
        let lo = c.map(|x| cell(x - reach));
        let hi = c.map(|x| cell(x + reach));
        for x in lo[0]..=hi[0] {
            for y in lo[1]..=hi[1] {
                for z in lo[2]..=hi[2] {
                    for &j in grid.get(&[x, y, z]).map_or(&[][..], Vec::as_slice) {
                        if point_distance(*p, distinct[j]).hi() <= radius {
                            union(&mut parent, i, j);
                        }
                    }
                }
            }
        }
        grid.entry(c.map(cell)).or_default().push(i);
    }
    let mut number = vec![usize::MAX; distinct.len()];
    let mut sums: Vec<(Point3, f64)> = Vec::new();
    let of = copy
        .iter()
        .map(|&i| {
            let r = root(&mut parent, i);
            if number[r] == usize::MAX {
                number[r] = sums.len();
                sums.push((distinct[i], 0.0));
            }
            // Offsets from the first point keep the mean of equal points
            // exact.
            number[r]
        })
        .collect::<Vec<_>>();
    let mut offsets = vec![Point3::new(0.0, 0.0, 0.0); sums.len()];
    for (p, &g) in points.iter().zip(&of) {
        offsets[g] += *p - sums[g].0;
        sums[g].1 += 1.0;
    }
    let points = sums
        .iter()
        .zip(&offsets)
        .map(|((first, n), offset)| *first + *offset / *n)
        .collect();
    Clusters { of, points }
}
