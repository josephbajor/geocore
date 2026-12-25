//! Which pairs of product sweeps need their own separation witness.

use super::*;
use crate::candidates::{BoxIndex, planar_box};

/// One finite cylinder between the two centers of its end circles.
pub(super) type Sweep = (Cylinder, [Point3; 2]);

/// Pairs `(first, second)`, ascending, that are not certainly separated by
/// the plain distance of their axes.
///
/// The pairs left out have parallel axes at a distance of at least
/// `8 r + 4 sqrt(H T)`, for the largest radius `r`, the largest axial offset
/// `H` between two sweeps and the longest sweep `T`. The sweeps are then
/// disjoint, and the witness that discovery would propose for such a pair,
/// the direction `d` between the first centers, always proves it. With axis
/// distance `l` and axial offset `h`, the second sweep projects beyond
/// `l^2 + h^2 - |h| T - e` and the first one before `|h| T + e`, where the
/// radial cover `e` is at most `sqrt(2) l r`. The bound on `l` makes the gap
/// at least `l^2 / 2`. It also keeps `l` above a millionth of every
/// coordinate, so that rounding and the angular resolution within which the
/// centers follow the axis change the gap by a few hundredths of that at most.
pub(super) fn pairs_to_separate(sweeps: &[Sweep]) -> Vec<(usize, usize)> {
    let index = far_apart_index(sweeps);
    (0..sweeps.len())
        .flat_map(|first| {
            let near = match &index {
                Some((index, boxes)) => index.meeting(boxes[first]),
                None => (first + 1..sweeps.len()).collect(),
            };
            near.into_iter()
                .filter(move |&second| second > first)
                .map(move |second| (first, second))
        })
        .collect()
}

/// The axes as points of their common normal plane, with the box around each
/// one outside which another axis is far; `None` unless all are parallel.
fn far_apart_index(sweeps: &[Sweep]) -> Option<(BoxIndex, Vec<kgeom::aabb::Aabb3>)> {
    let (first, _) = sweeps.first()?;
    let frame = first.frame();
    let mut points = Vec::with_capacity(sweeps.len());
    let (mut radius, mut length, mut scale) = (0.0_f64, 0.0_f64, 0.0_f64);
    let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
    for (cylinder, [start, end]) in sweeps {
        let axis = cylinder.frame().z();
        if axis != frame.z() && axis != -frame.z() {
            return None;
        }
        let local = frame.to_local(*start);
        points.push(Point2::new(local.x, local.y));
        radius = radius.max(cylinder.radius());
        length = length.max((*end - *start).norm());
        (low, high) = (low.min(local.z), high.max(local.z));
        for value in [start.x, start.y, start.z, end.x, end.y, end.z] {
            scale = scale.max(value.abs());
        }
    }
    for value in [frame.origin().x, frame.origin().y, frame.origin().z] {
        scale = scale.max(value.abs());
    }
    let reach = (8.0 * radius + 4.0 * ((high - low) * length).sqrt()).max(1.0e-6 * scale) * 1.001;
    if !reach.is_finite() || !(1.0e-50..=1.0e50).contains(&reach) {
        return None;
    }
    let at = points.iter().map(|&point| planar_box(point, point));
    let index = BoxIndex::new(&at.clone().collect::<Vec<_>>());
    Some((index, at.map(|point| point.inflated(reach)).collect()))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every pair left out is proven by the witness discovery would propose,
    /// over radii, lengths, offsets and distances from the origin that span
    /// many magnitudes; and rows of like sweeps do leave most pairs out.
    #[test]
    fn pairs_left_out_are_separated_by_the_witness_between_their_centers() {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut random = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1_u64 << 53) as f64
        };
        let mut left_out = 0;
        for _ in 0..60 {
            let axis = Vec3::new(random() - 0.5, random() - 0.5, random() - 0.5);
            let far =
                Vec3::new(random(), random(), random()) * 2_f64.powi((20.0 * random()) as i32 - 10);
            let base = Frame::from_z(Point3::new(0.0, 0.0, 0.0) + far, axis).unwrap();
            let [spread, radius, length, offset] =
                [0, 1, 2, 3].map(|_| 2_f64.powi((14.0 * random()) as i32 - 10));
            let sweeps = (0..40)
                .map(|_| {
                    let side = if random() < 0.5 { 1.0 } else { -1.0 };
                    let start = base.origin()
                        + base.x() * (spread * random())
                        + base.y() * (spread * random())
                        + base.z() * (offset * random());
                    let frame = Frame::new(start, base.z() * side, base.x()).unwrap();
                    let cylinder = Cylinder::new(frame, radius * (0.01 + random())).unwrap();
                    (
                        cylinder,
                        [start, start + base.z() * (length * random() * side)],
                    )
                })
                .collect::<Vec<_>>();
            let near = pairs_to_separate(&sweeps);
            assert!(near.is_sorted());
            for first in 0..sweeps.len() {
                for second in first + 1..sweeps.len() {
                    if near.binary_search(&(first, second)).is_ok() {
                        continue;
                    }
                    left_out += 1;
                    let origin = sweeps[first].1[0];
                    let direction = sweeps[second].1[0] - origin;
                    let [a, b] = [first, second].map(|index| {
                        let (cylinder, centers) = sweeps[index];
                        projected_sweep_range(cylinder, centers, direction, origin).unwrap()
                    });
                    assert!(a[1] < b[0], "{:?} {:?}", sweeps[first], sweeps[second]);
                }
            }
        }
        assert!(left_out > 1_000, "{left_out}");
    }
}
