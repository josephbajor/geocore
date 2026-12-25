//! A box hierarchy over the faces of a solid, for rays.

use super::index::FaceData;
use kgeom::aabb::Aabb3;
use kgeom::vec::Vec3;

/// Faces per leaf.
const LEAF: usize = 4;

/// Slack added to a face's box so that a ray admitted by
/// [`super::index::Inquiry::pass`] for the face, whose margin grows with the
/// box, meets the box.
pub(super) fn slack(b: &Aabb3) -> f64 {
    2.1 * margin(b)
}

/// How far beyond a face's box its contacts with a ray are searched.
pub(super) fn margin(b: &Aabb3) -> f64 {
    1e-6 + 0.02 * (b.max - b.min).norm()
}

#[derive(Debug, Clone)]
struct Node {
    bbox: Aabb3,
    /// First entry of `order`, or the index of the second child; the first
    /// child follows its parent.
    at: usize,
    /// Entries of a leaf, zero for an inner node.
    count: usize,
}

/// The hierarchy.
#[derive(Debug, Clone, Default)]
pub(super) struct FaceTree {
    nodes: Vec<Node>,
    order: Vec<usize>,
}

impl FaceTree {
    pub(super) fn new(faces: &[FaceData]) -> FaceTree {
        let boxes: Vec<Aabb3> = faces
            .iter()
            .map(|f| f.bbox.inflated(slack(&f.bbox)))
            .collect();
        let mut tree = FaceTree {
            nodes: Vec::new(),
            order: (0..faces.len()).collect(),
        };
        // Ranges still to split, with the parent whose second child they are.
        let mut stack = vec![(0, faces.len(), None)];
        while let Some((from, to, parent)) = stack.pop() {
            let index = tree.nodes.len();
            if let Some(parent) = parent {
                let parent: &mut Node = &mut tree.nodes[parent];
                parent.at = index;
            }
            let part = &mut tree.order[from..to];
            let bbox = part.iter().fold(Aabb3::empty(), |b, &f| b.union(boxes[f]));
            if part.len() <= LEAF {
                tree.nodes.push(Node {
                    bbox,
                    at: from,
                    count: part.len(),
                });
                continue;
            }
            let size = (bbox.max - bbox.min).to_array();
            let axis = (0..3).fold(0, |a, k| if size[k] > size[a] { k } else { a });
            let key = |f: usize| boxes[f].min.to_array()[axis] + boxes[f].max.to_array()[axis];
            part.sort_by(|&a, &b| key(a).total_cmp(&key(b)).then(a.cmp(&b)));
            let middle = from.midpoint(to);
            tree.nodes.push(Node {
                bbox,
                at: 0,
                count: 0,
            });
            stack.push((middle, to, Some(index)));
            stack.push((from, middle, None));
        }
        tree
    }

    /// Faces whose boxes the ray `o + t·d`, `t ≥ from`, meets, in index
    /// order.
    pub(super) fn along(&self, o: Vec3, d: Vec3, from: f64) -> Vec<usize> {
        let mut out = Vec::new();
        let mut stack = vec![0];
        while let Some(k) = stack.pop() {
            let Some(node) = self.nodes.get(k) else {
                continue;
            };
            if !meets(&node.bbox, o, d, from) {
                continue;
            }
            if node.count == 0 {
                stack.extend([node.at, k + 1]);
            } else {
                out.extend(&self.order[node.at..node.at + node.count]);
            }
        }
        out.sort_unstable();
        out
    }
}

fn meets(b: &Aabb3, o: Vec3, d: Vec3, from: f64) -> bool {
    let (lo, hi) = (b.min.to_array(), b.max.to_array());
    let (o, d) = (o.to_array(), d.to_array());
    let (mut t0, mut t1) = (from, f64::INFINITY);
    for k in 0..3 {
        if d[k].abs() < 1e-300 {
            if o[k] < lo[k] || o[k] > hi[k] {
                return false;
            }
        } else {
            let (a, b) = ((lo[k] - o[k]) / d[k], (hi[k] - o[k]) / d[k]);
            t0 = t0.max(a.min(b));
            t1 = t1.min(a.max(b));
        }
    }
    // Rounding, and hits a little before the start.
    t0 <= t1 + 1e-6 + 1e-12 * t0.abs()
}
