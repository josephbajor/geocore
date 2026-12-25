//! Images of an intersection curve under similarity transforms.
//!
//! The image of `a ∩ b` is the intersection of the images, so the image
//! curve is built from the transformed definition: both surfaces and the
//! host's fibration frame are mapped, and the branch is carried over in
//! closed form. No re-intersection takes place and nothing is approximated.
//!
//! Frames map to right-handed frames with the image `z` and `x` axes (the
//! convention of [`crate::transform`]), so under an orientation-reversing
//! map the fiber angle `u` becomes `−u` while the coordinate along a fiber
//! is unchanged. The fiber equation `p cos ψ + q sin ψ = w` only gains a
//! positive factor, so the root sign `σ` stays the same function of the
//! point. With `n` tangency nodes on the branch, `Π 2 sin((u − u_j)/2)`
//! changes sign `n` times:
//!
//! * root: `u_j ↦ −u_j`, `sign ↦ (−1)ⁿ sign`;
//! * loop: `[u₀, u₁] ↦ [−u₁, −u₀]`, and `θ ↦ −θ` (`cos θ` keeps its sign)
//!   for even `n`, `θ ↦ θ + π` (it flips) for odd `n`;
//! * graph: `u ↦ −u` alone.
//!
//! The public parameter is kept by a proper map and negated by a reversing
//! one, as for circles and ellipses; it is an angle or an angle-like
//! variable and never scales.

use kgeom::frame::Frame;

use super::curve::{Branch, Domain, Nodes, SsiCurve};
use super::fiber::Fibers;
use crate::brep::BrepSurface;

/// How a similarity acts on the parts of a curve's definition.
pub(crate) struct Similarity<'a, E> {
    /// Image of a surface.
    pub surface: &'a dyn Fn(&BrepSurface) -> Result<BrepSurface, E>,
    /// Image of a frame: right-handed, with the images of `z` and `x`.
    pub frame: &'a dyn Fn(&Frame) -> Result<Frame, E>,
    /// Image of a positive length.
    pub length: &'a dyn Fn(f64) -> Result<f64, E>,
    /// Whether the map reverses orientation.
    pub reverses: bool,
}

impl SsiCurve {
    /// The image of this curve. Under a reversing map the image runs
    /// backwards: its point at `−t` is the image of the point at `t`.
    pub(crate) fn image<E>(&self, map: &Similarity<'_, E>) -> Result<SsiCurve, E> {
        let fibers = match self.fibers {
            Fibers::Lines { frame, r, sc, l } => Fibers::Lines {
                frame: (map.frame)(&frame)?,
                // Zero marks a cone and has no image length.
                r: if r > 0.0 { (map.length)(r)? } else { r },
                sc,
                l: (map.length)(l)?,
            },
            Fibers::Circles { frame, big, small } => Fibers::Circles {
                frame: (map.frame)(&frame)?,
                big: (map.length)(big)?,
                small: (map.length)(small)?,
            },
        };
        let mut out = SsiCurve {
            host: (map.surface)(&self.host)?,
            cutter: (map.surface)(&self.cutter)?,
            fibers,
            ..*self
        };
        if !map.reverses {
            return Ok(out);
        }
        let negated = |nodes: Nodes| Nodes {
            n: nodes.n,
            u: nodes.u.map(|u| -u),
        };
        // ζ' = −ζ at t' = −t keeps the direction and negates the offset.
        out.off = -self.off;
        out.branch = match self.branch {
            Branch::Root { sign, nodes } => Branch::Root {
                sign: if nodes.n % 2 == 1 { -sign } else { sign },
                nodes: negated(nodes),
            },
            Branch::Loop { u0, u1, nodes } => {
                if nodes.n % 2 == 1 {
                    // θ' = θ + π at t' = −t.
                    out.dir = -self.dir;
                    out.off = self.off + core::f64::consts::PI;
                }
                Branch::Loop {
                    u0: -u1,
                    u1: -u0,
                    nodes: negated(nodes),
                }
            }
            graph @ Branch::Graph { .. } => graph,
        };
        if let Domain::Open { lo, hi } = self.domain {
            out.domain = Domain::Open { lo: -hi, hi: -lo };
        }
        Ok(out)
    }
}
