//! The blend's cross-section: a plane problem of lines and circles.
//!
//! In the plane across an edge the two faces leave the corner `E` along two
//! *traces*, each a straight line or a circle. A fillet is the circle of
//! radius `r` tangent to both on the wedge's side; its centre is where the
//! traces' offsets by `r` meet. Two offset curves can meet twice; the
//! intersection that belongs to the corner is the one the offsets of growing
//! `r` reach continuously from `E`, and it is told from the other by the
//! turning sense of the offsets' tangents there: the two intersections of a
//! line or circle with a circle always have opposite senses, and the sense
//! can only change where they merge, at the largest radius that fits.
//!
//! A chamfer joins the points at given straight-line distances from `E` on
//! the two traces.

use kcore::math::{atan2, sincos};
use kgeom::vec::{Point2, Vec2};

/// Smallest sine between the two offsets where they meet: below it the ball
/// is at the largest radius that fits and the contact is undefined.
const MIN_CROSSING: f64 = 1.0e-6;

/// How a face leaves the corner in the plane of the section.
#[derive(Debug, Clone, Copy)]
pub(super) enum Trace {
    /// Straight, along the unit direction the face leaves in.
    Line,
    /// Along a circle about `center`.
    Circle {
        /// Centre in section coordinates.
        center: Point2,
        /// Radius.
        radius: f64,
        /// Whether leaving the corner runs counter-clockwise.
        ccw: bool,
    },
}

/// A directed segment of the section's outline.
#[derive(Debug, Clone, Copy)]
pub(super) struct Piece {
    pub(super) from: Point2,
    pub(super) to: Point2,
    /// Centre, radius and sense of a circular segment; straight if `None`.
    pub(super) round: Option<(Point2, f64, bool)>,
}

impl Piece {
    /// Angle a circular segment turns through, in `(0, 2π)`.
    pub(super) fn angle(&self) -> f64 {
        match self.round {
            None => 0.0,
            Some((center, _, ccw)) => turned(self.from - center, self.to - center, ccw),
        }
    }

    /// The point a fraction `f` of the way along.
    pub(super) fn at(&self, f: f64) -> Point2 {
        match self.round {
            None => self.from + (self.to - self.from) * f,
            Some((center, _, ccw)) => {
                let angle = self.angle() * if ccw { f } else { -f };
                center + rotated(self.from - center, angle)
            }
        }
    }
}

/// The size of a blend in the section, first face first.
#[derive(Debug, Clone, Copy)]
pub(super) enum Size {
    Radius(f64),
    Distances([f64; 2]),
    /// Distance on the first face and the angle at its end between the
    /// first face's chord and the chamfer.
    Angle(f64, f64),
}

/// A solved section: the outline `E → T₁ → T₂ → E`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Section {
    pub(super) corner: Point2,
    /// The strips on the two faces, each leaving the corner.
    pub(super) strips: [Piece; 2],
    /// The blend, from the first contact to the second.
    pub(super) blend: Piece,
}

impl Section {
    /// Largest distance of an outline point from the corner, up to the
    /// bulge of its arcs.
    pub(super) fn reach(&self) -> f64 {
        self.samples()
            .iter()
            .fold(0.0, |most, p| most.max(p.dist(self.corner)))
    }

    /// Points of the outline: the ends and quarter points of its segments.
    pub(super) fn samples(&self) -> Vec<Point2> {
        let mut out = vec![self.corner];
        for piece in [self.strips[0], self.strips[1], self.blend] {
            out.extend([0.25, 0.5, 0.75, 1.0].map(|f| piece.at(f)));
        }
        out
    }

    /// The outline as a profile, for validation by the generators.
    pub(super) fn profile(&self) -> crate::build::Profile {
        use crate::build::ProfileSegment;
        let segment = |piece: &Piece, backward: bool| {
            let to = if backward { piece.from } else { piece.to };
            match piece.round {
                None => ProfileSegment::Line { to },
                Some((center, _, ccw)) => ProfileSegment::Arc {
                    to,
                    center,
                    ccw: ccw != backward,
                },
            }
        };
        crate::build::Profile {
            outer: vec![
                segment(&self.strips[0], false),
                segment(&self.blend, false),
                segment(&self.strips[1], true),
            ],
            holes: Vec::new(),
        }
    }
}

/// Why a section has no blend of the requested size.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum NoSection {
    /// The size is not finite and positive, or a chamfer's angle does not
    /// lead to the second face.
    Size,
    /// The ball or the chamfer does not reach both faces beside the corner.
    TooLarge,
}

pub(super) fn rotated(v: Vec2, angle: f64) -> Vec2 {
    let (sin, cos) = sincos(angle);
    Vec2::new(v.x * cos - v.y * sin, v.x * sin + v.y * cos)
}

/// Angle in `(0, 2π]` from `a` to `b` turning in the given sense.
fn turned(a: Vec2, b: Vec2, ccw: bool) -> f64 {
    let angle = atan2(a.cross(b), a.dot(b)) * if ccw { 1.0 } else { -1.0 };
    if angle > 0.0 {
        angle
    } else {
        angle + core::f64::consts::TAU
    }
}

/// The offset of a trace by the ball's radius, toward the wedge.
#[derive(Clone, Copy)]
enum Offset {
    Line {
        on: Point2,
        along: Vec2,
    },
    Circle {
        center: Point2,
        radius: f64,
        ccw: bool,
    },
}

impl Offset {
    /// Direction of travel at `p`, away from the corner.
    fn tangent(&self, p: Point2) -> Vec2 {
        match self {
            Offset::Line { along, .. } => *along,
            Offset::Circle {
                center,
                radius,
                ccw,
            } => (p - *center).perp() * (if *ccw { 1.0 } else { -1.0 } / *radius),
        }
    }
}

/// Points common to a line and a circle.
fn line_circle(on: Point2, along: Vec2, center: Point2, radius: f64) -> Vec<Point2> {
    let foot = on + along * (center - on).dot(along);
    let gap = (center - on).cross(along);
    let half = (radius - gap) * (radius + gap);
    if half <= 0.0 {
        return Vec::new();
    }
    let half = half.sqrt();
    vec![foot + along * half, foot - along * half]
}

fn meet(first: Offset, second: Offset) -> Vec<Point2> {
    match (first, second) {
        (Offset::Line { on: a, along: u }, Offset::Line { on: b, along: v }) => {
            vec![a + u * ((b - a).cross(v) / u.cross(v))]
        }
        (Offset::Line { on, along }, Offset::Circle { center, radius, .. })
        | (Offset::Circle { center, radius, .. }, Offset::Line { on, along }) => {
            line_circle(on, along, center, radius)
        }
        (
            Offset::Circle {
                center: a,
                radius: ra,
                ..
            },
            Offset::Circle {
                center: b,
                radius: rb,
                ..
            },
        ) => {
            // The common points lie on the circles' radical line.
            let apart = b - a;
            let distance = apart.norm();
            if distance <= 0.0 {
                return Vec::new();
            }
            let axis = apart / distance;
            let along = 0.5 * (distance + (ra - rb) * (ra + rb) / distance);
            line_circle(a + axis * along, axis.perp(), a, ra)
        }
    }
}

/// The strip of a trace from the corner to `to`, when `to` lies ahead of the
/// corner by less than half a turn.
fn strip(corner: Point2, leave: Vec2, trace: Trace, to: Point2) -> Option<Piece> {
    let piece = Piece {
        from: corner,
        to,
        round: match trace {
            Trace::Line => None,
            Trace::Circle {
                center,
                radius,
                ccw,
            } => Some((center, radius, ccw)),
        },
    };
    let ahead = match trace {
        Trace::Line => (to - corner).dot(leave) > 0.0,
        Trace::Circle { .. } => piece.angle() < core::f64::consts::PI && to.dist(corner) > 0.0,
    };
    ahead.then_some(piece)
}

/// The point of a trace at straight-line distance `d` from the corner.
fn at_distance(corner: Point2, leave: Vec2, trace: Trace, d: f64) -> Option<Point2> {
    match trace {
        Trace::Line => Some(corner + leave * d),
        Trace::Circle {
            center,
            radius,
            ccw,
        } => {
            // Half the turned angle has sine `d / 2ρ`.
            let half = 0.5 * d / radius;
            if half >= 1.0 {
                return None;
            }
            let (cos, sin) = (
                1.0 - 2.0 * half * half,
                2.0 * half * ((1.0 - half) * (1.0 + half)).sqrt(),
            );
            let sin = if ccw { sin } else { -sin };
            let v = corner - center;
            Some(center + Vec2::new(v.x * cos - v.y * sin, v.x * sin + v.y * cos))
        }
    }
}

/// Solve the section at `corner`, where the faces leave along the unit
/// directions `leave` (neither parallel nor opposite) on `traces`.
pub(super) fn solve(
    corner: Point2,
    leave: [Vec2; 2],
    traces: [Trace; 2],
    size: Size,
) -> Result<Section, NoSection> {
    let positive = |value: f64| value.is_finite() && value > 0.0;
    // The wedge lies to the left of the first direction when this is 1.
    let turn = if leave[0].cross(leave[1]) > 0.0 {
        1.0
    } else {
        -1.0
    };
    let (contacts, round) = match size {
        Size::Radius(radius) => {
            if !positive(radius) {
                return Err(NoSection::Size);
            }
            let (contacts, center) = roll(corner, leave, traces, turn, radius)?;
            // At the first contact the blend turns back along the face.
            let back = match traces[0] {
                Trace::Line => -leave[0],
                Trace::Circle {
                    center: middle,
                    ccw,
                    ..
                } => (contacts[0] - middle).perp() * if ccw { -1.0 } else { 1.0 },
            };
            let ccw = (contacts[0] - center).cross(back) > 0.0;
            (contacts, Some((center, radius, ccw)))
        }
        Size::Distances(distances) => {
            let mut contacts = [corner; 2];
            for side in 0..2 {
                if !positive(distances[side]) {
                    return Err(NoSection::Size);
                }
                contacts[side] = at_distance(corner, leave[side], traces[side], distances[side])
                    .ok_or(NoSection::TooLarge)?;
            }
            (contacts, None)
        }
        Size::Angle(distance, angle) => {
            if !positive(distance) || !positive(angle) || angle >= core::f64::consts::PI {
                return Err(NoSection::Size);
            }
            let first =
                at_distance(corner, leave[0], traces[0], distance).ok_or(NoSection::TooLarge)?;
            let ray = rotated((corner - first) / distance, -turn * angle);
            let second = cast(corner, leave[1], traces[1], first, ray).ok_or(NoSection::Size)?;
            ([first, second], None)
        }
    };
    let strips = [0, 1].map(|side| strip(corner, leave[side], traces[side], contacts[side]));
    let [Some(first), Some(second)] = strips else {
        return Err(NoSection::TooLarge);
    };
    Ok(Section {
        corner,
        strips: [first, second],
        blend: Piece {
            from: contacts[0],
            to: contacts[1],
            round,
        },
    })
}

/// Contacts and centre of the ball of `radius` resting on both traces.
fn roll(
    corner: Point2,
    leave: [Vec2; 2],
    traces: [Trace; 2],
    turn: f64,
    radius: f64,
) -> Result<([Point2; 2], Point2), NoSection> {
    let mut offsets = [Offset::Line {
        on: corner,
        along: leave[0],
    }; 2];
    for side in 0..2 {
        // Unit normal of the trace toward the wedge.
        let inward = leave[side].perp() * if side == 0 { turn } else { -turn };
        offsets[side] = match traces[side] {
            Trace::Line => Offset::Line {
                on: corner + inward * radius,
                along: leave[side],
            },
            Trace::Circle {
                center,
                radius: own,
                ccw,
            } => {
                let around = if inward.dot(center - corner) > 0.0 {
                    own - radius
                } else {
                    own + radius
                };
                // A ball as large as the hollow it rests in has no contact.
                if around <= MIN_CROSSING * own {
                    return Err(NoSection::TooLarge);
                }
                Offset::Circle {
                    center,
                    radius: around,
                    ccw,
                }
            }
        };
    }
    let center = meet(offsets[0], offsets[1])
        .into_iter()
        .find(|p| turn * offsets[0].tangent(*p).cross(offsets[1].tangent(*p)) > MIN_CROSSING)
        .ok_or(NoSection::TooLarge)?;
    let contact = |side: usize| match (traces[side], offsets[side]) {
        (
            Trace::Circle {
                center: middle,
                radius: own,
                ..
            },
            Offset::Circle { radius: around, .. },
        ) => middle + (center - middle) * (own / around),
        _ => corner + leave[side] * (center - corner).dot(leave[side]),
    };
    Ok(([contact(0), contact(1)], center))
}

/// Nearest point ahead of the corner where a ray meets a trace.
fn cast(corner: Point2, leave: Vec2, trace: Trace, from: Point2, ray: Vec2) -> Option<Point2> {
    let hits = match trace {
        Trace::Line => {
            let across = ray.cross(leave);
            if across.abs() <= MIN_CROSSING {
                return None;
            }
            vec![from + ray * ((corner - from).cross(leave) / across)]
        }
        Trace::Circle { center, radius, .. } => line_circle(from, ray, center, radius),
    };
    hits.into_iter()
        .filter(|p| (*p - from).dot(ray) > 0.0 && strip(corner, leave, trace, *p).is_some())
        .min_by(|a, b| a.dist(from).total_cmp(&b.dist(from)))
}
