//! The operation-chain recipe language: one text line per step.
//!
//! A recipe acts on one current solid (possibly of several lumps). Numbers
//! are in model units, angles in radians; `FR` is nine numbers, origin, z
//! axis and x hint, as in `scripts/oracle/occt/csg_cases.py`.
//!
//! ```text
//! recipe NAME
//! base SOLID                      start from a solid
//! unite SOLID | subtract SOLID | intersect SOLID
//! tools unite|subtract SOLID ; SOLID ; ..   all tools in one operation
//! fillet R EDGES                  | chamfer D EDGES
//! chamfer2 D E x y z EDGES        D on the face through the point, E on the
//!                                 other
//! chamferangle D A x y z EDGES    D on that face, inclined to it by A
//! shell in|out T FACES            hollow, FACES open (none: closed cavity)
//! offset D FACES                  move faces outward by D
//! draft A px py pz ox oy oz FACES pull p, neutral plane through o
//! move tx ty tz FACES             translate faces
//! delete FACES                    remove faces and heal the gap
//! reimport                        write STEP, read it back, go on with that
//! mirror px py pz nx ny nz keep|unite
//! scale cx cy cz F
//! copy tx ty tz px py pz ax ay az ANGLE   rotate about a line, then move
//! linear unite|subtract dx dy dz SPACING COUNT SOLID
//! circular unite|subtract px py pz ax ay az STEP COUNT SOLID
//! refuse STEP                     STEP must be refused; never advances
//! pending STEP                    valid, but refused today: to be reported
//!                                 when the kernel learns it
//! undo                            back to the state before the last commit
//! end
//! ```
//!
//! `SOLID` is one of
//!
//! ```text
//! block FR dx dy dz (centred) | cylinder FR r h | cone FR r0 r1 h
//! sphere FR r | torus FR major minor
//! extrude FR height PROFILE
//! extrude2 FR up down ANGLE through|split PROFILE   heights on both sides of
//!                       the profile plane, sides leaning by ANGLE (0: none)
//! wall FR height out in PROFILE   only a wall along the outline
//! grown FR height D PROFILE       the profile offset by D, corners rounded
//! revolve FR ax ay bx by ANGLE PROFILE     axis a to b; ANGLE 0: whole turn
//! sweep FR N PIECE*N PROFILE               PIECE: l LENGTH | a R ANGLE tx ty
//! ```
//!
//! and `PROFILE` is loops separated by `|` (outer first) of segments
//! `L x y`, `A x y cx cy ccw` (ccw 0 or 1) or a lone `C cx cy r`; a loop
//! starts where its last segment ends.
//!
//! Entities are chosen by geometry, so that two kernels resolve them alike.
//! `EDGES` is any sequence of `at x y z` (edges through the point),
//! `box x0 y0 z0 x1 y1 z1` (edges whose midpoint, or centre for a whole
//! circle, lies in the box) and `dir x y z` (straight edges parallel to the
//! direction). `FACES` is any sequence of `at x y z` (the face through the
//! point) and `plane x y z` (planar faces with that outward normal).

use kernel::{
    BooleanOperation, DraftPlane, ExtrudeDraft, Frame, PlanarRegion, Point2, Point3, RegionSegment,
    RevolveExtent, SweepPathSegment, Vec3,
};

/// A solid given by its construction.
#[derive(Debug, Clone)]
pub enum Solid {
    /// Block centred on the frame origin.
    Block(Frame, [f64; 3]),
    /// Radius and height.
    Cylinder(Frame, f64, f64),
    /// Base radius, top radius, height.
    Cone(Frame, f64, f64, f64),
    /// Radius.
    Sphere(Frame, f64),
    /// Major and minor radius.
    Torus(Frame, f64, f64),
    /// Region extruded along the frame's z axis.
    Extrude(Frame, PlanarRegion, f64),
    /// Heights above and below the region's plane, and the sides' draft.
    ExtrudeBoth(Frame, PlanarRegion, [f64; 2], Option<ExtrudeDraft>),
    /// Height, and the wall's reach out of and into the region.
    Wall(Frame, PlanarRegion, f64, [f64; 2]),
    /// Height, and the distance by which the region is offset first.
    Grown(Frame, PlanarRegion, f64, f64),
    /// Region revolved about an axis in its plane.
    Revolve(Frame, PlanarRegion, [Point2; 2], RevolveExtent),
    /// Region swept along a path.
    Sweep(Frame, PlanarRegion, Vec<SweepPathSegment>),
}

/// Geometric choice of edges or faces.
#[derive(Debug, Clone, Copy)]
pub enum Selector {
    /// The entities through a point.
    At(Point3),
    /// Edges whose midpoint (centre, for a whole circle) is in a box.
    Box(Point3, Point3),
    /// Straight edges parallel to a direction.
    Direction(Vec3),
    /// Planar faces with an outward normal.
    Plane(Vec3),
}

/// One operation on the current solid.
#[derive(Debug, Clone)]
pub enum Operation {
    /// Replace the current solid.
    Base(Solid),
    /// Boolean with a tool.
    Boolean(BooleanOperation, Solid),
    /// Boolean with several tools at once.
    Tools(BooleanOperation, Vec<Solid>),
    /// Fillet radius.
    Fillet(f64, Vec<Selector>),
    /// Chamfer distance.
    Chamfer(f64, Vec<Selector>),
    /// Chamfer by distances on the face through the point and on the other.
    ChamferDistances([f64; 2], Point3, Vec<Selector>),
    /// Chamfer by distance on the face through the point and angle to it.
    ChamferAngle(f64, f64, Point3, Vec<Selector>),
    /// Hollow; `true` puts the walls outside.
    Shell(bool, f64, Vec<Selector>),
    /// Move faces along their normals.
    Offset(f64, Vec<Selector>),
    /// Angle, pull direction, point of the neutral plane.
    Draft(f64, Vec3, Point3, Vec<Selector>),
    /// Translate faces.
    Move(Vec3, Vec<Selector>),
    /// Remove faces, the ones around them closing the gap.
    Delete(Vec<Selector>),
    /// Export to STEP and continue with what is read back.
    Reimport,
    /// Reflect; `true` unites the image with the original.
    Mirror(Point3, Vec3, bool),
    /// Uniform scale about a centre.
    Scale(Point3, f64),
    /// Rotation about a line, then translation.
    Copy(Vec3, Point3, Vec3, f64),
    /// Boolean with a row of tools.
    Linear(BooleanOperation, Vec3, f64, usize, Solid),
    /// Boolean with a ring of tools.
    Circular(BooleanOperation, Point3, Vec3, f64, usize, Solid),
}

/// What a step is expected to do.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Expectation {
    /// Agree with the reference, or be refused.
    Any,
    /// Be refused: there is no valid result.
    Refusal,
    /// Be refused today, although a valid result exists.
    Pending,
}

/// One line of a recipe.
#[derive(Debug, Clone)]
pub enum Line {
    /// Start a recipe.
    Recipe(String),
    /// An operation and what is expected of it.
    Step(Box<Operation>, Expectation),
    /// Return to the state before the last committed step.
    Undo,
    /// Finish the recipe.
    End,
}

struct Words<'a> {
    words: std::iter::Peekable<std::str::SplitWhitespace<'a>>,
}

type Parsed<T> = Result<T, String>;

impl<'a> Words<'a> {
    fn word(&mut self) -> Parsed<&'a str> {
        self.words
            .next()
            .ok_or_else(|| "line ends too early".into())
    }

    fn number(&mut self) -> Parsed<f64> {
        let word = self.word()?;
        word.parse()
            .map_err(|_| format!("expected a number, found {word}"))
    }

    fn count(&mut self) -> Parsed<usize> {
        let word = self.word()?;
        word.parse()
            .map_err(|_| format!("expected a count, found {word}"))
    }

    fn vector(&mut self) -> Parsed<Vec3> {
        Ok(Vec3::new(self.number()?, self.number()?, self.number()?))
    }

    fn point2(&mut self) -> Parsed<Point2> {
        Ok(Point2::new(self.number()?, self.number()?))
    }

    fn frame(&mut self) -> Parsed<Frame> {
        let (origin, z, x) = (self.vector()?, self.vector()?, self.vector()?);
        Frame::new(origin, z, x).map_err(|error| format!("bad frame: {error}"))
    }

    fn operator(&mut self) -> Parsed<BooleanOperation> {
        match self.word()? {
            "unite" => Ok(BooleanOperation::Unite),
            "subtract" => Ok(BooleanOperation::Subtract),
            "intersect" => Ok(BooleanOperation::Intersect),
            other => Err(format!("expected a Boolean, found {other}")),
        }
    }

    fn profile(&mut self) -> Parsed<PlanarRegion> {
        let mut loops = vec![Vec::new()];
        // A `;` ends the solid and is left for the caller.
        while let Some(word) = self.words.next_if(|word| *word != ";") {
            let segment = match word {
                "|" => {
                    loops.push(Vec::new());
                    continue;
                }
                "L" => RegionSegment::Line { to: self.point2()? },
                "A" => RegionSegment::Arc {
                    to: self.point2()?,
                    center: self.point2()?,
                    ccw: self.count()? != 0,
                },
                "C" => RegionSegment::Circle {
                    center: self.point2()?,
                    radius: self.number()?,
                },
                other => return Err(format!("unknown profile segment {other}")),
            };
            if let Some(current) = loops.last_mut() {
                current.push(segment);
            }
        }
        let mut loops = loops.into_iter();
        let mut region = PlanarRegion::new(loops.next().unwrap_or_default());
        for hole in loops {
            region = region.with_hole(hole);
        }
        Ok(region)
    }

    fn solid(&mut self) -> Parsed<Solid> {
        let kind = self.word()?;
        let frame = self.frame()?;
        Ok(match kind {
            "block" => Solid::Block(frame, self.vector()?.to_array()),
            "cylinder" => Solid::Cylinder(frame, self.number()?, self.number()?),
            "cone" => Solid::Cone(frame, self.number()?, self.number()?, self.number()?),
            "sphere" => Solid::Sphere(frame, self.number()?),
            "torus" => Solid::Torus(frame, self.number()?, self.number()?),
            "extrude" => {
                let height = self.number()?;
                Solid::Extrude(frame, self.profile()?, height)
            }
            "extrude2" => {
                let heights = [self.number()?, self.number()?];
                let angle = self.number()?;
                let plane = match self.word()? {
                    "through" => DraftPlane::Through,
                    "split" => DraftPlane::Split,
                    other => return Err(format!("expected through or split, found {other}")),
                };
                let draft = (angle != 0.0).then_some(ExtrudeDraft { angle, plane });
                Solid::ExtrudeBoth(frame, self.profile()?, heights, draft)
            }
            "wall" => {
                let (height, reach) = (self.number()?, [self.number()?, self.number()?]);
                Solid::Wall(frame, self.profile()?, height, reach)
            }
            "grown" => {
                let (height, distance) = (self.number()?, self.number()?);
                Solid::Grown(frame, self.profile()?, height, distance)
            }
            "revolve" => {
                let axis = [self.point2()?, self.point2()?];
                let angle = self.number()?;
                let extent = if angle == 0.0 {
                    RevolveExtent::Full
                } else {
                    RevolveExtent::Angle(angle)
                };
                Solid::Revolve(frame, self.profile()?, axis, extent)
            }
            "sweep" => {
                let count = self.count()?;
                let mut path = Vec::new();
                for _ in 0..count {
                    path.push(match self.word()? {
                        "l" => SweepPathSegment::Line {
                            length: self.number()?,
                        },
                        "a" => SweepPathSegment::Arc {
                            radius: self.number()?,
                            angle: self.number()?,
                            toward: self.point2()?,
                        },
                        other => return Err(format!("unknown path piece {other}")),
                    });
                }
                Solid::Sweep(frame, self.profile()?, path)
            }
            other => return Err(format!("unknown solid {other}")),
        })
    }

    fn selectors(&mut self) -> Parsed<Vec<Selector>> {
        let mut selectors = Vec::new();
        while let Some(word) = self.words.next() {
            selectors.push(match word {
                "at" => Selector::At(self.vector()?),
                "box" => Selector::Box(self.vector()?, self.vector()?),
                "dir" => Selector::Direction(self.vector()?),
                "plane" => Selector::Plane(self.vector()?),
                other => return Err(format!("unknown selector {other}")),
            });
        }
        Ok(selectors)
    }

    fn operation(&mut self) -> Parsed<Operation> {
        Ok(match self.word()? {
            "base" => Operation::Base(self.solid()?),
            "unite" => Operation::Boolean(BooleanOperation::Unite, self.solid()?),
            "subtract" => Operation::Boolean(BooleanOperation::Subtract, self.solid()?),
            "intersect" => Operation::Boolean(BooleanOperation::Intersect, self.solid()?),
            "tools" => {
                let operator = self.operator()?;
                let mut tools = vec![self.solid()?];
                while self.words.next_if_eq(&";").is_some() {
                    tools.push(self.solid()?);
                }
                Operation::Tools(operator, tools)
            }
            "chamfer2" => Operation::ChamferDistances(
                [self.number()?, self.number()?],
                self.vector()?,
                self.selectors()?,
            ),
            "chamferangle" => Operation::ChamferAngle(
                self.number()?,
                self.number()?,
                self.vector()?,
                self.selectors()?,
            ),
            "fillet" => Operation::Fillet(self.number()?, self.selectors()?),
            "chamfer" => Operation::Chamfer(self.number()?, self.selectors()?),
            "shell" => {
                let outward = match self.word()? {
                    "in" => false,
                    "out" => true,
                    other => return Err(format!("expected in or out, found {other}")),
                };
                Operation::Shell(outward, self.number()?, self.selectors()?)
            }
            "offset" => Operation::Offset(self.number()?, self.selectors()?),
            "draft" => Operation::Draft(
                self.number()?,
                self.vector()?,
                self.vector()?,
                self.selectors()?,
            ),
            "move" => Operation::Move(self.vector()?, self.selectors()?),
            "delete" => Operation::Delete(self.selectors()?),
            "reimport" => Operation::Reimport,
            "mirror" => {
                let (point, normal) = (self.vector()?, self.vector()?);
                let unite = match self.word()? {
                    "keep" => false,
                    "unite" => true,
                    other => return Err(format!("expected keep or unite, found {other}")),
                };
                Operation::Mirror(point, normal, unite)
            }
            "scale" => Operation::Scale(self.vector()?, self.number()?),
            "copy" => Operation::Copy(
                self.vector()?,
                self.vector()?,
                self.vector()?,
                self.number()?,
            ),
            "linear" => Operation::Linear(
                self.operator()?,
                self.vector()?,
                self.number()?,
                self.count()?,
                self.solid()?,
            ),
            "circular" => Operation::Circular(
                self.operator()?,
                self.vector()?,
                self.vector()?,
                self.number()?,
                self.count()?,
                self.solid()?,
            ),
            other => return Err(format!("unknown step {other}")),
        })
    }
}

/// Parse one line; `None` for blank lines and comments.
pub fn parse_line(text: &str) -> Result<Option<Line>, String> {
    let text = text.split('#').next().unwrap_or("");
    let mut words = Words {
        words: text.split_whitespace().peekable(),
    };
    let line = match words.words.peek().copied() {
        None => return Ok(None),
        Some("recipe") => {
            words.word()?;
            Line::Recipe(words.word()?.to_owned())
        }
        Some("undo") => {
            words.word()?;
            Line::Undo
        }
        Some("end") => {
            words.word()?;
            Line::End
        }
        Some("refuse") => {
            words.word()?;
            Line::Step(Box::new(words.operation()?), Expectation::Refusal)
        }
        Some("pending") => {
            words.word()?;
            Line::Step(Box::new(words.operation()?), Expectation::Pending)
        }
        Some(_) => Line::Step(Box::new(words.operation()?), Expectation::Any),
    };
    match words.words.next() {
        None => Ok(Some(line)),
        Some(extra) => Err(format!("unexpected {extra} after the step")),
    }
}

/// First word of a step line after its expectation: the operation kind.
pub fn kind_of(text: &str) -> &str {
    let mut words = text.split_whitespace();
    match words.next() {
        Some("refuse" | "pending") => words.next().unwrap_or(""),
        first => first.unwrap_or(""),
    }
}
