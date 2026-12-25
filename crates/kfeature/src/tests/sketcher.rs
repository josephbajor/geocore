//! Test builder for fully constrained, parameter-bound sketches.
//!
//! Every shape is positioned from one fixed construction origin by bound
//! horizontal/vertical distances and sized by bound dimensions, so the
//! sketches are fully constrained. Starting coordinates are the bound
//! expressions evaluated at the document's current parameters; changing a
//! parameter later makes the solver move from there.

use ksketch::{ArcId, CircleId, Constraint, ConstraintId, CurveId, LineId, PointId, Sketch};

use super::e;
use crate::expr::Scope;
use crate::{Document, Placement, SketchDef};

/// Sketch under construction with its bindings.
pub(super) struct Sketcher {
    pub sketch: Sketch,
    bindings: Vec<(ConstraintId, String)>,
    scope: Scope,
    /// Fixed construction origin (sketch `(0, 0)`).
    pub origin: PointId,
}

/// Lines of a rectangle: bottom, right, top, left.
pub(super) type Rect = [LineId; 4];

/// How an [`Sketcher::outline`] vertex connects to the next one.
#[derive(Clone, Copy)]
pub(super) enum Join<'a> {
    /// Straight line.
    Line,
    /// Arc about the center `(x, y)`, counter-clockwise or clockwise.
    Arc(&'a str, &'a str, bool),
}

/// A stadium slot: bottom and top lines, right and left arcs, and the
/// bound length and radius constraints.
pub(super) struct Slot {
    pub lines: [LineId; 2],
    pub arcs: [ArcId; 2],
}

impl Sketcher {
    /// Empty sketch evaluated against `doc`'s parameters.
    pub fn new(doc: &Document) -> Sketcher {
        let mut sketch = Sketch::new();
        let origin = sketch.add_point(0.0, 0.0).expect("origin");
        sketch.fix_point(origin).expect("fix origin");
        Sketcher {
            sketch,
            bindings: Vec::new(),
            scope: doc.parameters().evaluate().scope,
            origin,
        }
    }

    /// Value of `source` at the document's parameters.
    pub fn value(&self, source: &str) -> f64 {
        e(source)
            .eval(&self.scope)
            .expect("test expression evaluates")
    }

    /// Add a point at the given expressions' current values.
    pub fn point(&mut self, x: &str, y: &str) -> PointId {
        let (x, y) = (self.value(x), self.value(y));
        self.sketch.add_point(x, y).expect("point")
    }

    /// Add a constraint.
    pub fn add(&mut self, constraint: Constraint) -> ConstraintId {
        self.sketch.add_constraint(constraint).expect("constraint")
    }

    /// Add a dimensional constraint bound to `source`.
    pub fn bound(&mut self, constraint: Constraint, source: &str) -> ConstraintId {
        let id = self.add(constraint);
        self.bindings.push((id, source.to_owned()));
        id
    }

    /// Place `point` at `(x, y)` from the origin with bound distances.
    pub fn locate(&mut self, point: PointId, x: &str, y: &str) {
        let (a, b) = (self.origin, point);
        let value = self.value(x);
        self.bound(Constraint::HorizontalDistance { a, b, value }, x);
        let value = self.value(y);
        self.bound(Constraint::VerticalDistance { a, b, value }, y);
    }

    /// Axis-aligned rectangle with corner `(x, y)` and size `w x h`.
    pub fn rect(&mut self, x: &str, y: &str, w: &str, h: &str) -> Rect {
        let right = format!("({x}) + ({w})");
        let top = format!("({y}) + ({h})");
        let p = [
            self.point(x, y),
            self.point(&right, y),
            self.point(&right, &top),
            self.point(x, &top),
        ];
        let lines = [0, 1, 2, 3].map(|i| {
            self.sketch
                .add_line(p[i], p[(i + 1) % 4], false)
                .expect("line")
        });
        self.locate(p[0], x, y);
        for (i, line) in lines.iter().enumerate() {
            let line = *line;
            self.add(if i % 2 == 0 {
                Constraint::Horizontal { line }
            } else {
                Constraint::Vertical { line }
            });
        }
        let value = self.value(w);
        self.bound(
            Constraint::Length {
                line: lines[0],
                value,
            },
            w,
        );
        let value = self.value(h);
        self.bound(
            Constraint::Length {
                line: lines[1],
                value,
            },
            h,
        );
        lines
    }

    /// Circle centered at `(x, y)` with diameter `d`.
    pub fn circle(&mut self, x: &str, y: &str, d: &str) -> CircleId {
        let center = self.point(x, y);
        let radius = self.value(d) / 2.0;
        let circle = self
            .sketch
            .add_circle(center, radius, false)
            .expect("circle");
        self.locate(center, x, y);
        let value = self.value(d);
        self.bound(
            Constraint::Diameter {
                curve: CurveId::Circle(circle),
                value,
            },
            d,
        );
        circle
    }

    /// Horizontal stadium slot: arc centers at `(x, y)` and `(x + len, y)`,
    /// end radius `r`.
    pub fn slot(&mut self, x: &str, y: &str, len: &str, r: &str) -> Slot {
        let x2 = format!("({x}) + ({len})");
        let below = format!("({y}) - ({r})");
        let above = format!("({y}) + ({r})");
        let c1 = self.point(x, y);
        let c2 = self.point(&x2, y);
        let p1 = self.point(x, &below);
        let p2 = self.point(&x2, &below);
        let p3 = self.point(&x2, &above);
        let p4 = self.point(x, &above);
        let bottom = self.sketch.add_line(p1, p2, false).expect("line");
        let top = self.sketch.add_line(p3, p4, false).expect("line");
        let right = self.sketch.add_arc(c2, p2, p3, false).expect("arc");
        let left = self.sketch.add_arc(c1, p4, p1, false).expect("arc");
        self.locate(c1, x, y);
        let value = self.value(len);
        self.bound(
            Constraint::HorizontalDistance {
                a: c1,
                b: c2,
                value,
            },
            len,
        );
        self.add(Constraint::HorizontalPoints { a: c1, b: c2 });
        for (a, b) in [(c1, p1), (c2, p2), (c2, p3), (c1, p4)] {
            self.add(Constraint::VerticalPoints { a, b });
        }
        let value = self.value(r);
        self.bound(
            Constraint::Radius {
                curve: CurveId::Arc(right),
                value,
            },
            r,
        );
        self.add(Constraint::EqualRadius {
            a: CurveId::Arc(left),
            b: CurveId::Arc(right),
        });
        Slot {
            lines: [bottom, top],
            arcs: [right, left],
        }
    }

    /// Horizontal slot with flats at `y +- hh` and end arcs of radius `r`
    /// (`r > hh`) centered at `(x, y)` and `(x + len, y)`; the arcs meet the
    /// flats transversally at `x - a` and `x + len + a`, `a^2 = r^2 - hh^2`.
    pub fn arc_ended_slot(&mut self, x: &str, y: &str, len: &str, r: &str, hh: &str) -> Slot {
        let a = format!("sqrt(({r}) ^ 2 - ({hh}) ^ 2)");
        let x1 = format!("({x}) - {a}");
        let x2 = format!("({x}) + ({len}) + {a}");
        let below = format!("({y}) - ({hh})");
        let above = format!("({y}) + ({hh})");
        let c1 = self.point(x, y);
        let c2 = self.point(&format!("({x}) + ({len})"), y);
        let p1 = self.point(&x1, &below);
        let p2 = self.point(&x2, &below);
        let p3 = self.point(&x2, &above);
        let p4 = self.point(&x1, &above);
        let bottom = self.sketch.add_line(p1, p2, false).expect("line");
        let top = self.sketch.add_line(p3, p4, false).expect("line");
        let right = self.sketch.add_arc(c2, p2, p3, false).expect("arc");
        let left = self.sketch.add_arc(c1, p4, p1, false).expect("arc");
        self.locate(c1, x, y);
        let value = self.value(len);
        self.bound(
            Constraint::HorizontalDistance {
                a: c1,
                b: c2,
                value,
            },
            len,
        );
        self.add(Constraint::HorizontalPoints { a: c1, b: c2 });
        let value = self.value(hh);
        for (a, b) in [(p1, c1), (c1, p4), (p2, c2), (c2, p3)] {
            self.bound(Constraint::VerticalDistance { a, b, value }, hh);
        }
        let value = self.value(r);
        self.bound(
            Constraint::Radius {
                curve: CurveId::Arc(right),
                value,
            },
            r,
        );
        self.add(Constraint::EqualRadius {
            a: CurveId::Arc(left),
            b: CurveId::Arc(right),
        });
        Slot {
            lines: [bottom, top],
            arcs: [right, left],
        }
    }

    /// Closed outline through located vertices `(x, y)`, each joined to the
    /// next (cyclically) as given; arc centers are located points too.
    /// Returns the entity of every segment in outline order.
    pub fn outline(&mut self, vertices: &[(&str, &str, Join<'_>)]) -> Vec<ksketch::ProfileSource> {
        let points: Vec<PointId> = vertices
            .iter()
            .map(|(x, y, _)| {
                let p = self.point(x, y);
                self.locate(p, x, y);
                p
            })
            .collect();
        let mut out = Vec::with_capacity(points.len());
        for (i, (_, _, join)) in vertices.iter().enumerate() {
            let (a, b) = (points[i], points[(i + 1) % points.len()]);
            out.push(match *join {
                Join::Line => {
                    ksketch::ProfileSource::Line(self.sketch.add_line(a, b, false).expect("line"))
                }
                Join::Arc(cx, cy, ccw) => {
                    let c = self.point(cx, cy);
                    self.locate(c, cx, cy);
                    let (start, end) = if ccw { (a, b) } else { (b, a) };
                    ksketch::ProfileSource::Arc(
                        self.sketch.add_arc(c, start, end, false).expect("arc"),
                    )
                }
            });
        }
        out
    }

    /// Construction line between two located points.
    pub fn construction_line(&mut self, a: (&str, &str), b: (&str, &str)) -> LineId {
        let p = self.point(a.0, a.1);
        self.locate(p, a.0, a.1);
        let q = self.point(b.0, b.1);
        self.locate(q, b.0, b.1);
        self.sketch.add_line(p, q, true).expect("line")
    }

    /// Finish into a sketch definition on `placement`.
    pub fn finish(self, placement: Placement) -> SketchDef {
        self.bindings
            .into_iter()
            .fold(SketchDef::new(placement, self.sketch), |def, (id, src)| {
                def.bind(id, e(&src))
            })
    }
}
