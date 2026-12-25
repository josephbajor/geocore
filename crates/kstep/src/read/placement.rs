//! Where solids live: which representation holds each solid, the context of
//! each representation, and the rigid placements of a representation through
//! assembly relationships.
//!
//! Plain `REPRESENTATION_RELATIONSHIP`s (e.g. `SHAPE_REPRESENTATION_RELATIONSHIP`)
//! join representations into one coordinate space. A relationship with
//! `REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION` and an
//! `ITEM_DEFINED_TRANSFORMATION(item_1, item_2)` places `rep_1` (the
//! component) in `rep_2` (the assembly) by the rigid map taking placement
//! `item_1` onto `item_2` (the convention OpenCascade writes and reads). A
//! representation reached by several such relationships is instanced once per
//! path to a root.

use std::collections::{BTreeMap, BTreeSet};

use kgeom::curve::{Circle, Ellipse, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
use kgeom::vec::{Point3, Vec3};
use kmodel::brep::{Brep, BrepCurve, BrepSurface};

use super::geom;
use super::model::{Model, Rec};
use super::units::{self, Units};
use crate::error::StepReadError;
use crate::part21::{Body, Param, Record};

/// Bound on assembly depth.
const MAX_ASSEMBLY_DEPTH: usize = 32;

const SOLIDS: [&str; 2] = ["MANIFOLD_SOLID_BREP", "BREP_WITH_VOIDS"];

/// A proper rigid motion `p ↦ t + R p` (columns of `R` in `r`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Rigid {
    r: [Vec3; 3],
    t: Vec3,
}

impl Rigid {
    pub const IDENTITY: Rigid = Rigid {
        r: [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ],
        t: Vec3::new(0.0, 0.0, 0.0),
    };

    fn from_frame(f: &Frame) -> Rigid {
        Rigid {
            r: [f.x(), f.y(), f.z()],
            t: f.origin(),
        }
    }

    fn inverse_of_frame(f: &Frame) -> Rigid {
        let (x, y, z) = (f.x(), f.y(), f.z());
        let r = [
            Vec3::new(x.x, y.x, z.x),
            Vec3::new(x.y, y.y, z.y),
            Vec3::new(x.z, y.z, z.z),
        ];
        let o = f.origin();
        let t = -Vec3::new(o.dot(x), o.dot(y), o.dot(z));
        Rigid { r, t }
    }

    fn vector(&self, v: Vec3) -> Vec3 {
        self.r[0] * v.x + self.r[1] * v.y + self.r[2] * v.z
    }

    fn point(&self, p: Point3) -> Point3 {
        self.t + self.vector(p)
    }

    /// `self ∘ b`.
    fn then_after(&self, b: &Rigid) -> Rigid {
        Rigid {
            r: [
                self.vector(b.r[0]),
                self.vector(b.r[1]),
                self.vector(b.r[2]),
            ],
            t: self.point(b.t),
        }
    }

    fn frame(&self, f: &Frame) -> Result<Frame, &'static str> {
        Frame::new(
            self.point(f.origin()),
            self.vector(f.z()),
            self.vector(f.x()),
        )
        .map_err(|_| "placed frame is degenerate")
    }

    /// An intersection curve moved by this motion: `kmodel` maps its
    /// definition, exactly.
    fn section(&self, c: &BrepCurve) -> Result<BrepCurve, &'static str> {
        let failed = "placed intersection curve is degenerate";
        let frame = Frame::new(self.t, self.r[2], self.r[0]).map_err(|_| failed)?;
        let motion = kmodel::transform::Transform::placement(&frame).map_err(|_| failed)?;
        let alone = Brep {
            curves: vec![*c],
            ..Brep::default()
        };
        let moved = kmodel::transform::transform(&alone, &motion).map_err(|_| failed)?;
        moved.curves.first().copied().ok_or(failed)
    }

    /// The B-rep moved by this motion (topology and ranges unchanged).
    pub fn apply(&self, brep: &Brep) -> Result<Brep, &'static str> {
        if *self == Rigid::IDENTITY {
            return Ok(brep.clone());
        }
        let mut out = brep.clone();
        for v in &mut out.vertices {
            v.point = self.point(v.point);
        }
        for c in &mut out.curves {
            *c = match c {
                BrepCurve::Line(l) => BrepCurve::Line(
                    Line::new(self.point(l.origin()), self.vector(l.dir()))
                        .map_err(|_| "placed line is degenerate")?,
                ),
                BrepCurve::Circle(k) => BrepCurve::Circle(
                    Circle::new(self.frame(k.frame())?, k.radius()).map_err(|_| "placed circle")?,
                ),
                BrepCurve::Ellipse(k) => BrepCurve::Ellipse(
                    Ellipse::new(self.frame(k.frame())?, k.major_radius(), k.minor_radius())
                        .map_err(|_| "placed ellipse")?,
                ),
                BrepCurve::Intersection(_) => self.section(c)?,
                _ => return Err("unsupported carrier curve"),
            };
        }
        for s in &mut out.surfaces {
            *s = match s {
                BrepSurface::Plane(p) => BrepSurface::Plane(Plane::new(self.frame(p.frame())?)),
                BrepSurface::Cylinder(c) => BrepSurface::Cylinder(
                    Cylinder::new(self.frame(c.frame())?, c.radius())
                        .map_err(|_| "placed cylinder")?,
                ),
                BrepSurface::Cone(c) => BrepSurface::Cone(
                    Cone::new(self.frame(c.frame())?, c.radius(), c.half_angle())
                        .map_err(|_| "placed cone")?,
                ),
                BrepSurface::Sphere(c) => BrepSurface::Sphere(
                    Sphere::new(self.frame(c.frame())?, c.radius()).map_err(|_| "placed sphere")?,
                ),
                BrepSurface::Torus(c) => BrepSurface::Torus(
                    Torus::new(self.frame(c.frame())?, c.major_radius(), c.minor_radius())
                        .map_err(|_| "placed torus")?,
                ),
                _ => return Err("unsupported carrier surface"),
            };
        }
        Ok(out)
    }
}

struct Transform {
    rel: u64,
    child: u64,
    parent: u64,
    transformation: u64,
}

/// Representations, solid membership, and assembly relationships of a file.
pub(crate) struct Index {
    /// Each solid with the representations listing it.
    pub solids: BTreeMap<u64, Vec<u64>>,
    reps: BTreeMap<u64, u64>,
    link: BTreeMap<u64, u64>,
    transforms: Vec<Transform>,
    /// Indices into `transforms` by the group of their child, filled once
    /// the groups are final.
    by_child: BTreeMap<u64, Vec<usize>>,
}

fn representation(rec: &Record) -> Option<(Vec<u64>, u64)> {
    if !rec.name.ends_with("REPRESENTATION") || rec.params.len() != 3 {
        return None;
    }
    let (Param::List(items), Param::Ref(ctx)) = (&rec.params[1], &rec.params[2]) else {
        return None;
    };
    let items = items
        .iter()
        .filter_map(|p| match p {
            Param::Ref(id) => Some(*id),
            _ => None,
        })
        .collect();
    Some((items, *ctx))
}

fn relationship(rec: &Record) -> Option<(u64, u64)> {
    match rec.params.as_slice() {
        [_, _, Param::Ref(a), Param::Ref(b)] => Some((*a, *b)),
        _ => None,
    }
}

impl Index {
    pub fn build(m: &Model<'_>) -> Result<Index, StepReadError> {
        let mut index = Index {
            solids: BTreeMap::new(),
            reps: BTreeMap::new(),
            link: BTreeMap::new(),
            transforms: Vec::new(),
            by_child: BTreeMap::new(),
        };
        let mut rep_items: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
        let mut mapped = Vec::new();
        for (&id, inst) in &m.ex.data {
            if let Body::Simple(r) = &inst.body {
                if SOLIDS.contains(&r.name.as_str()) {
                    index.solids.insert(id, Vec::new());
                }
                if r.name == "MAPPED_ITEM" {
                    mapped.push(id);
                }
                if matches!(
                    r.name.as_str(),
                    "REPRESENTATION_RELATIONSHIP" | "SHAPE_REPRESENTATION_RELATIONSHIP"
                ) && let Some((a, b)) = relationship(r)
                {
                    index.union(a, b);
                }
            }
            for rec in inst.records() {
                if let Some((items, ctx)) = representation(rec) {
                    index.reps.insert(id, ctx);
                    rep_items.insert(id, items);
                }
            }
            if let (Some(rr), Some(rt)) = (
                inst.part("REPRESENTATION_RELATIONSHIP"),
                inst.part("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"),
            ) {
                let at = m.at(id);
                let (child, parent) =
                    relationship(rr).ok_or(StepReadError::WrongParameterType {
                        at,
                        entity: rr.name.clone(),
                        index: 2,
                        expected: "two representation references",
                    })?;
                let transformation = Rec { at, rec: rt }.reference(0)?;
                index.transforms.push(Transform {
                    rel: id,
                    child,
                    parent,
                    transformation,
                });
            }
        }
        for (i, t) in index.transforms.iter().enumerate() {
            let group = index.root(t.child);
            index.by_child.entry(group).or_default().push(i);
        }
        for (&rep, items) in &rep_items {
            for item in items {
                if let Some(list) = index.solids.get_mut(item) {
                    list.push(rep);
                }
            }
        }
        for id in mapped {
            let rec = m.simple(id, m.at(id))?;
            let Ok(source) = rec.reference(1) else {
                continue;
            };
            let Some(Body::Simple(map)) = m.ex.data.get(&source).map(|i| &i.body) else {
                continue;
            };
            if let Some(Param::Ref(rep)) = map.params.get(1)
                && rep_items
                    .get(rep)
                    .is_some_and(|items| items.iter().any(|i| index.solids.contains_key(i)))
            {
                return Err(StepReadError::Unsupported {
                    at: rec.at,
                    entity: "MAPPED_ITEM".into(),
                });
            }
        }
        Ok(index)
    }

    fn root(&self, mut id: u64) -> u64 {
        let mut guard = 0;
        while let Some(&p) = self.link.get(&id) {
            if p == id || guard > self.link.len() {
                break;
            }
            id = p;
            guard += 1;
        }
        id
    }

    fn union(&mut self, a: u64, b: u64) {
        let (ra, rb) = (self.root(a), self.root(b));
        if ra != rb {
            let (lo, hi) = (ra.min(rb), ra.max(rb));
            self.link.insert(hi, lo);
        }
    }

    /// The coordinate-space group of a representation.
    pub fn group(&self, rep: u64) -> u64 {
        self.root(rep)
    }

    /// Units of a representation's context.
    pub fn rep_units(&self, m: &Model<'_>, rep: u64) -> Result<Units, StepReadError> {
        m.touch(rep);
        let ctx = *self.reps.get(&rep).ok_or(StepReadError::Placement {
            at: m.at(rep),
            reason: "not a representation",
        })?;
        units::context_units(m, ctx, m.at(rep))
    }

    /// Every placement of representation `rep` in root coordinates (metres).
    pub fn placements(
        &self,
        m: &Model<'_>,
        rep: u64,
        limit: usize,
    ) -> Result<Vec<Rigid>, StepReadError> {
        let mut out = Vec::new();
        let mut stack = BTreeSet::new();
        self.walk(m, rep, Rigid::IDENTITY, &mut stack, limit, &mut out)?;
        Ok(out)
    }

    fn walk(
        &self,
        m: &Model<'_>,
        rep: u64,
        acc: Rigid,
        stack: &mut BTreeSet<u64>,
        limit: usize,
        out: &mut Vec<Rigid>,
    ) -> Result<(), StepReadError> {
        let group = self.group(rep);
        if !stack.insert(group) {
            return Err(StepReadError::CyclicReference { at: m.at(rep) });
        }
        if stack.len() > MAX_ASSEMBLY_DEPTH {
            return Err(StepReadError::NestingTooDeep {
                line: m.at(rep).line,
                limit: MAX_ASSEMBLY_DEPTH,
            });
        }
        let mut any = false;
        let children = self.by_child.get(&group).map_or(&[][..], Vec::as_slice);
        for t in children.iter().map(|&i| &self.transforms[i]) {
            any = true;
            let step = self.transform(m, t)?;
            self.walk(m, t.parent, step.then_after(&acc), stack, limit, out)?;
        }
        if !any {
            if out.len() >= limit {
                return Err(StepReadError::LimitExceeded {
                    what: "placed solids",
                    limit,
                });
            }
            out.push(acc);
        }
        stack.remove(&group);
        Ok(())
    }

    fn transform(&self, m: &Model<'_>, t: &Transform) -> Result<Rigid, StepReadError> {
        let at = m.at(t.rel);
        m.touch(t.rel);
        let rec = m.simple(t.transformation, at)?;
        if rec.name() != "ITEM_DEFINED_TRANSFORMATION" {
            return Err(StepReadError::Unsupported {
                at: rec.at,
                entity: rec.name().to_owned(),
            });
        }
        rec.arity(4)?;
        let child = self.rep_units(m, t.child)?;
        let parent = self.rep_units(m, t.parent)?;
        let a1 = geom::placement(m, rec.reference(2)?, child.length, rec.at)?;
        let a2 = geom::placement(m, rec.reference(3)?, parent.length, rec.at)?;
        Ok(Rigid::from_frame(&a2).then_after(&Rigid::inverse_of_frame(&a1)))
    }
}
