//! Where solids live: which representation holds each solid, the context of
//! each representation, and the rigid placements of a representation through
//! assembly relationships.
//!
//! Plain `REPRESENTATION_RELATIONSHIP`s (e.g. `SHAPE_REPRESENTATION_RELATIONSHIP`)
//! join representations into one coordinate space. A relationship with
//! `REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION` and an
//! `ITEM_DEFINED_TRANSFORMATION(item_1, item_2)` places `rep_1` (the
//! component) in `rep_2` (the assembly) by the rigid map taking placement
//! `item_1` onto `item_2` (the convention OpenCascade writes). Where a
//! `NEXT_ASSEMBLY_USAGE_OCCURRENCE` says that `rep_2` is the component, the
//! relationship is read the other way round; two items listed by each
//! other's representation are exchanged. A `MAPPED_ITEM` of a shape
//! representation places the representation its `REPRESENTATION_MAP` names,
//! by the rigid map taking the mapping origin onto the mapping target. A
//! representation reached by several of these is instanced once per path to
//! a root.

use std::collections::{BTreeMap, BTreeSet};

use kgeom::curve::{Circle, Ellipse, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
use kgeom::vec::{Point3, Vec3};
use kmodel::brep::{Brep, BrepCurve, BrepSurface};

use super::geom;
use super::model::{Model, Rec};
use super::topo::SHEETS;
use super::units::{self, Units};
use crate::error::StepReadError;
use crate::part21::{Body, Param, Record};

/// Bound on assembly depth.
pub(crate) const MAX_ASSEMBLY_DEPTH: usize = 32;

const SOLIDS: [&str; 2] = ["MANIFOLD_SOLID_BREP", "BREP_WITH_VOIDS"];

/// Collections of shells that need not bound a solid.
pub(crate) const SURFACE_MODELS: [&str; 2] =
    ["SHELL_BASED_SURFACE_MODEL", "FACE_BASED_SURFACE_MODEL"];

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

    pub fn from_frame(f: &Frame) -> Rigid {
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

    /// The frame this motion takes the world frame to.
    pub fn to_frame(self) -> Result<Frame, &'static str> {
        Frame::new(self.t, self.r[2], self.r[0]).map_err(|_| "placement is degenerate")
    }

    fn vector(&self, v: Vec3) -> Vec3 {
        self.r[0] * v.x + self.r[1] * v.y + self.r[2] * v.z
    }

    pub fn point(&self, p: Point3) -> Point3 {
        self.t + self.vector(p)
    }

    /// `self ∘ b`.
    pub fn then_after(&self, b: &Rigid) -> Rigid {
        Rigid {
            r: [
                self.vector(b.r[0]),
                self.vector(b.r[1]),
                self.vector(b.r[2]),
            ],
            t: self.point(b.t),
        }
    }

    pub fn frame(&self, f: &Frame) -> Result<Frame, &'static str> {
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
        for c in &mut out.splines.curves {
            let moved = c.image(|p| self.point(p), false);
            let moved = moved.map_err(|_| "placed spline curve")?;
            if moved.period() != c.period() {
                return Err("placed spline curve");
            }
            *c = moved.into();
        }
        for s in &mut out.splines.surfaces {
            let moved = s.image(|p| self.point(p), false);
            *s = moved.map_err(|_| "placed spline surface")?.into();
        }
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
                // The handle stays; its spline moves.
                BrepCurve::Spline(_) => *c,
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
                BrepSurface::Spline(_) => *s,
                _ => return Err("unsupported carrier surface"),
            };
        }
        Ok(out)
    }
}

/// The motion taking `from` onto `to`.
fn between(from: &Frame, to: &Frame) -> Rigid {
    Rigid::from_frame(to).then_after(&Rigid::inverse_of_frame(from))
}

/// The two placements a [`Transform`] takes onto each other.
#[derive(Clone, Copy)]
enum Motion {
    /// An `ITEM_DEFINED_TRANSFORMATION`.
    Items(u64),
    /// Origin and target of a mapped item.
    Mapped([u64; 2]),
}

/// A placement of one representation in another.
pub(crate) struct Transform {
    /// The relationship or mapped item.
    pub rel: u64,
    /// Representation of the component.
    pub child: u64,
    /// Representation of the assembly.
    pub parent: u64,
    motion: Motion,
    /// The component is `rep_2`.
    turned: bool,
    /// The occurrence it places.
    pub occurrence: Option<u64>,
}

impl Transform {
    /// Placed by a `MAPPED_ITEM`, which names no occurrence.
    pub fn is_mapped(&self) -> bool {
        matches!(self.motion, Motion::Mapped(_))
    }
}

/// Representations, solid membership, and assembly relationships of a file.
pub(crate) struct Index {
    /// Each solid with the representations listing it.
    pub solids: BTreeMap<u64, Vec<u64>>,
    /// Each surface model, and each shell that is itself an item, with the
    /// representations listing it.
    pub sheets: BTreeMap<u64, Vec<u64>>,
    /// Representations by the instance a `SHAPE_DEFINITION_REPRESENTATION`
    /// makes them the shape of.
    pub shapes: BTreeMap<u64, Vec<u64>>,
    /// `NEXT_ASSEMBLY_USAGE_OCCURRENCE`s: assembly and component.
    pub occurrences: BTreeMap<u64, [u64; 2]>,
    reps: BTreeMap<u64, u64>,
    /// `(representation, item)` pairs.
    items: BTreeSet<(u64, u64)>,
    link: BTreeMap<u64, u64>,
    pub transforms: Vec<Transform>,
    /// Indices into `transforms` by the group of their child, filled once
    /// the groups are final.
    by_child: BTreeMap<u64, Vec<usize>>,
}

/// Product structure as written, read leniently: malformed records only lose
/// their own statement.
#[derive(Default)]
struct Structure {
    /// `PRODUCT_DEFINITION_SHAPE` → what it is the shape of.
    definitions: BTreeMap<u64, u64>,
    /// `(definition, representation)` of `SHAPE_DEFINITION_REPRESENTATION`.
    shapes: Vec<(u64, u64)>,
    occurrences: BTreeMap<u64, [u64; 2]>,
    /// `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION`: relationship → shape.
    placed: BTreeMap<u64, u64>,
}

impl Structure {
    fn read(&mut self, id: u64, r: &Record) {
        match (r.name.as_str(), r.params.as_slice()) {
            ("PRODUCT_DEFINITION_SHAPE", [_, _, Param::Ref(of)]) => {
                self.definitions.insert(id, *of);
            }
            ("SHAPE_DEFINITION_REPRESENTATION", [Param::Ref(of), Param::Ref(rep)]) => {
                self.shapes.push((*of, *rep));
            }
            (
                "NEXT_ASSEMBLY_USAGE_OCCURRENCE",
                [_, _, _, Param::Ref(assembly), Param::Ref(component), ..],
            ) => {
                self.occurrences.insert(id, [*assembly, *component]);
            }
            ("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION", [Param::Ref(rel), Param::Ref(shape)]) => {
                self.placed.insert(*rel, *shape);
            }
            _ => {}
        }
    }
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

/// The placement a `MAPPED_ITEM` of representation `parent` states.
fn mapping(m: &Model<'_>, item: u64, parent: u64) -> Result<Option<Transform>, StepReadError> {
    let rec = m.simple(item, m.at(item))?;
    rec.arity(3)?;
    let source = m.simple(rec.reference(1)?, rec.at)?;
    if source.name() != "REPRESENTATION_MAP" {
        // `CAMERA_USAGE` and the like: views.
        return Ok(None);
    }
    source.arity(2)?;
    Ok(Some(Transform {
        rel: item,
        child: source.reference(1)?,
        parent,
        motion: Motion::Mapped([source.reference(0)?, rec.reference(2)?]),
        turned: false,
        occurrence: None,
    }))
}

impl Index {
    pub fn build(m: &Model<'_>) -> Result<Index, StepReadError> {
        let mut index = Index {
            solids: BTreeMap::new(),
            sheets: BTreeMap::new(),
            shapes: BTreeMap::new(),
            occurrences: BTreeMap::new(),
            reps: BTreeMap::new(),
            items: BTreeSet::new(),
            link: BTreeMap::new(),
            transforms: Vec::new(),
            by_child: BTreeMap::new(),
        };
        let mut rep_items: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
        let mut mapped = BTreeSet::new();
        let mut shape_reps = BTreeSet::new();
        let mut structure = Structure::default();
        for (&id, inst) in &m.ex.data {
            if let Body::Simple(r) = &inst.body {
                if SOLIDS.contains(&r.name.as_str()) {
                    index.solids.insert(id, Vec::new());
                }
                if SURFACE_MODELS.contains(&r.name.as_str()) {
                    index.sheets.insert(id, Vec::new());
                }
                structure.read(id, r);
                if r.name == "MAPPED_ITEM" {
                    mapped.insert(id);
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
                    if rec.name.ends_with("SHAPE_REPRESENTATION") {
                        shape_reps.insert(id);
                    }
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
                    motion: Motion::Items(transformation),
                    turned: false,
                    occurrence: None,
                });
            }
        }
        // A presentation may map a shape to show it; that places nothing.
        for (&rep, items) in rep_items.iter().filter(|(r, _)| shape_reps.contains(r)) {
            for &item in items.iter().filter(|i| mapped.contains(i)) {
                index.transforms.extend(mapping(m, item, rep)?);
            }
        }
        index.orient(structure);
        for (i, t) in index.transforms.iter().enumerate() {
            let group = index.root(t.child);
            index.by_child.entry(group).or_default().push(i);
        }
        for (&rep, items) in &rep_items {
            for item in items {
                if let Some(list) = index.solids.get_mut(item) {
                    list.push(rep);
                }
                let of = m.ex.data.get(item).map(|i| &i.body);
                if index.sheets.contains_key(item)
                    || matches!(of, Some(Body::Simple(r)) if SHEETS.contains(&r.name.as_str()))
                {
                    index.sheets.entry(*item).or_default().push(rep);
                }
                index.items.insert((rep, *item));
            }
        }
        Ok(index)
    }

    /// Which representation of each transformation is the component's, by the
    /// occurrence it is attached to.
    fn orient(&mut self, structure: Structure) {
        for (definition, rep) in structure.shapes {
            let of = structure.definitions.get(&definition).copied();
            self.shapes
                .entry(of.unwrap_or(definition))
                .or_default()
                .push(rep);
        }
        self.occurrences = structure.occurrences;
        let groups = |product: u64| -> Vec<u64> {
            let reps = self.shapes.get(&product).map_or(&[][..], Vec::as_slice);
            reps.iter().map(|r| self.root(*r)).collect()
        };
        let mut found = Vec::with_capacity(self.transforms.len());
        for t in &self.transforms {
            let occurrence = structure
                .placed
                .get(&t.rel)
                .and_then(|shape| structure.definitions.get(shape))
                .copied()
                .filter(|o| self.occurrences.contains_key(o));
            let turned = occurrence.is_some_and(|o| {
                let [assembly, component] = self.occurrences[&o].map(groups);
                let [first, second] = [t.child, t.parent].map(|r| self.root(r));
                let reads = |c, a| component.contains(&c) && assembly.contains(&a);
                reads(second, first) && !reads(first, second)
            });
            found.push((occurrence, turned));
        }
        for (t, (occurrence, turned)) in self.transforms.iter_mut().zip(found) {
            (t.occurrence, t.turned) = (occurrence, turned);
            if turned {
                core::mem::swap(&mut t.child, &mut t.parent);
            }
        }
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

    /// The transformations placing a coordinate space in others.
    pub fn uses(&self, space: u64) -> impl ExactSizeIterator<Item = &Transform> {
        let uses = self.by_child.get(&space).map_or(&[][..], Vec::as_slice);
        uses.iter().map(|&i| &self.transforms[i])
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

    /// The motion from the component's space into the assembly's.
    pub fn transform(&self, m: &Model<'_>, t: &Transform) -> Result<Rigid, StepReadError> {
        let at = m.at(t.rel);
        m.touch(t.rel);
        let transformation = match t.motion {
            Motion::Items(id) => id,
            Motion::Mapped([origin, target]) => {
                let child = self.rep_units(m, t.child)?;
                let parent = self.rep_units(m, t.parent)?;
                // A target may also be an operator, which can scale.
                let target_rec = m.simple(target, at)?;
                if target_rec.name() != "AXIS2_PLACEMENT_3D" {
                    return Err(StepReadError::Unsupported {
                        at: target_rec.at,
                        entity: target_rec.name().to_owned(),
                    });
                }
                let origin = geom::placement(m, origin, child.length, at)?;
                let target = geom::placement(m, target, parent.length, at)?;
                return Ok(between(&origin, &target));
            }
        };
        let rec = m.simple(transformation, at)?;
        if rec.name() != "ITEM_DEFINED_TRANSFORMATION" {
            return Err(StepReadError::Unsupported {
                at: rec.at,
                entity: rec.name().to_owned(),
            });
        }
        rec.arity(4)?;
        let child = self.rep_units(m, t.child)?;
        let parent = self.rep_units(m, t.parent)?;
        let mut items = [rec.reference(2)?, rec.reference(3)?];
        if t.turned {
            items.swap(0, 1);
        }
        let lists = |rep, item| self.items.contains(&(rep, item));
        let [own, other] = items;
        let as_stated = lists(t.child, own) && lists(t.parent, other);
        if !as_stated && lists(t.parent, own) && lists(t.child, other) {
            items.swap(0, 1);
        }
        let a1 = geom::placement(m, items[0], child.length, rec.at)?;
        let a2 = geom::placement(m, items[1], parent.length, rec.at)?;
        Ok(between(&a1, &a2))
    }
}
