//! STEP (AP214, `AUTOMOTIVE_DESIGN`) export of solids.
//!
//! # Schema
//!
//! Files declare `AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }` (AP214 IS).
//! AP214 is the schema OpenCascade writes by default and that every
//! mainstream importer reads; the advanced B-rep entities used here are
//! identical in AP242, so nothing is lost by the older identifier.
//!
//! # Mapping from the neutral form
//!
//! * One `MANIFOLD_SOLID_BREP` per solid, or `BREP_WITH_VOIDS` when it has
//!   cavities. A cavity shell is written as a `CLOSED_SHELL` whose faces bound
//!   the cavity volume outward (`same_sense` flipped, bounds with orientation
//!   `.F.`), wrapped in `ORIENTED_CLOSED_SHELL(.., .F.)` as ISO 10303-42
//!   requires; the effective orientation is the neutral form's.
//! * `ADVANCED_FACE.same_sense` is `.T.` exactly for `Sense::Forward`
//!   (natural normals agree: plane `z`, cylinder radially outward).
//!   (natural normals agree: plane `z`; cylinder, cone and torus away from
//!   the axis or spine; sphere away from the centre).
//! * Loops are written in the neutral order (interior on the left seen from
//!   outside), which is STEP's bound convention. On a plane the loop with
//!   positive signed area is the `FACE_OUTER_BOUND` (when exactly one has);
//!   loops on other carriers are all `FACE_BOUND`.
//! * Faces on periodic carriers get the seams, pole vertices and vertex loops
//!   STEP consumers expect ([`seam`]): a band between two winding loops is
//!   one loop through a seam, a spherical cap one loop through a seam to the
//!   pole, a whole sphere a `VERTEX_LOOP` at a pole, a whole torus two seam
//!   circles through one vertex. Carriers are re-framed per face so seams lie
//!   on their parameter seams.
//! * `EDGE_CURVE.same_sense` is always `.T.`: edges run along their curve
//!   from start to end. `ORIENTED_EDGE.orientation` is `.T.` exactly for a
//!   `Forward` use. A ring edge is a closed `EDGE_CURVE` on one vertex: where
//!   a seam meets it, else at the curve's parameter origin.
//! * `CONICAL_SURFACE` is written from `kgeom::surface::Cone` directly
//!   (`radius` at the placement origin, `semi_angle` = half angle, radians);
//!   `ELLIPSE` from `kgeom::curve::Ellipse` (`semi_axis_1` major along x).
//! * Spline carriers are written as they are: `B_SPLINE_CURVE_WITH_KNOTS`,
//!   `B_SPLINE_SURFACE_WITH_KNOTS`, or their rational complex forms. A face
//!   on a closed spline surface gets seams, on a copy of the surface whose
//!   parameter origin is the seam ([`patch`]); an edge on part of a closed
//!   spline curve, or one that starts elsewhere, gets a copy of its stretch.
//! * An edge on an intersection curve, for which STEP has no exact form, has
//!   its own `B_SPLINE_CURVE_WITH_KNOTS` ([`spline`]).
//! * One `EDGE_CURVE` per edge, one `VERTEX_POINT` per vertex, one surface
//!   per `SurfaceIx` (plus one per re-framed face), one curve per `CurveIx`
//!   (plus one per seam); entity names are assigned in a fixed traversal
//!   order and reals use shortest round-trip formatting, so output is
//!   byte-identical for identical input.

mod cut;
mod document;
mod patch;
mod plan;
mod seam;
mod spline;

use std::collections::BTreeMap;

use kcore::math;
use kcore::tolerance::LINEAR_RESOLUTION;
use kgeom::frame::Frame;
use kgeom::vec::{Point3, Vec3};
use kmodel::brep::{Brep, BrepCurve, BrepShell, BrepSolid, BrepSurface, EdgeSpan};
use kmodel::freeform::SplineCurve;
use kmodel::ssi::approx::QuinticSpline;
use ktopo::entity::Sense;

use crate::curves::{section_area_vector, spline_area_vector};
use crate::error::StepWriteError;

pub use document::write_step_document;

use plan::{CurveRef, PBound, PFace, PUse, Plan, SurfaceRef};

/// Length unit declared in a written file.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum LengthUnit {
    /// SI metre (the kernel's model unit; coordinates written unscaled).
    #[default]
    Metre,
    /// Millimetre (`.MILLI.` metre; coordinates scaled by 1000).
    Millimetre,
}

impl LengthUnit {
    fn per_metre(self) -> f64 {
        match self {
            LengthUnit::Metre => 1.0,
            LengthUnit::Millimetre => 1000.0,
        }
    }

    /// Kernel linear resolution (1e-8 m) in this unit.
    fn uncertainty(self) -> f64 {
        match self {
            LengthUnit::Metre => LINEAR_RESOLUTION,
            LengthUnit::Millimetre => 1e-5,
        }
    }

    fn prefix(self) -> &'static str {
        match self {
            LengthUnit::Metre => "$",
            LengthUnit::Millimetre => ".MILLI.",
        }
    }
}

/// Caller-controlled header and product fields. Defaults are fixed strings,
/// so output depends only on the B-rep unless the caller supplies values
/// (there is no implicit time stamp).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct WriteOptions {
    /// Declared length unit.
    pub length_unit: LengthUnit,
    /// `FILE_NAME.name`.
    pub file_name: String,
    /// `FILE_NAME.time_stamp` (ISO 8601 text; empty by default).
    pub time_stamp: String,
    /// `FILE_NAME.author`.
    pub author: String,
    /// `FILE_NAME.organization`.
    pub organization: String,
    /// `PRODUCT.id` and `PRODUCT.name`.
    pub product_name: String,
}

impl Default for WriteOptions {
    fn default() -> Self {
        WriteOptions {
            length_unit: LengthUnit::Metre,
            file_name: "geocore.step".into(),
            time_stamp: String::new(),
            author: String::new(),
            organization: String::new(),
            product_name: "geocore-part".into(),
        }
    }
}

/// Format a real in STEP syntax from Rust's shortest round-trip digits.
///
/// Values in `[1e-4, 1e15)` are positional (`0.25`, `12.`), others use an
/// exponent (`1.E-08` is written `1.E-8`). Negative zero is written `0.`.
pub fn format_real(x: f64) -> String {
    let abs = x.abs();
    if abs == 0.0 {
        return "0.".into();
    }
    if (1e-4..1e15).contains(&abs) {
        let s = format!("{x}");
        if s.contains('.') { s } else { s + "." }
    } else {
        let s = format!("{x:e}");
        let (mantissa, exponent) = s.split_once('e').unwrap_or((s.as_str(), "0"));
        if mantissa.contains('.') {
            format!("{mantissa}E{exponent}")
        } else {
            format!("{mantissa}.E{exponent}")
        }
    }
}

/// Quote a string in Part 21 syntax (`'` and `\` doubled, characters outside
/// printable ASCII as `\X2\hhhh\X0\` or, beyond the BMP, `\X4\hhhhhhhh\X0\`).
pub fn format_string(s: &str) -> String {
    let mut out = String::from("'");
    for c in s.chars() {
        match c {
            '\'' => out.push_str("''"),
            '\\' => out.push_str("\\\\"),
            ' '..='~' => out.push(c),
            _ if u32::from(c) <= 0xFFFF => {
                out.push_str(&format!("\\X2\\{:04X}\\X0\\", u32::from(c)))
            }
            _ => out.push_str(&format!("\\X4\\{:08X}\\X0\\", u32::from(c))),
        }
    }
    out.push('\'');
    out
}

fn bool_enum(b: bool) -> &'static str {
    if b { ".T." } else { ".F." }
}

fn finite3(p: Vec3) -> bool {
    p.x.is_finite() && p.y.is_finite() && p.z.is_finite()
}

/// Write `brep` as a complete Part 21 file.
pub fn write_step(brep: &Brep, options: &WriteOptions) -> Result<String, StepWriteError> {
    let mut w = Writer::new(brep, Text::new(options.length_unit.per_metre()))?;
    let shared = w.text.shared_product(&options.product_name);
    let ctx = w.text.context(options.length_unit);
    let origin = w.text.placement(&Frame::world());
    let mut items = vec![origin];
    for solid in &brep.solids {
        items.push(w.solid(solid, "''"));
    }
    let mut text = w.text;
    let rep = text.add(format!(
        "ADVANCED_BREP_SHAPE_REPRESENTATION('',({}),#{ctx})",
        refs(&items)
    ));
    text.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{shared},#{rep})"));
    Ok(wrap(&text, options))
}

/// The complete file around its data section.
fn wrap(text: &Text, options: &WriteOptions) -> String {
    let mut out = String::new();
    out.push_str("ISO-10303-21;\nHEADER;\n");
    out.push_str("FILE_DESCRIPTION(('geocore kstep analytic B-rep'),'2;1');\n");
    out.push_str(&format!(
        "FILE_NAME({},{},({}),({}),'geocore kstep','geocore','');\n",
        format_string(&options.file_name),
        format_string(&options.time_stamp),
        format_string(&options.author),
        format_string(&options.organization),
    ));
    out.push_str("FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\n");
    out.push_str("ENDSEC;\nDATA;\n");
    for line in &text.lines {
        out.push_str(line);
        out.push('\n');
    }
    out.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    out
}

fn refs(ids: &[u64]) -> String {
    ids.iter()
        .map(|id| format!("#{id}"))
        .collect::<Vec<_>>()
        .join(",")
}

fn finite_frame(f: &Frame) -> bool {
    finite3(f.origin()) && finite3(f.x()) && finite3(f.z())
}

/// Frame and characteristic lengths of a carrier, for finiteness checks;
/// `None` for classes the writer does not support.
fn surface_data(s: &BrepSurface) -> Option<(Frame, [f64; 2])> {
    Some(match s {
        BrepSurface::Plane(p) => (*p.frame(), [1.0, 1.0]),
        BrepSurface::Cylinder(c) => (*c.frame(), [c.radius(), 1.0]),
        BrepSurface::Cone(c) => (*c.frame(), [c.radius(), c.half_angle()]),
        BrepSurface::Sphere(c) => (*c.frame(), [c.radius(), 1.0]),
        BrepSurface::Torus(c) => (*c.frame(), [c.major_radius(), c.minor_radius()]),
        _ => return None,
    })
}

fn curve_data(c: &BrepCurve) -> Option<(Frame, [f64; 2])> {
    Some(match c {
        BrepCurve::Line(l) => (Frame::world().with_origin(l.origin()), [1.0, 1.0]),
        BrepCurve::Circle(c) => (*c.frame(), [c.radius(), 1.0]),
        BrepCurve::Ellipse(e) => (*e.frame(), [e.major_radius(), e.minor_radius()]),
        _ => return None,
    })
}

fn validate(brep: &Brep) -> Result<(), StepWriteError> {
    let oob = |table, index| StepWriteError::IndexOutOfRange { table, index };
    let non_finite = || StepWriteError::NonFinite {
        what: "carrier geometry",
    };
    for (index, c) in brep.curves.iter().enumerate() {
        if let BrepCurve::Spline(handle) = c {
            // A spline is finite by construction.
            if brep.splines.curve(*handle).is_none() {
                return Err(oob("spline curves", handle.index));
            }
            continue;
        }
        if let BrepCurve::Intersection(c) = c {
            if !c.is_finite() {
                return Err(non_finite());
            }
            continue;
        }
        let (frame, sizes) = curve_data(c).ok_or(StepWriteError::UnsupportedCarrier {
            table: "curves",
            index,
        })?;
        if !finite_frame(&frame) || !sizes.iter().all(|x| x.is_finite()) {
            return Err(non_finite());
        }
    }
    for (index, s) in brep.surfaces.iter().enumerate() {
        if let BrepSurface::Spline(handle) = s {
            if brep.splines.surface(*handle).is_none() {
                return Err(oob("spline surfaces", handle.0));
            }
            continue;
        }
        let (frame, sizes) = surface_data(s).ok_or(StepWriteError::UnsupportedCarrier {
            table: "surfaces",
            index,
        })?;
        if !finite_frame(&frame) || !sizes.iter().all(|x| x.is_finite()) {
            return Err(non_finite());
        }
    }
    if brep.solids.is_empty() {
        return Err(StepWriteError::NoSolids);
    }
    for v in &brep.vertices {
        if !finite3(v.point) {
            return Err(StepWriteError::NonFinite {
                what: "vertex point",
            });
        }
    }
    for (ix, e) in brep.edges.iter().enumerate() {
        let curve = brep.curves.get(e.curve.0).ok_or(oob("curves", e.curve.0))?;
        match e.span {
            EdgeSpan::Bounded { vertices, range } => {
                if !(range.0.is_finite() && range.1.is_finite()) {
                    return Err(StepWriteError::NonFinite { what: "edge range" });
                }
                for v in vertices {
                    if v.0 >= brep.vertices.len() {
                        return Err(oob("vertices", v.0));
                    }
                }
            }
            EdgeSpan::Ring if curve.period().is_none() => {
                return Err(StepWriteError::RingOnLine { edge: ix });
            }
            EdgeSpan::Ring => {}
        }
    }
    for (ix, f) in brep.faces.iter().enumerate() {
        let surface = brep
            .surfaces
            .get(f.surface.0)
            .ok_or(oob("surfaces", f.surface.0))?;
        let closed = match surface {
            BrepSurface::Sphere(_) | BrepSurface::Torus(_) => true,
            BrepSurface::Spline(s) => brep.splines.surface(*s).is_some_and(|s| s.is_closed()),
            _ => false,
        };
        if f.loops.is_empty() && !closed {
            return Err(StepWriteError::EmptyFace { face: ix });
        }
        for l in &f.loops {
            if l.uses.is_empty() {
                return Err(StepWriteError::EmptyLoop { face: ix });
            }
            for u in &l.uses {
                if u.edge.0 >= brep.edges.len() {
                    return Err(oob("edges", u.edge.0));
                }
            }
        }
    }
    for s in &brep.solids {
        for shell in core::iter::once(&s.outer).chain(&s.cavities) {
            for f in &shell.faces {
                if f.0 >= brep.faces.len() {
                    return Err(oob("faces", f.0));
                }
            }
        }
    }
    Ok(())
}

/// The data section under construction.
struct Text {
    scale: f64,
    lines: Vec<String>,
    next: u64,
}

/// Application contexts shared by the products of a file.
struct Shared {
    app: u64,
    product: u64,
}

/// Writes the solids of one form.
struct Writer<'a> {
    plan: Plan<'a>,
    /// The B-splines standing for edges on intersection curves, by edge.
    splines: BTreeMap<usize, QuinticSpline>,
    /// Stretches of closed splines standing for the edges on them, by edge.
    stretches: BTreeMap<usize, SplineCurve>,
    text: Text,
    surfaces: Vec<Option<u64>>,
    curves: BTreeMap<CurveRef, u64>,
    vertices: Vec<Option<u64>>,
    edges: Vec<Option<u64>>,
    /// Entity of each face written.
    faces: Vec<Option<u64>>,
}

impl Text {
    fn new(scale: f64) -> Text {
        Text {
            scale,
            lines: Vec::new(),
            next: 1,
        }
    }

    fn add(&mut self, body: String) -> u64 {
        let id = self.next;
        self.next += 1;
        self.lines.push(format!("#{id}={body};"));
        id
    }

    fn shared(&mut self) -> Shared {
        let app = self.add(
            "APPLICATION_CONTEXT('core data for automotive mechanical design processes')".into(),
        );
        self.add(format!(
            "APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#{app})"
        ));
        let product = self.add(format!("PRODUCT_CONTEXT('',#{app},'mechanical')"));
        Shared { app, product }
    }

    /// The only product of a file: its `PRODUCT_DEFINITION_SHAPE`.
    fn shared_product(&mut self, name: &str) -> u64 {
        let shared = self.shared();
        self.product(name, name, &shared).1
    }

    /// A product: its definition and the definition's shape.
    fn product(&mut self, id: &str, name: &str, shared: &Shared) -> (u64, u64) {
        let (id, name) = (format_string(id), format_string(name));
        let product = self.add(format!("PRODUCT({id},{name},'',(#{}))", shared.product));
        self.add(format!(
            "PRODUCT_RELATED_PRODUCT_CATEGORY('part',$,(#{product}))"
        ));
        let pdf = self.add(format!("PRODUCT_DEFINITION_FORMATION('','',#{product})"));
        let pdc = self.add(format!(
            "PRODUCT_DEFINITION_CONTEXT('part definition',#{},'design')",
            shared.app
        ));
        let pd = self.add(format!("PRODUCT_DEFINITION('design','',#{pdf},#{pdc})"));
        let shape = self.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"));
        (pd, shape)
    }

    fn context(&mut self, unit: LengthUnit) -> u64 {
        let length = self.add(format!(
            "( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT({},.METRE.) )",
            unit.prefix()
        ));
        let angle = self.add("( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) )".into());
        let solid = self.add("( NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT() )".into());
        let uncertainty = self.add(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({}),#{length},'distance_accuracy_value','kernel linear resolution')",
            format_real(unit.uncertainty())
        ));
        self.add(format!(
            "( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{uncertainty})) GLOBAL_UNIT_ASSIGNED_CONTEXT((#{length},#{angle},#{solid})) REPRESENTATION_CONTEXT('','3D') )"
        ))
    }

    fn length(&self, x: f64) -> String {
        format_real(x * self.scale)
    }

    fn point(&mut self, p: Point3) -> u64 {
        let body = format!(
            "CARTESIAN_POINT('',({},{},{}))",
            self.length(p.x),
            self.length(p.y),
            self.length(p.z)
        );
        self.add(body)
    }

    fn direction(&mut self, d: Vec3) -> u64 {
        self.add(format!(
            "DIRECTION('',({},{},{}))",
            format_real(d.x),
            format_real(d.y),
            format_real(d.z)
        ))
    }

    fn placement(&mut self, f: &Frame) -> u64 {
        let p = self.point(f.origin());
        let z = self.direction(f.z());
        let x = self.direction(f.x());
        self.add(format!("AXIS2_PLACEMENT_3D('',#{p},#{z},#{x})"))
    }
}

impl<'a> Writer<'a> {
    fn new(brep: &'a Brep, text: Text) -> Result<Writer<'a>, StepWriteError> {
        validate(brep)?;
        let mut plan = Plan::new(brep);
        for fx in 0..brep.faces.len() {
            seam::plan_face(&mut plan, fx)?;
        }
        plan.pin_remaining_rings();
        Ok(Writer {
            splines: spline::splines(&plan)?,
            stretches: spline::stretches(&plan)?,
            text,
            surfaces: vec![None; brep.surfaces.len()],
            curves: BTreeMap::new(),
            vertices: vec![None; plan.vertices.len()],
            edges: vec![None; plan.edges.len()],
            faces: vec![None; brep.faces.len()],
            plan,
        })
    }

    fn surface_entity(&mut self, s: &BrepSurface) -> u64 {
        match s {
            BrepSurface::Plane(p) => {
                let a = self.text.placement(p.frame());
                self.text.add(format!("PLANE('',#{a})"))
            }
            BrepSurface::Cylinder(c) => {
                let a = self.text.placement(c.frame());
                let r = self.text.length(c.radius());
                self.text.add(format!("CYLINDRICAL_SURFACE('',#{a},{r})"))
            }
            BrepSurface::Cone(c) => {
                let a = self.text.placement(c.frame());
                let r = self.text.length(c.radius());
                let angle = format_real(c.half_angle());
                self.text
                    .add(format!("CONICAL_SURFACE('',#{a},{r},{angle})"))
            }
            BrepSurface::Sphere(c) => {
                let a = self.text.placement(c.frame());
                let r = self.text.length(c.radius());
                self.text.add(format!("SPHERICAL_SURFACE('',#{a},{r})"))
            }
            BrepSurface::Torus(c) => {
                let a = self.text.placement(c.frame());
                let big = self.text.length(c.major_radius());
                let small = self.text.length(c.minor_radius());
                self.text
                    .add(format!("TOROIDAL_SURFACE('',#{a},{big},{small})"))
            }
            BrepSurface::Spline(handle) => match self.plan.splines.surface(*handle) {
                Some(s) => {
                    let s = s.clone();
                    self.text.spline_surface(&s)
                }
                None => self.text.add("PLANE('',$)".into()),
            },
            // Refused by `validate`.
            _ => self.text.add("PLANE('',$)".into()),
        }
    }

    fn surface(&mut self, s: SurfaceRef) -> u64 {
        match s {
            SurfaceRef::Carrier(ix) => {
                if let Some(id) = self.surfaces[ix] {
                    return id;
                }
                let id = self.surface_entity(&self.plan.brep.surfaces[ix]);
                self.surfaces[ix] = Some(id);
                id
            }
            SurfaceRef::Own(s) => self.surface_entity(&s),
        }
    }

    fn curve(&mut self, c: CurveRef) -> u64 {
        if let Some(&id) = self.curves.get(&c) {
            return id;
        }
        let id = match *self.plan.curve(c) {
            BrepCurve::Line(l) => {
                let p = self.text.point(l.origin());
                let d = self.text.direction(l.dir());
                let v = self.text.add(format!("VECTOR('',#{d},1.)"));
                self.text.add(format!("LINE('',#{p},#{v})"))
            }
            BrepCurve::Circle(c) => {
                let a = self.text.placement(c.frame());
                let r = self.text.length(c.radius());
                self.text.add(format!("CIRCLE('',#{a},{r})"))
            }
            BrepCurve::Ellipse(e) => {
                let a = self.text.placement(e.frame());
                let r1 = self.text.length(e.major_radius());
                let r2 = self.text.length(e.minor_radius());
                self.text.add(format!("ELLIPSE('',#{a},{r1},{r2})"))
            }
            BrepCurve::Spline(handle) => match self.plan.splines.curve(handle) {
                Some(s) => {
                    let s = s.clone();
                    self.text.spline_curve(&s)
                }
                None => self.text.add("LINE('',$,$)".into()),
            },
            // Refused by `validate`, or written per edge as a B-spline.
            _ => self.text.add("LINE('',$,$)".into()),
        };
        self.curves.insert(c, id);
        id
    }

    fn vertex(&mut self, ix: usize) -> u64 {
        if let Some(id) = self.vertices[ix] {
            return id;
        }
        let pt = self.text.point(self.plan.vertices[ix]);
        let id = self.text.add(format!("VERTEX_POINT('',#{pt})"));
        self.vertices[ix] = Some(id);
        id
    }

    fn edge(&mut self, ix: usize) -> u64 {
        if let Some(id) = self.edges[ix] {
            return id;
        }
        let e = self.plan.edges[ix].clone();
        // Every ring is pinned before emission.
        let [s, t] = e.ends.unwrap_or([0, 0]);
        let (start, end) = (self.vertex(s), self.vertex(t));
        let c = match (self.splines.remove(&ix), self.stretches.remove(&ix)) {
            (Some(spline), _) => self.spline(&spline),
            (None, Some(stretch)) => self.text.spline_curve(&stretch),
            (None, None) => self.curve(e.curve),
        };
        let id = self
            .text
            .add(format!("EDGE_CURVE('',#{start},#{end},#{c},.T.)"));
        self.edges[ix] = Some(id);
        id
    }

    fn face(&mut self, ix: usize, cavity: bool) -> u64 {
        let face: PFace = self.plan.faces[ix].clone();
        let outer = outer_loop(&self.plan, &face);
        let mut bounds = Vec::new();
        for (li, b) in face.bounds.iter().enumerate() {
            let lp = match b {
                PBound::Edges(uses) => {
                    let uses: Vec<u64> = uses
                        .iter()
                        .map(|u| {
                            let e = self.edge(u.edge);
                            let o = bool_enum(u.forward);
                            self.text.add(format!("ORIENTED_EDGE('',*,*,#{e},{o})"))
                        })
                        .collect();
                    self.text.add(format!("EDGE_LOOP('',({}))", refs(&uses)))
                }
                PBound::Vertex(v) => {
                    let v = self.vertex(*v);
                    self.text.add(format!("VERTEX_LOOP('',#{v})"))
                }
            };
            let kind = if outer == Some(li) {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            };
            bounds.push(
                self.text
                    .add(format!("{kind}('',#{lp},{})", bool_enum(!cavity))),
            );
        }
        let s = self.surface(face.surface);
        let same_sense = (face.sense == Sense::Forward) != cavity;
        let id = self.text.add(format!(
            "ADVANCED_FACE('',({}),#{s},{})",
            refs(&bounds),
            bool_enum(same_sense)
        ));
        self.faces[ix] = Some(id);
        id
    }

    fn shell(&mut self, shell: &BrepShell, cavity: bool) -> u64 {
        let faces: Vec<u64> = shell.faces.iter().map(|f| self.face(f.0, cavity)).collect();
        self.text
            .add(format!("CLOSED_SHELL('',({}))", refs(&faces)))
    }

    /// `name` is already quoted.
    fn solid(&mut self, solid: &BrepSolid, name: &str) -> u64 {
        let outer = self.shell(&solid.outer, false);
        if solid.cavities.is_empty() {
            return self
                .text
                .add(format!("MANIFOLD_SOLID_BREP({name},#{outer})"));
        }
        let voids: Vec<u64> = solid
            .cavities
            .iter()
            .map(|c| {
                let s = self.shell(c, true);
                self.text
                    .add(format!("ORIENTED_CLOSED_SHELL('',*,#{s},.F.)"))
            })
            .collect();
        self.text.add(format!(
            "BREP_WITH_VOIDS({name},#{outer},({}))",
            refs(&voids)
        ))
    }
}

/// Index of the unique bound of a planar face with positive signed area
/// seen from the face's outward side; `None` for other carriers or
/// ambiguous faces.
fn outer_loop(plan: &Plan<'_>, face: &PFace) -> Option<usize> {
    let BrepSurface::Plane(plane) = plan.surface(face.surface) else {
        return None;
    };
    let normal = match face.sense {
        Sense::Forward => plane.frame().z(),
        Sense::Reversed => -plane.frame().z(),
    };
    let mut positive = face.bounds.iter().enumerate().filter(|(_, b)| match b {
        PBound::Edges(uses) => loop_area_vector(plan, uses).dot(normal) > 0.0,
        PBound::Vertex(_) => false,
    });
    match (positive.next(), positive.next()) {
        (Some((ix, _)), None) => Some(ix),
        _ => None,
    }
}

/// `½ ∮ p × dp` over a loop: line uses contribute `½ a × b`, conic arcs
/// `½ (c × (a Δcos t X + b Δsin t Y) + a b Δt Z)` on the curve's own frame.
fn loop_area_vector(plan: &Plan<'_>, uses: &[PUse]) -> Vec3 {
    let mut sum = Vec3::new(0.0, 0.0, 0.0);
    for &u in uses {
        let (ta, tb) = plan.window(u);
        sum += match plan.curve(plan.edges[u.edge].curve) {
            BrepCurve::Line(_) => plan.eval(u.edge, ta).cross(plan.eval(u.edge, tb)) * 0.5,
            BrepCurve::Circle(c) => conic_area_vector(c.frame(), c.radius(), c.radius(), ta, tb),
            BrepCurve::Ellipse(e) => {
                conic_area_vector(e.frame(), e.major_radius(), e.minor_radius(), ta, tb)
            }
            BrepCurve::Intersection(c) => section_area_vector(c, ta, tb),
            BrepCurve::Spline(handle) => match plan.splines.curve(*handle) {
                Some(c) => spline_area_vector(c, ta, tb),
                None => Vec3::new(0.0, 0.0, 0.0),
            },
            _ => Vec3::new(0.0, 0.0, 0.0),
        };
    }
    sum
}

fn conic_area_vector(f: &Frame, a: f64, b: f64, ta: f64, tb: f64) -> Vec3 {
    let (sa, ca) = math::sincos(ta);
    let (sb, cb) = math::sincos(tb);
    let chord = f.x() * (a * (cb - ca)) + f.y() * (b * (sb - sa));
    (f.origin().cross(chord) + f.z() * (a * b * (tb - ta))) * 0.5
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reals_use_shortest_round_trip_digits_with_a_decimal_point() {
        assert_eq!(format_real(1.0), "1.");
        assert_eq!(format_real(-2.5), "-2.5");
        assert_eq!(format_real(0.1), "0.1");
        assert_eq!(format_real(1e-8), "1.E-8");
        assert_eq!(format_real(-1.25e-7), "-1.25E-7");
        assert_eq!(format_real(1e20), "1.E20");
        assert_eq!(format_real(-0.0), "0.");
        assert_eq!(format_real(123456.75), "123456.75");
        for x in [0.1, 1.0 / 3.0, 2e-5, 6.02e23, -7.5e-300, 0.05] {
            let s = format_real(x).replace('E', "e");
            assert_eq!(s.parse::<f64>().expect("parse"), x);
        }
    }

    #[test]
    fn strings_escape_quotes_backslashes_and_non_ascii() {
        assert_eq!(format_string("a'b\\c"), "'a''b\\\\c'");
        assert_eq!(format_string("é€"), "'\\X2\\00E9\\X0\\\\X2\\20AC\\X0\\'");
        assert_eq!(format_string("x\u{1F600}"), "'x\\X4\\0001F600\\X0\\'");
    }
}
