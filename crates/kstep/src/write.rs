//! STEP (AP214, `AUTOMOTIVE_DESIGN`) export of analytic solids.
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
//! * Loops are written in the neutral order (interior on the left seen from
//!   outside), which is STEP's bound convention. On a plane the loop with
//!   positive signed area is the `FACE_OUTER_BOUND` (when exactly one has);
//!   cylinder loops are all `FACE_BOUND`: a full band has no outer loop and
//!   OpenCascade accepts the two ring bounds without a seam.
//! * `EDGE_CURVE.same_sense` is always `.T.`: neutral edges run along their
//!   carrier from `vertices[0]` to `vertices[1]`. `ORIENTED_EDGE.orientation`
//!   is `.T.` exactly for a `Forward` use. A ring edge is a closed
//!   `EDGE_CURVE` on one synthesized vertex at the circle's parameter origin.
//! * One `EDGE_CURVE` per edge, one `VERTEX_POINT` per vertex, one surface
//!   per `SurfaceIx`, one curve per `CurveIx`; entity names are assigned in a
//!   fixed traversal order and reals use shortest round-trip formatting, so
//!   output is byte-identical for identical input.

use kcore::math;
use kgeom::curve::{Circle, Curve, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Cylinder, Plane};
use kgeom::vec::{Point3, Vec3};
use kmodel::brep::{
    Brep, BrepCurve, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, EdgeSpan,
};
use ktopo::entity::Sense;

use crate::error::StepWriteError;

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
            LengthUnit::Metre => 1e-8,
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
    let (surfaces, curves) = validate(brep)?;
    let mut w = Writer {
        brep,
        support: surfaces,
        carrier: curves,
        scale: options.length_unit.per_metre(),
        lines: Vec::new(),
        next: 1,
        surfaces: vec![None; brep.surfaces.len()],
        curves: vec![None; brep.curves.len()],
        vertices: vec![None; brep.vertices.len()],
        edges: vec![None; brep.edges.len()],
    };
    let pds = w.product(options);
    let ctx = w.context(options.length_unit);
    let origin = w.placement(&Frame::world());
    let mut items = vec![origin];
    for solid in &brep.solids {
        items.push(w.solid(solid));
    }
    let rep = w.add(format!(
        "ADVANCED_BREP_SHAPE_REPRESENTATION('',({}),#{ctx})",
        refs(&items)
    ));
    w.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{pds},#{rep})"));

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
    for line in &w.lines {
        out.push_str(line);
        out.push('\n');
    }
    out.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    Ok(out)
}

fn refs(ids: &[u64]) -> String {
    ids.iter()
        .map(|id| format!("#{id}"))
        .collect::<Vec<_>>()
        .join(",")
}

/// Carrier curve classes the writer supports.
#[derive(Clone, Copy)]
enum Carrier {
    Line(Line),
    Circle(Circle),
}

/// Carrier surface classes the writer supports.
#[derive(Clone, Copy)]
enum Support {
    Plane(Plane),
    Cylinder(Cylinder),
}

type Carriers = (Vec<Support>, Vec<Carrier>);

fn validate(brep: &Brep) -> Result<Carriers, StepWriteError> {
    let oob = |table, index| StepWriteError::IndexOutOfRange { table, index };
    let mut curves = Vec::new();
    for (index, c) in brep.curves.iter().enumerate() {
        curves.push(match c {
            BrepCurve::Line(l) => Carrier::Line(*l),
            BrepCurve::Circle(c) => Carrier::Circle(*c),
            _ => {
                return Err(StepWriteError::UnsupportedCarrier {
                    table: "curves",
                    index,
                });
            }
        });
    }
    let mut surfaces = Vec::new();
    for (index, s) in brep.surfaces.iter().enumerate() {
        surfaces.push(match s {
            BrepSurface::Plane(p) => Support::Plane(*p),
            BrepSurface::Cylinder(c) => Support::Cylinder(*c),
            _ => {
                return Err(StepWriteError::UnsupportedCarrier {
                    table: "surfaces",
                    index,
                });
            }
        });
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
        let curve = curves.get(e.curve.0).ok_or(oob("curves", e.curve.0))?;
        match e.span {
            EdgeSpan::Bounded { vertices, .. } => {
                for v in vertices {
                    if v.0 >= brep.vertices.len() {
                        return Err(oob("vertices", v.0));
                    }
                }
            }
            EdgeSpan::Ring if matches!(curve, Carrier::Line(_)) => {
                return Err(StepWriteError::RingOnLine { edge: ix });
            }
            EdgeSpan::Ring => {}
        }
    }
    for (ix, f) in brep.faces.iter().enumerate() {
        if f.surface.0 >= brep.surfaces.len() {
            return Err(oob("surfaces", f.surface.0));
        }
        if f.loops.is_empty() {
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
    let frames = surfaces
        .iter()
        .map(|s| match s {
            Support::Plane(p) => (*p.frame(), 1.0),
            Support::Cylinder(c) => (*c.frame(), c.radius()),
        })
        .chain(curves.iter().map(|c| match c {
            Carrier::Line(l) => (Frame::world().with_origin(l.origin()), 1.0),
            Carrier::Circle(c) => (*c.frame(), c.radius()),
        }));
    for (frame, radius) in frames {
        if !finite3(frame.origin()) || !radius.is_finite() {
            return Err(StepWriteError::NonFinite {
                what: "carrier geometry",
            });
        }
    }
    Ok((surfaces, curves))
}

struct Writer<'a> {
    brep: &'a Brep,
    support: Vec<Support>,
    carrier: Vec<Carrier>,
    scale: f64,
    lines: Vec<String>,
    next: u64,
    surfaces: Vec<Option<u64>>,
    curves: Vec<Option<u64>>,
    vertices: Vec<Option<u64>>,
    edges: Vec<Option<u64>>,
}

impl Writer<'_> {
    fn add(&mut self, body: String) -> u64 {
        let id = self.next;
        self.next += 1;
        self.lines.push(format!("#{id}={body};"));
        id
    }

    fn product(&mut self, o: &WriteOptions) -> u64 {
        let name = format_string(&o.product_name);
        let app = self.add(
            "APPLICATION_CONTEXT('core data for automotive mechanical design processes')".into(),
        );
        self.add(format!(
            "APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#{app})"
        ));
        let pc = self.add(format!("PRODUCT_CONTEXT('',#{app},'mechanical')"));
        let product = self.add(format!("PRODUCT({name},{name},'',(#{pc}))"));
        self.add(format!(
            "PRODUCT_RELATED_PRODUCT_CATEGORY('part',$,(#{product}))"
        ));
        let pdf = self.add(format!("PRODUCT_DEFINITION_FORMATION('','',#{product})"));
        let pdc = self.add(format!(
            "PRODUCT_DEFINITION_CONTEXT('part definition',#{app},'design')"
        ));
        let pd = self.add(format!("PRODUCT_DEFINITION('design','',#{pdf},#{pdc})"));
        self.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"))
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

    fn surface(&mut self, ix: usize) -> u64 {
        if let Some(id) = self.surfaces[ix] {
            return id;
        }
        let id = match self.support[ix] {
            Support::Plane(p) => {
                let a = self.placement(p.frame());
                self.add(format!("PLANE('',#{a})"))
            }
            Support::Cylinder(c) => {
                let a = self.placement(c.frame());
                let r = self.length(c.radius());
                self.add(format!("CYLINDRICAL_SURFACE('',#{a},{r})"))
            }
        };
        self.surfaces[ix] = Some(id);
        id
    }

    fn curve(&mut self, ix: usize) -> u64 {
        if let Some(id) = self.curves[ix] {
            return id;
        }
        let id = match self.carrier[ix] {
            Carrier::Line(l) => {
                let p = self.point(l.origin());
                let d = self.direction(l.dir());
                let v = self.add(format!("VECTOR('',#{d},1.)"));
                self.add(format!("LINE('',#{p},#{v})"))
            }
            Carrier::Circle(c) => {
                let a = self.placement(c.frame());
                let r = self.length(c.radius());
                self.add(format!("CIRCLE('',#{a},{r})"))
            }
        };
        self.curves[ix] = Some(id);
        id
    }

    fn vertex_at(&mut self, p: Point3) -> u64 {
        let pt = self.point(p);
        self.add(format!("VERTEX_POINT('',#{pt})"))
    }

    fn vertex(&mut self, ix: usize) -> u64 {
        if let Some(id) = self.vertices[ix] {
            return id;
        }
        let id = self.vertex_at(self.brep.vertices[ix].point);
        self.vertices[ix] = Some(id);
        id
    }

    fn edge(&mut self, ix: usize) -> u64 {
        if let Some(id) = self.edges[ix] {
            return id;
        }
        let e = &self.brep.edges[ix];
        let (start, end) = match e.span {
            EdgeSpan::Bounded { vertices, .. } => {
                (self.vertex(vertices[0].0), self.vertex(vertices[1].0))
            }
            EdgeSpan::Ring => {
                let origin = match &self.carrier[e.curve.0] {
                    Carrier::Circle(c) => c.eval(0.0),
                    Carrier::Line(l) => l.origin(),
                };
                let v = self.vertex_at(origin);
                (v, v)
            }
        };
        let c = self.curve(e.curve.0);
        let id = self.add(format!("EDGE_CURVE('',#{start},#{end},#{c},.T.)"));
        self.edges[ix] = Some(id);
        id
    }

    fn face(&mut self, ix: usize, cavity: bool) -> u64 {
        let face = &self.brep.faces[ix];
        let outer = outer_loop(self.brep, &self.support, &self.carrier, face);
        let mut bounds = Vec::new();
        for (li, l) in face.loops.iter().enumerate() {
            let uses: Vec<u64> = l
                .uses
                .iter()
                .map(|u| {
                    let e = self.edge(u.edge.0);
                    let o = bool_enum(u.sense == Sense::Forward);
                    self.add(format!("ORIENTED_EDGE('',*,*,#{e},{o})"))
                })
                .collect();
            let lp = self.add(format!("EDGE_LOOP('',({}))", refs(&uses)));
            let kind = if outer == Some(li) {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            };
            bounds.push(self.add(format!("{kind}('',#{lp},{})", bool_enum(!cavity))));
        }
        let s = self.surface(face.surface.0);
        let same_sense = (face.sense == Sense::Forward) != cavity;
        self.add(format!(
            "ADVANCED_FACE('',({}),#{s},{})",
            refs(&bounds),
            bool_enum(same_sense)
        ))
    }

    fn shell(&mut self, shell: &BrepShell, cavity: bool) -> u64 {
        let faces: Vec<u64> = shell.faces.iter().map(|f| self.face(f.0, cavity)).collect();
        self.add(format!("CLOSED_SHELL('',({}))", refs(&faces)))
    }

    fn solid(&mut self, solid: &BrepSolid) -> u64 {
        let outer = self.shell(&solid.outer, false);
        if solid.cavities.is_empty() {
            return self.add(format!("MANIFOLD_SOLID_BREP('',#{outer})"));
        }
        let voids: Vec<u64> = solid
            .cavities
            .iter()
            .map(|c| {
                let s = self.shell(c, true);
                self.add(format!("ORIENTED_CLOSED_SHELL('',*,#{s},.F.)"))
            })
            .collect();
        self.add(format!("BREP_WITH_VOIDS('',#{outer},({}))", refs(&voids)))
    }
}

/// Index of the unique loop of a planar face with positive signed area seen
/// from the face's outward side; `None` for cylinders or ambiguous faces.
fn outer_loop(
    brep: &Brep,
    support: &[Support],
    carrier: &[Carrier],
    face: &BrepFace,
) -> Option<usize> {
    let Support::Plane(plane) = support[face.surface.0] else {
        return None;
    };
    let normal = match face.sense {
        Sense::Forward => plane.frame().z(),
        Sense::Reversed => -plane.frame().z(),
    };
    let mut positive = face
        .loops
        .iter()
        .enumerate()
        .filter(|(_, l)| loop_area_vector(brep, carrier, l).dot(normal) > 0.0);
    match (positive.next(), positive.next()) {
        (Some((ix, _)), None) => Some(ix),
        _ => None,
    }
}

/// `½ ∮ p × dp` over a loop: line uses contribute `½ a × b`, arc uses
/// `½ (r c × (ρ(θb) − ρ(θa)) + r² Δθ z)` on the circle's own frame.
fn loop_area_vector(brep: &Brep, carrier: &[Carrier], l: &BrepLoop) -> Vec3 {
    let mut sum = Vec3::new(0.0, 0.0, 0.0);
    for u in &l.uses {
        let e = &brep.edges[u.edge.0];
        let forward = u.sense == Sense::Forward;
        match (&carrier[e.curve.0], e.span) {
            (Carrier::Line(_), EdgeSpan::Bounded { vertices, .. }) => {
                let (a, b) = (
                    brep.vertices[vertices[0].0].point,
                    brep.vertices[vertices[1].0].point,
                );
                let (a, b) = if forward { (a, b) } else { (b, a) };
                sum += a.cross(b) * 0.5;
            }
            (Carrier::Circle(c), span) => {
                let (t0, t1) = match span {
                    EdgeSpan::Bounded { range, .. } => range,
                    EdgeSpan::Ring => (0.0, core::f64::consts::TAU),
                };
                let (ta, tb) = if forward { (t0, t1) } else { (t1, t0) };
                sum += arc_area_vector(c, ta, tb);
            }
            (Carrier::Line(_), EdgeSpan::Ring) => {}
        }
    }
    sum
}

fn arc_area_vector(c: &Circle, ta: f64, tb: f64) -> Vec3 {
    let f = c.frame();
    let r = c.radius();
    let rho = |t: f64| {
        let (s, co) = math::sincos(t);
        f.x() * co + f.y() * s
    };
    (f.origin().cross(rho(tb) - rho(ta)) * r + f.z() * (r * r * (tb - ta))) * 0.5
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
