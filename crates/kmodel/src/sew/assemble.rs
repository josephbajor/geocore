//! From matched edges to checked solids: vertices, sides, bodies, nesting.

use std::collections::{BTreeMap, VecDeque};

use kcore::tolerance::Tolerances;
use kgeom::vec::{Point3, Vec3};
use ktopo::entity::Sense;

use super::carrier::settle;
use super::cluster::{root, union};
use super::curve::{Curves, period};
use super::input::Table;
use super::nest;
use super::pair::Matched;
use super::{Embedding, SewError, Sewn, Side};
use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, BrepVertex,
    CurveIx, EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};
use crate::check::{BrepCheckError, check_brep, check_orientation};
use crate::embed::{EmbedError, Entity, GapKind, check_embedding};
use crate::geom::Surface;
use crate::measure::face_terms;
use crate::normalize::normalize_traced;
use crate::numeric::{iabs, point_distance};

pub(super) fn assemble(table: &Table<'_>, matched: Matched) -> Result<Sewn, SewError> {
    let tolerances = Tolerances::with_linear(table.tolerance).map_err(|_| SewError::Tolerance)?;
    let deviation = matched
        .edges
        .iter()
        .map(|e| e.derived.deviation)
        .fold(0.0, f64::max);
    let (mut raw, senses) = tables(table, &matched)?;
    let mut flipped = sides(table, &matched, &senses)?;
    for (face, _) in raw.faces.iter_mut().zip(&flipped).filter(|(_, f)| **f) {
        turn(face);
    }
    let bodies = bodies(table, &matched);
    raw.solids = bodies
        .iter()
        .map(|b| solid(b.clone(), Vec::new()))
        .collect();
    let normal =
        normalize_traced(&raw, tolerances).map_err(|error| SewError::Normalize { error })?;
    let faces = face_map(table, &matched, &normal.face_origin, raw.faces.len());
    let mut brep = normal.brep;
    let mut shells: Vec<Vec<FaceIx>> = brep.solids.drain(..).map(|s| s.outer.faces).collect();

    // Every body outwards first; cavities are turned once they are known.
    let mut inward = Vec::with_capacity(shells.len());
    for (shell, body) in shells.iter().zip(&bodies) {
        let volume = signed_volume(&brep, shell).map_err(|e| match e {
            None => SewError::NoVolume { face: body[0].0 },
            Some(error) => SewError::Form {
                error,
                brep: Box::new(brep.clone()),
            },
        })?;
        inward.push(volume < 0.0);
    }
    let mut reverse = |brep: &mut Brep, k: usize| {
        for f in &shells[k] {
            turn(&mut brep.faces[f.0]);
        }
        for f in &bodies[k] {
            flipped[f.0] = !flipped[f.0];
        }
    };
    for (k, _) in inward.iter().enumerate().filter(|(_, i)| **i) {
        reverse(&mut brep, k);
    }
    let around =
        nest::parents(&brep, &shells, table.tolerance).map_err(|pair| SewError::Nesting {
            faces: pair.map(|k| bodies[k][0].0),
        })?;
    for (k, _) in around.iter().enumerate().filter(|(_, a)| a.cavity) {
        reverse(&mut brep, k);
    }
    let mut place = vec![usize::MAX; shells.len()];
    for (k, a) in around.iter().enumerate() {
        if !a.cavity {
            place[k] = brep.solids.len();
            let own = core::mem::take(&mut shells[k]);
            brep.solids.push(solid(own, Vec::new()));
        }
    }
    for (k, a) in around.iter().enumerate() {
        if let (true, Some(parent)) = (a.cavity, a.parent) {
            let faces = core::mem::take(&mut shells[k]);
            brep.solids[place[parent]]
                .cavities
                .push(BrepShell { faces });
        }
    }
    let embedding = certify(&brep, tolerances, &faces)?;
    Ok(Sewn {
        brep,
        faces,
        flipped: (0..flipped.len()).filter(|&f| flipped[f]).collect(),
        deviation,
        embedding,
    })
}

pub(super) fn relative_sides(table: &Table<'_>, matched: &Matched) -> Result<Vec<Side>, SewError> {
    let turned = sides(table, matched, &tables(table, matched)?.1)?;
    let mut out: Vec<Side> = turned
        .into_iter()
        .map(|turned| Side { body: 0, turned })
        .collect();
    for (body, faces) in bodies(table, matched).iter().enumerate() {
        for f in faces {
            out[f.0].body = body;
        }
    }
    Ok(out)
}

fn solid(faces: Vec<FaceIx>, cavities: Vec<BrepShell>) -> BrepSolid {
    BrepSolid {
        outer: BrepShell { faces },
        cavities,
    }
}

/// Show the other side of a face.
fn turn(face: &mut BrepFace) {
    face.sense = face.sense.flipped();
    for l in &mut face.loops {
        l.uses.reverse();
        for u in &mut l.uses {
            u.sense = u.sense.flipped();
        }
    }
}

/// The shared tables, faces in input order; also the sense in which every
/// piece uses its edge.
fn tables(table: &Table<'_>, matched: &Matched) -> Result<(Brep, Vec<Sense>), SewError> {
    let forward = |i: usize| table.uses[matched.pieces[i].of].sense == Sense::Forward;
    let mut edge_of = vec![usize::MAX; matched.pieces.len()];
    let mut senses = vec![Sense::Forward; matched.pieces.len()];
    for (e, edge) in matched.edges.iter().enumerate() {
        for (i, along) in edge.pieces.into_iter().zip(edge.derived.along) {
            edge_of[i] = e;
            if forward(i) != along {
                senses[i] = Sense::Reversed;
            }
        }
    }
    let corners = corners(matched, &forward);
    let points = vertices(table, matched, &corners)?;

    let mut brep = Brep {
        vertices: points
            .iter()
            .map(|p| BrepVertex {
                point: *p,
                source: None,
            })
            .collect(),
        ..Brep::default()
    };
    let mut curve_at: BTreeMap<usize, BrepCurve> = BTreeMap::new();
    for (e, edge) in matched.edges.iter().enumerate() {
        let d = &edge.derived;
        let span = match corners.of_edge[e] {
            None => EdgeSpan::Ring,
            Some([a, b]) => {
                let lost = || SewError::InvalidUse {
                    at: table.uses[matched.pieces[edge.pieces[0]].of].at,
                    reason: "an end was not located on the edge's curve",
                };
                let start =
                    settle(table.curves, &d.curve, points[a], d.range.0).ok_or_else(lost)?;
                let end = if a == b {
                    start + period(&d.curve)
                } else {
                    settle(table.curves, &d.curve, points[b], d.range.1).ok_or_else(lost)?
                };
                EdgeSpan::Bounded {
                    range: (start, end),
                    vertices: [VertexIx(a), VertexIx(b)],
                }
            }
        };
        // Only the splines used go along.
        let mut carrier = d.curve;
        if let BrepCurve::Spline(handle) = d.curve
            && let Some(spline) = table.splines.curve(handle)
        {
            carrier = *curve_at
                .entry(handle.index)
                .or_insert_with(|| brep.splines.add_curve(spline.clone()));
        }
        brep.edges.push(BrepEdge {
            curve: curve_index(&mut brep.curves, &carrier),
            span,
            sources: Vec::new(),
        });
    }
    let mut surface_at = vec![usize::MAX; table.faces.len()];
    for (f, face) in table.faces.iter().enumerate() {
        let slot = &mut surface_at[table.surface[f]];
        if *slot == usize::MAX {
            *slot = brep.surfaces.len();
            let mut surface = face.surface;
            if let BrepSurface::Spline(handle) = surface
                && let Some(spline) = table.splines.surface(handle)
            {
                surface = brep.splines.add_surface(spline.clone());
            }
            brep.surfaces.push(surface);
        }
        brep.faces.push(BrepFace {
            surface: SurfaceIx(*slot),
            sense: face.sense,
            loops: Vec::with_capacity(face.loops.len()),
            sources: Vec::new(),
        });
    }
    for ((face, _), pieces) in table.loops.iter().zip(&matched.loops) {
        let uses = pieces
            .iter()
            .map(|&i| EdgeUse {
                edge: EdgeIx(edge_of[i]),
                sense: senses[i],
            })
            .collect();
        brep.faces[*face].loops.push(BrepLoop { uses });
    }
    Ok((brep, senses))
}

/// Edges cut from one curve follow each other often enough to share it.
fn curve_index(curves: &mut Vec<BrepCurve>, c: &BrepCurve) -> CurveIx {
    const RECENT: usize = 8;
    let from = curves.len().saturating_sub(RECENT);
    match curves[from..].iter().position(|k| k == c) {
        Some(k) => CurveIx(from + k),
        None => {
            curves.push(*c);
            CurveIx(curves.len() - 1)
        }
    }
}

/// The vertices of the result: one per fan of faces, so bodies that only
/// touch at a point do not share it.
struct Corners {
    /// Vertex at the start and end of every edge.
    of_edge: Vec<Option<[usize; 2]>>,
    /// Vertex at both ends of every piece's range.
    of_node: Vec<usize>,
    count: usize,
}

fn corners(matched: &Matched, forward: &dyn Fn(usize) -> bool) -> Corners {
    let n = matched.pieces.len();
    let mut parent: Vec<usize> = (0..2 * n).collect();
    let bounded = |i: usize| matched.pieces[i].ends.is_some();
    for l in &matched.loops {
        for (k, &i) in l.iter().enumerate() {
            let j = l[(k + 1) % l.len()];
            if bounded(i) && bounded(j) {
                let leave = 2 * i + usize::from(forward(i));
                let enter = 2 * j + usize::from(!forward(j));
                union(&mut parent, leave, enter);
            }
        }
    }
    let node = |i: usize, along: bool, end: usize| 2 * i + if along { end } else { 1 - end };
    for e in &matched.edges {
        let ([p, q], [a, b]) = (e.pieces, e.derived.along);
        if !bounded(p) {
            continue;
        }
        for end in [0, 1] {
            union(&mut parent, node(p, a, end), node(q, b, end));
        }
        if e.derived.ends.is_some_and(|v| v[0] == v[1]) {
            union(&mut parent, 2 * p, 2 * p + 1);
        }
    }
    let mut number = vec![usize::MAX; 2 * n];
    let mut of_node = vec![usize::MAX; 2 * n];
    let mut count = 0;
    for i in (0..n).filter(|&i| bounded(i)) {
        for k in [2 * i, 2 * i + 1] {
            let r = root(&mut parent, k);
            if number[r] == usize::MAX {
                number[r] = count;
                count += 1;
            }
            of_node[k] = number[r];
        }
    }
    let of_edge = matched
        .edges
        .iter()
        .map(|e| {
            let (p, a) = (e.pieces[0], e.derived.along[0]);
            bounded(p).then(|| [0, 1].map(|end| of_node[node(p, a, end)]))
        })
        .collect();
    Corners {
        of_edge,
        of_node,
        count,
    }
}

/// Place every vertex where its edges meet and check the given points.
fn vertices(
    table: &Table<'_>,
    matched: &Matched,
    corners: &Corners,
) -> Result<Vec<Point3>, SewError> {
    let mut start = vec![Point3::new(0.0, 0.0, 0.0); corners.count];
    for (i, p) in matched.pieces.iter().enumerate() {
        for (end, v) in p.ends.into_iter().flatten().enumerate() {
            start[corners.of_node[2 * i + end]] = table.vertices.points[v];
        }
    }
    let mut around: Vec<Vec<(usize, f64)>> = vec![Vec::new(); corners.count];
    for (e, ends) in corners.of_edge.iter().enumerate() {
        let range = matched.edges[e].derived.range;
        let Some([a, b]) = *ends else { continue };
        around[a].push((e, range.0));
        if b != a {
            around[b].push((e, range.1));
        }
    }
    let points: Vec<Point3> = start
        .into_iter()
        .zip(&around)
        .map(|(p, near)| {
            let curves: Vec<(&BrepCurve, f64)> = near
                .iter()
                .map(|&(e, t)| (&matched.edges[e].derived.curve, t))
                .collect();
            meeting(table.curves, p, curves)
        })
        .collect();
    // The pieces of a use follow each other.
    let mut first = vec![usize::MAX; table.uses.len()];
    let mut last = vec![0; table.uses.len()];
    for (i, p) in matched.pieces.iter().enumerate() {
        first[p.of] = first[p.of].min(i);
        last[p.of] = i;
    }
    for pair in table.points.chunks_exact(2) {
        let of = pair[0].1;
        let nodes = [2 * first[of], 2 * last[of] + 1];
        for ((given, _), node) in pair.iter().zip(nodes) {
            let at = points[corners.of_node[node]];
            let distance = point_distance(*given, at).hi();
            if distance.is_nan() || distance > table.tolerance {
                return Err(SewError::VertexSpread {
                    at,
                    distance,
                    given: table.uses[of].at,
                });
            }
        }
    }
    Ok(points)
}

/// The point nearest to several curves in the least-squares sense, from `p`.
///
/// Each step solves the normal equations of the distances to the curves'
/// tangents, weighted against moving at all: in a direction no curve fixes
/// (along a single curve) the point stays, in the others the weight only
/// slows convergence.
fn meeting(on: Curves<'_>, mut p: Point3, mut curves: Vec<(&BrepCurve, f64)>) -> Point3 {
    const HOLD: f64 = 1e-4;
    const STEPS: usize = 60;
    let scale = p.to_array().iter().fold(1e-3, |m: f64, c| m.max(c.abs()));
    for _ in 0..STEPS {
        // Upper triangle of the matrix, and the right-hand side.
        let mut m = [HOLD, 0.0, 0.0, HOLD, 0.0, HOLD];
        let mut rhs = Vec3::new(0.0, 0.0, 0.0);
        for (curve, t) in &mut curves {
            let Some(at) = on.foot_near(curve, p, *t) else {
                continue;
            };
            *t = at;
            let d = on.tangent(curve, at);
            let r = on.eval(curve, at) - p;
            rhs += r - d * r.dot(d);
            let terms = [
                1.0 - d.x * d.x,
                -d.x * d.y,
                -d.x * d.z,
                1.0 - d.y * d.y,
                -d.y * d.z,
                1.0 - d.z * d.z,
            ];
            m.iter_mut().zip(terms).for_each(|(a, b)| *a += b);
        }
        let rows = [
            Vec3::new(m[0], m[1], m[2]),
            Vec3::new(m[1], m[3], m[4]),
            Vec3::new(m[2], m[4], m[5]),
        ];
        let minors = [
            rows[1].cross(rows[2]),
            rows[2].cross(rows[0]),
            rows[0].cross(rows[1]),
        ];
        let det = rows[0].dot(minors[0]);
        let step = (minors[0] * rhs.x + minors[1] * rhs.y + minors[2] * rhs.z) / det;
        let size = step.norm();
        if !size.is_finite() {
            break;
        }
        p += step;
        if size <= 1e-16 * scale {
            break;
        }
    }
    p
}

/// Turn faces until the two uses of every edge run against each other:
/// which faces to turn, keeping the first face of every body.
fn sides(table: &Table<'_>, matched: &Matched, senses: &[Sense]) -> Result<Vec<bool>, SewError> {
    let mut with: Vec<Vec<(usize, bool, usize)>> = vec![Vec::new(); table.faces.len()];
    let conflict = |e: usize| SewError::NotOrientable {
        uses: matched.edges[e]
            .pieces
            .map(|i| table.uses[matched.pieces[i].of].at),
    };
    for (e, edge) in matched.edges.iter().enumerate() {
        let [p, q] = edge.pieces;
        let [f, g] = [p, q].map(|i| table.face_of(&matched.pieces[i]));
        let turn = senses[p] == senses[q];
        if f == g {
            if turn {
                return Err(conflict(e));
            }
            continue;
        }
        with[f].push((g, turn, e));
        with[g].push((f, turn, e));
    }
    let mut flip: Vec<Option<bool>> = vec![None; table.faces.len()];
    for first in 0..flip.len() {
        if flip[first].is_some() {
            continue;
        }
        flip[first] = Some(false);
        let mut queue = VecDeque::from([(first, false)]);
        while let Some((f, own)) = queue.pop_front() {
            for &(g, turn, e) in &with[f] {
                let want = own != turn;
                match flip[g] {
                    None => {
                        flip[g] = Some(want);
                        queue.push_back((g, want));
                    }
                    Some(have) if have != want => return Err(conflict(e)),
                    Some(_) => {}
                }
            }
        }
    }
    Ok(flip.into_iter().map(|f| f == Some(true)).collect())
}

/// Faces connected through edges, by their first face.
fn bodies(table: &Table<'_>, matched: &Matched) -> Vec<Vec<FaceIx>> {
    let n = table.faces.len();
    let mut parent: Vec<usize> = (0..n).collect();
    for e in &matched.edges {
        let [f, g] = e.pieces.map(|i| table.face_of(&matched.pieces[i]));
        union(&mut parent, f, g);
    }
    let mut number = vec![usize::MAX; n];
    let mut out: Vec<Vec<FaceIx>> = Vec::new();
    for f in 0..n {
        let r = root(&mut parent, f);
        if number[r] == usize::MAX {
            number[r] = out.len();
            out.push(Vec::new());
        }
        out[number[r]].push(FaceIx(f));
    }
    out
}

/// The output face of every input face. Normalization names one origin per
/// face; the other pieces of a periodic face are its neighbours on the same
/// carrier.
fn face_map(table: &Table<'_>, matched: &Matched, origin: &[FaceIx], n: usize) -> Vec<FaceIx> {
    let mut out = vec![usize::MAX; n];
    for (k, f) in origin.iter().enumerate() {
        out[f.0] = k;
    }
    let mut pieces: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (i, p) in matched.pieces.iter().enumerate() {
        let face = table.face_of(p);
        if out[face] == usize::MAX {
            pieces[face].push(i);
        }
    }
    // Whether the boundary of a joined face lies on another one's surface.
    let continues = |f: usize, g: usize| {
        if table.surface[f] == table.surface[g] {
            return true;
        }
        let [own, other] = [f, g].map(|f| &table.faces[f].surface);
        one_class(own, other)
            && Surface::of(other).is_some_and(|other| {
                pieces[f].iter().all(|&i| {
                    let p = table.middle(&matched.pieces[i]);
                    iabs(other.signed_dist(p)).lo() <= 4.0 * table.tolerance
                })
            })
    };
    let mut parent: Vec<usize> = (0..n).collect();
    for e in &matched.edges {
        let [f, g] = e.pieces.map(|i| table.face_of(&matched.pieces[i]));
        let joined = [f, g].map(|f| out[f] == usize::MAX);
        if (joined[0] || joined[1])
            && (!joined[0] || continues(f, g))
            && (!joined[1] || continues(g, f))
        {
            union(&mut parent, f, g);
        }
    }
    let mut found = vec![usize::MAX; n];
    for (f, own) in out.iter().enumerate() {
        let r = root(&mut parent, f);
        found[r] = found[r].min(*own);
    }
    (0..n)
        .map(|f| {
            let own = if out[f] == usize::MAX {
                found[root(&mut parent, f)]
            } else {
                out[f]
            };
            FaceIx(own)
        })
        .collect()
}

/// Same periodic class, with the same radii.
fn one_class(a: &BrepSurface, b: &BrepSurface) -> bool {
    let near = |x: f64, y: f64| (x - y).abs() <= 1e-6 * (x.abs() + y.abs());
    match (a, b) {
        (BrepSurface::Cylinder(x), BrepSurface::Cylinder(y)) => near(x.radius(), y.radius()),
        (BrepSurface::Cone(x), BrepSurface::Cone(y)) => near(x.half_angle(), y.half_angle()),
        (BrepSurface::Sphere(x), BrepSurface::Sphere(y)) => near(x.radius(), y.radius()),
        (BrepSurface::Torus(x), BrepSurface::Torus(y)) => {
            near(x.minor_radius(), y.minor_radius()) && near(x.major_radius(), y.major_radius())
        }
        _ => false,
    }
}

/// Enclosed volume of a closed shell. `None`: too small to have a certain
/// sign.
fn signed_volume(brep: &Brep, shell: &[FaceIx]) -> Result<f64, Option<BrepCheckError>> {
    const FLOOR: f64 = 1e-13;
    let (mut volume, mut size) = (0.0_f64, 0.0_f64);
    for f in shell {
        let terms =
            face_terms(brep, f.0).map_err(|_| Some(BrepCheckError::FaceNotMeasurable(*f)))?;
        volume += terms.volume;
        size += terms.volume.abs();
    }
    if volume.is_finite() && volume.abs() > FLOOR * size * (1.0 + shell.len() as f64) {
        Ok(volume)
    } else {
        Err(None)
    }
}

fn certify(brep: &Brep, tolerances: Tolerances, faces: &[FaceIx]) -> Result<Embedding, SewError> {
    check_brep(brep, tolerances)
        .and_then(|()| check_orientation(brep, tolerances))
        .map_err(|error| SewError::Form {
            error,
            brep: Box::new(brep.clone()),
        })?;
    match check_embedding(brep, tolerances) {
        Ok(()) => Ok(Embedding::Certified),
        Err(EmbedError::Indeterminate(i)) if i.kind == GapKind::SplineCarrier => {
            Ok(Embedding::NotRead)
        }
        Err(error) => Err(SewError::Embedding {
            faces: concerned(brep, &error, faces),
            error: Box::new(error),
            brep: Box::new(brep.clone()),
        }),
    }
}

/// Input faces an embedding finding speaks about.
fn concerned(brep: &Brep, error: &EmbedError, faces: &[FaceIx]) -> Vec<usize> {
    let entities = match error {
        EmbedError::Violation(v) => v.entities,
        EmbedError::Indeterminate(i) => i.entities,
        EmbedError::Form(_) => return Vec::new(),
    };
    let uses = |f: FaceIx, hit: &dyn Fn(EdgeIx) -> bool| {
        let loops = &brep.faces[f.0].loops;
        loops.iter().flat_map(|l| &l.uses).any(|u| hit(u.edge))
    };
    let ends = |e: EdgeIx, v: VertexIx| match brep.edges[e.0].span {
        EdgeSpan::Bounded { vertices, .. } => vertices.contains(&v),
        EdgeSpan::Ring => false,
    };
    let named = |f: FaceIx| {
        entities.iter().any(|entity| match *entity {
            Entity::Face(g) | Entity::Loop { face: g, .. } => f == g,
            Entity::Edge(e) => uses(f, &|x| x == e),
            Entity::Vertex(v) => uses(f, &|x| ends(x, v)),
            Entity::Shell { solid, shell } => {
                let s = &brep.solids[solid];
                let shell = match shell {
                    0 => Some(&s.outer),
                    k => s.cavities.get(k - 1),
                };
                shell.is_some_and(|s| s.faces.contains(&f))
            }
            Entity::Solid(s) => brep.solids[s].outer.faces.contains(&f),
        })
    };
    let hit: Vec<bool> = (0..brep.faces.len()).map(|f| named(FaceIx(f))).collect();
    (0..faces.len()).filter(|&i| hit[faces[i].0]).collect()
}
