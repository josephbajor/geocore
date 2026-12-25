//! Facade reproducers of the defects found by the chain campaign.
//!
//! Each line prints what the kernel does and what is right (closed form).
//! The same constructions are pinned as recipes in
//! `tests/fixtures/chain/wrong.txt` and `recipes.txt`; delete a function here
//! when its defect is fixed (W1 to W4, W7, W8, R1 and R2 are).

use std::error::Error;

use kernel::{
    BlendEdgesRequest, BlockRequest, BodyId, BooleanBodiesRequest, BooleanOperation,
    BooleanOutcome, BooleanStrategy, ConeRequest, CylinderRequest, EdgeBlendShape, EdgeId,
    ExtrudeRegionRequest, Frame, Kernel, MeasureBodyRequest, PartId, PlanarRegion, Point2, Point3,
    Session, Vec3,
};

type Outcome<T> = Result<T, Box<dyn Error>>;

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// Frame at `origin` with the given axis and X direction.
fn frame(origin: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    Frame::new(Point3::from_array(origin), z, x).expect("orthonormal axes")
}

/// One part and shorthands for its operations.
struct Bench {
    session: Session,
    part: PartId,
}

impl Bench {
    fn new() -> Self {
        let mut session = Kernel::new().create_session();
        let part = session.create_part();
        Self { session, part }
    }

    fn block(&mut self, at: Frame, size: [f64; 3]) -> Outcome<BodyId> {
        let mut edit = self.session.edit_part(self.part.clone())?;
        let made = edit.create_block(BlockRequest::new(at, size))?;
        Ok(made.into_result()?.body())
    }

    fn cylinder(&mut self, at: Frame, radius: f64, height: f64) -> Outcome<BodyId> {
        let mut edit = self.session.edit_part(self.part.clone())?;
        let made = edit.create_cylinder(CylinderRequest::new(at, radius, height))?;
        Ok(made.into_result()?.body())
    }

    fn cone(&mut self, at: Frame, base: f64, top: f64, height: f64) -> Outcome<BodyId> {
        let mut edit = self.session.edit_part(self.part.clone())?;
        let made = edit.create_cone(ConeRequest::new(at, base, top, height))?;
        Ok(made.into_result()?.body())
    }

    fn boolean(&mut self, op: BooleanOperation, a: BodyId, b: BodyId) -> Outcome<Vec<BodyId>> {
        let request = BooleanBodiesRequest::new(op, a, b).with_strategy(BooleanStrategy::General);
        let mut edit = self.session.edit_part(self.part.clone())?;
        match edit.boolean_bodies(request)?.into_result()? {
            BooleanOutcome::Success(result) => Ok(result.bodies().to_vec()),
            other => Err(format!("{other:?}").into()),
        }
    }

    /// A 40 x 40 x 20 block, centred, less `tool`.
    fn cut(&mut self, tool: impl FnOnce(&mut Self) -> Outcome<BodyId>) -> Outcome<BodyId> {
        let blank = self.block(Frame::world(), [40.0, 40.0, 20.0])?;
        let tool = tool(self)?;
        Ok(self
            .boolean(BooleanOperation::Subtract, blank, tool)?
            .remove(0))
    }

    fn volume(&self, body: &BodyId) -> Outcome<f64> {
        let part = self.session.part(self.part.clone())?;
        let outcome = part.measure_body(MeasureBodyRequest::new(body.clone()))?;
        let result = outcome.into_result()?;
        Ok(result.measure().ok_or("no measure")?.volume())
    }

    /// Edges with both ends inside the box `low..high`.
    fn edges(&self, body: &BodyId, low: [f64; 3], high: [f64; 3]) -> Outcome<Vec<EdgeId>> {
        let part = self.session.part(self.part.clone())?;
        let mut found = Vec::new();
        for id in part.body(body.clone())?.edges()? {
            let mut inside = 0;
            for vertex in part.edge(id.clone())?.vertices().into_iter().flatten() {
                let p = part.vertex(vertex)?.position()?.to_array();
                inside += usize::from((0..3).all(|i| p[i] > low[i] && p[i] < high[i]));
            }
            if inside == 2 {
                found.push(id);
            }
        }
        Ok(found)
    }

    fn chamfer(&mut self, body: BodyId, edges: Vec<EdgeId>, distance: f64) -> Outcome<String> {
        let shape = EdgeBlendShape::Chamfer { distance };
        let mut edit = self.session.edit_part(self.part.clone())?;
        let outcome = edit.blend_edges(BlendEdgesRequest::new(body, edges, shape))?;
        let result = outcome.into_result()?;
        match result.body() {
            Some(body) => Ok(format!("volume {}", self.volume(&body)?)),
            None => Ok(format!("{:?}", result.refusal())),
        }
    }
}

/// W5: contact along a circle only is committed as one body.
fn rim_contact() -> Outcome<()> {
    let mut b = Bench::new();
    let plate = b.block(Frame::world(), [40.0, 40.0, 10.0])?;
    let hole = b.cylinder(frame([0.0, 0.0, -10.0], Z, X), 8.0, 30.0)?;
    let plate = b
        .boolean(BooleanOperation::Subtract, plate, hole)?
        .remove(0);
    let plug = b.cone(frame([0.0, 0.0, 5.0], Z * -1.0, X), 8.0, 5.0, 20.0)?;
    let united = b.boolean(BooleanOperation::Unite, plate, plug)?;
    println!("W5: {} body, right: NonManifoldResult", united.len());
    Ok(())
}

/// W6: at an oblique end the chamfer runs past the end of the wall. It was
/// committed wrong once; now it is refused, though a result exists.
fn chamfer_past_wall_end() -> Outcome<()> {
    let mut b = Bench::new();
    let third = 1.0 / 3.0;
    let n = Vec3::new(2.0 * third, 2.0 * third, third);
    let x = Vec3::new(2.0 * third, -third, -2.0 * third);
    let at = frame([148.0 * third, 136.0 * third, 80.0 * third], n, x);
    let body = b.cut(|b| b.block(at, [300.0, 300.0, 100.0]))?;
    let slot = b.block(frame([16.5, 13.0, -20.0], Z, X), [3.0, 3.0, 60.0])?;
    let body = b.boolean(BooleanOperation::Subtract, body, slot)?.remove(0);
    let edge = b.edges(&body, [14.9, 12.9, 6.9], [15.1, 14.6, 10.1])?;
    println!("W6: {}, right 31269.0167", b.chamfer(body, edge, 2.0)?);
    Ok(())
}

/// W9: a blind hole whose end touches the wall from inside in one point is
/// committed as one self-touching body.
fn hole_touching_wall() -> Outcome<()> {
    let mut b = Bench::new();
    let plate = b.block(Frame::world(), [40.0, 30.0, 21.0])?;
    let diagonal = std::f64::consts::FRAC_1_SQRT_2;
    let at = [0.0, 1.5 * diagonal - 15.0, 7.0];
    let axis = Vec3::new(0.0, diagonal, -diagonal);
    let drill = b.cylinder(frame(at, axis, X), 1.5, 26.0)?;
    let cut = b.boolean(BooleanOperation::Subtract, plate, drill);
    let cut = cut.map(|bodies| bodies.len()).map_err(|e| e.to_string());
    println!("W9: {cut:?} body, right: NonManifoldResult");
    Ok(())
}

/// W10: the wall a chamfered edge ends on turns away within the chamfer's
/// width; the chamfer stops at the wall's plane and leaves a sliver.
fn chamfer_past_corner_of_end_wall() -> Outcome<()> {
    let mut b = Bench::new();
    let corners = [
        (0.0, 0.0),
        (0.0, -40.0),
        (40.0, -40.0),
        (40.0, -20.0),
        (20.0, 0.0),
    ];
    let region = PlanarRegion::polygon(&corners.map(|(x, y)| Point2::new(x, y)));
    let mut edit = b.session.edit_part(b.part.clone())?;
    let made = edit.extrude_region(ExtrudeRegionRequest::new(Frame::world(), region, 40.0))?;
    let post = made.into_result()?.body().ok_or("refused")?;
    let boss = b.block(frame([21.0, 0.0, 20.0], Z, X), [6.0, 20.0, 10.0])?;
    let body = b.boolean(BooleanOperation::Unite, post, boss)?.remove(0);
    let edge = b.edges(&body, [17.9, -0.1, 14.9], [18.1, 10.1, 15.1])?;
    println!("W10: {}, right 56634.8333", b.chamfer(body, edge, 3.0)?);
    Ok(())
}

/// R3: a pocket clear of a cone's side.
fn pocket_in_cone_end() -> Outcome<()> {
    let mut b = Bench::new();
    let cone = b.cone(Frame::world(), 20.0, 10.0, 20.0)?;
    let pocket = b.block(frame([0.0, 0.0, 20.0], Z, X), [6.0, 6.0, 10.0])?;
    let cut = b.boolean(BooleanOperation::Subtract, cone, pocket);
    println!(
        "R3 cone pocket: {:?}, right 14480.7657",
        cut.map_err(|e| e.to_string())
    );
    Ok(())
}

fn main() -> Outcome<()> {
    rim_contact()?;
    chamfer_past_wall_end()?;
    hole_touching_wall()?;
    chamfer_past_corner_of_end_wall()?;
    pocket_in_cone_end()
}
