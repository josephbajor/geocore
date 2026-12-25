//! Facade reproducers of the defects found by the chain campaign.
//!
//! Each line prints what the kernel does and what is right (closed form).
//! The same constructions are pinned as recipes in
//! `tests/fixtures/chain/wrong.txt` and `recipes.txt`; delete a function here
//! when its defect is fixed (W1 to W4, W6 to W8, W10, R1 and R2 are).

use std::error::Error;

use kernel::{
    BlockRequest, BodyId, BooleanBodiesRequest, BooleanOperation, BooleanOutcome, BooleanStrategy,
    ConeRequest, CylinderRequest, Frame, Kernel, PartId, Point3, Session, Vec3,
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
    hole_touching_wall()?;
    pocket_in_cone_end()
}
