//! Build a small multi-body part through the facade and write it as STEP.
//!
//! ```text
//! step_export OUTPUT.step [--mm]
//! ```
//!
//! The part holds a plate with a boss and a through hole (general Booleans),
//! a tube, and a block. The closed-form volume and area of every body are
//! printed so an independent reader of the file can be compared with them.

use kernel::{
    BlockRequest, BodyId, BooleanBodiesRequest, BooleanOperation, BooleanOutcome, BooleanResult,
    BooleanStrategy, CylinderRequest, ExportStepRequest, Frame, Kernel, MeasureBodyRequest,
    PartEdit, Point3, StepLengthUnit, Vec3,
};

type AnyError = Box<dyn std::error::Error>;

fn frame(x: f64, y: f64, z: f64) -> Result<Frame, AnyError> {
    Ok(Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )?)
}

fn combine(
    edit: &mut PartEdit<'_>,
    operation: BooleanOperation,
    left: BodyId,
    right: BodyId,
) -> Result<BodyId, AnyError> {
    let outcome = edit
        .boolean_bodies(
            BooleanBodiesRequest::new(operation, left, right)
                .with_strategy(BooleanStrategy::General),
        )?
        .into_result()?;
    match outcome {
        BooleanOutcome::Success(BooleanResult::Created(created)) if created.bodies().len() == 1 => {
            Ok(created.bodies()[0].clone())
        }
        other => Err(format!("Boolean did not create one body: {other:?}").into()),
    }
}

fn main() -> Result<(), AnyError> {
    let arguments: Vec<String> = std::env::args().skip(1).collect();
    let Some(output) = arguments
        .iter()
        .find(|argument| !argument.starts_with("--"))
    else {
        return Err("usage: step_export OUTPUT.step [--mm]".into());
    };
    let unit = if arguments.iter().any(|argument| argument == "--mm") {
        StepLengthUnit::Millimetre
    } else {
        StepLengthUnit::Metre
    };

    let mut session = Kernel::new().create_session();
    let part = session.create_part();
    let mut edit = session.edit_part(part.clone())?;
    let mut block = |edit: &mut PartEdit<'_>, at: Frame, extents: [f64; 3]| {
        Ok::<_, AnyError>(
            edit.create_block(BlockRequest::new(at, extents))?
                .into_result()?
                .body(),
        )
    };
    let cylinder = |edit: &mut PartEdit<'_>, at: Frame, radius: f64, height: f64| {
        Ok::<_, AnyError>(
            edit.create_cylinder(CylinderRequest::new(at, radius, height))?
                .into_result()?
                .body(),
        )
    };

    // Plate 100 x 80 x 20 mm with a boss on top and a hole through both.
    let plate = block(&mut edit, frame(0.0, 0.0, 0.0)?, [0.10, 0.08, 0.02])?;
    let boss = cylinder(&mut edit, frame(0.0, 0.0, 0.01)?, 0.015, 0.02)?;
    let drill = cylinder(&mut edit, frame(0.0, 0.0, -0.02)?, 0.006, 0.06)?;
    let bossed = combine(&mut edit, BooleanOperation::Unite, plate, boss)?;
    let drilled = combine(&mut edit, BooleanOperation::Subtract, bossed, drill)?;
    // Tube.
    let shaft = cylinder(&mut edit, frame(0.2, 0.0, 0.0)?, 0.02, 0.04)?;
    let bore = cylinder(&mut edit, frame(0.2, 0.0, -0.01)?, 0.012, 0.06)?;
    let tube = combine(&mut edit, BooleanOperation::Subtract, shaft, bore)?;
    // Block.
    let brick = block(&mut edit, frame(0.0, 0.2, 0.0)?, [0.03, 0.02, 0.01])?;

    let bodies = vec![drilled, tube, brick];
    let view = session.part(part)?;
    let (mut volume, mut area) = (0.0, 0.0);
    for body in &bodies {
        let outcome = view
            .measure_body(MeasureBodyRequest::new(body.clone()))?
            .into_result()?;
        let measure = outcome.measure().ok_or("body has no closed-form measure")?;
        println!(
            "body volume {:.15e} area {:.15e} faces {}",
            measure.volume(),
            measure.surface_area(),
            measure.face_areas().len()
        );
        volume += measure.volume();
        area += measure.surface_area();
    }
    println!(
        "total volume {volume:.15e} area {area:.15e} solids {}",
        bodies.len()
    );

    let outcome = view
        .export_step(
            ExportStepRequest::new(bodies)
                .with_unit(unit)
                .with_product_name("step_export"),
        )?
        .into_result()?;
    let written = outcome
        .written()
        .ok_or_else(|| format!("export refused: {:?}", outcome.refusal()))?;
    std::fs::write(output, written.bytes())?;
    println!("wrote {} bytes to {output}", written.bytes().len());
    Ok(())
}
