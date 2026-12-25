//! Parts with free-form outlines.

use kfeature::ksketch::{Constraint, CurveId, ExtendedConstraint, Sketch};
use kfeature::{
    CombineMode, Document, FeatureKind, Placement, Profile, ProfileSelection, SketchDef,
    SketchProfile,
};

use crate::bodies::with_parameters;
use crate::{Lookup, PI, e};

/// An elliptical cam: an ellipse about a shaft bore that sits off its
/// centre, extruded.
pub(crate) fn cam() -> Document {
    let mut doc = with_parameters(&[
        ("long", "40 mm"),
        ("short", "28 mm"),
        ("offset", "10 mm"),
        ("bore_d", "16 mm"),
        ("thickness", "12 mm"),
    ]);
    let mut sketch = Sketch::new();
    let shaft = sketch.add_point(0.0, 0.0).expect("catalogue point");
    let center = sketch.add_point(0.01, 0.0).expect("catalogue point");
    let nose = sketch.add_point(0.05, 0.0).expect("catalogue point");
    sketch.fix_point(shaft).expect("catalogue constraint");
    let ellipse = sketch
        .add_ellipse(center, nose, 0.028, false)
        .expect("catalogue ellipse");
    let bore = sketch
        .add_circle(shaft, 0.008, false)
        .expect("catalogue circle");
    let mut def = SketchDef::new(Placement::world(), sketch);
    for b in [center, nose] {
        def.add_constraint(Constraint::HorizontalPoints { a: shaft, b })
            .expect("catalogue constraint");
    }
    let value = 0.01;
    let across = Constraint::HorizontalDistance {
        a: shaft,
        b: center,
        value,
    };
    def.add_dimension(across, e("offset"))
        .expect("catalogue dimension");
    let value = 0.04;
    def.add_dimension(ExtendedConstraint::SemiAxis { ellipse, value }, e("long"))
        .expect("catalogue dimension");
    let value = 0.028;
    def.add_dimension(
        ExtendedConstraint::MinorSemiAxis { ellipse, value },
        e("short"),
    )
    .expect("catalogue dimension");
    let (curve, value) = (CurveId::Circle(bore), 0.016);
    def.add_dimension(Constraint::Diameter { curve, value }, e("bore_d"))
        .expect("catalogue dimension");
    let outline = doc.add_feature("outline", FeatureKind::Sketch(Box::new(def)));
    doc.add_feature(
        "cam",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: Profile::Sketch(SketchProfile {
                sketch: outline,
                selection: ProfileSelection::All,
            }),
            distance: e("thickness"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    doc
}

/// An ellipse less a circle.
pub(crate) fn cam_volume(p: Lookup<'_>) -> f64 {
    PI * (p("long") * p("short") - 0.25 * p("bore_d") * p("bore_d")) * p("thickness")
}
