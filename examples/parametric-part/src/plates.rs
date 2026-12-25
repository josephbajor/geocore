//! Parts built with patterned shaped holes, a split, and derived sketch
//! geometry: a manifold block in two halves, and a rimmed cover.

use kfeature::ksketch::{Constraint, LineId, ProfileSource, Sketch};
use kfeature::{
    BodyRef, CombineMode, Document, DrillDef, FaceName, FaceRef, FaceRole, FeatureId, FeatureKind,
    HoleEntry, HolePositions, PathProfile, PatternLayout, Placement, PlacementBase, Profile,
    ProfileSelection, SketchDef, SketchProfile, SplitKeep,
};

use crate::bodies::with_parameters;
use crate::{Lookup, PI, e, e3, polygon};

/// Volume of a through hole of diameter `d` and depth `t` under a cone of
/// included angle `angle` from diameter `wide`.
fn countersunk([d, wide, angle, t]: [f64; 4]) -> f64 {
    let (r, w) = (d / 2.0, wide / 2.0);
    let (sin, cos) = kcore::math::sincos(angle / 2.0);
    let cone = (w - r) * cos / sin;
    PI * r * r * (t - cone) + PI * cone * (w * w + w * r + r * r) / 3.0
}

/// A block with a gallery through its length and rows of counterbored bolt
/// holes on both sides of it, parted into two halves.
pub(crate) fn manifold() -> Document {
    let mut doc = with_parameters(&[
        ("length", "120 mm"),
        ("width", "60 mm"),
        ("height", "40 mm"),
        ("gallery_d", "16 mm"),
        ("mouth_d", "22 mm"),
        ("mouth_angle", "90 deg"),
        ("bolt_d", "6.6 mm"),
        ("head_d", "11 mm"),
        ("head_h", "6.5 mm"),
        ("bolts", "4"),
        ("edge", "12 mm"),
        ("parting", "height / 2"),
    ]);
    let block = doc.add_feature(
        "block",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: polygon(&[
                ("0", "0"),
                ("length", "0"),
                ("length", "width"),
                ("0", "width"),
            ]),
            distance: e("height"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    // Drilled along world x, from the end face at x = 0.
    let end = Placement::on(PlacementBase::Explicit {
        origin: e3("0", "width / 2", "height / 2"),
        normal: e3("-1", "0", "0"),
        x_dir: e3("0", "1", "0"),
    });
    let centre = HolePositions::At(vec![[e("0"), e("0")]]);
    let mut gallery = DrillDef::through(BodyRef::first(block), end, centre, e("gallery_d"));
    gallery.entry = HoleEntry::Countersink {
        diameter: e("mouth_d"),
        angle: e("mouth_angle"),
    };
    let gallery = doc.add_feature("gallery", FeatureKind::Drill(Box::new(gallery)));
    let corner = HolePositions::At(vec![[e("edge"), e("edge")]]);
    let top = Placement::world().with_offset(e3("0", "0", "height"));
    let mut bolt = DrillDef::through(BodyRef::first(gallery), top, corner, e("bolt_d"));
    bolt.entry = HoleEntry::Counterbore {
        diameter: e("head_d"),
        depth: e("head_h"),
    };
    let bolt = doc.add_feature("bolt hole", FeatureKind::Drill(Box::new(bolt)));
    let rows = PatternLayout::Grid {
        directions: [e3("1", "0", "0"), e3("0", "1", "0")],
        spacings: [
            e("(length - 2 * edge) / (bolts - 1)"),
            e("width - 2 * edge"),
        ],
        counts: [e("bolts"), e("2")],
    };
    // A sensor sits where the second bolt of the far row would be.
    let rows = doc.add_feature(
        "bolt holes",
        FeatureKind::Pattern {
            seed: bolt,
            target: BodyRef::first(bolt),
            layout: rows.skipping(vec![1001]),
        },
    );
    doc.add_feature(
        "halves",
        FeatureKind::Split {
            target: BodyRef::first(rows),
            plane: Placement::world().with_offset(e3("0", "0", "parting")),
            keep: SplitKeep::Both,
        },
    );
    doc
}

/// Block less gallery less `2 bolts - 1` counterbored holes; parting it
/// loses nothing.
pub(crate) fn manifold_volume(p: Lookup<'_>) -> f64 {
    let (l, h) = (p("length"), p("height"));
    let gallery = countersunk([p("gallery_d"), p("mouth_d"), p("mouth_angle"), l]);
    let disc = |d: f64| 0.25 * PI * d * d;
    let head = p("head_h");
    let bolt = disc(p("head_d")) * head + disc(p("bolt_d")) * (h - head);
    l * p("width") * h - gallery - (2.0 * p("bolts") - 1.0) * bolt
}

/// The cover's outline: a rectangle from the origin with four fillets, its
/// size and radius bound to parameters. With `rim`, also the outline offset
/// inward by that expression. Returns the lower side as well.
fn outline(placement: Placement, rim: Option<&str>) -> (SketchDef, LineId) {
    const SIZE: [f64; 2] = [0.09, 0.06];
    let mut s = Sketch::new();
    let corners = [
        (0.0, 0.0),
        (SIZE[0], 0.0),
        (SIZE[0], SIZE[1]),
        (0.0, SIZE[1]),
    ]
    .map(|(x, y)| s.add_point(x, y).expect("catalogue point"));
    let sides = [0, 1, 2, 3]
        .map(|i| (s.add_line(corners[i], corners[(i + 1) % 4], false)).expect("catalogue line"));
    s.fix_point(corners[0]).expect("catalogue constraint");
    for i in [0, 2] {
        let line = sides[i];
        (s.add_constraint(Constraint::Horizontal { line })).expect("catalogue constraint");
        let line = sides[i + 1];
        (s.add_constraint(Constraint::Vertical { line })).expect("catalogue constraint");
    }
    // Lengths between corner points, which the fillets leave in place.
    let sizes = [(0, 1, SIZE[0]), (1, 2, SIZE[1])].map(|(a, b, value)| {
        (s.add_constraint(Constraint::Distance {
            a: corners[a],
            b: corners[b],
            value,
        }))
        .expect("catalogue dimension")
    });
    let fillets = corners.map(|corner| s.fillet(corner, 0.01).expect("catalogue fillet"));
    let chain = rim.map(|rim| {
        let around: Vec<ProfileSource> = (0..4)
            .flat_map(|i| {
                [
                    ProfileSource::Arc(fillets[i].arc),
                    ProfileSource::Line(sides[i]),
                ]
            })
            .collect();
        let chain = s.offset_chain(&around, 0.003).expect("catalogue offset");
        (chain, e(rim))
    });
    let mut def = SketchDef::new(placement, s)
        .bind(sizes[0], e("width"))
        .bind(sizes[1], e("depth"));
    for fillet in &fillets {
        def = def.bind(fillet.radius, e("corner_r"));
    }
    if let Some((chain, rim)) = chain {
        def.bind_chain(&chain, &rim).expect("catalogue expression");
    }
    (def, sides[0])
}

fn whole(sketch: FeatureId) -> Profile {
    Profile::Sketch(SketchProfile {
        sketch,
        selection: ProfileSelection::All,
    })
}

/// A cover: a rounded plate with a rim that follows its outline, a rib, and
/// a row of countersunk screw holes over the straight part of its side.
pub(crate) fn cover() -> Document {
    let mut doc = with_parameters(&[
        ("width", "90 mm"),
        ("depth", "60 mm"),
        ("corner_r", "10 mm"),
        ("plate_t", "4 mm"),
        ("rim_w", "3 mm"),
        ("rim_h", "5 mm"),
        ("rib_t", "2 mm"),
        ("rib_h", "4 mm"),
        ("screw_d", "4 mm"),
        ("screw_head_d", "7 mm"),
        ("screws", "3"),
    ]);
    let (mut plan, side) = outline(Placement::world(), None);
    // What the fillets leave of the side, for the features after it.
    let straight = Constraint::Length {
        line: side,
        value: 0.0,
    };
    plan.add_measure("straight", straight)
        .expect("catalogue measure");
    let plan = doc.add_feature("outline", FeatureKind::Sketch(Box::new(plan)));
    let extrude = |sketch, distance: &str, mode| FeatureKind::Extrude {
        placement: Placement::world(),
        profile: whole(sketch),
        distance: e(distance),
        mode,
        options: Box::default(),
    };
    let plate = doc.add_feature("plate", extrude(plan, "plate_t", CombineMode::NewBody));
    let raised = Placement::world().with_offset(e3("0", "0", "plate_t"));
    let (ring, _) = outline(raised.clone(), Some("rim_w"));
    let ring = doc.add_feature("rim outline", FeatureKind::Sketch(Box::new(ring)));
    let add = CombineMode::Add(BodyRef::first(plate));
    let rim = doc.add_feature("rim", extrude(ring, "rim_h", add));

    // The rib runs along a line half as long as the straight side.
    let mut s = Sketch::new();
    let [a, b] = [0.02, 0.055].map(|x| s.add_point(x, 0.0).expect("catalogue point"));
    let line = s.add_line(a, b, false).expect("catalogue line");
    s.fix_point(a).expect("catalogue constraint");
    (s.add_constraint(Constraint::Horizontal { line })).expect("catalogue constraint");
    let length = Constraint::Length { line, value: 0.035 };
    let length = s.add_constraint(length).expect("catalogue dimension");
    let along = Placement::world().with_offset(e3("0", "depth / 4", "plate_t"));
    let along = SketchDef::new(along, s)
        .for_layout()
        .bind(length, e("straight / 2"));
    let along = doc.add_feature("rib line", FeatureKind::Sketch(Box::new(along)));
    let rib = doc.add_feature(
        "rib",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: Profile::Path(PathProfile {
                sketch: along,
                path: vec![ProfileSource::Line(line)],
                thickness: e("rib_t"),
            }),
            distance: e("rib_h"),
            mode: CombineMode::Add(BodyRef::first(rim)),
            options: Box::default(),
        },
    );

    // Screws go in from below. The placement looks at the plate from there,
    // with its x along the world's.
    let below = Placement::on(PlacementBase::OnFace(FaceRef {
        body: BodyRef::first(plate),
        face: FaceName::new(plate, FaceRole::CapStart),
    }));
    let first = HolePositions::At(vec![[e("corner_r"), e("-depth / 2")]]);
    let mut screw = DrillDef::through(BodyRef::first(rib), below, first, e("screw_d"));
    screw.entry = HoleEntry::Countersink {
        diameter: e("screw_head_d"),
        angle: e("90 deg"),
    };
    let screw = doc.add_feature("screw hole", FeatureKind::Drill(Box::new(screw)));
    doc.add_feature(
        "screw holes",
        FeatureKind::Pattern {
            seed: screw,
            target: BodyRef::first(screw),
            layout: PatternLayout::Linear {
                direction: e3("1", "0", "0"),
                spacing: e("straight / (screws - 1)"),
                count: e("screws"),
            },
        },
    );
    doc
}

/// Rounded rectangles for the plate and the rim, a round-ended rib, and the
/// screw holes.
pub(crate) fn cover_volume(p: Lookup<'_>) -> f64 {
    let (w, d, r, m, t) = (
        p("width"),
        p("depth"),
        p("corner_r"),
        p("rim_w"),
        p("plate_t"),
    );
    let rounded = |w: f64, d: f64, r: f64| w * d - (4.0 - PI) * r * r;
    let plate = rounded(w, d, r);
    let rim = plate - rounded(w - 2.0 * m, d - 2.0 * m, r - m);
    let (rib_t, straight) = (p("rib_t"), w - 2.0 * r);
    let rib = straight / 2.0 * rib_t + 0.25 * PI * rib_t * rib_t;
    let screw = countersunk([p("screw_d"), p("screw_head_d"), PI / 2.0, t]);
    plate * t + rim * p("rim_h") + rib * p("rib_h") - p("screws") * screw
}
