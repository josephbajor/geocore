//! Format version 8: names of pieces by what they border on, the deletion of
//! faces; and a sweep of damaged texts over everything a document can hold.

use super::tests::every_kind;
use super::tests_v5::under;
use super::tests_v7::documents_v7;
use super::*;
use crate::feature::{BodyRef, FeatureKind};
use crate::naming::{FaceName, FaceRole, NameStep, PieceNames};
use crate::tests::incremental::Random;

fn side(doc: &Document, i: u32) -> FaceName {
    FaceName::new(doc.features()[0].id(), FaceRole::Side(i))
}

fn delete(doc: &Document, faces: Vec<FaceName>) -> FeatureKind {
    FeatureKind::DeleteFaces {
        target: BodyRef::first(doc.features()[0].id()),
        faces,
    }
}

fn beside(doc: &Document) -> FaceName {
    side(doc, 0)
        .with_step(NameStep::Beside(vec![side(doc, 1), side(doc, 3)]))
        .with_step(NameStep::Split(2))
}

/// Everything version 8 adds, one document each, and what an older reader
/// is told about it.
fn documents_v8(base: &Document) -> Vec<(Document, &'static str)> {
    let mut deleting = base.clone();
    deleting.add_feature("new", delete(base, vec![side(base, 0), side(base, 1)]));
    let mut setting = base.clone();
    setting.set_piece_names(PieceNames::BySource);
    let mut naming = base.clone();
    let offsets = FeatureKind::OffsetFaces {
        target: BodyRef::first(base.features()[0].id()),
        faces: vec![(beside(base), crate::tests::e("L"))],
    };
    naming.add_feature("new", offsets);
    vec![
        (deleting, "delete-faces"),
        (setting, "piece-names"),
        (naming, "face name"),
    ]
}

#[test]
fn version_8_constructs_round_trip_and_are_gated() {
    let base = every_kind();
    for (doc, construct) in documents_v8(&base) {
        let text = write_document(&doc);
        assert!(text.starts_with("kfeature-document 8\n"), "{construct}");
        let parsed = parse_document(&text).expect("parses");
        assert_eq!(parsed, doc);
        assert_eq!(write_document(&parsed), text);
        for older in 4..8 {
            let error = parse_document(&under(&text, older)).expect_err("newer");
            let since = 8;
            let expected = ParseErrorKind::NewerConstruct { construct, since };
            assert_eq!(error.kind, expected);
        }
    }
    // A new document names pieces by source; a text that says nothing about
    // it was written when they were numbered by position, and stays so.
    assert_eq!(Document::new().piece_names(), PieceNames::BySource);
    let old = parse_document(&write_document(&base)).expect("parses");
    assert_eq!(old.piece_names(), PieceNames::ByPosition);
}

#[test]
fn version_8_has_one_spelling_and_typed_errors() {
    let mut doc = every_kind();
    doc.set_piece_names(PieceNames::BySource);
    doc.roll_back(1).expect("in range");
    doc.add_feature("new", delete(&doc, vec![beside(&doc)]));
    let text = write_document(&doc);
    let text = text.split_whitespace().collect::<Vec<_>>().join(" ");
    let text = text.replacen(" (settings", "\n(settings", 1);
    assert_eq!(parse_document(&text).expect("parses"), doc);
    let name = "(face 1 0 (side 0) (beside (face 1 0 (side 1)) (face 1 0 (side 3))) (split 2))";
    let step = "(beside (face 1 0 (side 1)) (face 1 0 (side 3)))";
    for token in [
        "(settings (combine-strategy certified-then-general) (piece-names by-source) (rollback 1))",
        &format!("(delete-faces (body 1 0) (faces {name}))"),
    ] {
        assert!(text.contains(token), "{token}\n{text}");
    }
    let spelled = text.replacen("by-source", "by-position", 1);
    let by_position = parse_document(&spelled).expect("parses");
    assert_eq!(by_position.piece_names(), PieceNames::ByPosition);
    for (from, to, expected) in [
        ("by-source", "by-size", "piece name rule"),
        ("by-source)", "by-source 1)", "end of list"),
        (step, "(beside)", "at least one face name"),
        (
            step,
            "(beside (face 1 0 (side 3)) (face 1 0 (side 1)))",
            "face names in ascending order",
        ),
        (
            step,
            "(beside (face 1 0 (side 1)) (face 1 0 (side 1)))",
            "face names in ascending order",
        ),
        (
            step,
            "(beside (face 1 0 (side 1) (split 0)))",
            "a face name without piece steps",
        ),
        (
            step,
            "(beside (face 1 0 (side 1) (beside (face 1 0 (side 1)))))",
            "a face name without piece steps",
        ),
        (
            "(delete-faces (body 1 0) (faces",
            "(delete-faces (body 1 0) (face",
            "faces",
        ),
    ] {
        assert!(text.contains(from), "{from}");
        let error = parse_document(&text.replacen(from, to, 1)).expect_err(to);
        assert!(
            matches!(error.kind, ParseErrorKind::Expected { expected: e, .. } if e == expected),
            "{to}: {error}"
        );
    }
}

/// Words of the text with where they start.
fn words(text: &str) -> Vec<(usize, &str)> {
    let mut out = Vec::new();
    let mut from = 0;
    for (at, c) in text.char_indices() {
        if c.is_whitespace() || matches!(c, '(' | ')') {
            out.extend(
                text.get(from..at)
                    .filter(|w| !w.is_empty())
                    .map(|w| (from, w)),
            );
            from = at + c.len_utf8();
            if !c.is_whitespace() {
                out.extend(text.get(at..from).map(|w| (at, w)));
            }
        }
    }
    out
}

/// Words of a text holding every construct dropped, doubled, exchanged or
/// put in another's place: an error at a place in the text, or a document
/// that is saved and loaded as itself.
#[test]
fn damaged_texts_are_typed_errors_with_a_position() {
    let mut doc = every_kind();
    let base = doc.clone();
    let newer = documents_v7(&base).into_iter().chain(documents_v8(&base));
    for (other, _) in newer {
        // What one of them adds, all in one document.
        for feature in other.features().iter().skip(base.features().len()) {
            doc.add_feature(&feature.name, feature.kind.clone());
        }
    }
    doc.set_piece_names(PieceNames::BySource);
    doc.add_configuration("long").expect("new");
    doc.set_override("long", "L", "80 mm").expect("set");
    let text = write_document(&doc);
    assert_eq!(parse_document(&text).expect("parses"), doc);
    let words = words(&text);
    let rounds = std::env::var("KFEATURE_SWEEP").map_or(400, |n| n.parse().expect("a number"));
    let mut random = Random(0x9E37_79B9_7F4A_7C15);
    let (mut refused, mut loaded) = (0, 0);
    for round in 0..rounds {
        let mut pick = || words[random.below(words.len())];
        let ((at, word), (_, other)) = (pick(), pick());
        let (head, tail) = (&text[..at], &text[at + word.len()..]);
        let damaged = match round % 4 {
            0 => format!("{head}{tail}"),
            1 => format!("{head}{word} {word}{tail}"),
            2 => format!("{head}{other}{tail}"),
            _ => format!("{head}{other} {word}{tail}"),
        };
        match parse_document(&damaged) {
            Ok(found) => {
                let saved = write_document(&found);
                let again = parse_document(&saved).expect("a saved text loads");
                assert_eq!(write_document(&again), saved);
                loaded += 1;
            }
            Err(error) => {
                let line = damaged.lines().nth(error.line - 1);
                let line = line.unwrap_or_else(|| {
                    // The end of the text is on a line of its own.
                    assert_eq!(error.line, damaged.lines().count() + 1, "{error}");
                    ""
                });
                assert!(
                    (1..=line.chars().count() + 1).contains(&error.column),
                    "{error} in {line}"
                );
                refused += 1;
            }
        }
    }
    assert!(refused > rounds / 2 && loaded > 0, "{refused} {loaded}");
}
