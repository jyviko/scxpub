// Written for solidcorex. Apache-2.0.
//! A saved body whose shell is inside out, replayed through the first call that reads which side
//! is material, `scx_mass::mass` (row `PF6359`): the record reads back making no claim of its sides
//! (`Brep::sides_hold` false), the loader hands it on as read, and the call refuses it by name
//! (`not_outward`) rather than measuring a volume of the wrong sign. What asks nothing of the
//! sides, its shape and its area, still answers, and the body can be turned and finished with the
//! check, after which the same call measures it.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::redundant_closure_for_method_calls
)]

use std::path::{Path, PathBuf};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, FinishCause};
use scx_mass::{MassError, MassRefusal, MassSpec, RelAccuracy};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_rig::calls::{Judge, Verdict, replay};

/// `b` with every face's sides swapped, as a draft.
fn turned(b: &Brep) -> scx_brep::Draft {
    let mut d = b.edit();
    let ids: Vec<_> = d.faces().map(|f| f.id()).collect();
    for id in ids {
        d.face_mut(id).unwrap().sides.swap(0, 1);
    }
    d
}

fn mass(b: &Brep) -> Result<scx_mass::Mass, MassError> {
    let spec = MassSpec::new(RelAccuracy::new(1e-8).unwrap());
    scx_mass::mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

/// The mass call of `record`, expected to land as `outcome`, replayed from its files.
fn replayed(root: &Path, name: &str, record: &[u8], outcome: &str, recorded: &str) -> Verdict {
    std::fs::write(root.join(format!("{name}.scxb")), record).unwrap();
    let case = format!(
        r#"{{"case": "{name}", "format": "sc-calls/1", "op": "mass", "resolution": null,
 "operands": [{{"role": "body", "file": "{name}.scxb"}}],
 "options": {{"about": null, "accuracy": 1e-08, "density": 1.0}},
 "options_debug": ["spec: MassSpec {{ accuracy: RelAccuracy(1e-8), density: 1.0, about: None }}"],
 "settings": {{"budget": 268435456, "proofs": "Prove", "seed": 0}},
 "expect": {{"outcome": "{outcome}"}}, "recorded": {recorded}}}"#
    );
    std::fs::write(root.join(format!("{name}.json")), case).unwrap();
    let r = replay(root, &format!("{name}.json"), Judge::Full);
    assert_eq!(r.judged.changed, Vec::<String>::new(), "{name}");
    r.judged.verdict
}

#[test]
fn a_reversed_record_is_refused_by_the_mass_and_measured_once_turned() {
    let doc = Document::default();
    let read = |bytes: &[u8]| {
        scx_record::decode(bytes, &doc, scx_record::Limits::default())
            .unwrap_or_else(|e| panic!("{e}"))
    };
    let two = Length::from_mm(2.0);
    let cube = scx_make::block(&Frame::WORLD, [two; 3], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let root = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("reversed_record");
    std::fs::create_dir_all(&root).unwrap();

    let (reversed, _) = turned(&cube).finish_unoriented(&doc).unwrap();
    let bytes = scx_record::encode(&reversed).unwrap();
    let text = scx_record::write_text(&reversed).unwrap();
    let from_text = scx_record::read_text(&text, &doc, scx_record::Limits::default()).unwrap();
    for back in [read(&bytes), from_text] {
        assert!(!back.sides_hold());
        // looked at: its shape and its area, which no side changes
        assert_eq!(back.faces().count(), 6);
        assert!(back.bounding_box().is_some());
        let area = scx_mass::area(
            &back,
            RelAccuracy::new(1e-8).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!((area.value - 24.0).abs() < 1e-9, "{}", area.value);
        // measured: refused by name, not a volume of -8
        assert!(matches!(
            mass(&back),
            Err(MassError::Refused(MassRefusal::NotOutward { .. }))
        ));
        // finished with the check as it is: refused; turned first: the cube again
        let refused = back.edit().finish(&doc).unwrap_err();
        assert!(matches!(refused.cause, FinishCause::Orientation(_)));
        let (repaired, _) = turned(&back).finish(&doc).unwrap();
        assert!(repaired.sides_hold());
        assert!((mass(&repaired).unwrap().volume - 8.0).abs() < 1e-9);
    }

    let refusal = r#"{"ok": false, "kind": "refused", "name": "not_outward"}"#;
    assert_eq!(
        replayed(&root, "reversed", &bytes, "refused", refusal),
        Verdict::Pass
    );
    let (repaired, _) = turned(&read(&bytes)).finish(&doc).unwrap();
    let measured = r#"{"ok": true, "volume": 8.0, "area": 24.0}"#;
    assert_eq!(
        replayed(
            &root,
            "repaired",
            &scx_record::encode(&repaired).unwrap(),
            "ok",
            measured
        ),
        Verdict::Pass
    );
}
