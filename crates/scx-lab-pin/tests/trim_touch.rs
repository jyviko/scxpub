// Written for solidcorex. Apache-2.0.
//! `trim_touch` (PF6665) on scx and on the pin side by side: the lab's sheet, trim and split
//! map onto the pin's uncapped `extrude`, `trim_sheet`, `split_sheet` and
//! `split_body_by_sheet`, each held to the closed form (the case's header), not to the other
//! kernel.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_lab::case::Value;
use scx_lab::run::Scope;
use scx_lab::{Mode, Point};
use scx_lab_pin::{SideBySide, Standing, compare_point};
use scx_num::fmath;

fn compare(source: &str, point: &Point) -> SideBySide {
    compare_point(source, point, Mode::Sample, Scope::Full, &|| 0.0).unwrap()
}

fn agree(s: &SideBySide, what: &str) {
    assert_eq!(
        s.standing,
        Standing::Agree,
        "{what}: {}",
        s.json(false).line()
    );
}

/// Trimmed or split, the flat sheet or the round one, the side or the middle: the pin keeps
/// the closed form's area, and the same body as scx.
#[test]
fn the_pin_cuts_the_sheets_at_the_closed_form() {
    let path = format!(
        "{}/../scx-lab/cases/trim_touch.rhai",
        env!("CARGO_MANIFEST_DIR")
    );
    let source = std::fs::read_to_string(path).unwrap();
    // R 5, dip 1: a = 3, f = acos(4/5)
    let f = fmath::acos(0.8);
    let side = 50.0 * (core::f64::consts::PI / 3.0 - f);
    for (sheet, keep, want) in [
        ("flat", "side", 50.0),
        ("flat", "middle", 60.0),
        ("round", "side", side),
        ("round", "middle", 100.0 * f),
    ] {
        for op in ["trim", "split"] {
            let point: Point = [("sheet", sheet), ("keep", keep), ("op", op)]
                .into_iter()
                .map(|(k, v)| (k.to_string(), Value::Text(v.to_string())))
                .collect();
            let what = format!("{op} {sheet} {keep}");
            let s = compare(&source, &point);
            agree(&s, &what);
            let area = s.pin.area.clone().unwrap().unwrap();
            assert!((area - want).abs() <= 2e-4, "{what}: {area}, {want}");
        }
    }
}

/// A block split by the round sheet dipping 1 into it: the segment above it, and the rest.
#[test]
fn the_pin_splits_a_solid_at_the_closed_form() {
    let f = fmath::acos(0.8);
    let above = 250.0 * (f - 0.6 * 0.8);
    for (at, want) in [
        ("[0.0, 5.0, -0.5]", above),
        ("[6.0, 5.0, -1.0]", 280.0 - above),
    ] {
        let source = format!(
            "describe(\"t\", \"t\");
             let s = sin_deg(60.0);
             let round = sheet(frame([5.0 * s, -1.0, 1.5], [-0.5, 0.0, -s], [-s, 0.0, 0.5]), arc_path(5.0, 120.0), 12.0);
             let block = box(frame([-6.0, 0.0, -2.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), 14.0, 10.0, 2.0);
             split(block, round, {at});"
        );
        let s = compare(&source, &Point::default());
        agree(&s, at);
        let volume = s.pin.volume.clone().unwrap().unwrap();
        assert!((volume - want).abs() <= 2e-4, "{at}: {volume}, {want}");
    }
}
