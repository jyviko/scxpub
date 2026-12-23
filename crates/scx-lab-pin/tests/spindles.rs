// Written for solidcorex. Apache-2.0.
//! Turned solids (`revolved`, PF7134) on scx and on the pin side by side, each held to the
//! closed form, not to the other kernel.

#![allow(clippy::unwrap_used)]

use scx_lab::run::Scope;
use scx_lab::{Mode, Point};
use scx_lab_pin::{Standing, compare_point};

/// The case's one spindle, 309.235462178 (the case's header), off the origin and leaning. The
/// pin's record carries its revolution with a NURBS form, which is what scx opens, so the two
/// bodies match edge for edge and only the face's kind differs.
#[test]
fn the_pin_turns_the_spindle_at_the_closed_form() {
    let source = "describe(\"t\", \"t\");
        let lens = arc_polygon([[0.0, 10.0], [0.0, -10.0]], [3.0, 0.0]);
        show(revolved(frame([4.0, -2.0, 7.0], [1.0, 2.0, 3.0]), lens));";
    let s = compare_point(
        source,
        &Point::default(),
        Mode::Sample,
        Scope::Full,
        &|| 0.0,
    )
    .unwrap();
    assert_eq!(
        s.standing,
        Standing::KindsDiffer,
        "{}",
        s.json(false).line()
    );
    let volume = s.pin.volume.clone().unwrap().unwrap();
    assert!((volume - 309.235_462_178).abs() <= 1e-6, "{volume}");
}

/// A box turned a quarter about the line x = 1 and cut at x = -1 keeps two thirds of it on
/// both: the two kernels turn the same way.
#[test]
fn the_pin_turns_a_copy_the_same_way() {
    let source = "describe(\"t\", \"t\");
        let b = box(frame([1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), 2.0, 3.0, 2.0);
        let t = turned(b, [1.0, 0.0, 5.0], [0.0, 0.0, 2.0], 90.0);
        let c = box(frame([-1.0, -5.0, -5.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), 10.0, 10.0, 10.0);
        show(intersect(t, c));";
    let s = compare_point(
        source,
        &Point::default(),
        Mode::Sample,
        Scope::Full,
        &|| 0.0,
    )
    .unwrap();
    assert_eq!(s.standing, Standing::Agree, "{}", s.json(false).line());
    let volume = s.pin.volume.clone().unwrap().unwrap();
    assert!((volume - 8.0).abs() <= 1e-9, "{volume}");
}
