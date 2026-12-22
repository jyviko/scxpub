// Written for solidcorex. Apache-2.0.
// After SolidCraft at commit 54472e42f5 (`cad-geom` `in_line.rs`, its tests).
//! Strokes in line with a ray (`scx_drawing::in_line`) against plain values.

#![allow(clippy::unwrap_used)]

use scx_drawing::in_line::{along_line, in_line_reach};
use scx_num::vector2d::{Point2, UnitVec2};
use scx_profile::Seg2;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(a: [f64; 2], b: [f64; 2]) -> Seg2 {
    Seg2::Line {
        a: p(a[0], a[1]),
        b: p(b[0], b[1]),
    }
}

fn near(got: Option<[Point2; 2]>, behind: Point2, ahead: Point2) {
    let [a, b] = got.unwrap();
    let close = a.distance(behind) < 1e-12 && b.distance(ahead) < 1e-12;
    assert!(close, "{a:?} {b:?}");
}

/// From (5, 0) along +x: the stroke under it, the two it meets end to end (one 0.005 short of
/// touching) and one drawn backwards chain into -4 to 30, in any order. One 10 past the
/// chain's end, one 0.5 off the line, one across it, a slanted one and an arc are not in line.
#[test]
fn touching_strokes_in_line_chain_and_others_do_not() {
    let arc = Seg2::Arc {
        centre: p(5.0, 3.0),
        radius: 3.0,
        start: 0.0,
        sweep: 3.0,
    };
    let lines = [
        line([25.005, 0.0], [30.0, 0.0]),
        line([10.0, 0.0], [25.0, 0.0]),
        line([40.0, 0.0], [50.0, 0.0]),
        line([-5.0, 0.5], [60.0, 0.5]),
        line([5.0, -3.0], [5.0, 3.0]),
        line([0.0, -1.0], [10.0, 1.0]),
        arc,
        line([0.0, 0.0], [10.0, 0.0]),
        line([0.0, 0.0], [-4.0, 0.0]),
    ];
    let reach = |x: f64, y: f64, u| in_line_reach(p(x, y), u, &lines);
    near(reach(5.0, 0.0, UnitVec2::X), p(-4.0, 0.0), p(30.0, 0.0));
    near(reach(5.0, 0.0, -UnitVec2::X), p(30.0, 0.0), p(-4.0, 0.0));
    // A point on a stroke's end is held by it, one 5 past the chain's end by none.
    near(reach(40.0, 0.0, UnitVec2::X), p(40.0, 0.0), p(50.0, 0.0));
    assert_eq!(reach(35.0, 0.0, UnitVec2::X), None);
    // 0.02 off the line, every stroke is off it too.
    assert_eq!(reach(5.0, 0.02, UnitVec2::X), None);
    assert_eq!(in_line_reach(p(5.0, 0.0), UnitVec2::X, []), None);
}

/// A point 0.008 from each of two strokes joins them, though they are 0.016 apart.
#[test]
fn the_point_itself_joins_the_strokes_either_side_of_it() {
    let lines = [
        line([0.008, 0.0], [4.0, 0.0]),
        line([-0.008, 0.0], [-3.0, 0.0]),
    ];
    let got = in_line_reach(p(0.0, 0.0), UnitVec2::X, &lines);
    near(got, p(-3.0, 0.0), p(4.0, 0.0));
}

/// A chain of 100 strokes met farthest first reaches its end (the pin stops after 64).
#[test]
fn a_chain_of_any_length_is_followed_to_its_end() {
    let lines: Vec<Seg2> = (0..100)
        .rev()
        .map(|i| line([f64::from(i), 0.0], [f64::from(i) + 1.0, 0.0]))
        .collect();
    let got = in_line_reach(p(0.5, 0.0), UnitVec2::X, &lines);
    near(got, p(0.0, 0.0), p(100.0, 0.0));
}

#[test]
fn along_line_gives_a_strokes_ends_on_the_rays_line_only() {
    let along = |a, b| along_line(p(1.0, 2.0), UnitVec2::Y, &line(a, b));
    assert_eq!(along([1.0, 5.0], [1.0, 3.0]), Some([3.0, 1.0]));
    assert_eq!(along([1.009, 5.0], [1.009, 3.0]), Some([3.0, 1.0]));
    assert_eq!(along([1.02, 5.0], [1.02, 3.0]), None);
    // No length, and across the ray.
    assert_eq!(along([1.0, 5.0], [1.0, 5.0]), None);
    assert_eq!(along([0.0, 2.0], [3.0, 2.0]), None);
}

/// Numbers that are not finite, or huge, are never in line and do not hide a stroke that is.
#[test]
fn strokes_that_are_not_finite_are_passed_over() {
    let bad = [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -f64::MAX];
    let mut lines = vec![line([0.0, 0.0], [10.0, 0.0])];
    for x in bad {
        lines.push(line([0.0, x], [x, 0.0]));
        lines.push(line([0.0, 0.0], [x, x]));
    }
    let got = in_line_reach(p(2.0, 0.0), UnitVec2::X, &lines);
    near(got, p(0.0, 0.0), p(10.0, 0.0));
    assert_eq!(in_line_reach(p(f64::NAN, 0.0), UnitVec2::X, &lines), None);
}
