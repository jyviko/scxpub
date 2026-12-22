// Written for solidcorex. Apache-2.0.
// After SolidCraft at commit 54472e42f5 (`cad-geom` `junction.rs`, its tests).
//! A split edge's junction in the flat (`JunctionLine`) against plain values.

#![allow(clippy::unwrap_used, clippy::float_cmp)]

use core::f64::consts::PI;

use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_planar::Segment;
use scx_sheetmetal::{JunctionLine, NotchEnd, NotchRefusal, Outline, flange_reach, slit_strip};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn upward(origin: Point2, reach: f64) -> JunctionLine {
    JunctionLine {
        origin,
        axis: UnitVec2::Y,
        reach,
    }
}

/// The area an outline's outer loop encloses, from its lines and half turns.
fn area(o: &Outline) -> f64 {
    let mut twice = 0.0;
    for s in o.outer() {
        let (a, b) = (s.start().to_vec(), s.end().to_vec());
        twice += a.cross(b);
        if let Segment::Arc { centre, .. } = s {
            twice += PI * (s.start() - *centre).length_squared();
        }
    }
    twice / 2.0
}

#[test]
fn a_junction_line_starts_at_the_deeper_tangent_line_and_ends_at_the_nearer_far_edge() {
    let j = JunctionLine::between([p(0.0, 1.0), p(0.0, -1.0)], [10.0, 6.0], UnitVec2::Y);
    assert_eq!(j, upward(p(0.0, -1.0), 7.0));
    // The other bend first: the same line, through that bend's point.
    let j = JunctionLine::between([p(3.0, -1.0), p(0.0, 1.0)], [6.0, 10.0], UnitVec2::Y);
    assert_eq!(j, upward(p(3.0, -1.0), 7.0));
}

#[test]
fn a_flange_reaches_as_far_as_its_corners_on_the_line() {
    let outline = [p(2.0, 0.0), p(2.0, 5.0), p(3.0, 9.0)];
    let shift = |v: Point2| v + Vec2::new(0.0, 1.0);
    let reach = |corner| flange_reach(outline, corner, UnitVec2::X, shift, UnitVec2::Y);
    assert_eq!(reach(p(2.0, 0.0)), Some(6.0));
    assert_eq!(reach(p(0.0, 0.0)), None);
}

#[test]
fn a_slit_runs_from_its_depth_to_the_reach() {
    let j = upward(p(2.0, 3.0), 4.0);
    assert_eq!(j.slit(2.0), [p(2.0, 1.0), p(2.0, 7.0)]);
}

#[test]
fn a_slit_strip_runs_a_width_past_its_far_end() {
    let corners = slit_strip(p(0.0, 0.0), p(2.0, 0.0), 0.5).unwrap();
    let expected = [p(0.0, -0.25), p(2.5, -0.25), p(2.5, 0.25), p(0.0, 0.25)];
    assert_eq!(corners, expected);
    assert_eq!(slit_strip(p(0.0, 0.0), p(0.0, 0.0), 0.5), None);
}

/// A half disc of radius 5 hanging below y = 0 runs 5 behind the origin at its lowest point,
/// which is no end of its edges.
#[test]
fn the_room_behind_an_origin_is_the_outlines_own_reach() {
    let half_disc = vec![
        Segment::Arc {
            centre: p(0.0, 0.0),
            start: p(-5.0, 0.0),
            end: p(5.0, 0.0),
            sense: Sense::Forward,
        },
        Segment::Line {
            start: p(5.0, 0.0),
            end: p(-5.0, 0.0),
        },
    ];
    let outline = Outline::of_segments(half_disc, Vec::new()).unwrap();
    let room = |y: f64| upward(p(1.0, y), 1.0).room_behind(&outline).unwrap();
    assert!((room(0.0) - 5.0).abs() < 1e-14);
    assert!((room(-1.0) - 4.0).abs() < 1e-14);
    assert!((room(-7.0) + 2.0).abs() < 1e-14);
}

/// A notch 2 wide from 3 inside to 4 out is 2 x 7; with a round end, 2 x 6 and a half disc of
/// radius 1, its deepest point still 3 inside.
#[test]
fn a_notch_has_its_width_depth_and_end() {
    let axis = Vec2::new(3.0, 4.0).normalized().unwrap();
    let j = JunctionLine {
        origin: p(10.0, -20.0),
        axis,
        reach: 4.0,
    };
    let square = j.notch(2.0, 3.0, NotchEnd::Square).unwrap();
    assert!((area(&square) - 14.0).abs() < 1e-12);
    let round = j.notch(2.0, 3.0, NotchEnd::Round).unwrap();
    assert!((area(&round) - (12.0 + PI / 2.0)).abs() < 1e-12);
    for notch in [square, round] {
        assert!((j.room_behind(&notch).unwrap() - 3.0).abs() < 1e-12);
    }
}

/// A half round as long as the notch or longer leaves no straight side to end.
#[test]
fn a_notch_that_cannot_be_cut_is_refused() {
    let j = upward(p(0.0, 0.0), 1.0);
    let cut = |w, d, end| j.notch(w, d, end).err();
    assert_eq!(cut(0.0, 1.0, NotchEnd::Square), Some(NotchRefusal::Size));
    assert_eq!(cut(1.0, -1.0, NotchEnd::Square), Some(NotchRefusal::Size));
    assert_eq!(
        cut(f64::NAN, 1.0, NotchEnd::Square),
        Some(NotchRefusal::Size)
    );
    assert_eq!(cut(4.0, 1.0, NotchEnd::Round), Some(NotchRefusal::Round));
    assert_eq!(cut(3.9, 1.0, NotchEnd::Round), None);
}
