// Written for solidcorex. Apache-2.0.
//! Which points place a circle or a line best (PF5074, research 107 slice S8): SolidCraft's
//! `cad_geom::circle_points` tests of the choosing half, on scx's types.

use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_planar::circle_points::{first_off_circle, line_ends, spread_three};
use scx_planar::sketch_geom::Circle;

const TOL: f64 = 1e-6;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

const fn ring(centre: Point2) -> Circle {
    Circle {
        centre,
        radius: 25.0,
    }
}

/// Points on `circle` at `degrees`.
fn on(circle: Circle, degrees: &[f64]) -> Vec<Point2> {
    degrees
        .iter()
        .filter_map(|d| UnitVec2::from_angle(d.to_radians()))
        .map(|way| circle.centre + *way * circle.radius)
        .collect()
}

/// A square of four: the first, the opposite one, then the one farthest from the line between
/// them, of two as far the last listed.
#[test]
fn the_three_spread_farthest_are_chosen() {
    let mut square = on(ring(Point2::ORIGIN), &[0.0, 90.0, 180.0, 270.0]);
    assert_eq!(spread_three(&square, TOL), Some([0, 2, 3]));
    if let Some(top) = square.get_mut(1) {
        *top += Vec2::new(0.0, 0.1);
    }
    assert_eq!(spread_three(&square, TOL), Some([0, 2, 1]), "the one moved");
    let fan = on(ring(p(40.0, -12.5)), &[0.0, 5.0, 10.0]);
    assert_eq!(spread_three(&fan, TOL), Some([0, 2, 1]));
}

/// Points on one line, or all in one place, or none, have no three to make a circle.
#[test]
fn points_on_one_line_or_one_point_have_no_three() {
    let bent = |by: f64| [p(0.0, 0.0), p(10.0, 0.0), p(20.0, by), p(30.0, 0.0)];
    assert_eq!(spread_three(&bent(TOL / 2.0), TOL), None);
    assert_eq!(spread_three(&bent(2.0 * TOL), TOL), Some([0, 3, 2]));
    assert_eq!(spread_three(&[p(3.0, 4.0); 3], TOL), None);
    assert_eq!(spread_three(&[], TOL), None);
}

/// The ends are found whatever order the points come in, a middle one first included.
#[test]
fn the_ends_of_points_on_one_line_are_found() {
    let line = [p(20.0, 10.0), p(40.0, 20.0), p(0.0, 0.0), p(30.0, 15.0)];
    assert_eq!(line_ends(&line), Some([2, 1]));
    let [_, rest @ ..] = &line;
    assert_eq!(line_ends(rest), Some([1, 0]));
    assert_eq!(line_ends(&[p(3.0, 4.0)]), Some([0, 0]));
    assert_eq!(line_ends(&[]), None);
}

/// The first point off is named with how far off it is; exactly the tolerance off is on.
#[test]
fn the_first_point_off_the_circle_is_named() {
    let circle = ring(Point2::ORIGIN);
    let square = on(circle, &[0.0, 90.0, 180.0, 270.0]);
    assert_eq!(first_off_circle(&square, circle, TOL), None);
    let moved = [p(25.0, 0.0), p(-25.25, 0.0), p(0.0, -25.5)];
    assert_eq!(first_off_circle(&moved, circle, TOL), Some((1, 0.25)));
    assert_eq!(first_off_circle(&[p(26.0, 0.0)], circle, 1.0), None);
}

/// Nothing hostile passes: a value that is not finite is off the circle, and a point that is not
/// finite has no three and is no line's end.
#[test]
fn hostile_values_are_never_on_a_circle() {
    let circle = ring(Point2::ORIGIN);
    let points = on(circle, &[0.0, 120.0, 240.0]);
    for bad in [f64::NAN, -f64::NAN, f64::INFINITY, -f64::INFINITY] {
        for i in 0..points.len() {
            let mut moved = points.clone();
            if let Some(m) = moved.get_mut(i) {
                m.x = bad;
            }
            assert!(first_off_circle(&moved, circle, TOL).is_some(), "{bad} {i}");
            assert_eq!(spread_three(&moved, TOL), None, "{bad} {i}");
            assert_eq!(line_ends(&moved), None, "{bad} {i}");
        }
        let centred = ring(p(bad, 0.0));
        assert!(first_off_circle(&points, centred, TOL).is_some());
        let radius = Circle {
            radius: bad,
            ..circle
        };
        assert!(first_off_circle(&points, radius, TOL).is_some());
    }
    assert!(first_off_circle(&points, circle, f64::NAN).is_some());
    assert!(spread_three(&points, f64::NAN).is_some());
}
