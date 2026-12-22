// Written for solidcorex. Apache-2.0.
//! Text boxes, tables, a view's sight and a torus in a view (PF5075, research 107 slice S9): the
//! tests of SolidCraft's `cad_geom::{annotation, view_orientation, torus_view}`, on scx's types.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_2;

use scx_drawing::sight::{
    AlignError, aligned_rotation, longest_straight, paper_sight, same_sight, turn_between,
    turned_up,
};
use scx_drawing::text_frame::{Align, Margins, TableLine, TableLines, TextFrame, table_lines};
use scx_drawing::torus_view::{Reach, TorusShape, circle_point};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::vector2d::{Axis2, Point2, UnitVec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn v(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    Vec3::new(x, y, z).normalized().unwrap()
}

fn close(a: Point2, b: Point2) {
    assert!(a.distance(b) < 1e-9, "{a:?} against {b:?}");
}

/// A level text box from the origin to (`width`, `height`).
fn level(width: f64, height: f64) -> TextFrame {
    TextFrame::around(0.0, [p(0.0, 0.0), p(width, height)]).unwrap()
}

fn margins(left: f64, top: f64, right: f64, bottom: f64) -> Margins {
    Margins {
        left,
        top,
        right,
        bottom,
    }
}

#[test]
fn text_sits_inside_its_margins_and_mirrored_text_starts_on_the_right() {
    let frame = level(20.0, 10.0);
    let off = margins(4.0, 1.0, 2.0, 3.0);
    let start = frame.anchor(off, Align::Start, Align::Start, false);
    close(start.at, p(4.0, 1.0));
    assert_eq!(start.width, 14.0);
    // The right margin keeps mirrored text off the right side.
    let mirrored = frame.anchor(off, Align::Start, Align::End, true);
    close(mirrored.at, p(18.0, 7.0));
    let none_left = margins(30.0, 0.0, 30.0, f64::NAN);
    let middle = frame.anchor(none_left, Align::Middle, Align::Middle, false);
    close(middle.at, p(10.0, 5.0));
    assert_eq!(middle.width, 0.0);
    // One margin wider than the box: the text is on its middle, not past its side.
    let one = margins(30.0, 0.0, 0.0, 0.0);
    let top = frame.anchor(one, Align::Middle, Align::Start, false);
    close(top.at, p(10.0, 0.0));
}

#[test]
fn a_turned_box_is_measured_on_its_own_axes() {
    // Text at 90 degrees reads up the plane, y down: along is -y, down is +x.
    let frame = TextFrame::around(90.0, [p(0.0, 0.0), p(5.0, 10.0)]).unwrap();
    let start = frame.anchor(Margins::default(), Align::Start, Align::Start, false);
    close(start.at, p(0.0, 10.0));
    assert_eq!(start.width, 10.0);
    let on_level = frame.on_axes_of(&level(1.0, 1.0)).unwrap().extent();
    close(on_level.min(), p(0.0, 0.0));
    close(on_level.max(), p(5.0, 10.0));
}

#[test]
fn a_box_round_nothing_is_none() {
    assert_eq!(TextFrame::around(0.0, []), None);
    assert_eq!(TextFrame::around(f64::NAN, [p(0.0, 0.0)]), None);
    let bad = [p(0.0, f64::NAN), p(1.0, 1.0)];
    assert_eq!(TextFrame::around(0.0, bad), None);
}

fn cell(s0: f64, s1: f64, t0: f64, t1: f64) -> Extent2d {
    Extent2d::spanning(p(s0, t0), p(s1, t1)).unwrap()
}

fn straight(a: Point2, b: Point2, width: f64) -> TableLine {
    TableLine {
        points: vec![a, b],
        closed: false,
        width,
    }
}

#[test]
fn table_lines_skip_merged_cells_and_the_outline() {
    let table = level(20.0, 10.0);
    let cells = [
        cell(0.0, 20.0, 0.0, 5.0),
        cell(0.0, 10.0, 5.0, 10.0),
        cell(10.0, 20.0, 5.0, 10.0),
    ];
    let widths = TableLines {
        outline: Some(0.2),
        header: None,
        rows: Some(0.1),
        cols: Some(0.1),
    };
    let lines = table_lines(&table, &cells, widths);
    let outline = TableLine {
        points: table.corners().to_vec(),
        closed: true,
        width: 0.2,
    };
    let row = straight(p(0.0, 5.0), p(20.0, 5.0), 0.1);
    let column = straight(p(10.0, 5.0), p(10.0, 10.0), 0.1);
    assert_eq!(lines, [outline, row, column]);
    let header = TableLines {
        header: Some(0.3),
        ..TableLines::default()
    };
    let under_first = straight(p(0.0, 5.0), p(20.0, 5.0), 0.3);
    assert_eq!(table_lines(&table, &cells, header), [under_first]);
    // Three rows, the left cell over the first two: the header line is under the first row only,
    // and not through the merged cell.
    let cells = [
        cell(0.0, 10.0, 0.0, 10.0),
        cell(10.0, 20.0, 0.0, 5.0),
        cell(10.0, 20.0, 5.0, 10.0),
        cell(0.0, 20.0, 10.0, 15.0),
    ];
    let beside_merged = straight(p(10.0, 5.0), p(20.0, 5.0), 0.3);
    let tall = table_lines(&level(20.0, 15.0), &cells, header);
    assert_eq!(tall, [beside_merged]);
}

/// The front view's paper: x to the right, z up, so it looks along y.
fn front() -> Frame {
    Frame::from_axes(Point3::ORIGIN, Vec3::X, -Vec3::Y).unwrap()
}

#[test]
fn a_quarter_turn_of_the_front_view_looks_along_y_with_x_up() {
    let paper = front();
    assert_eq!(paper.y(), UnitVec3::Z);
    let sight = paper_sight(&paper);
    assert_eq!(sight, UnitVec3::Y);
    assert!(same_sight(sight, unit(1e-4, 1.0, 0.0)));
    assert!(!same_sight(sight, UnitVec3::Z));
    assert_eq!(turned_up(&paper, UnitVec2::Y), Vec3::X);
    assert_eq!(turn_between(UnitVec3::X, &paper), Some(90.0));
    assert_eq!(turned_up(&paper, UnitVec2::X), Vec3::Z);
    assert_eq!(turn_between(UnitVec3::Z, &paper), Some(0.0));
    assert_eq!(turn_between(UnitVec3::Y, &paper), None);
    for degrees in [-170.0_f64, -45.0, 10.0, 135.0] {
        let turn = UnitVec2::from_angle(degrees.to_radians()).unwrap();
        let up = turned_up(&paper, turn).normalized().unwrap();
        assert!((turn_between(up, &paper).unwrap() - degrees).abs() < 1e-12);
    }
}

#[test]
fn line_alignment_keeps_the_nearest_half_turn_and_the_first_turn() {
    let edge = [p(0.0, 0.0), p(1.0, 1.0)];
    for (axis, first, now, want) in [
        (Axis2::X, 0.0, 0.0, 315.0),
        (Axis2::Y, 0.0, 0.0, 45.0),
        (Axis2::X, 90.0, 0.0, 45.0),
        (Axis2::X, 0.0, 200.0, 135.0),
        (Axis2::X, 0.0, 720.0, 315.0),
    ] {
        for selected in [edge, [edge[1], edge[0]]] {
            assert_eq!(aligned_rotation(selected, axis, first, now), Ok(want));
        }
    }
    // Both ways are a quarter turn: the clockwise one.
    let upright = [p(0.0, 0.0), p(0.0, 1.0)];
    assert_eq!(aligned_rotation(upright, Axis2::X, 0.0, 0.0), Ok(270.0));
}

/// An edge a hair off level is laid level by no turn, not by a whole one.
#[test]
fn a_turn_is_never_a_whole_one() {
    for rise in [1e-16, 3e-17, -1e-16, 0.0] {
        let edge = [p(0.0, 0.0), p(1.0, rise)];
        for now in [0.0, 360.0, -1e-20] {
            let turned = aligned_rotation(edge, Axis2::X, 0.0, now).unwrap();
            assert!((0.0..360.0).contains(&turned), "{rise} {now}: {turned}");
            assert!(turned.min(360.0 - turned) < 1e-13);
        }
    }
}

#[test]
fn the_longest_straight_edge_is_the_first_of_equals_and_bad_lines_are_refused() {
    let first = [p(0.0, 0.0), p(3.0, 4.0)];
    let as_long = [p(0.0, 0.0), p(0.0, 5.0)];
    let point = [p(0.0, 0.0); 2];
    assert_eq!(longest_straight([point, first, as_long]), Ok(first));
    assert_eq!(longest_straight([]), Err(AlignError::NoStraightEdge));
    assert_eq!(longest_straight([point]), Err(AlignError::NoStraightEdge));
    let endless = [p(0.0, 0.0), p(f64::INFINITY, 0.0)];
    let bad = longest_straight([first, endless]);
    assert_eq!(bad, Err(AlignError::NotFinite));
    let align = |edge, first, now| aligned_rotation(edge, Axis2::X, first, now);
    assert_eq!(align(point, 0.0, 0.0), Err(AlignError::NoDirection));
    assert_eq!(align(first, f64::NAN, 0.0), Err(AlignError::NotFinite));
    assert_eq!(align(first, 0.0, f64::INFINITY), Err(AlignError::NotFinite));
}

fn torus(centre: Point3, major: f64, minor: f64) -> TorusShape {
    TorusShape {
        centre,
        axis: UnitVec3::Z,
        major,
        minor,
    }
}

/// A ring of radius 17.5 about z, from the front (normal -y): `normal x axis` is -x. From above,
/// or leaning, there is no circle.
#[test]
fn a_torus_shows_its_tube_s_circles_only_square_to_its_axis() {
    let ring = torus(v(300.0, 20.0, 7.5), 17.5, 2.5);
    let want = [v(282.5, 20.0, 7.5), v(317.5, 20.0, 7.5)];
    assert_eq!(ring.tube_centres(-UnitVec3::Y, 1e-6), Some(want));
    for normal in [UnitVec3::Z, unit(0.0, -1.0, 0.1)] {
        assert_eq!(ring.tube_centres(normal, 1e-6), None);
    }
    assert_eq!(ring.tube_centres(-UnitVec3::Y, f64::NAN), None);
}

/// A barrel's side, a tube of 50 on a ring of 30, reaches 80, 20, -20 and -80 along x. A way off
/// square to the axis is refused; one a hair off is put square, so the points stay on the torus.
#[test]
fn a_torus_touches_planes_square_to_a_way_across_its_axis_at_four_points() {
    let barrel = torus(Point3::ORIGIN, 30.0, 50.0);
    let reach = |along: f64| Reach {
        along,
        at: v(along, 0.0, 0.0),
    };
    let want = [80.0, 20.0, -20.0, -80.0].map(reach);
    assert_eq!(barrel.tangents_along(UnitVec3::X, 1e-6), Some(want));
    // A lemon's ring point is across the axis: the same four.
    let lemon = torus(Point3::ORIGIN, -30.0, 50.0);
    assert_eq!(lemon.tangents_along(UnitVec3::X, 1e-6), Some(want));
    assert_eq!(barrel.tangents_along(unit(1.0, 0.0, 0.1), 1e-6), None);
    let ring = torus(v(1.0, 2.0, 3.0), 17.5, 2.5);
    let got = ring.tangents_along(unit(0.0, -1.0, 1e-9), 1e-6).unwrap();
    assert_eq!(got.map(|r| r.along), [20.0, 15.0, -15.0, -20.0]);
    assert!(got[1].at.distance(v(1.0, -13.0, 3.0)) < 1e-12);
}

#[test]
fn a_circle_point_turns_from_x_towards_y() {
    let centre = v(317.5, 20.0, 7.5);
    let at = |angle: f64| circle_point(centre, UnitVec3::X, UnitVec3::Z, 2.5, angle);
    assert_eq!(at(0.0), v(320.0, 20.0, 7.5));
    assert!(at(FRAC_PI_2).distance(v(317.5, 20.0, 10.0)) < 1e-12);
}

#[test]
fn a_torus_is_the_same_turned_over_and_another_with_another_radius() {
    let ring = torus(Point3::ORIGIN, 17.5, 2.5);
    let is_ring = |other: TorusShape| ring.is_same(&other, 1e-6, 0.999_999);
    let axis = |axis: UnitVec3| TorusShape { axis, ..ring };
    assert!(is_ring(axis(-UnitVec3::Z)));
    assert!(!is_ring(axis(UnitVec3::X)));
    assert!(!is_ring(TorusShape { minor: 3.0, ..ring }));
}
