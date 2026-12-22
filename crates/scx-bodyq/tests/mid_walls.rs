// Written for solidcorex. Apache-2.0.
//! Midsurface walls that meet at any angle (#32890): which sides of a sheet lie along a wall's
//! edge or a line, what moving a side onto a line does or why it is not made, and whole walls
//! joined with them. Every volume of material is given as its walls' faces, in plain
//! coordinates; the sheets, their areas and the joint lines are checked against closed forms
//! derived beside each case. The helpers read no proof mode: they are the same under Prove and
//! Sample.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::f64::consts::FRAC_PI_3;

use crate::along_common::doc;
use scx_bodyq::{
    BodyqError, BodyqRefusal, Facing, JointLine, Line3, Meeting, MoveLimits, Moved, Near,
    OutwardPlane, SheetOnPlane, SheetsMeeting, SideLine, WallsMeet, drafted_planes, facing_planes,
    joint_lines, move_edge_onto_line, move_edge_onto_line_within, onto_plane, planes_angle,
    planes_meeting, polygon_area, polygon_sides_along, polygon_sides_on_line,
};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn line(point: Point3, direction: Vec3) -> Line3 {
    Line3 { point, direction }
}

fn segment(a: Point3, b: Point3) -> SideLine {
    SideLine::Segment([a, b])
}

/// The document's coincidence held over `reach`.
fn near(reach: f64) -> Near {
    Near::of(
        doc().resolution(),
        Accuracy::ZERO,
        Accuracy::ZERO,
        mm(reach),
    )
    .unwrap()
}

fn coin() -> Length {
    near(1.0).coincidence()
}

fn refused<T: std::fmt::Debug>(got: Result<T, BodyqError>, why: BodyqRefusal) {
    match got {
        Err(BodyqError::Refused(r)) if r == why => {}
        other => panic!("{other:?}, not {why:?}"),
    }
}

/// The corners of a move that was made.
fn made(m: Result<Moved, BodyqError>) -> Vec<Point3> {
    match m.unwrap() {
        Moved::Polygon(corners) => corners,
        other => panic!("not moved: {other:?}"),
    }
}

fn close(got: &[Point3], want: &[Point3], within: f64) {
    assert_eq!(got.len(), want.len(), "{got:?}");
    assert!(
        got.iter().zip(want).all(|(g, w)| g.distance(*w) < within),
        "{got:?} against {want:?}"
    );
}

/// A 40 x 20 sheet in z = 0, its corners anticlockwise from the origin.
fn plate() -> [Point3; 4] {
    [
        p(0.0, 0.0, 0.0),
        p(40.0, 0.0, 0.0),
        p(40.0, 20.0, 0.0),
        p(0.0, 20.0, 0.0),
    ]
}

/// The line y = `y` in z = 0.
fn across_at(y: f64) -> Line3 {
    line(p(0.0, y, 0.0), v(1.0, 0.0, 0.0))
}

/// The line x = `x` in z = 0.
fn up_at(x: f64) -> Line3 {
    line(p(x, 0.0, 0.0), v(0.0, 1.0, 0.0))
}

// ---- which sides lie along an edge or a line ------------------------------------------------

#[test]
fn a_side_lies_along_a_longer_edge_it_is_part_of_either_way_round() {
    let sheet = plate();
    let along = |a: f64, b: f64, y: f64, slack: f64| {
        polygon_sides_along(&sheet, &segment(p(a, y, 0.0), p(b, y, 0.0)), mm(slack)).unwrap()
    };
    // The bottom side, x 0 to 40 at y = 0, lies within an edge from x = -5 to 45.
    assert_eq!(along(-5.0, 45.0, 0.0, 1e-6), [0]);
    assert_eq!(along(45.0, -5.0, 0.0, 1e-6), [0]);
    // It runs past the ends of a shorter one; past them by less than the slack it counts.
    assert!(along(10.0, 30.0, 0.0, 1e-6).is_empty());
    assert_eq!(along(0.001, 39.999, 0.0, 1e-2), [0]);
    assert!(along(0.001, 39.999, 0.0, 1e-4).is_empty());
    // Off the edge's line by 0.01.
    assert!(along(-5.0, 45.0, 0.01, 1e-3).is_empty());
    assert_eq!(along(-5.0, 45.0, 0.01, 2e-2), [0]);
}

#[test]
fn sides_on_a_whole_line_are_found_wherever_they_lie_on_it() {
    // Two sides on y = 0: x 0 to 10 and x 20 to 30.
    let l = [
        p(0.0, 0.0, 0.0),
        p(10.0, 0.0, 0.0),
        p(10.0, 5.0, 0.0),
        p(20.0, 5.0, 0.0),
        p(20.0, 0.0, 0.0),
        p(30.0, 0.0, 0.0),
        p(30.0, 10.0, 0.0),
        p(0.0, 10.0, 0.0),
    ];
    let far = line(p(100.0, 0.0, 0.0), v(-3.0, 0.0, 0.0));
    assert_eq!(polygon_sides_on_line(&l, &far, mm(1e-9)).unwrap(), [0, 4]);
    let across = polygon_sides_on_line(&l, &up_at(5.0), mm(1e-9)).unwrap();
    assert!(across.is_empty(), "{across:?}");
}

#[test]
fn an_edge_or_side_no_longer_than_the_slack_lies_along_nothing() {
    let point = p(0.0, 0.0, 0.0);
    for b in [point, p(1e-7, 0.0, 0.0)] {
        let got = polygon_sides_along(&plate(), &segment(point, b), mm(1e-6)).unwrap();
        assert!(got.is_empty(), "{got:?}");
    }
    // A unit square's left side is within a slack of 2 of the edge along its right side, so a
    // match there could be either.
    let square = [
        p(0.0, 0.0, 0.0),
        p(1.0, 0.0, 0.0),
        p(1.0, 1.0, 0.0),
        p(0.0, 1.0, 0.0),
    ];
    let right = segment(square[1], square[2]);
    let sides = |slack: f64| polygon_sides_along(&square, &right, mm(slack)).unwrap();
    assert!(sides(2.0).is_empty());
    assert_eq!(sides(1e-6), [1]);
    // The line y = 0.5 across it, slack 0.6: the sides x = 0 and 1, square to it, have both ends
    // within 0.6 of it, but drift 1 from it over their length. Those along it stand 0.5 off.
    let middle = polygon_sides_on_line(&square, &across_at(0.5), mm(0.6)).unwrap();
    assert_eq!(middle, [0, 2]);
}

#[test]
fn sides_within_coincidence_of_a_line_need_no_move() {
    let sheet = plate();
    let on = |x: f64| {
        let l = line(p(x, 7.0, 0.0), v(0.0, -2.0, 0.0));
        polygon_sides_on_line(&sheet, &l, coin()).unwrap()
    };
    let tenth = coin().mm() / 10.0;
    for x in [0.0, tenth, -tenth] {
        assert_eq!(on(x), [3], "{x}");
    }
    assert!(on(-1e-4).is_empty());
    // One end on it only.
    let slant = line(p(0.0, 0.0, 0.0), v(0.01, 1.0, 0.0));
    assert!(
        polygon_sides_on_line(&sheet, &slant, coin())
            .unwrap()
            .is_empty()
    );
    // Moved 1e-4 out, the sheet grows by 20e-4.
    let grown = made(move_edge_onto_line(&sheet, 3, &up_at(-1e-4), coin()));
    assert!((polygon_area(&grown).unwrap() - 800.002).abs() < 1e-9);
}

#[test]
fn nonsense_for_sides_is_refused() {
    let sheet = plate();
    let edge = segment(sheet[0], sheet[1]);
    let read =
        |c: &[Point3], along: &SideLine, slack: f64| polygon_sides_along(c, along, mm(slack));
    refused(read(&sheet[..2], &edge, 1e-6), BodyqRefusal::Corners);
    let nan = [p(f64::NAN, 0.0, 0.0), sheet[1], sheet[2], sheet[3]];
    refused(read(&nan, &edge, 1e-6), BodyqRefusal::NotFinite);
    let far = segment(sheet[0], p(f64::INFINITY, 0.0, 0.0));
    refused(read(&sheet, &far, 1e-6), BodyqRefusal::NotFinite);
    // Finite ends whose difference overflows: not measurable, so not "no side".
    let huge = segment(p(-1e308, 0.0, 0.0), p(1e308, 0.0, 0.0));
    refused(read(&sheet, &huge, 1e-6), BodyqRefusal::NotFinite);
    refused(read(&sheet, &edge, -1.0), BodyqRefusal::NotPositive);
    refused(read(&sheet, &edge, f64::NAN), BodyqRefusal::NotFinite);
    let still = line(sheet[0], v(0.0, 0.0, 0.0));
    refused(
        read(&sheet, &SideLine::Line(still), 1e-6),
        BodyqRefusal::NoDirection,
    );
    refused(
        polygon_sides_on_line(&sheet, &still, coin()),
        BodyqRefusal::NoDirection,
    );
}

// ---- a side moved, or why not ---------------------------------------------------------------

/// SolidCraft's `the_shipped_kernel_finds_and_moves_a_sheets_side`.
#[test]
fn a_sheets_side_is_found_and_moved_or_would_fold() {
    let sheet = [
        p(0.0, 0.0, 0.0),
        p(4.0, 0.0, 0.0),
        p(4.0, 2.0, 0.0),
        p(0.0, 2.0, 0.0),
    ];
    let edge = segment(p(-1.0, 0.0, 0.0), p(5.0, 0.0, 0.0));
    assert_eq!(polygon_sides_along(&sheet, &edge, mm(1e-9)).unwrap(), [0]);
    assert_eq!(
        polygon_sides_on_line(&sheet, &up_at(0.0), coin()).unwrap(),
        [3]
    );
    assert!(
        polygon_sides_on_line(&sheet, &up_at(5.0), coin())
            .unwrap()
            .is_empty()
    );
    assert_eq!(
        move_edge_onto_line(&sheet, 3, &up_at(5.0), coin()).unwrap(),
        Moved::Folds { edge: 2 }
    );
    let trimmed = made(move_edge_onto_line(&sheet, 3, &up_at(1.0), coin()));
    let want = [p(1.0, 0.0, 0.0), sheet[1], sheet[2], p(1.0, 2.0, 0.0)];
    close(&trimmed, &want, 1e-12);
}

/// Which sides lie on a line does not change with how far both stand from the origin.
#[test]
fn a_side_off_the_line_is_off_it_far_from_the_origin_too() {
    // The side from (n, n) to (n + 1, n + 1) beside the line through (0, 0) along (1, 1 + e)
    // stands n e / sqrt(2) off it at its near end. The corners are whole numbers wherever they
    // are moved to, so the gap is the same there: 7.07e-5, and 1.0006e-5.
    let c = mm(1e-5);
    for (n, slope, far) in [
        (100.0, 1.000_001, 1e12),
        (1024.0, 1.000_000_013_818_359_3, 1e9),
    ] {
        assert!(n * (slope - 1.0) / fmath::hypot(1.0, 1.0) > 1.0005e-5);
        for o in [0.0, far] {
            let sheet = [[n, n], [n + 1.0, n + 1.0], [n + 1.0, n]]
                .map(|[x, y]: [f64; 2]| p(o + x, o + y, 0.0));
            let on = |rise: f64| {
                let l = line(p(o, o, 0.0), v(1.0, rise, 0.0));
                polygon_sides_on_line(&sheet, &l, c).unwrap()
            };
            assert!(on(slope).is_empty(), "{n} at {o}");
            // The line along the side itself holds it.
            assert_eq!(on(1.0), [0], "{n} at {o}");
        }
    }
}

#[test]
fn a_move_that_would_fold_the_sheet_is_not_made() {
    let sheet = plate();
    let to = |edge: usize, l: &Line3| move_edge_onto_line(&sheet, edge, l, coin());
    assert_eq!(to(3, &up_at(45.0)).unwrap(), Moved::Folds { edge: 2 });
    // To x = 40 it closes up to nothing, no fold; to x = 30 it is trimmed to 10 x 20.
    assert!(polygon_area(&made(to(3, &up_at(40.0)))).unwrap() < 1e-9);
    assert!((polygon_area(&made(to(3, &up_at(30.0)))).unwrap() - 200.0).abs() < 1e-9);
    // The bottom past the top turns both sides beside it; the one before it is named.
    assert_eq!(to(0, &across_at(25.0)).unwrap(), Moved::Folds { edge: 3 });
}

#[test]
fn a_move_past_where_the_sides_beside_it_cross_is_not_made() {
    // The sides beside the top (4, 10) to (6, 10) meet at (5, 12.5).
    let sheet = [
        p(0.0, 0.0, 0.0),
        p(4.0, 10.0, 0.0),
        p(6.0, 10.0, 0.0),
        p(10.0, 0.0, 0.0),
    ];
    let to = |y: f64| move_edge_onto_line(&sheet, 1, &across_at(y), coin());
    let top = made(to(12.0));
    close(&top[1..3], &[p(4.8, 12.0, 0.0), p(5.2, 12.0, 0.0)], 1e-12);
    assert_eq!(to(15.0).unwrap(), Moved::Folds { edge: 1 });
    // Onto y = 12.5 itself it closes up there, no fold; closed, it is not moved again.
    let closed = made(to(12.5));
    close(&closed[1..3], &[p(5.0, 12.5, 0.0); 2], 1e-12);
    for y in [12.0, 12.5, 13.0] {
        assert_eq!(
            move_edge_onto_line(&closed, 1, &across_at(y), coin()).unwrap(),
            Moved::Collapsed { edge: 1 }
        );
    }
    // A top 0.001 wide turned round by 0.0012: past coincidence, however short.
    let narrow = [
        p(0.0, 0.0, 0.0),
        p(0.001, 1.0, 0.0),
        p(0.002, 1.0, 0.0),
        p(0.003, 0.0, 0.0),
    ];
    assert_eq!(
        move_edge_onto_line(&narrow, 1, &across_at(2.1), coin()).unwrap(),
        Moved::Folds { edge: 1 }
    );
}

/// SolidCraft's `a_joint_through_a_notch_in_the_sheet_keeps_its_edge_and_says_why`.
#[test]
fn a_joint_through_a_notch_in_the_sheet_is_not_made() {
    // A 10 x 10 square notched from its top down to y = 3 between x = 3 and 7. Its bottom onto
    // y = 2 stays below the notch; onto y = 5 it would cross the notch's side at (7, 5).
    let notched = [
        p(0.0, 0.0, 0.0),
        p(10.0, 0.0, 0.0),
        p(10.0, 10.0, 0.0),
        p(7.0, 10.0, 0.0),
        p(7.0, 3.0, 0.0),
        p(3.0, 3.0, 0.0),
        p(3.0, 10.0, 0.0),
        p(0.0, 10.0, 0.0),
    ];
    let to = |y: f64| move_edge_onto_line(&notched, 0, &across_at(y), coin());
    let low = made(to(2.0));
    close(&low[..2], &[p(0.0, 2.0, 0.0), p(10.0, 2.0, 0.0)], 1e-12);
    assert_eq!(low[2..], notched[2..]);
    // 100, less the notch's 4 x 7 and the strip 10 x 2.
    assert!((polygon_area(&low).unwrap() - 52.0).abs() < 1e-9);
    assert_eq!(to(5.0).unwrap(), Moved::Crosses { edge: 3 });
}

/// SolidCraft's `a_side_beside_one_closed_up_is_left_whole_and_said_why`.
#[test]
fn a_side_beside_one_closed_up_is_not_moved_and_says_which() {
    // A 40 x 20 sheet whose left side an earlier joint closed up at (0, 20).
    let c = plate();
    let sheet = [c[0], c[1], c[2], c[3], c[3]];
    let to = |edge: usize, l: &Line3| move_edge_onto_line(&sheet, edge, l, coin());
    assert_eq!(
        to(2, &across_at(25.0)).unwrap(),
        Moved::Collapsed { edge: 3 }
    );
    assert_eq!(to(3, &up_at(-5.0)).unwrap(), Moved::Collapsed { edge: 3 });
    // The bottom's neighbours have length.
    let low = made(to(0, &across_at(-5.0)));
    close(&low[..2], &[p(0.0, -5.0, 0.0), p(40.0, -5.0, 0.0)], 1e-12);
    assert_eq!(low[2..], sheet[2..]);
}

/// SolidCraft's `a_joint_whose_side_a_move_beside_it_closes_up_is_not_made`.
#[test]
fn a_side_a_later_move_beside_it_closes_up_no_longer_lies_on_its_line() {
    let sheet = [
        p(0.0, 0.0, 0.0),
        p(10.0, 0.0, 0.0),
        p(10.0, 10.0, 0.0),
        p(-10.0, 10.0, 0.0),
    ];
    // The bottom onto y = 2: the slanted side y = -x meets it at (-2, 2).
    let joint = across_at(2.0);
    let low = made(move_edge_onto_line(&sheet, 0, &joint, coin()));
    close(&low[..2], &[p(-2.0, 2.0, 0.0), p(10.0, 2.0, 0.0)], 1e-12);
    // The right side onto x = -2 slides the bottom's corner onto its other one: the triangle
    // left, 8 x 8 / 2, meets the joint at a point only.
    let closed = made(move_edge_onto_line(&low, 1, &up_at(-2.0), coin()));
    let tip = p(-2.0, 2.0, 0.0);
    close(&closed, &[tip, tip, p(-2.0, 10.0, 0.0), sheet[3]], 1e-12);
    assert!((polygon_area(&closed).unwrap() - 32.0).abs() < 1e-9);
    assert!(
        polygon_sides_on_line(&closed, &joint, coin())
            .unwrap()
            .is_empty()
    );
    // Onto x = 5 the bottom keeps 7 of its length on the line.
    let open = made(move_edge_onto_line(&low, 1, &up_at(5.0), coin()));
    close(&open[..2], &[tip, p(5.0, 2.0, 0.0)], 1e-12);
    assert_eq!(polygon_sides_on_line(&open, &joint, coin()).unwrap(), [0]);
}

#[test]
fn a_kink_that_shows_over_the_reach_is_not_parallel() {
    let floor = OutwardPlane {
        point: p(0.0, 0.0, 2.0),
        outward: v(0.0, 0.0, 1.0),
    };
    let with = |outward: Vec3| {
        let other = OutwardPlane {
            point: p(0.0, 0.0, 0.0),
            outward,
        };
        let angle = planes_angle(&floor, &other, &near(100.0)).unwrap();
        let meets = planes_meeting(&floor, &other, &near(100.0)).unwrap();
        // One reading: parallel planes are the ones that meet in no line.
        assert_eq!(
            angle.parallel,
            meets == Meeting::Parallel,
            "{angle:?} {meets:?}"
        );
        angle
    };
    for w in [v(0.0, 0.0, -1.0), v(1e-15, -1e-15, 1.0)] {
        assert!(with(w).parallel);
    }
    // 0.3 degrees, and square.
    let kink = with(v(0.005_236, 0.0, 1.0));
    assert!(!kink.parallel && !kink.square, "{kink:?}");
    assert!(!with(v(1.0, 0.0, 0.0)).parallel);
}

// ---- whole walls ----------------------------------------------------------------------------

/// What lies across an edge of a wall's face.
#[derive(Clone, Copy)]
enum Across {
    /// A face of another wall.
    Wall(usize),
    /// A face closing the wall: a plane in no wall.
    Closing(OutwardPlane),
    /// A face that closes neither (it borders one of the wall's faces only).
    Other,
}

/// One face of a wall: its corners in order, and what lies across each edge (from that corner
/// to the next).
type Face = Vec<(Point3, Across)>;

/// A flat wall: its two faces, the plane halfway between them, and the part of that plane both
/// faces cover.
struct Wall {
    faces: [Face; 2],
    mid: OutwardPlane,
    sheet: Vec<Point3>,
}

fn corners(face: &Face) -> Vec<Point3> {
    face.iter().map(|(c, _)| *c).collect()
}

fn ends(c: &[Point3]) -> impl Iterator<Item = (Point3, Point3)> + '_ {
    c.iter().copied().zip(c.iter().copied().cycle().skip(1))
}

/// The plane of a convex or stepped face, facing away from `inside`.
fn plane_of(c: &[Point3], inside: Point3) -> OutwardPlane {
    let n = ends(c).fold(v(0.0, 0.0, 0.0), |n, (a, b)| n + (a - c[0]).cross(b - c[0]));
    let away = c[0].distance_along(inside, n) > 0.0;
    OutwardPlane {
        point: c[0],
        outward: if away { n } else { n * -1.0 },
    }
}

/// The part of the polygon `c` inside the convex polygon `by`, both in the plane of normal `n`:
/// corners within 1e-9 of an edge of `by` are on it, and no two corners are left that near.
fn clipped(c: &[Point3], by: &[Point3], n: Vec3) -> Vec<Point3> {
    let turn = ends(by).fold(0.0, |s, (a, b)| s + (a - by[0]).cross(b - by[0]).dot(n));
    let n = n * (turn.signum() / n.length());
    let mut out = c.to_vec();
    for (a, b) in ends(by) {
        let inward = n.cross(b - a) * (1.0 / a.distance(b));
        let mut kept: Vec<Point3> = Vec::new();
        for (from, to) in ends(&out) {
            let (h0, h1) = (from.distance_along(a, inward), to.distance_along(a, inward));
            if h0 >= -1e-9 {
                kept.push(from);
            }
            if (h0 >= -1e-9) != (h1 >= -1e-9) {
                kept.push(from + (to - from) * (h0 / (h0 - h1)));
            }
        }
        let last = kept.last().copied();
        let mut prev = last;
        out = Vec::new();
        for q in kept {
            if prev.is_none_or(|r| r.distance(q) > 1e-8) {
                out.push(q);
            }
            prev = Some(q);
        }
    }
    out
}

impl Wall {
    /// The wall between two faces, its halfway plane the kernel's.
    fn between(a: Face, b: Face) -> Self {
        let (ca, cb) = (corners(&a), corners(&b));
        let (pa, pb) = (plane_of(&ca, cb[0]), plane_of(&cb, ca[0]));
        let n = near(100.0);
        let mid = match facing_planes(&pa, &pb, &n).unwrap() {
            Facing::Pair(f) => OutwardPlane {
                point: f.mid_point,
                outward: f.toward_first,
            },
            _ => match drafted_planes(&pa, &pb, &n).unwrap() {
                Facing::Pair(d) => d.bisector,
                other => panic!("no wall: {other:?}"),
            },
        };
        let seen = |c: &[Point3]| -> Vec<Point3> {
            c.iter().map(|q| onto_plane(&mid, *q).unwrap()).collect()
        };
        let sheet = clipped(&seen(&ca), &seen(&cb), mid.outward);
        Self {
            faces: [a, b],
            mid,
            sheet,
        }
    }

    /// The wall's thickest section: how far a corner of one face lies from the other's plane.
    fn thickest(&self) -> f64 {
        let [a, b] = [0, 1].map(|i| corners(&self.faces[i]));
        let plane = plane_of(&a, b[0]);
        let unit = plane.outward * (1.0 / plane.outward.length());
        b.iter()
            .map(|c| c.distance_along(plane.point, unit).abs())
            .fold(0.0, f64::max)
    }

    /// The wall, turned and moved.
    fn carried(&self, by: &impl Fn(Point3) -> Point3) -> Self {
        let turn = |n: Vec3| by(p(n.x, n.y, n.z)) - by(p(0.0, 0.0, 0.0));
        let plane = |q: &OutwardPlane| OutwardPlane {
            point: by(q.point),
            outward: turn(q.outward),
        };
        let face = |f: &Face| -> Face {
            f.iter()
                .map(|(c, across)| {
                    let across = match across {
                        Across::Closing(q) => Across::Closing(plane(q)),
                        other => *other,
                    };
                    (by(*c), across)
                })
                .collect()
        };
        let [a, b] = &self.faces;
        Self {
            faces: [face(a), face(b)],
            mid: plane(&self.mid),
            sheet: self.sheet.iter().map(|c| by(*c)).collect(),
        }
    }
}

/// How near a sheet's side lies along a wall's edge: a hundred coincidences, as SolidCraft
/// takes it.
fn matching() -> f64 {
    coin().mm() * 100.0
}

/// The line two planes meet in.
fn meeting(a: &OutwardPlane, b: &OutwardPlane) -> Line3 {
    match planes_meeting(a, b, &near(100.0)).unwrap() {
        Meeting::Line(l) => l,
        other => panic!("{other:?}"),
    }
}

/// What an app allows a side of `sheet` moved onto the line `w`'s halfway plane meets `other` in,
/// a plane `across_by` thick (none for a face closing the wall): the drift of half a degree over
/// the side, and a travel of the walls' thicknesses over the sine of the angle they meet at. An
/// edge of two walls lies at most half that from the line; the other half is for a side beside
/// it that slants.
fn allowed(
    w: &Wall,
    sheet: &[Point3],
    k: usize,
    other: &OutwardPlane,
    across_by: f64,
) -> MoveLimits {
    let side = sheet[k].distance(sheet[(k + 1) % sheet.len()]);
    let drift = side * fmath::sin(0.5_f64.to_radians());
    let angle = planes_angle(&w.mid, other, &near(100.0)).unwrap().angle;
    MoveLimits {
        drift: mm(drift),
        travel: mm((w.thickest() + across_by) / fmath::sin(angle) + drift),
    }
}

/// The sheets of `walls`, joined as SolidCraft joins them: each side of a sheet along an edge of
/// its wall's faces (one that is an edge end for end lies along that edge only) moves onto the
/// line its halfway plane meets the other wall's in, or meets the face closing the wall in, where
/// it does not lie on that already. And what was not moved.
fn joined(walls: &[Wall]) -> (Vec<Vec<Point3>>, Vec<Moved>) {
    let mut not_made = Vec::new();
    let sheets = walls
        .iter()
        .map(|w| {
            let mut found: Vec<(usize, bool, Across)> = Vec::new();
            for face in &w.faces {
                for ((a, b), (_, across)) in ends(&corners(face)).zip(face) {
                    let seen = [
                        onto_plane(&w.mid, a).unwrap(),
                        onto_plane(&w.mid, b).unwrap(),
                    ];
                    let along = SideLine::Segment(seen);
                    for k in polygon_sides_along(&w.sheet, &along, mm(matching())).unwrap() {
                        let length = w.sheet[k].distance(w.sheet[(k + 1) % w.sheet.len()]);
                        let whole = (seen[0].distance(seen[1]) - length).abs() < matching();
                        found.push((k, whole, *across));
                    }
                }
            }
            let mut sheet = w.sheet.clone();
            for (k, whole, across) in &found {
                if !whole
                    && found
                        .iter()
                        .any(|(j, end_for_end, _)| j == k && *end_for_end)
                {
                    continue;
                }
                let (other, across_by) = match across {
                    Across::Wall(i) => (&walls[*i].mid, walls[*i].thickest()),
                    Across::Closing(plane) => (plane, 0.0),
                    Across::Other => continue,
                };
                let target = meeting(&w.mid, other);
                let there = polygon_sides_on_line(&sheet, &target, coin()).unwrap();
                if matches!(across, Across::Closing(_)) && there.contains(k) {
                    continue;
                }
                let strict = move_edge_onto_line(&sheet, *k, &target, coin()).unwrap();
                // An app's limits stop none of these moves, and change none.
                let limits = allowed(w, &sheet, *k, other, across_by);
                let within = move_edge_onto_line_within(&sheet, *k, &target, coin(), &limits);
                assert_eq!(within.unwrap().moved, strict, "{limits:?}");
                match strict {
                    Moved::Polygon(moved) => sheet = moved,
                    other => not_made.push(other),
                }
            }
            sheet
        })
        .collect();
    (sheets, not_made)
}

/// The joint lines of the joined `sheets` of `walls`, each two walls across an edge a meeting.
fn lines_of(walls: &[Wall], sheets: &[Vec<Point3>]) -> Vec<JointLine> {
    let mut meetings = Vec::new();
    for (i, w) in walls.iter().enumerate() {
        for (_, across) in w.faces.iter().flatten() {
            if let Across::Wall(j) = across {
                meetings.push(SheetsMeeting {
                    line: meeting(&w.mid, &walls[*j].mid),
                    sheets: vec![i, *j],
                });
            }
        }
    }
    let on: Vec<SheetOnPlane<'_>> = walls
        .iter()
        .zip(sheets)
        .map(|(w, c)| SheetOnPlane {
            corners: c,
            plane: w.mid,
        })
        .collect();
    joint_lines(&on, &meetings, &near(100.0), &Stop::new()).unwrap()
}

/// How the walls meet on the joint line from `a` to `b`, and the sheets on it.
fn on_line(got: &[JointLine], a: Point3, b: Point3) -> (WallsMeet, Vec<usize>) {
    let at = |s: Point3, t: Point3| s.distance(t) < 1e-9;
    got.iter()
        .find(|j| {
            let [x, y] = j.ends;
            (at(x, a) && at(y, b)) || (at(x, b) && at(y, a))
        })
        .map_or_else(
            || panic!("no line {a:?} {b:?} in {got:?}"),
            |j| (j.meet, j.sheets.clone()),
        )
}

fn total(sheets: &[Vec<Point3>]) -> f64 {
    sheets.iter().map(|c| polygon_area(c).unwrap()).sum()
}

fn is(got: f64, want: f64) {
    assert!((got - want).abs() < want * 1e-9, "{got} against {want}");
}

fn closing(point: Point3, outward: Vec3) -> Across {
    Across::Closing(OutwardPlane { point, outward })
}

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// The face of a wall standing along y from -50 to 50, drawn from `from` to `to` (each x, z),
/// what lies across it at those two ends given; its y ends are closed square.
fn along_y(from: [f64; 2], to: [f64; 2], at_from: Across, at_to: Across) -> Face {
    let at = |[x, z]: [f64; 2], y: f64| p(x, y, z);
    vec![
        (at(from, -50.0), at_from),
        (at(from, 50.0), closing(p(0.0, 50.0, 0.0), Y)),
        (at(to, 50.0), at_to),
        (at(to, -50.0), closing(p(0.0, -50.0, 0.0), Y)),
    ]
}

/// A rib `t` thick leaning `deg` from upright, its halfway plane through x = 0 on the top of a
/// floor `tf` thick, up to a level top `slope` up its slope; the floor from `x[0]` to `x[1]`,
/// both 100 along y. The rib splits the floor's top: the floor is walls 1 and 2, the rib 0.
fn leaning_tee(deg: f64, t: f64, tf: f64, slope: f64, x: [f64; 2]) -> Vec<Wall> {
    let (sin, cos) = (fmath::sin(deg.to_radians()), fmath::cos(deg.to_radians()));
    let (half, top) = (t / 2.0 / cos, tf + slope * cos);
    let lean = |z: f64| (z - tf) * sin / cos;
    let level = closing(p(0.0, 0.0, top), Z);
    let rib = |side: f64, floor: usize| {
        along_y(
            [side * half, tf],
            [side * half + lean(top), top],
            Across::Wall(floor),
            level,
        )
    };
    let end = |i: usize| closing(p(x[i], 0.0, 0.0), X);
    let bottom = || along_y([x[0], 0.0], [x[1], 0.0], end(0), end(1));
    vec![
        Wall::between(rib(-1.0, 1), rib(1.0, 2)),
        Wall::between(
            along_y([x[0], tf], [-half, tf], end(0), Across::Wall(0)),
            bottom(),
        ),
        Wall::between(
            along_y([x[1], tf], [half, tf], end(1), Across::Wall(0)),
            bottom(),
        ),
    ]
}

/// A leaning tee joined: the rib's sheet from the floor's halfway plane, x = -(tf / 2) tan,
/// z = tf / 2, to its top, (slope sin, tf + slope cos), so 100 (top - foot) / cos; the floor's
/// two pieces whole between them; one T.
fn assert_leaning_tee([deg, t, tf, slope]: [f64; 4], x: [f64; 2], within: f64) {
    let a = deg.to_radians();
    let (sin, cos) = (fmath::sin(a), fmath::cos(a));
    let foot = [-(tf / 2.0) * sin / cos, tf / 2.0];
    let top = [slope * sin, tf + slope * cos];
    let walls = leaning_tee(deg, t, tf, slope, x);
    let (sheets, not_made) = joined(&walls);
    assert!(not_made.is_empty(), "{deg}: {not_made:?}");
    is(total(&sheets[1..]), 100.0 * (x[1] - x[0]));
    is(total(&sheets[..1]), 100.0 * (top[1] - foot[1]) / cos);
    for c in &sheets[0] {
        let on = |[x, z]: [f64; 2]| {
            [-50.0, 50.0]
                .iter()
                .any(|y| c.distance(p(x, *y, z)) < within)
        };
        assert!(
            on(foot) || on(top),
            "{deg}: {c:?}, not on {foot:?} or {top:?}"
        );
    }
    let lines = lines_of(&walls, &sheets);
    assert_eq!(lines.len(), 1, "{deg}: {lines:?}");
    let got = on_line(
        &lines,
        p(foot[0], -50.0, foot[1]),
        p(foot[0], 50.0, foot[1]),
    );
    assert_eq!(got, (WallsMeet::Tee, vec![0, 1, 2]), "{deg}");
}

/// SolidCraft's `a_square_tee_is_joined_as_before_whichever_way_it_is_turned` and
/// `a_square_tee_saved_by_0_67_0_reopens_unchanged`.
#[test]
fn a_square_tee_is_joined_whichever_way_it_is_turned() {
    // The floor 80 x 100 and the rib 100 x 22, from z = 2 to 24.
    assert_leaning_tee([0.0, 3.0, 4.0, 20.0], [-40.0, 40.0], 1e-12);
    // Turned 37 degrees about (1, 2, 3) and moved.
    let axis = v(1.0, 2.0, 3.0) * (1.0 / 14.0_f64.sqrt());
    let (sin, cos) = (
        fmath::sin(37.0_f64.to_radians()),
        fmath::cos(37.0_f64.to_radians()),
    );
    let turned = |q: Point3| {
        let r = q - p(0.0, 0.0, 0.0);
        p(10.0, -20.0, 30.0) + r * cos + axis.cross(r) * sin + axis * (axis.dot(r) * (1.0 - cos))
    };
    let walls: Vec<Wall> = leaning_tee(0.0, 3.0, 4.0, 20.0, [-40.0, 40.0])
        .iter()
        .map(|w| w.carried(&turned))
        .collect();
    let (sheets, not_made) = joined(&walls);
    assert!(not_made.is_empty(), "{not_made:?}");
    is(total(&sheets), 10200.0);
    let lines = lines_of(&walls, &sheets);
    assert_eq!(lines.len(), 1, "{lines:?}");
    let got = on_line(
        &lines,
        turned(p(0.0, -50.0, 2.0)),
        turned(p(0.0, 50.0, 2.0)),
    );
    assert_eq!(got, (WallsMeet::Tee, vec![0, 1, 2]));
}

/// SolidCraft's `a_leaning_tee_ends_on_the_floors_halfway_plane_at_any_lean`.
#[test]
fn a_leaning_tee_ends_on_the_floors_halfway_plane_at_any_lean() {
    for deg in [15.0, -15.0, 45.0, 75.0] {
        assert_leaning_tee([deg, 3.0, 4.0, 20.0], [-40.0, 40.0], 1e-9);
    }
    // 0.001 degrees: the rib's top side stands 2.6e-5 off its line, past coincidence, and moves.
    assert_leaning_tee([0.001, 3.0, 4.0, 20.0], [-40.0, 40.0], 1e-9);
}

/// SolidCraft's
/// `walls_of_different_thickness_and_a_wall_at_five_degrees_to_its_floor_meet_on_their_halfway_planes`.
#[test]
fn walls_of_different_thickness_and_one_at_five_degrees_meet_on_their_halfway_planes() {
    assert_leaning_tee([30.0, 2.0, 6.0, 20.0], [-40.0, 40.0], 1e-9);
    assert_leaning_tee([85.0, 3.0, 4.0, 60.0], [-60.0, 100.0], 1e-9);
}

/// SolidCraft's
/// `a_wall_leaning_at_a_slant_is_listed_as_the_build_joins_it_and_built_past_the_floors_edge`.
#[test]
fn a_leaning_wall_past_the_floors_edge_is_joined_over_the_floor() {
    // A wall 3 thick leaning 15 degrees through a floor 100 x 100 x 4, flush with its bottom, its
    // halfway plane x = z tan 15; from y = -50 to 100, 50 past the floor's edge. Its sheet, its
    // two faces' shared part, has a foot over the floor and one past it (the floor's bottom runs
    // under the wall there), each moved onto the floor's halfway plane z = 2, and the side at the
    // floor's edge between them closes up. 150 long from z = 2 to 24.
    let (sin, cos) = (
        fmath::sin(15.0_f64.to_radians()),
        fmath::cos(15.0_f64.to_radians()),
    );
    let (tan, half) = (sin / cos, 1.5 / cos);
    let floor = |side: f64| {
        let end = |x: f64| closing(p(x, 0.0, 0.0), X);
        Wall::between(
            along_y(
                [side * 50.0, 4.0],
                [side * half + 4.0 * tan, 4.0],
                end(side * 50.0),
                Across::Wall(0),
            ),
            along_y([-50.0, 0.0], [50.0, 0.0], end(-50.0), end(50.0)),
        )
    };
    let face = |side: f64, piece: usize| -> Face {
        let at = |y: f64, z: f64| p(side * half + z * tan, y, z);
        let edge = |y: f64| closing(p(0.0, y, 0.0), Y);
        vec![
            (at(-50.0, 4.0), Across::Wall(piece)),
            (at(50.0, 4.0), edge(50.0)),
            (at(50.0, 0.0), Across::Wall(piece)),
            (at(100.0, 0.0), edge(100.0)),
            (at(100.0, 24.0), closing(p(0.0, 0.0, 24.0), Z)),
            (at(-50.0, 24.0), edge(-50.0)),
        ]
    };
    // Seen on the halfway plane a face stands 1.5 sin 15 higher (right) or lower (left).
    let (rise, on) = (1.5 * sin, |y: f64, z: f64| p(z * tan, y, z));
    let wall = Wall {
        faces: [face(1.0, 2), face(-1.0, 1)],
        mid: OutwardPlane {
            point: p(0.0, 0.0, 0.0),
            outward: v(cos, 0.0, -sin),
        },
        sheet: vec![
            on(-50.0, 4.0 + rise),
            on(50.0, 4.0 + rise),
            on(50.0, rise),
            on(100.0, rise),
            on(100.0, 24.0 - rise),
            on(-50.0, 24.0 - rise),
        ],
    };
    let walls = [wall, floor(-1.0), floor(1.0)];
    let (sheets, not_made) = joined(&walls);
    // Nothing but the closed side, already where the floor's end face holds it.
    assert!(
        not_made.iter().all(|m| *m == Moved::Collapsed { edge: 1 }),
        "{not_made:?}"
    );
    let want = [
        on(-50.0, 2.0),
        on(50.0, 2.0),
        on(50.0, 2.0),
        on(100.0, 2.0),
        on(100.0, 24.0),
        on(-50.0, 24.0),
    ];
    close(&sheets[0], &want, 1e-9);
    is(total(&sheets[..1]), 150.0 * 22.0 / cos);
    is(total(&sheets[1..]), 10000.0);
    let lines = lines_of(&walls, &sheets);
    assert_eq!(lines.len(), 1, "{lines:?}");
    let got = on_line(&lines, on(-50.0, 2.0), on(50.0, 2.0));
    assert_eq!(got, (WallsMeet::Tee, vec![0, 1, 2]));
}

/// SolidCraft's `a_tee_on_a_tilted_floor_ends_on_the_floors_halfway_plane`.
#[test]
fn a_tee_on_a_tilted_floor_ends_on_the_floors_halfway_plane() {
    // A floor 100 x 60 x 4 turned 20 degrees about x, and an upright rib 3 thick on y = 0 up to
    // z = 20: its foot where the floor's halfway plane meets y = 0, z = 2 / cos 20.
    let (sin, cos) = (
        fmath::sin(20.0_f64.to_radians()),
        fmath::cos(20.0_f64.to_radians()),
    );
    let turned = |x: f64, y: f64, z: f64| p(x, y * cos - z * sin, y * sin + z * cos);
    let ends_x = |x: f64| closing(p(x, 0.0, 0.0), X);
    // A face from x = -50 to 50 between `a` and `b`, which give its corner at an x.
    let face = |a: &dyn Fn(f64) -> Point3, b: &dyn Fn(f64) -> Point3, at_a, at_b| -> Face {
        vec![
            (a(-50.0), at_a),
            (a(50.0), ends_x(50.0)),
            (b(50.0), at_b),
            (b(-50.0), ends_x(-50.0)),
        ]
    };
    let end = |y: f64| closing(turned(0.0, y, 0.0), v(0.0, cos, sin));
    let rib = |y: f64, piece: usize| {
        let foot = (4.0 + y * sin) / cos;
        face(
            &|x| p(x, y, foot),
            &|x| p(x, y, 20.0),
            Across::Wall(piece),
            closing(p(0.0, 0.0, 20.0), Z),
        )
    };
    let floor = |side: f64| {
        let at_rib = (side * 1.5 + 4.0 * sin) / cos;
        Wall::between(
            face(
                &|x| turned(x, side * 30.0, 4.0),
                &|x| turned(x, at_rib, 4.0),
                end(side * 30.0),
                Across::Wall(0),
            ),
            face(
                &|x| turned(x, -30.0, 0.0),
                &|x| turned(x, 30.0, 0.0),
                end(-30.0),
                end(30.0),
            ),
        )
    };
    let walls = [
        Wall::between(rib(-1.5, 1), rib(1.5, 2)),
        floor(-1.0),
        floor(1.0),
    ];
    let (sheets, not_made) = joined(&walls);
    assert!(not_made.is_empty(), "{not_made:?}");
    let z = 2.0 / cos;
    is(total(&sheets[1..]), 6000.0);
    is(total(&sheets), 6000.0 + 100.0 * (20.0 - z));
    let lines = lines_of(&walls, &sheets);
    assert_eq!(lines.len(), 1, "{lines:?}");
    let got = on_line(&lines, p(-50.0, 0.0, z), p(50.0, 0.0, z));
    assert_eq!(got, (WallsMeet::Tee, vec![0, 1, 2]));
}

/// SolidCraft's
/// `an_l_at_120_degrees_with_its_end_cut_at_a_slant_closes_on_its_halfway_planes_and_the_cut`.
#[test]
fn an_l_at_120_degrees_cut_at_a_slant_closes_on_its_halfway_planes_and_the_cut() {
    // A plate 2 thick bent up at 120 degrees: a floor z 0 to 2 out to x = 40, and a leg between
    // sin 60 x + cos 60 z = 0 and 2, up to z = 30. The halfway planes meet on x = 1 / sqrt 3,
    // z = 1; up the leg from there, z = 1 + s sin 60.
    let (sin, cos) = (fmath::sin(FRAC_PI_3), 0.5);
    let (x, tan30) = (1.0 / 3.0_f64.sqrt(), 1.0 / 3.0_f64.sqrt());
    let top = 29.0 / sin;
    // From y = -50 to `end` at each z, closed by `cut`.
    let part = |end: &dyn Fn(f64) -> f64, cut: Across| {
        let face = |from: [f64; 2], to: [f64; 2], at_to| -> Face {
            vec![
                (
                    p(from[0], -50.0, from[1]),
                    Across::Wall(usize::from(from[1] == to[1])),
                ),
                (p(from[0], end(from[1]), from[1]), cut),
                (p(to[0], end(to[1]), to[1]), at_to),
                (p(to[0], -50.0, to[1]), closing(p(0.0, -50.0, 0.0), Y)),
            ]
        };
        let leg = |off: f64, z: f64| [(off - z * cos) / sin, z];
        let (right, level) = (closing(p(40.0, 0.0, 0.0), X), closing(p(0.0, 0.0, 30.0), Z));
        // The floor is wall 0, the leg wall 1.
        [
            Wall::between(
                face([0.0, 0.0], [40.0, 0.0], right),
                face(leg(2.0, 2.0), [40.0, 2.0], right),
            ),
            Wall::between(
                face([0.0, 0.0], leg(0.0, 30.0), level),
                face(leg(2.0, 2.0), leg(2.0, 30.0), level),
            ),
        ]
    };
    let check = |walls: &[Wall], floor: f64, leg: f64, end: f64| {
        let (sheets, not_made) = joined(walls);
        assert!(not_made.is_empty(), "{not_made:?}");
        is(total(&sheets[..1]), floor);
        is(total(&sheets[1..]), leg);
        let lines = lines_of(walls, &sheets);
        assert_eq!(lines.len(), 1, "{lines:?}");
        let got = on_line(&lines, p(x, -50.0, 1.0), p(x, end, 1.0));
        assert_eq!(got, (WallsMeet::Corner, vec![0, 1]));
    };
    let square = part(&|_| 50.0, closing(p(0.0, 50.0, 0.0), Y));
    check(&square, 100.0 * (40.0 - x), 100.0 * top, 50.0);
    // Cut: the floor's sheet ends on y = 45 - tan 30 (at z = 1), the leg's on
    // y = 45 - tan 30 (1 + s sin 60) = 45 - tan 30 - s / 2.
    let (s30, c30) = (0.5, sin);
    let cut = part(
        &|z| 45.0 - z * tan30,
        closing(p(0.0, 45.0, 0.0), v(0.0, c30, s30)),
    );
    check(
        &cut,
        (40.0 - x) * (95.0 - tan30),
        (95.0 - tan30) * top - top * top / 4.0,
        45.0 - tan30,
    );
}

/// SolidCraft's `a_wedge_pairs_on_its_bisector_with_its_thinnest_and_thickest_sections` (the
/// sheet; its thicknesses are `drafted_planes`').
#[test]
fn a_wedges_sheet_runs_along_its_bisector_from_end_to_end() {
    // The face y = 0 from x = 0 to 60 and one from (0, 2) drafted 3 degrees, 40 tall. Its ends
    // x = 0 and 60 cross the bisector 1.5 degrees off square, 60 / cos 1.5 apart along it.
    let tan = fmath::tan(3.0_f64.to_radians());
    let face = |y0: f64, y1: f64| -> Face {
        let level = |z: f64| closing(p(0.0, 0.0, z), Z);
        vec![
            (p(0.0, y0, 0.0), level(0.0)),
            (p(60.0, y1, 0.0), closing(p(60.0, 0.0, 0.0), X)),
            (p(60.0, y1, 40.0), level(40.0)),
            (p(0.0, y0, 40.0), closing(p(0.0, 0.0, 0.0), X)),
        ]
    };
    let walls = [Wall::between(face(0.0, 0.0), face(2.0, 2.0 + 60.0 * tan))];
    let (sheets, not_made) = joined(&walls);
    assert!(not_made.is_empty(), "{not_made:?}");
    is(total(&sheets), 2400.0 / fmath::cos(1.5_f64.to_radians()));
    let on_end = |x: f64| sheets[0].iter().filter(|c| (c.x - x).abs() < 1e-9).count();
    assert_eq!((on_end(0.0), on_end(60.0)), (2, 2), "{sheets:?}");
    // As far behind one face as the other.
    let cos = fmath::cos(3.0_f64.to_radians());
    for c in &sheets[0] {
        assert!((c.y - (2.0 + c.x * tan - c.y) * cos).abs() < 1e-9, "{c:?}");
    }
}

/// SolidCraft's `the_issue_24285_part_saved_by_0_67_0_says_its_midsurface_came_out_differently`:
/// the part, built afresh.
#[test]
fn crossing_leaning_ribs_meet_on_the_line_their_halfway_planes_meet_in() {
    // A floor 100 x 100 x 4 and two ribs 3 thick crossing, each leaning 15 degrees, their halfway
    // planes x = u and y = u with u = tan 15 (z - 4), tops at z = 24. They meet on x = y = u, so
    // a rib's halves are (1100 -+ 198 tan 15) / cos 15, 198 the integral of z - 4 from 2 to 24:
    // 10000 + 4400 / cos 15 = 14555.2151938 in all.
    let (sin, cos) = (
        fmath::sin(15.0_f64.to_radians()),
        fmath::cos(15.0_f64.to_radians()),
    );
    let (tan, half) = (sin / cos, 1.5 / cos);
    let lean = |z: f64| (z - 4.0) * tan;
    let side = |i: usize| if i == 0 { -1.0 } else { 1.0 };
    // Walls: the floor's pieces 0 to 3 (2 i + j: on side i of the rib along y and side j of the
    // one along x), the halves 4 + j of the rib along y and 6 + i of the one along x.
    let mut walls = Vec::new();
    for (i, j) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
        let (a, b) = (side(i), side(j));
        let (ex, ey) = (
            closing(p(a * 50.0, 0.0, 0.0), X),
            closing(p(0.0, b * 50.0, 0.0), Y),
        );
        let top = vec![
            (p(a * half, b * half, 4.0), Across::Wall(6 + i)),
            (p(a * 50.0, b * half, 4.0), ex),
            (p(a * 50.0, b * 50.0, 4.0), ey),
            (p(a * half, b * 50.0, 4.0), Across::Wall(4 + j)),
        ];
        let bottom = [(-50.0, -50.0), (50.0, -50.0), (50.0, 50.0), (-50.0, 50.0)]
            .map(|(x, y)| (p(x, y, 0.0), Across::Other));
        walls.push(Wall::between(top, bottom.to_vec()));
    }
    for along_x in [false, true] {
        for j in [0, 1] {
            // The face on side `i` of the half on side `j` of the other rib.
            let face = |i: usize| -> Face {
                let at = |far: bool, z: f64| {
                    let across = lean(z) + side(i) * half;
                    let along =
                        side(j) * if far { 50.0 } else { half } + if far { 0.0 } else { lean(z) };
                    if along_x {
                        p(along, across, z)
                    } else {
                        p(across, along, z)
                    }
                };
                let (piece, other) = if along_x {
                    (2 * j + i, 4 + i)
                } else {
                    (2 * i + j, 6 + i)
                };
                let (end, out) = if along_x {
                    (p(side(j) * 50.0, 0.0, 0.0), X)
                } else {
                    (p(0.0, side(j) * 50.0, 0.0), Y)
                };
                vec![
                    (at(false, 4.0), Across::Wall(piece)),
                    (at(true, 4.0), closing(end, out)),
                    (at(true, 24.0), closing(p(0.0, 0.0, 24.0), Z)),
                    (at(false, 24.0), Across::Wall(other)),
                ]
            };
            walls.push(Wall::between(face(0), face(1)));
        }
    }
    let (sheets, not_made) = joined(&walls);
    assert!(not_made.is_empty(), "{not_made:?}");
    is(total(&sheets), 10000.0 + 4400.0 / cos);
    assert!((total(&sheets) - 14_555.215_193_8).abs() < 1e-6);
    let (short, long) = ((1100.0 - 198.0 * tan) / cos, (1100.0 + 198.0 * tan) / cos);
    for (k, want) in [(4, long), (5, short), (6, long), (7, short)] {
        is(polygon_area(&sheets[k]).unwrap(), want);
    }
    let lines = lines_of(&walls, &sheets);
    assert_eq!(lines.len(), 3, "{lines:?}");
    let (b, t) = (-2.0 * tan, 20.0 * tan);
    let cross = on_line(&lines, p(b, b, 2.0), p(t, t, 24.0));
    assert_eq!(cross, (WallsMeet::Cross, vec![4, 5, 6, 7]));
    let tee = on_line(&lines, p(b, -50.0, 2.0), p(b, 50.0, 2.0));
    assert_eq!(tee, (WallsMeet::Tee, vec![0, 1, 2, 3, 4, 5]));
    let tee = on_line(&lines, p(-50.0, b, 2.0), p(50.0, b, 2.0));
    assert_eq!(tee, (WallsMeet::Tee, vec![0, 1, 2, 3, 6, 7]));
}

/// SolidCraft's `a_square_rib_with_one_face_split_is_joined_on_the_edges_its_sheets_end_on`.
#[test]
fn a_square_rib_with_one_face_split_is_joined_on_the_edges_its_sheets_end_on() {
    // A floor 100 x 100, z 0 to 4 where x < 0 and `bottom` to 4 where x > 0; a rib 3 thick on
    // x = 0 along y, up to z = 24; a second on y = 0 butting its face x = -1.5, as tall, which
    // splits that face. Each half's foot is its own piece's edge end for end, and part of the
    // longer foot of the whole face x = 1.5: it goes to the floor its own edge stands on.
    for bottom in [0.0, -2.0] {
        let rect = |c: [[f64; 3]; 4], across: [Across; 4]| -> Face {
            c.iter()
                .zip(across)
                .map(|([x, y, z], a)| (p(*x, *y, *z), a))
                .collect()
        };
        let (ex, ey) = (
            |x: f64| closing(p(x, 0.0, 0.0), X),
            |y: f64| closing(p(0.0, y, 0.0), Y),
        );
        let level = closing(p(0.0, 0.0, 24.0), Z);
        let under = |x0: f64, x1: f64, z: f64| {
            rect(
                [[x0, -50.0, z], [x1, -50.0, z], [x1, 50.0, z], [x0, 50.0, z]],
                [Across::Other; 4],
            )
        };
        // Walls 0 and 1: the floor's pieces left, y < 0 and y > 0. 2: right. 3 and 4: the first
        // rib's halves. 5: the second rib.
        let left = |s: f64, half: usize| {
            Wall::between(
                rect(
                    [
                        [-50.0, s * 1.5, 4.0],
                        [-1.5, s * 1.5, 4.0],
                        [-1.5, s * 50.0, 4.0],
                        [-50.0, s * 50.0, 4.0],
                    ],
                    [Across::Wall(5), Across::Wall(half), ey(s * 50.0), ex(-50.0)],
                ),
                under(-50.0, if bottom == 0.0 { 50.0 } else { 0.0 }, 0.0),
            )
        };
        let right = Wall::between(
            rect(
                [
                    [1.5, -50.0, 4.0],
                    [50.0, -50.0, 4.0],
                    [50.0, 50.0, 4.0],
                    [1.5, 50.0, 4.0],
                ],
                [ey(-50.0), ex(50.0), ey(50.0), Across::Wall(3)],
            ),
            under(if bottom == 0.0 { -50.0 } else { 0.0 }, 50.0, bottom),
        );
        let half = |s: f64, piece: usize| {
            Wall::between(
                rect(
                    [
                        [-1.5, s * 1.5, 4.0],
                        [-1.5, s * 50.0, 4.0],
                        [-1.5, s * 50.0, 24.0],
                        [-1.5, s * 1.5, 24.0],
                    ],
                    [Across::Wall(piece), ey(s * 50.0), level, Across::Wall(5)],
                ),
                rect(
                    [
                        [1.5, -50.0, 4.0],
                        [1.5, 50.0, 4.0],
                        [1.5, 50.0, 24.0],
                        [1.5, -50.0, 24.0],
                    ],
                    [Across::Wall(2), ey(50.0), level, ey(-50.0)],
                ),
            )
        };
        let second = |y: f64, piece: usize, half: usize| {
            rect(
                [
                    [-50.0, y, 4.0],
                    [-1.5, y, 4.0],
                    [-1.5, y, 24.0],
                    [-50.0, y, 24.0],
                ],
                [Across::Wall(piece), Across::Wall(half), level, ex(-50.0)],
            )
        };
        let walls = [
            left(-1.0, 3),
            left(1.0, 4),
            right,
            half(-1.0, 0),
            half(1.0, 1),
            Wall::between(second(-1.5, 0, 3), second(1.5, 1, 4)),
        ];
        let (sheets, not_made) = joined(&walls);
        assert!(not_made.is_empty(), "{bottom}: {not_made:?}");
        // The floor 10000, the first rib 100 x 22, the second 50 x 22.
        is(total(&sheets), 13300.0);
        let feet: Vec<&Point3> = sheets[3..5]
            .iter()
            .flatten()
            .filter(|c| c.z < 3.0)
            .collect();
        assert_eq!(feet.len(), 4, "{sheets:?}");
        assert!(
            feet.iter()
                .all(|c| c.x.abs() < 1e-12 && (c.z - 2.0).abs() < 1e-12),
            "{feet:?}"
        );
        // The feet lie on the line with the right-hand floor too when it is as thick, and not
        // when it is 6 thick (its halfway plane z = 1): that joint is not made.
        let there = meeting(&walls[3].mid, &walls[2].mid);
        let on = polygon_sides_on_line(&sheets[3], &there, coin()).unwrap();
        assert_eq!(on.is_empty(), bottom != 0.0, "{on:?}");
    }
}
