// Written for solidcorex. Apache-2.0.
// After SolidCraft at commit 54472e42f5 (`cad-geom` `loop_lines.rs`, its tests).
//! A loop's straight runs and corners, and lines that face each other, against plain values.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_planar::loop_lines::{LoopLines, facing, foot, parallel, same_way};
use scx_planar::{Region, Segment};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn polygon(corners: &[Point2]) -> Vec<Segment> {
    let next = corners.iter().cycle().skip(1);
    let pairs = corners.iter().zip(next);
    pairs.map(|(&a, &b)| Segment::line(a, b)).collect()
}

fn rectangle([x0, y0]: [f64; 2], [x1, y1]: [f64; 2]) -> Vec<Segment> {
    polygon(&[p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)])
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, Resolution::DEFAULT).unwrap()
}

fn aways(lines: &LoopLines) -> Vec<Vec2> {
    lines.runs.iter().map(|r| *r.away).collect()
}

/// A 100 x 60 rectangle's runs face out of it, and meet at its corners: the bottom edge's
/// normal, then the right edge's, at (100, 0). Given clockwise, they still face out.
#[test]
fn a_rectangles_runs_face_out_and_meet_at_its_corners() {
    let given = rectangle([0.0, 0.0], [100.0, 60.0]);
    let lines = region(given.clone(), vec![]).outer().straight_runs();
    let (x, y) = (Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0));
    assert_eq!(aways(&lines), [-y, x, y, -x]);
    assert_eq!(lines.corners.len(), 4);
    let mut at = lines.corners.iter().filter(|c| c.at == p(100.0, 0.0));
    assert_eq!(at.next().unwrap().away.map(|a| *a), [-y, x]);
    let turned = given.iter().rev().map(Segment::reversed).collect();
    let lines = region(turned, vec![]).outer().straight_runs();
    for run in lines.runs {
        let middle = run.ends[0].midpoint(run.ends[1]);
        assert!((middle - p(50.0, 30.0)).dot(*run.away) > 0.0);
    }
}

/// A hole's runs face into it, away from the material round it.
#[test]
fn a_holes_runs_face_into_it() {
    let hole = rectangle([20.0, 20.0], [40.0, 40.0]);
    let r = region(rectangle([0.0, 0.0], [100.0, 60.0]), vec![hole]);
    let lines = r.holes()[0].straight_runs();
    assert_eq!((lines.runs.len(), lines.corners.len()), (4, 4));
    for run in lines.runs {
        let middle = run.ends[0].midpoint(run.ends[1]);
        assert!((p(30.0, 30.0) - middle).dot(*run.away) > 0.0);
    }
}

/// The bottom edge split at x = 40, where the loop starts, and at x = 70 is one run from 0 to
/// 100 with no corner on it.
#[test]
fn lines_along_one_line_are_one_run_across_the_loops_start() {
    let given = polygon(&[
        p(40.0, 0.0),
        p(70.0, 0.0),
        p(100.0, 0.0),
        p(100.0, 60.0),
        p(0.0, 60.0),
        p(0.0, 0.0),
    ]);
    let lines = region(given, vec![]).outer().straight_runs();
    assert_eq!((lines.runs.len(), lines.corners.len()), (4, 4));
    let bottom = [p(0.0, 0.0), p(100.0, 0.0)];
    assert!(lines.runs.iter().any(|r| r.ends == bottom));
    assert!(lines.corners.iter().all(|c| c.at.x % 100.0 == 0.0));
}

/// A slot, two lines and two half circles: two runs and no corner.
#[test]
fn an_arc_parts_two_runs_with_no_corner() {
    let slot = vec![
        Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
        Segment::arc(p(20.0, 5.0), p(20.0, 0.0), p(20.0, 10.0), Sense::Forward),
        Segment::line(p(20.0, 10.0), p(0.0, 10.0)),
        Segment::arc(p(0.0, 5.0), p(0.0, 10.0), p(0.0, 0.0), Sense::Forward),
    ];
    let lines = region(slot, vec![]).outer().straight_runs();
    assert_eq!((lines.runs.len(), lines.corners.len()), (2, 0));
    let circle = vec![Segment::circle(p(0.0, 0.0), 3.0, Sense::Forward)];
    let lines = region(circle, vec![]).outer().straight_runs();
    assert_eq!(lines, LoopLines::default());
}

#[test]
fn a_foot_is_square_under_its_point() {
    let x_axis = [p(0.0, 0.0), p(10.0, 0.0)];
    let point = [p(0.0, 0.0); 2];
    assert_eq!(foot(p(3.0, 4.0), x_axis), Some(p(3.0, 0.0)));
    assert_eq!(foot(p(3.0, 4.0), point), None);
    assert!(parallel(x_axis, [p(5.0, 2.0), p(-1.0, 2.0)]));
    assert!(!parallel(x_axis, [p(0.0, 0.0), p(10.0, 1.0)]));
    assert!(!parallel(x_axis, point));
    assert!(same_way(UnitVec2::X, UnitVec2::X));
    assert!(!same_way(UnitVec2::X, -UnitVec2::X));
}

/// Lines 20 apart overlapping from x = 30 to 60 face each other at 45; with no overlap, at the
/// first's end nearer the second; slanted to each other, nowhere.
#[test]
fn parallel_lines_face_each_other_where_they_overlap() {
    let a = [p(0.0, 0.0), p(60.0, 0.0)];
    let at = |x, y| Some([p(x, 0.0), p(x, y)]);
    assert_eq!(facing(a, [p(90.0, 20.0), p(30.0, 20.0)]), at(45.0, 20.0));
    assert_eq!(facing(a, [p(80.0, 20.0), p(90.0, 20.0)]), at(60.0, 20.0));
    assert_eq!(facing(a, [p(-30.0, -5.0), p(-10.0, -5.0)]), at(0.0, -5.0));
    assert_eq!(facing(a, [p(0.0, 5.0), p(10.0, 6.0)]), None);
}
