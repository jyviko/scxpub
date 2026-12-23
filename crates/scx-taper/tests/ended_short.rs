// Written for solidcorex. Apache-2.0.
//! A tapered extrusion whose walls meet under the span's end says so (row `PF7500`, Brett's
//! D128): once for the end asked for where no cap reaches it, and once for each arm or opening
//! that ends while the rest goes on. Every height is half a width over the taper's tangent.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{Ended, Mm, Outcome, PlainCx, WarningKind};
use scx_brep::{Brep, Document, Entity};
use scx_make::Made;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Corner, Region, Segment};
use scx_taper::{Span, Taper, TaperFaces, extrude, extrude_footed};

fn doc() -> Document {
    Document::default()
}

fn poly(p: &[[f64; 2]]) -> Vec<Segment> {
    let at = |i: usize| Point2::new(p[i % p.len()][0], p[i % p.len()][1]);
    (0..p.len())
        .map(|i| Segment::line(at(i), at(i + 1)))
        .collect()
}

fn frame() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

fn taper(outer: &[[f64; 2]], holes: &[&[[f64; 2]]], span: [f64; 2], deg: f64) -> Made<TaperFaces> {
    let holes = holes.iter().map(|h| poly(h)).collect();
    let region = Region::new(poly(outer), holes, doc().resolution()).unwrap();
    extrude(
        &region,
        &frame(),
        Span::new(Length::from_mm(span[0]), Length::from_mm(span[1])),
        Taper::new(deg.to_radians(), Corner::Extend),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
}

/// What `made` says of its ends: the place, the height reached, the height asked, what ends.
/// Each warning names a live vertex at the height it says.
fn said(made: &impl Outcome) -> Vec<([f64; 3], f64, f64, Ended)> {
    let body: &Brep = made.body();
    made.warnings()
        .iter()
        .map(|w| {
            let WarningKind::EndedShort {
                at,
                reached,
                asked,
                lost,
                what,
            } = w.kind
            else {
                panic!("{w:?}")
            };
            assert_eq!(lost, None);
            let Entity::Vertex(v) = w.entity else {
                panic!("{w:?}")
            };
            let at = at.map(Mm::mm);
            assert!((body.vertex(v).unwrap().point().z - at[2]).abs() < 1e-9);
            (at, reached.unwrap().mm(), asked.mm(), what)
        })
        .collect()
}

fn one(got: &[([f64; 3], f64, f64, Ended)], at: [f64; 3], reached: f64, asked: f64, what: Ended) {
    let [(p, r, a, w)] = got else {
        panic!("one end: {got:?}")
    };
    for (x, y) in p.iter().zip(at) {
        assert!((x - y).abs() < 1e-9, "{p:?} != {at:?}");
    }
    assert!(
        (r - reached).abs() < 1e-9 && (a - asked).abs() < 1e-9,
        "{got:?}"
    );
    assert_eq!(*w, what);
}

const SQUARE: [[f64; 2]; 4] = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];

fn tan20() -> f64 {
    fmath::tan(20f64.to_radians())
}

#[test]
fn a_part_that_closes_says_how_far_it_got() {
    let h = 5.0 / tan20();
    let made = taper(&SQUARE, &[], [0.0, 50.0], 20.0);
    one(&said(&made), [5.0, 5.0, h], h, 50.0, Ended::Part);
    let strip = [[0.0, 0.0], [30.0, 0.0], [30.0, 10.0], [0.0, 10.0]];
    let made = taper(&strip, &[], [0.0, 50.0], 20.0);
    one(&said(&made), [15.0, 5.0, h], h, 50.0, Ended::Part);
    // down from 3: heights run from the span's start, places are where they are
    let made = taper(&SQUARE, &[], [3.0, -47.0], 20.0);
    one(&said(&made), [5.0, 5.0, 3.0 - h], h, 50.0, Ended::Part);
}

#[test]
fn a_part_that_reaches_its_end_says_nothing() {
    let h = 5.0 / tan20();
    // its point exactly at the end, and a flat top
    for end in [h, 10.0, h - 0.01] {
        assert_eq!(said(&taper(&SQUARE, &[], [0.0, end], 20.0)), []);
    }
    assert_eq!(said(&taper(&SQUARE, &[], [0.0, h + 0.01], 20.0)).len(), 1);
}

/// A 30 x 30 square with an arm 14 long and 6 wide, 20 high: the arm's sides meet at
/// 3 / tan 20, over the line from its end moved in by 3 to the square's side moved in by 3.
#[test]
fn an_arm_that_ends_while_the_rest_goes_on() {
    let pts = [
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 8.0],
        [44.0, 8.0],
        [44.0, 14.0],
        [30.0, 14.0],
        [30.0, 30.0],
        [0.0, 30.0],
    ];
    let made = taper(&pts, &[], [0.0, 20.0], 20.0);
    let h = 3.0 / tan20();
    assert_eq!(made.faces.ends.len(), 1);
    one(&said(&made), [34.0, 11.0, h], h, 20.0, Ended::Arm);
}

/// A 4 x 4 hole through a square drafted outward closes at 2 / tan 20 and is blind.
#[test]
fn a_hole_that_closes_is_an_opening() {
    let outer = [[0.0, 0.0], [30.0, 0.0], [30.0, 30.0], [0.0, 30.0]];
    let hole = [[13.0, 13.0], [17.0, 13.0], [17.0, 17.0], [13.0, 17.0]];
    let made = taper(&outer, &[&hole], [0.0, 20.0], -20.0);
    let h = 2.0 / tan20();
    one(&said(&made), [15.0, 15.0, h], h, 20.0, Ended::Opening);
}

/// Two 20 x 20 squares joined by a neck 4 wide. The neck closes at 2 / tan 20 and the end
/// splits in two caps: nothing ends at 10. Asked 50, both squares close at 10 / tan 20, and
/// the one end asked for is missed once.
#[test]
fn a_neck_that_splits_the_end_is_no_end() {
    let pts = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 8.0],
        [30.0, 8.0],
        [30.0, 0.0],
        [50.0, 0.0],
        [50.0, 20.0],
        [30.0, 20.0],
        [30.0, 12.0],
        [20.0, 12.0],
        [20.0, 20.0],
        [0.0, 20.0],
    ];
    let made = taper(&pts, &[], [0.0, 10.0], 20.0);
    assert_eq!(made.faces.ends.len(), 2);
    assert_eq!(said(&made), []);
    let made = taper(&pts, &[], [0.0, 50.0], 20.0);
    let got = said(&made);
    let h = 10.0 / tan20();
    assert!(
        matches!(got[..], [(_, r, _, Ended::Part)] if (r - h).abs() < 1e-9),
        "{got:?}"
    );
}

/// A corner cut 1 x 1 off a square: its wall ends at a point where its neighbours meet, and
/// the cap still stands at the end asked for.
#[test]
fn a_wall_that_runs_out_is_no_end() {
    let pts = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 19.0],
        [19.0, 20.0],
        [0.0, 20.0],
    ];
    let made = taper(&pts, &[], [0.0, 20.0], 20.0);
    assert_eq!(made.faces.ends.len(), 1);
    assert_eq!(said(&made), []);
}

/// A foot 10 high under the 10 x 10 square asked 50: the slope runs 40 at the tangent
/// 50 tan 20 / 40, so its point is 200 / (50 tan 20) over the knee.
#[test]
fn a_footed_taper_counts_from_its_start() {
    let region = Region::new(poly(&SQUARE), vec![], doc().resolution()).unwrap();
    let made = extrude_footed(
        &region,
        &frame(),
        Span::new(Length::ZERO, Length::from_mm(50.0)),
        Taper::new(20f64.to_radians(), Corner::Extend),
        Length::from_mm(10.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let h = 10.0 + 200.0 / (50.0 * tan20());
    one(&said(&made), [5.0, 5.0, h], h, 50.0, Ended::Part);
}
