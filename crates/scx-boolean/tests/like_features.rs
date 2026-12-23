// Written for solidcorex. Apache-2.0.
//! Round holes and bosses grouped by size ([`scx_bodyq::like_features`]) on bodies a Boolean
//! made: the pin's plate (`solidcore-ops/src/like_features.rs`, #28583) and the holes a user
//! drills. Every expected size is the tool's own radius and the depth it cuts.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_bodyq::{RoundFeature, like_features};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// The cylinder of radius `r` and height `h` from `o` along `axis`.
fn rod(o: [f64; 3], axis: [f64; 3], r: f64, h: f64) -> Brep {
    let frame = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(axis[0], axis[1], axis[2]),
        Vec3::new(1.0, 0.31, 0.0),
    )
    .unwrap();
    cylinder(
        &frame,
        Length::from_mm(r),
        Length::from_mm(h),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The plate [x0, x0 + 60] x [0, 20] x [0, 8].
fn plate(x0: f64) -> Brep {
    let frame = Frame::new(
        Point3::new(x0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    block(
        &frame,
        [60.0, 20.0, 8.0].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn with(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    boolean(a, b, op, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn like(body: &Brep) -> Vec<Vec<RoundFeature>> {
    like_features(body, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// The groups are `want`, as (how many, radius, length, hole) by radius then length.
fn assert_sizes(body: &Brep, want: &[(usize, f64, f64, bool)]) {
    let groups = like(body);
    let mut got: Vec<_> = groups
        .iter()
        .map(|g| (g.len(), g[0].radius, g[0].length, g[0].inward))
        .collect();
    got.sort_by(|a, b| a.1.total_cmp(&b.1).then(a.2.total_cmp(&b.2)));
    assert_eq!(got.len(), want.len(), "{got:?}");
    for (g, w) in got.iter().zip(want) {
        assert!(
            g.0 == w.0 && g.3 == w.3 && (g.1 - w.1).abs() < 1e-9 && (g.2 - w.2).abs() < 1e-9,
            "{got:?} against {want:?}"
        );
    }
}

/// The pin's `a_plate_s_four_like_holes_are_one_group`: four through holes of radius 2 and one
/// of radius 3 in a plate 8 thick, and a boss of radius 2 standing 5 on its top. Also at
/// x = 2000.
#[test]
fn a_plates_four_like_holes_are_one_group() {
    for x0 in [0.0, 2000.0] {
        let mut body = plate(x0);
        for (x, r) in [
            (6.0, 2.0),
            (16.0, 2.0),
            (26.0, 3.0),
            (36.0, 2.0),
            (46.0, 2.0),
        ] {
            let tool = rod([x0 + x, 10.0, -1.0], UP, r, 10.0);
            body = with(&body, &tool, BooleanOp::Subtract);
        }
        body = with(
            &body,
            &rod([x0 + 54.0, 10.0, 8.0], UP, 2.0, 5.0),
            BooleanOp::Union,
        );
        assert_sizes(
            &body,
            &[
                (1, 2.0, 5.0, false),
                (4, 2.0, 8.0, true),
                (1, 3.0, 8.0, true),
            ],
        );
        // Each face is a cylinder, in one feature only.
        let mut faces: Vec<_> = like(&body)
            .into_iter()
            .flatten()
            .flat_map(|f| f.faces)
            .collect();
        let n = faces.len();
        faces.sort_unstable();
        faces.dedup();
        assert_eq!(faces.len(), n);
        assert!(faces.iter().all(|f| matches!(
            body.face(*f).unwrap().surface(),
            scx_surface::Surface::Cylinder(_)
        )));
    }
}

/// Length counts, through or blind does not: two holes 3 deep are alike and one 3.001 deep is
/// not; a hole 5 deep down from the top is like the hole 5 long left under a counterbore 3 deep,
/// whose own wall is its own size.
#[test]
fn holes_are_grouped_by_diameter_and_length() {
    let mut body = plate(0.0);
    // (x, radius, depth from the top)
    for (x, r, depth) in [
        (6.0, 2.0, 3.0),
        (16.0, 2.0, 3.0),
        (26.0, 2.0, 3.001),
        (36.0, 2.0, 5.0),
        (48.0, 4.0, 3.0),
    ] {
        let tool = rod([x, 10.0, 8.0 - depth], UP, r, depth + 1.0);
        body = with(&body, &tool, BooleanOp::Subtract);
    }
    // The pilot under the counterbore at x = 48.
    body = with(
        &body,
        &rod([48.0, 10.0, -1.0], UP, 2.0, 7.0),
        BooleanOp::Subtract,
    );
    assert_sizes(
        &body,
        &[
            (2, 2.0, 3.0, true),
            (1, 2.0, 3.001, true),
            (2, 2.0, 5.0, true),
            (1, 4.0, 3.0, true),
        ],
    );
}

/// Like holes need not be parallel: 4 deep into the top and 4 deep into the side y = 0.
#[test]
fn like_holes_need_not_be_parallel() {
    let mut body = plate(0.0);
    for tool in [
        rod([10.0, 10.0, 4.0], UP, 1.5, 5.0),
        rod([40.0, -1.0, 4.0], [0.0, 1.0, 0.0], 1.5, 5.0),
    ] {
        body = with(&body, &tool, BooleanOp::Subtract);
    }
    assert_sizes(&body, &[(2, 1.5, 4.0, true)]);
}

/// The pin's slanted rim of `walls_not_closed_between_two_square_circles_are_left_out`: a hole
/// leaning 1e-3 off the plate's normal has rims that differ by 2 x 2 x 1e-3 in height, 400
/// times the resolution. And a hole another hole breaks into is not whole.
#[test]
fn slanted_and_broken_holes_are_left_out() {
    let square = with(
        &plate(0.0),
        &rod([10.0, 10.0, -1.0], UP, 2.0, 10.0),
        BooleanOp::Subtract,
    );
    let slanted = with(
        &square,
        &rod([30.0, 10.0, -1.0], [0.0, 1e-3, 1.0], 2.0, 10.0),
        BooleanOp::Subtract,
    );
    assert_sizes(&slanted, &[(1, 2.0, 8.0, true)]);
    // A cross hole of radius 1 from the side y = 0 into the first hole's wall.
    let broken = with(
        &square,
        &rod([10.0, -1.0, 4.0], [0.0, 1.0, 0.0], 1.0, 11.0),
        BooleanOp::Subtract,
    );
    assert!(like(&broken).is_empty());
}
