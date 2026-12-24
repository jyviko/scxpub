// Written for solidcorex. Apache-2.0.
//! Equal rounds meeting in a corner build anywhere (row PF7476, the pin's #35336): a block's
//! four uprights rounded `r`, then its eight top edges `r`, and a pocket's four uprights then
//! its eight floor edges, at the origin and far from it. The second round meets each upright
//! round in a sphere about the corner, where its rail on the top (or floor) closes to a point.
//! The volumes are closed form: the edges quarter cylinders, the corners eighths of a ball.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const ORIGINS: [[f64; 3]; 3] = [
    [0.0, 0.0, 0.0],
    [30_000.0, -60_000.0, 15_000.0],
    [100_000.0, -200_000.0, 50_000.0],
];

fn block(o: Point3, size: [f64; 3]) -> Brep {
    let frame = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
    made::block(&frame, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3, near: f64) -> EdgeId {
    body.edges()
        .find(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve, interval }
                if (curve.point(interval.mid()) - q).length() < near)
        })
        .unwrap_or_else(|| panic!("no edge at {q:?}"))
        .id()
}

fn rounded(body: &Brep, at: &[Point3], r: f64, near: f64) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let asks = [BlendAsk {
        edges: at.iter().map(|q| edge_at(body, *q, near)).collect(),
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }];
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, &asks, &BlendOptions::default(), &mut cx).map(|b| b.done.body)
}

/// The four uprights of the `size` box at `o` rounded `upright`, then its eight edges at the
/// height `z` rounded `r`.
fn corner_rounds(
    body: &Brep,
    o: Point3,
    size: [f64; 3],
    z: f64,
    [upright, r]: [f64; 2],
) -> Result<Brep, InsertError> {
    let [a, b, c] = size;
    let up = [[0.0, 0.0], [a, 0.0], [0.0, b], [a, b]].map(|[x, y]| o + Vec3::new(x, y, 0.5 * c));
    let body = rounded(body, &up, upright, 1e-3 * r)?;
    let k = upright * (1.0 - FRAC_1_SQRT_2);
    let ring = [
        [0.5 * a, 0.0],
        [0.5 * a, b],
        [0.0, 0.5 * b],
        [a, 0.5 * b],
        [k, k],
        [a - k, k],
        [k, b - k],
        [a - k, b - k],
    ]
    .map(|[x, y]| o + Vec3::new(x, y, z));
    rounded(&body, &ring, r, 1e-3 * r)
}

/// The volume of an `a` x `b` x `c` box with its uprights and top edges rounded `r`.
fn crown([a, b, c]: [f64; 3], r: f64) -> f64 {
    (a * b - (4.0 - PI) * r * r) * (c - r)
        + (a - 2.0 * r) * (b - 2.0 * r) * r
        + (a + b - 4.0 * r) * 0.5 * PI * r * r
        + 2.0 * PI / 3.0 * r * r * r
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// `made` is sound, with `want`'s volume to 1e-6 of it (the pin's bound).
fn sound(what: &str, made: Result<Brep, InsertError>, want: f64) -> Brep {
    let made = made.unwrap_or_else(|e| panic!("{what}: {e}"));
    let doc = Document::default();
    let report = scx_check::check(&made, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
    let acc = RelAccuracy::new(1e-9).unwrap();
    let (mut s, mut u, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    let got = volume(&made, acc, &mut s, &mut u, &stop).unwrap().value;
    assert!(
        (got - want).abs() < 1e-6 * want,
        "{what}: volume {got}, expected {want}"
    );
    made
}

/// The block's crown at every origin, with the faces, edges and vertices it has at the first.
fn crowns(size: [f64; 3], r: f64) {
    let mut near = None;
    for at in ORIGINS {
        let o = Point3::new(at[0], at[1], at[2]);
        let made = corner_rounds(&block(o, size), o, size, size[2], [r, r]);
        let made = sound(
            &format!("crown {size:?} r {r} at {at:?}"),
            made,
            crown(size, r),
        );
        let n = counts(&made);
        assert_eq!(*near.get_or_insert(n), n, "crown {size:?} r {r} at {at:?}");
    }
}

/// An 80 x 60 x 30 block with a 50 x 30 pocket 18 deep in its top, all times `s`: the pocket's
/// uprights and floor rounded `r`, at every origin.
fn pockets(s: f64, r: f64) {
    let size = [80.0 * s, 60.0 * s, 30.0 * s];
    let hole = [50.0 * s, 30.0 * s, 18.0 * s];
    for at in ORIGINS {
        let o = Point3::new(at[0], at[1], at[2]);
        let foot = o + Vec3::new(
            0.5 * (size[0] - hole[0]),
            0.5 * (size[1] - hole[1]),
            size[2] - hole[2],
        );
        let doc = Document::default();
        let pocketed = boolean(
            &block(o, size),
            &block(foot, [hole[0], hole[1], hole[2] + s]),
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let made = corner_rounds(&pocketed, foot, hole, 0.0, [r, r]);
        let want = size.iter().product::<f64>() - crown(hole, r);
        sound(&format!("pocket s {s} r {r} at {at:?}"), made, want);
    }
}

#[test]
fn a_block_rounded_5_builds_far_from_the_origin() {
    crowns([60.0, 40.0, 25.0], 5.0);
}

#[test]
fn a_block_rounded_8_builds_far_from_the_origin() {
    crowns([60.0, 40.0, 25.0], 8.0);
}

#[test]
fn a_cube_rounded_a_third_builds_far_from_the_origin() {
    crowns([30.0, 30.0, 30.0], 10.0);
}

#[test]
fn a_small_block_builds_far_from_the_origin() {
    crowns([0.6, 0.4, 0.25], 0.05);
}

#[test]
fn a_pocket_rounded_6_builds_far_from_the_origin() {
    pockets(1.0, 6.0);
}

#[test]
fn a_pocket_rounded_4_builds_far_from_the_origin() {
    pockets(1.0, 4.0);
}

#[test]
fn a_small_pocket_builds_far_from_the_origin() {
    pockets(0.01, 0.06);
}

/// Uprights a unit or two in the last place of the coordinates off the ball's radius, either
/// side of it (a cylinder found again from coordinates of that size): the rail on the top
/// closes to the axis within the rounding and is the point it is at the origin (the pin's
/// `an_equal_round_whose_rail_closes_within_the_rounding_far_from_the_origin_builds`).
#[test]
fn a_rail_that_closes_within_the_rounding_is_a_point() {
    let (size, r) = ([60.0, 40.0, 25.0], 5.0);
    let ulps = 2.910_383_045_673_370_4e-11; // 2^-35
    for at in &ORIGINS[1..] {
        let o = Point3::new(at[0], at[1], at[2]);
        for upright in [r - ulps, r - 0.5 * ulps, r + 0.5 * ulps, r + ulps] {
            let made = corner_rounds(&block(o, size), o, size, size[2], [upright, r]);
            sound(
                &format!("uprights {upright:.17} at {at:?}"),
                made,
                crown(size, r),
            );
        }
    }
}

/// Uprights 1e-6 narrower than the ball, more than the rounding: refused far from the origin
/// as at it, by the same name.
#[test]
fn uprights_narrower_than_the_ball_are_refused_as_at_the_origin() {
    let (size, r) = ([60.0, 40.0, 25.0], 5.0);
    let answers = ORIGINS.map(|at| {
        let o = Point3::new(at[0], at[1], at[2]);
        let made = corner_rounds(&block(o, size), o, size, size[2], [r - 1e-6, r]);
        made.map(|b| counts(&b)).map_err(|e| format!("{e:?}"))
    });
    assert!(
        answers[0]
            .as_ref()
            .is_err_and(|e| e.contains("StandsStill")),
        "{answers:?}"
    );
    assert_eq!(answers[0], answers[1]);
    assert_eq!(answers[0], answers[2]);
}
