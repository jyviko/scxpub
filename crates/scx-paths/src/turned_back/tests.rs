// Written for solidcorex. Apache-2.0.
//! The proof that a leaning profile's walls keep clear (PF6369): which ends of an outline join,
//! a path that leaves its plane by its coordinates' rounding, and the work it is charged.
#![allow(clippy::unwrap_used)]

use scx_curve::PropertyError;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

use super::{Standing, clear};
use crate::space_path::{PathSeg, SpaceBezier};

const ZONE: f64 = 1e-6;

/// The bow of two cubics through (0, 0), (1, 5), (0, 10) in the plane `y = height`, tightest
/// (radius 25/3) half way, its second control point `off` that plane.
fn bow(height: f64, off: f64) -> Vec<PathSeg> {
    let at = |x: f64, k: f64, off: f64| Point3::new(x, height + off, 5.0 * k / 3.0);
    [
        [
            at(0.0, 0.0, 0.0),
            at(0.5, 1.0, off),
            at(1.0, 2.0, 0.0),
            at(1.0, 3.0, 0.0),
        ],
        [
            at(1.0, 3.0, 0.0),
            at(1.0, 4.0, 0.0),
            at(0.5, 5.0, 0.0),
            at(0.0, 6.0, 0.0),
        ],
    ]
    .into_iter()
    .map(|c| PathSeg::Bezier(SpaceBezier::cubic(c).unwrap()))
    .collect()
}

/// The runs of lines through `points`, their heights along the bow's plane's normal.
fn chain(points: &[[f64; 2]]) -> Vec<Segment> {
    points
        .windows(2)
        .map(|w| {
            let [a, b] = [w[0], w[1]].map(|[x, y]| Point2::new(x, y));
            Segment::line(a, b)
        })
        .collect()
}

fn standing(
    segs: &[PathSeg],
    outline: &[Segment],
    closed: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Standing, PropertyError> {
    // the profile lies on `z = 0`, its own y along the world's
    let origin = segs[0].start();
    let plane = Frame::new(origin, Vec3::Z, Vec3::X).unwrap();
    let normal = crate::bend::one_plane(segs).unwrap().as_vec();
    let t0 = segs[0].tangents().unwrap().0.normalized().unwrap().as_vec();
    clear(
        segs,
        (&[outline], closed, &plane),
        normal,
        (origin, t0),
        (0, 1.0),
        ZONE,
        budget,
        stop,
    )
}

fn free(segs: &[PathSeg], outline: &[Segment]) -> Standing {
    standing(segs, outline, false, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// An open chain whose first run rises at `x = -14` from the height `from`, and whose last
/// rises at `x = -12` to 0.9. The tracks of those two places cross in the bow, and no other
/// two of the chain's at one height do.
fn hook(from: f64) -> Vec<Segment> {
    chain(&[
        [-14.0, from],
        [-14.0, 1.5],
        [0.0, 2.0],
        [0.0, -1.0],
        [-6.0, -1.5],
        [-12.0, 0.0],
        [-12.0, 0.9],
    ])
}

/// An open chain's last run does not go on to its first: where both rise through the same
/// heights, points of one height are two points, and here their walls cross. With the first
/// starting over the last's end, the walls share no height and keep clear.
#[test]
fn an_open_chain_s_ends_do_not_join() {
    let path = bow(0.0, 0.0);
    assert_ne!(free(&path, &hook(0.2)), Standing::Clear);
    assert_eq!(free(&path, &hook(1.0)), Standing::Clear);
}

/// A path 1e10 off the origin may leave its plane by 7e-5 and still be read as in it. Two walls
/// whose heights are 2e-5 apart keep clear on the path in the plane; one control point 6.1e-5
/// off it moves them by more than that, and they are not proved clear. Walls 1e-2 apart are.
#[test]
fn heights_closer_than_the_path_leaves_its_plane_prove_nothing() {
    let (far, off) = (1e10, scx_num::fmath::powi(2.0, -14));
    assert_eq!(free(&bow(far, 0.0), &hook(0.9 + 2e-5)), Standing::Clear);
    assert_ne!(free(&bow(far, off), &hook(0.9 + 2e-5)), Standing::Clear);
    assert_eq!(free(&bow(far, off), &hook(0.91)), Standing::Clear);
}

/// A polygon of `n` sides round the path.
fn polygon(n: u32) -> Vec<Segment> {
    let points: Vec<[f64; 2]> = (0..=n)
        .map(|i| {
            let a = core::f64::consts::TAU * f64::from(i % n) / f64::from(n);
            [9.0 * scx_num::fmath::cos(a), 9.0 * scx_num::fmath::sin(a)]
        })
        .collect();
    chain(&points)
}

/// The proof's work is the operation's: a budget that runs out in it, or a stop, ends the
/// operation, at the unit it comes at, however many sides there are; and more pairs of sides
/// than the search takes are not begun.
#[test]
fn the_proof_is_charged_and_stopped() {
    let path = bow(0.0, 0.0);
    for (sides, limit) in [(10_000, 100), (300, 100), (300, 1_000), (300, 50_000)] {
        let outline = polygon(sides);
        let mut budget = Budget::new(limit);
        let e = standing(&path, &outline, true, &mut budget, &Stop::new()).unwrap_err();
        assert!(
            matches!(e, PropertyError::Exhausted(x) if x.limit == limit),
            "{sides} sides, {limit}: {e:?}"
        );
        // the last charge alone is over: a side each at the start, a few units a pair after
        assert!(
            budget.used() <= limit + u64::from(sides),
            "{sides}: {budget:?}"
        );
        let stop = Stop::new();
        stop.set();
        let e = standing(&path, &outline, true, &mut Budget::unlimited(), &stop).unwrap_err();
        assert_eq!(e, PropertyError::Stopped);
    }
    let mut budget = Budget::unlimited();
    let found = standing(&path, &polygon(10_000), true, &mut budget, &Stop::new());
    assert_eq!(found, Ok(Standing::Undecided));
    assert_eq!(budget.used(), 10_000);
}
