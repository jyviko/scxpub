// Written for solidcorex. Apache-2.0.
//! A node a caller states, against saddles on their tangent plane (row PF7109): the patch
//! `z = (x - 3)(y - y0)` over the ground `z = 0` touches it, crossing, at `(3, y0)` alone.

use std::sync::Arc;

use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use crate::error::SsiError;
use crate::general::{RimCrossing, Traced, intersect_crossing_under};

use super::super::touch_end::{Strip, TouchEnd, by_stated, stated_node, touch_end};

const RES: f64 = 1e-6;

fn ground() -> (Surface, Extent2d) {
    let e = Extent2d::from_bounds(-5.0, -5.0, 5.0, 5.0).unwrap_or_else(|| panic!("extent"));
    (Surface::Plane(Plane::new(Frame::WORLD)), e)
}

/// The saddle about `(3, y0)` over `x` and `y`, `up` over the ground, bilinear, so exact.
fn saddle(y0: f64, up: f64, x: [f64; 2], y: [f64; 2]) -> Surface {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap_or_else(|e| panic!("{e:?}"));
    let points = x
        .into_iter()
        .flat_map(|x| y.map(|y| [x, y, (x - 3.0) * (y - y0) + up]))
        .collect();
    let net = Net::new(2, 2, points).unwrap_or_else(|e| panic!("{e:?}"));
    let net = NurbsSurface::new(k(), k(), net, None).unwrap_or_else(|e| panic!("{e:?}"));
    Surface::Nurbs(Arc::new(net))
}

/// The node stated at `at` for the ground and the saddle about `(3, y0)`, `up` over it.
fn stated(y0: f64, up: f64, at: Point3) -> Option<TouchEnd> {
    let (a, ae) = ground();
    let b = saddle(y0, up, [2.0, 4.0], [1.0, 3.0]);
    let be = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap_or_else(|| panic!("extent"));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    stated_node([&a, &b], [&ae, &be], at, RES, &mut budget, &stop)
        .unwrap_or_else(|e| panic!("{e:?}"))
}

/// The surfaces touch 5e-6 from the point stated, five times the resolution, and between the two
/// they part by 1.25e-11: the end is the point, and reaches the touch.
#[test]
fn a_touch_beside_the_stated_point_ends_at_the_point() {
    let at = Point3::new(3.0, 2.0, 0.0);
    let t = stated(2.0 - 5e-6, 0.0, at).unwrap_or_else(|| panic!("no node"));
    assert_eq!(t.point, at);
    // the points' rounding, 1024 eps of 3, is a gap that a curve passes 1.2e-6 by
    assert!((5e-6 - 1e-12..6.3e-6).contains(&t.by), "{t:?}");
    // within the resolution of the point, the touch itself is the end
    let t = stated(2.0 - 5e-7, 0.0, at).unwrap_or_else(|| panic!("no node"));
    assert!((t.point.y - (2.0 - 5e-7)).abs() < 1e-9, "{t:?}");
}

/// Two tenths of the resolution over the ground, the saddle meets it along `x y = -2e-7` about the
/// point, a hyperbola `sqrt(2 g)` from it: that is the end's accuracy, and its reach stays the resolution.
#[test]
fn an_end_reaches_the_curve_that_passes_it_by() {
    let t = stated(2.0, 2e-7, Point3::new(3.0, 2.0, 0.0)).unwrap_or_else(|| panic!("no node"));
    let by = 4e-7_f64.sqrt();
    assert!(
        (by..1.01 * by).contains(&t.by) && t.err <= RES,
        "{by} {t:?}"
    );
}

/// Three resolutions over the ground there is no touch, and nothing is stated: the curve would pass
/// 2.4e-3 by.
#[test]
fn nets_three_resolutions_apart_have_no_end() {
    assert_eq!(stated(2.0, 3e-6, Point3::new(3.0, 2.0, 0.0)), None);
}

/// 1.6e-3 from the touch the surfaces may part by 1.28e-6, past the resolution, though a touch may
/// reach that far (1.7e-3 here): another point. So is one 2e-6 off both.
#[test]
fn a_stated_point_that_is_not_the_touch_is_none() {
    assert_eq!(stated(2.0 - 1.6e-3, 0.0, Point3::new(3.0, 2.0, 0.0)), None);
    assert_eq!(stated(2.0 - 5e-6, 0.0, Point3::new(3.0, 2.0, 2e-6)), None);
}

/// A patch 200 long in `u` and 0.1 in `v` touches the ground 1e-7 past its extent's side in `v`, a
/// tenth of the resolution. Stated, the touch is read on the side; three resolutions past it there
/// is none. A touch not stated is read with the slack of the longer parameter, 5e-10 along `v`:
/// there is none at 1e-7, so an undecided square beside the side does not make a node of its own
/// size.
#[test]
fn a_touch_just_past_a_short_parameter_s_side_is_read_on_it_where_it_is_stated() {
    let (a, ae) = ground();
    let be = Extent2d::from_bounds(0.0, 0.5, 1.0, 1.0).unwrap_or_else(|| panic!("extent"));
    let at = Point3::new(3.0, 2.0, 0.0);
    let net = |past: f64| saddle(2.0 - past, 0.0, [-97.0, 103.0], [1.95, 2.05]);
    let found = |past: f64| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        stated_node([&a, &net(past)], [&ae, &be], at, RES, &mut budget, &stop)
            .unwrap_or_else(|e| panic!("{e:?}"))
    };
    let Some(t) = found(1e-7) else {
        panic!("no node")
    };
    let [_, uv] = t.uv;
    assert!(uv.y.to_bits() == 0.5_f64.to_bits(), "{t:?}");
    assert_eq!(found(3e-6), None);
    for size in [0.0, 1e-4] {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let b = net(1e-7);
        let t = touch_end([&a, &b], [&ae, &be], at, size, RES, &mut budget, &stop)
            .unwrap_or_else(|e| panic!("{e:?}"));
        assert_eq!(t, None, "{size}");
    }
}

/// A square inside a stated node's disc is the node's, however far past the node's own reach; one
/// that lies partly outside it is not, nor is any where no node is stated.
#[test]
fn a_square_in_a_stated_node_s_disc_is_the_node_s() {
    let t = stated(2.0, 2e-7, Point3::new(3.0, 2.0, 0.0)).unwrap_or_else(|| panic!("no node"));
    assert!(t.held > 100.0 * t.err, "{t:?}");
    let at = t.point + Vec3::X * (0.9 * t.held);
    assert!(by_stated(&[t], at, 0.05 * t.held));
    assert!(!by_stated(&[t], at, 0.2 * t.held));
    assert!(!by_stated(
        &[TouchEnd { held: 0.0, ..t }],
        at,
        0.05 * t.held
    ));
}

/// The ground with the touch `(3, 2)` for its origin and its `x` turned `turn` degrees, over `x`
/// from `lo` and `y` from 0.
fn turned_ground(turn: f64, lo: f64) -> (Surface, Extent2d) {
    let (s, c) = scx_num::fmath::sin_cos(turn.to_radians());
    let f = Frame::new(Point3::new(3.0, 2.0, 0.0), Vec3::Z, Vec3::new(c, s, 0.0))
        .unwrap_or_else(|| panic!("frame"));
    let e = Extent2d::from_bounds(lo, 0.0, 5.0, 5.0).unwrap_or_else(|| panic!("extent"));
    (Surface::Plane(Plane::new(f)), e)
}

/// Where the saddle `up` over that ground meets it, the touch stated as a node.
fn met(turn: f64, lo: f64, up: f64, proofs: Proofs) -> Result<Traced, SsiError> {
    met_by(&saddle(2.0, up, [2.0, 4.0], [1.0, 3.0]), turn, lo, proofs)
}

/// [`met`], the pair and its node moved `along`.
fn met_at(along: Vec3, turn: f64, lo: f64, up: f64, proofs: Proofs) -> Result<Traced, SsiError> {
    let b = saddle(2.0, up, [2.0, 4.0], [1.0, 3.0]);
    met_moved(&b, along, turn, lo, proofs)
}

/// Where `b`, over its whole patch, meets that ground, the touch stated as a node.
fn met_by(b: &Surface, turn: f64, lo: f64, proofs: Proofs) -> Result<Traced, SsiError> {
    met_moved(b, Vec3::ZERO, turn, lo, proofs)
}

/// [`met_by`], `b`, the ground and the node moved `along`.
fn met_moved(
    b: &Surface,
    along: Vec3,
    turn: f64,
    lo: f64,
    proofs: Proofs,
) -> Result<Traced, SsiError> {
    let (a, ae) = turned_ground(turn, lo);
    let moved = |s: &Surface| {
        let (s, _) = s
            .transformed(&Affine::translation(along))
            .unwrap_or_else(|e| panic!("{e:?}"));
        s
    };
    let (a, b) = (moved(&a), moved(b));
    let be = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap_or_else(|| panic!("extent"));
    let res = Resolution::new(Length::from_mm(2.0 * RES)).unwrap_or_else(|| panic!("resolution"));
    intersect_crossing_under(
        &a,
        &ae,
        &b,
        &be,
        [Accuracy::ZERO; 2],
        [Length::ZERO; 2],
        &[RimCrossing::Node {
            at: Point3::new(3.0, 2.0, 0.0) + along,
        }],
        res,
        res.approx(),
        false,
        proofs,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|d| d.settle_with(|_| ()).0)
    .map_err(|r| r.error)
}

/// Whether `p` is the end at the touch of a saddle `up` over the ground: between the feet of the two
/// surfaces, so half of `up` over the ground.
fn by_touch(p: Point3, up: f64) -> bool {
    (p - Point3::new(3.0, 2.0, 0.5 * up)).length() < 1e-9
}

/// The directions, from the touch, of the far ends of the branches that end at it, each branch
/// within the resolution of both surfaces by its own record, not the node's accuracy.
fn arms(t: &Traced, up: f64) -> Vec<Vec3> {
    let touch = Point3::new(3.0, 2.0, 0.0);
    let mut out = Vec::new();
    for b in &t.branches {
        let (Some(p), Some(q)) = (b.curve.points().first(), b.curve.points().last()) else {
            panic!("no points");
        };
        let [p, q] = [p, q].map(|&[x, y, z]| Point3::new(x, y, z));
        let far = if by_touch(p, up) { q } else { p };
        assert!(by_touch(p, up) != by_touch(q, up), "{p:?} {q:?}");
        let (to, _) = b.certificate.judged(Length::from_mm(2.0 * RES));
        assert!(to.mm() <= 2.0 * RES, "{to:?}");
        out.push(far - touch);
    }
    out
}

/// The ground from 30 to 120 degrees about the touch holds one arm of the saddle, the one along
/// `y`. Two tenths of the resolution over it the curve `x y = -2e-7` leaves the ground across its
/// 120 degree side, 6.8e-4 from the touch; under it, across the other side. Both ways the branch
/// ends at the touch.
#[test]
fn a_curve_that_passes_a_stated_end_by_ends_at_it() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for up in [2e-7, -2e-7] {
            let t = met(30.0, 0.0, up, proofs).unwrap_or_else(|e| panic!("{up} {proofs:?}: {e}"));
            let arms = arms(&t, up);
            let [d] = arms.as_slice() else {
                panic!("{up} {proofs:?}: {arms:?}");
            };
            assert!(d.y > 0.99 && d.x.abs() < 1e-5, "{up} {proofs:?}: {d:?}");
        }
    }
}

/// The half of the ground from 30 to 210 degrees holds two arms, along `y` and against `x`. Under
/// it the curves along them are two, each across the side by the touch: each ends there by its own
/// arm. Over it they are one curve, which passes the touch inside the ground and crosses no side.
#[test]
fn two_curves_by_a_stated_end_end_there_by_an_arm_each() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let t = met(30.0, -5.0, -2e-7, proofs).unwrap_or_else(|e| panic!("{proofs:?}: {e}"));
        let mut arms = arms(&t, -2e-7);
        arms.sort_by(|p, q| p.y.total_cmp(&q.y));
        let [p, q] = arms.as_slice() else {
            panic!("{proofs:?}: {arms:?}");
        };
        assert!(p.x < -0.99 && p.y.abs() < 1e-5, "{proofs:?}: {p:?}");
        assert!(q.y > 0.99 && q.x.abs() < 1e-5, "{proofs:?}: {q:?}");
    }
}

/// Wherever the pair stands: 2000 and 16384 along `x` the surfaces are read in a frame of their own
/// near the origin, and the node stated in the world is read there with them. (It was read against
/// the moved surfaces at its place in the world, 2000 off them, and so never taken.) The same curve
/// ends at the node, and a refusal names it where it is.
#[test]
fn a_node_is_stated_wherever_the_pair_stands() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let near = met(30.0, 0.0, 2e-7, proofs).unwrap_or_else(|e| panic!("{proofs:?}: {e}"));
        for x in [2000.0, 16384.0] {
            let along = Vec3::X * x;
            let far = met_at(along, 30.0, 0.0, 2e-7, proofs)
                .unwrap_or_else(|e| panic!("{x} {proofs:?}: {e}"));
            let ([b], [f]) = (near.branches.as_slice(), far.branches.as_slice()) else {
                panic!("{x} {proofs:?}: {far:?}");
            };
            let (ps, qs) = (b.curve.points(), f.curve.points());
            assert_eq!(ps.len(), qs.len(), "{x} {proofs:?}");
            for (&[px, py, pz], &[qx, qy, qz]) in ps.iter().zip(qs) {
                let off = Point3::new(qx, qy, qz) - (Point3::new(px, py, pz) + along);
                assert!(off.length() < 1e-9, "{x} {proofs:?}: {off:?}");
            }
            let refused = met_at(along, 30.0, -7.5e-4, -2e-7, proofs);
            let Err(SsiError::NodeArms { at }) = refused else {
                panic!("{x} {proofs:?}: {refused:?}");
            };
            assert!(by_touch(at - along, -2e-7), "{x} {proofs:?}: {at:?}");
        }
    }
}

/// A curve whose crossing the touch's proof does not cover is not tied to it: from 10 to 100
/// degrees the curve crosses the ground's side 1.08e-3 from the touch, and the proof reaches
/// 7.9e-4. Nor is one where the touch stands 1e-4 inside the ground, so that all four arms leave
/// it into the ground and one crossing is by it: that is refused by name.
#[test]
fn a_curve_across_a_side_by_a_stated_end_is_not_tied_where_it_may_be_another() {
    let far = met(10.0, 0.0, 2e-7, Proofs::Prove);
    if let Ok(t) = &far {
        let touch = Point3::new(3.0, 2.0, 0.0);
        for b in &t.branches {
            for p in [b.curve.points().first(), b.curve.points().last()] {
                let Some(&[x, y, z]) = p else {
                    panic!("no points");
                };
                assert!((Point3::new(x, y, z) - touch).length() > 1e-3, "{t:?}");
            }
        }
    }
    let inside = met(30.0, -1e-4, 2e-7, Proofs::Prove);
    assert!(
        matches!(inside, Err(SsiError::NodeArms { .. })),
        "{inside:?}"
    );
}

/// Under the half of the ground cut off 7.5e-4 from the touch, a second curve crosses the side the
/// touch is on 6.8e-4 from it and leaves over the cut 7.6e-4 from it, all inside the disc the
/// proof reaches (7.9e-4). Three crossings there are by the touch and two arms: which of the
/// second's ends is the touch is not decided, and the pair is refused by name.
#[test]
fn a_second_curve_s_crossing_inside_the_disc_is_not_tied() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let two = met(30.0, -7.5e-4, -2e-7, proofs);
        assert!(
            matches!(two, Err(SsiError::NodeArms { .. })),
            "{proofs:?}: {two:?}"
        );
    }
}

/// How far a second curve runs beside the first in [`two_curves`].
const BESIDE: f64 = 4e-2;

/// `z = x y (1 - x / BESIDE) + up`, `x` and `y` from the touch: at the touch the saddle, and level
/// with the ground, but for `up`, along `x = BESIDE` too.
fn two_curves(up: f64) -> Surface {
    let (lo, hi) = (-0.1, 0.2);
    let ku =
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap_or_else(|e| panic!("{e:?}"));
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap_or_else(|e| panic!("{e:?}"));
    // the height over `y`, a quadratic of `x`, by its blossom
    let blossom = |p: f64, q: f64| 0.5 * (p + q) - p * q / BESIDE;
    let points = [[lo, lo], [lo, hi], [hi, hi]]
        .into_iter()
        .flat_map(|[p, q]| {
            let (x, h) = (3.0 + 0.5 * (p + q), blossom(p, q));
            [-1.0, 1.0].map(|y| [x, 2.0 + y, y * h + up])
        })
        .collect();
    let net = Net::new(3, 2, points).unwrap_or_else(|e| panic!("{e:?}"));
    let net = NurbsSurface::new(ku, kv, net, None).unwrap_or_else(|e| panic!("{e:?}"));
    Surface::Nurbs(Arc::new(net))
}

/// Two curves run up the ground side by side, 0.04 apart. The one through the touch ends there and
/// is itself at its other end; the other, whose crossing of the ground's side is 0.046 from the
/// touch, keeps that end.
#[test]
fn of_two_curves_side_by_side_the_one_by_the_stated_end_ends_there() {
    let touch = Point3::new(3.0, 2.0, 0.0);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let t = met_by(&two_curves(2e-7), 30.0, 0.0, proofs)
            .unwrap_or_else(|e| panic!("{proofs:?}: {e}"));
        let mut ends: Vec<[Vec3; 2]> = (t.branches.iter())
            .map(|b| {
                let ps = b.curve.points();
                let (Some(&[x, y, z]), Some(&[p, q, r])) = (ps.first(), ps.last()) else {
                    panic!("no points");
                };
                let mut ends = [Point3::new(x, y, z) - touch, Point3::new(p, q, r) - touch];
                ends.sort_by(|p, q| p.length().total_cmp(&q.length()));
                ends
            })
            .collect();
        ends.sort_by(|p, q| p[0].length().total_cmp(&q[0].length()));
        let [[from, to], [other, far]] = ends.as_slice() else {
            panic!("{proofs:?}: {ends:?}");
        };
        assert!(by_touch(touch + *from, 2e-7), "{proofs:?}: {from:?}");
        assert!(
            to.x.abs() < 1e-5 && (to.y - 1.0).abs() < 1e-5,
            "{proofs:?}: {to:?}"
        );
        assert!(other.length() > BESIDE, "{proofs:?}: {other:?}");
        assert!((far.x - BESIDE).abs() < 1e-5, "{proofs:?}: {far:?}");
    }
}

/// From a point of the first of those curves 1.1e-3 up, it is proved alone on its way into the
/// disc, and a cubic straight to the touch is with it, but not one that swings over to the other.
/// From 0.03 up the forms are read over both curves, and none is proved alone.
#[test]
fn a_curve_is_followed_into_the_disc_only_where_it_is_alone() {
    const UP: f64 = 2e-7;
    let (a, ae) = turned_ground(0.0, -5.0);
    let b = two_curves(UP);
    let be = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap_or_else(|| panic!("extent"));
    let touch = Point3::new(3.0, 2.0, 0.0);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let t = stated_node([&a, &b], [&ae, &be], touch, RES, &mut budget, &stop)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .unwrap_or_else(|| panic!("no node"));
    assert!((6.3e-4..1e-3).contains(&t.held), "{t:?}");
    // the curve's point at `y`, where `x (1 - x / BESIDE) = -UP / y`, and its tangent down it
    let strip = |y: f64| {
        let x = 0.5 * (BESIDE - (BESIDE * BESIDE + 4.0 * BESIDE * UP / y).sqrt());
        let slope = UP / (y * y) / (1.0 - 2.0 * x / BESIDE);
        let along = Vec3::new(-slope, -1.0, 0.0) / (1.0 + slope * slope).sqrt();
        // where the curve is 7e-4 up, in the disc
        let inside = touch + Vec3::new(-UP / 7e-4, 7e-4, 0.0);
        let uv = [
            Point2::new(x, y),
            Point2::new((x + 0.1) / 0.3, 0.5 * (y + 1.0)),
        ];
        (
            touch + Vec3::new(x, y, 0.0),
            along,
            Strip::into_disc([&a, &b], &t, uv, inside),
        )
    };
    let (from, along, near) = strip(1.1e-3);
    let near = near.unwrap_or_else(|| panic!("not proved alone at 1.1e-3"));
    let third = Vec3::Y * 3.7e-4;
    let c = [from, from + along * 3.7e-4, touch + third, touch];
    assert!(near.covers(&t, c));
    let swung = [from, from + Vec3::X * BESIDE, touch + third, touch];
    assert!(!near.covers(&t, swung));
    assert!(strip(3e-2).2.is_none());
}

/// A curve that runs nearly straight at the end, 2e-9 over the ground, into the disc proved for a
/// saddle 2e-7 over it: the strip is then 3e-8 to 1e-6 wide and reaches into the disc by as little,
/// less than the resolution. The join is over the two wherever outside the disc it starts, not only
/// where a halving of it falls in what they share.
#[test]
fn a_join_is_read_across_the_rim_of_the_disc_however_little_the_strip_enters_it() {
    const UP: f64 = 2e-9;
    let touch = Point3::new(3.0, 2.0, 0.0);
    let t = stated(2.0, 2e-7, touch).unwrap_or_else(|| panic!("no node"));
    let (a, _) = turned_ground(0.0, -5.0);
    let b = saddle(2.0, UP, [2.0, 4.0], [1.0, 3.0]);
    let (mut proved, mut thin) = (0, 0);
    for i in 1..=40 {
        // the curve's point at `y`, where `x y = -UP`, its tangent, and a point in the disc
        let y = t.held * (1.0 + 0.01 * f64::from(i));
        let at = |y: f64| touch + Vec3::new(-UP / y, y, 0.0);
        let along = Vec3::new(-UP / (y * y), -1.0, 0.0);
        let uv = [
            Point2::new(-UP / y, y),
            Point2::new(0.5 * (1.0 - UP / y), 0.5 * (1.0 + y)),
        ];
        let Some(strip) = Strip::into_disc([&a, &b], &t, uv, at(0.9 * t.held)) else {
            continue;
        };
        let third = y / 3.0;
        let c = [at(y), at(y) + along * third, touch + Vec3::Y * third, touch];
        assert!(strip.covers(&t, c), "{y}: {strip:?}");
        proved += 1;
        thin += u32::from(strip.wide < RES);
    }
    assert!(proved > 30 && thin > 10, "{proved} proved, {thin} thin");
}
