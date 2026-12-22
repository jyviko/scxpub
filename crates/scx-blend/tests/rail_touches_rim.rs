// Written for solidcorex. Apache-2.0.
//! Row PF3143: a chamfer as deep as its pocket's wall where the wall is lowest. Its rail
//! touches the wall's rim at that one point (SolidCraft #28719: a slot debossed into a
//! cylinder, its floor chamfered by the depth, the rail tangent to the rim at each round end).
//!
//! The analytic case here has the same geometric cause. A 10 x 6 x 10 block has a slot
//! (|x| < 1) cut through it along y. Its floor is the cylinder of radius 10 about the x axis
//! through (y, z) = (0, -0.2), so the floor's top is z = 9.8 at y = 0 and the wall is 0.2 high
//! there. The floor edge on each wall is a circle in the wall's plane, and the section across
//! it is square with both sides straight. So the equal chamfer d is the ball-chord triangle of
//! legs d at every station, and at d = 0.2 the rail (the circle of radius 10.2) touches the
//! rim (the line z = 10) at y = 0. Each wall is then pinched there to a point, and is two
//! faces that meet at a vertex on both edges. Without that vertex, a box laid on the block's
//! top and cut by it was refused as non-manifold at the touch.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{block, cylinder};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn boxed(o: [f64; 3], size: [f64; 3]) -> Brep {
    let s = size.map(Length::from_mm);
    block(
        &frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        s,
        &Document::default(),
    )
    .unwrap()
    .body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

/// Asserts the full check of `b` finds nothing and leaves nothing undecided.
fn clean(b: &Brep) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(found.list.is_empty(), "{:?}", found.list);
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
}

/// The block with the slot, its floor edges chamfered by `d`.
fn chamfered(d: f64) -> Brep {
    chamfer(d).unwrap().done.body.clone()
}

/// The block with the slot, its floor edges chamfered by `d`: the blend's answer.
fn chamfer(d: f64) -> Result<scx_blend::Blended, scx_blend::InsertError> {
    let slot = boxed([-1.0, -4.0, 8.0], [2.0, 8.0, 3.0]);
    // the seam away from the floor's top
    let floor = cylinder(
        &frame([-2.0, 0.0, -0.2], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]),
        Length::from_mm(10.0),
        Length::from_mm(4.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let tool = with_cx(|cx| boolean(&slot, &floor, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let pocket = with_cx(|cx| {
        boolean(
            &boxed([-5.0, -3.0, 0.0], [10.0, 6.0, 10.0]),
            &tool,
            BooleanOp::Subtract,
            cx,
        )
    })
    .unwrap()
    .body;
    // the floor edges: on a wall (|x| = 1) and on the floor's cylinder
    let edges: Vec<_> = pocket
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8).all(|k| {
                let q = curve.point(interval.min() + interval.length() * f64::from(k) / 8.0);
                (q.x.abs() - 1.0).abs() < 1e-9 && (fmath::hypot(q.y, q.z + 0.2) - 10.0).abs() < 1e-9
            })
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 2);
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    };
    with_cx(|cx| blend(&pocket, &[ask], cx))
}

/// The volume of the box `|x| < 2, |y| < 2, 9.5 < z < 10` outside the chamfered block: the
/// slot over `|y| < 2` above the floor (distance `r = hypot(y, z + 0.2) > 10` from the
/// floor's axis), less the chamfers. At a point of the slot, the chamfer d leaves
/// `|x| <= 1 - d + (r - 10)`. By Simpson's rule, in z inside y, the inner integral split
/// where the chamfer ends (`r = 10 + d`), the outer where that passes the top (`z = 10`), so
/// a chamfer deeper than the wall is capped by the top.
fn piece_volume(d: f64) -> f64 {
    fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
        if b <= a {
            return 0.0;
        }
        let h = (b - a) / f64::from(n);
        let inner: f64 = (1..n)
            .map(|i| f(a + f64::from(i) * h) * if i % 2 == 1 { 4.0 } else { 2.0 })
            .sum();
        (f(a) + f(b) + inner) * h / 3.0
    }
    let section = |y: f64| {
        let z0 = (100.0 - y * y).sqrt() - 0.2;
        let zb = ((10.0 + d) * (10.0 + d) - y * y).sqrt() - 0.2;
        let width = |z: f64| 2.0 * (1.0 - d + (fmath::hypot(y, z + 0.2) - 10.0)).min(1.0);
        simpson(width, z0, zb.min(10.0), 400) + 2.0 * (10.0 - zb).max(0.0)
    };
    let past = ((10.0 + d) * (10.0 + d) - 10.2 * 10.2).max(0.0).sqrt();
    2.0 * (simpson(section, 0.0, past, 400) + simpson(section, past, 2.0, 400))
}

#[test]
fn a_chamfer_whose_rail_touches_the_rim_splits_the_wall_there() {
    for d in [0.2, 0.2 - 1e-12] {
        let b = chamfered(d);
        // 12 faces as the chamfer is built, each wall split in two at its touch
        assert_eq!(counts(&b), [14, 34, 22], "d {d}");
        for x in [-1.0, 1.0] {
            let at = Point3::new(x, 0.0, 10.0);
            let v = b
                .vertices()
                .find(|v| (v.point() - at).length() < 1e-9)
                .unwrap_or_else(|| panic!("d {d}: no vertex at the touch {at:?}"));
            // the rim's two pieces, the rail's two and nothing else
            assert_eq!(v.edges().count(), 4, "d {d}");
        }
        clean(&b);
    }
}

#[test]
fn a_box_on_the_rim_cut_by_the_chamfered_slot_keeps_the_slot_between() {
    for d in [0.2, 0.2 - 1e-12] {
        let b = chamfered(d);
        let piece = cut_piece(&b);
        // the top, two ends, the floor, two chamfers, and four wall pieces
        assert_eq!(counts(&piece), [10, 22, 14], "d {d}");
        let (got, want) = (vol(&piece), piece_volume(d));
        assert!(
            (got - want).abs() < 1e-9 * want,
            "d {d}: volume {got}, want {want}"
        );
        clean(&piece);
    }
}

/// A chamfer short of the rim leaves each wall whole: at 0.15 the rail passes 0.05 under the
/// rim, and at 0.1998 it passes 2e-4 under it, within the insert's reach but past the
/// coincidence at the body's resolution, so the near approach is no touch (the wrapped
/// pocket of scx-plastic `emboss_wrap` refused `EdgeEndOffVertex` when it was taken for one).
#[test]
fn a_chamfer_short_of_the_rim_leaves_each_wall_whole() {
    for d in [0.15, 0.1998] {
        let b = chamfered(d);
        assert_eq!(counts(&b), [12, 30, 20], "d {d}");
        clean(&b);
    }
}

/// The block's top over the slot's middle, `|x| < 2, |y| < 2, 9.5 < z < 10`, cut by `b`.
fn cut_piece(b: &Brep) -> Brep {
    with_cx(|cx| {
        boolean(
            &boxed([-2.0, -2.0, 9.5], [4.0, 4.0, 0.5]),
            b,
            BooleanOp::Subtract,
            cx,
        )
    })
    .unwrap()
    .body
}

/// Rows PF4241, PF4255, PF6346: a chamfer deeper than the wall where it is lowest. Its rail rises past
/// the rim over `|y| < sqrt((10 + d)^2 - 10.2^2)` and crosses the rim twice. The fill is kept
/// under the block's top continued, as a round's is (the foot rounds of a low box on a
/// sphere, `sphere_box_seam_corner`): each wall is two faces, the top runs out to the chamfer
/// between them, and the volume runs on from the touch at `d = 0.2`. The pin builds it so at
/// 0.201 and from 0.205 up (row PF4255: 14 faces, 36 edges, 24 vertices) and refuses some
/// sizes between, 0.2001 among them, as too large.
#[test]
fn a_chamfer_whose_rail_crosses_the_rim_is_capped_by_the_top() {
    for d in [0.2001, 0.201, 0.25] {
        let b = chamfered(d);
        assert_eq!(counts(&b), [14, 36, 24], "d {d}");
        clean(&b);
        let piece = cut_piece(&b);
        let (got, want) = (vol(&piece), piece_volume(d));
        assert!(
            (got - want).abs() < 1e-9 * want,
            "d {d}: volume {got}, want {want}"
        );
        clean(&piece);
    }
}

/// A rail past the rim by less than the resolution (1e-5) rises over it by no more than that:
/// by the sub-resolution rule it is the touch, built as at 0.2 (the rail's meetings with
/// the rim within the reach are one point).
#[test]
fn a_chamfer_past_the_rim_by_less_than_the_resolution_touches_it() {
    for d in [0.2 + 1e-7, 0.2 + 1e-6, 0.2 + 3e-6] {
        let b = chamfered(d);
        assert_eq!(counts(&b), [14, 34, 22], "d {d}");
        clean(&b);
    }
}
