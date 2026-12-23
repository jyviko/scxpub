// Written for solidcorex. Apache-2.0.
//! Row PF7238: flat faces beside one another moved past, through or over part of other faces of
//! their body, against the body the move means, made of plain solids; and a crossing that no
//! swept space answers refused by name.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::disallowed_methods,
    clippy::indexing_slicing
)]

use crate::common;

use common::{doc, mm, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, FaceId};
use scx_check::Scope;
use scx_local::{LocalError, LocalRefusal, Motion, MoveRefusal, move_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

type V = [f64; 3];
const X: V = [1.0, 0.0, 0.0];
const Y: V = [0.0, 1.0, 0.0];
const Z: V = [0.0, 0.0, 1.0];

fn v3(a: V) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}
fn along(o: V, z: V) -> Frame {
    let x = if z[0].abs() > 0.5 { Y } else { X };
    Frame::new(Point3::new(o[0], o[1], o[2]), v3(z), v3(x)).unwrap()
}
fn block(lo: V, hi: V) -> Brep {
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    scx_make::block(&along(lo, Z), size, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}
fn cyl(o: V, z: V, r: f64, h: f64) -> Brep {
    scx_make::cylinder(&along(o, z), mm(r), mm(h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}
fn ball(o: V, r: f64) -> Brep {
    scx_make::sphere(&along(o, Z), mm(r), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}
fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}
fn cut(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Subtract)
}
fn add(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Union)
}
fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_or(f64::NAN, |v| v.value)
}
/// Plane faces with a point whose normal is along `n` and which lie at `at` along it.
fn flat(b: &Brep, n: V, at: f64, near: V) -> FaceId {
    let hit = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let z = p.frame().z().as_vec();
                let o = p.frame().origin();
                z.cross(v3(n)).length() < 1e-9 && (v3([o.x, o.y, o.z]).dot(v3(n)) - at).abs() < 1e-9
            }
            _ => false,
        })
        .min_by(|a, b| {
            let d = |f: &scx_brep::Face<'_>| {
                let c = f.bounding_box().unwrap();
                let (mut s, mut k) = (Vec3::ZERO, 0.0);
                for p in c.corners() {
                    s = s + v3([p.x, p.y, p.z]);
                    k += 1.0;
                }
                (s * (1.0 / k) - v3(near)).length()
            };
            d(a).total_cmp(&d(b))
        });
    hit.unwrap().id()
}
fn round(b: &Brep, r: f64, near: V) -> FaceId {
    let hit: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Cylinder(c) => {
                let o = c.frame().origin();
                let d = v3([o.x, o.y, o.z]) - v3(near);
                (c.radius().mm() - r).abs() < 1e-9
                    && d.cross(c.frame().z().as_vec()).length() < 1e-9
            }
            _ => false,
        })
        .map(|f| f.id())
        .collect();
    assert_eq!(hit.len(), 1);
    hit[0]
}
fn by(a: V) -> Motion {
    Motion::Translate(v3(a))
}
fn plate() -> Brep {
    block([0.0; 3], [60.0, 50.0, 20.0])
}
/// A pocket's air, open at the top.
fn pocket(lo: V, hi: [f64; 2]) -> Brep {
    block(lo, [hi[0], hi[1], 30.0])
}
/// The plate with a pocket x 17 to 31, y 20 to 30, its floor at z 5.
fn pocketed() -> Brep {
    cut(&plate(), &pocket([17.0, 20.0, 5.0], [31.0, 30.0]))
}
fn floor_and_wall(b: &Brep) -> [FaceId; 2] {
    [
        flat(b, Z, 5.0, [24.0, 25.0, 5.0]),
        flat(b, X, 31.0, [31.0, 25.0, 12.0]),
    ]
}

/// `faces` of `b` moved `by` in either order of the picks is `want`, clean under the full check,
/// `open` the one of them that is air now.
#[track_caller]
fn moves(b: &Brep, faces: &[FaceId], by: Motion, want: &Brep, open: Option<FaceId>) {
    let back: Vec<FaceId> = faces.iter().rev().copied().collect();
    for picks in [faces, &back] {
        let done = with_cx(|cx| move_faces(b, picks, by, cx)).unwrap();
        let (v, w) = (vol(&done.body), vol(want));
        assert!((v - w).abs() < 1e-7 * w, "{v} against {w}");
        assert_eq!(done.body.lumps().count(), want.lumps().count());
        let report = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full).unwrap());
        assert!(report.is_clean(), "{report:?}");
        // Each picked face still leads to one of the result, but a floor that is open now.
        for &f in picks {
            assert_eq!(
                done.changes.faces.kept(f).is_empty(),
                open == Some(f),
                "{f:?}"
            );
        }
    }
}

#[test]
fn a_floor_and_a_wall_moved_out_through_the_underside_open_it() {
    let b = pocketed();
    let want = cut(&plate(), &pocket([17.0, 20.0, -4.0], [35.0, 30.0]));
    let f = floor_and_wall(&b);
    moves(&b, &f, by([4.0, 0.0, -9.0]), &want, Some(f[0]));
}

#[test]
fn a_floor_and_a_wall_moved_past_a_bore_or_a_hollow_count_it_once() {
    let bore = cyl([33.0, -1.0, 3.0], Y, 1.0, 52.0);
    let b = cut(&pocketed(), &bore);
    let want = |z: f64, x: f64| cut(&plate(), &pocket([17.0, 20.0, z], [x, 30.0]));
    let all = cut(&want(1.0, 36.0), &bore);
    moves(&b, &floor_and_wall(&b), by([5.0, 0.0, -4.0]), &all, None);
    let all = cut(&want(1.0, 35.0), &bore);
    moves(
        &b,
        &floor_and_wall(&b),
        Motion::Offset(mm(-4.0)),
        &all,
        None,
    );
    let hollow = ball([33.0, 25.0, 3.0], 0.8);
    let b = cut(&pocketed(), &hollow);
    let f = floor_and_wall(&b);
    moves(&b, &f, by([5.0, 0.0, -4.0]), &want(1.0, 36.0), None);
    moves(
        &b,
        &f,
        by([2.0, 0.0, -2.0]),
        &cut(&want(3.0, 33.0), &hollow),
        None,
    );
}

/// The four walls go down in their own planes; or two of them go sideways too, one into the
/// material and one out of it.
#[test]
fn a_whole_pocket_moved_down_through_the_underside_is_a_through_hole() {
    let b = pocketed();
    let [floor, wall] = floor_and_wall(&b);
    let all = [
        floor,
        wall,
        flat(&b, X, 17.0, [17.0, 25.0, 12.0]),
        flat(&b, Y, 20.0, [24.0, 20.0, 12.0]),
        flat(&b, Y, 30.0, [24.0, 30.0, 12.0]),
    ];
    for x in [0.0, 4.0] {
        let want = cut(&plate(), &pocket([17.0 + x, 20.0, -4.0], [31.0 + x, 30.0]));
        moves(&b, &all, by([x, 0.0, -9.0]), &want, Some(floor));
    }
}

/// A boss under a plate that a post holds: its top goes up through the plate, and its side out or
/// in.
#[test]
fn a_bosss_top_and_side_moved_through_a_plate_are_one_with_it() {
    let rest = [
        block([50.0, 0.0, 10.0], [60.0, 50.0, 30.0]),
        block([0.0, 0.0, 30.0], [60.0, 50.0, 35.0]),
    ]
    .iter()
    .fold(block([0.0; 3], [60.0, 50.0, 10.0]), |a, b| add(&a, b));
    let b = add(&rest, &block([10.0, 20.0, 10.0], [20.0, 30.0, 20.0]));
    let picks = [
        flat(&b, Z, 20.0, [15.0, 25.0, 20.0]),
        flat(&b, X, 20.0, [20.0, 25.0, 15.0]),
    ];
    for x in [5.0, -3.0] {
        let boss = block([10.0, 20.0, 10.0], [20.0 + x, 30.0, 40.0]);
        moves(&b, &picks, by([x, 0.0, 20.0]), &add(&rest, &boss), None);
    }
}

/// A hole's wall grown past a bore across it, which it shares no edge with: no swept space is
/// made of a round wall, and the plain move leaves the bore whole in the hole.
#[test]
fn a_round_wall_moved_past_a_bore_is_refused_by_name() {
    let hole = cyl([20.0, 25.0, -1.0], Z, 5.0, 30.0);
    let bore = cyl([33.0, -1.0, 10.0], Y, 1.0, 52.0);
    let b = cut(&cut(&plate(), &hole), &bore);
    let wall = [round(&b, 5.0, [20.0, 25.0, 0.0])];
    let grown = |d: f64| with_cx(|cx| move_faces(&b, &wall, Motion::Offset(mm(-d)), cx));
    let got = grown(11.0).map(|d| vol(&d.body));
    assert!(
        matches!(
            got,
            Err(LocalError::Refused(LocalRefusal::Move(
                MoveRefusal::PassesThrough { .. }
            )))
        ),
        "{got:?}"
    );
    // Short of the bore it is moved as ever.
    let want = cut(
        &cut(&plate(), &cyl([20.0, 25.0, -1.0], Z, 10.0, 30.0)),
        &bore,
    );
    let (v, w) = (vol(&grown(5.0).unwrap().body), vol(&want));
    assert!((v - w).abs() < 1e-7 * w, "{v} against {w}");
}
