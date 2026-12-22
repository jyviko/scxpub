// Written for solidcorex. Apache-2.0.
//! The foot of a post on a floor, sides stored as nets (rows `PF7014`, `PF7009`): a
//! 10 x 12 post, 20 high, on a 40 x 42 x 5 slab, its four foot edges rounded alone. The
//! turn's choice holds at every corner of the blend, whatever its sides are stored as.
//!
//! With the round's section `A = r^2 (1 - pi / 4)` and the foot 44 long, the body is
//! `10800 + 44 A` and the four corners: rolled ([`TurnChoice::Auto`]) four quarter turns of
//! the section about the uprights, `2 pi (r A - r^3 / 6)`; mitred `4 r^3 (5 / 3 - pi / 2)`.
//! The pin builds both on every body here (10822.262083 and 10822.539831 at 1.5,
//! 10893.114337 and 10895.336324 at 3). With one side a net scx mitred the two corners
//! beside it and rolled the other two (10822.400957, 10894.225331), and with all four it
//! refused both choices.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, TAU};
use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::Scope;
use scx_make::block;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn with_cx<T>(proofs: Proofs, promotes: bool, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promotes);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The post, set 2 into the slab.
fn post() -> Brep {
    with_cx(Proofs::Sample, true, |cx| {
        let at =
            |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let mm = |s: [f64; 3]| s.map(Length::from_mm);
        let post = block(&at(0.0, 0.0, -2.0), mm([10.0, 12.0, 22.0]), cx).unwrap();
        let slab = block(&at(-15.0, -15.0, -5.0), mm([40.0, 42.0, 5.0]), cx).unwrap();
        boolean(&slab.body, &post.body, BooleanOp::Union, cx)
            .unwrap()
            .body
    })
}

/// The post's side at x = 0, or all four.
fn sides(body: &Brep, all: bool) -> Vec<FaceId> {
    let found: Vec<FaceId> = body
        .faces()
        .filter(|f| {
            let at: Vec<Point3> = f
                .loops()
                .flat_map(scx_brep::Loop::uses)
                .map(|u| u.start().point())
                .collect();
            let on =
                |g: &dyn Fn(&Point3) -> f64| at.iter().all(|p| g(p).abs() < 1e-9 && p.z > -1e-9);
            on(&|p| p.x) || (all && (on(&|p| p.x - 10.0) || on(&|p| p.y) || on(&|p| p.y - 12.0)))
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), if all { 4 } else { 1 });
    found
}

fn finished(draft: scx_brep::Draft, body: &Brep) -> Brep {
    draft
        .finish(&Document::with_resolution(body.resolution()))
        .unwrap()
        .0
}

/// `body` with its side at x = 0 a net flat above `knot` and bent away from the post below
/// it, by the plane's own parameters.
fn bent(body: &Brep, knot: f64) -> Brep {
    let id = sides(body, false)[0];
    let own = body.face(id).unwrap().surface().clone();
    let o = own.point(Point2::ORIGIN);
    let unit = [Point2::new(1.0, 0.0), Point2::new(0.0, 1.0)].map(|p| own.point(p) - o);
    let tall = usize::from(unit[1].z.abs() > 0.5);
    let (dz, dy) = (unit[tall].z, unit[1 - tall].y);
    // the control points of a quadratic of two pieces, by their Greville heights
    let mut ups = [
        (-10.0, 25.0),
        (f64::midpoint(-10.0, knot), 0.0),
        (f64::midpoint(knot, 20.0), 0.0),
        (20.0, 0.0),
    ]
    .map(|(z, x)| ((z - o.z) / dz, x, z));
    ups.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut outs = [0.0, 12.0].map(|y| ((y - o.y) / dy, y));
    outs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (first, last, at) = (ups[0].0, ups[3].0, (knot - o.z) / dz);
    let up = KnotVector::new(2, vec![first, first, first, at, last, last, last]).unwrap();
    let across = KnotVector::new(1, vec![outs[0].0, outs[0].0, outs[1].0, outs[1].0]).unwrap();
    let net = if tall == 0 {
        let points = (ups.iter())
            .flat_map(|&(_, x, z)| outs.map(|(_, y)| [x, y, z]))
            .collect();
        NurbsSurface::new(up, across, Net::new(4, 2, points).unwrap(), None)
    } else {
        let points = (outs.iter())
            .flat_map(|&(_, y)| ups.iter().map(move |&(_, x, z)| [x, y, z]))
            .collect();
        NurbsSurface::new(across, up, Net::new(2, 4, points).unwrap(), None)
    };
    let mut draft = body.edit();
    draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(net.unwrap()));
    finished(draft, body)
}

/// `body` with its side at x = 0, or all four, bowed out by a half in the middle, its four
/// edges as they were: a wall that is no extrusion, its normal turning up the uprights.
fn bowed(body: &Brep, all: bool) -> Brep {
    let mut draft = body.edit();
    for id in sides(body, all) {
        let f = body.face(id).unwrap();
        let over = f.uv_box().unwrap();
        let (i, j) = (over.x_interval(), over.y_interval());
        let middle = f.surface().point(over.mid());
        let out = if middle.x.abs() < 1e-9 {
            Vec3::new(-2.0, 0.0, 0.0)
        } else if (middle.x - 10.0).abs() < 1e-9 {
            Vec3::new(2.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, if middle.y < 6.0 { -2.0 } else { 2.0 }, 0.0)
        };
        let knots = |e: Extent1d| {
            let (a, b) = (e.min(), e.max());
            KnotVector::new(2, vec![a, a, a, b, b, b]).unwrap()
        };
        let mut points = Vec::new();
        for a in 0..3 {
            for b in 0..3 {
                let at = Point2::new(
                    i.evaluate(f64::from(a) / 2.0),
                    j.evaluate(f64::from(b) / 2.0),
                );
                let p = f.surface().point(at) + if (a, b) == (1, 1) { out } else { out * 0.0 };
                points.push([p.x, p.y, p.z]);
            }
        }
        let net = NurbsSurface::new(knots(i), knots(j), Net::new(3, 3, points).unwrap(), None);
        draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(net.unwrap()));
    }
    finished(draft, body)
}

fn placed(body: &Brep, by: &Affine) -> Brep {
    let doc = Document::with_resolution(body.resolution());
    let mut draft = body.edit();
    draft.transform(by, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// The foot's edges, the post's corner at `x`.
fn foot(body: &Brep, x: f64) -> Vec<EdgeId> {
    let edges: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [0.0, 0.5, 1.0].iter().all(|t| {
                let p = curve.point(interval.evaluate(*t));
                p.z.abs() < 1e-6
                    && p.x > x - 1e-6
                    && p.x < x + 10.0 + 1e-6
                    && p.y > -1e-6
                    && p.y < 12.0 + 1e-6
            })
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 4);
    edges
}

/// The foot of `body` rounded, its post's corner at `x`: the volume and the tori's count,
/// the full check without a finding, and with nothing undecided where `decided`.
fn rounded(
    (body, x): (&Brep, f64),
    r: f64,
    turn: TurnChoice,
    (proofs, promotes): (Proofs, bool),
    decided: bool,
) -> (f64, usize) {
    let ask = BlendAsk {
        edges: foot(body, x),
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        turn,
        ..BlendOptions::default()
    };
    let what = format!("r {r} {turn:?} {proofs:?} promotes {promotes}");
    let made = with_cx(proofs, promotes, |cx| {
        let made = blend_with(body, &[ask], &opts, cx)
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .done
            .body;
        let found = scx_check::check(&made, cx, Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{what}: {:?}", found.list);
        assert!(
            !decided || found.undecided.is_empty(),
            "{what}: {:?}",
            found.undecided
        );
        made
    });
    let v = volume(
        &made,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let tori = made
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Torus(_)))
        .count();
    (v, tori)
}

fn truth(r: f64, turn: TurnChoice) -> f64 {
    let a = (1.0 - FRAC_PI_4) * r * r;
    let corners = if turn == TurnChoice::Mitre {
        4.0 * r * r * r * (5.0 / 3.0 - FRAC_PI_2)
    } else {
        TAU * (r * a - r * r * r / 6.0)
    };
    10800.0 + 44.0 * a + corners
}

/// Both radii, choices and modes on `body` at `x`, against the closed forms.
fn holds(body: &Brep, x: f64) {
    for promotes in [true, false] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for turn in [TurnChoice::Auto, TurnChoice::Mitre] {
                for r in [1.5, 3.0] {
                    let (v, tori) = rounded((body, x), r, turn, (proofs, promotes), true);
                    let want = truth(r, turn);
                    // two nets' mitre rib is fitted within the approximation tolerance, 1e-5,
                    // over the r by r it crosses at each of the four corners; the choices
                    // stand 0.27 and 2.2 apart
                    assert!(
                        (v - want).abs() < 4.0 * r * r * 1e-5,
                        "x {x} r {r} {turn:?} {proofs:?} promotes {promotes}: {v} for {want}"
                    );
                    assert_eq!(tori, if turn == TurnChoice::Mitre { 0 } else { 4 });
                }
            }
        }
    }
}

#[test]
fn a_foot_beside_one_net_side_turns_one_way_at_all_corners() {
    holds(&bent(&post(), 0.0), 0.0);
}

#[test]
fn a_foot_beside_one_net_side_moved_far_and_mirrored_turns_the_same() {
    let body = bent(&post(), 0.0);
    holds(
        &placed(&body, &Affine::translation(Vec3::new(2000.0, 0.0, 0.0))),
        2000.0,
    );
    // mirrored in x = 5: the net on the other side
    let mirror = Affine::reflection(Point3::new(5.0, 0.0, 0.0), Vec3::X).unwrap();
    holds(&placed(&body, &mirror), 0.0);
}

#[test]
fn a_foot_beside_a_net_side_whose_knot_lies_below_the_foot_turns_the_same() {
    holds(&bent(&post(), -1.0), 0.0);
}

#[test]
fn a_foot_beside_flat_net_sides_turns_as_beside_planes() {
    let post = post();
    for faces in [sides(&post, false), sides(&post, true)] {
        holds(&scx_bodyq::nurbs_twin_of(&post, &faces).unwrap().body, 0.0);
    }
}

#[test]
fn a_foot_of_a_post_and_floor_all_nets_turns_as_the_planes() {
    holds(&scx_bodyq::nurbs_twin(&post(), &[]).unwrap().body, 0.0);
}

/// A wall that is no extrusion: the ball touches it where the upright is, so the corner is
/// the torus about the upright from the wall's normal at the pole.
#[test]
fn a_foot_beside_bowed_sides_rolls_at_all_corners() {
    let post = post();
    for all in [false, true] {
        let body = bowed(&post, all);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            // under Prove the check leaves the pair of a curved wall and the torus open in the
            // cell beside their shared pole, as beside an ellipse's wall
            let decided = proofs == Proofs::Sample;
            let (_, tori) = rounded((&body, 0.0), 1.5, TurnChoice::Auto, (proofs, true), decided);
            assert_eq!(tori, 4, "all {all} {proofs:?}");
        }
    }
}
