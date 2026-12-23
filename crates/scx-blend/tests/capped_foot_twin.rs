// Written for solidcorex. Apache-2.0.
//! Row `PF6388`: the foot of a low box on a ball, as nets, rounded past the box's own height:
//! the rounds stop at the top's plane, as on the analytic body.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, Blended, CappedFootError, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::Scope;
use scx_make::{block, cylinder, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sphere_box_seam_corner::{capped_truth, capped_truth_under};

/// The ball's radius, and the box's rise over it.
const R: f64 = 10.0;
const RISE: f64 = 0.5;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A context that keeps nets as nets.
fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A bar of radius `BAR` standing in the fill, at (-1.4, 1) of the 2 by 8 box: a hole down into
/// the ball, or a post up from it.
#[derive(Clone, Copy, PartialEq)]
enum Bar {
    None,
    Hole,
    Post,
}

/// The bar's radius.
const BAR: f64 = 0.1;

/// The NURBS twin of the ball at the origin and a `w` by `d` box standing on it, its top `RISE`
/// over the ball's, with `bar` beside the box, and the edges where ball and box meet.
fn twin(w: f64, d: f64, bar: Bar, proofs: Proofs) -> (Brep, Vec<EdgeId>) {
    let solid = with_cx(proofs, |cx| {
        let ball = sphere(&Frame::WORLD, mm(R), cx).unwrap().body;
        let half = fmath::hypot(w, d) / 2.0;
        let bottom = (R * R - half * half).sqrt() - 1.0;
        let at = Point3::new(-0.5 * w, -0.5 * d, bottom);
        let f = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        let b = block(&f, [w, d, R + RISE - bottom].map(mm), cx)
            .unwrap()
            .body;
        let solid = boolean(&ball, &b, BooleanOp::Union, cx).unwrap().body;
        let (z, h, op) = match bar {
            Bar::None => return solid,
            Bar::Hole => (8.0, 3.0, BooleanOp::Subtract),
            Bar::Post => (9.0, 1.5, BooleanOp::Union),
        };
        let f = Frame::new(Point3::new(-1.4, 1.0, z), Vec3::Z, Vec3::X).unwrap();
        let bar = cylinder(&f, mm(BAR), mm(h), cx).unwrap().body;
        boolean(&solid, &bar, op, cx).unwrap().body
    });
    let on_ball = |f| matches!(solid.face(f).unwrap().surface(), Surface::Sphere(_));
    let on_box = |f| matches!(solid.face(f).unwrap().surface(), Surface::Plane(_));
    let edges = solid
        .edges()
        .filter(|e| {
            let on: Vec<_> = e.fins().map(|f| f.face).collect();
            on.iter().any(|f| on_ball(*f)) && on.iter().any(|f| on_box(*f))
        })
        .map(scx_brep::Edge::id)
        .collect();
    (scx_bodyq::nurbs_twin(&solid, &[]).unwrap().body, edges)
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, accuracy, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The round of `r` along `edges`.
fn rounded(
    body: &Brep,
    edges: Vec<EdgeId>,
    r: f64,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    with_cx(proofs, |cx| {
        blend_with(body, &asks, &BlendOptions::default(), cx)
    })
}

/// The round of `r` at the foot of a `w` by `d` box: a valid body of the closed form's volume
/// ([`capped_truth`]), every side of the foot with its own round, the box's top still there and none
/// of the body over it.
fn capped(w: f64, d: f64, r: f64, proofs: Proofs) {
    let (body, edges) = twin(w, d, Bar::None, proofs);
    let truth = capped_truth(w / 2.0, d / 2.0, R + RISE, r);
    capped_to((w, d), &body, &edges, r, truth, proofs);
}

/// [`capped`] on `body`, whose capped volume is `truth`.
fn capped_to(
    (w, d): (f64, f64),
    body: &Brep,
    edges: &[EdgeId],
    r: f64,
    truth: f64,
    proofs: Proofs,
) {
    let made = rounded(body, edges.to_vec(), r, proofs)
        .unwrap_or_else(|e| panic!("{w} x {d}, {proofs:?}: {e}"));
    let out = &made.done.body;
    let found = with_cx(proofs, |cx| scx_check::check(out, cx, Scope::Full).unwrap());
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{w} x {d}, {proofs:?}: {found:?}"
    );
    // a round's net stands within the resolution (1e-5) of its surface over some 30 mm2
    let v = vol(out);
    assert!(
        (v - truth).abs() < 3e-4,
        "{w} x {d}, {proofs:?}: {v} against {truth}"
    );
    // one round a side, each along one of the side's own edges (the ball's seam, met inside a
    // side, is turned to a corner first, and the side's two edges are one: row PF6154)
    let along: BTreeSet<EdgeId> = made.made.iter().map(scx_blend::MadeFace::edge).collect();
    assert_eq!(along.len(), 4, "{w} x {d}: {along:?} of {edges:?}");
    // and none in two pieces where the ball's seam runs under it
    assert_eq!(made.made.len(), 4, "{w} x {d}: {:?}", made.made);
    assert!(
        along.iter().all(|e| edges.contains(e)),
        "{w} x {d}: {along:?} of {edges:?}"
    );
    for m in &made.made {
        assert!(out.face(m.face()).is_some(), "{w} x {d}: {m:?}");
        assert!(body.face(m.face()).is_none(), "{w} x {d}: {m:?}");
    }
    let top = lid(body);
    assert_eq!(made.done.changes.faces.kept(top).len(), 1, "{w} x {d}");
}

/// The box's top, by its corners: all four at its height and nothing else of the box there.
fn lid(body: &Brep) -> FaceId {
    side_at(body, |p| p.z - R - RISE)
}

/// The face whose vertices all have `off` nought.
fn side_at(body: &Brep, off: impl Fn(Point3) -> f64) -> FaceId {
    body.faces()
        .find(|f| {
            f.uses().all(|u| {
                let e = body.edge(u.record().edge).unwrap();
                e.ends()
                    .iter()
                    .all(|v| off(body.vertex(*v).unwrap().point()).abs() < 1e-9)
            })
        })
        .unwrap()
        .id()
}

/// `body`, the net of its flat face `face` run on past `along . p = from`, up to which it stays
/// as it is, for `REACH` more, bending off its plane by `by` times the square of the way past.
fn bent(body: &Brep, face: FaceId, along: Vec3, from: f64, by: Vec3) -> Brep {
    const REACH: f64 = 3.0;
    let Surface::Nurbs(n) = body.face(face).unwrap().surface() else {
        panic!("{face:?} is no net")
    };
    let dom = n.domain();
    let at = |u: f64, v: f64| {
        let p = n.point([u, v], [Approach::Above; 2]).unwrap();
        Vec3::new(p[0], p[1], p[2])
    };
    let (u0, u1, v0, v1) = (dom.x_min(), dom.x_max(), dom.y_min(), dom.y_max());
    let o = at(u0, v0);
    let du = (at(u1, v0) - o) / (u1 - u0);
    let dv = (at(u0, v1) - o) / (v1 - v0);
    // the net is its plane's own affine map, one of its directions along `along`
    let swap = du.dot(along).abs() < dv.dot(along).abs();
    let (d, [lo, hi]) = if swap { (dv, [v0, v1]) } else { (du, [u0, u1]) };
    let (s, zero) = (d.dot(along), if swap { v0 } else { u0 });
    let param = |c: f64| zero + (c - o.dot(along)) / s;
    let (bend, end) = (param(from), param(from + REACH));
    // a quadratic of two spans, smooth at the bend, whose one end point is off the plane
    let knots = if s > 0.0 {
        vec![lo, lo, lo, bend, end, end, end]
    } else {
        vec![end, end, end, bend, hi, hi, hi]
    };
    let off = by * (REACH * REACH);
    let rows: Vec<(f64, Vec3)> = (0..4)
        .map(|i| {
            let mid = 0.5 * (knots[i + 1] + knots[i + 2]);
            let last = if s > 0.0 { 3 } else { 0 };
            (mid, if i == last { off } else { Vec3::ZERO })
        })
        .collect();
    let quadratic = KnotVector::new(2, knots).unwrap();
    let (a, b) = if swap { (u0, u1) } else { (v0, v1) };
    let straight = KnotVector::new(1, vec![a, a, b, b]).unwrap();
    let point = |t: f64, w: f64, off: Vec3| {
        let (u, v) = if swap { (w, t) } else { (t, w) };
        let p = o + du * (u - u0) + dv * (v - v0) + off;
        [p.x, p.y, p.z]
    };
    let (ku, kv, points) = if swap {
        let points: Vec<_> = [a, b]
            .iter()
            .flat_map(|w| rows.iter().map(|(t, off)| point(*t, *w, *off)))
            .collect();
        (straight, quadratic, Net::new(2, 4, points))
    } else {
        let points: Vec<_> = rows
            .iter()
            .flat_map(|(t, off)| [a, b].map(|w| point(*t, w, *off)))
            .collect();
        (quadratic, straight, Net::new(4, 2, points))
    };
    let made = NurbsSurface::new(ku, kv, points.unwrap(), None).unwrap();
    let mut draft = body.edit();
    draft
        .edit_face(face, |rec| rec.surface = Surface::Nurbs(Arc::new(made)))
        .unwrap();
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// A 2 by 8 box, round 1: only the middles of the long rounds pass the top.
#[test]
fn a_foot_round_on_nets_past_a_low_box_s_top_is_capped_by_it() {
    capped(2.0, 8.0, 1.0, Proofs::Sample);
}

/// The same under Prove.
#[test]
fn a_foot_round_on_nets_past_a_low_box_s_top_is_capped_by_it_in_prove() {
    capped(2.0, 8.0, 1.0, Proofs::Prove);
}

/// A 2 by 2 box, round 1.5: every round passes the top all along, its rails over the uprights'
/// ends (the case lab's `seam_in_turn_round_nurbs`).
#[test]
fn a_foot_round_on_nets_wholly_past_a_small_box_s_top_is_capped_by_it() {
    capped(2.0, 2.0, 1.5, Proofs::Sample);
}

/// The same under Prove.
#[test]
fn a_foot_round_on_nets_wholly_past_a_small_box_s_top_is_capped_by_it_in_prove() {
    capped(2.0, 2.0, 1.5, Proofs::Prove);
}

/// A 2 by 3 box, round 1.5: past the top all along with sides unequal, so that the rounds meet
/// at stepped corners over the top.
#[test]
fn a_foot_round_on_nets_wholly_past_an_oblong_box_s_top_is_capped_by_it() {
    capped(2.0, 3.0, 1.5, Proofs::Sample);
}

/// The same under Prove.
#[test]
fn a_foot_round_on_nets_wholly_past_an_oblong_box_s_top_is_capped_by_it_in_prove() {
    capped(2.0, 3.0, 1.5, Proofs::Prove);
}

/// A hole and a post standing in the fill are never filled over: the foot is refused by name.
#[test]
fn a_foot_round_on_nets_over_a_hole_or_a_post_is_refused_as_occupied() {
    for bar in [Bar::Hole, Bar::Post] {
        let (body, edges) = twin(2.0, 8.0, bar, Proofs::Sample);
        assert_eq!(edges.len(), 5);
        let got = rounded(&body, edges, 1.0, Proofs::Sample).map(|b| vol(&b.done.body));
        assert!(
            matches!(&got, Err(InsertError::CappedFoot { cause, .. })
                if **cause == CappedFootError::Occupied),
            "hole {}: {got:?}",
            bar == Bar::Hole
        );
    }
}

/// The 2 by 2 box, its top's net bending down past its rim on the +x side: the round there is
/// capped by the top's own surface, not by the plane it is up to its rim.
#[test]
fn a_foot_round_on_nets_is_capped_by_a_top_that_bends_past_its_rim() {
    const BY: f64 = 0.5;
    let truth = |by: f64| {
        let beside = |x: f64| R + RISE - by * (x - 1.0) * (x - 1.0);
        capped_truth_under(1.0, 1.0, R + RISE, &beside, 1.5)
    };
    let (flat, both) = (truth(0.0), truth(BY));
    // the one side's share is well over what `capped_to` allows
    assert!(0.5 * (flat - both) > 2e-3, "{flat} {both}");
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let (body, edges) = twin(2.0, 2.0, Bar::None, proofs);
        let body = bent(&body, lid(&body), Vec3::X, 1.0, Vec3::Z * -BY);
        // the one side's half of the difference
        let one = 0.5 * (flat + both);
        capped_to((2.0, 2.0), &body, &edges, 1.5, one, proofs);
    }
}

/// The 2 by 2 box, its +x wall's net bending out over its top edge: the wall continued leaves
/// the uprights' lines, along which the fill's own edges run, and the foot is refused by name.
#[test]
fn a_foot_round_on_nets_past_a_wall_that_bends_over_its_top_is_refused() {
    let (body, edges) = twin(2.0, 2.0, Bar::None, Proofs::Sample);
    let wall = side_at(&body, |p| p.x - 1.0);
    let body = bent(&body, wall, Vec3::Z, R + RISE, Vec3::X * 0.5);
    let got = rounded(&body, edges, 1.5, Proofs::Sample).map(|b| vol(&b.done.body));
    assert!(
        matches!(&got, Err(InsertError::CappedFoot { .. })),
        "{got:?}"
    );
}
