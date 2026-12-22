// Written for solidcorex. Apache-2.0.
//! Row PF6362 (the case lab's `torus_groove_rim` with its sphere, Brett's case 13): a 20 mm
//! cube cut to a cylinder of radius 11 about z, less a torus (major 12, minor 5) about z, plus
//! a ball of radius 10 at the centre, which fills the groove's floor. The ball meets the
//! groove's wall in two circles, `rho = 219 / 24`, and the round there rolls in the groove
//! against both.
//!
//! The largest round, in closed form: the ball of radius `r` touching the wall at `q` (`n` the
//! unit normal there, towards the tube's centre) has its centre at `q + r n`, and touches the
//! ball of radius 10 from outside where `|q + r n| = 10 + r`, so
//! `r = (|q|^2 - 100) / (2 (10 - q.n))`. On the groove's rim it is least at the middle of a
//! cube face, `q = (10, 0, sqrt 21)`, `n = (2, 0, -sqrt 21) / 5`: `21 / 20.4 = 35 / 34`. Past
//! it the round's contact runs off the wall over the rim there.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, EdgeOverflow, InsertError, RollWhy, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with_cx(Proofs::Sample, |cx| boolean(a, b, how, cx))
        .unwrap()
        .body
}

fn body() -> Brep {
    body_seamed(0.0)
}

/// [`body`] with the ball's seam turned `deg` about z, which cuts each junction circle in two
/// at the groove's own seam.
fn body_seamed(deg: f64) -> Brep {
    body_at(Point3::ORIGIN, deg)
}

/// [`body_seamed`], its centre at `c`.
fn body_at(c: Point3, deg: f64) -> Brep {
    let doc = Document::default();
    let at = |z: f64| Frame::new(c + Vec3::Z * z, Vec3::Z, Vec3::X).unwrap();
    let corner = c - Vec3::new(10.0, 10.0, 10.0);
    let cube_at = Frame::new(corner, Vec3::Z, Vec3::X).unwrap();
    let cube = made::block(&cube_at, [mm(20.0); 3], &doc).unwrap().body;
    let cyl = made::cylinder(&at(-11.0), mm(11.0), mm(22.0), &doc)
        .unwrap()
        .body;
    let ring = made::torus(&at(0.0), mm(12.0), mm(5.0), &doc).unwrap().body;
    let (y, x) = scx_num::fmath::sin_cos(deg.to_radians());
    let turned = Frame::new(c, Vec3::Z, Vec3::new(x, y, 0.0)).unwrap();
    let ball = made::sphere(&turned, mm(10.0), &doc).unwrap().body;
    let waist = op(&cube, &cyl, BooleanOp::Intersect);
    op(
        &op(&waist, &ring, BooleanOp::Subtract),
        &ball,
        BooleanOp::Union,
    )
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn full_clean(b: &Brep) {
    let report = with_cx(Proofs::Prove, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
}

/// The upper circle's edges: those on the torus with the sphere (`junction`) or with neither
/// the sphere nor the torus (the rim), above z = 0.
fn upper(b: &Brep, junction: bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let on = |pick: fn(&Surface) -> bool| {
                e.fins()
                    .any(|f| b.face(f.face).is_some_and(|f| pick(f.surface())))
            };
            let ball = on(|s| matches!(s, Surface::Sphere(_)));
            let other = on(|s| !matches!(s, Surface::Sphere(_) | Surface::Torus(_)));
            on(|s| matches!(s, Surface::Torus(_)))
                && (if junction { ball } else { other })
                && e.start().point().z > 0.0
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn round(b: &Brep, edges: Vec<EdgeId>, r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    round_with(b, edges, r, EdgeOverflow::KeepEdges, proofs)
}

fn round_with(
    b: &Brep,
    edges: Vec<EdgeId>,
    r: f64,
    edge_overflow: EdgeOverflow,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(proofs, |cx| {
        let opts = BlendOptions {
            edge_overflow,
            ..BlendOptions::default()
        };
        blend_with(b, &[ask], &opts, cx).map(|x| x.done.body)
    })
}

/// The round of `r` refused as too large, naming a size under `limit` by the fit margin, at the
/// middle of a cube face (`rho`, `z`), where that contact is; asked for, exactly that size
/// builds.
fn assert_names(b: &Brep, r: f64, limit: f64, [rho, z]: [f64; 2], proofs: Proofs) {
    let what = format!("{r} {proofs:?}");
    let e = round(b, upper(b, true), r, proofs).unwrap_err();
    let InsertError::TooLarge {
        fits,
        site: Some(site),
        ..
    } = e
    else {
        panic!("{what}: {e:?}");
    };
    assert!(
        fits < limit && limit - fits < 0.0101,
        "{what}: names {fits}, not {limit}"
    );
    let at = site.at.expect("the bound's point");
    let across = at.x.abs().min(at.y.abs());
    let out = at.x.abs().max(at.y.abs());
    assert!(
        across < 1e-3 && (out - rho).abs() < 1e-3 && (at.z - z).abs() < 1e-3,
        "{what}: at {at:?}"
    );
    let again = round(b, upper(b, true), fits, proofs);
    full_clean(&again.unwrap_or_else(|e| panic!("{what}: at {fits}: {e:?}")));
}

/// Picks of two sizes have no one size to name: the round past the rounded rim keeps its own refusal,
/// which says where it leaves the wall.
#[test]
fn picks_of_two_sizes_keep_the_refusal_past_the_rim() {
    let b = body();
    let b = round(&b, upper(&b, false), 1.0, Proofs::Sample).unwrap();
    let lower = b
        .edges()
        .filter(|e| {
            let on = |pick: fn(&Surface) -> bool| {
                e.fins()
                    .any(|f| b.face(f.face).is_some_and(|f| pick(f.surface())))
            };
            on(|s| matches!(s, Surface::Sphere(_)))
                && on(|s| matches!(s, Surface::Torus(_)))
                && e.start().point().z < 0.0
        })
        .map(scx_brep::Edge::id)
        .collect();
    let ask = |edges, r| BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let asks = [ask(upper(&b, true), 0.7), ask(lower, 0.3)];
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let e = with_cx(proofs, |cx| {
            blend_with(&b, &asks, &BlendOptions::default(), cx).map(|x| x.done.body)
        })
        .unwrap_err();
        assert!(
            matches!(
                e,
                InsertError::Unrolled {
                    why: RollWhy::Concave,
                    ..
                }
            ),
            "{proofs:?}: {e:?}"
        );
    }
}

/// Past `35/34` the rim is kept (the default) and the ball rolls on it where the wall has run
/// out. What it adds, by two quadratures of the exact region (the round's flux and ray slices)
/// that agree to 4e-11. At 1.03 the run on the rim is short, and less is added than by the
/// round rolled past.
#[test]
fn past_the_rim_the_ball_rolls_on_it() {
    let b = body();
    let base = volume(&b);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (r, added) in [
            (1.1, 11.730_144_982),
            (1.25, 15.561_031_532),
            (1.5, 22.969_412_883),
        ] {
            let got = round(&b, upper(&b, true), r, proofs)
                .unwrap_or_else(|e| panic!("{r} {proofs:?}: {e:?}"));
            full_clean(&got);
            assert_rim_stands(&b, &got);
            let v = volume(&got) - base;
            assert!(
                (v - added).abs() < 2e-5,
                "{r} {proofs:?}: adds {v}, not {added}"
            );
        }
    }
    let first = round(&b, upper(&b, true), 1.0295, Proofs::Sample).unwrap();
    full_clean(&first);
    let just = round(&b, upper(&b, true), 1.03, Proofs::Sample).unwrap();
    full_clean(&just);
    let past = round_with(
        &b,
        upper(&b, true),
        1.03,
        EdgeOverflow::RollPast,
        Proofs::Sample,
    );
    let past = past.unwrap();
    full_clean(&past);
    let (just, past) = (volume(&just) - base, volume(&past) - base);
    assert!(just <= past + 1e-6 && past - just < 1e-3, "{just} {past}");
}

/// The cube's top and side faces are untouched: every rim point of `b` above z = 0 is still on
/// an edge of `got`.
fn assert_rim_stands(b: &Brep, got: &Brep) {
    let curves = |b: &Brep| -> Vec<(scx_curve::Curve, scx_num::extent1d::Extent1d)> {
        b.edges()
            .filter_map(|e| match e.shape() {
                scx_brep::EdgeShape::Curve { curve, interval } => Some((curve.clone(), *interval)),
                scx_brep::EdgeShape::Collapsed => None,
            })
            .collect()
    };
    let after = curves(got);
    for e in upper(b, false) {
        let Some(scx_brep::EdgeShape::Curve { curve, interval }) =
            b.edge(e).map(scx_brep::Edge::shape)
        else {
            panic!("a rim edge with no curve");
        };
        for k in 0..=8 {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 8.0;
            let p = curve.point(t);
            let near = after.iter().any(|(c, over)| {
                c.invert_within(p, Some(over), &mut Budget::unlimited(), &Stop::new())
                    .is_ok_and(|f| f.into_foot().distance < 1e-5)
            });
            assert!(near, "the rim is gone at {p:?}");
        }
    }
}

/// With the rim rounded 1 first, the wall ends at that round's contact, at tube angle 120
/// degrees at the cube faces' middles: `q = (9.5, 0, 5 sqrt(3) / 2)`, `|q|^2 = 109`,
/// `n = (1, 0, -sqrt 3) / 2`, `q.n = 1`, so `r = 9 / 18 = 1/2`.
#[test]
fn a_junction_round_past_the_rims_round_names_a_half() {
    let b = body();
    let rim = round(&b, upper(&b, false), 1.0, Proofs::Sample).unwrap();
    let z = 2.5 * 3.0_f64.sqrt();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for r in [0.501, 0.7] {
            assert_names(&rim, r, 0.5, [9.5, z], proofs);
        }
    }
}

/// Rolled past the rim, the round keeps its torus and the cube's faces cut it. What it adds,
/// by quadrature of the exact region (the torus's section turned, each quarter less what lies
/// past the cube's face), to 1e-5; the body without the round is 6545.677824.
#[test]
fn rolled_past_the_rim_the_cube_cuts_the_round() {
    let b = body();
    let base = volume(&b);
    assert!((base - 6_545.677_824).abs() < 1e-4, "{base}");
    for (r, added) in [(1.1, 11.742_317_757), (1.5, 24.179_879_456)] {
        let got = round_with(
            &b,
            upper(&b, true),
            r,
            EdgeOverflow::RollPast,
            Proofs::Sample,
        )
        .unwrap_or_else(|e| panic!("{r}: {e:?}"));
        full_clean(&got);
        let v = volume(&got) - base;
        assert!((v - added).abs() < 5e-5, "{r}: adds {v}, not {added}");
    }
}

/// The ball's seam turned: the junction is several edges on one circle, and the rim's policy is
/// the same under each option (the bodies, so the volumes, are the unturned ones).
#[test]
fn a_split_circle_keeps_the_rims_policy() {
    let b = body_seamed(37.0);
    assert!(upper(&b, true).len() > 1);
    for (keep, added) in [
        (EdgeOverflow::KeepEdges, 11.730_144_982),
        (EdgeOverflow::RollPast, 11.742_317_757),
    ] {
        let got = round_with(&b, upper(&b, true), 1.1, keep, Proofs::Sample)
            .unwrap_or_else(|e| panic!("{keep:?}: {e:?}"));
        full_clean(&got);
        let v = volume(&got) - volume(&b);
        assert!((v - added).abs() < 5e-5, "{keep:?}: adds {v}");
    }
}

/// An edge picked away from the groove (the cube's top edge) does not let the junction's round
/// cross the kept rim.
#[test]
fn a_remote_pick_keeps_the_rims_policy() {
    let b = body();
    let far = b
        .edges()
        .find(|e| {
            let [p, q] = [e.start().point(), e.end().point()];
            (p.z - 10.0).abs() < 1e-9
                && (q.z - 10.0).abs() < 1e-9
                && (p.x - 10.0).abs() < 1e-9
                && (q.x - 10.0).abs() < 1e-9
        })
        .unwrap()
        .id();
    let mut picks = upper(&b, true);
    picks.push(far);
    let e = round(&b, picks, 1.1, Proofs::Sample).unwrap_err();
    assert!(
        matches!(
            e,
            InsertError::TooLarge { .. } | InsertError::Unrolled { .. }
        ),
        "{e:?}"
    );
}

/// The contact reaches the rim's corners, `q = (11, sqrt 24)` in `(rho, z)`, `|q|^2 = 145`,
/// `n = (1, -sqrt 24) / 5`, `q.n = -13/5`: `r = 45 / 25.2 = 25 / 14`. Past it no wall is left
/// at the corners: refused naming that size.
#[test]
fn past_the_rims_corners_names_25_14() {
    let b = body();
    for how in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
        let e = round_with(&b, upper(&b, true), 1.8, how, Proofs::Sample).unwrap_err();
        let InsertError::TooLarge { fits, .. } = e else {
            panic!("{how:?}: {e:?}");
        };
        let limit = 25.0 / 14.0;
        assert!(
            fits < limit && limit - fits < 0.0101,
            "{how:?}: {fits}, not {limit}"
        );
        let again = round_with(&b, upper(&b, true), fits, how, Proofs::Sample);
        full_clean(&again.unwrap_or_else(|e| panic!("{how:?} at {fits}: {e:?}")));
    }
}

/// A groove's round asked with the round of a plate's edge, wider than the plate is thick, whose
/// far edge the option decides when it is asked alone. Asked with another edge the plate is
/// rolled past, as any such request is: the groove's rim is no reason to keep the plate's edge,
/// nor is the plate one to cross the rim. The plate is 3 thick, its edge 10 long, `r` 4; with
/// `Q(u) = int_0^u sqrt(16 - w^2) dw`, the section taken is `4 xc - Q(xc)`, `xc = sqrt 15`,
/// where the bottom edge is kept, and `12 - (Q(4) - Q(1))` rolled past.
#[test]
fn a_groove_pick_leaves_another_chains_edge_to_its_own_rule() {
    let doc = Document::default();
    let at = Frame::new(Point3::new(100.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let plate = made::block(&at, [10.0, 20.0, 3.0].map(mm), &doc)
        .unwrap()
        .body;
    let b = op(&body(), &plate, BooleanOp::Union);
    let edge: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            [e.start().point(), e.end().point()]
                .iter()
                .all(|p| p.x > 50.0 && p.y.abs() < 1e-9 && (p.z - 3.0).abs() < 1e-9)
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edge.len(), 1);
    let base = volume(&b);
    let r = 4.0_f64;
    let q = |u: f64| 0.5 * (u * (r * r - u * u).sqrt() + r * r * scx_num::fmath::asin(u / r));
    let xc = 15.0_f64.sqrt();
    let (keeps, past) = (10.0 * (r * xc - q(xc)), 10.0 * (12.0 - (q(r) - q(1.0))));
    let alone = |how| base - volume(&round_with(&b, edge.clone(), r, how, Proofs::Sample).unwrap());
    let (kept, rolled) = (
        alone(EdgeOverflow::KeepEdges),
        alone(EdgeOverflow::RollPast),
    );
    assert!((kept - keeps).abs() < 1e-5, "{kept}, not {keeps}");
    assert!((rolled - past).abs() < 1e-5, "{rolled}, not {past}");
    assert!((keeps - past).abs() > 0.1);
    let ask = |edges, r| BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let both = |groove: f64| {
        let asks = [ask(upper(&b, true), groove), ask(edge.clone(), r)];
        with_cx(Proofs::Sample, |cx| {
            blend_with(&b, &asks, &BlendOptions::default(), cx).map(|x| x.done.body)
        })
    };
    let got = both(1.0).unwrap();
    full_clean(&got);
    let v = volume(&got) - base;
    assert!((v - 9.465_827 + past).abs() < 2e-5, "adds {v}");
    // past the groove's rim beside another kind of chain: refused, never crossed
    let e = both(1.1).unwrap_err();
    assert!(
        matches!(
            e,
            InsertError::Unrolled { .. } | InsertError::TooLarge { .. }
        ),
        "{e:?}"
    );
}

/// The body with only one of the cube's four upper flat sides a NURBS face, on its plane; the
/// ball, the groove and the rest as made.
fn one_nurbs_flat() -> Brep {
    let b = body();
    let side: Vec<_> = b
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.uses().all(|u| {
                    let e = u.edge();
                    [e.start(), e.end()]
                        .iter()
                        .all(|v| (v.point().x - 10.0).abs() < 1e-6 && v.point().z > 0.0)
                })
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(side.len(), 1);
    let twin = scx_bodyq::nurbs_twin_of(&b, &side).unwrap();
    assert_eq!(twin.rewritten.len(), 1);
    twin.body
}

/// Only a flat side is a NURBS face. Read as its plane where the operation promotes geometry:
/// the body of the plane sides. With promotion disabled it is no flat, so the rim there is not
/// rolled on: the round past it is refused, in either proof mode.
#[test]
fn a_nurbs_flat_is_rolled_on_only_where_geometry_is_promoted() {
    let b = one_nurbs_flat();
    let base = volume(&b);
    let ask = |r| BlendAsk {
        edges: upper(&b, true),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let at = |disabled: bool, r: f64| {
            let doc = Document::default();
            let settings = Settings::new()
                .with_proofs(proofs)
                .with_geometry_promotion_disabled(disabled);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            blend_with(&b, &[ask(r)], &BlendOptions::default(), &mut cx).map(|x| x.done.body)
        };
        let got = at(false, 1.1).unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
        full_clean(&got);
        let v = volume(&got) - base;
        assert!((v - 11.730_144_982).abs() < 5e-5, "{proofs:?}: adds {v}");
        let e = at(true, 1.1).unwrap_err();
        assert!(
            matches!(
                e,
                InsertError::TooLarge { .. }
                    | InsertError::Unrolled {
                        why: RollWhy::Concave,
                        ..
                    }
            ),
            "{proofs:?}: {e:?}"
        );
    }
}

/// A budget spent anywhere in the round past the rim, the fits of its definition included, is
/// answered as spent: never as a shape that does not build, nor as a size too large.
#[test]
fn a_spent_budget_past_the_rim_is_said_so() {
    let b = body();
    let ask = [BlendAsk {
        edges: upper(&b, true),
        size: Size::Radius(mm(1.1)),
        section: Section::Circle,
    }];
    let doc = Document::default();
    let run = |limit: Option<u64>| {
        let settings = match limit {
            Some(l) => Settings::new().with_budget(l),
            None => Settings::new(),
        };
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend_with(&b, &ask, &BlendOptions::default(), &mut cx).map(|x| x.done.report.work)
    };
    let whole = run(None).unwrap();
    let mut spent = 0;
    for k in 0..48 {
        match run(Some(whole * k / 48)) {
            Ok(_) => {}
            // in the plan, a trace or the round itself, each under its own name
            Err(e) if e.kind() == scx_num::error::ErrorKind::Exhausted => spent += 1,
            Err(e) => panic!("{k}/48 of {whole}: {e:?}"),
        }
    }
    assert!(spent > 24, "{spent} of 48 ran out");
}

/// The whole part made far from the origin: the same round.
#[test]
fn a_part_far_from_the_origin_is_rounded_the_same() {
    let c = Point3::new(1_000.0, -2_000.0, 300.0);
    let b = body_at(c, 0.0);
    let edges: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let on = |pick: fn(&Surface) -> bool| {
                e.fins()
                    .any(|f| b.face(f.face).is_some_and(|f| pick(f.surface())))
            };
            on(|s| matches!(s, Surface::Sphere(_)))
                && on(|s| matches!(s, Surface::Torus(_)))
                && e.start().point().z > c.z
        })
        .map(scx_brep::Edge::id)
        .collect();
    let got = round(&b, edges, 1.5, Proofs::Sample).unwrap();
    full_clean(&got);
    let v = volume(&got) - volume(&b);
    assert!((v - 22.969_412_883).abs() < 5e-5, "adds {v}");
}

/// Every face a NURBS one, on its own shape, the operation promoting geometry: the volumes of
/// the body as made, under both options. (The case lab's twins run with promotion disabled,
/// where the flat sides are not read as planes and the round is refused.)
#[test]
fn a_part_all_of_nurbs_faces_is_rounded_the_same() {
    let b = body();
    let edges = upper(&b, true);
    let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    let base = volume(&twin);
    for (how, r, added) in [
        (EdgeOverflow::KeepEdges, 1.1, 11.730_144_982),
        (EdgeOverflow::KeepEdges, 1.5, 22.969_412_883),
        (EdgeOverflow::RollPast, 1.1, 11.742_317_757),
        (EdgeOverflow::RollPast, 1.5, 24.179_879_456),
    ] {
        let got = round_with(&twin, edges.clone(), r, how, Proofs::Sample)
            .unwrap_or_else(|e| panic!("{how:?} {r}: {e:?}"));
        full_clean(&got);
        let v = volume(&got) - base;
        assert!((v - added).abs() < 1e-4, "{how:?} {r}: adds {v}");
    }
}
