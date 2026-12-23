// Written for solidcorex. Apache-2.0.
//! Row `PF6609` on a cylinder: a square post, 6 mm, standing out of a cylinder of radius 12 that
//! lies along x, upright and leaning 0.2 rad across it. Its uprights and the junction are rounded
//! 1 in one blend, on the analytic body and on its NURBS twin with geometry promotion disabled:
//! the ball rolls round each upright's round, against the cylinder.
//!
//! Truth: the uprights rounded first, the junction's ball rolled round them. The ball's centre
//! is where the post moved out by 1 meets the cylinder of radius 13; the volume is the flux of the
//! height along the post through its top, the cylinder inside the contact trace and the canal, by
//! Gauss-Legendre in both directions (12 and 20 points a quarter piece agree to 1e-13 of it).
//! Beside it, the ball itself: at every point read on the junction's rounds the ball of radius 1
//! touches the cylinder and the rounded post.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, EdgeId, EdgeShape, Face};
use scx_check::{Scope, Undecided};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::SsiError;
use scx_surface::blend::Section;

/// The cylinder's radius, its axis along x at this height.
const RHO: f64 = 12.0;
const AXIS: f64 = -9.0;
/// Half the post's side, and its top along itself over the origin.
const H: f64 = 3.0;
const TOP: f64 = 14.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, promotes: bool, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(!promotes),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The post's own axes for a lean of `t` toward +y.
fn axes(t: f64) -> [Vec3; 3] {
    let (sn, cs) = fmath::sin_cos(t);
    [Vec3::X, Vec3::new(0.0, cs, -sn), Vec3::new(0.0, sn, cs)]
}

/// `p` in the post's own axes.
fn own(p: Point3, t: f64) -> [f64; 3] {
    axes(t).map(|d| p.to_vec().dot(d))
}

fn joined(t: f64, proofs: Proofs) -> Brep {
    with_cx(proofs, true, |cx| {
        let f = Frame::new(Point3::new(-15.0, 0.0, AXIS), Vec3::X, Vec3::Y).unwrap();
        let log = cylinder(&f, mm(RHO), mm(30.0), cx).unwrap().body;
        let [x, y, z] = axes(t);
        let foot = Point3::new(0.0, 0.0, 0.0) + x * -H + y * -H + z * -2.0;
        let f = Frame::new(foot, z, x).unwrap();
        let post = block(&f, [mm(2.0 * H), mm(2.0 * H), mm(TOP + 2.0)], cx)
            .unwrap()
            .body;
        boolean(&log, &post, BooleanOp::Union, cx).unwrap().body
    })
}

fn points(e: Edge<'_>) -> Vec<Point3> {
    match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=8)
            .map(|i| curve.point(interval.evaluate(f64::from(i) / 8.0)))
            .collect(),
        EdgeShape::Collapsed => Vec::new(),
    }
}

fn rim(f: Face<'_>) -> Vec<Point3> {
    f.uses().flat_map(|u| points(u.edge())).collect()
}

/// Distance to the cylinder.
fn off_log(p: Point3) -> f64 {
    fmath::hypot(p.y, p.z - AXIS) - RHO
}

/// Distance to the post with its uprights rounded 1.
fn off_post(p: Point3, t: f64) -> f64 {
    let [x, y, _] = own(p, t);
    let (a, b) = (x.abs() - H + 1.0, y.abs() - H + 1.0);
    fmath::hypot(a.max(0.0), b.max(0.0)) + a.max(b).min(0.0) - 1.0
}

/// The uprights and the junction's edges.
fn edges(body: &Brep, t: f64) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let faces: Vec<_> = e.fins().map(|f| f.face).collect();
            let ps = points(*e);
            faces.len() == 2
                && faces[0] != faces[1]
                && !ps.is_empty()
                && ps.iter().all(|&p| {
                    let [x, y, _] = own(p, t);
                    x.abs() < H + 1e-6 && y.abs() < H + 1e-6 && off_log(p) > -1e-6
                })
                && !ps.iter().all(|&p| own(p, t)[2] > TOP - 1e-6)
        })
        .map(Edge::id)
        .collect()
}

/// The junction's rounds have the asked ball at every point read; how many were read.
fn balls(out: &Brep, t: f64, what: &str) -> usize {
    let mut read = 0;
    for f in out.faces() {
        let (s, pts) = (f.surface(), rim(f));
        let on = |g: &dyn Fn(Point3) -> f64| pts.iter().all(|&p| g(p).abs() < 1e-4);
        if on(&off_log)
            || on(&|p| off_post(p, t))
            || pts
                .iter()
                .any(|&p| !(-1e-3..1.5).contains(&off_log(p)) || off_post(p, t) > 1.5)
        {
            continue;
        }
        for p in pts {
            let uv = s
                .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .into_foot()
                .at;
            let (p, m) = (
                s.point(uv),
                s.normal(uv, [Approach::Above; 2]).unwrap().as_vec(),
            );
            let miss = [p + m, p - m]
                .map(|c| (off_log(c) - 1.0).abs().max((off_post(c, t) - 1.0).abs()))
                .into_iter()
                .fold(f64::INFINITY, f64::min);
            assert!(miss < 1e-5, "{what}: {p:?}: the ball is {miss:e} off");
            read += 1;
        }
    }
    read
}

/// The pairs the check leaves undecided on the twin under `Prove` (row `PF6275`), held to what
/// is known of them: each is an upright's round and the corner's round rolled along it, tangent
/// all along the rail they share, and the intersector stopped on that rail at a cell under
/// the resolution it neither parts nor proves free of a crossing. No more than two, each at a
/// corner of its own. A later proof may clear any of them; no other pair may be left.
fn only_known(out: &Brep, undecided: &[Undecided], t: f64, what: &str) {
    assert!(undecided.len() <= 2, "{what}: {undecided:?}");
    let mut seen: Vec<[bool; 2]> = Vec::new();
    for u in undecided {
        let Undecided::SsiRefused {
            a,
            b,
            cause: SsiError::Unresolved { at, size },
        } = u
        else {
            panic!("{what}: {u:?}");
        };
        let upright = |f: Face<'_>| {
            rim(f).iter().all(|&p| {
                let [x, y, _] = own(p, t);
                off_post(p, t).abs() < 1e-4 && x.abs() > H - 1.0 - 1e-4 && y.abs() > H - 1.0 - 1e-4
            })
        };
        let faces = [*a, *b].map(|f| out.face(f).unwrap());
        let (round, corner) = match faces.map(upright) {
            [true, false] => (faces[0], faces[1]),
            [false, true] => (faces[1], faces[0]),
            _ => panic!("{what}: no upright's round with another face: {u:?}"),
        };
        // the corner's round: between the cylinder and the upright's round, on neither, and
        // about that corner alone (its sections stand square to the ball's path, so they lean a
        // little past the upright's axis)
        let rims = rim(corner);
        assert!(
            rims.iter().all(|&p| {
                let [x, y, _] = own(p, t);
                off_log(p) < 1.0 + 1e-4
                    && off_post(p, t) < 1.0 + 1e-4
                    && x.abs() > H - 1.5
                    && y.abs() > H - 1.5
            }) && rims.iter().any(|&p| off_post(p, t) > 1e-2),
            "{what}: {u:?}"
        );
        // on the rail they share
        let near = round
            .uses()
            .filter(|u| corner.uses().any(|w| w.edge().id() == u.edge().id()))
            .filter_map(|u| match u.edge().shape() {
                EdgeShape::Curve { curve, interval } => Some(
                    (0..=20_000)
                        .map(|i| {
                            let q = curve.point(interval.evaluate(f64::from(i) / 20_000.0));
                            (q - *at).length()
                        })
                        .fold(f64::INFINITY, f64::min),
                ),
                EdgeShape::Collapsed => None,
            })
            .fold(f64::INFINITY, f64::min);
        assert!(near < 1e-4, "{what}: {near:e} off the rail: {u:?}");
        assert!(size.mm() < 1e-5, "{what}: {u:?}");
        let [x, y, _] = own(*at, t);
        let quarter = [x > 0.0, y > 0.0];
        assert!(!seen.contains(&quarter), "{what}: {undecided:?}");
        seen.push(quarter);
    }
}

fn rolled(t: f64, truth: f64) {
    for net in [false, true] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("lean {t} net {net} {proofs:?}");
            let mut body = joined(t, proofs);
            if net {
                body = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
            }
            let picked = edges(&body, t);
            assert!(picked.len() >= 8, "{what}: {}", picked.len());
            let asks = [BlendAsk {
                edges: picked,
                size: Size::Radius(mm(1.0)),
                section: Section::Circle,
            }];
            let (out, found) = with_cx(proofs, !net, |cx| {
                let out = blend_with(&body, &asks, &BlendOptions::default(), cx)
                    .unwrap_or_else(|e| panic!("{what}: {e}"))
                    .done
                    .body;
                let found = scx_check::check(&out, cx, Scope::Full).unwrap();
                (out, found)
            });
            assert!(found.list.is_empty(), "{what}: {found:?}");
            if net && matches!(proofs, Proofs::Prove) {
                only_known(&out, &found.undecided, t, &what);
            } else {
                assert!(found.undecided.is_empty(), "{what}: {:?}", found.undecided);
            }
            let v = volume(
                &out,
                RelAccuracy::new(1e-12).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            let within = if net { 1e-9 } else { 1e-10 } * truth;
            assert!((v - truth).abs() < within, "{what}: {v} vs {truth}");
            let read = balls(&out, t, &what);
            assert!(read > 100, "{what}: {read} read");
        }
    }
}

#[test]
fn an_upright_post_on_a_cylinder_rolls_its_ball() {
    rolled(0.0, 13_966.137_602_516_93);
}

#[test]
fn a_leaning_post_on_a_cylinder_rolls_its_ball() {
    rolled(0.2, 13_964.781_877_670_3);
}
