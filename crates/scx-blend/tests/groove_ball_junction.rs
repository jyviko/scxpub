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

use scx_blend::{BlendAsk, BlendOptions, InsertError, RollWhy, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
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
    let doc = Document::default();
    let at = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let cube_at = Frame::new(Point3::new(-10.0, -10.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let cube = made::block(&cube_at, [mm(20.0); 3], &doc).unwrap().body;
    let cyl = made::cylinder(&at(-11.0), mm(11.0), mm(22.0), &doc)
        .unwrap()
        .body;
    let ring = made::torus(&at(0.0), mm(12.0), mm(5.0), &doc).unwrap().body;
    let ball = made::sphere(&at(0.0), mm(10.0), &doc).unwrap().body;
    let waist = op(&cube, &cyl, BooleanOp::Intersect);
    op(
        &op(&waist, &ring, BooleanOp::Subtract),
        &ball,
        BooleanOp::Union,
    )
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
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(proofs, |cx| {
        blend_with(b, &[ask], &BlendOptions::default(), cx).map(|x| x.done.body)
    })
}

fn full_clean(b: &Brep) {
    let report = with_cx(Proofs::Prove, |cx| {
        scx_check::check(b, cx, scx_check::Scope::Full)
    })
    .unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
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

/// Picks of two sizes have no one size to name: the round past the rim keeps its own refusal,
/// which says where it leaves the wall.
#[test]
fn picks_of_two_sizes_keep_the_refusal_past_the_rim() {
    let b = body();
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
    let asks = [ask(upper(&b, true), 1.1), ask(lower, 0.5)];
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

#[test]
fn a_junction_round_past_the_rim_names_35_34() {
    let b = body();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for r in [1.03, 1.1, 1.5] {
            assert_names(&b, r, 35.0 / 34.0, [10.0, 21.0_f64.sqrt()], proofs);
        }
    }
    assert!(round(&b, upper(&b, true), 1.0294, Proofs::Sample).is_ok());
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
