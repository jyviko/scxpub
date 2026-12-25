// Written for solidcorex. Apache-2.0.
//! A dome on a net that ends at its rim, its pole one point by rounding only (row `PF8809`): it is taken for
//! its sphere with the pole made a point where all of the face is on the net, and keeps the net where its trim
//! runs past the net's end by more than a rounding: what the net's proofs say, they say up to that end.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, Repair, boolean, with_analytics_repaired};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId, UseGeom};
use scx_check::Scope;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, sphere};

/// The upper half of a ball of radius 5, its round face, and the least latitude its uses' curves have.
fn dome() -> (Brep, FaceId, f64) {
    let doc = Document::default();
    let mm = Length::from_mm;
    let at = |x: f64, z: f64| Frame::new(Point3::new(x, x, z), Vec3::Z, Vec3::X).unwrap();
    let ball = sphere(&at(0.0, 0.0), mm(5.0), &doc).unwrap().body;
    let over = block(&at(-9.0, 0.0), [18.0, 18.0, 9.0].map(mm), &doc)
        .unwrap()
        .body;
    let settings = Settings::new();
    let (mut s, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut s, &stop, &NoTrace);
    let half = boolean(&ball, &over, BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let round = half
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap();
    let low = round
        .uses()
        .flat_map(|u| match u.geom() {
            UseGeom::Pcurve { curve, interval } => (0..=64)
                .map(|i| {
                    curve
                        .point(interval.min() + interval.length() * f64::from(i) / 64.0)
                        .y
                })
                .collect::<Vec<_>>(),
            UseGeom::Point(p) => vec![p.y],
        })
        .fold(f64::INFINITY, f64::min);
    let id = round.id();
    (half, id, low)
}

/// `b` with `face` on its sphere's net from the latitude `from` to the pole.
fn on_net(b: &Brep, face: FaceId, from: f64) -> Brep {
    let over = Extent2d::from_bounds(0.0, from, 1.0, 1.0).unwrap();
    let net = b.face(face).unwrap().surface().to_nurbs(&over).unwrap();
    let mut draft = b.edit();
    draft
        .edit_face(face, |r| r.surface = Surface::Nurbs(Arc::new(net)))
        .unwrap();
    draft.finish(&Document::default()).unwrap().0
}

/// The repairs the reading of `b` made, and whether `face` is on a sphere after it.
fn read(b: &Brep, face: FaceId) -> (Vec<(FaceId, Repair)>, bool) {
    let (doc, stop) = (Document::default(), Stop::new());
    let budget = &mut Budget::unlimited();
    match with_analytics_repaired(b, &doc, Proofs::Prove, budget, &stop).unwrap() {
        None => (Vec::new(), false),
        Some((made, repairs)) => {
            let on = matches!(made.face(face).unwrap().surface(), Surface::Sphere(_));
            (repairs, on)
        }
    }
}

#[test]
fn a_dome_whose_box_alone_is_past_its_net_s_end_is_put_on_its_sphere() {
    let (half, face, low) = dome();
    let b = on_net(&half, face, low);
    // the case: a use's enclosure is past the end, its curve is not
    let past = |u: scx_brep::Use<'_>| match u.geom() {
        UseGeom::Pcurve { curve, interval } => {
            curve.enclose_over(interval.min(), interval.max()).y.lo < low
        }
        UseGeom::Point(_) => false,
    };
    assert!(b.face(face).unwrap().uses().any(past));
    let (repairs, on) = read(&b, face);
    assert!(on);
    assert!(matches!(repairs[..], [(f, r)] if f == face && r.within < 1e-9));
}

#[test]
fn a_dome_whose_trim_runs_past_its_net_s_end_keeps_the_net() {
    let (half, face, low) = dome();
    // a parameter is under 16 mm here: the rim is up to 1.6e-8 mm past the end, which the check allows
    for past in [1e-9, 1e-12] {
        let b = on_net(&half, face, low + past);
        let doc = Document::default();
        let settings = Settings::new();
        let (mut s, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut s, &stop, &NoTrace);
        assert!(scx_check::check(&b, cx, Scope::Full).unwrap().is_clean());
        assert_eq!(read(&b, face), (Vec::new(), false), "{past}");
    }
}
