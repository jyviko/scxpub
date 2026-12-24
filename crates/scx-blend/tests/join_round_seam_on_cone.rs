// Written for solidcorex. Apache-2.0.
//! Row PF4403: a round's rail on an earlier round reaching that round's G1 seam onto a cone
//! short of a smooth joint (SolidCraft's df345a96e22f and f3e81be6ead7 fillets). A cylinder
//! (radius 22.5, z 7.5 to 30) on a 45 degree cone frustum (z 0 to 7.5) with a dovetail bar
//! along +x (y +-4.67 at z 0 widening to +-9 at z 7.5, to x 121) welded on, the two
//! hyperbolas where the bar's sides meet the cone rounded first. The bottom loop of cone,
//! rounds and bar is then rounded at radius 2 (Mitre at the bar's end). At each joint of
//! the bottom round on a side round and on the cone, the bottom round's rail on the side
//! round leaves it across its G1 seam onto the cone 7.7e-3 short of the joint: the pin's
//! rail crossing of the side edge (`SM_FV_RAIL_X_EDGEUSE`), where the first blend's ball is
//! the second's. The seam's analytic face across (the cone) has a double root there and the
//! side round's net no fence; the edge's pcurve on the net is an iso line, which the rail's
//! foot crosses. Truth: the pin's volumes on the same body. The pin joins the two links on
//! one section there (15 faces); scx rolls a 7.7e-3 piece on between them (17 faces), row
//! PF4540.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Turn, revolve};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::{NetFit, Section};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn mid(b: &Brep, e: EdgeId) -> Point3 {
    match b.edge(e).unwrap().shape() {
        EdgeShape::Curve { curve, interval } => curve.point(interval.mid()),
        EdgeShape::Collapsed => Point3::new(f64::NAN, f64::NAN, f64::NAN),
    }
}

/// The cylinder on its frustum with the dovetail bar to `x = end`, its two hyperbolas on the
/// cone rounded at 13.
fn body(end: f64) -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let pts = [
        p(0.0, 0.0),
        p(15.0, 0.0),
        p(22.5, 7.5),
        p(22.5, 30.0),
        p(0.0, 30.0),
    ];
    let segs = (0..pts.len())
        .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
        .collect();
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    let axis = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let turned = revolve(&region, &axis, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    // the bar: its sides lean 30 degrees out from the vertical
    let (low, high) = (9.0 - 7.5 / 3f64.sqrt(), 9.0);
    let q = Point3::new;
    let corners = [
        q(0.0, -low, 0.0),
        q(end, -low, 0.0),
        q(end, low, 0.0),
        q(0.0, low, 0.0),
        q(0.0, -high, 7.5),
        q(end, -high, 7.5),
        q(end, high, 7.5),
        q(0.0, high, 7.5),
    ];
    let rings = [
        vec![3, 2, 1, 0],
        vec![4, 5, 6, 7],
        vec![0, 1, 5, 4],
        vec![1, 2, 6, 5],
        vec![2, 3, 7, 6],
        vec![3, 0, 4, 7],
    ];
    let mut body = with_cx(|cx| {
        let bar = scx_make::polyhedron(&corners, &rings, cx).unwrap().body;
        boolean(&turned, &bar, BooleanOp::Union, cx).unwrap().body
    });
    // the hyperbolas: their middles on the cone and on a side of the bar
    for sign in [-1.0, 1.0] {
        let edge = body
            .edges()
            .map(scx_brep::Edge::id)
            .find(|&e| {
                let m = mid(&body, e);
                let on_cone = ((m.x * m.x + m.y * m.y).sqrt() - (15.0 + m.z)).abs() < 1e-6;
                m.y * sign > 0.0 && m.z > 1e-6 && m.z < 7.5 - 1e-6 && on_cone
            })
            .unwrap();
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Radius(Length::from_mm(13.0)),
            section: Section::Circle,
        };
        let opts = BlendOptions {
            fit: NetFit::Exact,
            ..BlendOptions::default()
        };
        body = with_cx(|cx| blend_with(&body, &[ask], &opts, cx))
            .unwrap()
            .done
            .body;
    }
    body
}

/// The bottom loop's edges but the bar's end: the cone's circle, the side rounds' bottoms
/// and the bar's sides, in the order SolidCraft asked them.
fn bottom_loop(b: &Brep) -> Vec<EdgeId> {
    let at = |want: &dyn Fn(Point3) -> bool| {
        b.edges()
            .map(scx_brep::Edge::id)
            .find(|&e| want(mid(b, e)))
            .unwrap()
    };
    let flat = |m: Point3| m.z.abs() < 1e-6;
    let circle = |m: Point3| flat(m) && ((m.x * m.x + m.y * m.y).sqrt() - 15.0).abs() < 1e-6;
    let round = |m: Point3, s: f64| flat(m) && m.y * s > 4.68 && m.x > 0.0 && !circle(m);
    let side = |m: Point3, s: f64| flat(m) && (m.y * s - 4.669_872_981).abs() < 1e-6;
    vec![
        at(&circle),
        at(&|m| round(m, 1.0)),
        at(&|m| round(m, -1.0)),
        at(&|m| side(m, 1.0)),
        at(&|m| side(m, -1.0)),
    ]
}

/// SolidCraft's df345a96e22f (bar to 121) and f3e81be6ead7 (bar to 110): the bottom loop
/// rounded at radius 2, mitred, builds at the pin's volumes, under Prove and Sample. Before
/// row PF4403 it refused `Rib` at the joint of the side round's link and the cone's.
#[test]
fn a_rail_over_a_side_rounds_seam_onto_the_cone_is_read_on_the_nets_iso_line() {
    // the pin's operand and result volumes (pin 22ba5d37ce: [10,22,14] -> [15,33,20], valid)
    for (end, pin_before, pin_after) in [
        (121.0, 54757.619077845, 54705.715523786),
        (110.0, 53629.854556906, 53582.681134283),
    ] {
        let body = body(end);
        let before = vol(&body);
        assert!(
            (before - pin_before).abs() < 1e-6,
            "{end}: operand {before}"
        );
        assert_eq!(body.faces().count(), 10, "{end}");
        let asks = [BlendAsk {
            edges: bottom_loop(&body),
            size: Size::Radius(Length::from_mm(2.0)),
            section: Section::Circle,
        }];
        // SolidCraft's options: an exact net, mitred
        let opts = BlendOptions {
            turn: TurnChoice::Mitre,
            fit: NetFit::Exact,
            ..BlendOptions::default()
        };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let out = blend_with(&body, &asks, &opts, &mut cx)
                .unwrap_or_else(|e| panic!("{end} {proofs:?}: {e:?}"))
                .done
                .body;
            // A gap, not asserted: the Full check finds nothing wrong but leaves the short
            // roll-on pieces' pairs at the joints undecided (`SsiRefused` `Unresolved`); the
            // pin's one section there (row PF4540) has no such piece. Its 15 faces to scx's 17.
            let found = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
            assert!(found.list.is_empty(), "{end} {proofs:?}: {:?}", found.list);
            assert_eq!(found.class, Class::Solid, "{end} {proofs:?}");
            assert_eq!(out.faces().count(), 17, "{end} {proofs:?}");
            let after = vol(&out);
            assert!(
                (after - pin_after).abs() < 1e-6,
                "{end} {proofs:?}: result {after}"
            );
        }
    }
}
