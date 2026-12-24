// Written for solidcorex. Apache-2.0.
//! PF7300: a long wall leaning a hair over a block's top touches it, to the resolution, over a
//! part of its length only. The Boolean builds the two as standing apart, which is right to the
//! resolution, and says the contact it did not join.
//!
//! Truth in closed form: the block's top is `y = 0` and the wall's lowest ruling stands
//! `gap + tilt z` over it, so the two are within the resolution `R` where `gap + tilt z <= R`, and
//! nowhere else. A valley `y = x^2` over `|x| <= 1`, closed by the line over it, has the area
//! 4/3, a rod of radius 2 the area `4 pi`; the block apart, a union's volume is the sum.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp
)]

use core::f64::consts::PI;

use scx_bodyq::twin::nurbs_twin;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Entity};
use scx_make::{Span, extrude};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::{block, cylinder};

const LONG: f64 = 1000.0;
/// The resolution.
const R: f64 = 1e-5;

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The frame at the wall's low end, its axis leaning by `tilt` in `y`.
fn leaning(y: f64, tilt: f64) -> Frame {
    let axis = Vec3::new(0.0, tilt, 1.0);
    Frame::new(Point3::new(0.0, y, 0.0), axis, Vec3::X).unwrap()
}

/// The solid over the valley `y = x^2 + gap`, its wall a net.
fn valley(gap: f64, tilt: f64) -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y + gap);
    // the parabola through (-1, 1), (0, 0) and (1, 1) as a cubic
    let wall = Segment::Cubic {
        start: p(-1.0, 1.0),
        c1: p(-1.0 / 3.0, -1.0 / 3.0),
        c2: p(1.0 / 3.0, -1.0 / 3.0),
        end: p(1.0, 1.0),
    };
    let lid = Segment::line(p(1.0, 1.0), p(-1.0, 1.0));
    let region = Region::new(vec![wall, lid], vec![], Document::default().resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(LONG));
    let made = under(Proofs::Prove, |cx| {
        extrude(&region, &leaning(0.0, tilt), span, cx)
    });
    made.unwrap().body
}

/// The rod of radius 2.
fn rod(gap: f64, tilt: f64) -> Brep {
    let (r, h) = (Length::from_mm(2.0), Length::from_mm(LONG));
    cylinder(&leaning(gap + 2.0, tilt), r, h, &Document::default())
        .unwrap()
        .body
}

/// The block under `y = 0`, 6 wide and 1 deep, from `z0` to `z1`.
fn base([z0, z1]: [f64; 2]) -> Brep {
    let at = Frame::new(Point3::new(-3.0, -1.0, z0), Vec3::Z, Vec3::X).unwrap();
    let size = [6.0, 1.0, z1 - z0].map(Length::from_mm);
    block(&at, size, &Document::default()).unwrap().body
}

fn volume(b: &Brep) -> f64 {
    let (acc, stop) = (RelAccuracy::new(1e-12).unwrap(), Stop::new());
    let v = scx_mass::volume(b, acc, &mut Scratch::new(), &mut Budget::unlimited(), &stop);
    v.unwrap().value
}

/// Every union and difference of the block `z` and the wall, in both orders and modes, each body on
/// its own surfaces and on nets: the volumes are those of solids apart, and the contact is said
/// once where `near` (the `z` between which it is) says there is one, else not at all.
fn said(gap: f64, tilt: f64, z: [f64; 2], near: Option<[f64; 2]>) {
    let blocks = 6.0 * (z[1] - z[0]);
    let twin = |b: &Brep| nurbs_twin(b, &[]).unwrap().body;
    for (kind, wall, walls) in [
        ("valley", valley(gap, tilt), LONG * 4.0 / 3.0),
        ("rod", rod(gap, tilt), LONG * 4.0 * PI),
    ] {
        let own = [base(z), wall];
        let nets = own.each_ref().map(twin);
        for (on, [b, w]) in [("own", &own), ("nets", &nets)] {
            for (name, x, y, op, want) in [
                ("block + wall", b, w, BooleanOp::Union, blocks + walls),
                ("wall + block", w, b, BooleanOp::Union, blocks + walls),
                ("block - wall", b, w, BooleanOp::Subtract, blocks),
                ("wall - block", w, b, BooleanOp::Subtract, walls),
            ] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let what = format!("{kind} on {on}, {name}, {proofs:?}, gap {gap} tilt {tilt}");
                    let done = under(proofs, |cx| boolean(x, y, op, cx))
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    let v = volume(&done.body);
                    assert!((v - want).abs() < 1e-9 * want, "{what}: {v}, not {want}");
                    let mut told = 0;
                    for w in &done.report.warnings {
                        let WarningKind::TouchNotJoined {
                            at,
                            gap: off,
                            bound,
                            proved,
                        } = w.kind
                        else {
                            continue;
                        };
                        told += 1;
                        let at = at.map(|x| x.mm());
                        let [z0, z1] = near.unwrap_or_else(|| panic!("{what}: said at {at:?}"));
                        assert!(proved, "{what}: {w:?}");
                        assert!(z0 <= at[2] && at[2] <= z1, "{what}: {at:?}");
                        // the place is on the wall, its height over the top the distance said
                        let (off, bound) = (off.mm(), bound.mm());
                        assert!(
                            (off - at[1].abs()).abs() <= bound,
                            "{what}: {off} at {at:?}"
                        );
                        assert!(off + bound <= R && bound < 1e-8, "{what}: {off} +- {bound}");
                        let low = gap + tilt * at[2];
                        assert!(at[1] >= low - 1e-9, "{what}: {at:?} under {low}");
                        assert!(
                            matches!(w.entity, Entity::Face(f) if done.body.face(f).is_some()),
                            "{what}: {w:?}"
                        );
                    }
                    assert_eq!(told, usize::from(near.is_some()), "{what}");
                }
            }
        }
    }
}

const WHOLE: [f64; 2] = [-1.0, LONG + 1.0];

/// Low at its near end, from touching to nearly the resolution off, and low at its far end.
#[test]
fn a_wall_leaning_off_a_block_says_the_touch_it_does_not_join() {
    said(0.0, 3e-8, WHOLE, Some([0.0, R / 3e-8]));
    said(5e-6, 3e-8, WHOLE, Some([0.0, 5e-6 / 3e-8]));
    said(9e-6, 1e-8, WHOLE, Some([0.0, 1e-6 / 1e-8]));
    said(3e-5, -3e-8, WHOLE, Some([2e-5 / 3e-8, LONG]));
}

/// Only where both faces are: a block from 300 on holds the contact's last 33, and one from 400
/// on none of it.
#[test]
fn the_touch_is_said_only_where_both_faces_are() {
    said(0.0, 3e-8, [300.0, LONG + 1.0], Some([300.0, R / 3e-8]));
    said(0.0, 3e-8, [400.0, LONG + 1.0], None);
}

/// Nothing is said of a wall more than the resolution off the block all along.
#[test]
fn a_wall_clear_of_the_block_says_nothing() {
    said(1.2e-5, 3e-8, WHOLE, None);
    said(1e-3, 0.0, WHOLE, None);
}

/// A wall within the resolution all along is joined, as before, so nothing is said of it.
#[test]
fn a_wall_touching_all_along_is_joined_and_says_nothing() {
    for wall in [valley(5e-6, 0.0), rod(5e-6, 0.0)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let b = base(WHOLE);
            let done = under(proofs, |cx| boolean(&b, &wall, BooleanOp::Union, cx)).unwrap();
            let four = |e: scx_brep::Edge<'_>| e.uses().count() == 4;
            assert_eq!(done.body.edges().filter(|&e| four(e)).count(), 1);
            let told = |k: &WarningKind| matches!(k, WarningKind::TouchNotJoined { .. });
            assert!(!done.report.warnings.iter().any(|w| told(&w.kind)));
        }
    }
}
