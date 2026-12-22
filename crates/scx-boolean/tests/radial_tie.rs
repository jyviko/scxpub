// Written for solidcorex. Apache-2.0.
//! A block meeting a cylinder tangent to it (#18639): the block's face lies `d` off the
//! cylinder's wall. Within the resolution (an overlap up to it, inside the coincidence, an
//! exact touch, a gap under it) the line is the sole link between the two free solids, so the
//! union keeps the line edge of four fins (D5, PF3404 by PF3356's rule; one solid, the
//! crevice closed, from PF2957 to PF3407), and at a gap of exactly the resolution too (clause
//! (e)). Two of the fins (the block's face and the cylinder's) leave it in one direction, and
//! the check reads that tie past the tangent faces' contact band, as the pin's
//! `tangent_sections` does, and finds the order kept: no finding and no undecided order (bodyq
//! port slice 14; the tie was left `Why::Tangent` before).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, Finding, Scope, Undecided, check};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

/// The unit cylinder at the origin and the unit block whose face `x = 1 - d` lies `d` into it.
fn pair(d: f64, doc: Document) -> (Brep, Brep) {
    let mm = Length::from_mm;
    let at = Frame::new(
        Point3::new(1.0 - d, -0.5, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let drum = cylinder(&Frame::WORLD, mm(1.0), mm(1.0), &doc)
        .unwrap()
        .body;
    let brick = block(&at, [1.0, 1.0, 1.0].map(mm), &doc).unwrap().body;
    (drum, brick)
}

#[test]
fn a_block_tangent_to_a_cylinder_within_the_resolution_keeps_its_order_round_their_line_edge() {
    let doc = Document::default();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    // Exactly tangent, inside by the issue's 5e-6 and by 1e-8, and outside by 5e-6.
    for d in [0.0, 5e-6, 1e-8, -5e-6] {
        let (drum, brick) = pair(d, doc);
        let u = boolean(&drum, &brick, BooleanOp::Union, &mut cx)
            .unwrap_or_else(|e| panic!("d {d}: {e:?}"))
            .body;
        assert_eq!(u.regions().filter(|r| r.is_solid()).count(), 2, "d {d}");
        assert_line_kept(&u, &mut cx, &format!("d {d}"));
        scx_check::contract(&u, &mut cx, Contacts::Radial)
            .unwrap_or_else(|e| panic!("d {d}: contract {e:?}"));
        // The summed volume, within the lens of depth `d` the two share over the height 1.
        let o = d.max(0.0);
        let lens = scx_num::fmath::acos(1.0 - o) - (1.0 - o) * (2.0 * o - o * o).sqrt();
        // Inside, the neck that lens is collapses into the line, recorded no smaller than it
        // (PF6251); tangent or outside there is none.
        if d > 0.0 {
            let [r] = u.removed() else {
                panic!("d {d}: {:?}", u.removed());
            };
            assert_eq!(r.how, scx_brep::op::Removal::Collapsed, "d {d}");
            assert!(r.bound >= lens, "d {d}: bound {} < lens {lens}", r.bound);
        } else {
            assert!(u.removed().is_empty(), "d {d}: {:?}", u.removed());
        }
        let sum = core::f64::consts::PI + 1.0;
        let got = scx_mass::volume(
            &u,
            scx_mass::RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(
            (got - sum).abs() <= lens + 1e-11 * sum,
            "d {d}: volume {got} against {sum}, lens {lens}"
        );
    }
}

/// One edge of four fins in `u`, whose radial order the check finds kept: no finding and no
/// undecided order.
fn assert_line_kept(u: &Brep, cx: &mut Cx<'_>, what: &str) {
    let fins: Vec<usize> = u
        .edges()
        .map(|e| e.fins().len())
        .filter(|&n| n > 2)
        .collect();
    assert_eq!(fins, [4], "{what}: one four-fin edge");
    let f = check(u, cx, Scope::Import).unwrap();
    assert!(
        !f.list
            .iter()
            .any(|x| matches!(x, Finding::RadialOrder { .. })),
        "{what}: {:?}",
        f.list
    );
    assert!(
        !f.undecided
            .iter()
            .any(|x| matches!(x, Undecided::RadialOrder { .. })),
        "{what}: {:?}",
        f.undecided
    );
}

#[test]
fn a_block_the_resolution_off_a_cylinder_keeps_its_order_round_their_line_edge() {
    let doc = Document::default();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let (drum, brick) = pair(-1e-5, doc);
    let u = boolean(&drum, &brick, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    assert_line_kept(&u, &mut cx, "d -1e-5");
}
