// Written for solidcorex. Apache-2.0.
//! A boss over a block's edge by the contact tolerance (PF612, the pin's #22787): the boss
//! r 2.4, 4.8 high, its seam 0.6131 rad off +X, stands on the top of a 60 x 40 x 25 block
//! with its axis at x = 27.6 + `over`, so its foot circle passes the +X side's plane by
//! `over`. The one contact rule (`scx_num::tol::within_contact_tol`) reads an overhang of
//! exactly the tolerance (1e-5) as a touch: the foot touches the side at one vertex and no
//! face lies under the overhang. Past the tolerance the sliver is a face of the exact
//! geometry: from the resolution up nothing is removed (Brett's 12-10 sub-resolution ruling,
//! clause (e); PF2788), so the boss's underside past the side is a face of its own (9 faces).
//! The pin drops the sliver as a lens from 1.001e-5 to 1.9e-5, within its edges' tolerances
//! summed (8 faces, 18 edges, its edge tolerance 2.002e-5 at 1.001e-5), as scx did while the
//! lens bar was the edges' reaches summed (`boss-over-edge-sliver-dropped`).
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Face};
use scx_check::{Contacts, Undecided};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, cylinder};

fn turned(o: [f64; 3], turn: f64) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0),
    )
    .unwrap()
}

fn union_over(over: f64) -> Brep {
    union_done(over).body
}

fn union_done(over: f64) -> Done<NoItems> {
    let doc = Document::default();
    let b = block(
        &turned([-30.0, -20.0, 0.0], 0.0),
        [60.0, 40.0, 25.0].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let c = cylinder(
        &turned([27.6 + over, 0.0, 25.0], 0.6131),
        Length::from_mm(2.4),
        Length::from_mm(4.8),
        &doc,
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&b, &c, BooleanOp::Union, &mut cx).unwrap()
}

/// Holds `body` to the full check and the contract.
fn passes(body: &Brep, label: &str) {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{label}: {:?}", found.list);
    assert!(found.undecided.is_empty(), "{label}: {:?}", found.undecided);
    scx_check::contract(body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{label}: contract {e:?}"));
}

/// Holds `body` to the full check with no finding, and nothing undecided but whether two edges
/// of the boss's underside past the side lie within the coincidence of each other.
fn clean_but_for_the_sliver_s_pair(body: &Brep, label: &str) {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{label}: {:?}", found.list);
    let under = body.faces().find(is_underside).unwrap().id();
    let bounds = |e| body.edge(e).unwrap().fins().any(|x| x.face == under);
    for u in &found.undecided {
        assert!(
            matches!(u, Undecided::EdgesWithinCoincidence { a, b, .. } if bounds(*a) && bounds(*b)),
            "{label}: {u:?}"
        );
    }
}

/// The faces on a plane facing down at the block's top (z = 25): the boss's underside past
/// the side.
fn undersides(body: &Brep) -> usize {
    body.faces().filter(is_underside).count()
}

fn is_underside(f: &Face<'_>) -> bool {
    match f.surface() {
        Surface::Plane(p) => {
            let n = p.frame().z().as_vec();
            n.z < -0.5 && (p.frame().origin().z - 25.0).abs() < 1e-9
        }
        _ => false,
    }
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_boss_over_the_edge_by_the_contact_tolerance_touches_it() {
    let body = union_over(1e-5);
    assert_eq!(undersides(&body), 0);
    assert_eq!(body.faces().count(), 8);
    let want = 60.0 * 40.0 * 25.0 + PI * 2.4 * 2.4 * 4.8;
    assert!((volume(&body) - want).abs() <= 1e-6, "{}", volume(&body));
}

/// At or past the resolution the sliver is a face of the exact geometry and stays, clean
/// under the full check (the pin's 9 faces at 5e-5 and 1e-4). Between the resolution and
/// twice it (1.001e-5 to 1.9e-5) the pin drops it as a lens (8 faces, 18 edges), and so did
/// scx while the lens bar was the two edges' reaches summed; nothing at or above the
/// resolution is removed (Brett's 12-10 sub-resolution ruling, clause (e); PF2788).
#[test]
fn a_boss_over_the_edge_at_or_past_the_resolution_keeps_its_sliver() {
    for over in [1.001e-5, 1.5e-5, 1.9e-5, 5e-5, 1e-4] {
        let done = union_done(over);
        assert_eq!(undersides(&done.body), 1, "over {over:e}");
        assert_eq!(done.body.faces().count(), 9, "over {over:e}");
        assert!(
            !done
                .report
                .warnings
                .iter()
                .any(|w| matches!(w.kind, WarningKind::LensDropped { .. })),
            "over {over:e}"
        );
        passes(&done.body, &format!("over {over:e}"));
    }
}

/// The sliver does not depend on where the foot circle's seam falls (PF4810): with the seam
/// vertex on the overhang, beside its top, no eighth of either arc stands past the
/// tolerance, and the sliver was read onto the block's edge, `over` off the boss's wall
/// (`EdgeOffFace`). At `1.0001e-5` the full check cannot tell the sliver's depth from the
/// coincidence (its edges `1.00001` of it apart): it has no finding, and may leave only that pair
/// undecided.
#[test]
fn an_overhang_past_the_resolution_keeps_its_sliver_with_the_seam_beside_its_top() {
    let want = 60.0 * 40.0 * 25.0 + PI * 25.0 * 10.0;
    for (seam, over) in [
        (1e-3, 1.001e-5),
        (-1e-3, 1.001e-5),
        (5e-4, 1.001e-5),
        (1e-3, 1.0001e-5),
        (0.6131, 1.0001e-5),
    ] {
        let body = union_scaled(1.0, 5.0, 10.0, seam, over).body;
        let at = format!("seam {seam:e}, over {over:e}");
        assert_eq!(body.faces().count(), 9, "{at}");
        assert_eq!(undersides(&body), 1, "{at}");
        assert!((volume(&body) - want).abs() <= 1e-6, "{at}");
        if over > 1.0005e-5 {
            passes(&body, &at);
        } else {
            clean_but_for_the_sliver_s_pair(&body, &at);
        }
    }
}

#[test]
fn every_overhang_within_the_contact_tolerance_touches() {
    for over in [1e-6, 5e-6, 9.9e-6, 9.999_999e-6] {
        let body = union_over(over);
        assert_eq!(undersides(&body), 0, "over {over:e}");
        assert_eq!(body.faces().count(), 8, "over {over:e}");
    }
}

/// A boss r `r`, `hb` high, its seam `seam` rad off +X, on a block 60 x 40 x 25 scaled by
/// `scale` (the block about the origin in x and y), its foot circle past the block's +X side
/// by `over`.
fn union_scaled(scale: f64, r: f64, hb: f64, seam: f64, over: f64) -> Done<NoItems> {
    let doc = Document::default();
    let (x, y, z) = (60.0 * scale, 40.0 * scale, 25.0 * scale);
    let b = block(
        &turned([-x / 2.0, -y / 2.0, 0.0], 0.0),
        [x, y, z].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let c = cylinder(
        &turned([x / 2.0 - r + over, 0.0, z], seam),
        Length::from_mm(r),
        Length::from_mm(hb),
        &doc,
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&b, &c, BooleanOp::Union, &mut cx).unwrap()
}

/// The pin's `a_boss_overhanging_a_block_edge_by_the_tolerance_sum_is_valid` (#30393, its
/// #30012): a boss r 5, 10 high, seam at 0.6131 rad, overhanging a block's edge by the pin's
/// tolerance sum (2e-5) and up to 1e-12 past it, at full size and a hundredth of it, is one
/// valid solid whose volume is the block's and the boss's. The pin refused those past 2e-5
/// ("Face has Coincident Edges", its sampled test reading the sliver's gap within tolerance)
/// and now keeps the sliver (9 faces); at 1.5e-5 it drops it (8). scx keeps every sliver at
/// or past the resolution (Brett's 12-10 sub-resolution ruling; 9 faces at each).
#[test]
fn a_boss_overhanging_a_block_edge_by_the_tolerance_sum_is_valid() {
    for scale in [1.0_f64, 0.01] {
        let (r, hb) = (5.0 * scale, 10.0 * scale);
        let want = 60.0 * 40.0 * 25.0 * (scale * scale * scale) + PI * r * r * hb;
        for over in [1.5e-5, 2e-5, 2e-5 + 1e-14, 2e-5 + 1e-13, 2e-5 + 1e-12] {
            let label = format!("{scale} {over:e}");
            let done = union_scaled(scale, r, hb, 0.6131, over);
            passes(&done.body, &label);
            assert_eq!(done.body.faces().count(), 9, "{label}");
            let v = volume(&done.body);
            assert!((v - want).abs() <= 1e-9 * want, "{label}: {v} {want}");
        }
    }
}

/// The pin's `a_boss_overhanging_a_block_edge_resolves_its_bottom_sliver` (#30393): a boss
/// r 5, 10 high over a block's edge by -2e-5 to 1e-4 joins as one valid solid whose volume is
/// the two added (they touch only at the top face): 8 faces up to the contact tolerance (the
/// foot touches the side), 9 past it (the sliver under the overhang is a face of its own). The
/// pin's boss has its seam on the far side (seam `pi` here); with the seam on the overhang's
/// apex (seam 0) the foot circle's seam vertex is the touch, held on the block's top edge, and
/// the window leaves the circle open either side of it (PF4757: the union stopped on
/// `Defect(LooseSpan)` at 1e-5).
#[test]
fn a_boss_overhanging_a_block_edge_resolves_its_bottom_sliver() {
    let want = 60000.0 + 250.0 * PI;
    for seam in [0.0, PI] {
        for over in [2e-5, -2e-5, 0.0, 1e-5, 3e-5, 5e-5, 1e-4] {
            let label = format!("seam {seam} over {over:e}");
            let done = union_scaled(1.0, 5.0, 10.0, seam, over);
            passes(&done.body, &label);
            let faces = if over > 1e-5 { 9 } else { 8 };
            assert_eq!(done.body.faces().count(), faces, "{label}");
            let v = volume(&done.body);
            assert!((v - want).abs() <= 1e-9 * want, "{label}: {v} {want}");
        }
    }
}

/// PF4757: a boss r 5 over a block's edge by exactly the contact tolerance touches it whatever
/// its seam: on the overhang's apex (the seam vertex is the touch), a hair either side of it
/// (the touch inside the foot circle's edge, by its seam vertex) or well away.
#[test]
fn a_boss_touching_a_block_edge_at_its_seam_vertex_joins() {
    let want = 60000.0 + 250.0 * PI;
    for seam in [0.0, 1e-3, -1e-3, 0.6131] {
        let label = format!("seam {seam}");
        let done = union_scaled(1.0, 5.0, 10.0, seam, 1e-5);
        passes(&done.body, &label);
        assert_eq!(undersides(&done.body), 0, "{label}");
        assert_eq!(done.body.faces().count(), 8, "{label}");
        let v = volume(&done.body);
        assert!((v - want).abs() <= 1e-9 * want, "{label}: {v} {want}");
    }
}
