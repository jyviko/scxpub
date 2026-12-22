// Written for solidcorex. Apache-2.0.
//! The pin's #30477 and #30999 (solidcore#3649): a round on the side of a tab inside a tube's
//! bore, ending on the round already made at the tab's end.
//!
//! The tube has its bore at radius 29 and its wall to 31, 35 high from z = 0; the tab is the
//! 5 mm wide rectangle `x in [-2.5, 2.5]`, `y in [-29, -24]`, 10 high, joined to it. The pin
//! rounds with turns mitred first and "Certify geometry" off (here `Proofs::Defer`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::Brep;
use scx_surface::Surface;

use crate::probe3_a2_support::{
    counts, edge_through, extruded, faces_of, full_valid, is_cylinder_of, rectangle, ring, round,
    union, vol,
};

const BORE: f64 = 29.0;
const HALF_WIDTH: f64 = 2.5;
/// The added section's area per unit length of the R1 side round: the integral of the bore arc
/// less the R1 arc over x in [2.5, 3.625] (the pin's constant).
const AREA: f64 = 0.277_481_721_81;

/// The tube with the tab joined, before any round.
fn tube_with_tab() -> Brep {
    let tube = extruded(&ring(BORE, BORE + 2.0), 35.0);
    let tab = extruded(&rectangle(-HALF_WIDTH, -BORE, HALF_WIDTH, -24.0), 10.0);
    union(&tube, &tab)
}

/// Whether `s` is the torus about the z axis whose tube circle is centred at height `z`.
fn is_torus_about_z(s: &Surface, z: f64, major: f64, minor: f64) -> bool {
    matches!(s, Surface::Torus(t)
        if (t.major().mm() - major).abs() < 1e-9
            && (t.minor().mm() - minor).abs() < 1e-9
            && t.frame().origin().x.abs() < 1e-9
            && t.frame().origin().y.abs() < 1e-9
            && (t.frame().origin().z - z).abs() < 1e-9)
}

/// The pin's `small_tab_side_round_ends_on_its_earlier_round` (solidcore-ops `tests/blend.rs`,
/// #30477): the tab's end (the concave edge of its top and the bore) rounded R3 first, then
/// its right-hand side edge R1.
///
/// The pin: after the R3, `[14, 21, 9, 1]` (vertices, edges, faces, shells) and the seam at
/// `(0, -29, 13)` borders the torus (major 26, minor 3, centre height 13); the R1 is not
/// dropped; one solid; then `[17, 25, 10, 1]` (scx `[16, 24, 10, 1]`: the end edge's old end
/// vertex, which the pin leaves on the bore's rail as a point splitting one edge in two, is
/// not kept; the surfaces and the volume are the same); the Full check is valid; the volume added is
/// between `10 * 0.27748172181` and `13 * 0.27748172181`; exactly one cylindrical R1 face; the
/// seam at `(0, -29, 13)` still has two faces, one the bore cylinder, and the other, the end
/// face, shares an edge with the R1 face and lies wholly on the torus.
#[test]
fn probe3_small_tab_side_round_ends_on_its_earlier_round() {
    let end_round = 3.0;
    let body = tube_with_tab();
    let end = edge_through(&body, [0.0, -BORE, 10.0]);
    let body = round(&body, &[end], end_round).unwrap();
    let before = vol(&body);
    assert_eq!(counts(&body), [14, 21, 9, 1]);

    let end_height = 10.0 + end_round;
    let end_seam = [0.0, -BORE, end_height];
    let seam = edge_through(&body, end_seam);
    assert!(faces_of(&body, seam).into_iter().any(|f| is_torus_about_z(
        body.face(f).unwrap().surface(),
        end_height,
        BORE - end_round,
        end_round
    )));

    let side = edge_through(
        &body,
        [
            HALF_WIDTH,
            -(BORE * BORE - HALF_WIDTH * HALF_WIDTH).sqrt(),
            5.0,
        ],
    );
    let radius = 1.0;
    let made = round(&body, &[side], radius).unwrap_or_else(|e| panic!("r {radius}: {e:?}"));
    // The bottom corner becomes two rail ends, and so does the top one, the old seam vertex
    // gone with it; the new rails, end ribs and seam continuation replace the straight edge
    // and add one face. V - E + F stays 2, as before the round.
    assert_eq!(counts(&made), [16, 24, 10, 1]);
    full_valid("side round", &made);

    // The section between the bore and the R1 arc spans at least 10 and at most 13 mm up the tab.
    let added = vol(&made) - before;
    assert!((10.0 * AREA..=13.0 * AREA).contains(&added), "{added}");

    let sides: Vec<_> = made
        .faces()
        .filter(|f| is_cylinder_of(f.surface(), radius))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(sides.len(), 1, "one cylindrical R1 round");

    // The seam at x = 0 still bounds the earlier round and the bore.
    let seam = edge_through(&made, end_seam);
    let seam_faces = faces_of(&made, seam);
    assert_eq!(seam_faces.len(), 2);
    assert_eq!(
        seam_faces
            .iter()
            .filter(|&&f| is_cylinder_of(made.face(f).unwrap().surface(), BORE))
            .count(),
        1
    );
    let end_face = seam_faces
        .into_iter()
        .find(|&f| !is_cylinder_of(made.face(f).unwrap().surface(), BORE))
        .unwrap();
    assert!(
        made.edges().any(|e| {
            let faces = faces_of(&made, e.id());
            faces.contains(&sides[0]) && faces.contains(&end_face)
        }),
        "the side round ends directly on the earlier round"
    );
    assert!(
        is_torus_about_z(
            made.face(end_face).unwrap().surface(),
            end_height,
            BORE - end_round,
            end_round
        ),
        "the whole extended end face lies on the earlier round's torus"
    );
}

/// The pin's `tab_side_round_reaches_the_curved_seam_of_an_earlier_round` (solidcore-ops
/// `tests/blend.rs`, #30999). The pin reads SolidCraft's saved body (`tab_with_a_curved_bore_seam.smb`,
/// the tube and tab rounded R10.2 at the concave end edge; the tab's top is consumed, the
/// round meets the bore along a curved tangent seam); here that body is built by code in the
/// same way as the test above, with the end round 10.2 and the axes as in it.
///
/// The pin: `[12, 18, 8, 1]` before; the R1 round on the tab's side edge is not dropped, one
/// solid; `[14, 21, 9, 1]` after; valid; the volume added between `10 * 0.27748172181` and
/// `20.2 * 0.27748172181`; one cylindrical R1 face, with an edge between it and a spline face
/// (the earlier round) one of whose ends is at `x = (2.5 + 1) * 29 / 28` on the bore.
#[test]
#[ignore = "PF5031 #30999 OverflowsSideEdge"]
fn probe3_tab_side_round_reaches_the_curved_seam_of_an_earlier_round() {
    let body = tube_with_tab();
    let end = edge_through(&body, [0.0, -BORE, 10.0]);
    let body = round(&body, &[end], 10.2).unwrap();
    assert_eq!(counts(&body), [12, 18, 8, 1]);
    let before = vol(&body);

    let side = edge_through(
        &body,
        [
            HALF_WIDTH,
            -(BORE * BORE - HALF_WIDTH * HALF_WIDTH).sqrt(),
            5.0,
        ],
    );
    let made = round(&body, &[side], 1.0).unwrap();
    assert_eq!(counts(&made), [14, 21, 9, 1]);
    full_valid("side round", &made);
    let added = vol(&made) - before;
    assert!((10.0 * AREA..=20.2 * AREA).contains(&added), "{added}");

    let round_faces: Vec<_> = made
        .faces()
        .filter(|f| is_cylinder_of(f.surface(), 1.0))
        .map(scx_brep::Face::id)
        .collect();
    let [round_face] = round_faces.as_slice() else {
        panic!("expected one cylindrical R1 round along the side: {round_faces:?}");
    };
    // The R1 rail meets the bore where the round's axis, at 1 mm from the side and 28 mm from
    // the bore's axis, projects onto the bore: past the old seam's end at x = 2.5.
    let rim_contact = (HALF_WIDTH + 1.0) * BORE / (BORE - 1.0);
    let tol = 1e-6;
    assert!(
        made.edges().any(|e| {
            let faces = faces_of(&made, e.id());
            faces.contains(round_face)
                && faces.iter().any(|&f| {
                    matches!(
                        made.face(f).unwrap().surface(),
                        Surface::Nurbs(_) | Surface::Torus(_) | Surface::Procedural(_)
                    )
                })
                && [e.start(), e.end()].into_iter().any(|v| {
                    let q = v.point();
                    (q.x - rim_contact).abs() <= tol
                        && (::scx_num::fmath::hypot(q.x, q.y) - BORE).abs() <= tol
                })
        }),
        "the new round must end on the earlier round"
    );
}
