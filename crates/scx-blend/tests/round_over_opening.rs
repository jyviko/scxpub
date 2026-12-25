// Written for solidcorex. Apache-2.0.
//! A round whose rail runs past its end face, that face the wall of an opening cut through the
//! part (row PF6211, Brett's case-lab report on `disc_rim_overflow`): the round on the part
//! before the opening was cut, the opening then cut through it. The pin refuses it
//! (`TooLarge`, docs/12 `round-over-opening-refused`).
//!
//! The part: a disc of radius 80 and thickness 40 (z 0 to 40) with a through bite, a vertical
//! cylinder of radius 20 about the rim point at -30 degrees. The top rim is rounded 26: its rail
//! on the top lies at radius 54, inside the bite's reach (radius 60), so it runs past the
//! bite's wall all round, while its rail on the side (z 14) is cut by the wall: the round
//! passes over the end face. The bite is vertical, so the round and the bite commute: the
//! expected body is the rounded disc less the bite.
//!
//! Expected volume, by hand: the rounded disc (Pappus: pi R^2 h less 2 pi (R - d) A, the
//! corner's section A = r^2 (1 - pi/4) at d = r (5/6 - pi/4) / (1 - pi/4) in from the rim) less
//! the bite's share of it, the integral over the radius rho from R - b to R of
//! 2 acos((rho^2 + R^2 - b^2) / (2 rho R)) height(rho) rho, height(rho) = h - r +
//! sqrt(r^2 - (rho - R + r)^2) on the round (rho > R - r), by tanh-sinh quadrature to 1e-13:
//! 736620.798234555 - 18657.943844005 = 717962.854390550. The same formula gives the pin's
//! 152528.810671117 for the lab's `small_round` point (R 50, h 20, b 10 at -8.34, r 5).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::BlendOptions;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::Surface;

use scx_blend::BlendAsk;
use scx_brep::EdgeId;

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{block, common, cut, cylinder, edge_at, sound, vol};

/// `f` under a fresh operation context running `proofs`.
fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The disc of radius `big` and thickness `h` as the lab case makes it (a tall cylinder cut
/// by a box, so the top rim is the one edge between them).
fn disc(big: f64, h: f64) -> Brep {
    let cyl = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], big, 2.0 * h);
    let top = block(
        [-2.0 * big, -2.0 * big, -1.0],
        [4.0 * big, 4.0 * big, h + 1.0],
    );
    common(&cyl, &top)
}

/// The through bite of radius `b` about the rim point at `at` degrees.
fn bite(big: f64, h: f64, b: f64, at: f64) -> Brep {
    let a = at.to_radians();
    cylinder(
        [big * fmath::cos(a), big * fmath::sin(a), -1.0],
        [0.0, 0.0, 1.0],
        b,
        h + 2.0,
    )
}

/// The top rim of `body` (radius `big` at height `h`) rounded `r` under `proofs`, read at the
/// rim's point opposite the bite.
fn round_rim(body: &Brep, big: f64, h: f64, at: f64, r: f64, proofs: Proofs) -> Brep {
    blend_rim(body, big, h, at, round_ask, r, proofs)
}

/// The top rim of `body` blended by `ask` of size `r` under `proofs`, as [`round_rim`].
fn blend_rim(
    body: &Brep,
    big: f64,
    h: f64,
    at: f64,
    ask: fn(Vec<EdgeId>, f64) -> BlendAsk,
    r: f64,
    proofs: Proofs,
) -> Brep {
    let a = (at + 180.0).to_radians();
    let e = edge_at(body, [big * fmath::cos(a), big * fmath::sin(a), h]);
    with_proofs(proofs, |cx| {
        scx_blend::blend_with(body, &[ask(vec![e], r)], &BlendOptions::default(), cx)
    })
    .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"))
    .done
    .body
}

/// Brett's case-lab point (report afaaeefa): R 80, h 40, bite 20 at -30, round 26. Both modes
/// build the rounded disc less the bite: sound, the volume of the hand derivation and of scx's
/// own commuted construction, and five faces (top, bottom, side, the round, the bite's wall).
/// Nine edges: the round's rail on the top a whole circle, its rail on the side parted at the
/// round's seam (the disc's), that seam, the round's arch over the bite, the wall's two
/// verticals, the bottom's two arcs; six vertices: the two rails' at the seam and the wall's
/// four corners.
#[test]
fn a_round_passing_over_a_bite_is_the_rounded_disc_less_the_bite() {
    let (big, h, b, at, r) = (80.0, 40.0, 20.0, -30.0, 26.0);
    let body = cut(&disc(big, h), &bite(big, h, b, at));
    let rounded = round_rim(&disc(big, h), big, h, at, r, Proofs::Prove);
    let commuted = vol(&cut(&rounded, &bite(big, h, b, at)));
    assert!((commuted - 717_962.854_390_550).abs() < 1e-5, "{commuted}");
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let done = round_rim(&body, big, h, at, r, proofs);
        sound(&format!("{proofs:?}"), &done);
        let v = vol(&done);
        assert!((v - 717_962.854_390_550).abs() < 1e-5, "{proofs:?}: {v}");
        assert_eq!(done.faces().len(), 5, "{proofs:?}");
        assert_eq!(done.edges().count(), 9, "{proofs:?}");
        assert_eq!(done.vertices().count(), 6, "{proofs:?}");
    }
}

/// The same family across the lab's ranges: the round between the bite's reach and the wall's
/// height, on smaller and larger bites and elsewhere on the rim. Each is the rounded disc less
/// the bite (scx's commuted construction), sound.
#[test]
fn rounds_passing_over_bites_across_the_family() {
    for (big, h, b, at, r) in [
        (80.0, 40.0, 20.0, 90.0, 22.0),
        (80.0, 40.0, 12.0, -30.0, 30.0),
        (50.0, 20.0, 10.0, -8.34, 15.0),
    ] {
        // the rail on the top lies within the bite's reach: it runs past the wall
        assert!(big - r < big - b);
        let body = cut(&disc(big, h), &bite(big, h, b, at));
        let done = round_rim(&body, big, h, at, r, Proofs::Sample);
        sound(&format!("{big} {h} {b} {at} {r}"), &done);
        let rounded = round_rim(&disc(big, h), big, h, at, r, Proofs::Prove);
        let expected = vol(&cut(&rounded, &bite(big, h, b, at)));
        let v = vol(&done);
        assert!(
            (v - expected).abs() < 1e-6 * expected,
            "{big} {h} {b} {at} {r}: {v} vs {expected}"
        );
    }
}

/// An equal chamfer of the same size passes over the bite the same way (the pin refuses it
/// `TooLarge` too): the chamfered disc less the bite, in both modes.
#[test]
fn a_chamfer_passing_over_a_bite_is_the_chamfered_disc_less_the_bite() {
    let (big, h, b, at, d) = (80.0, 40.0, 20.0, -30.0, 26.0);
    let body = cut(&disc(big, h), &bite(big, h, b, at));
    let chamfered = blend_rim(&disc(big, h), big, h, at, chamfer_ask, d, Proofs::Prove);
    let expected = vol(&cut(&chamfered, &bite(big, h, b, at)));
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let done = blend_rim(&body, big, h, at, chamfer_ask, d, proofs);
        sound(&format!("{proofs:?}"), &done);
        let v = vol(&done);
        assert!(
            (v - expected).abs() < 1e-6 * expected,
            "{proofs:?}: {v} vs {expected}"
        );
        assert_eq!(done.faces().len(), 5, "{proofs:?}");
    }
}

/// The top-rim edges of `body`: those between a level face at `h` and the disc's wall.
fn rim_edges(body: &Brep, big: f64, h: f64) -> Vec<EdgeId> {
    let on = |f: scx_brep::FaceId| body.face(f).unwrap().surface().clone();
    body.edges()
        .filter(|e| {
            let faces: Vec<Surface> = e.fins().map(|f| on(f.face)).collect();
            faces
                .iter()
                .any(|s| matches!(s, Surface::Plane(p) if (p.frame().origin().z - h).abs() < 1e-6))
                && faces.iter().any(
                    |s| matches!(s, Surface::Cylinder(c) if (c.radius().mm() - big).abs() < 1e-6),
                )
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// Two bites of radius 10 in the lab's disc (R 50, h 20), `turn` degrees apart, every edge of
/// the top rim blended wider than the bites are deep: the blended disc less both bites, whether
/// the bites overlap out past the rim (row PF8692: each one's wall was read as a lid over the
/// other, and the round of 12 at 22.9 degrees took 25.49 too little), cross inside it with a
/// sliver of the disc left between them, a body of its own (23 degrees, row PF8693), or stand
/// apart. The pin refuses all three (`TooLarge`).
///
/// Expected volumes by hand: the blended disc (its section turned) less twice the half of the
/// bites' union on one side of the plane between them, the height under the blend integrated
/// in polar coordinates about that bite's centre, split where the outline or the blend's rail
/// turns, by tanh-sinh quadrature.
#[test]
fn a_blend_over_two_bites_is_the_blended_disc_less_both() {
    let (big, h, b) = (50.0, 20.0, 10.0);
    // the faces: top, bottom, wall, the two bites and the blend; the sliver's bottom, wall,
    // bites and blend; with the bites apart, the wall in two
    let cases = [
        (10.0, "round", 12.0, 144_164.517_026, 6),
        (20.0, "round", 14.0, 140_286.216_119, 6),
        (22.9, "round", 10.5, 144_861.105_865, 6),
        (22.9, "round", 12.0, 142_999.855_109, 6),
        (22.9, "chamfer", 12.0, 132_612.031_288, 6),
        (23.0, "round", 12.0, 142_997.729_258, 11),
        (23.0, "round", 14.0, 140_146.318_950, 11),
        (23.0, "chamfer", 12.0, 132_610.506_334, 11),
        (40.0, "round", 12.0, 142_996.877_789, 7),
    ];
    for (turn, kind, size, expected, faces) in cases {
        let body = cut(
            &cut(&disc(big, h), &bite(big, h, b, -85.0)),
            &bite(big, h, b, -85.0 + turn),
        );
        let ask = if kind == "round" {
            round_ask
        } else {
            chamfer_ask
        };
        let rims = rim_edges(&body, big, h);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("{turn} {kind} {size} {proofs:?}");
            let done = with_proofs(proofs, |cx| {
                scx_blend::blend_with(
                    &body,
                    &[ask(rims.clone(), size)],
                    &BlendOptions::default(),
                    cx,
                )
            })
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body;
            sound(&what, &done);
            let v = vol(&done);
            assert!((v - expected).abs() < 1e-5, "{what}: {v} vs {expected}");
            assert_eq!(done.faces().len(), faces, "{what}");
        }
    }
}
