// Written for solidcorex. Apache-2.0.
//! SolidCraft's #1080 tests (`crates/kernel-solidcore/src/issue_1080_tests.rs` at 3ca17ff6e4):
//! blends that would run past the faces beside their edge. A convex blend running over a face's
//! far edge into a pocket is built as if its faces went on, what it removes cut from the body;
//! blends that cross each other are refused as too large, naming the size that fits. One that
//! breaks through a wall into a cavity opens it: `tests/past_voids.rs`. Every volume is a closed
//! form (each test's docs).

use core::f64::consts::FRAC_PI_4;
use scx_num::fmath;

use scx_brep::Brep;

use super::{blend, block, chamfer, cut, edges_at, faces, fillet, full_clean, p3, sides_ask, vol};
use super::{close_abs, face_at};

/// SolidCraft's `cut(a, lo, hi)`: `a` less the box between two corners.
fn cut_box(a: &Brep, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    cut(a, &block(lo, hi))
}

/// A 40 × 20 × 20 block with a 10 × 10 pocket, 10 deep, 4 mm in from its top edge at x = 40.
fn pocketed() -> Brep {
    cut_box(
        &block([0.0, 0.0, 0.0], [40.0, 20.0, 20.0]),
        [26.0, 5.0, 10.0],
        [36.0, 15.0, 20.0],
    )
}

/// The edge at x = 40 along the top.
const EDGE: [f64; 3] = [40.0, 10.0, 20.0];

/// The pocketed block's volume: 16000 less the 1000 mm³ pocket.
const POCKETED: f64 = 15000.0;

/// `issue_1080_tests.rs::chamfer_into_a_pocket_is_cut_by_it`. The 6 mm chamfer runs 2 mm past
/// the pocket's rim at x = 36: its triangle (40 − x) + (20 − z) <= 6, area 18 along the 20 mm
/// edge, less its part over the pocket (x in [34, 36], z >= 54 − x: area 2, along the pocket's
/// 10 mm), is cut away: 360 − 20. Unequal sides, 6 along the top and 2 down the side: the
/// triangle (40 − x) / 6 + (20 − z) / 2 <= 1, area 6 along 20, less its part over the pocket
/// (a triangle 2 by 2/3), along 10: 120 − 20/3; the other way round it stays clear: 120.
#[test]
fn chamfer_into_a_pocket_is_cut_by_it() {
    let p = pocketed();
    close_abs(vol(&p), POCKETED, 1e-6, "pocketed");
    let b = chamfer(&p, &[p3(EDGE[0], EDGE[1], EDGE[2])], 6.0).unwrap();
    full_clean(&b, "chamfer 6");
    close_abs(vol(&b), POCKETED - 340.0, 1e-6, "chamfer 6");
    // Up to the pocket's rim it builds: the triangle along the 20 mm edge.
    for s in [2.0, 4.0] {
        let b = chamfer(&p, &[p3(EDGE[0], EDGE[1], EDGE[2])], s).unwrap();
        full_clean(&b, "chamfer to the rim");
        close_abs(
            vol(&b),
            POCKETED - 0.5 * s * s * 20.0,
            1e-6,
            "chamfer to the rim",
        );
    }
    let edge = edges_at(&p, &[p3(EDGE[0], EDGE[1], EDGE[2])]);
    let top = face_at(&p, p3(38.0, 10.0, 20.0));
    let b = blend(&p, &[sides_ask(edge.clone(), 6.0, 2.0, top)]).unwrap();
    full_clean(&b, "6 along the top, 2 down");
    close_abs(
        vol(&b),
        POCKETED - (120.0 - 20.0 / 3.0),
        1e-6,
        "6 along the top, 2 down",
    );
    let b = blend(&p, &[sides_ask(edge, 2.0, 6.0, top)]).unwrap();
    full_clean(&b, "2 along the top, 6 down");
    close_abs(vol(&b), POCKETED - 120.0, 1e-6, "2 along the top, 6 down");
}

/// `issue_1080_tests.rs::fillet_into_a_pocket_is_cut_by_it_and_one_that_fits_builds`. R5 runs
/// 1 mm past the pocket's rim: the round's section (1 − π/4)·25 along 20, less its part over the
/// pocket, the square [35, 36] × [15, 20] outside the circle about (35, 15) of radius 5,
/// ∫₀¹ (5 − √(25 − t²)) dt = 5 − (√24 / 2 + (25/2)·asin(1/5)), along 10. R3 builds whole: one
/// face more.
#[test]
fn fillet_into_a_pocket_is_cut_by_it_and_one_that_fits_builds() {
    let p = pocketed();
    let over = 5.0 - (24f64.sqrt() / 2.0 + 12.5 * fmath::asin(0.2f64));
    let want = POCKETED - ((1.0 - FRAC_PI_4) * 25.0 * 20.0 - over * 10.0);
    let b = fillet(&p, &[p3(EDGE[0], EDGE[1], EDGE[2])], 5.0).unwrap();
    full_clean(&b, "R5");
    close_abs(vol(&b), want, 1e-6 * want, "R5");
    let b = fillet(&p, &[p3(EDGE[0], EDGE[1], EDGE[2])], 3.0).unwrap();
    full_clean(&b, "R3");
    assert_eq!(faces(&b), faces(&p) + 1);
}

/// `issue_1080_tests.rs::chamfers_crossing_each_other_are_refused`. A rib 4 mm wide: chamfers of
/// its two top edges meet in the middle of its top face at 2 mm; past that they cross.
/// Neither reaches the far side's face below 4 mm, so only the two blends clash. SolidCraft and
/// the pin refused them as too large, naming 2 mm; rule B (rows `PF3326` rounds, `PF3953`
/// chamfers, ruled by the owner 12-13 and 12-14, re-truthed on purpose, docs/12
/// `equal-crossing-rounds-built-a-and-b`) builds the two blends' `A ∩ B`: at 3 a ridge along
/// the top's middle, `40 (3² − 2² / 4)` taken, or a crease, the corner sections' union along
/// 40 (`crate::x`). Below half the width both build: two triangles, or two rounds each taking
/// (1 − π/4)·1.5² of section, along 40.
#[test]
fn chamfers_crossing_each_other_build_a_ridge() {
    let rib = block([0.0, 0.0, 0.0], [40.0, 4.0, 20.0]);
    let edges = [p3(20.0, 0.0, 20.0), p3(20.0, 4.0, 20.0)];
    for (what, b, want) in [
        (
            "chamfer 3",
            chamfer(&rib, &edges, 3.0),
            3200.0 - 40.0 * crate::x::crossing_chamfers(3.0, 4.0),
        ),
        (
            "round 3",
            fillet(&rib, &edges, 3.0),
            3200.0 - 40.0 * crate::x::crossing_corners(3.0, 4.0),
        ),
    ] {
        let b = b.unwrap_or_else(|e| panic!("{what}: {e:?}"));
        full_clean(&b, what);
        close_abs(vol(&b), want, 1e-8, what);
    }
    let b = chamfer(&rib, &edges, 1.5).unwrap();
    full_clean(&b, "chamfers 1.5");
    close_abs(
        vol(&b),
        3200.0 - 2.0 * 0.5 * 1.5 * 1.5 * 40.0,
        1e-6,
        "chamfers 1.5",
    );
    let b = fillet(&rib, &edges, 1.5).unwrap();
    full_clean(&b, "rounds 1.5");
    let want = 3200.0 - 2.0 * (1.0 - FRAC_PI_4) * 2.25 * 40.0;
    close_abs(vol(&b), want, 1e-6 * want, "rounds 1.5");
}

/// `issue_1080_tests.rs::chamfers_meeting_at_a_corner_still_build`. The four top edges of a
/// 20 mm cube chamfered 5 leave the 20 × 20 × 15 block under a frustum from 20 × 20 to 10 × 10,
/// 5 high: 6000 + (5/3)(400 + 100 + √(400·100)). Rounded 5: (1 − π/4)·25 of section along each
/// edge's 10 mm between the corners, and in each 5 mm corner cube the two cylinders'
/// intersection is kept, ∫₀⁵ (25 − w²) dw = 250/3 of 125.
#[test]
fn chamfers_meeting_at_a_corner_still_build() {
    let b = block([0.0, 0.0, 0.0], [20.0, 20.0, 20.0]);
    let edges = [
        p3(10.0, 0.0, 20.0),
        p3(20.0, 10.0, 20.0),
        p3(10.0, 20.0, 20.0),
        p3(0.0, 10.0, 20.0),
    ];
    let c = chamfer(&b, &edges, 5.0).unwrap();
    full_clean(&c, "chamfers");
    let want = 6000.0 + 5.0 / 3.0 * (400.0 + 100.0 + 200.0);
    close_abs(vol(&c), want, 1e-6 * want, "chamfers");
    let f = fillet(&b, &edges, 5.0).unwrap();
    full_clean(&f, "rounds");
    let want = 8000.0 - 4.0 * (1.0 - FRAC_PI_4) * 25.0 * 10.0 - 4.0 * (125.0 - 250.0 / 3.0);
    close_abs(vol(&f), want, 1e-6 * want, "rounds");
}
