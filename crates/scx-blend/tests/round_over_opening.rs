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

use scx_blend::{BlendOptions, EdgeOverflow, MadeBlend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;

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

/// Faces, edges and vertices.
fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().count(), b.vertices().count()]
}

/// A round of the bite's own radius (row PF8629, the lab's `disc_rim_overflow` at r = b = 2): its
/// rail on the top, the circle of radius `R - r`, touches the bite's circle from outside in one
/// point, so the top is the whole disc inside that rail and the bite's wall comes up to it there
/// alone. Five faces; the rail closed at that point, the round's rail on the side, the bite's two
/// cuts into the round, its two verticals and the bottom's two arcs; the point and the bite's four
/// corners. The volumes are the module's integral: the pin's are the same.
#[test]
fn a_round_of_the_bites_own_radius_touches_it() {
    for (h, b, at, expected) in [
        (5.0, 2.0, 90.0, 38_974.752_566_831),
        (10.0, 2.0, -8.34, 78_213.511_487_502),
        (20.0, 0.5, 30.0, 157_055.029_332_514),
        (20.0, 16.0, 17.0, 135_184.391_209_008),
    ] {
        let body = cut(&disc(50.0, h), &bite(50.0, h, b, at));
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let case = format!("h {h} b {b} at {at} {proofs:?}");
            let done = round_rim(&body, 50.0, h, at, b, proofs);
            sound(&case, &done);
            let v = vol(&done);
            assert!((v - expected).abs() < 1e-5, "{case}: {v}");
            assert_eq!(counts(&done), [5, 8, 5], "{case}");
        }
    }
}

/// Two such bites a quarter turn apart, both arcs of the rim rounded: the rail is parted at the
/// two touches, so the round is two faces, each from one bite to the other, which meet the top
/// and each other at those points. Volume: the rounded disc less twice the bite's share.
#[test]
fn a_round_touches_two_bites_of_its_own_radius() {
    let (big, h, b, at) = (50.0, 10.0, 2.0, 17.0);
    let body = cut(&disc(big, h), &bite(big, h, b, at));
    let body = cut(&body, &bite(big, h, b, at + 90.0));
    let rim = [45.0_f64, 225.0].map(|x| (at + x).to_radians());
    let rim = rim.map(|a| edge_at(&body, [big * fmath::cos(a), big * fmath::sin(a), h]));
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let done = with_proofs(proofs, |cx| {
            let asks = [round_ask(rim.to_vec(), b)];
            scx_blend::blend_with(&body, &asks, &BlendOptions::default(), cx)
        })
        .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"))
        .done
        .body;
        sound(&format!("{proofs:?}"), &done);
        let v = vol(&done);
        assert!((v - 78_154.473_772_143).abs() < 1e-5, "{proofs:?}: {v}");
        assert_eq!(counts(&done), [8, 16, 10], "{proofs:?}");
    }
}

/// The same touch under a chamfer as deep as the bite (its foot on the top the same circle).
#[test]
fn a_chamfer_as_deep_as_the_bite_touches_it() {
    let (h, b, at) = (10.0, 2.0, -8.34);
    let body = cut(&disc(50.0, h), &bite(50.0, h, b, at));
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let done = blend_rim(&body, 50.0, h, at, chamfer_ask, b, proofs);
        sound(&format!("{proofs:?}"), &done);
        let v = vol(&done);
        assert!((v - 77_864.766_306_816).abs() < 1e-5, "{proofs:?}: {v}");
        assert_eq!(counts(&done), [5, 8, 5], "{proofs:?}");
    }
}

/// A round a hair smaller than the bite (row PF8629): its rail crosses the bite's edge twice,
/// 3.9e-3 apart, and ends at the crossing it comes to first from either side, not at the touch
/// between. A hair larger it passes the bite. Each is the rounded disc less the bite.
#[test]
fn a_round_a_hair_off_the_bites_radius_keeps_its_first_crossings() {
    let (big, h, b, at) = (50.0, 10.0, 2.0, 0.0);
    let body = cut(&disc(big, h), &bite(big, h, b, at));
    for r in [1.999_98, 1.999_999, 2.000_001, 2.000_02] {
        let whole = with_proofs(Proofs::Sample, |cx| {
            let body = disc(big, h);
            let e = edge_at(&body, [-big, 0.0, h]);
            let asks = [round_ask(vec![e], r)];
            scx_blend::blend_with(&body, &asks, &BlendOptions::default(), cx)
        })
        .unwrap()
        .done
        .body;
        let expected = vol(&cut(&whole, &bite(big, h, b, at)));
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let case = format!("r {r} {proofs:?}");
            let done = round_rim(&body, big, h, at, r, proofs);
            sound(&case, &done);
            let v = vol(&done);
            assert!((v - expected).abs() < 1e-6, "{case}: {v} {expected}");
            if r < b {
                assert_eq!(counts(&done), [5, 9, 6], "{case}");
                // the crossings of the circles of 50 - r and 2, their centres 50 apart, either
                // side of the touch: each end on both circles (they cross at 1e-3 of a radian
                // or less a side, so that places it along them a thousand times less sharply)
                let rho = big - r;
                let x = (rho * rho - b * b + big * big) / (2.0 * big);
                let y = (rho * rho - x * x).sqrt();
                let ends: Vec<_> = done
                    .vertices()
                    .map(scx_brep::Vertex::point)
                    .filter(|p| (p.z - h).abs() < 1e-9)
                    .collect();
                assert_eq!(ends.len(), 2, "{case}: {ends:?}");
                assert!(ends[0].y * ends[1].y < 0.0, "{case}: {ends:?}");
                for p in &ends {
                    assert!((fmath::hypot(p.x, p.y) - rho).abs() < 1e-7, "{case}: {p:?}");
                    assert!(
                        (fmath::hypot(p.x - big, p.y) - b).abs() < 1e-7,
                        "{case}: {p:?}"
                    );
                    assert!((p.y.abs() - y).abs() < 0.05 * y, "{case}: {p:?} {y}");
                }
            }
        }
    }
}

/// A round a hair larger than the wall is high (row PF8630, r 20.007812 on 20): the ball rolled
/// past the wall passes the bottom's rim by 1.5e-6, less than the resolution, and each law still
/// makes its own round. Kept, the arc is tangent to the top and through the rim, its centre
/// `sqrt(r^2 - (r - h)^2)` in from it; rolled past, `r` in from it, tangent to the wall
/// continued. Volumes by the module's integral with either centre, 7.6e-3 and 8.7e-3 apart.
#[test]
fn a_round_a_hair_past_the_wall_follows_the_law_asked() {
    let (h, at, r) = (20.0, 90.0, 20.007_812);
    for (b, kept, rolled) in [
        (20.0, 124_163.006_677_712, 124_162.999_032_859),
        (2.0, 132_469.768_875_883, 132_469.760_163_086),
    ] {
        let body = cut(&disc(50.0, h), &bite(50.0, h, b, at));
        for (overflow, expected) in [
            (EdgeOverflow::KeepEdges, kept),
            (EdgeOverflow::RollPast, rolled),
        ] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let case = format!("b {b} {overflow:?} {proofs:?}");
                let e = edge_at(&body, [0.0, -50.0, h]);
                let opts = BlendOptions {
                    edge_overflow: overflow,
                    ..BlendOptions::default()
                };
                let out = with_proofs(proofs, |cx| {
                    scx_blend::blend_with(&body, &[round_ask(vec![e], r)], &opts, cx)
                })
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                assert!(!out.made.is_empty(), "{case}");
                for m in &out.made {
                    let past = matches!(m.blend(), MadeBlend::Rolled(_));
                    assert_eq!(past, overflow == EdgeOverflow::RollPast, "{case}");
                }
                let past = |w: &Warning| matches!(w.kind, WarningKind::PickNotHonoured { .. });
                assert!(!out.done.report.warnings.iter().any(past), "{case}");
                let done = out.done.body;
                sound(&case, &done);
                let v = vol(&done);
                assert!((v - expected).abs() < 1e-5, "{case}: {v}");
                assert_eq!(counts(&done), [4, 6, 4], "{case}");
            }
        }
    }
}
