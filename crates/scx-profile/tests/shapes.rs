// Written for solidcorex. Apache-2.0.
// After SolidCraft at commit 54472e42f5 (`solidcore-ops` `tests/prism.rs`, the display facet
// and rounded rectangle cases).
//! Rounded rectangles and loops drawn as chords against closed-form areas.

#![allow(clippy::unwrap_used)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::fmath::sin;
use scx_num::vector2d::Point2;
use scx_profile::{Bezier, Loop2, MAX_FACETS, ProfileError, Seg2};

/// The area of a counter-clockwise loop of lines and arcs: its corners' polygon and each arc's
/// circular segment.
fn area(lp: &Loop2) -> f64 {
    let mut twice = 0.0;
    for seg in &lp.segs {
        let (a, b) = (seg.start().unwrap().to_vec(), seg.end().unwrap().to_vec());
        twice += a.cross(b);
        if let Seg2::Arc { radius, sweep, .. } = *seg {
            twice += radius * radius * (sweep - sin(sweep));
        }
    }
    twice / 2.0
}

/// How far each segment's end lies from the next one's start, at most.
fn gap(lp: &Loop2) -> f64 {
    let next = lp.segs.iter().cycle().skip(1);
    let gaps = lp.segs.iter().zip(next);
    gaps.map(|(a, b)| a.end().unwrap().distance(b.start().unwrap()))
        .fold(0.0, f64::max)
}

#[test]
fn a_rounded_rectangle_keeps_its_exact_corners() {
    // Four corner squares of 0.4 give way to one circle of radius 0.4.
    let rounded = Loop2::rounded_rectangle(2.0, 3.0, 0.4).unwrap();
    assert_eq!(rounded.segs.len(), 8);
    assert!((area(&rounded) - (6.0 - (4.0 - PI) * 0.16)).abs() < 1e-14);
    // A 1 x 1 middle and two half discs of radius 0.5, whichever way it lies.
    for (w, h) in [(1.0, 2.0), (2.0, 1.0)] {
        let stadium = Loop2::rounded_rectangle(w, h, 0.5).unwrap();
        assert_eq!(stadium.segs.len(), 6);
        assert!((area(&stadium) - (1.0 + PI * 0.25)).abs() < 1e-14);
        assert!(gap(&stadium) < 1e-15);
    }
    assert!(gap(&rounded) < 1e-15);
    let circle = Loop2::rounded_rectangle(1.0, 1.0, 0.5).unwrap();
    assert_eq!(circle, Loop2::circle(Point2::new(0.0, 0.0), 0.5));
    let sharp = Loop2::rounded_rectangle(2.0, 3.0, 0.0).unwrap();
    assert!(sharp.segs.len() == 4 && (area(&sharp) - 6.0).abs() < 1e-15);
}

#[test]
fn a_rounded_rectangle_that_cannot_be_is_refused() {
    let nan = f64::NAN;
    for (w, h, r) in [
        (1.0, 2.0, 0.6),
        (1.0, 2.0, -0.1),
        (0.0, 2.0, 0.0),
        (1.0, f64::INFINITY, 0.1),
        (nan, 1.0, 0.1),
        (1.0, 1.0, nan),
    ] {
        let got = Loop2::rounded_rectangle(w, h, r);
        assert_eq!(got.err(), Some(ProfileError::Rectangle), "{w} {h} {r}");
    }
}

/// A circle of radius 2 at 64 chords a turn is the regular 64-gon in it; a quarter turn at 10
/// takes 3, and a line stays one.
#[test]
fn a_loop_drawn_as_chords_has_the_count_asked_for() {
    let circle = Loop2::circle(Point2::new(0.0, 0.0), 2.0);
    let faceted = circle.faceted(64).unwrap();
    assert_eq!(faceted.segs.len(), 64);
    assert!((area(&faceted) - 128.0 * sin(TAU / 64.0)).abs() < 1e-13);
    let rounded = Loop2::rounded_rectangle(2.0, 3.0, 0.4).unwrap();
    let faceted = rounded.faceted(10).unwrap();
    assert_eq!(faceted.segs.len(), 4 + 4 * 3);
    // Each corner loses its three circular segments of 30 degrees.
    let lost = 12.0 * 0.08 * (FRAC_PI_2 / 3.0 - 0.5);
    assert!((area(&rounded) - area(&faceted) - lost).abs() < 1e-14);
    assert!(gap(&faceted) < 1e-15);
}

#[test]
fn a_loop_that_cannot_be_drawn_as_chords_is_refused() {
    let centre = Point2::new(0.0, 0.0);
    let circle = Loop2::circle(centre, 2.0);
    for n in [0, 2, MAX_FACETS + 1] {
        assert_eq!(circle.faceted(n).err(), Some(ProfileError::Facets));
    }
    let twice = Loop2 {
        segs: [circle.segs.clone(), circle.segs].concat(),
    };
    assert_eq!(twice.faceted(MAX_FACETS).err(), Some(ProfileError::Facets));
    let one = |seg| Loop2 { segs: vec![seg] };
    let arc = |sweep| Seg2::Arc {
        centre,
        radius: 1.0,
        start: 0.0,
        sweep,
    };
    for sweep in [7.0, f64::NAN] {
        let got = one(arc(sweep)).faceted(8);
        assert_eq!(got.err(), Some(ProfileError::ArcSweep));
    }
    let curve = Bezier::new(&[centre, Point2::new(1.0, 1.0), Point2::new(2.0, 0.0)]).unwrap();
    let got = one(Seg2::Bezier(curve)).faceted(8);
    assert_eq!(got.err(), Some(ProfileError::NotLineOrArc));
}
