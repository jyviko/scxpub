// Written for solidcorex. Apache-2.0.
//! A round of a plate's top edge that ends at a hollow side turning in at a slight angle. The hollow is less deep
//! than the round is wide, so its edge on the top never reaches the round's rail.
//!
//! **Truth.** Along the edge the round takes `r^2 (1 - pi/4)`. Past the edge's end it runs on to the hollow's crown and
//! takes what the hollow leaves of that section.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4};

use scx_brep::Brep;
use scx_num::fmath::{asin, atan2};

use crate::sc::{arc, edge_at, extrude_xy, line, round, sound, vol};

/// The rounded edge's length, along `y = 0`, and the plate's height.
const LONG: f64 = 64.0;
const HIGH: f64 = 22.0;
/// How far past the edge's end the hollow's crown lies, and how far its axis lies outside the plate.
const CROWN: f64 = 5.0;
const AXIS: f64 = 14.0;

/// The hollow's radius.
fn hollow() -> f64 {
    (CROWN * CROWN + AXIS * AXIS).sqrt()
}

/// How far in the hollow stands `s` past the edge's end.
fn hollow_in(s: f64) -> f64 {
    let c = s - CROWN;
    (hollow() * hollow() - c * c).sqrt() - AXIS
}

/// The plate that ends in the hollow, carried on level from 2 past its crown.
fn hollow_plate() -> Brep {
    let from = atan2(AXIS, -CROWN);
    let to = FRAC_PI_2 - asin(2.0 / hollow());
    let level = hollow_in(CROWN + 2.0);
    let outline = vec![
        line([0.0, 0.0], [LONG, 0.0]),
        arc([LONG + CROWN, -AXIS], hollow(), from, to - from),
        line([LONG + CROWN + 2.0, level], [84.0, level]),
        line([84.0, level], [84.0, 36.0]),
        line([84.0, 36.0], [0.0, 36.0]),
        line([0.0, 36.0], [0.0, 0.0]),
    ];
    extrude_xy(outline, vec![], 0.0, HIGH)
}

/// The part of the round's section that lies deeper than `d`.
fn deeper(r: f64, d: f64) -> f64 {
    let u = (r - d).max(0.0);
    r * u - 0.5 * (u * (r * r - u * u).sqrt() + r * r * asin(u / r))
}

/// What a round of `r` takes: its section along the edge, and past it, as far as the crown, what the hollow leaves
/// (Simpson's rule).
fn taken(r: f64) -> f64 {
    let n = 20_000;
    let h = CROWN / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = match i {
                0 => 1.0,
                i if i == n => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            w * deeper(r, hollow_in(f64::from(i) * h))
        })
        .sum();
    LONG * r * r * (1.0 - FRAC_PI_4) + sum * h / 3.0
}

/// Wider than the hollow is deep: a line through the rail's first stretch puts a crossing far past the crown.
#[test]
fn a_round_wider_than_a_hollow_end_is_deep_ends_at_its_crown() {
    let sizes = [1.0, 1.2, 1.4, 1.6, 1.8, 1.9, 2.0, 2.1, 2.3, 2.5];
    let plate = hollow_plate();
    let whole = vol(&plate);
    let edge = edge_at(&plate, [0.5 * LONG, 0.0, HIGH]);
    let wrong: Vec<String> = sizes
        .iter()
        .filter_map(|&r| match round(&plate, &[edge], r) {
            Ok(done) => {
                sound(&format!("r {r}"), &done);
                let (got, want) = (whole - vol(&done), taken(r));
                ((got - want).abs() > 1e-6 * want).then(|| format!("r {r}: {got} for {want}"))
            }
            Err(e) => Some(format!("r {r}: {e:?}")),
        })
        .collect();
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
