// Written for solidcorex. Apache-2.0.
//! A round that ends over a strip narrower than it is, where the end goes on past the strip as a
//! slope.
//!
//! The block is a profile in x and z, over y in [0, 11.83]. Its back is x = 0. From z = 0 its end
//! is a level strip 0.043 wide, then a floor that falls away to x = 16.3. The back's edge on the
//! side y = 0 is rounded by 1.37, so on that side the round ends past the strip.
//!
//! Within the pin's fillet tangency of 10 degrees the strip and the floor are one end and both cut
//! the round. Past it the round ends on the strip's plane, as at any end face that stops short.
//!
//! **Truth.** At the depth `x` from the back the round takes `r - sqrt(r^2 - (r - x)^2)` off the
//! side, from the top down to the end there: the strip's plane, or where the floor cuts it too the
//! floor. [`taken`] sums that over `x`.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::tan;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

const TOP: f64 = 14.37;
const STRIP: f64 = 0.043;
const LENGTH: f64 = 16.3;
const WIDTH: f64 = 11.83;
const R: f64 = 1.37;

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

/// The block, its floor falling by `slope` a unit.
fn block(slope: f64) -> Brep {
    let profile = [
        [0.0, TOP],
        [0.0, 0.0],
        [STRIP, 0.0],
        [LENGTH, -(LENGTH - STRIP) * slope],
        [LENGTH, TOP],
    ];
    let n = profile.len();
    let corners: Vec<Point3> = [0.0, WIDTH]
        .iter()
        .flat_map(|y| profile.iter().map(|[x, z]| Point3::new(*x, *y, *z)))
        .collect();
    let mut rings: Vec<Vec<usize>> = (0..n)
        .map(|i| vec![i, i + n, (i + 1) % n + n, (i + 1) % n])
        .collect();
    rings.push((0..n).collect());
    rings.push((n..2 * n).rev().collect());
    let rings: Vec<&[usize]> = rings.iter().map(Vec::as_slice).collect();
    with_cx(|cx| scx_make::polyhedron(&corners, &rings, cx))
        .unwrap()
        .body
}

/// What the round takes, ended on the strip's plane, or where `past` the strip on the floor.
fn taken(slope: f64, past: bool) -> f64 {
    let long = |x: f64| {
        let below = if past {
            (x - STRIP).max(0.0) * slope
        } else {
            0.0
        };
        TOP + below
    };
    // midpoints in s, x = R s^2, for the round is upright at the back
    let n = 200_000;
    (0..n)
        .map(|i| {
            let s = (f64::from(i) + 0.5) / f64::from(n);
            let x = R * s * s;
            let off = R - (R * R - (R - x) * (R - x)).sqrt();
            off * long(x) * 2.0 * R * s / f64::from(n)
        })
        .sum()
}

/// Rounds the back's edge on the side y = 0 of the block whose floor falls by `degrees`, and
/// holds what that takes to [`taken`] and the result to a clean solid.
fn holds(degrees: f64, past: bool) {
    let slope = tan(degrees.to_radians());
    let body = block(slope);
    let ends = [TOP, 0.0].map(|z| {
        let p = Point3::new(0.0, 0.0, z);
        let v = body.vertices().find(|v| v.point().distance(p) < 1e-9);
        v.unwrap().id()
    });
    let edge = body
        .edges()
        .find(|e| ends.iter().all(|v| e.ends().contains(v)));
    let ask = BlendAsk {
        edges: vec![edge.unwrap().id()],
        size: Size::Radius(Length::from_mm(R)),
        section: Section::Circle,
    };
    let got = with_cx(|cx| blend(&body, &[ask], cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body;
    let report = with_cx(|cx| scx_check::check(&got, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid);
    assert!(report.list.is_empty(), "{:?}", report.list);
    let (took, want) = (vol(&body) - vol(&got), taken(slope, past));
    assert!((took - want).abs() < 1e-6, "took {took}, not {want}");
}

/// The floor falling by 5 degrees: strip and floor both cut the round.
#[test]
fn a_round_past_a_strip_is_cut_by_the_slope_it_runs_on_into() {
    holds(5.0, true);
}

/// The floor falling by 12 degrees is another face: the round ends on the strip's plane.
#[test]
fn a_round_past_a_strip_before_a_steeper_slope_ends_on_its_plane() {
    holds(12.0, false);
}
