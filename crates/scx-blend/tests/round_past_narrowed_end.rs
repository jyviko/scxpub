// Written for solidcorex. Apache-2.0.
//! Rounds along a bar whose end is narrowed by a slanted wall on each side.
//!
//! The bar is x in [-46, 0], z in [0, 18], of half width 11 from x = -40 to 0. From x = -40
//! to -44 each side slants in at 45 degrees to the half width 7, kept to the end x = -46. The
//! bottom edges y = 11 and y = -11, from x = -40 to 0, are rounded. Each edge ends where its
//! side wall meets the slanted wall, so that wall's plane, |y| = 51 + x, ends the round: past
//! it the ball has no side wall to roll on, and the bottom between the plane and the narrow
//! wall stays. The rail on the bottom, |y| = 11 - r, meets the plane at x = -40 - r: on the
//! slanted wall's own edge up to r = 4, on that edge's line inside the bottom up to r = 6, and
//! past the bottom's end x = -46 from there on.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, VertexId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{asin, cos};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

/// The bar's length, half width and height, the x where each slant starts and ends, and the
/// narrow end's half width.
const LENGTH: f64 = 46.0;
const HALF: f64 = 11.0;
const HEIGHT: f64 = 18.0;
const SLANT_FROM: f64 = -40.0;
const SLANT_TO: f64 = -44.0;
const NARROW: f64 = 7.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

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

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn vertex_at(b: &Brep, at: Point3) -> VertexId {
    b.vertices()
        .find(|v| v.point().distance(at) < 1e-8)
        .map(scx_brep::Vertex::id)
        .unwrap()
}

/// The bar.
fn bar() -> Brep {
    let outline = [
        [-LENGTH, -NARROW],
        [SLANT_TO, -NARROW],
        [SLANT_FROM, -HALF],
        [0.0, -HALF],
        [0.0, HALF],
        [SLANT_FROM, HALF],
        [SLANT_TO, NARROW],
        [-LENGTH, NARROW],
    ];
    let corners: Vec<Point3> = [0.0, HEIGHT]
        .iter()
        .flat_map(|z| outline.map(|[x, y]: [f64; 2]| Point3::new(x, y, *z)))
        .collect();
    let mut rings: Vec<Vec<usize>> = (0..8)
        .map(|i| vec![i, (i + 1) % 8, (i + 1) % 8 + 8, i + 8])
        .collect();
    rings.push((0..8).rev().collect());
    rings.push((8..16).collect());
    let rings: Vec<&[usize]> = rings.iter().map(Vec::as_slice).collect();
    scx_make::polyhedron(
        &corners,
        &rings,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The bar's volume: its outline's area, the 46 x 22 box less the two corners the narrowing
/// takes, times its height.
fn bar_volume() -> f64 {
    let cut = HALF - NARROW;
    let corner = 0.5 * cut * cut + cut * (SLANT_TO + LENGTH);
    (LENGTH * 2.0 * HALF - 2.0 * corner) * HEIGHT
}

/// The two bottom edges of the wide part.
fn bottom_edges(body: &Brep) -> Vec<EdgeId> {
    [-HALF, HALF]
        .iter()
        .map(|y| {
            let ends = [SLANT_FROM, 0.0].map(|x| vertex_at(body, Point3::new(x, *y, 0.0)));
            body.edges()
                .find(|e| ends.iter().all(|v| e.ends().contains(v)))
                .unwrap()
                .id()
        })
        .collect()
}

/// Simpson's rule for `f` over `[from, to]`.
fn simpson(from: f64, to: f64, f: &dyn Fn(f64) -> f64) -> f64 {
    let n = 2000;
    let h = (to - from) / f64::from(n);
    let weight = |i: i32| match i {
        i if i == 0 || i == n => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    (0..=n)
        .map(|i| weight(i) * f(from + h * f64::from(i)))
        .sum::<f64>()
        * h
        / 3.0
}

/// The area a round of radius `r` takes off one side's section within `|y| <= w`: at the
/// angle `a` from the bottom's contact, y = 11 - r + r sin a and the cut is r - r cos a high.
fn taken(r: f64, w: f64) -> f64 {
    let top = ((w - HALF + r) / r).clamp(0.0, 1.0);
    simpson(0.0, asin(top), &|a| r * (1.0 - cos(a)) * r * cos(a))
}

/// What both rounds of radius `r` take, each ended by its slanted wall's plane: the whole
/// section along the edge, and past it the section within `|y| <= 51 + x` to the bar's end.
fn taken_to_the_slants(r: f64) -> f64 {
    let along = -SLANT_FROM * taken(r, HALF);
    let past = simpson(-LENGTH, SLANT_FROM, &|x| taken(r, HALF + x - SLANT_FROM));
    2.0 * (along + past)
}

/// Rounds both bottom edges `r` and holds the result to a sound solid less
/// [`taken_to_the_slants`].
fn holds(r: f64) {
    let body = bar();
    let asks: Vec<BlendAsk> = bottom_edges(&body)
        .into_iter()
        .map(|e| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect();
    let got = with_cx(|cx| blend(&body, &asks, cx))
        .unwrap_or_else(|err| panic!("r {r}: {err:?}"))
        .done
        .body;
    assert_eq!(class(&got), Class::Solid, "r {r}");
    let (took, want) = (bar_volume() - vol(&got), taken_to_the_slants(r));
    assert!((took - want).abs() < 1e-6, "r {r}: took {took}, not {want}");
}

/// A rail that meets the slanted wall's plane on the bottom's end or past it, beyond the
/// wall's far corner: the plane still ends the round, which does not run on through the
/// narrow end.
#[test]
fn a_round_whose_rail_leaves_the_bottom_short_of_the_slant_s_plane_ends_on_that_plane() {
    for r in [6.0, 6.5, 7.5] {
        holds(r);
    }
}

/// The same end at the other sizes: the rail ending on the slanted wall's edge, on its line
/// inside the bottom, and with its foot at the edge's end past the wall's far corner.
#[test]
fn a_round_past_a_narrowed_end_ends_on_the_slant_s_plane_at_every_other_size() {
    for r in [3.0, 5.0, 8.5] {
        holds(r);
    }
}
