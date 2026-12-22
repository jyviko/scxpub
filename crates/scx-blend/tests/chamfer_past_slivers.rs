// Written for solidcorex. Apache-2.0.
//! Blends past the end of a face, against closed forms.
//!
//! - A window's edge blended deeper than the wall is thick (row `PF6539`). The window's sides
//!   are walls the edge runs into: the blend is cut on their planes carried on up, whatever the
//!   size, never run on past them (`narrow_end.rs`).
//! - An edge ending on a flat face shorter than the chamfer, which turns tangentially into a
//!   curved wall. The chamfer runs on into that wall (row `PF4912`, the pin's `tests/blend.rs`,
//!   #29664; `carry_on.rs`).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::InsertError;
use scx_brep::Brep;
use scx_num::fmath;

use crate::sc::{
    block, chamfer, chamfer_cut_under, common, cut, cylinder, edge_at, extrude_xy, polygon,
    refused, sound, union, vol,
};

/// The wall's thickness, the depth its filled corners start at, and the window's ceiling in
/// [`wall_with_window`].
const WALL: f64 = 3.0;
const CORNER_CUT_AT: f64 = 2.6;
const CEILING: f64 = 45.0;

/// A wall 3 thick (x from 0 to 3, 60 along y, 60 tall) with a window through it from z = 15 to
/// z = 45. In plan the window's sides are `|y| = 15 + m x` from the outer face in to x =
/// `cut_at`, and from there it narrows by 1.05 per unit of x: with `cut_at` under the wall's
/// thickness its inner corners stay filled. `cut_at` at the thickness is a window with whole
/// corners.
fn wall_with_window(m: f64, cut_at: f64) -> Brep {
    let side = |x: f64| 15.0 + m * x;
    let mut half = vec![[-1.0, side(-1.0)]];
    if cut_at < WALL {
        half.push([cut_at, side(cut_at)]);
        half.push([3.5, side(cut_at) - 1.05 * (3.5 - cut_at)]);
    } else {
        half.push([3.5, side(3.5)]);
    }
    let mut pts: Vec<[f64; 2]> = half.iter().map(|p| [p[0], -p[1]]).collect();
    pts.extend(half.iter().rev().copied());
    let window = extrude_xy(polygon(&pts), Vec::new(), 15.0, CEILING);
    cut(&block([0.0, -30.0, 0.0], [WALL, 60.0, 60.0]), &window)
}

/// The pin's `a_window_chamfer_of_the_wall_s_thickness_or_more_names_a_size_that_fits`, the
/// window with whole corners: the chamfer's rail leaves the ceiling across the wall's far face,
/// so it is refused, naming the thickness less the fit margin; before, it was run on past the
/// window's sides and capped square where they end (159.12 taken at 3.2, where the wedge
/// between the sides' planes holds 155.16). With filled corners it was run on alike (158.304 at
/// 3.2) and is refused too; the pin's 2.99 there is row `PF4948`. At the thickness, with whole
/// corners, it still builds: the wedge `x + (z - 45) < d` between `|y| < 15 + m x` is
/// `15 d^2 + m d^3 / 3`.
#[test]
fn a_window_chamfer_deeper_than_the_wall_is_not_run_on_past_the_sides() {
    let m = 0.2;
    for cut_at in [CORNER_CUT_AT, WALL] {
        let b = wall_with_window(m, cut_at);
        let e = [edge_at(&b, [0.0, 0.0, CEILING])];
        for d in [3.2, 5.0] {
            for blend in [chamfer, chamfer_cut_under] {
                match refused(blend(&b, &e, d)) {
                    InsertError::TooLarge { fits, .. } => assert!(
                        cut_at < WALL || (fits - (WALL - 0.01)).abs() < 1e-6,
                        "{d}: {fits}"
                    ),
                    e => panic!("{cut_at} {d}: {e:?}"),
                }
            }
        }
    }
    let b = wall_with_window(m, WALL);
    for d in [WALL - 0.01, WALL] {
        let done = chamfer(&b, &[edge_at(&b, [0.0, 0.0, CEILING])], d).unwrap();
        sound("whole corners", &done);
        let want = vol(&b) - 15.0 * d * d - m * d * d * d / 3.0;
        assert!(
            (vol(&done) - want).abs() < 1e-6,
            "{d}: {} against {want}",
            vol(&done)
        );
    }
}

/// Row `PF6539`'s control: deep enough to pass over the wall's top, 15 above the window, the
/// chamfer 16 builds with whole corners. What it takes is the wedge between the sides' planes
/// under the top, `2 (15 + m x) min(15, 16 - x)` over the thickness: `1290 + 377 m / 3`.
#[test]
fn a_window_chamfer_over_the_wall_s_top_takes_the_wedge_between_the_sides() {
    for m in [0.2, 0.5] {
        let b = wall_with_window(m, WALL);
        let e = [edge_at(&b, [0.0, 0.0, CEILING])];
        for blend in [chamfer, chamfer_cut_under] {
            let done = blend(&b, &e, 16.0).unwrap_or_else(|e| panic!("m {m}: {e:?}"));
            sound(&format!("m {m}"), &done);
            let (took, want) = (vol(&b) - vol(&done), 1290.0 + 377.0 * m / 3.0);
            assert!((took - want).abs() < 1e-6, "m {m}: {took} against {want}");
            assert_eq!(done.faces().len(), 10, "m {m}: faces");
        }
    }
}

/// Half a ring (radii 6 and 11, 12 high, x <= 0) with a 3 x 5 tab on its end (x 0..3, y 6..11),
/// the tab's end face turned `skew` about its corner on the inner wall.
fn half_ring_with_tab(skew: f64) -> Brep {
    let up = [0.0, 0.0, 1.0];
    let ring = cut(
        &cylinder([0.0; 3], up, 11.0, 12.0),
        &cylinder([0.0; 3], up, 6.0, 12.0),
    );
    let half = cut(&ring, &block([0.0, -12.0, 0.0], [12.0, 24.0, 12.0]));
    let (s, c) = (fmath::sin(skew), fmath::cos(skew));
    let end = [[-20.0, -20.0], [3.0, -20.0], [3.0, 30.0], [-20.0, 30.0]].map(|[x, y]| {
        let (u, w) = (x - 3.0, y - 6.0);
        [3.0 + c * u - s * w, 6.0 + s * u + c * w]
    });
    let tab = common(
        &block([0.0, 6.0, 0.0], [4.0, 5.0, 12.0]),
        &extrude_xy(polygon(&end), Vec::new(), -1.0, 13.0),
    );
    union(&half, &tab)
}

/// `int_-1^0 (1 + x)(r - sqrt(r^2 - x^2)) dx`.
fn lune(r: f64) -> f64 {
    let q = r * r - 1.0;
    r / 2.0
        - (q.sqrt() / 2.0 + r * r / 2.0 * fmath::asin(1.0 / r))
        - (q * q.sqrt() - r * r * r) / 3.0
}

/// The pin's `a_chamfer_deeper_than_the_face_its_edge_ends_on_runs_on_into_the_wall_past_it`:
/// the tab's top outer edge at x = 3 chamfered 4. The tab's face y = 6 is tangent to the inner
/// wall at (0, 6). The chamfer takes the 4 x 4 triangle along the tab's 5 (40) less what of it
/// is air past the outer wall, and of the inner wall's rim past y = 6 the sliver
/// `int_-1^0 (1 + x)(6 - sqrt(36 - x^2)) dx`.
#[test]
fn a_chamfer_deeper_than_the_face_its_edge_ends_on_runs_on_into_the_wall_past_it() {
    for skew in [0.0, 7.6e-6] {
        let b = half_ring_with_tab(skew);
        let before = PI * 85.0 / 2.0 * 12.0 + 180.0 - 150.0 * fmath::tan(skew);
        assert!((vol(&b) - before).abs() < 1e-6, "{}", vol(&b));
        let want = before - 40.0 + lune(11.0) - lune(6.0);
        let done = chamfer(&b, &[edge_at(&b, [3.0, 8.5, 12.0])], 4.0)
            .unwrap_or_else(|e| panic!("skew {skew}: {e:?}"));
        sound(&format!("skew {skew}"), &done);
        // turned, the chamfer's own volume moves by far less than the 0.007 of the sliver
        let near = if skew == 0.0 { 1e-6 } else { 5e-4 };
        let v = vol(&done);
        assert!((v - want).abs() < near, "skew {skew}: {v} against {want}");
    }
}

/// The tab's chamfer 4 where a hole drilled down through the tab (radius 0.5, at x 1, y 8.5)
/// takes the middle of the chamfer's face: the same cut, less the `x + 1` of it over the hole,
/// `2 pi r^2`. A hole of 1.5 takes the run-out's inside point too, which it cannot build: the
/// blend answers, its refusal the one it gave before the run-out was asked.
#[test]
fn a_chamfer_past_a_narrow_face_runs_on_beside_a_hole_through_its_middle() {
    let drilled = |r: f64| {
        let up = [0.0, 0.0, 1.0];
        cut(
            &half_ring_with_tab(0.0),
            &cylinder([1.0, 8.5, -1.0], up, r, 20.0),
        )
    };
    let blend = |b: &Brep| chamfer(b, &[edge_at(b, [3.0, 8.5, 12.0])], 4.0);
    let (b, r) = (drilled(0.5), 0.5);
    let done = blend(&b).unwrap();
    sound("hole", &done);
    let want = 40.0 - lune(11.0) + lune(6.0) - 2.0 * PI * r * r;
    let took = vol(&b) - vol(&done);
    assert!((took - want).abs() < 1e-6, "{took} against {want}");
    let refused = blend(&drilled(1.5));
    assert!(
        matches!(refused, Err(InsertError::BreaksThrough(_))),
        "{refused:?}"
    );
}
