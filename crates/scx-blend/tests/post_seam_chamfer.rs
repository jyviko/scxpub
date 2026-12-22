// Written for solidcorex. Apache-2.0.
//! The pin's #34267 (solidcraft#33623): a rounded bar (50 x 20 x 10, both ends round of radius
//! 10) with a post of radius 10 flush with its right end, chamfered 1 along its top rims, its
//! left end's arc and the post's foot. The pin's result turned on where the post's seam lay: with
//! the seam on the cusp at y = -10 it added 3.486.
//!
//! The volume, checked by quadrature. Beside the post the chamfered top stands at
//! `10 + min(max(0, 11 - rho), 9 - |y|)`, `rho` the distance from the post's axis: the foot's
//! cone and the two rims' planes. Its integral from x = -25 to the post's side, less the left
//! arc's `pi/2 (10 - 1/3)`, on the bar's and the post's `10000 + 2000 pi` is 16230.653924441.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::Brep;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};

use crate::sc::{block, chamfer, cylinder, edges_at, mm, sound, union, vol, with_cx};

/// The post, its seam along `(c, s)` from its axis.
fn post(c: f64, s: f64) -> Brep {
    let f = Frame::new(Point3::new(25.0, 0.0, 0.0), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    with_cx(|cx| scx_make::cylinder(&f, mm(10.0), mm(20.0), cx).unwrap().body)
}

/// Whether `v` is `want` to 1e-4; no number that is not finite is.
fn within(v: f64, want: f64) -> bool {
    (v - want).abs() <= 1e-4
}

#[test]
fn a_posts_seam_does_not_change_the_chamfer_of_its_foot() {
    let up = [0.0, 0.0, 1.0];
    let bar = union(
        &union(
            &block([-25.0, -10.0, 0.0], [50.0, 20.0, 10.0]),
            &cylinder([-25.0, 0.0, 0.0], up, 10.0, 10.0),
        ),
        &cylinder([25.0, 0.0, 0.0], up, 10.0, 10.0),
    );
    let want = 16_230.653_924_441;
    let mut failures = Vec::new();
    let mut first = None;
    for (c, s) in [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)] {
        let b = union(&bar, &post(c, s));
        let picks = edges_at(
            &b,
            &[
                [0.0, -10.0, 10.0],
                [0.0, 10.0, 10.0],
                [-35.0, 0.0, 10.0],
                [15.0, 0.0, 10.0],
            ],
        );
        match chamfer(&b, &picks, 1.0) {
            Ok(out) => {
                let v = vol(&out);
                sound(&format!("seam {c} {s}"), &out);
                if !within(v, want) {
                    failures.push(format!("seam {c} {s}: {v}, want {want}"));
                }
                // and each seam against the first (0 degrees), as the pin's test compares them
                let at_zero = *first.get_or_insert(v);
                if !within(v, at_zero) {
                    failures.push(format!("seam {c} {s}: {v}, with the seam at +x {at_zero}"));
                }
            }
            Err(e) => {
                failures.push(format!("seam {c} {s}: {e:?}"));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
