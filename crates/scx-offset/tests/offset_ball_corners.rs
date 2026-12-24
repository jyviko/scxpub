// Written for solidcorex. Apache-2.0.
//! A block's top moved with its rim's rounds, which end on ball corners (solidcore's #3755 by
//! #33597; row PF7800): the upright edges rounded 12 and the rim rounded alike, or nearly alike.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_brep::Brep;
use scx_check::{Class, Scope};
use scx_surface::blend::Section;

use crate::sc_b12::{block, chain, counts, edges_at, fillet, mm, offset_at, rel, vol, with_cx};

/// A block 42 x 44 x 40 with its upright edges rounded 12 and its rim `r`.
fn rounded(r: f64) -> Brep {
    let b = block([0.0; 3], [42.0, 44.0, 40.0]);
    let upright = [[0.0, 0.0], [42.0, 0.0], [0.0, 44.0], [42.0, 44.0]].map(|[x, y]| [x, y, 20.0]);
    let b = fillet(&b, &upright, 12.0);
    let ask = BlendAsk {
        edges: chain(&b, &edges_at(&b, &[[21.0, 0.0, 40.0]])),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend_with(&b, &[ask], &BlendOptions::default(), cx))
        .unwrap()
        .done
        .body
}

/// Only the prism part grows: by the rounded rectangle's area, `42 44 - (4 - pi) 12^2`, times the
/// move.
#[test]
fn a_rim_with_ball_corners_follows_the_moved_top() {
    let area = 42.0 * 44.0 - (4.0 - PI) * 144.0;
    let mut wrong = Vec::new();
    for r in [12.0, 11.9] {
        let b = rounded(r);
        for by in [22.0, -5.0] {
            let want = vol(&b) + by * area;
            let made = match offset_at(&b, &[([21.0, 22.0, 40.0], by)]) {
                Ok(b) => b,
                Err(e) => {
                    wrong.push(format!("rim {r} by {by}: {e:?}"));
                    continue;
                }
            };
            let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
            let clean = report.is_clean() && report.class == Class::Solid;
            let faces = (counts(&made)[0], counts(&b)[0]);
            if !clean || rel(vol(&made), want) > 1e-9 || faces.0 != faces.1 {
                wrong.push(format!(
                    "rim {r} by {by}: {} for {want}, faces {faces:?}, {report:?}",
                    vol(&made)
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
