// Written for solidcorex. Apache-2.0.
//! A chamfer that runs on from a straight edge round the rounded end of a leaning wall (pin
//! #36947, row `PF7802`).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, InsertError, Size};
use scx_bodyq::{ChainAngles, tangent_edge_chain};
use scx_brep::{Brep, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::Vec3;
use scx_planar::Segment;
use scx_surface::blend::Section;

use crate::sc::{
    block, chamfer, common, cut, edge_at, extrude_in, extrude_xy, frame, line, mm, p2, polygon,
    round, sound, vol, with_cx,
};

/// The `(y, z)` profile along x from `x0` to `x1`.
fn laid_along_x(profile: Vec<Segment>, x0: f64, x1: f64) -> Brep {
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    extrude_in(&f, profile, vec![], x0, x1)
}

/// The tangent chain of `picks` at one `angle` (radians).
fn chain_at(b: &Brep, picks: &[EdgeId], angle: f64) -> Vec<EdgeId> {
    tangent_edge_chain(
        b,
        picks,
        &[],
        ChainAngles::one(angle),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .edges
}

/// `edges` chamfered `d1` along the face of each that faces up more and `d2` along the other
/// (the pin's `chamfer_sides_facing(.., [0, 0, 1])`).
fn chamfer_facing_up(b: &Brep, edges: &[EdgeId], d1: f64, d2: f64) -> Result<Brep, InsertError> {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let leans: Vec<_> = edges
        .iter()
        .map(|&e| {
            let pair =
                scx_blend::edge_faces_along(b, e, up, &mut Budget::unlimited(), &Stop::new());
            (e, pair.unwrap())
        })
        .collect();
    let sides = scx_blend::sides_kept_along_chains(b, &leans).unwrap();
    let asks: Vec<BlendAsk> = edges
        .iter()
        .zip(sides)
        .map(|(&e, along)| BlendAsk {
            edges: vec![e],
            size: Size::Chamfer(scx_blend::Chamfer::Distances {
                first: mm(d1),
                second: mm(d2),
                along,
            }),
            section: Section::Chord,
        })
        .collect();
    with_cx(|cx| scx_blend::blend(b, &asks, cx).map(|d| d.done.body))
}

/// How the bar's top is drawn: flat, then a parabola; or one curve, flat to `t^4` at its start.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Top {
    TwoCurves,
    OneCurve,
}

/// A bar along x, 16 wide, its top flat at `y = -8` and bent up, its end leaning `lean` off
/// square and rounded 2 along the top.
fn slanted_bar(lean: f64, top: Top) -> Brep {
    let mut profile = vec![
        line([-8.0, 8.0], [-8.0, 0.0]),
        line([-8.0, 0.0], [8.0, 0.0]),
        line([8.0, 0.0], [8.0, 11.0]),
    ];
    let pick_y = match top {
        Top::TwoCurves => {
            let (a, b, c) = ([0.7925, 8.0], [5.271, 8.0], [8.0, 11.0]);
            let third =
                |p: [f64; 2], q: [f64; 2]| p2((p[0] + 2.0 * q[0]) / 3.0, (p[1] + 2.0 * q[1]) / 3.0);
            profile.push(Segment::cubic(
                p2(8.0, 11.0),
                third(c, b),
                third(a, b),
                p2(a[0], a[1]),
            ));
            profile.push(line(a, [-8.0, 8.0]));
            -3.644_875
        }
        Top::OneCurve => {
            let q = [8.0, 6.0, 3.0, 0.0, -4.0, -8.0];
            let z = [11.0, 9.0, 8.0, 8.0, 8.0, 8.0];
            let controls: Vec<_> = (0..6).map(|i| p2(q[i], z[i])).collect();
            let top = Segment::bezier(&controls).unwrap();
            profile.push(top);
            top.point_at(0.8).x
        }
    };
    let bar = laid_along_x(profile, -20.0, 20.0);
    let t = fmath::tan(lean);
    let past = extrude_xy(
        polygon(&[
            [-30.0 * t, -30.0],
            [60.0, -30.0],
            [60.0, 30.0],
            [30.0 * t, 30.0],
        ]),
        vec![],
        -5.0,
        35.0,
    );
    let b = cut(&bar, &past);
    let z = 8.0
        + match top {
            Top::TwoCurves => 0.0,
            // Bernstein at 0.2 from the flat end
            Top::OneCurve => 5.0 * fmath::powi(0.2, 4) * 0.8 + 3.0 * fmath::powi(0.2, 5),
        };
    let e = edge_at(&b, [pick_y * t, pick_y, z]);
    // the top is two faces where it is two curves: the end's top edge is their tangent chain
    round(&b, &chain_at(&b, &[e], 0.17), 2.0).unwrap()
}

/// The chamfer `d` of the top's straight edge, which runs on round the end's round and down its
/// upright edge.
fn chamfered_bar(b: &Brep, d: f64, by_sides: bool) -> Brep {
    let chain = chain_at(b, &[edge_at(b, [-10.0, -8.0, 8.0])], 0.17);
    assert_eq!(chain.len(), 3, "the chain");
    let got = if by_sides {
        chamfer_facing_up(b, &chain, d, d)
    } else {
        chamfer(b, &chain, d)
    }
    .unwrap();
    sound("chamfer", &got);
    got
}

/// The straight edge's faces meet square and the upright's at 90 degrees less the lean, so a
/// chamfer held at one offset is right on one of them only: 0.888 mm3 along the top for 0.8 at 3
/// degrees. It takes `d^2 / 2` by the mm along the top and `d^2 / 2 cos(lean)` up the end, for every
/// lean, for both ways to draw the same kind of top. Drawn as one curve, a lean past square was then
/// refused (`CornerSolve`): the seam it rolls over stands 1e-8 off the spline.
#[test]
fn a_chamfer_running_on_into_a_leaning_end_keeps_its_size() {
    let d = 0.4;
    for top in [Top::TwoCurves, Top::OneCurve] {
        for lean in [-3.0_f64, -0.5, 0.0, 0.5, 1.0, 3.0].map(f64::to_radians) {
            let b = slanted_bar(lean, top);
            for by_sides in [true, false] {
                let got = chamfered_bar(&b, d, by_sides);
                let taken = |lo: [f64; 3], size: [f64; 3]| {
                    let slab = block(lo, size);
                    vol(&common(&b, &slab)) - vol(&common(&got, &slab))
                };
                let along = taken([-15.0, -9.0, 6.0], [10.0, 3.0, 3.0]);
                let upright = taken([-6.0, -9.0, 1.0], [12.0, 3.0, 4.0]);
                let want = [d * d / 2.0 * 10.0, d * d / 2.0 * fmath::cos(lean) * 4.0];
                assert!(
                    (along - want[0]).abs() < 1e-5 && (upright - want[1]).abs() < 1e-5,
                    "{top:?} lean {lean} by sides {by_sides}: {along}, {upright} for {want:?}"
                );
            }
        }
    }
}
