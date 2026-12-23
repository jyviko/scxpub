// Written for solidcorex. Apache-2.0.
//! A plane against a bevel whose rim stands a few `1e-6` off it, within the coincidence
//! (row PF7189, review 1222vP's two controls). The bevel rises at 0.3 from a closed rim of
//! radius 20. With the rim `6e-6` under the plane all round, the crossing is one circle
//! `2e-5` further out, two coincidences from the rim. With the rim `6e-6 cos 2 theta` under
//! it, the bevel crosses the plane beside two stretches of the rim and stays above it
//! beside the other two: two arcs, each from the rim to the rim. The rim is no part of the
//! answer in either, although all of it lies within the coincidence of the plane.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use super::super::Survey;
use super::super::field;

const DIP: f64 = 6e-6;
const SLOPE: f64 = 0.3;

/// The bevel: `v` outward from radius 20 to 21, `u` once round, at height
/// `SLOPE (r - 20) - dip`; `dip` is `DIP` all round, or runs through `DIP`, 0, `-DIP`, 0 twice.
fn ring(varies: bool) -> Surface {
    let mut knots = vec![0.0; 3];
    knots.extend((1..8).flat_map(|i| [f64::from(i) / 8.0; 2]));
    knots.extend([1.0; 3]);
    let half = fmath::cos(core::f64::consts::PI / 8.0);
    let dips = [1.0, 1.0, 0.0, -1.0, -1.0, -1.0, 0.0, 1.0];
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for i in 0..17_u32 {
        let odd = i % 2 == 1;
        let a = core::f64::consts::TAU * f64::from(i % 16) / 16.0;
        let far = if odd { 1.0 / half } else { 1.0 };
        let dip = DIP * if varies { dips[(i % 8) as usize] } else { 1.0 };
        for r in [20.0, 21.0] {
            points.push([
                r * far * fmath::cos(a),
                r * far * fmath::sin(a),
                SLOPE * (r - 20.0) - dip,
            ]);
            weights.push(if odd { half } else { 1.0 });
        }
    }
    let net = NurbsSurface::new(
        KnotVector::new(2, knots).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(17, 2, points).unwrap(),
        Some(Net::new(17, 2, weights).unwrap()),
    );
    Surface::Nurbs(Arc::new(net.unwrap()))
}

/// The field path's branches, in either order of the two: each one's length and the least
/// and greatest `v` it reaches on the bevel. The path answers by itself, no march after it.
fn section(varies: bool, plane_first: bool) -> Vec<[f64; 3]> {
    let (plane, net) = (Surface::Plane(Plane::new(Frame::WORLD)), ring(varies));
    let wide = Extent2d::from_bounds(-30.0, -30.0, 30.0, 30.0).unwrap();
    let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let (a, ae, b, be) = if plane_first {
        (&plane, &wide, &net, &uv)
    } else {
        (&net, &uv, &plane, &wide)
    };
    let exact = Accuracy::new(Length::from_mm(0.0)).unwrap();
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let survey = Survey::new(a, ae, b, be, [exact; 2], res, &mut budget, &stop).unwrap();
    let found = survey.candidates();
    let t = field::trace(
        found,
        [a, b],
        [ae, be],
        found.floor(),
        1e-5,
        &[],
        &mut budget,
        &stop,
    )
    .unwrap_or_else(|e| panic!("varies {varies} plane first {plane_first}: {e:?}"))
    .unwrap();
    assert!(t.touches.is_empty() && t.coincident.is_empty(), "{t:?}");
    let mut out: Vec<[f64; 3]> = t
        .branches
        .iter()
        .map(|b| {
            let on = &b.pcurves[usize::from(plane_first)];
            let d = b.curve.domain();
            let c = scx_curve::Curve::Nurbs(Arc::clone(&b.curve));
            let at = |k: u32| d.min() + (d.max() - d.min()) * f64::from(k) / 512.0;
            let len = (0..512)
                .map(|k| c.point(at(k + 1)).distance(c.point(at(k))))
                .sum();
            let v = |k| on.point(at(k)).y;
            [
                len,
                (0..=512).map(v).fold(f64::INFINITY, f64::min),
                (0..=512).map(v).fold(0.0, f64::max),
            ]
        })
        .collect();
    out.sort_by(|x, y| x[0].total_cmp(&y[0]));
    out
}

/// The crossing is the circle of radius `20 + DIP / SLOPE`, not the rim: in `v`, 2e-5 out,
/// which no bound of the answer (1e-5 at a slope of 0.3) reaches the rim from.
#[test]
fn a_rim_wholly_under_the_plane_leaves_the_circle_beside_it() {
    for first in [false, true] {
        let s = section(false, first);
        assert_eq!(s.len(), 1, "{s:?}");
        let around = core::f64::consts::TAU * (20.0 + DIP / SLOPE);
        // the chords of 512 steps fall short of the circle by (2 pi / 512)^2 / 24 of it
        assert!((s[0][0] - around).abs() < 1e-3, "{s:?} {around}");
        assert!((s[0][1] - DIP / SLOPE).abs() < 1e-7, "{s:?}");
        assert!((s[0][2] - DIP / SLOPE).abs() < 1e-7, "{s:?}");
    }
}

/// Two arcs, over the two quarters of the rim that lie under the plane, each as far out as
/// the whole circle at its middle and on the rim at its ends; none over the other quarters.
#[test]
fn a_rim_that_crosses_the_plane_leaves_an_arc_over_each_part_under_it() {
    for first in [false, true] {
        let s = section(true, first);
        assert_eq!(s.len(), 2, "{s:?}");
        for a in &s {
            // a quarter of the way round, to the chords' and the ends' error
            let quarter = 10.0 * core::f64::consts::PI;
            assert!((a[0] - quarter).abs() < 1e-3, "{a:?} {quarter}");
            assert!(a[1].abs() < 1e-7, "{a:?}");
            assert!((a[2] - DIP / SLOPE).abs() < 1e-7, "{a:?}");
        }
    }
}
