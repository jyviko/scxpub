// Written for solidcorex. Apache-2.0.
//! Boxes of a surface's parameters proved to hold all of it about a point (row `PF7997`).
//!
//! [`ball_box`] sizes a box from the first partials at one point, doubled. That is no cover: on a
//! net whose parameters slow down beside the point, what lies within the reach runs on past the
//! box. A caller that proves something of every point within a reach takes its box from here.
//!
//! What is held is the sheet of the surface through the point. Another part of the surface that
//! comes back within the reach from farther off is not, and no caller may read it as held.

use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use super::touch_end::ball_box;

/// The parameters of a surface over a disc of a plane ([`chart_box`]).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Chart {
    /// The box the plane's coordinates are proved a chart over.
    pub(crate) over: Extent2d,
    /// The box in it that holds every point over the disc.
    #[allow(dead_code)] // read by the touch end's row, `PF7109`
    pub(crate) holds: Extent2d,
}

/// How often a cover's box is widened: each time by what the slowest parameters met so far ask
/// for, so a surface whose parameters slow down a hundredfold over the reach is still held.
const WIDENED: usize = 6;

/// The box `u` and `v` to each side of `at`, rounded outward: each side is at least as far from
/// `at` as asked.
fn about(at: Point2, [u, v]: [f64; 2]) -> Option<Extent2d> {
    let (x, y) = (
        Ivl::from(at.x) + Ivl::new(-u, u),
        Ivl::from(at.y) + Ivl::new(-v, v),
    );
    Extent2d::from_bounds(x.lo, y.lo, x.hi, y.hi)
}

/// The box of the parameters of `s` about `uv` over the disc of radius `reach` about `s(uv)` in the
/// plane of the first two of `frame`: the sheet of the surface through `s(uv)`, continued past its
/// domain by its end pieces where the disc runs past it, has a point over every point of the disc,
/// one in the box, and it is in `holds`. `None` where no box is proved.
///
/// Over a box where the plane's coordinates `x` have a regular Jacobian, `(u, v)` follows a straight
/// way over the disc from `uv` at the rate `J^-1 x'`, so no parameter goes farther than `reach` times
/// the greatest size its row of `J^-1` has over the box. Where that is within the distance to each
/// side of the box as it is stored, the way cannot leave it. The first box is [`ball_box`]'s, twice
/// what the rates at `uv` give; where the parameters slow down on the way (a net squeezed tenfold
/// beside a touch, say) it is widened to what the rates over it ask for, and they are read again.
// perf: one enclosure of the first partials per box, one box unless the parameters slow down by half.
pub(crate) fn chart_box(
    s: &Surface,
    uv: Point2,
    reach: f64,
    [e1, e2, _]: [Vec3; 3],
) -> Option<Chart> {
    let iv = |v: Vec3| Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z));
    let (e1, e2, reach) = (iv(e1), iv(e2), Ivl::from(reach));
    let first = ball_box(s, uv, reach.hi)?;
    let mut half = [0.5 * first.x_length(), 0.5 * first.y_length()];
    for _ in 0..WIDENED {
        let over = about(uv, half)?;
        let j = s.jet1_over(over)?;
        let (a11, a12, a21, a22) = (j.su.dot(e1), j.su.dot(e2), j.sv.dot(e1), j.sv.dot(e2));
        let det = a11 * a22 - a12 * a21;
        if !(det.lo > 0.0 || det.hi < 0.0) {
            return None;
        }
        let far = |p: Ivl, q: Ivl| (((p / det).square() + (q / det).square()).sqrt() * reach).hi;
        let need = [far(a22, a21), far(a12, a11)];
        // the lesser of the distances from `at` to the two sides, rounded down
        let room = |at: f64, lo: f64, hi: f64| {
            let at = Ivl::from(at);
            (at - Ivl::from(lo)).lo.min((Ivl::from(hi) - at).lo)
        };
        if need[0] <= room(uv.x, over.x_min(), over.x_max())
            && need[1] <= room(uv.y, over.y_min(), over.y_max())
        {
            let holds = about(uv, need)?;
            return Some(Chart { over, holds });
        }
        half = [half[0].max(1.125 * need[0]), half[1].max(1.125 * need[1])];
    }
    None
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use std::sync::Arc;

    use scx_num::frame::Frame;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Plane;

    use super::super::{crossing_reach, height_hessian};
    use super::*;

    const FRAME: [Vec3; 3] = [Vec3::X, Vec3::Y, Vec3::Z];

    /// A cubic by linear net over `[-80, 80]` each way, `y` its `v`: its `x` runs as `u` within
    /// `even` of the middle and a tenth as fast beyond, and its height is `z` of that `x`, both at
    /// the control points. Between two knots each is in its control points' hull.
    fn slowed(even: f64, z: impl Fn(f64) -> f64) -> Surface {
        let mut us = vec![-80.0; 3];
        us.extend((-160..=160).map(|i| 0.5 * f64::from(i)));
        us.extend([80.0; 3]);
        let rows = us.len() - 4;
        let points = us
            .windows(3)
            .skip(1)
            .take(rows)
            .flat_map(|w| {
                let u = w.iter().sum::<f64>() / 3.0;
                let near = u.clamp(-even, even);
                let x = near + (u - near) / 10.0;
                [-80.0, 80.0].map(|y| [x, y, z(x)])
            })
            .collect();
        let net = Net::new(rows, 2, points).unwrap();
        let across = KnotVector::new(1, vec![-80.0, -80.0, 80.0, 80.0]).unwrap();
        let us = KnotVector::new(3, us).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(us, across, net, None).unwrap()))
    }

    /// The box of a disc is rounded outward: where a unit of the parameters is some ulps only, the
    /// sum of the middle and the reach falls short of it (t2 1246I).
    #[test]
    fn a_chart_s_box_is_rounded_outward() {
        let at = 1.5 * scx_num::fmath::powi(2.0, 40);
        let ulp = at.next_up() - at;
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let reach = 1.125 * ulp;
        let chart = chart_box(&plane, Point2::new(at, 0.0), reach, FRAME).unwrap();
        for b in [chart.over, chart.holds] {
            assert!(b.x_max() - at >= reach, "{b:?}");
            assert!(at - b.x_min() >= reach, "{b:?}");
        }
        assert!(at + reach - at < reach);
    }

    /// The height's bend over a disc holds a ridge past the box the partials at the middle ask for,
    /// where the net's parameters slow down on the way to it.
    #[test]
    fn a_ridge_past_where_the_parameters_slow_down_is_in_the_bend() {
        let foot = Point2::new(0.0, 0.0);
        let ridged = slowed(5.0, |x| if (6.0..6.4).contains(&x) { 0.01 } else { 0.0 });
        let top = ridged.point(Point2::new(17.0, 0.0));
        assert!(top.z > 0.009 && top.x < 6.3, "{top:?}");
        // the partials at the middle ask for 13, where x is 5.8 only
        let reach = 6.5;
        assert!(ball_box(&ridged, foot, reach).unwrap().x_max() <= 13.0);
        let chart = chart_box(&ridged, foot, reach, FRAME).unwrap();
        assert!(chart.holds.x_max() >= 20.0, "{chart:?}");
        // from no height and no slope, a height `h` at `x` takes a bend of `2 h / x^2`
        let h = height_hessian(&ridged, foot, reach, FRAME);
        let bends = |h: [Ivl; 3]| h[0].hi * top.x * top.x >= 2.0 * top.z;
        assert!(h.is_none_or(bends), "{h:?}");
    }

    /// Two walls touch at the middle, one bent away from the other until that one follows it, past
    /// the box the partials at the middle ask for: the strip they stand within a gap over runs on,
    /// and is not ended by the bend at the middle.
    #[test]
    fn a_strip_past_where_the_parameters_slow_down_is_not_ended() {
        let foot = Point2::new(0.0, 0.0);
        // the bent wall: `z = x^2 / 20`
        let xs = KnotVector::new(2, vec![-60.0, -60.0, -60.0, 60.0, 60.0, 60.0]).unwrap();
        let ys = KnotVector::new(1, vec![-60.0, -60.0, 60.0, 60.0]).unwrap();
        let points = [(-60.0, 180.0), (0.0, -180.0), (60.0, 180.0)]
            .iter()
            .flat_map(|&(x, z)| [-60.0, 60.0].map(|y| [x, y, z]))
            .collect();
        let net = Net::new(3, 2, points).unwrap();
        let bent = Surface::Nurbs(Arc::new(NurbsSurface::new(xs, ys, net, None).unwrap()));
        assert!((bent.point(Point2::new(10.0, 0.0)).z - 5.0).abs() < 1e-12);
        let gap = 5.0;
        let read = |wall: &Surface| crossing_reach([wall, &bent], [foot; 2], Vec3::Y, gap);
        // over a flat wall the strip ends where `x^2 / 20` is the gap
        let flat = read(&Surface::Plane(Plane::new(Frame::WORLD))).unwrap();
        assert!((flat - 10.0).abs() < 1e-6, "{flat}");
        // the other follows from x = 8 on, 3.2 under it: they stand within the gap at 11 still
        let follows = slowed(4.0, |x| (x * x / 20.0 - 3.2).max(0.0));
        let at = follows.point(Point2::new(74.0, 0.0));
        assert!((at.x - 11.0).abs() < 1e-9, "{at:?}");
        assert!((at.x * at.x / 20.0 - at.z).abs() < gap, "{at:?}");
        let w = read(&follows);
        assert!(w.is_none_or(|w| w >= 11.0), "{w:?}");
    }
}
