// Written for solidcorex. Apache-2.0.
//! An exporter's NURBS circle as the edge of a circle ([`circle_edge`]): a rational B-spline
//! that is exactly a circle or an arc of one ([`spline_circle`], the pin's
//! `topology::swept::spline_circle`, PF1123, at home in `scx-surface` with the swept surfaces
//! it also serves).

use core::f64::consts::TAU;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::Point3;
pub(crate) use scx_surface::{SplineCircle, spline_circle};

/// The slack, in radians, of reading a spline's swept angle and an edge's arc on it (the
/// pin's `1e-9 * TAU` and `1e-9` per sample step).
const ANGLE_SLACK: f64 = 1e-9 * TAU;

/// The circle of the edge from `ps` to `pe` on the NURBS curve `curve`, when the curve is a
/// rational spline that is exactly a circle sweeping at most one turn ([`spline_circle`]) and
/// the edge's arc lies on it (the pin's `topology::circle_edge`): a closed edge (`closed`, one
/// vertex at both ends) on a spline that closes in one turn, or an open one whose arc the
/// spline sweeps, run the way `same_sense` says. `None` otherwise: the edge stays on the
/// file's spline, which it is exactly.
///
/// A spline that stops at an end, its two control points there one point, stays the spline too
/// (row `PF6392`; the pin reads its circle): the circle's angle runs as the square of the
/// spline's parameter there, so on a face written on that parameter the circle has no pcurve
/// that is smooth at the end, and none can be fitted.
pub(crate) fn circle_edge(
    curve: &Curve,
    [ps, pe]: [Point3; 2],
    same_sense: bool,
    closed: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Curve> {
    let Curve::Nurbs(n) = curve else {
        return None;
    };
    let stops = |ends: Option<&[[f64; 3]; 2]>| ends.is_some_and(|[p, q]| p == q);
    if stops(n.points().first_chunk()) || stops(n.points().last_chunk()) {
        return None;
    }
    let SplineCircle { circle, swept, .. } = spline_circle(n, budget, stop)?;
    if swept.is_nan() || swept > TAU + ANGLE_SLACK {
        return None;
    }
    let f = circle.frame();
    let angle = |p: Point3| {
        let w = p - f.origin();
        fmath::atan2(w.dot(f.y().as_vec()), w.dot(f.x().as_vec())).rem_euclid(TAU)
    };
    let (ts, te) = (angle(ps), angle(pe));
    let turn = |d: f64| d.rem_euclid(TAU);
    let span = |from: f64, to: f64| if closed { TAU } else { turn(to - from) };
    let (lo, d) = if same_sense {
        (ts, span(ts, te))
    } else {
        (te, span(te, ts))
    };
    if d.is_nan() || d <= 0.0 {
        return None;
    }
    // The circle starts at the spline's start: the arc lies on the spline when it ends within
    // the angle the spline sweeps.
    let from = if lo > TAU - ANGLE_SLACK { lo - TAU } else { lo };
    let on = if closed {
        (swept - TAU).abs() <= ANGLE_SLACK
    } else {
        from + d <= swept + ANGLE_SLACK
    };
    on.then_some(Curve::Circle(circle))
}

#[cfg(test)]
mod tests;
