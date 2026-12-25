// Written for solidcorex. Apache-2.0.
//! A net that is a cylinder, a cone or a torus, continued round its axis without coming round
//! onto itself (row `PF8667`).

use core::f64::consts::{PI, TAU};

use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;

use super::{extend, extend_by_margin};
use crate::Surface;

/// The pieces a side of the box is read in: a net's span of a conic turns under half a turn, so
/// a step between two of them turns by far less.
const STEPS: u32 = 64;

/// The halvings that find where a side has turned as far as it may: the place only sizes the
/// box, a billionth of it is enough.
const HALVINGS: u32 = 30;

/// [`extend_by_margin`] of `s` over the face box `fb`, where [`crate::recognize`] proves `s` the
/// surface `known` there, stopped short of coming round onto itself: past each side the
/// continuation turns round `known`'s axis by at most half of the turn the face leaves open.
///
/// A net has no period to say so, so without this the wall of a bore open at a plate's side, 286
/// degrees of a cylinder, is continued past both sides over part of itself. Each point there has
/// two places on the net, and an edge's pcurve found from the wrong one runs off the net's end. The
/// margin does not bound it: the box is grown at the speed of the chord across the face, which is
/// short where the face goes nearly all the way round.
///
/// The pin stops at a quarter of the open turn (`analytic_extended_sides`). Half is what a net
/// with a period is given ([`super::grown_by_sides`]): the two sides then meet and no part of the
/// surface is out of reach. A sphere has no one axis and is continued as by [`extend_by_margin`];
/// so is every other kind.
///
/// perf: 64 points a direction, and 64 more a grown side; where a side is stopped, 30 times that.
#[must_use]
pub fn extend_short_of_itself(
    s: &Surface,
    fb: Extent2d,
    margin: f64,
    known: &Surface,
) -> (Surface, Extent2d) {
    let (grown, to) = extend_by_margin(s, fb, margin);
    let axis = match known {
        Surface::Cylinder(c) => c.frame(),
        Surface::Cone(c) => c.frame(),
        Surface::Torus(t) => t.frame(),
        _ => return (grown, to),
    };
    let (u, v) = (fb.x_interval(), fb.y_interval());
    let mid = |e: Extent1d| 0.5 * (e.min() + e.max());
    let along_u = |t: f64| Point2::new(t, mid(v));
    let along_v = |t: f64| Point2::new(mid(u), t);
    let (tu, tv) = (to.x_interval(), to.y_interval());
    let (u0, u1) = stopped(|a, b| turned(&grown, axis, along_u, a, b), u, tu);
    let (v0, v1) = stopped(|a, b| turned(&grown, axis, along_v, a, b), v, tv);
    if [u0, u1, v0, v1] == [tu.min(), tu.max(), tv.min(), tv.max()] {
        return (grown, to);
    }
    let Some(short) = Extent2d::from_bounds(u0, v0, u1, v1) else {
        return (grown, to);
    };
    match extend(s, short) {
        Ok(made) => (made.surface, short),
        Err(_) => (s.clone(), fb),
    }
}

/// The angle round `axis` that `s` turns from `a` to `b` along the line `at`.
fn turned(s: &Surface, axis: &Frame, at: impl Fn(f64) -> Point2, a: f64, b: f64) -> f64 {
    let angle = |t: f64| {
        let p = axis.to_local(s.point(at(t)));
        fmath::atan2(p.y, p.x)
    };
    let mut before = angle(a);
    let mut sum = 0.0;
    for i in 1..=STEPS {
        let now = angle(a + (b - a) * f64::from(i) / f64::from(STEPS));
        let step = now - before;
        sum += if step > PI {
            step - TAU
        } else if step < -PI {
            step + TAU
        } else {
            step
        };
        before = now;
    }
    sum.abs()
}

/// The ends of `to`, the box `from` grown, each drawn in to where `turned` past it is half of what
/// `from` leaves of a turn. A direction that does not turn (a ruling) is as it was.
fn stopped(turned: impl Fn(f64, f64) -> f64, from: Extent1d, to: Extent1d) -> (f64, f64) {
    let half = 0.5 * (TAU - turned(from.min(), from.max())).max(0.0);
    let end = |side: f64, out: f64| {
        if turned(side, out) <= half {
            return out;
        }
        let (mut within, mut past) = (side, out);
        for _ in 0..HALVINGS {
            let t = 0.5 * (within + past);
            if turned(side, t) <= half {
                within = t;
            } else {
                past = t;
            }
        }
        within
    };
    (end(from.min(), to.min()), end(from.max(), to.max()))
}
