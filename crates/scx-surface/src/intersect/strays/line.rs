// Written for solidcorex. Apache-2.0.
//! Lines against a cone (PF7294).
//!
//! A cone's one nappe with its inside is a convex solid, and the distance from a convex solid,
//! taken negative inside, is a convex function of the place. So along a line it falls to one place
//! and rises from it, or runs one way throughout. With an event at that place ([`Lowest`]) no
//! stretch between two events is farther out than its ends or farther in, and none passes the
//! tolerance but where they stand on two sides of it: no cell is read, on the wall, across it or
//! along the axis, where the squared equation touches zero without a sign.

use scx_curve::Curve;
use scx_num::fmath;
use scx_num::interval::Ivl;

use super::super::{Event, Kind, Shape, Target, cone_foot};
use super::circle::{Square, around, size, within};
use crate::error::SurfaceError;

/// The place of a line farthest into a cone, or nearest it from outside.
pub(super) struct Lowest {
    pub(super) t: f64,
    /// Whether it is within the tolerance; `None` where the numbers do not tell.
    pub(super) near: Option<bool>,
}

/// `None` where `c` is no line or `target` no cone; the inner `None` where the line runs into the
/// cone, or out of it, all along.
#[expect(clippy::option_option, reason = "no such pair, or no such place")]
pub(super) fn lowest(c: &Curve, target: &Target, tol: f64) -> Option<Option<Lowest>> {
    let (Curve::Line(line), Shape::Cone { r, k, .. }) = (c, target.shape) else {
        return None;
    };
    let ([x, y, z], [ex, ey, ez]) = target.axes.local_within(line.origin());
    let ([dx, dy, dz], [ax, ay, az]) = target.axes.along(line.direction());
    let of = Ivl::from;
    let (xi, yi, zi) = (around(x, ex), around(y, ey), around(z, ez));
    let (u, v, w) = (around(dx, ax), around(dy, ay), around(dz, az));
    // Away from the axis at `sqrt(p2)`, the wall at `rise`, for each unit of `t`.
    let p2 = u.square() + v.square();
    let rise = of(k) * w;
    let past = p2 - rise.square();
    if past.lo.is_nan() || past.lo <= 0.0 {
        // No steeper than a ruling to its roundings: were it to turn, that is `2^25` times as far
        // along as it passes the axis by, and it is flat to a rounding of its length from there.
        return Some(None);
    }
    // By the axis at `t0`, `m` off it.
    let t0 = (of(0.0) - (xi * u + yi * v)) / p2;
    let m = size(xi * v - yi * u) / p2.sqrt();
    let on = m.mid() * rise.mid() / (p2.mid() * past.mid()).sqrt();
    let t = t0.mid() + on;
    let rho = fmath::hypot(m.mid(), p2.mid().sqrt() * on);
    let lowest = |t: f64, near: Option<bool>| Some(Some(Lowest { t, near }));
    if r + k * cone_foot(rho, z + dz * t, r, k) > 0.0 {
        if dz == 0.0 && az == 0.0 {
            // At one height, a point's comparison at the axis's side: a circle's of no radius.
            let level = dx == 0.0 || dy == 0.0;
            let place = Square {
                m: if dx == 0.0 { x.abs() } else { y.abs() },
                off: if dx == 0.0 { ex } else { ey },
                z,
                high: ez,
                radius: 0.0,
            };
            if level
                && [ax, ay] == [0.0; 2]
                && let Some(near) = place.near(true, target, tol)
            {
                return lowest(t, near);
            }
        }
        let wall = of(r) + of(k) * (zi + w * t0);
        let gap = size(m * (past / p2).sqrt() - wall);
        let lean = (of(1.0) + of(k).square()).sqrt();
        return lowest(t, within(gap, of(tol) * lean));
    }
    // Its nearest place is off the nappe: nearest the apex.
    let up = zi + of(r) / of(k);
    let long2 = p2 + w.square();
    let t = (of(0.0) - (xi * u + yi * v + up * w)) / long2;
    let across =
        (xi * v - yi * u).square() + (yi * w - up * v).square() + (up * u - xi * w).square();
    lowest(t.mid(), within((across / long2).sqrt(), of(tol)))
}

impl Lowest {
    /// Puts an event at the place, a turn: that of the equation beside it, no root between, is moved
    /// there, as a circle's is ([`super::circle::Turns::place`]).
    ///
    /// # Errors
    ///
    /// [`SurfaceError::Undecided`] where the numbers do not tell whether the place is within the
    /// tolerance.
    pub(super) fn place(
        &self,
        c: &Curve,
        target: &Target,
        events: &mut Vec<Event>,
        tol: f64,
    ) -> Result<(), SurfaceError> {
        let t = self.t;
        let (Some(first), Some(last)) = (events.first(), events.last()) else {
            return Ok(());
        };
        if t.is_nan() || t < first.t || t > last.t {
            return Ok(());
        }
        let near = self.near.ok_or(SurfaceError::Undecided { t })?;
        let slack = 8.0 * f64::EPSILON * t.abs().max(1.0);
        let mut there = false;
        for e in events.iter_mut().filter(|e| (e.t - t).abs() <= slack) {
            e.near = near;
            there = true;
        }
        let low = Event {
            near,
            ..Event::new(c, target, t, Kind::Turn, tol)
        };
        let rooted = |s: f64| {
            let (a, b) = (s.min(t), s.max(t));
            events
                .iter()
                .any(|e| e.kind == Kind::Root && a <= e.t && e.t <= b)
        };
        // (The equation is a quadratic: one turn.)
        let turn = events
            .iter()
            .position(|e| e.kind == Kind::Turn && !rooted(e.t));
        if let Some(turn) = turn.and_then(|i| events.get_mut(i)) {
            *turn = low;
        } else if !there {
            events.push(low);
        }
        events.sort_by(|a, b| a.t.total_cmp(&b.t).then(a.kind.cmp(&b.kind)));
        Ok(())
    }
}
