// Written for solidcorex. Apache-2.0.
//! Lines against a cone (PF7294).
//!
//! A cone's one nappe with its inside is a convex solid, and the distance from a convex solid,
//! taken negative inside, is a convex function of the place. So along a line it falls to one place
//! and rises from it, or runs one way throughout. With an event at that place ([`Lowest`]) no
//! stretch between two events is farther out than its ends or farther in, and none passes the
//! tolerance but where they stand on two sides of it: no cell is read, on the wall, across it or
//! along the axis, where the squared equation touches zero without a sign.

use scx_curve::{Curve, Line};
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

/// The place of `c` between its first event and its last; `None` where `c` is no line or `target` no
/// cone; the inner `None` where there is no such place, as where the line runs into the cone, or out
/// of it, all along.
#[expect(clippy::option_option, reason = "no such pair, or no such place")]
pub(super) fn lowest(
    c: &Curve,
    target: &Target,
    [first, last]: [f64; 2],
    tol: f64,
) -> Option<Option<Lowest>> {
    let (Curve::Line(line), Shape::Cone { r, k, .. }) = (c, target.shape) else {
        return None;
    };
    // Away from the axis at `sqrt(p2)` for each unit of `t`, the wall at `rise`; by the axis at
    // `t0`, `m` off it.
    let (x, y, z) = target.axes.local(line.origin());
    let d = line.direction();
    let [dx, dy, dz] = [target.axes.x, target.axes.y, target.axes.z].map(|a| d.dot(a));
    let (p2, rise) = (dx * dx + dy * dy, k * dz);
    let past = p2 - rise * rise;
    if past.is_nan() || past <= 0.0 {
        return Some(None);
    }
    let t0 = -(x * dx + y * dy) / p2;
    let m = (x * dy - y * dx).abs() / p2.sqrt();
    let on = m * rise / (p2 * past).sqrt();
    let rho = fmath::hypot(m, p2.sqrt() * on);
    let foot = r + k * cone_foot(rho, z + dz * (t0 + on), r, k);
    let t = if foot > 0.0 {
        t0 + on
    } else {
        // Its nearest place is off the nappe: nearest the apex.
        -(x * dx + y * dy + (z + r / k) * dz) / (p2 + dz * dz)
    };
    // perf: most lines have it past an end, and what follows is five times the work so far.
    if t.is_nan() || t < first || t > last {
        return Some(None);
    }
    Some(told(line, target, foot > 0.0, tol).map(|near| Lowest { t, near }))
}

/// Whether the lowest place of `line`, on the cone's nappe or by its apex, is within `tol`: the inner
/// `None` where the numbers do not tell. The outer one where they do not tell that it turns at all:
/// no steeper than a ruling to its roundings, it turns `2^25` times as far along as it passes the
/// axis by, and is flat to a rounding of its length from there.
#[expect(clippy::option_option, reason = "no such place, or not told")]
fn told(line: &Line, target: &Target, nappe: bool, tol: f64) -> Option<Option<bool>> {
    let Shape::Cone { r, k, .. } = target.shape else {
        return None;
    };
    let ([x, y, z], [ex, ey, ez]) = target.axes.local_within(line.origin());
    let ([dx, dy, dz], [ax, ay, az]) = target.axes.along(line.direction());
    let of = Ivl::from;
    let (xi, yi, zi) = (around(x, ex), around(y, ey), around(z, ez));
    let (u, v, w) = (around(dx, ax), around(dy, ay), around(dz, az));
    let p2 = u.square() + v.square();
    if !nappe {
        let up = zi + of(r) / of(k);
        let across =
            (xi * v - yi * u).square() + (yi * w - up * v).square() + (up * u - xi * w).square();
        return Some(within((across / (p2 + w.square())).sqrt(), of(tol)));
    }
    if [dz, az, ax, ay] == [0.0; 4] && (dx == 0.0 || dy == 0.0) {
        // At one height and along an axis, its distance from the cone's axis is a coordinate: read
        // as a circle's centre is, by one comparison where it is stored exactly.
        let (m, off) = if dx == 0.0 { (x, ex) } else { (y, ey) };
        let place = Square {
            m: m.abs(),
            off,
            z,
            high: ez,
            radius: 0.0,
        };
        if let Some(near) = place.near(true, target, tol) {
            return Some(near);
        }
    }
    let past = p2 - (of(k) * w).square();
    if past.lo.is_nan() || past.lo <= 0.0 {
        return None;
    }
    let t0 = (of(0.0) - (xi * u + yi * v)) / p2;
    let m = size(xi * v - yi * u) / p2.sqrt();
    let wall = of(r) + of(k) * (zi + w * t0);
    let gap = size(m * (past / p2).sqrt() - wall);
    let lean = (of(1.0) + of(k).square()).sqrt();
    Some(within(gap, of(tol) * lean))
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
        let slack = 8.0 * f64::EPSILON * t.abs().max(1.0);
        if (events.iter()).any(|e| e.kind == Kind::Probe && (e.t - t).abs() <= slack) {
            // An end the caller knows to be apart from the cone: no touch.
            return Ok(());
        }
        let near = self.near.ok_or(SurfaceError::Undecided { t })?;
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
