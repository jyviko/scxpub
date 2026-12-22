// Written for solidcorex. Apache-2.0.
//! Where a curve leaves the tolerance between two places it is near a cone or a torus (PF7175).
//!
//! The roots and turns of the equation `F` ([`Target::equation`]) part the curve into stretches
//! where `F` is monotone. The distance from the surface is `|F| / m`: on a plane, cylinder or
//! sphere `m` depends on the distance alone, so the distance is monotone there too. On the
//! others `m` also grows with the place (on a cone it is twice the radius, near enough), so a
//! curve that runs towards the apex can go more than `tol` out between two events that are
//! both within it: a parabola that touches a cone, rises `1.05 tol` off it and crosses it again
//! has a root, a turn at `0.94 tol` and a root (t2 1222sF).
//!
//! [`part_strays`] reads each stretch between two near events. `|F|` over it is no more than at
//! its ends, so the distance is no more than that over the least `m`, enclosed over the
//! stretch; it is halved until the bound is within `tol` or a middle is farther. A place found
//! farther is a far event, and parts the run there.

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;

use super::{Event, Kind, Shape, Target, tuple};
use crate::error::SurfaceError;

/// Pieces one stretch is read in. Each halving halves the bound's slack, so what is undecided
/// past the cap is within about a thousandth of `tol` of it, and is left in the run.
const MAX_PIECES: u32 = 4096;

/// Adds a far event wherever `c` leaves `tol` between two neighbouring near events (`events`
/// are in order; `period` is a closed curve's, whose last and first are neighbours too). A turn
/// beside it at which `|F|` is largest, not least, no longer stands for a touch: the curve
/// comes back from the far place past it.
///
/// perf: nothing on a plane, cylinder or sphere; else two evaluations of the equation for each
/// two near neighbours, and the search only where they do not settle it.
///
/// # Errors
///
/// [`SurfaceError::Stopped`] and [`SurfaceError::Exhausted`].
pub(super) fn part_strays(
    c: &Curve,
    target: &Target,
    events: &mut Vec<Event>,
    period: Option<f64>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), SurfaceError> {
    if matches!(
        target.shape,
        Shape::Plane | Shape::Cylinder { .. } | Shape::Sphere { .. }
    ) {
        return Ok(());
    }
    let n = events.len();
    let mut far = Vec::new();
    let mut passed = Vec::new();
    for i in 0..n {
        let wraps = i + 1 == n;
        let j = if wraps { 0 } else { i + 1 };
        let (Some(&a), Some(&b)) = (events.get(i), events.get(j)) else {
            continue;
        };
        let to = match (wraps, period) {
            (false, _) => b.t,
            (true, Some(p)) => b.t + p,
            (true, None) => continue,
        };
        if !(a.near && b.near && a.t < to) {
            continue;
        }
        let Some(t) = stray(c, target, [a.t, to], tol, budget, stop)? else {
            continue;
        };
        let size = target.size_at(c, t);
        // The neighbour on the turn's other side.
        let beyond = |k: usize, up: bool| {
            let k = match (up, period) {
                (true, Some(_)) => (k + 1) % n,
                (true, None) => k + 1,
                (false, Some(_)) => (k + n - 1) % n,
                (false, None) => k.checked_sub(1)?,
            };
            events.get(k).map(|e| e.near)
        };
        for (k, e, up) in [(i, a, false), (j, b, true)] {
            if e.kind == Kind::Turn && beyond(k, up) == Some(true) && target.size_at(c, e.t) >= size
            {
                passed.push(k);
            }
        }
        let t = match (period, events.first()) {
            (Some(p), Some(first)) if t >= first.t + p => t - p,
            _ => t,
        };
        far.push(Event::new(c, target, t, Kind::Probe, tol));
    }
    if far.is_empty() {
        return Ok(());
    }
    for k in passed {
        if let Some(e) = events.get_mut(k) {
            e.kind = Kind::Probe;
        }
    }
    events.extend(far);
    events.sort_by(|a, b| a.t.total_cmp(&b.t).then(a.kind.cmp(&b.kind)));
    Ok(())
}

/// A place between `ends`, two near events with none between, where `c` is farther than `tol`
/// from the surface.
fn stray(
    c: &Curve,
    target: &Target,
    ends: [f64; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, SurfaceError> {
    let sizes = ends.map(|t| target.size_at(c, t));
    if target.within_anywhere(sizes[0].max(sizes[1])) <= tol {
        return Ok(None);
    }
    let mut pieces = vec![(ends, sizes)];
    let mut read = 0u32;
    while let Some(([a, b], [fa, fb])) = pieces.pop() {
        read += 1;
        if read > MAX_PIECES {
            break;
        }
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        if target.within_over(c, [a, b], fa.max(fb)) <= tol {
            continue;
        }
        let m = 0.5 * (a + b);
        if !(a < m && m < b) {
            continue;
        }
        if target.distance(target.axes.local(c.point(m))) > tol {
            return Ok(Some(m));
        }
        let fm = target.size_at(c, m);
        pieces.push(([m, b], [fm, fb]));
        pieces.push(([a, m], [fa, fm]));
    }
    Ok(None)
}

impl Target {
    /// `|F|` at the curve's point at `t`.
    fn size_at(&self, c: &Curve, t: f64) -> f64 {
        self.implicit(tuple(self.axes.local(c.point(t)))).0.abs()
    }

    /// The most the distance is wherever `|F|` is `size` or less, by the least `m` anywhere. A
    /// cone's is zero, at its apex; there `|rho - R| <= rho + R`, so the distance squared is no
    /// more than `|F|` (the point on the cone's own side of the apex; past it, no bound).
    fn within_anywhere(&self, size: f64) -> f64 {
        match self.shape {
            Shape::Plane | Shape::Cylinder { .. } | Shape::Sphere { .. } => 0.0,
            Shape::Cone { .. } => f64::INFINITY,
            Shape::Torus { big, small } => {
                let least = small * (big - small) * (big + small);
                if least > 0.0 {
                    size / least
                } else {
                    f64::INFINITY
                }
            }
            Shape::Hyperboloid { r, .. } | Shape::Oblique { r, .. } => size / (2.0 * r),
        }
    }

    /// The most the distance of `c` is over `[a, b]`, where `|F|` is `size` or less.
    fn within_over(&self, c: &Curve, [a, b]: [f64; 2], size: f64) -> f64 {
        let p = c.enclose_over(a, b);
        let o = self.axes.o;
        let off = [
            p.x - Ivl::from(o.x),
            p.y - Ivl::from(o.y),
            p.z - Ivl::from(o.z),
        ];
        let [x, y, z] = [self.axes.x, self.axes.y, self.axes.z].map(|v| {
            let [dx, dy, dz] = off;
            dx * Ivl::from(v.x) + dy * Ivl::from(v.y) + dz * Ivl::from(v.z)
        });
        let rho = (x.square() + y.square()).sqrt();
        let one = Ivl::from;
        let by = |least: f64| {
            if least > 0.0 {
                size / least
            } else {
                f64::INFINITY
            }
        };
        let most = match self.shape {
            Shape::Plane | Shape::Cylinder { .. } | Shape::Sphere { .. } => 0.0,
            Shape::Cone { r, k, .. } => {
                let radius = one(r) + one(k) * z;
                let n = (one(1.0) + one(k).square()).sqrt();
                if radius.lo >= 0.0 {
                    let m = (rho + radius) * n;
                    by(m.lo).min((Ivl::new(0.0, size) / n.square()).sqrt().hi)
                } else {
                    // The apex is a point of the cone.
                    (rho.square() + (radius / one(k)).square()).sqrt().hi
                }
            }
            Shape::Torus { big, small } => {
                let tube = ((rho - one(big)).square() + z.square()).sqrt() + one(small);
                let past = (rho + one(big)).square() + z.square() - one(small).square();
                if past.lo > 0.0 {
                    by((tube * past).lo)
                } else {
                    f64::INFINITY
                }
            }
            // As [`Target::distance`]'s: by the gradient, `2 r` at the least.
            Shape::Hyperboloid { r, c, .. } => {
                let along = one(c).square() * z;
                let g = (x.square() + y.square() + along.square()).sqrt();
                by(2.0 * g.lo.max(r))
            }
            Shape::Oblique { r, a, b, .. } => {
                let (sx, sy) = (x - one(a) * z, y - one(b) * z);
                let along = one(a) * sx + one(b) * sy;
                let g = (sx.square() + sy.square() + along.square()).sqrt();
                by(2.0 * g.lo.max(r))
            }
        };
        if most.is_nan() { f64::INFINITY } else { most }
    }
}

#[cfg(test)]
mod tests;
