// Written for solidcorex. Apache-2.0.
//! Circles whose distance from a cone or torus turns only at known places: one square to the
//! axis, and one in a plane through it.
//!
//! These run at the tolerance by construction (a rod set `tol` past a rim, a ball `tol` past a
//! wall), where no bound of a cell can tell a tie. Between the places where the distance turns
//! ([`Extreme`]) it is monotone and no larger than at the two ends, so nothing between needs a bound;
//! and at such a place it is told by the circle's centre.

use core::f64::consts::{PI, TAU};

use scx_curve::Curve;
use scx_num::eft::{two_prod, two_sum};
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;

use super::super::{Event, Kind, Shape, Target, cone_foot};
use crate::error::SurfaceError;

/// How far a sum of a few products of stored directions may be off, over their size.
const TILT: f64 = 8.0 * f64::EPSILON;

/// A place where a circle's distance from the surface turns.
struct Extreme {
    t: f64,
    /// Out from the axis on the place's side, where the circle has places on two.
    side: Option<Vec3>,
    /// Whether it is within the tolerance; `None` where the numbers do not tell.
    near: Option<bool>,
}

/// Between which places a circle's distance is monotone.
enum How {
    /// All of it at one distance, exactly.
    About,
    /// Square to the axis: the distance is a function of the distance `rho` from the axis.
    Square {
        /// How deep inside a torus's tube it runs at the tube's middle; nothing on a cone.
        depth: f64,
        /// Its centre's distance from the axis, and height.
        m: f64,
        z: f64,
        /// Where it is farthest from the axis.
        out: f64,
        /// No less than how far its places stand from those of the circle so told.
        off: f64,
    },
    /// So near to being about the axis that it is not told where it is farthest from it: whether
    /// all it can reach is within the tolerance.
    Band(bool),
    /// In a plane through the axis: its centre `s` out and `z` up, the unit way out, and the
    /// circle's own directions in that plane.
    Meridian {
        s: f64,
        z: f64,
        x: [f64; 2],
        y: [f64; 2],
        /// No less than how far a place of the circle stands from the one in that plane it is
        /// read as.
        off: f64,
        /// Where it is all but about a torus's tube's middle, and turns nowhere that can be told:
        /// the side of the axis, and how far from the surface it is there at most.
        about: Option<(f64, f64)>,
    },
}

/// A circle by where its distance turns.
pub(super) struct Turns {
    extremes: Vec<Extreme>,
    how: How,
    radius: f64,
}

impl Turns {
    /// `None` for any other curve, and on any other surface but where the circle is about its axis.
    pub(super) fn of(c: &Curve, target: &Target, tol: f64) -> Option<Self> {
        let Curve::Circle(k) = c else {
            return None;
        };
        let radius = k.radius().mm();
        let ([nx, ny, nz], [ex, ey, _]) = target.axes.along(*k.frame().z());
        let ([x, y, z], [cx, cy, cz]) = target.axes.local_within(k.frame().origin());
        let axis = target.axes.z;
        let normal = k.frame().z().as_vec();
        // Square to the axis exactly: the same stored direction, or no part of it beside.
        let square = normal == axis || normal == -axis || [nx, ny, ex, ey] == [0.0; 4];
        // (An oblique cylinder is not turned about its axis.)
        let turned = !matches!(target.shape, Shape::Oblique { .. });
        if turned && square && [x, y, cx, cy] == [0.0; 4] {
            return Some(Self {
                extremes: Vec::new(),
                how: How::About,
                radius,
            });
        }
        if !matches!(target.shape, Shape::Cone { .. } | Shape::Torus { .. }) {
            return None;
        }
        let ([ax, ay, az], ea) = target.axes.along(*k.frame().x());
        let ([bx, by, bz], eb) = target.axes.along(*k.frame().y());
        let sign = k.sense().sign();
        let m = fmath::hypot(x, y);
        // Where the circle stands out from its centre along `d`.
        let at = |[dx, dy, dz]: [f64; 3]| {
            fmath::atan2(
                sign * (dx * bx + dy * by + dz * bz),
                dx * ax + dy * ay + dz * az,
            )
        };
        if square {
            let mut out = Vec::with_capacity(2);
            let place = Square {
                m,
                off: pad(cx + cy),
                z,
                high: cz,
                radius,
            };
            if m <= pad(cx + cy) {
                let near = place.all_near(target, tol)?;
                return Some(Self {
                    extremes: out,
                    how: How::Band(near),
                    radius,
                });
            }
            for (way, farthest) in [(1.0, true), (-1.0, false)] {
                out.push(Extreme {
                    t: at([way * x, way * y, 0.0]),
                    side: None,
                    near: place.near(farthest, target, tol)?,
                });
            }
            let depth = match target.shape {
                Shape::Torus { small, .. } => pad(small - z.abs() + cz),
                _ => 0.0,
            };
            return Some(Self {
                extremes: out,
                how: How::Square {
                    depth,
                    m,
                    z,
                    out: at([x, y, 0.0]),
                    off: place.off + cz,
                },
                radius,
            });
        }
        let skew = (nx * x + ny * y).abs();
        if nz.abs() > TILT || skew > cx + cy + TILT * (x.abs() + y.abs() + radius) {
            return None;
        }
        let level = fmath::hypot(nx, ny);
        let (ux, uy) = (-ny / level, nx / level);
        let s = m.copysign(x * ux + y * uy);
        // What the circle's plane leans, and the roundings of each direction: none where the
        // circle's own two are the surface's, to the bit, and the plane is the axis's exactly.
        let exact = |v: [f64; 3], e: [f64; 3]| {
            e == [0.0; 3]
                && v.iter().filter(|x| **x == 0.0).count() == 2
                && v.iter().any(|x| x.abs() == 1.0)
        };
        let lean = if nz == 0.0 && exact([ax, ay, az], ea) && exact([bx, by, bz], eb) {
            0.0
        } else {
            (nz.abs() + TILT) * radius
        };
        let off = [pad(cx + cy + skew + lean), pad(cz + lean)];
        let depart = pad(off[0] + off[1]);
        let mut about = None;
        let mut out = Vec::with_capacity(4);
        for way in [1.0, -1.0] {
            let side = target.axes.x * (way * ux) + target.axes.y * (way * uy);
            let places = match parting([way * s, z], off, radius, target, tol) {
                Ok(places) => places,
                Err(most) => {
                    about = Some((way, pad(most + depart)));
                    continue;
                }
            };
            for ([ds, dz], near) in places {
                let (ps, pz) = (way * s + radius * ds, z + radius * dz);
                let on_wall = match target.shape {
                    Shape::Cone { r, k, .. } => r + k * cone_foot(ps, pz, r, k) > 0.0,
                    _ => true,
                };
                if ps > 0.0 && on_wall {
                    out.push(Extreme {
                        t: at([way * ds * ux, way * ds * uy, dz]),
                        side: Some(side),
                        near,
                    });
                }
            }
        }
        Some(Self {
            extremes: out,
            how: How::Meridian {
                s,
                z,
                x: [ax * ux + ay * uy, az],
                y: [sign * (bx * ux + by * uy), sign * bz],
                off: depart,
                about,
            },
            radius,
        })
    }

    /// Whether it is about the axis, exactly: at one distance all round.
    pub(super) fn about_axis(&self) -> bool {
        matches!(self.how, How::About)
    }

    /// No less than how far the circle goes while its parameter, or a place told by angle and brought into
    /// `over`, rounds.
    pub(super) fn blur(&self, [first, last]: [f64; 2]) -> f64 {
        pad(self.radius * placed(first.abs().max(last.abs())))
    }

    /// Puts an event at every place the distance turns. The equation `F` is the distance times a
    /// factor that changes along the circle, so in a plane through the axis its turn stands a
    /// little beside: on a ball's seam `1e-6 tol` past the tolerance off a wall, `2e-6` of a turn
    /// away and `1e-8 tol` under it. That turn is moved. An event at the very place (its parameter
    /// but for rounding) is read as the place is; no other event is.
    ///
    /// `rounding`: no less than that of an event's distance.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::Undecided`] where the numbers do not tell whether such a place is within
    /// the tolerance, or the event there is told to be on the other side of it: the two are one place
    /// but for the parameter's rounding, and that is too long.
    pub(super) fn place(
        &self,
        c: &Curve,
        target: &Target,
        events: &mut Vec<Event>,
        [first, last]: [f64; 2],
        rounding: f64,
        tol: f64,
    ) -> Result<(), SurfaceError> {
        let read = |e: &mut Event, near: bool| {
            let other = if near {
                e.distance > tol + rounding
            } else {
                e.distance + rounding <= tol
            };
            e.near = near;
            if other {
                Err(SurfaceError::Undecided { t: e.t })
            } else {
                Ok(())
            }
        };
        for x in &self.extremes {
            let t = first + (x.t - first).rem_euclid(TAU);
            let here = |e: &Event| at_place(e.t, t, first);
            let at_event = events.iter().any(here);
            // (Past the end, a probe there is an end known to be apart, and keeps its own reading.)
            if t > last && !events.iter().any(|e| here(e) && e.kind != Kind::Probe) {
                continue;
            }
            let near = x
                .near
                .ok_or_else(|| SurfaceError::Undecided { t: t.min(last) })?;
            for e in events.iter_mut().filter(|e| here(e)) {
                read(e, near)?;
            }
            if t > last {
                continue;
            }
            // The turn of `F` that stands for this place: on its side, nearer it than the others,
            // no root between.
            let own = |e: &Event| {
                let d = apart(e.t, t);
                e.kind == Kind::Turn
                    && x.side
                        .is_none_or(|s| s.dot(c.point(e.t) - target.axes.o) > 0.0)
                    && self.extremes.iter().all(|o| d <= apart(e.t, o.t))
                    && !events
                        .iter()
                        .any(|r| r.kind == Kind::Root && apart(r.t, t) < d && apart(r.t, e.t) < d)
            };
            let turn = (0..events.len())
                .filter(|&k| events.get(k).is_some_and(own))
                .min_by(|&a, &b| {
                    let d = |k: usize| events.get(k).map_or(f64::INFINITY, |e| apart(e.t, t));
                    d(a).total_cmp(&d(b))
                });
            let mut e = Event::new(c, target, t, Kind::Turn, tol);
            read(&mut e, near)?;
            if let Some(turn) = turn.and_then(|k| events.get_mut(k)) {
                *turn = e;
            } else if !at_event && !at_place(first, t, first) && !at_place(last, t, first) {
                // (An end that is no event is one the caller knows to be apart from the surface.)
                e.kind = Kind::Probe;
                events.push(e);
            }
        }
        events.sort_by(|a, b| a.t.total_cmp(&b.t).then(a.kind.cmp(&b.kind)));
        Ok(())
    }

    /// Tells every contact with a torus by the distance from the tube's middle, not by the roots of
    /// the equation, which rounds by more than it is worth in the tube of a large thin one; `false`
    /// where the circle is not told so, and nothing is done.
    ///
    /// Between its *breaks* (the places of [`Extreme`], and those where the circle passes the axis or
    /// is over the tube's middle) that distance runs one way. So a part between two breaks on two
    /// sides of the wall crosses it once, and one between two on the same side does not. The first is
    /// given its one root, by halving where the equation has not placed one there; the second keeps none.
    /// A break within the tolerance at which the distance from the wall is least is a turn. Every break
    /// is an event after this, so a stretch with a far end holds no other approach.
    ///
    /// A break is placed by an angle, brought into the extent: it may stand a rounding of the parameter off,
    /// and one by an end may be past it. What the circle goes in that much ([`Turns::blur`]) is added to what
    /// the gap rounds by.
    ///
    /// `over` is the curve's extent, `rounding` no less than that of an event's distance.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::Undecided`] where the circle crosses the wall between two neighbouring parameters,
    /// and neither's place is shown within the tolerance.
    #[expect(clippy::too_many_arguments, reason = "the caller's arguments, taken")]
    pub(super) fn settle(
        &self,
        c: &Curve,
        target: &Target,
        events: &mut Vec<Event>,
        [first, last]: [f64; 2],
        closed: bool,
        rounding: f64,
        tol: f64,
    ) -> Result<bool, SurfaceError> {
        let Shape::Torus { big, small } = target.shape else {
            return Ok(false);
        };
        let (folds, off) = match self.how {
            How::Square { off, .. } => (self.over_middle(big), off),
            How::Meridian {
                off, about: None, ..
            } => (self.on_axis(), off),
            _ => return Ok(false),
        };
        let slack = pad(off + rounding + self.blur([first, last]));
        if slack.is_nan() || slack >= tol {
            return Ok(false);
        }
        let gap = |t: f64| self.tube_gap(big, small, t);
        // Each with its gap, in order; an open curve's ends stand first and last.
        let mut breaks: Vec<(f64, f64)> = Vec::with_capacity(8);
        breaks.extend(
            (self.extremes.iter().map(|x| x.t))
                .chain(folds)
                .filter(|t| t.is_finite())
                .map(|t| first + (t - first).rem_euclid(TAU))
                .filter(|&t| {
                    let end = at_place(first, t, first) || at_place(last, t, first);
                    closed || (first < t && t < last && !end)
                })
                .map(|t| (t, gap(t))),
        );
        breaks.sort_by(|a, b| a.0.total_cmp(&b.0));
        if closed {
            let Some(&(t, g)) = breaks.first() else {
                return Ok(false);
            };
            breaks.push((t + TAU, g));
        } else {
            breaks.insert(0, (first, gap(first)));
            breaks.push((last, gap(last)));
        }
        let start = breaks.first().map_or(first, |b| b.0);
        let home = |t: f64| {
            if closed && t >= first + TAU {
                (t - TAU).max(first)
            } else {
                t
            }
        };
        let mut found = Vec::new();
        for part in breaks.windows(2) {
            let &[(p, gp), (q, gq)] = part else {
                continue;
            };
            if gp.abs() <= slack || gq.abs() <= slack {
                // On the wall at that break, to the rounding: a turn there, or the curve's end.
                continue;
            }
            let crosses = (gp > 0.0) != (gq > 0.0);
            let both_far = gp.abs() > tol && gq.abs() > tol;
            let within = |e: &Event| {
                let t = if closed {
                    start + (e.t - start).rem_euclid(TAU)
                } else {
                    e.t
                };
                p <= t && t < q
            };
            let roots = |e: &&mut Event| e.kind == Kind::Root && within(e);
            let mut placed = events.iter_mut().filter(roots);
            let one = (placed.next())
                .is_some_and(|e| e.distance <= rounding && e.distance + rounding <= tol);
            let kept = crosses && one && placed.next().is_none();
            for e in events.iter_mut().filter(|e| within(e)) {
                let root = e.kind == Kind::Root && !kept;
                // (The equation's turn, a little beside a break that is far.)
                let beside = e.kind == Kind::Turn
                    && crosses
                    && both_far
                    && !breaks.iter().any(|b| at_place(e.t, b.0, first));
                if root || beside {
                    e.kind = Kind::Probe;
                }
            }
            if crosses && !kept {
                let places = halve(&gap, [p, q], gp > 0.0).map(home);
                found.push(super::crossing(c, target, places, rounding, tol)?);
            }
        }
        let n = breaks.len();
        for (i, &(t, g)) in breaks.iter().enumerate().take(n - 1) {
            if i == 0 && !closed {
                continue;
            }
            let before = if i == 0 { n - 2 } else { i - 1 };
            let beside = [before, i + 1].map(|k| breaks.get(k).map_or(g, |b| b.1));
            let least = g.abs() <= slack
                || beside
                    .iter()
                    .all(|&b| if g > 0.0 { b >= g } else { b <= g });
            let mut e = Event::new(c, target, home(t), Kind::Probe, tol);
            let here = || events.iter().filter(|e| at_place(e.t, t, first));
            // What has been told of the place stands.
            if here().any(|e| matches!(e.kind, Kind::Turn | Kind::End)) {
                continue;
            }
            let told = here().next().map(|e| e.near);
            e.near = told.unwrap_or(e.near);
            if least && e.near {
                e.kind = Kind::Turn;
            } else if told.is_some() {
                continue;
            }
            found.push(e);
        }
        events.extend(found);
        events.sort_by(|a, b| a.t.total_cmp(&b.t).then(a.kind.cmp(&b.kind)));
        Ok(true)
    }

    /// How far outside a torus's wall the circle is at `t`, less than nothing in the tube: from its
    /// centre's own distance to the tube's middle, so that no radius is added and taken off again.
    fn tube_gap(&self, big: f64, small: f64, t: f64) -> f64 {
        let r = self.radius;
        let (out, up) = match self.how {
            How::Square { m, z, out, .. } => {
                let (x, y) = (r * fmath::cos(t - out), r * fmath::sin(t - out));
                let along = m + x;
                let rho = fmath::hypot(along, y);
                let past = if along > 0.0 {
                    // `rho - along = y^2 / (rho + along)`.
                    (m - big) + x + y * y / (rho + along)
                } else {
                    rho - big
                };
                (past, z)
            }
            How::Meridian { s, z, x, y, .. } => {
                let (cos, sin) = (fmath::cos(t), fmath::sin(t));
                let out = r * (x[0] * cos + y[0] * sin);
                let way = (s + out).signum();
                (
                    (way * s - big) + way * out,
                    z + r * (x[1] * cos + y[1] * sin),
                )
            }
            How::About | How::Band(_) => return f64::NAN,
        };
        fmath::hypot(out, up) - small
    }

    /// Where a circle square to the axis is over the middle of a torus's tube, `big` from the axis;
    /// not a number where it is nowhere.
    fn over_middle(&self, big: f64) -> [f64; 2] {
        let How::Square { m, out, .. } = self.how else {
            return [f64::NAN; 2];
        };
        let r = self.radius;
        let half = fmath::acos(((big - m) * (big + m) - r * r) / (2.0 * m * r));
        [out - half, out + half]
    }

    /// Whether the distance runs one way over `[a, b]`, between two neighbouring events after
    /// [`Turns::place`], so that no place is farther than the farther end or nearer than the nearer.
    ///
    /// Square to the axis: `rho` is monotone between its turns, and at one height the distance
    /// falls to the surface and rises from it as `rho` grows, but over the middle of a torus's
    /// tube, where it turns. In a plane through the axis: on one side of it, and with its
    /// feet on a cone's nappe, the distance from the wall's line, or from the tube's middle, of
    /// the circle in that plane is monotone between its turns. The circle asked stands within
    /// `off` of that one, and so does its distance.
    pub(super) fn steady(&self, c: &Curve, target: &Target, [a, b]: [f64; 2]) -> bool {
        let r = self.radius;
        match self.how {
            How::About | How::Band(_) => true,
            How::Square { .. } => {
                let Shape::Torus { big, .. } = target.shape else {
                    return true;
                };
                let past = |t: f64| {
                    let (x, y, _) = target.axes.local(c.point(t));
                    fmath::hypot(x, y) - big
                };
                let (pa, pb) = (past(a), past(b));
                let slack = 32.0 * f64::EPSILON * (big + r);
                (pa > slack && pb > slack) || (pa < -slack && pb < -slack)
            }
            How::Meridian {
                s, z, x, y, off, ..
            } => {
                let ([xs, xz], [ys, yz]) = (x, y);
                let way = self.way(a);
                let size = s.abs() + z.abs() + r;
                let out = least(way * s, [way * r * xs, way * r * ys], [a, b]);
                let slack = off + 32.0 * f64::EPSILON * size;
                if out.is_nan() || out <= slack {
                    return false;
                }
                let Shape::Cone { r: r0, k, .. } = target.shape else {
                    return true;
                };
                // `W` at the foot, times `1 + k^2`: `r + k (k s + z)`.
                let foot = |s: f64, z: f64| k * (k * way * s + z);
                let wall = least(
                    r0 + foot(s, z),
                    [foot(r * xs, r * xz), foot(r * ys, r * yz)],
                    [a, b],
                );
                wall > slack * (1.0 + k * k) + 32.0 * f64::EPSILON * r0.abs()
            }
        }
    }

    /// Whether no place of `[a, b]`, between two neighbouring events after [`Turns::place`], is nearer the
    /// surface than those beside it, though the circle passes the axis there: once it is past `tol`
    /// between them it comes back only by an end.
    ///
    /// In a plane through the axis, inside a cone's wall, its far ends inside too. On each side the
    /// distance, that of the wall there, turns only at events; and at the axis, where one
    /// side's gives way to the other's, both are nearer off it, so it has a ridge there and no dip.
    /// (To the roundings by which the circle is off that plane, as [`Turns::steady`].)
    /// A torus is read by [`Turns::settle`].
    pub(super) fn over_axis(&self, target: &Target, [a, b]: [f64; 2]) -> bool {
        let How::Meridian {
            s,
            z,
            x,
            y,
            off,
            about: None,
        } = self.how
        else {
            return false;
        };
        match target.shape {
            // `W` at the circle's own height: its foot, on either side, is farther up the nappe.
            Shape::Cone { r, k, .. } => {
                let lean = k * self.radius;
                let wall = least(r + k * z, [lean * x[1], lean * y[1]], [a, b]);
                let size = r.abs() + k.abs() * (s.abs() + z.abs() + self.radius);
                wall > k.abs() * off + 32.0 * f64::EPSILON * size
            }
            _ => false,
        }
    }

    /// Where a circle in a plane through the axis passes the axis between `a` and `b`, the first such
    /// place.
    pub(super) fn axis_place(&self, [a, b]: [f64; 2]) -> Option<f64> {
        self.on_axis()
            .map(|t| a + (t - a).rem_euclid(TAU))
            .into_iter()
            .filter(|t| a < *t && *t < b)
            .min_by(f64::total_cmp)
    }

    /// Where a circle in a plane through the axis passes the axis; not a number where it stays on one
    /// side.
    fn on_axis(&self) -> [f64; 2] {
        let How::Meridian { s, x, y, .. } = self.how else {
            return [f64::NAN; 2];
        };
        let (p, q) = (self.radius * x[0], self.radius * y[0]);
        let (mid, half) = (fmath::atan2(q, p), fmath::acos(-s / fmath::hypot(p, q)));
        [mid - half, mid + half]
    }

    /// The side of the axis a circle in a plane through it is on at `t`.
    fn way(&self, t: f64) -> f64 {
        match self.how {
            How::Meridian { s, x, y, .. } => {
                (s + self.radius * (x[0] * fmath::cos(t) + y[0] * fmath::sin(t))).signum()
            }
            _ => 1.0,
        }
    }

    /// Whether all of the circle from the near event `a` to the near one `b`, its neighbour after
    /// [`Turns::place`], at `to`, is within `tol` of the surface: where it is [`steady`](Self::steady) by its ends,
    /// with what it may be off the circle read. (`rounding`: no less than that of an event's
    /// distance.)
    pub(super) fn falls(
        &self,
        c: &Curve,
        target: &Target,
        [a, b]: [&Event; 2],
        to: f64,
        tol: f64,
        rounding: f64,
    ) -> bool {
        match self.how {
            How::About => true,
            How::Band(near) => near,
            // (The distance is largest over the tube's middle.)
            How::Square { depth, .. } => depth <= tol || self.steady(c, target, [a.t, to]),
            How::Meridian { off, about, .. } => {
                let most = match about {
                    Some((side, most)) if side == self.way(a.t) => most,
                    // Twice from the one circle to the other and back, and once for a turn placed a
                    // rounding beside: `off / g` round where the tube's middle is `g` from the
                    // centre, which moves the distance by less than `off`.
                    // (Where it is that circle, its ends' own reading.)
                    _ if off == 0.0 => tol,
                    _ => pad(a.distance.max(b.distance) + 3.0 * off + rounding),
                };
                most <= tol && self.steady(c, target, [a.t, to])
            }
        }
    }
}

/// How far apart two places of a circle are, the short way round.
fn apart(a: f64, b: f64) -> f64 {
    let d = (a - b).rem_euclid(TAU);
    d.min(TAU - d)
}

/// Whether the two are one place of a circle but for rounding, of parameters from `first` on.
fn at_place(a: f64, b: f64, first: f64) -> bool {
    apart(a, b) <= placed(b.abs().max(first.abs()))
}

/// How far a parameter as large as `t` may be off: rounded itself, told by an angle, and brought into the
/// extent by whole turns, each `2^-53` of its size off.
fn placed(t: f64) -> f64 {
    8.0 * f64::EPSILON * t.max(1.0)
}

/// Where `gap`, running one way, passes zero between `p` and `q`: two neighbouring numbers, or one twice,
/// with it between them. `out`: it is more than zero at `p`.
pub(super) fn halve(gap: &impl Fn(f64) -> f64, [mut p, mut q]: [f64; 2], out: bool) -> [f64; 2] {
    loop {
        let m = 0.5 * (p + q);
        if !(p < m && m < q) {
            return if m == p { [p, q] } else { [q, p] };
        }
        if (gap(m) > 0.0) == out {
            p = m;
        } else {
            q = m;
        }
    }
}

/// The least of `mid + p cos t + q sin t` for `t` from `a` to `b`.
fn least(mid: f64, [p, q]: [f64; 2], [a, b]: [f64; 2]) -> f64 {
    /// Within this of an end, the least is taken as reached.
    const BESIDE: f64 = 1e-6;
    let low = fmath::atan2(q, p) + PI;
    let next = low + ((a - BESIDE - low) / TAU).ceil() * TAU;
    if next <= b + BESIDE {
        return mid - fmath::hypot(p, q);
    }
    let at = |t: f64| mid + p * fmath::cos(t) + q * fmath::sin(t);
    at(a).min(at(b))
}

/// `x`, a sum of a few error bounds, rounded up; none at all stays none, as it tells a number that is
/// stored exactly.
fn pad(x: f64) -> f64 {
    x * (1.0 + 16.0 * f64::EPSILON)
}

/// `x` give or take `err`.
pub(super) fn around(x: f64, err: f64) -> Ivl {
    if err == 0.0 {
        Ivl::from(x)
    } else {
        Ivl::from(x) + Ivl::new(-err, err)
    }
}

pub(super) fn size(x: Ivl) -> Ivl {
    Ivl::new(x.mig(), x.mag())
}

/// Whether `d <= by`; `None` where the two are not told apart.
pub(super) fn within(d: Ivl, by: Ivl) -> Option<bool> {
    if d.hi <= by.lo {
        Some(true)
    } else if d.lo > by.hi {
        Some(false)
    } else {
        None
    }
}

/// A circle square to the axis, its centre `m` from it and `z` up, give or take `off` and `high`.
pub(super) struct Square {
    pub(super) m: f64,
    pub(super) off: f64,
    pub(super) z: f64,
    pub(super) high: f64,
    pub(super) radius: f64,
}

impl Square {
    /// Whether the place farthest from the axis, or the nearest, is within `tol` of the surface;
    /// the outer `None` where the circle is past a cone's apex.
    ///
    /// Contact at a tie is defined where the numbers are the stored ones (the centre known
    /// exactly in the axes, the circle at a cone's height or in a torus's equator plane): one
    /// comparison of the centre's distance with a bound rounded once ([`rounded`]), a tie being
    /// contact. A rod set `tol` past a rim is at the tolerance only at its farthest place, and
    /// its stored centre is as a rule a rounding off (2.33 + 1e-5, with a radius of 0.07 in a
    /// rim of 1.8 + 0.6, stands 1.2e-16 past). Anywhere else the two are enclosed, and what
    /// is not told apart is left so.
    #[expect(clippy::option_option, reason = "no such place, or not told")]
    pub(super) fn near(&self, out: bool, target: &Target, tol: f64) -> Option<Option<bool>> {
        let stored = self.off == 0.0 && self.high == 0.0;
        match target.shape {
            Shape::Cone { r, k, .. } => {
                let wall = Ivl::from(r) + Ivl::from(k) * around(self.z, self.high);
                if wall.lo.is_nan() || wall.lo <= 0.0 {
                    return None;
                }
                if stored {
                    let (kz, low) = two_prod(k, self.z);
                    let by = tol * (1.0 + k * k).sqrt();
                    return Some(Some(self.tie(out, [r, kz, low], by)));
                }
                let lean = (Ivl::from(1.0) + Ivl::from(k).square()).sqrt();
                let d = size(self.rho(out) - wall);
                Some(within(d, Ivl::from(tol) * lean))
            }
            Shape::Torus { big, small } if stored && self.z == 0.0 => Some(Some(
                self.tie(out, [big, small, 0.0], tol) || self.tie(out, [big, -small, 0.0], tol),
            )),
            _ => Some(within(self.torus(self.rho(out), target)?, Ivl::from(tol))),
        }
    }

    /// Whether every place of a circle all but about the axis is proved within `tol`; `None` past
    /// a cone's apex.
    fn all_near(&self, target: &Target, tol: f64) -> Option<bool> {
        let rho = around(self.radius, pad(self.m + self.off));
        if rho.lo.is_nan() || rho.lo <= 0.0 {
            return None;
        }
        let (d, by) = match target.shape {
            Shape::Cone { r, k, .. } => {
                let wall = Ivl::from(r) + Ivl::from(k) * around(self.z, self.high);
                if wall.lo.is_nan() || wall.lo <= 0.0 {
                    return None;
                }
                let lean = (Ivl::from(1.0) + Ivl::from(k).square()).sqrt();
                (size(rho - wall), Ivl::from(tol) * lean)
            }
            _ => (self.torus(rho, target)?, Ivl::from(tol)),
        };
        Some(within(d, by) == Some(true))
    }

    /// The distance from the axis of the place farthest from it, or of the nearest.
    fn rho(&self, out: bool) -> Ivl {
        let m = Ivl::from(self.m) * Ivl::new(1.0 - f64::EPSILON, 1.0 + f64::EPSILON)
            + around(0.0, self.off);
        if out {
            m + Ivl::from(self.radius)
        } else {
            size(m - Ivl::from(self.radius))
        }
    }

    fn torus(&self, rho: Ivl, target: &Target) -> Option<Ivl> {
        let Shape::Torus { big, small } = target.shape else {
            return None;
        };
        let z = around(self.z, self.high);
        let across = ((rho - Ivl::from(big)).square() + z.square()).sqrt();
        Some(size(across - Ivl::from(small)))
    }

    /// Whether `rho` there is within `by` of the sum of `wall`, by `m` against a bound.
    fn tie(&self, out: bool, [a, b, c]: [f64; 3], by: f64) -> bool {
        let r = if out { -self.radius } else { self.radius };
        let (least, most) = if out || self.m >= self.radius {
            // `rho = m +- radius`.
            (rounded([a, b, c, r, -by]), rounded([a, b, c, r, by]))
        } else {
            // `rho = radius - m`.
            (rounded([-a, -b, -c, r, -by]), rounded([-a, -b, -c, r, by]))
        };
        self.m >= least && self.m <= most
    }
}

/// A direction in a plane through the axis in which a circle turns against the surface, and whether
/// its place there is within the tolerance.
type Parting = ([f64; 2], Option<bool>);

/// In a plane through the axis, a circle about `(s, z)` (give or take `off`): the directions in
/// which it turns against a cone's wall line or a torus's tube circle, each with whether its place
/// there is within `tol`.
///
/// # Errors
///
/// Where it may be about the tube's own middle, where it turns is not told: how far from the surface
/// it is at most.
fn parting(
    [s, z]: [f64; 2],
    [es, ez]: [f64; 2],
    radius: f64,
    target: &Target,
    tol: f64,
) -> Result<Vec<Parting>, f64> {
    let of = Ivl::from;
    let (si, zi) = (
        of(s) * Ivl::new(1.0 - f64::EPSILON, 1.0 + f64::EPSILON) + around(0.0, es),
        around(z, ez),
    );
    match target.shape {
        Shape::Cone { r, k, .. } => {
            let lean = (of(1.0) + of(k).square()).sqrt();
            let (reach, by) = (of(radius) * lean, of(tol) * lean);
            // How far out from the wall's line, in `rho`.
            let off = si - (of(r) + of(k) * zi);
            let l = lean.mid();
            let d = [1.0 / l, -k / l];
            Ok(vec![
                (d, within(size(off + reach), by)),
                (d.map(|d| -d), within(size(off - reach), by)),
            ])
        }
        Shape::Torus { big, small } => {
            let off = ((si - of(big)).square() + zi.square()).sqrt();
            if off.lo.is_nan() || off.lo <= 0.0 {
                let reach = around(radius, off.hi);
                return Err(size(reach - of(small)).hi);
            }
            let o = off.mid();
            let d = [(s - big) / o, z / o];
            let gap = |q: Ivl| within(size(q - of(small)), of(tol));
            Ok(vec![
                (d, gap(off + of(radius))),
                (d.map(|d| -d), gap(size(off - of(radius)))),
            ])
        }
        _ => Err(f64::INFINITY),
    }
}

/// The sum of five numbers, rounded once: the running sum with what each step left out.
pub(super) fn rounded([a, b, c, d, e]: [f64; 5]) -> f64 {
    let mut left = 0.0;
    let mut sum = a;
    for x in [b, c, d, e] {
        let (s, low) = two_sum(sum, x);
        sum = s;
        left += low;
    }
    sum + left
}
