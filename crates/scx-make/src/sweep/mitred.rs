// Written for solidcorex. Apache-2.0.
//! A bend between two straight legs whose profile reaches past the bend's axis, with the legs
//! mitred past it (row `PF5371`).
//!
//! Write `e` for the reach past the axis, `T` for the turn and `k = tan(T / 2)`. A point the
//! profile sweeps round the bend past its axis, at distance `r` and angle `f` from the end of the
//! first leg, lies in the first leg at depth `r sin f` and in the second at depth `r sin(T - f)`.
//! One of the two angles is at most `T / 2`, so where the profile past the axis is, at every
//! height along it, one stretch `[0, r]` from the axis, and both legs are at least `e k` long,
//! the legs cover all the bend sweeps there. So nothing is turned past the axis: the part of the
//! profile past it is swept along the two legs alone, met on the plane through the axis that
//! halves the turn, and the part short of it as before.
//!
//! That body is all the profile sweeps only where the first leg also holds the second's own corner
//! beside the bend, `r sin T` along the first, and the other way round: the mitre leaves that
//! corner to the other leg. Up to a quarter turn it lies farther along than the mitre reaches, and
//! past the end of a shorter leg it stands out behind the profile's first place. Such a leg is not
//! taken.
//!
//! Over a turn of more than a quarter each leg's strip past the axis also runs on into the other
//! leg short of the axis, by up to `-r cos T` (at the bend's own end). There the profile must be
//! solid at that height too, or the strip fills a hole of the other leg or stands out of its near
//! side, which the mitre leaves out: the stretch must then reach that far short of the axis.
//!
//! The walls module writes the boundary at once (`walls::past_axis`): nothing thinner than the
//! resolution is made on the way and nothing is united, so the reach `e` itself sets no limit
//! but its own rounding.

use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

use super::walls;
use crate::frames::{Path, Piece};

/// A bend's axis as the profile carried to its start sees it.
#[derive(Debug, Clone, Copy)]
pub(super) struct Seen {
    pub(super) radius: f64,
    /// The profile's farthest reach toward the axis, from the path.
    pub(super) reach: f64,
    /// The direction in the profile's plane from the path toward the axis.
    pub(super) toward: (f64, f64),
    /// The magnitudes the reach past the axis is made of (the arc's centre's and start's
    /// distances from the origin, the radius and the reach).
    pub(super) scale: f64,
}

impl Seen {
    /// The axis of `piece`, an arc, from the profile's axes `(ex, ey)` where the path brings it
    /// there, `outer` its outer loop; `None` for any other piece or an arc of no radius.
    pub(super) fn of(
        piece: &Piece,
        (ex, ey): (Vec3, Vec3),
        outer: &[Segment],
        zone: f64,
    ) -> Option<Self> {
        let Piece::Arc {
            centre,
            axis,
            start,
            ..
        } = *piece
        else {
            return None;
        };
        let a = axis.as_vec();
        let d = start - centre;
        let radial = d - a * a.dot(d);
        let radius = radial.length();
        let u = radial.normalized()?.as_vec() * -1.0;
        let toward = (u.dot(ex), u.dot(ey));
        let reach = walls::reach(outer, toward, zone);
        Some(Self {
            radius,
            reach,
            toward,
            scale: (centre - Point3::ORIGIN).length()
                + (start - Point3::ORIGIN).length()
                + radius
                + reach.abs(),
        })
    }

    /// The rounding of a distance from the axis.
    pub(super) fn pad(&self) -> f64 {
        gamma(16) * self.scale
    }
}

/// Whether the profile whose stored loop `outer` winds counter-clockwise is, past the line
/// `q . d = at` (`d` a unit direction in its plane), one stretch from that line at every height
/// along it. Every bit of the loop past the line then runs up, along `d` turned a quarter turn:
/// each crossing of a height past the line leaves the material, so there is at most one. A
/// segment the test cannot read (an ellipse or hyperbola arc past the line, a free curve whose
/// controls do not rise) is read as not so. `pad` is the rounding of `at` and the points.
pub(super) fn one_stretch(outer: &[Segment], d: (f64, f64), at: f64, pad: f64) -> bool {
    let place = |x: f64, y: f64| (x * d.0 + y * d.1 - at, y * d.0 - x * d.1);
    outer.iter().all(|s| {
        let (a, b) = (s.start(), s.end());
        let (a, b) = (place(a.x, a.y), place(b.x, b.y));
        // controls whose hull holds the segment: one past the line, they must rise throughout
        let rises = |q: &[(f64, f64)]| {
            q.iter().all(|q| q.0 <= pad)
                || q.iter()
                    .zip(q.iter().skip(1))
                    .all(|(p, q)| q.1 >= p.1 - pad)
        };
        match s {
            Segment::Line { .. } => rises(&[a, b]),
            Segment::Arc { .. } | Segment::Circle { .. } => {
                let Some(g) = walls::arc2(s) else {
                    return false;
                };
                let c = place(g.centre.x, g.centre.y);
                let turn = fmath::atan2(d.1, d.0);
                let on = |phi: f64| walls::within(turn + phi, g.a0, g.sweep);
                let way = g.sense.sign();
                // a stretch of the arc past the line holds its start, its end or its farthest
                // point, and rises throughout where it does there and holds no turning point
                let fine = |q: (f64, f64)| q.0 <= pad || (q.0 - c.0) * way >= -pad;
                let top = core::f64::consts::FRAC_PI_2;
                fine(a)
                    && fine(b)
                    && !(on(0.0) && c.0 + g.radius > pad && g.sense == Sense::Reversed)
                    && !((on(top) || on(-top)) && c.0 > pad)
            }
            Segment::Cubic { c1, c2, .. } => rises(&[a, place(c1.x, c1.y), place(c2.x, c2.y), b]),
            Segment::Conic { apex, .. } => rises(&[a, place(apex.x, apex.y), b]),
            Segment::Bezier(z) => {
                let q: Vec<_> = z.controls().iter().map(|q| place(q.x, q.y)).collect();
                rises(&q)
            }
            _ => {
                walls::extent_along(
                    core::slice::from_ref(s),
                    scx_num::vector2d::Vec2::new(d.0, d.1),
                )
                .1 <= at + pad
            }
        }
    })
}

/// How long the legs' mitre is past each bend's axis, `e tan(turn / 2)`, for the bends whose
/// legs are mitred there (module docs), `None` for any other. Such a bend turns by under a half
/// turn between two lines joined to it smoothly; the profile reaches past its axis by more than
/// rounding, there as [`one_stretch`] at every height with no hole reaching the axis (from as far short of it
/// as the legs' strips run over a turn of more than a quarter, module docs); and each
/// leg is longer than its mitres, those at both its ends, by over the resolution, and holds the
/// corner of the leg across each bend (module docs). A leg as long
/// as its mitres, or longer by no more than that, is not taken: the wall left on it past the
/// axis would be a face no wider than the resolution. A free curve that crosses the axis is not
/// taken either.
pub(super) fn mitres(
    profile: &Region,
    path: &Path,
    bends: &[Option<Seen>],
    closed: bool,
    zone: f64,
) -> Vec<Option<f64>> {
    let joints: Vec<(Piece, bool)> = path.joints().map(|(p, _, c)| (*p, c.is_some())).collect();
    let n = joints.len();
    let line = |i: Option<usize>| match joints.get(i?)?.0 {
        Piece::Line { from, to } => Some(from.distance(to)),
        _ => None,
    };
    let outer = profile.outer().segments();
    let mut out: Vec<Option<[f64; 2]>> = bends
        .iter()
        .enumerate()
        .map(|(i, b)| {
            let b = b.as_ref()?;
            let past = b.reach - b.radius;
            let pad = b.pad();
            let &(Piece::Arc { angle, .. }, corner) = joints.get(i)? else {
                return None;
            };
            let [before, after] = legs(i, n, closed);
            line(before)?;
            line(after)?;
            let corners = corner || joints.get(after?)?.1;
            let t = angle.abs();
            if past <= pad || corners || t >= core::f64::consts::PI || before == after {
                return None;
            }
            // a vertex nearer the axis than this turns through no more than the resolution
            let close = zone / t;
            // how far short of the axis the other leg's strip past it runs (module docs)
            let inside = past * (-fmath::cos(t)).max(0.0);
            let solid_from = b.radius - inside;
            let short = profile
                .holes()
                .iter()
                .all(|h| walls::reach(h.segments(), b.toward, zone) < solid_from - close.max(pad));
            let held = outer.iter().all(|s| holds(s, b, (close, pad), t, zone));
            (short && held && one_stretch(outer, b.toward, solid_from, pad))
                .then(|| [past * fmath::tan(0.5 * t), past * fmath::sin(t)])
        })
        .collect();
    // each leg holds the mitres at its ends, and the corner of the other leg at each
    let tight: Vec<usize> = (0..n)
        .filter(|&j| {
            let ends = [(j + n - 1) % n, (j + 1) % n].map(|i| {
                let [before, after] = legs(i, n, closed);
                let beside = before == Some(j) || after == Some(j);
                out.get(i)
                    .copied()
                    .flatten()
                    .filter(|_| beside)
                    .unwrap_or([0.0; 2])
            });
            let [a, b] = ends;
            line(Some(j)).is_some_and(|l| l - (a[0] + b[0]) <= zone || l < a[1].max(b[1]))
        })
        .collect();
    for j in tight {
        for i in [(j + n - 1) % n, (j + 1) % n] {
            if legs(i, n, closed).contains(&Some(j))
                && let Some(m) = out.get_mut(i)
            {
                *m = None;
            }
        }
    }
    out.into_iter().map(|m| m.map(|[mitre, _]| mitre)).collect()
}

/// Whether the walls can hold segment `s` of the outer loop at a mitred bend of turn `t`: a free
/// curve lies past the axis or short of it by over `close`, whole; an arc that dips past the axis
/// or short of it does so over more than the resolution; and a vertex short of the axis by at most
/// `close`, which takes the place its legs' lines meet in, is within the resolution of it.
fn holds(s: &Segment, b: &Seen, (close, pad): (f64, f64), t: f64, zone: f64) -> bool {
    let d = scx_num::vector2d::Vec2::new(b.toward.0, b.toward.1);
    if s.is_general() {
        let (lo, hi) = walls::extent_along(core::slice::from_ref(s), d);
        return hi < b.radius - close || lo >= b.radius - pad;
    }
    let q = s.start();
    let short = b.radius - (q.x * d.x + q.y * d.y);
    if short > pad && short <= close && short * fmath::tan(0.5 * t) > zone {
        return false;
    }
    walls::arc2(s).is_none_or(|g| {
        let m = g.centre.x * d.x + g.centre.y * d.y - b.radius;
        let half = ((g.radius - m) * (g.radius + m)).max(0.0).sqrt();
        half == 0.0 || 2.0 * half > zone
    })
}

/// Whether a line of `outer` slanted to the axis `q . d = at` crosses it and runs on past it by
/// more than the zone, as the legs' mitre holds it: `turn` is the bend's. For a reach past the
/// axis within the zone, whose vertex the walls would turn in place: it then ends off that line's
/// walls by as much.
pub(super) fn slants_past(
    outer: &[Segment],
    d: (f64, f64),
    (at, pad): (f64, f64),
    turn: f64,
    zone: f64,
) -> bool {
    let place = |x: f64, y: f64| (x * d.0 + y * d.1 - at, y * d.0 - x * d.1);
    outer
        .iter()
        .filter(|s| matches!(s, Segment::Line { .. }))
        .any(|s| {
            let (a, b) = (s.start(), s.end());
            let (a, b) = (place(a.x, a.y), place(b.x, b.y));
            let (near, far) = if a.0 < b.0 { (a, b) } else { (b, a) };
            if near.0 >= -pad || far.0 <= pad {
                return false;
            }
            let up = (far.1 - near.1).abs() * (far.0 / (far.0 - near.0));
            up > pad && fmath::hypot(up, far.0 / fmath::cos(0.5 * turn)) > zone
        })
}

/// The pieces before and after piece `i` of `n`.
pub(super) fn legs(i: usize, n: usize, closed: bool) -> [Option<usize>; 2] {
    if closed {
        [Some((i + n - 1) % n), Some((i + 1) % n)]
    } else {
        [i.checked_sub(1), Some(i + 1).filter(|&j| j < n)]
    }
}
