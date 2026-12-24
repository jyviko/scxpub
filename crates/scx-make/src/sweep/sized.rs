// Written for solidcorex. Apache-2.0.
//! Whether the walls a leaning profile sweeps by guide rails are shown clear of each other
//! (PF7963), loop by loop, read at the stations as the skin is (module `skin`).
//!
//! Sized as fast as it goes along the path, a leaning section passes the one before it, and two
//! walls that are no neighbours can then cross: an open chain from `(-1, 1)` by `(1, 1)` and
//! `(1, 2)` to `(-1, 2)`, leaning 30 degrees and sized by `1 + 4 s`, has its first line at `s =
//! 3/4` and its last at `s = 1/4` in one place. One of these shows a loop clear:
//!
//! - **One way** ([`passed_at`]). Every station carries every point of the loop past the plane of
//!   the station before and from behind its own, so the sections stack.
//! - **Seen once** ([`seen_once`]). Along a line, the profile sized evenly
//!   about it and not turned, its outline goes round the line one way and at most once. Seen along
//!   the line, a point of the walls lies on the ray of the one profile point it comes from. So two
//!   that are one place come from one profile point, at one size, and its height then tells its
//!   section. A square round the line may be sized as fast as asked. An open chain keeps short of the
//!   whole turn, clear of the zone at its least size: its two ends are two points, and on one ray
//!   their walls can cross.
//!
//! Neither shows that the walls cross, so a profile refused may be a sound one. Neither reads a
//! path that comes back near itself, nor a wall against the end caps (the loft's own check).

use core::f64::consts::{PI, TAU};

use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::Segment;

use super::walls::{Profile, arc2, extent_along, farthest};
use super::{LawFault, Placement, refused};
use crate::error::MakeError;
use crate::frames::Stop;

/// The module's check of `profile` in `plane`, carried from the path's start `s0`, `t0` to the
/// stations `placed` at the fractions `at`.
///
/// # Errors
///
/// [`LawFault::SizedPast`] at the first station a loop shown clear by neither rule is passed at.
pub(super) fn clear(
    profile: Profile<'_>,
    plane: &Frame,
    (s0, t0): (Point3, UnitVec3),
    (at, placed): (&[f64], &[Placement]),
    zone: f64,
) -> Result<(), MakeError> {
    for (outline, _, _) in profile.loops() {
        if let Some(stop) = passed_at(outline, plane, t0, (at, placed))
            && !seen_once((&[outline], profile.open()), plane, (s0, t0), placed, zone)
        {
            return Err(refused(LawFault::SizedPast { stop }));
        }
    }
    Ok(())
}

/// Whether the module's second rule shows the walls of every one of `loops` clear of each other: the
/// profile in `plane` only slides along the line through the path's start `s0` along `t0` and is
/// sized evenly about it, at every station of `placed`, and each loop goes round the line one way
/// and at most once. `open` for a chain whose two ends are apart. Read at the stations: nothing is
/// said of the sections between them.
#[must_use]
pub fn seen_once(
    (loops, open): (&[&[Segment]], bool),
    plane: &Frame,
    (s0, t0): (Point3, UnitVec3),
    placed: &[Placement],
    zone: f64,
) -> bool {
    // a zone square to the line is up to this far in the leaning plane, seen along the line
    let across = zone / plane.z().dot(*t0).abs();
    let reach = loops.iter().map(|l| farthest(l)).fold(0.0, f64::max);
    sized_about(plane, (s0, t0), placed, (zone, reach)).is_some_and(|k| {
        loops
            .iter()
            .all(|outline| goes_round_once((outline, open), k, across))
    })
}

/// The first station whose next does not carry every point of `outline` one way past it; `None`
/// where every one does. The way of a point between two stations, along either's normal, is
/// linear over the profile: its least is read from the outline's extent (a bound, for a
/// free-form segment).
fn passed_at(
    outline: &[Segment],
    plane: &Frame,
    t0: UnitVec3,
    (at, placed): (&[f64], &[Placement]),
) -> Option<Stop> {
    let (x, y) = (plane.x().as_vec(), plane.y().as_vec());
    // the sections' normals face along the path, as the profile's does or the other way
    let facing = if plane.z().dot(*t0) < 0.0 { -1.0 } else { 1.0 };
    let section = |p: &Placement| (p.place(plane.origin()), p.apply(x), p.apply(y));
    for (pair, &u) in placed.windows(2).zip(at) {
        let [a, b] = pair else { continue };
        let ((oa, xa, ya), (ob, xb, yb)) = (section(a), section(b));
        for normal in [xa.cross(ya) * facing, xb.cross(yb) * facing] {
            let over = Vec2::new(normal.dot(xb - xa), normal.dot(yb - ya));
            let (least, _) = extent_along(outline, over);
            let ahead = normal.dot(ob - oa) + least;
            if ahead.is_nan() || ahead <= 0.0 {
                return Some(Stop::At(u));
            }
        }
    }
    None
}

/// The least size any of `placed` gives the profile, where every one only slides it along the line
/// through `s0` along `t0` and sizes its part square to the line evenly about it. It may turn, or be
/// sized across alone, by no more than leaves every point of a profile reaching `reach` within half
/// the zone of its ray from the line, where the line's own slide is counted in, and as near its height
/// along it: roundings, larger where the path lies far out. `None` otherwise.
fn sized_about(
    plane: &Frame,
    (s0, t0): (Point3, UnitVec3),
    placed: &[Placement],
    (zone, reach): (f64, f64),
) -> Option<f64> {
    let t = t0.as_vec();
    let square = |v: Vec3| v - t * v.dot(t);
    let axes = [plane.x().as_vec(), plane.y().as_vec()];
    placed.iter().try_fold(f64::INFINITY, |least, p| {
        let pairs = axes.map(|e| (square(e), square(p.apply(e))));
        let along = |f: fn(&(Vec3, Vec3)) -> f64| pairs.iter().map(f).sum::<f64>();
        let k = along(|(e, g)| e.dot(*g)) / along(|(e, _)| e.dot(*e));
        let off: f64 = pairs.iter().map(|(e, g)| (*g - *e * k).length()).sum();
        let ahead: f64 = axes
            .iter()
            .map(|e| (p.apply(*e).dot(t) - e.dot(t)).abs())
            .sum();
        let slid = square(p.place(s0) - s0).length();
        let even = k > 0.0 && slid + off * reach <= 0.5 * zone && ahead * reach <= 0.5 * zone;
        even.then_some(least.min(k))
    })
}

/// Whether `outline` goes round its plane's origin one way, and at most once: at every point the
/// origin lies on one side of the tangent line, by more than twice `zone` (the origin is within
/// one of the path's start), and the angles its segments take add up to no more than a turn.
/// Lines, arcs and circles; `false` for any other segment.
///
/// Only a closed outline, whose last end is its first start, may take the whole turn. An `open` one
/// leaves a gap between the rays of its ends. With `r` the least distance of a tangent line and `k`
/// the least size (1 at most), its points are `r` or more from the origin. Seen from the path's start,
/// within a zone of the origin, the gap is less by `PI zone / r` at most. Two sections' points across
/// it are `k r / 2` or more from the start, and each half a zone off its ray at most, so they are one
/// place only across `PI zone / (k r)` or less. A gap past twice the larger is clear.
fn goes_round_once((outline, open): (&[Segment], bool), k: f64, zone: f64) -> bool {
    let mut turned = 0.0;
    let mut near = f64::INFINITY;
    let mut way = None;
    for s in outline {
        let (a, b) = (s.start(), s.end());
        // the least and the most, over the segment, of `q x t`: the origin's distance to the
        // left of the tangent `t` at `q`
        let (lo, hi) = if let Some(g) = arc2(s) {
            // `r + c . e` counter-clockwise about `c`, `q = c + r e`
            let c = Vec2::new(g.centre.x, g.centre.y);
            let own = c.x * c.x + c.y * c.y;
            let (lo, hi) = extent_along(core::slice::from_ref(s), c);
            let left = |v: f64| g.radius + (v - own) / g.radius;
            match g.sense {
                Sense::Forward => (left(lo), left(hi)),
                Sense::Reversed => (-left(hi), -left(lo)),
            }
        } else if matches!(s, Segment::Line { .. }) {
            let d = b - a;
            let left = (a.x * d.y - a.y * d.x) / fmath::hypot(d.x, d.y);
            (left, left)
        } else {
            return false;
        };
        let sign = if lo > 2.0 * zone {
            1.0
        } else if hi < -2.0 * zone {
            -1.0
        } else {
            return false;
        };
        if *way.get_or_insert(sign) != sign {
            return false;
        }
        near = near.min(lo.abs().min(hi.abs()));
        turned += if matches!(s, Segment::Circle { .. }) {
            TAU
        } else {
            let by = sign * fmath::atan2(a.x * b.y - a.y * b.x, a.x * b.x + a.y * b.y);
            if by < 0.0 { by + TAU } else { by }
        };
    }
    if open {
        // `PI` at most: from half a turn on, what parts the rays is their length
        let room = TAU * (zone / (near * k.min(1.0)) + gamma(16 * outline.len()));
        (TAU - turned).min(PI) > room
    } else {
        turned <= TAU * (1.0 + gamma(64))
    }
}
