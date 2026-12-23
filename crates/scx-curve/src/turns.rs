// Written for solidcorex. Apache-2.0.
//! [`turns_round`]: how many times a closed ring of curves goes round an axis, proved.
//!
//! Each curve is cut at its breaks into pieces that each lie in the hull of enclosed control
//! points: a circle's and an ellipse's two ends and tangent corner, seen along the axis already
//! ([`FlatConic`]), and any other's `proximity::piece_points`. Seen along the axis, a piece whose hull lies on one side
//! of a line through the axis turns by the angle between its two ends, under half a turn, and
//! by nothing else; a piece not proved to is halved. The step from one curve's end to the next
//! one's start is a straight one, turned the same way.
//!
//! The angles of a closed ring add up to a whole number of turns. Each is known to within the
//! rounding of its ends seen from the axis, and their sum to within the sum of those, so the
//! number is certain where that leaves only one.

use core::f64::consts::{PI, TAU};

use scx_num::budget::{Budget, Stop};
use scx_num::certified::{above, gamma};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, UnitVec3};

use crate::curve::Curve;
use crate::error::CurveError;
use crate::property::enclosure_units;
use crate::proximity::{charged_breaks, piece_points};

/// The most halvings over one curve. A curve clear of the axis by a share `s` of its distance
/// needs pieces of about that share of a turn: a ring near a circle none.
const MAX_HALVINGS: usize = 1 << 10;

/// A point seen along the axis, from it.
#[derive(Debug, Clone, Copy)]
struct Seen {
    u: f64,
    v: f64,
    /// The exact point is within this.
    off: f64,
    /// How far it is from the axis, to a few ulps.
    far: f64,
}

impl Seen {
    fn new(u: f64, v: f64, off: f64) -> Self {
        let far = (u * u + v * v).sqrt();
        Self { u, v, off, far }
    }
}

/// The plane square to the axis, by the point the axis passes through.
struct View {
    from: Point3,
    x: UnitVec3,
    y: UnitVec3,
}

impl View {
    /// `p`, known to `rounding` along each coordinate.
    fn see(&self, p: Point3, rounding: f64) -> Seen {
        let d = p - self.from;
        // Each coordinate of `d` rounds once and each product and sum of a dot three times more,
        // all on numbers of at most this size; and the axes are unit to eight ulps.
        let size = d.x.abs() + d.y.abs() + d.z.abs();
        let off = 4.0 * rounding + gamma(32) * size;
        Seen::new(d.dot(*self.x), d.dot(*self.y), off)
    }
}

/// A circle or an ellipse seen along the axis: `centre + a cos t + b sin t`.
struct FlatConic {
    centre: Seen,
    a: [f64; 2],
    b: [f64; 2],
}

impl FlatConic {
    fn new(curve: &Curve, view: &View) -> Option<Self> {
        let (f, a, b) = match curve {
            Curve::Circle(c) => {
                let r = c.radius().mm();
                (c.frame(), r, r * c.sense().sign())
            }
            Curve::Ellipse(e) => {
                let b = e.semi_y().mm() * e.sense().sign();
                (e.frame(), e.semi_x().mm(), b)
            }
            _ => return None,
        };
        let flat = |k: f64, w: UnitVec3| {
            let w = w.as_vec();
            [k * w.dot(*view.x), k * w.dot(*view.y)]
        };
        let centre = view.see(f.origin(), 0.0);
        Some(Self {
            // A semi-axis rounds as a point of its length does.
            centre: Seen {
                off: centre.off + gamma(64) * (a.abs() + b.abs()),
                ..centre
            },
            a: flat(a, f.x()),
            b: flat(b, f.y()),
        })
    }

    /// The two ends of the piece over `[x, y]`, between two of the curve's breaks and so at most
    /// 1.75 long, and between them the corner where its tangents meet: its hull (`proximity`'s
    /// module docs), which it is of any piece under half a turn.
    fn hull(&self, x: f64, y: f64) -> [Seen; 3] {
        let (c, [a0, a1], [b0, b1]) = (self.centre, self.a, self.b);
        // The middle parameter rounds by an ulp of the ends', which moves a point by that much of
        // the semi-axes; the corner is out from the centre by at most 1.6 times.
        let size = a0.abs() + a1.abs() + b0.abs() + b1.abs();
        let off = 2.0 * (c.off + gamma(16) * (1.0 + x.abs() + y.abs()) * (size + c.far));
        let at = |t: f64, out: f64| {
            let (sin, cos) = fmath::sin_cos(t);
            Seen::new(
                c.u + (a0 * cos + b0 * sin) * out,
                c.v + (a1 * cos + b1 * sin) * out,
                off,
            )
        };
        let out = 1.0 / fmath::cos(0.5 * (y - x));
        [at(x, 1.0), at(0.5 * x + 0.5 * y, out), at(y, 1.0)]
    }
}

/// An angle and what it may be off by.
#[derive(Debug, Clone, Copy, Default)]
struct Angle {
    value: f64,
    bound: f64,
}

impl Angle {
    fn plus(self, o: Self) -> Self {
        let value = self.value + o.value;
        Self {
            value,
            bound: self.bound + o.bound + gamma(4) * (value.abs() + self.bound + o.bound),
        }
    }
}

/// The angle from the first of `points` to the last, seen from the axis, along any path in their
/// hull: `None` where they are not proved to lie on one side of a line through it.
fn turned(points: &[Seen]) -> Option<Angle> {
    let (a, b) = (points.first()?, points.last()?);
    let (u, v) = points
        .iter()
        .fold((0.0, 0.0), |(u, v), p| (u + p.u, v + p.v));
    let long = (u * u + v * v).sqrt();
    let clear = |p: &Seen| above(u * p.u + v * p.v, long * (p.off + gamma(8) * p.far));
    if !points.iter().all(clear) {
        return None;
    }
    // A point moved by `off` at a distance `r > off` turns by at most `asin(off / r)`, under
    // `2 off / r`; the products and the arc tangent round by a few ulps more.
    let slack = |p: &Seen| 2.0 * p.off / p.far;
    Some(Angle {
        value: fmath::atan2(a.u * b.v - a.v * b.u, a.u * b.u + a.v * b.v),
        bound: slack(a) + slack(b) + gamma(16),
    })
}

/// How far `curve` turns over `over`, and its two ends.
fn swept(
    curve: &Curve,
    over: Extent1d,
    view: &View,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Angle, [Seen; 2])>, CurveError> {
    let Some(cuts) = charged_breaks(curve, over.min(), over.max(), budget, stop)? else {
        return Ok(None);
    };
    let units = enclosure_units(curve);
    let conic = FlatConic::new(curve, view);
    let read = |x: f64, y: f64| {
        if let Some(c) = &conic {
            let seen = c.hull(x, y);
            let [a, _, b] = seen;
            return Some((turned(&seen), [a, b]));
        }
        let (points, rounding) = piece_points(curve, x, y)?;
        let seen: Vec<Seen> = points.iter().map(|p| view.see(*p, rounding)).collect();
        Some((turned(&seen), [*seen.first()?, *seen.last()?]))
    };
    let mut todo: Vec<[f64; 2]> = cuts
        .iter()
        .zip(cuts.iter().skip(1))
        .map(|(&x, &y)| [x, y])
        .collect();
    todo.reverse();
    let mut sum = Angle::default();
    let mut ends: Option<[Seen; 2]> = None;
    let mut halved = 0usize;
    while let Some([x, y]) = todo.pop() {
        budget.charge(units)?;
        stop.check()?;
        let Some((angle, [a, b])) = read(x, y) else {
            return Ok(None);
        };
        let Some(angle) = angle else {
            let m = 0.5 * x + 0.5 * y;
            if halved == MAX_HALVINGS || !(x < m && m < y) {
                return Ok(None);
            }
            halved += 1;
            todo.push([m, y]);
            todo.push([x, m]);
            continue;
        };
        sum = sum.plus(angle);
        ends = Some([ends.map_or(a, |e| e[0]), b]);
    }
    Ok(ends.map(|e| (sum, e)))
}

/// How many times the closed ring `ring` goes round the line through `from` along `axis`,
/// anticlockwise about `axis` counted up: each curve over its range, run forwards or against
/// itself, each starting where the one before it ends and the first where the last does. A gap
/// between two of them is crossed straight.
///
/// `None` where the number is not proved: a curve that meets the line or passes it too closely,
/// a range or a coordinate that is not finite, a range on a circle or an ellipse too far from zero
/// for its quarter turns to be told apart, a weight not above zero.
///
/// Every piece read is charged what an enclosure costs at the curve's degree, and every break in
/// range one unit before the breaks are listed; each polls the stop.
///
/// # Errors
///
/// [`CurveError::Exhausted`] and [`CurveError::Stopped`].
pub fn turns_round(
    ring: &[(&Curve, Extent1d, Sense)],
    from: Point3,
    axis: UnitVec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<i32>, CurveError> {
    let x = axis.as_vec().any_perp();
    let Some(y) = axis.as_vec().cross(*x).normalized() else {
        return Ok(None);
    };
    let view = View { from, x, y };
    let mut sum = Angle::default();
    // The first curve's start and the end of the last one read.
    let mut open: Option<[Seen; 2]> = None;
    for &(curve, over, sense) in ring {
        let Some((mut angle, [mut a, mut b])) = swept(curve, over, &view, budget, stop)? else {
            return Ok(None);
        };
        if sense == Sense::Reversed {
            angle.value = -angle.value;
            (a, b) = (b, a);
        }
        if let Some([_, end]) = open {
            let Some(gap) = turned(&[end, a]) else {
                return Ok(None);
            };
            sum = sum.plus(gap);
        }
        sum = sum.plus(angle);
        open = Some([open.map_or(a, |o| o[0]), b]);
    }
    let Some(last) = open.and_then(|[start, end]| turned(&[end, start])) else {
        return Ok(None);
    };
    sum = sum.plus(last);
    let turns = (sum.value / TAU).round();
    // The exact sum is a multiple of a turn, and the next one is further off than this.
    let certain = (sum.value - turns * TAU).abs() + sum.bound < 0.5 * PI;
    #[allow(clippy::cast_possible_truncation)]
    let turns = turns as i32;
    Ok(certain.then_some(turns))
}

#[cfg(test)]
#[path = "turns_tests.rs"]
mod tests;
