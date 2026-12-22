// Written for solidcorex. Apache-2.0.
//! The one curve two edges on different curves become when the vertex between them goes
//! ([`Draft::join_curves_at`](super::Draft::join_curves_at)): the pin's
//! `DeleteTopologicalVertex` (`topology/brep/p5.rs`, `prepare_vertex_join` with
//! `join_copied_curves`, `exact_bspline_of_edge` and `remove_join_knot`).
//!
//! The pin keeps the longer edge (its five-step polygon length, `approximate_length(.., 5,
//! ..)`) and joins the shorter one's curve onto the longer one's by the longer one's kind:
//!
//! - **a line** takes a straight curve on it: the line is kept, run on to the far end of
//!   the other (`Line::join_with`: the common point within the gap of the chord between
//!   the two far ends); any other curve is not joined;
//! - **a circle or ellipse** takes an arc of the same conic: the conic is kept, run on to
//!   the other's far end (`Ellipse::join_with`: radii, centre, normal and, for an ellipse,
//!   axes within the gap); any other curve is not joined;
//! - **any other kind** (a NURBS curve, and the open conics, which are B-spline kinds
//!   there) is joined as B-splines: both curves' exact nets over their edges joined end to
//!   start, the joint knot taken out where the two pieces are one span, and a joined curve
//!   that is a line or a circular arc read back as one (`create_analytic_curve`: the arc
//!   proved within the pin's scaled zero, [`Curve::as_arc`]).
//!
//! Where the two edges are on one curve value the pin's coincidence branch extends the
//! interval; here that is [`Draft::join_edges_at`](super::Draft::join_edges_at)'s run-on,
//! used first. The line route takes another curve only when it is exactly straight (a
//! line, or a NURBS curve that is one, [`Curve::as_line`]); the pin's five-sample
//! straightness test of a curved kind is not repeated (no sampled bound is recorded).
//!
//! Each route returns how far the kept curve may lie from the edges it replaces, which
//! grows the joined edge's recorded accuracy.

use std::sync::Arc;

use scx_curve::circle_gap::arc_gap;
use scx_curve::{Curve, Line};
use scx_num::cert::Method;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;

use super::heal::{RUN_ON, Why};

/// The pin's sample count for the edges' lengths (`approximate_length(.., 5, ..)`).
const LENGTH_STEPS: u32 = 5;

/// The share of the join's gap a curve may move by on a certified bound alone (the pin's
/// `remove_join_knot` constant, `1e-3 * max_gap`).
const JOINT: f64 = 1e-3;

/// One edge of the pair: its curve and interval.
#[derive(Clone, Copy)]
pub(super) struct Piece<'a> {
    pub curve: &'a Curve,
    pub interval: Extent1d,
}

/// The joined curve, its interval, and a bound on how far it lies from the two curves it
/// replaces.
pub(super) struct Joined {
    pub curve: Curve,
    pub interval: Extent1d,
    pub grown: f64,
    /// The part of `grown` that is a certified bound: the joint knot's removal
    /// ([`NurbsCurve::remove_knot`]), or an exact arc run on over by another record of its
    /// circle ([`arc_gap`]); `0` on every other route.
    pub removed: f64,
    /// What certifies `removed`.
    pub method: Method,
}

/// The curve `first` (running into the vertex) and `second` (running out of it) become,
/// within `gap` (the larger of the edges' and the vertex's accuracies). `recorded` says
/// whether the joined edge keeps a recorded accuracy: without one, no arc is read back.
///
/// # Errors
///
/// [`Why::Curves`] where the longer edge's kind does not take the other's curve (module
/// docs) or the curves are not one conic; [`Why::Interval`] where the ends are further
/// apart than `gap` or the run-on interval is not one.
pub(super) fn join(first: Piece, second: Piece, gap: f64, recorded: bool) -> Result<Joined, Why> {
    let into = length(first) >= length(second);
    let (keep, other) = if into {
        (first, second)
    } else {
        (second, first)
    };
    match keep.curve {
        Curve::Line(l) => onto_line(l, keep.interval, other, into, gap),
        Curve::Circle(_) | Curve::Ellipse(_) => onto_conic(keep, other, into, gap, recorded),
        _ => as_splines(first, second, gap, recorded),
    }
}

/// The polygon length of a piece over [`LENGTH_STEPS`] steps, the pin's estimate.
fn length(p: Piece) -> f64 {
    let (a, b) = (p.interval.min(), p.interval.max());
    let at = |i: u32| {
        p.curve
            .point(a + (b - a) * f64::from(i) / f64::from(LENGTH_STEPS))
    };
    (0..LENGTH_STEPS)
        .map(|i| (at(i + 1) - at(i)).length())
        .sum()
}

/// The ends of `p`: at the vertex, and away from it. `into` says it runs into the vertex.
fn ends(p: Piece, into: bool) -> (Point3, Point3) {
    let (s, e) = (
        p.curve.point(p.interval.min()),
        p.curve.point(p.interval.max()),
    );
    if into { (e, s) } else { (s, e) }
}

/// A bound on the distance between `a` at `s` and `b` at `t`, the points taken exactly: `0`
/// only where they are one.
fn between((a, s): (&Line, f64), (b, t): (&Line, f64)) -> f64 {
    let at =
        |o: f64, d: f64, t: f64| Expansion::of(o).add(&Expansion::of(d).mul(&Expansion::of(t)));
    let [o, d, q, e] = [
        a.origin() - Point3::new(0.0, 0.0, 0.0),
        a.direction(),
        b.origin() - Point3::new(0.0, 0.0, 0.0),
        b.direction(),
    ]
    .map(|v| [v.x, v.y, v.z]);
    let apart: [f64; 3] = core::array::from_fn(|i| {
        let [o, d, q, e] = [&o, &d, &q, &e].map(|v| v.get(i).copied().unwrap_or(f64::NAN));
        let off = at(o, d, s).sub(&at(q, e, t));
        if off.sign() == 0 {
            0.0
        } else {
            off.enclosure().mag()
        }
    });
    norm3_upper(apart)
}

/// The distance from `q` to the line through `a` along `d`.
fn off_line(q: Point3, a: Point3, d: Vec3) -> f64 {
    let n = d.dot(d);
    if n == 0.0 {
        return (q - a).length();
    }
    let w = q - a;
    (w - d * (w.dot(d) / n)).length()
}

/// A bound on how far `other`'s point at `t` stands from `l`'s at `s`: exact between two lines
/// ([`between`]), else enclosed.
fn off_end((l, s): (&Line, f64), other: Piece, t: f64) -> f64 {
    if let Curve::Line(o) = other.curve {
        return between((l, s), (o, t));
    }
    let [p, q] = [(&Curve::Line(*l), s), (other.curve, t)].map(|(c, t)| c.point_over(Ivl::from(t)));
    (p - q).norm().hi
}

/// The line `l` over `interval` run on over a straight `other` (`Line::join_with`). `into`
/// says the kept line runs into the vertex.
fn onto_line(
    l: &Line,
    interval: Extent1d,
    other: Piece,
    into: bool,
    gap: f64,
) -> Result<Joined, Why> {
    if other.curve.as_line().is_none() {
        return Err(Why::Curves);
    }
    let keep = Piece {
        curve: &Curve::Line(*l),
        interval,
    };
    let (common, far_keep) = ends(keep, into);
    let (common_other, far) = ends(other, !into);
    if (common - common_other).length() > gap {
        return Err(Why::Interval);
    }
    // collinear: the common point within the gap of the chord between the far ends
    if off_line(common, far_keep, far - far_keep) > gap {
        return Err(Why::Curves);
    }
    let d = l.direction();
    let t = (far - l.origin()).dot(d) / d.dot(d);
    let run = if into {
        (t > interval.max()).then(|| Extent1d::new(interval.min(), t))
    } else {
        (t < interval.min()).then(|| Extent1d::new(t, interval.max()))
    };
    let over = run.flatten().ok_or(Why::Interval)?;
    // the kept piece stays. The other's segment is laid on the run-on, end to end: two segments
    // stand no further apart than the farther of their ends
    let (from, to) = if into {
        (interval.max(), over.max())
    } else {
        (interval.min(), over.min())
    };
    let (s, e) = (other.interval.min(), other.interval.max());
    let (near, end) = if into { (s, e) } else { (e, s) };
    let grown = off_end((l, from), other, near).max(off_end((l, to), other, end));
    Ok(Joined {
        curve: Curve::Line(*l),
        interval: over,
        grown,
        removed: grown,
        method: Method::Interval,
    })
}

/// A circle or ellipse as `centre + a cos t x + b sin t y`, `y` carrying its sense.
struct Conic {
    centre: Point3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
    a: f64,
    b: f64,
}

fn conic(c: &Curve) -> Option<Conic> {
    let (frame, a, b, sense) = match c {
        Curve::Circle(k) => (k.frame(), k.radius().mm(), k.radius().mm(), k.sense()),
        Curve::Ellipse(k) => (k.frame(), k.semi_x().mm(), k.semi_y().mm(), k.sense()),
        _ => return None,
    };
    let s = if sense == Sense::Forward { 1.0 } else { -1.0 };
    Some(Conic {
        centre: frame.origin(),
        x: *frame.x(),
        y: *frame.y() * s,
        z: *frame.z() * s,
        a,
        b,
    })
}

/// The conic of `keep` run on over an arc of the same conic, `other`
/// (`Ellipse::join_with`). `into` says `keep` runs into the vertex.
///
/// Two exact arcs (not `recorded`) of one circle on two records, a rounding apart, join too
/// (row `PF7072`): how far the kept circle lies from the arc it runs on over is certified
/// ([`arc_gap`]), so the splice records it, as it does a joint knot's removal (PF2139) and
/// under the same share of the gap ([`JOINT`]).
fn onto_conic(
    keep: Piece,
    other: Piece,
    into: bool,
    gap: f64,
    recorded: bool,
) -> Result<Joined, Why> {
    let (Some(k), Some(o)) = (conic(keep.curve), conic(other.curve)) else {
        return Err(Why::Curves);
    };
    let radii = (k.a - o.a).abs().max((k.b - o.b).abs());
    let centre = (k.centre - o.centre).length();
    // the same plane, either way round
    let normal = k.z.cross(o.z).length();
    let circular = (k.b - k.a).abs() <= gap;
    let axes = if circular {
        0.0
    } else {
        k.x.cross(o.x).length().max(k.y.cross(o.y).length())
    };
    if radii > gap || centre > gap || normal > gap || axes > gap {
        return Err(Why::Curves);
    }
    let (common, _) = ends(keep, into);
    let (common_other, far) = ends(other, !into);
    if (common - common_other).length() > gap {
        return Err(Why::Interval);
    }
    // the far end's angle on the kept conic, past the kept arc's end at the vertex
    let w = far - k.centre;
    let t = fmath::atan2(w.dot(k.y) / k.b, w.dot(k.x) / k.a);
    let turn = core::f64::consts::TAU;
    let iv = keep.interval;
    // the last join of a ring runs on by one whole turn, which the far end's angle gives to its
    // rounding, on either side
    let whole = |run: f64| (run - turn).abs() <= RUN_ON * turn;
    let run = if into {
        let t = iv.max() + (t - iv.max()).rem_euclid(turn);
        let t = if whole(t - iv.min()) {
            iv.min() + turn
        } else {
            t
        };
        (t > iv.max() && t - iv.min() <= turn * (1.0 + RUN_ON)).then(|| Extent1d::new(iv.min(), t))
    } else {
        let t = iv.min() - (iv.min() - t).rem_euclid(turn);
        let t = if whole(iv.max() - t) {
            iv.max() - turn
        } else {
            t
        };
        (t < iv.min() && iv.max() - t <= turn * (1.0 + RUN_ON)).then(|| Extent1d::new(t, iv.max()))
    };
    let interval = run.flatten().ok_or(Why::Interval)?;
    // the kept arc stays; the other's is laid on the run-on, end to end
    let over = if into {
        Extent1d::new(iv.max(), interval.max())
    } else {
        Extent1d::new(interval.min(), iv.min())
    };
    let (grown, missed) = run_gap(&k, over.ok_or(Why::Interval)?, &o, other.interval, into);
    // two ends near each other in space may have a long arc between them (round the tip of a
    // flat ellipse): the arc itself is held to the gap
    if missed > gap || !missed.is_finite() || !grown.is_finite() {
        return Err(Why::Interval);
    }
    // ends and shapes that read as one conic's are exact edges' own, a rounding or a gap apart
    let reach = k.a.max(k.b);
    let end = (keep.curve.point(t_of(interval, into)) - far).length();
    let grown = centre + radii + reach * (normal + axes) + end;
    if !recorded
        && let (Curve::Circle(c), Curve::Circle(o)) = (keep.curve, other.curve)
        && let Some(over) = if into {
            Extent1d::new(iv.max(), interval.max())
        } else {
            Extent1d::new(interval.min(), iv.min())
        }
    {
        let off = arc_gap(c, over, o);
        if off.max(end) <= JOINT * gap {
            return Ok(Joined {
                curve: keep.curve.clone(),
                interval,
                grown: off,
                removed: off,
            });
        }
    }
    Ok(Joined {
        curve: keep.curve.clone(),
        interval,
        grown,
        removed: grown,
        method: Method::Interval,
    })
}

/// How far conic `a` over `over` and conic `b` over `was` stand apart, run together from start to
/// end, and how much of that is the arc between their ends at the vertex, at `over`'s start where
/// `into`, else its end.
///
/// `b`'s point at `phi + t` is `cb + c' cos t + d' sin t`, its arms turned by the angle `phi` of
/// `a`'s x axis on it, so at one `t` the two are at most `|ca - cb| + hypot(|a1 - c'|, |a2 - d'|)`
/// apart, whatever their radii, planes and axes. Each `t` of `over` is matched to the place on
/// `was` the same share of the way along it, `psi(t)` past `phi + t`, which adds `|psi|` times
/// `b`'s greatest speed at most. `psi` is affine in `t`, so it is largest at an end: at the start
/// it is the angle between the starts (to the nearest turn), and at the end that plus the
/// difference of the two arcs' lengths, no turn taken off. So a gap or an overlap at either end,
/// a run too long or short and a turn too many are each in the bound, by the arc and not by
/// its chord. The centres are taken off each other, so the bound's own rounding is of the radii and
/// angles, wherever the conics stand.
fn run_gap(a: &Conic, over: Extent1d, b: &Conic, was: Extent1d, into: bool) -> (f64, f64) {
    const U: f64 = f64::EPSILON / 2.0;
    let turn = core::f64::consts::TAU;
    let arms = |k: &Conic| (k.x * k.a, k.y * k.b);
    let ((a1, a2), (b1, b2)) = (arms(a), arms(b));
    let phi = fmath::atan2(a1.dot(b2), a1.dot(b1));
    let (sin, cos) = fmath::sin_cos(phi);
    let (c, d) = (b1 * cos + b2 * sin, b2 * cos - b1 * sin);
    let still = (a.centre - b.centre).length() + fmath::hypot((a1 - c).length(), (a2 - d).length());
    let start = was.min() - over.min() - phi;
    let start = start - turn * (start / turn).round();
    let end = start + (was.length() - over.length());
    // the most `b`'s point moves for its angle: its arms' largest stretch
    let speed = (b1.dot(b1).max(b2.dot(b2)) + b1.dot(b2).abs()).sqrt();
    let angles = [over.min(), over.max(), was.min(), was.max()]
        .iter()
        .fold(turn, |s, t| s + t.abs());
    // the angles' few subtractions and turns, and the arms' products
    let rounding = 8.0 * U * (speed * angles + speed + a.a.max(a.b));
    let up = 1.0 + 16.0 * U;
    let joint = if into { start } else { end };
    (
        (still + speed * start.abs().max(end.abs()) + rounding) * up,
        speed * joint.abs() * up,
    )
}

/// A bound on how far an edge on `curve` over both `i0` and `i1`, which runs on from it, stands
/// from the two: the arc between `i0`'s end and `i1`'s start, uncovered or covered twice, by the
/// curve's greatest speed there. `0` only where the two are one parameter.
pub(super) fn run_on_gap(curve: &Curve, i0: Extent1d, i1: Extent1d) -> f64 {
    let (s, t) = (i0.max(), i1.min());
    if s == t {
        return 0.0;
    }
    let shift = s - t;
    if let Some(k) = conic(curve) {
        let turn = core::f64::consts::TAU;
        let whole = (shift / turn).round() * turn;
        // over a turn, the shift, the turn (no double) and the moved end are each rounded
        let rounding = if whole == 0.0 {
            0.0
        } else {
            2.0 * f64::EPSILON * (shift.abs() + whole.abs() + (i1.max() + shift).abs())
        };
        let arc = ((shift - whole).abs() + rounding) * k.a.max(k.b);
        return arc * (1.0 + 4.0 * f64::EPSILON);
    }
    let speed = curve.enclose_jet_over(s.min(t), s.max(t)).d[0].norm().hi;
    shift.abs() * speed * (1.0 + 4.0 * f64::EPSILON)
}

/// The end of a run-on interval at the far vertex: its max when the kept curve runs into
/// the vertex, else its min.
fn t_of(i: Extent1d, into: bool) -> f64 {
    if into { i.max() } else { i.min() }
}

/// Both curves' exact nets joined end to start (`NurbsCurve::joined`), the joint knot taken
/// out where it can be, and a line or a circular arc read back as one (the pin's
/// `create_analytic_curve`, its arc within the scaled zero `EFF_ZERO (1 + |C|∞)` of the
/// point at `0.456789` of the interval, the pin's constants). The arc is read back only
/// onto an edge with a recorded accuracy, which grows by the scaled zero: an exact edge
/// has nowhere to record that the circle is not its curve to the bit, so it keeps the
/// joined B-spline.
fn as_splines(first: Piece, second: Piece, gap: f64, recorded: bool) -> Result<Joined, Why> {
    let (Ok(a), Ok(b)) = (
        first.curve.nurbs_over(first.interval),
        second.curve.nurbs_over(second.interval),
    ) else {
        return Err(Why::Interval);
    };
    let moved = (first.curve.point(first.interval.max())
        - second.curve.point(second.interval.min()))
    .length();
    let joined = a.joined(&b, gap).map_err(|_| Why::Interval)?;
    let (joined, merged) = merge_joint(joined, a.domain().max(), gap);
    let interval = joined.domain();
    let curve = Curve::Nurbs(Arc::new(joined));
    if let Some(line) = curve.as_line() {
        return Ok(Joined {
            curve: Curve::Line(line),
            interval,
            grown: 0.5 * moved + merged,
            removed: merged,
            method: Method::Bernstein,
        });
    }
    let probe = curve.point(interval.min() + 0.456_789 * interval.length());
    let scaled_zero = EFF_ZERO * (1.0 + probe.max_dimension());
    if recorded && let Some((circle, angles)) = curve.as_arc(interval, scaled_zero) {
        return Ok(Joined {
            curve: Curve::Circle(circle),
            interval: angles,
            grown: 0.5 * moved + merged + scaled_zero,
            removed: merged,
            method: Method::Bernstein,
        });
    }
    Ok(Joined {
        curve,
        interval,
        grown: 0.5 * moved + merged,
        removed: merged,
        method: Method::Bernstein,
    })
}

/// The joined curve with the joint at `u` taken out where its two pieces are one polynomial
/// (or rational) piece, and how far that moved it: the pin's `remove_join_knot`, which
/// merges the two Bezier spans of a join when the shorter is a piece of the longer
/// continued, to a thousandth of the join's gap (its constant, `1e-3 * max_gap`). Here
/// every copy of the joint knot must come out within that ([`NurbsCurve::remove_knot`],
/// whose bound is the moved distance), or the joint is kept. The bound is certified, so an
/// edge with no recorded accuracy takes it as its record (the splice's, PF2139): a joint
/// of two exact pieces of one conic moves by rounding alone.
fn merge_joint(joined: NurbsCurve<3>, u: f64, gap: f64) -> (NurbsCurve<3>, f64) {
    let p = joined.degree();
    match joined.remove_knot(u, p, JOINT * gap) {
        Ok(r) if r.removed == p => (r.curve, r.bound),
        _ => (joined, 0.0),
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use core::f64::consts::TAU;

    use scx_curve::{Circle, Curve};
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};

    use super::{Piece, join};

    /// The rim of a disc parted at 0 and at `at` degrees, the short arc read from another
    /// frame of the circle (as a Boolean's arc is): the last join closes the ring, one whole
    /// turn whatever side of it the far end's angle rounds to (row `PF7072`: refused at some
    /// angles and not at others).
    #[test]
    fn two_arcs_of_one_circle_close_its_ring_at_every_angle() {
        let circle = |turn: f64| {
            let (s, c) = fmath::sin_cos(turn);
            let x = Vec3::new(c, s, 0.0);
            let at = Frame::new(Point3::new(0.0, 0.0, 20.0), Vec3::Z, x).unwrap();
            Curve::Circle(Circle::new(at, Length::from_mm(50.0), Sense::Forward).unwrap())
        };
        for k in 1..720 {
            let at = TAU * f64::from(k) / 720.0;
            let turn = (0.37 * f64::from(k)) % TAU;
            let (long, short) = (circle(0.0), circle(turn));
            let arc = |curve, a, b| Piece {
                curve,
                interval: Extent1d::new(a, b).unwrap(),
            };
            let first = arc(&long, 0.0, at);
            let second = arc(&short, at - turn, TAU - turn);
            for (a, b) in [(first, second), (second, first)] {
                for recorded in [true, false] {
                    let j = join(a, b, 1e-6, recorded).unwrap_or_else(|e| panic!("{k}: {e:?}"));
                    let run = j.interval.length();
                    assert!((run - TAU).abs() <= 8.0 * f64::EPSILON * TAU, "{k}: {run}");
                    assert!(j.grown < 1e-11, "{k}: {}", j.grown);
                    // an exact pair's move is certified whole, so the splice can record it
                    assert!(recorded || j.grown == j.removed, "{k}: {}", j.grown);
                }
            }
        }
    }
}
