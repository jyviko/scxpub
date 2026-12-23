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

use scx_curve::{Curve, Line};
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
pub(super) const JOINT: f64 = 1e-3;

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
    /// ([`NurbsCurve::remove_knot`]), or the whole change of an exact arc run on over by another
    /// record of its circle ([`run_gap`]); `0` on every other route.
    pub removed: f64,
    /// What certifies `removed`.
    pub method: Method,
}

/// The curve `first` (running into the vertex) and `second` (running out of it) become,
/// within `gap` (the larger of the edges' and the vertex's accuracies). `recorded` says
/// whether the joined edge keeps a recorded accuracy: without one, no arc is read back.
/// `closes` says the two edges' far ends are one vertex, so the joined edge is a ring.
///
/// # Errors
///
/// [`Why::Curves`] where the longer edge's kind does not take the other's curve (module
/// docs) or the curves are not one conic; [`Why::Interval`] where the ends are further
/// apart than `gap` or the run-on interval is not one.
pub(super) fn join(
    first: Piece,
    second: Piece,
    gap: f64,
    recorded: bool,
    closes: bool,
) -> Result<Joined, Why> {
    let into = length(first) >= length(second);
    let (keep, other) = if into {
        (first, second)
    } else {
        (second, first)
    };
    match keep.curve {
        Curve::Line(l) => onto_line(l, keep.interval, other, into, gap),
        Curve::Circle(_) | Curve::Ellipse(_) => {
            onto_conic(keep, other, into, gap, recorded, closes)
        }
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
/// (row `PF7072`): how far the run-on stands from the arc it replaces, the gap at the vertex and
/// a ring's closing gap in it, is bounded whole ([`run_gap`]), so the splice records it, as it
/// does a joint knot's removal (PF2139) and under the same share of the gap ([`JOINT`]). Past
/// that share nothing is certified (`removed` is `0`) and the splice leaves the pair. The
/// bound is kept whatever the evaluated ends say: far from the origin two points a gap apart
/// round to one (review 1227G). So an exact ellipse pair, for which no share is granted, is left.
///
/// The run is a whole turn only where the edge `closes` on one vertex. Two far ends that
/// nearly meet are two vertices, and the run stops at its own.
fn onto_conic(
    keep: Piece,
    other: Piece,
    into: bool,
    gap: f64,
    recorded: bool,
    closes: bool,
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
    let parted = (common - common_other).length();
    if parted > gap {
        return Err(Why::Interval);
    }
    // the far end's angle on the kept conic, past the kept arc's end at the vertex
    let w = far - k.centre;
    let t = fmath::atan2(w.dot(k.y) / k.b, w.dot(k.x) / k.a);
    let turn = core::f64::consts::TAU;
    let iv = keep.interval;
    // an edge that closes on one vertex runs one whole turn. An exact pair's bound counts what
    // that moves; a recorded pair's run is taken for one only where the far end's angle is one
    // to its rounding
    let whole = |run: f64| closes && (!recorded || (run - turn).abs() <= RUN_ON * turn);
    let run = if into {
        let t = iv.max() + (t - iv.max()).rem_euclid(turn);
        if whole(t - iv.min()) {
            Some(Extent1d::new(iv.min(), iv.min() + turn))
        } else {
            (t > iv.max() && t - iv.min() <= turn).then(|| Extent1d::new(iv.min(), t))
        }
    } else {
        let t = iv.min() - (iv.min() - t).rem_euclid(turn);
        if whole(iv.max() - t) {
            Some(Extent1d::new(iv.max() - turn, iv.max()))
        } else {
            (t < iv.min() && iv.max() - t <= turn).then(|| Extent1d::new(t, iv.max()))
        }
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
    if recorded {
        return Ok(Joined {
            curve: keep.curve.clone(),
            interval,
            grown,
            removed: 0.0,
        });
    }
    // an exact pair has no record to grow: a circle's whole change, the gap at the vertex in
    // it, is certified or the pair is left
    let (Curve::Circle(_), Curve::Circle(_)) = (keep.curve, other.curve) else {
        return Err(Why::Interval);
    };
    let over = if into {
        Extent1d::new(iv.max(), interval.max())
    } else {
        Extent1d::new(interval.min(), iv.min())
    };
    let off = run_gap(&k, over.ok_or(Why::Interval)?, &o, other.interval);
    if off.is_nan() || off > JOINT * gap {
        return Err(Why::Interval);
    }
    Ok(Joined {
        curve: keep.curve.clone(),
        interval,
        grown: off,
        removed: off,
    })
}

/// The longest arm of a circle or ellipse, the most a point of it moves for its angle; `0` for
/// any other curve.
pub(super) fn arm(c: &Curve) -> f64 {
    conic(c).map_or(0.0, |k| k.a.max(k.b))
}

/// A bound on how far conic `a` over `over` and conic `b` over `was` stand apart, run
/// together from start to end: every point of either within it of a point of the other's own
/// arc, not of its whole circle.
///
/// `b`'s point at `phi + t` is `cb + c' cos t + d' sin t`, its arms turned by the angle `phi` of
/// `a`'s x axis on it, so at one `t` the two are at most `|ca - cb| + hypot(|a1 - c'|,
/// |a2 - d'|)` apart, whatever their radii, planes and axes. Each `t` of `over` is matched to the
/// place on `was` the same share of the way along it, `psi(t)` past `phi + t`, which adds `rb
/// |psi|` at most. `psi` is affine in `t`, so it is largest at an end: at the start it is the angle
/// between the starts (to the nearest turn), and the end's is that plus the difference of the
/// two arcs' lengths, no turn taken off. So a gap at either end, a run too long or short and a
/// turn too many are each in the bound. Two arcs run opposite ways are about `2 r` apart by the
/// first term. The points are read from the centres, so the bound's own rounding is of the
/// radii and angles, wherever the circles stand.
fn run_gap(a: &Conic, over: Extent1d, b: &Conic, was: Extent1d) -> f64 {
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
    (still + speed * start.abs().max(end.abs()) + rounding) * (1.0 + 16.0 * U)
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

    use super::{Piece, Why, conic, join};

    /// A circle of radius 50 about the origin, its x axis at `turn`.
    fn rim(turn: f64) -> Curve {
        let (s, c) = fmath::sin_cos(turn);
        let at = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        Curve::Circle(Circle::new(at, Length::from_mm(50.0), Sense::Forward).unwrap())
    }

    /// The farthest any point of `new` is from the nearer of the two arcs it replaces, by
    /// 200 thousand stations, those near the arcs' ends as close as their gaps.
    fn strays(new: Piece, old: [(f64, f64); 2]) -> f64 {
        let r = 50.0;
        let (a, b) = (new.interval.min(), new.interval.max());
        let ends = old.iter().flat_map(|&(p, q)| [p, q]);
        let near = ends.flat_map(|e| (-200..=200).map(move |k| e + 1e-9 * f64::from(k)));
        let near = near.chain((-200..=200).map(|k| TAU + 1e-13 * f64::from(k)));
        let all = (0..=200_000).map(|k| a + (b - a) * f64::from(k) / 200_000.0);
        all.chain(near)
            .filter(|t| (a..=b).contains(t))
            .map(|t| {
                let p = new.curve.point(t);
                let angle = fmath::atan2(p.y, p.x).rem_euclid(TAU);
                old.iter()
                    .map(|&(lo, hi)| {
                        let off = [angle - TAU, angle, angle + TAU]
                            .iter()
                            .map(|x| (lo - x).max(x - hi).max(0.0))
                            .fold(f64::INFINITY, f64::min);
                        2.0 * r * fmath::sin(off / 2.0)
                    })
                    .fold(f64::INFINITY, f64::min)
            })
            .fold(0.0, f64::max)
    }

    /// Two exact arcs whose ends at the vertex stand 5e-6 apart, within the gap (review
    /// 1222xO): the bridge between them is part of the move, which is past the share of the gap
    /// a certified move may take. In either order the pair is left, never joined on a bound that
    /// says 1e-13.
    #[test]
    fn a_gap_at_the_vertex_is_part_of_the_move() {
        let (one, two) = (rim(0.0), rim(0.5));
        for (gap, joins) in [(1e-7, false), (1e-11, true)] {
            let first = Piece {
                curve: &one,
                interval: Extent1d::new(0.0, 4.0).unwrap(),
            };
            let second = Piece {
                curve: &two,
                interval: Extent1d::new(3.5 + gap, 4.5).unwrap(),
            };
            // the same pair with the longer arc second
            let (long, short) = (
                Piece {
                    curve: &one,
                    interval: Extent1d::new(1.0, 5.0).unwrap(),
                },
                Piece {
                    curve: &two,
                    interval: Extent1d::new(-0.5, 0.5 - gap).unwrap(),
                },
            );
            let old = [
                [(0.0, 4.0), (4.0 + gap, 5.0)],
                [(1.0, 5.0), (0.0, 1.0 - gap)],
            ];
            for ((a, b), old) in [(first, second), (short, long)].into_iter().zip(old) {
                let got = join(a, b, 1e-5, false, false);
                if !joins {
                    assert_eq!(got.err(), Some(Why::Interval));
                    continue;
                }
                let j = got.unwrap();
                assert!((j.interval.length() - 5.0).abs() < 1e-12);
                assert_eq!(j.grown, j.removed);
                let off = strays(
                    Piece {
                        curve: &j.curve,
                        interval: j.interval,
                    },
                    old,
                );
                // the bridge's middle is half the gap from either arc
                assert!(j.removed >= 50.0 * gap && j.removed < 1e-8, "{}", j.removed);
                assert!(off <= j.removed, "{off} past {}", j.removed);
            }
        }
    }

    /// Two exact arcs whose far ends stop 4e-12 of a turn short of each other (review 1222xO):
    /// two vertices leave the gap open; one vertex closes the ring, and the closing gap is in
    /// the move.
    #[test]
    fn a_ring_closes_only_on_one_vertex_and_its_closing_gap_is_part_of_the_move() {
        let (one, two) = (rim(0.0), rim(0.5));
        let short = 4e-12;
        let first = Piece {
            curve: &one,
            interval: Extent1d::new(0.0, 4.0).unwrap(),
        };
        let second = Piece {
            curve: &two,
            interval: Extent1d::new(3.5, TAU - 0.5 - short).unwrap(),
        };
        let (before, long) = (
            Piece {
                curve: &two,
                interval: Extent1d::new(short - 0.5, 1.5).unwrap(),
            },
            Piece {
                curve: &one,
                interval: Extent1d::new(2.0, TAU).unwrap(),
            },
        );
        let old = [[(0.0, 4.0), (4.0, TAU - short)], [(2.0, TAU), (short, 2.0)]];
        for ((a, b), old) in [(first, second), (before, long)].into_iter().zip(old) {
            for closes in [false, true] {
                let j = join(a, b, 1e-5, false, closes).unwrap();
                let run = j.interval.length();
                let want = if closes { TAU } else { TAU - short };
                assert!((run - want).abs() < 4e-15, "{closes}: {run}");
                assert_eq!(j.grown, j.removed);
                let off = strays(
                    Piece {
                        curve: &j.curve,
                        interval: j.interval,
                    },
                    old,
                );
                assert!(off <= j.removed, "{closes}: {off} past {}", j.removed);
                let gap = 50.0 * short;
                assert_eq!(j.removed >= 0.99 * gap, closes, "{}", j.removed);
                assert!(j.removed < 1e-8);
            }
        }
        // a closing gap past the share a certified move may take is left open
        let wide = Piece {
            curve: &two,
            interval: Extent1d::new(3.5, TAU - 0.5 - 1e-7).unwrap(),
        };
        assert_eq!(
            join(first, wide, 1e-5, false, true).err(),
            Some(Why::Interval)
        );
        assert!(join(first, wide, 1e-5, false, false).is_ok());
    }

    /// Arcs that run opposite ways, or whose lengths are a turn apart, are not the one run.
    #[test]
    fn a_turn_too_many_or_the_other_way_round_is_in_the_bound() {
        let gap =
            |a, over, b, was| super::run_gap(&conic(a).unwrap(), over, &conic(b).unwrap(), was);
        let (a, b) = (rim(0.0), rim(0.5));
        let iv = |lo, hi| Extent1d::new(lo, hi).unwrap();
        assert!(gap(&a, iv(4.0, 5.0), &b, iv(3.5, 4.5)) < 2e-12);
        assert!(gap(&a, iv(4.0, 5.0), &b, iv(3.5 + TAU, 4.5 + TAU)) < 2e-12);
        assert!(gap(&a, iv(4.0, 5.0), &b, iv(3.5, 4.5 + TAU)) > 300.0);
        let radius = Length::from_mm(50.0);
        let back = Curve::Circle(Circle::new(Frame::WORLD, radius, Sense::Reversed).unwrap());
        assert!(gap(&a, iv(4.0, 5.0), &back, iv(-5.0, -4.0)) > 10.0);
    }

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
                    let j =
                        join(a, b, 1e-5, recorded, true).unwrap_or_else(|e| panic!("{k}: {e:?}"));
                    let run = j.interval.length();
                    assert!((run - TAU).abs() <= 8.0 * f64::EPSILON * TAU, "{k}: {run}");
                    assert!(j.grown < 1e-11, "{k}: {}", j.grown);
                    // two far ends that are not one vertex make no ring: the run stops at its own
                    if let Ok(open) = join(a, b, 1e-5, recorded, false) {
                        assert!(open.interval.length() <= TAU, "{k}");
                    }
                    // an exact pair's move is certified whole, so the splice can record it
                    assert!(recorded || j.grown == j.removed, "{k}: {}", j.grown);
                }
            }
        }
    }
}
