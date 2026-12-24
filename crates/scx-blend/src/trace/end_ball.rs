// Written for solidcorex. Apache-2.0.

//! Row `PF7410` (review 1237X): which ball of an end's plane is the round's own.
//!
//! The plane an open link's centre march starts or ends in can hold several balls that touch
//! both supports: the mirror image across a hole, or one against a further piece of the same
//! surface. Each has the asked offsets, and how far it stands from the edge says nothing: in a
//! narrow wedge the round's own ball is many radii off, a wrong one can be near. What tells
//! the round's ball is that it is the edge itself grown to the asked size, so a ball is taken
//! only where it is linked to the edge ([`grown`]), or is the one the plane was given with.

use scx_brep::EdgeId;
use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_surface::blend::{StationError, Support};

use super::radial::EndPlane;
use super::{ABOVE, CENTRE_TURN, centre_on};
use crate::TraceError;

/// The share of the size a ball is grown by at once, and the least: choices of method.
pub(super) const GROWN: f64 = 0.125;
pub(super) const FINEST: f64 = 1.0 / 4096.0;

/// How far a grown ball may stand from where its step's tangent puts it, as a share of the
/// step: a choice of method (a longer way off is a step to halve, or another ball).
const OFF_STEP: f64 = 0.5;

/// The least cosine between two balls' normals at a support for their feet to be one: a choice
/// of method. Balls of one centre with feet further apart are told by [`grown`].
const ONE_FOOT: f64 = 1.0 - 1e-6;

/// The least sine between the supports' normals an edge's sense is read at, as [`centre_on`]'s
/// corner asks.
const TANGENT: f64 = 1e-6;

/// Why an open link has no centre spine.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum NoSpine {
    /// A centre along it is not found, or the march does not reach the link's end.
    Missed,
    /// Which ball of the plane at the edge's parameter `t`, an end of the link, is the round's
    /// is not decided.
    End { t: f64 },
}

impl NoSpine {
    /// The refusal of the undecided end on `edge`; `None` where a centre is only not found.
    pub(super) fn undecided(self, edge: EdgeId) -> Option<TraceError> {
        match self {
            Self::Missed => None,
            Self::End { t } => Some(TraceError::Station {
                edge,
                cause: StationError::Undecided { t, residual: None },
            }),
        }
    }
}

/// The ball at a link's end: its centre, the centres' unit tangent there (`m0 x m1`, as
/// [`centre_on`] gives it) and its feet.
#[derive(Clone, Copy, Debug)]
pub(super) struct EndBall {
    pub(super) centre: Point3,
    pub(super) tangent: Vec3,
    pub(super) feet: [Point2; 2],
}

/// The end's plane holds balls, and which is the round's is not decided.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Undecided;

/// The round's ball in `plane` at a link's end, whose edge runs through `edge` (a point and
/// its direction). It is solved from both `seeds`, the link's middle feet and the feet of the
/// plane's own point:
///
/// - a plane given by a ball's centre (a section two links share) holds that ball;
/// - where both seeds give one ball, on the same feet and passing the plane the edge's way
///   ([`turned_over`]), it is that one;
/// - else it is the ball [`grown`] from the edge.
///
/// `Ok(None)` where neither seed finds a ball (the supports turn tangent there).
///
/// perf: PF7410: two centre solves and the edge's feet at an end, and the growth only where the
/// two differ.
#[allow(clippy::too_many_arguments)]
pub(super) fn end_ball(
    supports: &[Support; 2],
    [middle, own]: [Option<[Point2; 2]>; 2],
    offsets: [f64; 2],
    edge: (Point3, Vec3),
    plane: EndPlane,
    scale: f64,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EndBall>, Undecided> {
    let (a, _) = plane;
    let mut from = |feet: Option<[Point2; 2]>| {
        solved(supports, feet?, offsets, a, plane, scale, aim, budget, stop)
    };
    let found = [from(middle), from(own)];
    pick(
        supports, found, offsets, edge, plane, scale, aim, budget, stop,
    )
}

/// The ball in `plane` found by [`centre_on`] from the centre `x` and the feet `feet`, its feet
/// carried over a closed net's own seam: a search for a foot stops at the end of the net's
/// domain, and an edge that starts on that seam can have its ball's foot just past it. A foot
/// that stopped on an end whose other end is the same point is searched for again from there,
/// and that ball is the one where its foot leaves the end, or where none was found before (the
/// first foot, stopped short, held no ball).
///
/// perf: PF7410: one more centre solve where a foot stops on a closed net's seam.
#[allow(clippy::too_many_arguments)]
fn solved(
    supports: &[Support; 2],
    feet: [Point2; 2],
    offsets: [f64; 2],
    x: Point3,
    (a, n): EndPlane,
    scale: f64,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<EndBall> {
    // the ball found from `x` and `feet`, and the feet the search ended on, found or not
    let mut from = |x: Point3, mut feet: [Point2; 2]| {
        let ball = centre_on(
            supports, &mut feet, offsets, x, a, n, scale, aim, budget, stop,
        )
        .map(|(centre, tangent)| EndBall {
            centre,
            tangent,
            feet,
        });
        (ball, feet)
    };
    let (mut ball, mut ended) = from(x, feet);
    for (k, s) in supports.iter().enumerate() {
        let over = |feet: &[Point2; 2]| {
            let at = feet.get(k)?;
            over_seam(s.surface(), *at, aim)
        };
        let Some(to) = over(&ended) else {
            continue;
        };
        let mut feet = ended;
        if let Some(slot) = feet.get_mut(k) {
            *slot = to;
        }
        let (across, at) = from(ball.map_or(x, |b| b.centre), feet);
        if across.is_some() && (ball.is_none() || over(&at).is_none()) {
            (ball, ended) = (across, at);
        }
    }
    ball
}

/// The same point of a net from the other end of its domain, where `at` stands on an end and
/// the net closes there (the two ends' points within `aim`); `None` elsewhere.
fn over_seam(surface: &Surface, at: Point2, aim: f64) -> Option<Point2> {
    let Surface::Nurbs(net) = surface else {
        return None;
    };
    let other = |axis: ParamAxis, t: f64| {
        let (lo, hi) = net.knot_vector(axis).ends();
        let near = 4.0 * f64::EPSILON * lo.abs().max(hi.abs());
        if (t - lo).abs() <= near {
            Some(hi)
        } else if (t - hi).abs() <= near {
            Some(lo)
        } else {
            None
        }
    };
    let ends = [
        other(ParamAxis::U, at.x).map(|u| Point2::new(u, at.y)),
        other(ParamAxis::V, at.y).map(|v| Point2::new(at.x, v)),
    ];
    let here = surface.point(at);
    (ends.into_iter().flatten()).find(|to| (surface.point(*to) - here).length() <= aim)
}

/// [`end_ball`] of the balls the two seeds gave.
#[allow(clippy::too_many_arguments)]
fn pick(
    supports: &[Support; 2],
    [middle, own]: [Option<EndBall>; 2],
    offsets: [f64; 2],
    edge: (Point3, Vec3),
    plane: EndPlane,
    scale: f64,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EndBall>, Undecided> {
    // two centres each within `aim` of the true one
    let one = |x: Point3, y: Point3| (x - y).length() <= 2.0 * aim;
    if let Some(known) = own.filter(|b| one(b.centre, plane.0)) {
        return Ok(Some(known));
    }
    match (middle, own) {
        (None, None) => return Ok(None),
        (Some(m), Some(o))
            if one(m.centre, o.centre)
                && same_feet(supports, m.feet, o.feet)
                && !turned_over(supports, m, edge, plane, budget, stop) =>
        {
            return Ok(Some(m));
        }
        _ => {}
    }
    grown(supports, offsets, edge, plane, scale, aim, budget, stop)
        .map(Some)
        .ok_or(Undecided)
}

/// Whether `ball` has `m0 x m1` against the edge's own way through its plane: then a fold lies
/// between it and the edge, and it is another branch's ([`grown`]). `false` where the edge has
/// no such sense to read (the supports tangent there, or `edge` not on both).
fn turned_over(
    supports: &[Support; 2],
    ball: EndBall,
    (p, d): (Point3, Vec3),
    (_, n): EndPlane,
    budget: &mut Budget,
    stop: &Stop,
) -> bool {
    let Some([m0, m1]) =
        edge_feet(supports, p, budget, stop).and_then(|feet| normals(supports, feet))
    else {
        return false;
    };
    let t = m0.cross(m1);
    t.length() > TANGENT && d.dot(n) > 0.0 && t.dot(d) * ball.tangent.dot(n) < 0.0
}

/// The feet of the edge's point `p` on both supports.
fn edge_feet(
    supports: &[Support; 2],
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<[Point2; 2]> {
    let mut feet = [Point2::ORIGIN; 2];
    for (s, slot) in supports.iter().zip(&mut feet) {
        *slot = s
            .surface()
            .invert(p, None, None, budget, stop)
            .ok()?
            .foot()
            .at;
    }
    Some(feet)
}

/// Whether two balls of one centre touch both supports at the same feet, by their normals.
fn same_feet(supports: &[Support; 2], x: [Point2; 2], y: [Point2; 2]) -> bool {
    match (normals(supports, x), normals(supports, y)) {
        (Some(a), Some(b)) => a.iter().zip(b).all(|(m, k)| m.dot(k) >= ONE_FOOT),
        _ => false,
    }
}

/// The supports' unit normals toward the ball at `feet`.
fn normals(supports: &[Support; 2], [u0, u1]: [Point2; 2]) -> Option<[Vec3; 2]> {
    let [s0, s1] = supports;
    let at =
        |s: &Support, uv: Point2| Some(s.surface().normal(uv, ABOVE)?.as_vec() * s.side().sign());
    Some([at(s0, u0)?, at(s1, u1)?])
}

/// The edge at `p`, running along `d`, grown to the ball of the asked size in `plane`: the
/// balls of every share of the offsets, from none at `p`, the plane carried from the edge's
/// own there to `plane` along with them. Each ball is solved from the one before, moved along
/// the family's own derivative, and is taken as the next one only where
///
/// - it lies by [`OFF_STEP`] of the step at most from where that puts it,
/// - neither its normals nor the centres' path have turned past [`CENTRE_TURN`], and
/// - `(m0 x m1) . n` keeps its sign: it is zero where the family folds, and two balls on
///   either side of a fold have it opposite.
///
/// Else the step is halved, down to [`FINEST`] of the size; `None` there. The steps are
/// sampled: nothing between two of them is proved.
#[allow(clippy::too_many_arguments)]
fn grown(
    supports: &[Support; 2],
    offsets: [f64; 2],
    (p, d): (Point3, Vec3),
    (a, n): EndPlane,
    scale: f64,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<EndBall> {
    let (d, n) = (d.normalized()?.as_vec(), n.normalized()?.as_vec());
    // carried between the two, a plane faced against the edge would pass through none
    if !(d.dot(n) > 0.0) {
        return None;
    }
    let size = offsets[0].abs().max(offsets[1].abs());
    let feet = edge_feet(supports, p, budget, stop)?;
    // an end that is not on both supports is no edge of theirs: nothing to grow
    let on = |s: &Support, at: Point2| (s.surface().point(at) - p).length() <= FINEST * size;
    if !supports.iter().zip(feet).all(|(s, at)| on(s, at)) {
        return None;
    }
    let (across, turn) = (a - p, n - d);
    let plane = |share: f64| (p + across * share, d + turn * share);
    let mut m = normals(supports, feet)?;
    let sense = {
        let along = m[0].cross(m[1]).normalized()?.as_vec().dot(d);
        if along == 0.0 {
            return None;
        }
        along.signum()
    };
    let mut ball = EndBall {
        centre: p,
        tangent: m[0].cross(m[1]).normalized()?.as_vec(),
        feet,
    };
    let (mut share, mut step) = (0.0, GROWN);
    while share < 1.0 {
        // the family's derivative by the share: each foot's plane moves out by its offset, and
        // the end's plane as it is carried
        let (at, normal) = plane(share);
        let [m0, m1] = m;
        let along = m0.cross(m1);
        let det = normal.dot(along);
        if !(det * sense > 0.0) {
            return None;
        }
        let carried = normal.dot(across) - turn.dot(ball.centre - at);
        let rate =
            (m1.cross(normal) * offsets[0] + normal.cross(m0) * offsets[1] + along * carried)
                * (1.0 / det);
        let next = f64::min(share + step, 1.0);
        let ahead = rate * (next - share);
        let guess = ball.centre + ahead;
        let (at, normal) = plane(next);
        budget.charge(1).ok()?;
        let taken = solved(
            supports,
            ball.feet,
            offsets.map(|o| o * next),
            guess,
            (at, normal),
            scale,
            aim,
            budget,
            stop,
        )
        .and_then(|b| {
            let k = normals(supports, b.feet)?;
            let follows = (b.centre - guess).length() <= OFF_STEP * ahead.length() + aim
                && b.tangent.dot(ball.tangent) >= CENTRE_TURN
                && b.tangent.dot(normal) * sense > 0.0
                && m.iter().zip(k).all(|(m, k)| m.dot(k) >= CENTRE_TURN);
            follows.then_some((b, k))
        });
        match taken {
            Some((b, k)) => {
                (ball, m, share) = (b, k, next);
                step = f64::min(2.0 * step, GROWN);
            }
            None if step > FINEST && !stop.is_set() => step *= 0.5,
            None => return None,
        }
    }
    Some(ball)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use std::sync::Arc;

    use scx_curve::{Circle, Curve, Curve2, Line, Line2};
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Vec2;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Plane;
    use scx_surface::blend::Side;

    use super::*;

    const AIM: f64 = 1e-6;
    /// The bent section's radius at the wedge's edge, about the axis `x = -AXIS`, along y.
    const AXIS: f64 = 40.0;

    /// Review 1237X's section: the plane y = 0 and the graph y = 0.2 x from x = -0.1 on, with
    /// y = -x - 0.12 to its left, one degree 1 net with its corner on a knot. The wedge opens
    /// to the right from the edge at the origin. Straight along z over [0, 40], or `bent` by a
    /// quarter turn about the axis at x = -[`AXIS`]. The ball is above the plane, below the graph.
    fn section(bent: bool) -> [Support; 2] {
        let on = |s: Surface| {
            let rail = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
            Support::new(Arc::new(s), Side::Front, Curve2::Line(rail))
        };
        let plane = Plane::new(Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap());
        let profile = [(-6.0, 5.88), (-0.1, -0.02), (20.0, 4.0)];
        let u = KnotVector::new(1, vec![0.0, 0.0, 0.3, 1.0, 1.0]).unwrap();
        let mut points = Vec::new();
        let (v, weights) = if bent {
            let half = 0.5_f64.sqrt();
            for (x, y) in profile {
                let rho = AXIS + x;
                points.extend([[x, y, 0.0], [x, y, rho], [-AXIS, y, rho]]);
            }
            let w = [1.0, half, 1.0].repeat(3);
            (
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                Some(Net::new(3, 3, w).unwrap()),
            )
        } else {
            for (x, y) in profile {
                points.extend([[x, y, 0.0], [x, y, 40.0]]);
            }
            (KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(), None)
        };
        let across = if bent { 3 } else { 2 };
        let net = Net::new(3, across, points).unwrap();
        let graph = NurbsSurface::new(u, v, net, weights).unwrap();
        [
            on(Surface::Plane(plane)),
            on(Surface::Nurbs(Arc::new(graph))),
        ]
    }

    /// The wedge's edge, by way of its parameter interval; `back` runs it the other way.
    fn edge(bent: bool, back: bool) -> (Curve, [f64; 2]) {
        if bent {
            let centre = Point3::new(-AXIS, 0.0, 0.0);
            let (axis, x) = if back {
                (Vec3::Y, Vec3::Z)
            } else {
                (-Vec3::Y, Vec3::X)
            };
            let frame = Frame::new(centre, axis, x).unwrap();
            let circle = Circle::new(frame, Length::from_mm(AXIS), Sense::Forward).unwrap();
            (Curve::Circle(circle), [0.0, core::f64::consts::FRAC_PI_2])
        } else {
            let (from, dir) = if back {
                (Point3::new(0.0, 0.0, 40.0), -Vec3::Z)
            } else {
                (Point3::ORIGIN, Vec3::Z)
            };
            (Curve::Line(Line::new(from, dir).unwrap()), [0.0, 40.0])
        }
    }

    /// The wedge's own centre and the other one, by x: both have y = 1, and 1 from each piece.
    fn centres() -> [f64; 2] {
        [
            (1.0 + 1.04_f64.sqrt()) / 0.2,
            -1.12 - core::f64::consts::SQRT_2,
        ]
    }

    /// The ball at section coordinate `x` in the straight section's plane at the edge's `z`.
    fn ball_at(supports: &[Support; 2], x: f64, z: f64) -> EndBall {
        let c = Point3::new(x, 1.0, z);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut feet = edge_feet(supports, c, &mut budget, &stop).unwrap();
        let (centre, tangent) = centre_on(
            supports,
            &mut feet,
            [1.0, 1.0],
            c,
            c,
            Vec3::Z,
            1.0,
            AIM,
            &mut budget,
            &stop,
        )
        .unwrap();
        assert!((centre - c).length() <= AIM, "{x}: {centre:?}");
        EndBall {
            centre,
            tangent,
            feet,
        }
    }

    /// Row PF7410 (review 1237X): the section holds two balls with the asked offsets, their feet
    /// the nearest on both supports, and the wrong one is four times nearer the edge. Whichever
    /// seeds gave which, and where both gave the wrong one, the ball picked is the wedge's.
    #[test]
    fn the_ball_picked_is_the_one_linked_to_the_edge_not_the_nearest() {
        let supports = section(false);
        let [x, wrong] = centres();
        assert!(wrong.abs() * 3.9 < x);
        let (right, wrong) = (ball_at(&supports, x, 7.0), ball_at(&supports, wrong, 7.0));
        let p = Point3::new(0.0, 0.0, 7.0);
        for d in [Vec3::Z, -Vec3::Z] {
            for (i, found) in [
                [Some(wrong), Some(right)],
                [Some(right), Some(wrong)],
                [Some(wrong), None],
                [None, Some(wrong)],
                [Some(wrong), Some(wrong)],
                [Some(right), Some(right)],
            ]
            .into_iter()
            .enumerate()
            {
                let got = pick(
                    &supports,
                    found,
                    [1.0, 1.0],
                    (p, d),
                    (p, d),
                    1.0,
                    AIM,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                let c = got.unwrap().unwrap().centre;
                assert!((c - Point3::new(x, 1.0, 7.0)).length() <= AIM, "{i}: {c:?}");
            }
        }
    }

    /// A plane given by a ball's own centre holds that ball, whatever the other seed gives; one
    /// whose edge is not on the supports has nothing to grow from: not decided.
    #[test]
    fn a_plane_given_by_its_ball_keeps_it_and_one_off_the_edge_is_undecided() {
        let supports = section(false);
        let [x, wrong] = centres();
        let (right, wrong) = (ball_at(&supports, x, 7.0), ball_at(&supports, wrong, 7.0));
        let ask = |edge: Point3, point: Point3| {
            pick(
                &supports,
                [Some(wrong), Some(right)],
                [1.0, 1.0],
                (edge, Vec3::Z),
                (point, Vec3::Z),
                1.0,
                AIM,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .map(|b| b.unwrap().centre)
        };
        let off = Point3::new(3.0, 0.0, 7.0);
        assert_eq!(ask(off, right.centre), Ok(right.centre));
        assert_eq!(ask(off, off), Err(Undecided));
    }

    /// The march of that section, straight and bent, whole and split in two, each way along the
    /// edge, from middle feet on either piece of the graph: the wedge's centres from end to end,
    /// and the two halves meet on one ball.
    #[test]
    fn a_centre_spine_keeps_to_the_wedge_it_rounds() {
        let [x, wrong] = centres();
        for (bent, back) in [(false, false), (false, true), (true, false), (true, true)] {
            let supports = section(bent);
            let (curve, [ta, tb]) = edge(bent, back);
            let tm = 0.5 * (ta + tb);
            for (span, seed) in [[ta, tb], [ta, tm], [tm, tb]]
                .into_iter()
                .flat_map(|span| [(span, x), (span, wrong)])
            {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let mid = curve.point(0.5 * (span[0] + span[1]));
                // the section's x direction there: from the axis, or x itself
                let out = if bent {
                    (mid - Point3::new(-AXIS, 0.0, 0.0)) * (1.0 / AXIS)
                } else {
                    Vec3::X
                };
                let feet =
                    edge_feet(&supports, mid + out * seed + Vec3::Y, &mut budget, &stop).unwrap();
                let got = super::super::open_centre_spine(
                    &curve,
                    span,
                    &supports,
                    feet,
                    [1.0, 1.0],
                    None,
                    [None, None],
                    false,
                    AIM,
                    &mut budget,
                    &stop,
                );
                let at = format!("bent {bent}, back {back}, {span:?}, seed {seed}");
                let spine = got.unwrap_or_else(|no| panic!("{at}: {no:?}")).spine;
                for i in 0..=64 {
                    let c = spine.point(span[0] + (span[1] - span[0]) * f64::from(i) / 64.0);
                    let across = if bent {
                        fmath::hypot(c.x + AXIS, c.z) - AXIS
                    } else {
                        c.x
                    };
                    assert!(
                        (across - x).abs() <= 3.0 * AIM && (c.y - 1.0).abs() <= 3.0 * AIM,
                        "{at}: {c:?}"
                    );
                }
                for t in span {
                    let p = curve.point(t);
                    let d = curve.jet::<1>(t, scx_nurbs::Approach::Above).d[0];
                    let off = (spine.point(t) - p).dot(d) / d.length();
                    assert!(off.abs() <= AIM, "{at}: {off} off the end plane");
                }
            }
        }
    }

    /// Row PF7410 (20176-fillet-stem-foot-over-narrow-corner-rounds under Sample): an edge that
    /// starts on a closed net's own seam, the ball's foot past it. A rod of radius 10 along z, a
    /// net with its seam at (10, 0), against a plane through that point with the normal
    /// (0, 0.6, 0.8), or its mirror image: the ball of 2 stands `2 n` and along x from the
    /// point, on the cylinder of 12. One of the two feet lies over the seam from each end of the
    /// net. Stopped there, the ball stood on the seam's tangent plane, 0.06 off.
    #[test]
    fn a_ball_s_foot_goes_on_over_a_closed_net_s_seam() {
        let h = 0.5_f64.sqrt();
        let ring = [
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (-1.0, 1.0),
            (-1.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, -1.0),
            (1.0, 0.0),
        ];
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for (i, (x, y)) in ring.into_iter().enumerate() {
            points.extend([[10.0 * x, 10.0 * y, -20.0], [10.0 * x, 10.0 * y, 20.0]]);
            weights.extend([if i % 2 == 0 { 1.0 } else { h }; 2]);
        }
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
        let u = KnotVector::new(2, knots).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let rod = NurbsSurface::new(
            u,
            v,
            Net::new(9, 2, points).unwrap(),
            Some(Net::new(9, 2, weights).unwrap()),
        )
        .unwrap();
        let on = |s: Surface| {
            let rail = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
            Support::new(Arc::new(s), Side::Front, Curve2::Line(rail))
        };
        let p = Point3::new(10.0, 0.0, 0.0);
        for side in [1.0, -1.0] {
            let n = Vec3::new(0.0, 0.6 * side, 0.8);
            let wall = Plane::new(Frame::new(p, n, Vec3::X).unwrap());
            let supports = [
                on(Surface::Nurbs(Arc::new(rod.clone()))),
                on(Surface::Plane(wall)),
            ];
            let truth = Point3::new((144.0 - 1.44_f64).sqrt(), 1.2 * side, 1.6);
            let d = Vec3::X.cross(n);
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let wall_foot = edge_feet(&supports, p, &mut budget, &stop).unwrap()[1];
            // the edge's point is at both ends of the net: from each of them
            for end in [0.0, 4.0] {
                let own = [Point2::new(end, 0.5), wall_foot];
                for d in [d, -d] {
                    let got = end_ball(
                        &supports,
                        [None, Some(own)],
                        [2.0, 2.0],
                        (p, d),
                        (p, d),
                        10.0,
                        AIM,
                        &mut budget,
                        &stop,
                    );
                    let c = got.unwrap().unwrap().centre;
                    assert!((c - truth).length() <= AIM, "{side} from {end}: {c:?}");
                    let one = solved(
                        &supports,
                        own,
                        [2.0, 2.0],
                        p,
                        (p, d),
                        10.0,
                        AIM,
                        &mut budget,
                        &stop,
                    );
                    let c = one.unwrap().centre;
                    assert!((c - truth).length() <= AIM, "{side} from {end}: {c:?}");
                }
            }
        }
    }
}
