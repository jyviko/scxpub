// Written for solidcorex. Apache-2.0.

//! Row `PF7410` (the pin's #34223): the section two links share where only a support's own
//! seam parts them, when the plane square to the edge there is no place to cut.
//!
//! A seam's vertex is no feature of the solid: the two links lie on the same two supports
//! and one ball rolls on past it. Any plane square enough to the ball's path parts the one
//! round in two there. Links are cut in the plane square to the edge, but the edge and the
//! path of the ball's centre part company as the ball grows. On a sphere of 25 less a
//! cylinder of 15 across it (the pin's #17224), its seam vertex at `(15, 17.26, 10.1)`:
//!
//! - past 6.275 the ball in that plane lies beyond the next link's end, so the link between
//!   them runs backwards;
//! - past 6.712 the plane holds no ball at all.
//!
//! Both are read here from the balls themselves before any link is traced ([`cut_seams`]): a
//! link whose end balls do not follow each other as its edge's ends do, by one step of the
//! march at least (from 6.19 there; at 6.26 to 6.275 the long link folded at its end, the short
//! one's balls 0.1 apart and less), or a seam joint whose plane has no ball. Such a joint is cut in the plane through its vertex square to the
//! centres' path instead ([`square_to_the_path`]), which both links take, so they end on one
//! ball. Every such plane holds a ball, and the balls follow the vertices along the path.
//!
//! The pin asks in closed form whether a cylinder's seam lies inside the round's band
//! (`seam_inside_band`, solidcore-blend `blend/seam_pieces.rs`) and then turns the seam
//! away. Here the seam stays on the solid (its part under the round goes with the face), and
//! the test reads any support, a net as a cylinder.

use scx_brep::{Brep, EdgeId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Section, Support};

use super::end_ball::{FINEST, GROWN};
use super::radial::{EndPlane, supports_of};
use crate::TraceError;
use crate::chain::{Chain, Measured, curve_of, seam_continuation};
use crate::closed;
use crate::size::Size;

/// The most steps along the path one size takes to come square to the vertex.
const STEPS: usize = 32;

/// A link end at a seam's vertex.
struct Joint {
    vertex: VertexId,
    /// The link and its end there, and the link across.
    at: [(usize, usize); 2],
}

/// A link as this reads it.
struct Read {
    supports: [Support; 2],
    offsets: [f64; 2],
    /// Its edge's ends: the point and the edge's direction.
    ends: [(Point3, Vec3); 2],
    /// The ball in the edge's plane at each end, where one is found.
    balls: [Option<Point3>; 2],
    /// One step of the centre march along its edge ([`super::CENTRE_STEPS`]).
    step: f64,
    scale: f64,
}

/// Fills `out` (per link, the section each end takes in place of the edge's plane) at the
/// seam joints of `chain` whose edge planes do not cut the round in order (module docs).
///
/// perf: two centre solves for each link that ends at a seam's vertex, whatever its size;
/// the path's plane is solved only at a joint that takes it.
///
/// Answers the links it cut. Each such ball is grown to its size step by step ([`super::Run::grown`]),
/// so the runs on them owe that.
///
/// # Errors
///
/// The budget's and the stop's, and those of reading the links' topology.
#[allow(clippy::too_many_arguments)]
pub(super) fn cut_seams(
    body: &Brep,
    chain: &Chain,
    measured: &[Measured],
    size_of: &dyn Fn(EdgeId) -> Size,
    section: Section,
    rims: &closed::Rims<'_>,
    aim: f64,
    out: &mut [[Option<EndPlane>; 2]],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<usize>, TraceError> {
    let mut done = Vec::new();
    if section != Section::Circle {
        return Ok(done);
    }
    let joints = seam_joints(body, chain, size_of)?;
    if joints.is_empty() {
        return Ok(done);
    }
    let mut reads = Vec::with_capacity(chain.links().len());
    for (k, link) in chain.links().iter().enumerate() {
        let touched = joints.iter().any(|j| j.at.iter().any(|&(l, _)| l == k));
        let (true, Some(m)) = (touched, measured.get(k)) else {
            reads.push(None);
            continue;
        };
        let e = link.sole();
        reads.push(read(
            body,
            e,
            m,
            &size_of(e),
            section,
            rims,
            aim,
            budget,
            stop,
        )?);
    }
    // a link whose end balls do not follow each other as its edge's ends do by more than `step`,
    // one step of the march on either side of the joint: a march running up to the joint is
    // otherwise past the link beyond it
    let crowded = |r: &Read, step: f64| match (r.balls, r.ends) {
        ([Some(a), Some(b)], [(p, _), (q, _)]) => {
            let along = q - p;
            !((b - a).dot(along) > step * along.length())
        }
        _ => false,
    };
    // a cut moves its joint's ball, which can put a neighbour's out of order: the order is read
    // again with the balls the cuts pass, each joint cut once at most
    let mut left = joints;
    loop {
        let mut cuts = Vec::new();
        let mut kept = Vec::with_capacity(left.len());
        for j in left {
            let [(k, end), (kx, xend)] = j.at;
            let read_of = |k: usize| reads.get(k).and_then(Option::as_ref);
            let (Some(r), Some(rx)) = (read_of(k), read_of(kx)) else {
                continue;
            };
            let held = |r: &Read, end: usize| r.balls.get(end).is_some_and(Option::is_some);
            let step = r.step.max(rx.step);
            if held(r, end) && held(rx, xend) && !crowded(r, step) && !crowded(rx, step) {
                kept.push(j);
                continue;
            }
            // an end another rule has cut already keeps its plane
            let taken = |k: usize, end: usize| {
                out.get(k)
                    .and_then(|s| s.get(end))
                    .is_none_or(Option::is_some)
            };
            if taken(k, end) || taken(kx, xend) {
                continue;
            }
            let (Some(&(p, d)), Some(&(_, dx))) = (r.ends.get(end), rx.ends.get(xend)) else {
                continue;
            };
            let Some((c, t)) = square_to_the_path(r, p, d, aim, budget, stop)? else {
                continue;
            };
            // one plane, faced along each link's own edge: `t` runs as `d` does
            cuts.push((k, end, c, t));
            cuts.push((kx, xend, c, if d.dot(dx) < 0.0 { -t } else { t }));
        }
        if cuts.is_empty() {
            return Ok(done);
        }
        for (k, end, c, n) in cuts {
            if let Some(slot) = out.get_mut(k).and_then(|s| s.get_mut(end)) {
                *slot = Some((c, n));
                done.push(k);
            }
            let ball = reads.get_mut(k).and_then(Option::as_mut);
            if let Some(ball) = ball.and_then(|r| r.balls.get_mut(end)) {
                *ball = Some(c);
            }
        }
        left = kept;
    }
}

/// The joints of `chain` where only a seam parts two links of one size
/// ([`seam_continuation`]: a seam ends there, or did and no longer bounds the face), each once.
fn seam_joints(
    body: &Brep,
    chain: &Chain,
    size_of: &dyn Fn(EdgeId) -> Size,
) -> Result<Vec<Joint>, TraceError> {
    let links = chain.links();
    let mut joints: Vec<Joint> = Vec::new();
    for (k, link) in links.iter().enumerate() {
        let e = link.sole();
        let (joins, beside) = super::link_context(body, chain, k, link)?;
        for (end, (v, x)) in joins.into_iter().zip(beside).enumerate() {
            let (Some(v), Some(x)) = (v, x) else {
                continue;
            };
            if x == e || joints.iter().any(|j| j.vertex == v) {
                continue;
            }
            if seam_continuation(body, e, v)? != Some(x) || size_of(e) != size_of(x) {
                continue;
            }
            let Some(kx) = links.iter().position(|l| l.covers(x)) else {
                continue;
            };
            let Some(edge) = body.edge(x) else {
                continue;
            };
            let xend = usize::from(edge.start().id() != v);
            joints.push(Joint {
                vertex: v,
                at: [(k, end), (kx, xend)],
            });
        }
    }
    Ok(joints)
}

/// Link edge `e`'s supports and the balls its edge's planes hold at its two ends; `None`
/// where its size is a law or its supports are not its faces' own ([`supports_of`]).
#[allow(clippy::too_many_arguments)]
fn read(
    body: &Brep,
    e: EdgeId,
    m: &Measured,
    size: &Size,
    section: Section,
    rims: &closed::Rims<'_>,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Read>, TraceError> {
    let Some((_, supports, offsets)) = supports_of(body, e, m, size, section, Some(rims)) else {
        return Ok(None);
    };
    let (curve, [ta, tb]) = curve_of(body, e)?;
    let ends = [(ta, Approach::Above), (tb, Approach::Below)].map(|(t, side)| {
        let jet = curve.jet::<1>(t, side);
        let [d] = jet.d;
        (jet.point, d)
    });
    let scale = size.scale().mm().max(1.0);
    let length = (0..=8).fold(0.0, |l, i| {
        let t = ta + (tb - ta) * f64::from(i) / 8.0;
        l + curve.jet::<1>(t, Approach::Above).d[0].length() * (tb - ta) / 8.0
    });
    let mut balls = [None; 2];
    for ((p, d), slot) in ends.into_iter().zip(&mut balls) {
        let Some(mut uv) = feet(&supports, p, budget, stop)? else {
            continue;
        };
        *slot = super::centre_on(
            &supports, &mut uv, offsets, p, p, d, scale, aim, budget, stop,
        )
        .map(|(c, _)| c);
        spent(budget, stop)?;
    }
    Ok(Some(Read {
        supports,
        offsets,
        ends,
        balls,
        step: length / super::CENTRE_STEPS,
        scale,
    }))
}

/// A spent budget or a stop that a solve answered as "none found".
fn spent(budget: &mut Budget, stop: &Stop) -> Result<(), TraceError> {
    if stop.is_set() {
        return Err(TraceError::Stopped);
    }
    Ok(budget.charge(1)?)
}

/// The feet of `p` on both supports.
fn feet(
    supports: &[Support; 2],
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Point2; 2]>, TraceError> {
    let mut uv = [Point2::ORIGIN; 2];
    for (s, slot) in supports.iter().zip(&mut uv) {
        if let Ok(f) = s.surface().invert(p, None, None, budget, stop) {
            *slot = f.foot().at;
        } else {
            spent(budget, stop)?;
            return Ok(None);
        }
    }
    Ok(Some(uv))
}

/// The nearest feet of the centre `c` on both supports, where the ball there touches both: each
/// foot its offset away to `aim`. `None` where it does not (a centre solved from feet searched
/// for near a seed can stand off a farther sheet of a surface).
fn touching_feet(
    supports: &[Support; 2],
    offsets: [f64; 2],
    c: Point3,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Point2; 2]>, TraceError> {
    let Some(near) = feet(supports, c, budget, stop)? else {
        return Ok(None);
    };
    let touches = supports
        .iter()
        .zip(near)
        .zip(offsets)
        .all(|((s, at), o)| ((s.surface().point(at) - c).length() - o.abs()).abs() <= aim);
    Ok(touches.then_some(near))
}

/// The ball whose centre `c` has `p` in the plane through it square to the centres' path: `c`
/// and the path's unit tangent there, facing as `d` does at `p`. It is followed from the
/// vertex, where it has no size, up to the asked size ([`squared`] at each); a step to a size
/// whose ball is not found from the last one is halved, down to [`FINEST`] of the size, and
/// grows again after (step control of the one continuation: near the largest ball that fits,
/// the centres' path shrinks to a point ever faster). `None` where it cannot be followed.
fn square_to_the_path(
    r: &Read,
    p: Point3,
    d: Vec3,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, Vec3)>, TraceError> {
    let Some(uv) = feet(&r.supports, p, budget, stop)? else {
        return Ok(None);
    };
    let Some(d) = d.normalized() else {
        return Ok(None);
    };
    let mut at = Ball {
        centre: p,
        along: d.as_vec(),
        sense: None,
        uv,
    };
    let (mut share, mut step) = (0.0, GROWN);
    while share < 1.0 {
        let next = f64::min(share + step, 1.0);
        match squared(r, p, &at, next, aim, budget, stop)? {
            Some(ball) => {
                at = ball;
                share = next;
                step = f64::min(2.0 * step, GROWN);
            }
            None if step > FINEST => step *= 0.5,
            None => return Ok(None),
        }
    }
    Ok(Some((at.centre, at.along)))
}

/// A ball on its size's path: its centre, the path's unit tangent there and its feet.
struct Ball {
    centre: Point3,
    along: Vec3,
    /// The path's direction against `m0 x m1` ([`super::centre_on`]'s tangent), once a ball is
    /// found.
    sense: Option<f64>,
    uv: [Point2; 2],
}

/// The ball of `share` of the size with `p` in the plane square to its path, from the ball
/// `from` of a smaller share: first in the plane through `p` square to `from`'s path, then a
/// step along its own path at a time until `(c - p) . t` is within `aim`, by the secant rule.
/// `None` where a ball is not found or its path has turned past square from `from`'s.
fn squared(
    r: &Read,
    p: Point3,
    from: &Ball,
    share: f64,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Ball>, TraceError> {
    let offsets = r.offsets.map(|o| o * share);
    let (mut c, mut t, mut uv) = (from.centre, from.along, from.uv);
    let mut sense = from.sense;
    // a point of the plane the next ball stands in, and the last step with how far off square
    // the ball before it was
    let mut on = p;
    let mut before: Option<(f64, f64)> = None;
    for _ in 0..STEPS {
        let found = super::centre_on(
            &r.supports,
            &mut uv,
            offsets,
            if before.is_none() { c } else { on },
            on,
            t,
            r.scale,
            aim,
            budget,
            stop,
        );
        spent(budget, stop)?;
        let Some((x, tan)) = found else {
            return Ok(None);
        };
        // the path's tangent is the supports' normals crossed, of one sense all round a loop:
        // the edge gives it at the first ball
        let s = *sense.get_or_insert_with(|| if tan.dot(t) < 0.0 { -1.0 } else { 1.0 });
        t = tan * s;
        c = x;
        let off = (c - p).dot(t);
        if off.abs() <= aim {
            // the ball read again from its nearest feet: a foot searched for near the last one
            // can stop on a closed net's own edge, where the ball it gives touches nothing
            let Some(near) = touching_feet(&r.supports, offsets, c, aim, budget, stop)? else {
                return Ok(None);
            };
            let ball = Ball {
                centre: c,
                along: t,
                sense,
                uv: near,
            };
            // a ball that turned further round is the path's other side, not the next ball
            return Ok((t.dot(from.along) >= super::CENTRE_TURN).then_some(ball));
        }
        let step = match before {
            Some((s, o)) if (off - o).abs() > 0.0 => -off * s / (off - o),
            _ => -off,
        };
        before = Some((step, off));
        on = c + t * step;
    }
    Ok(None)
}
