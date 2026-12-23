// Written for solidcorex. Apache-2.0.
//! The proof that a net round's rib at a convex N x N corner on NURBS faces (row `PF6552`,
//! [`super::convex_nxn`]) is one the round's own face meets tangent: the patch at the corner is
//! made tangent to the field `R - c` of the rib `R` and its centre path `c`, and `c` is the
//! ball's own only at the rib's ends.
//!
//! Along the rib's pcurve on the round's net the angle between the net's normal and `R - c`
//! is bounded span by span: both are enclosed in boxes over a piece of the rib's parameter,
//! `N` from the net over the pcurve's box and `F` from the two curves' control hulls, and
//! `|N x F| <= tan(angle) |N . F|` over those boxes holds of every point. `N . F` clear of zero
//! keeps `F` off zero and the net regular; its sign, one along the whole rib, keeps the rib
//! on one side of the round. The rib's own speed is proved clear of zero with it. A piece not
//! decided is halved.
//!
//! The pcurve is inside the net the round is trimmed to, by its control points ([`within`]), so
//! the net's normal is read only where the net is, and a box over a piece is cut at the net's end
//! without losing a point of the pcurve. How far the net stands from the rib there is proved by
//! the pcurve's own bound ([`crate::turn::rib_on_net`]).
//!
//! `R` and `c` are the given curves, and the patch's angle is proved against the same two
//! ([`scx_make::Neighbour::Ball`]) at the same parameter: the two angles add.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::sync::Arc;

use scx_brep::EdgeId;
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::Surface;

use super::convex_nxn::RIB_ANGLE;
use crate::corner::CornerError;

/// The most times a piece of the rib is halved. The boxes turn with the round, so a piece
/// decides at about [`RIB_ANGLE`] of turn: some nine halvings of a quarter turn, and four more
/// where the parameter runs unevenly.
const MAX_DEPTH: u32 = 13;

/// Whether the pcurve `on` over `[0, 1]` is inside `dom`, its ends included: a segment by its two
/// ends, a spline by its control points, whose weights are above zero, so that every point is
/// a mean of them. No other kind is answered for.
fn within(on: &Curve2, dom: Extent2d) -> bool {
    let holds = |p: Point2| {
        (dom.x_min()..=dom.x_max()).contains(&p.x) && (dom.y_min()..=dom.y_max()).contains(&p.y)
    };
    match on {
        Curve2::Line(_) => holds(on.point(0.0)) && holds(on.point(1.0)),
        Curve2::Nurbs(n) => {
            let d = n.domain();
            let positive = n.weights().is_none_or(|w| w.iter().all(|w| *w > 0.0));
            let hull = n.points().iter().all(|&[x, y]| holds(Point2::new(x, y)));
            positive && hull && d.min() <= 0.0 && d.max() >= 1.0
        }
        _ => false,
    }
}

/// Proves the rib `curve` over `[0, 1]` of centre path `centre`, on net round `edge`'s surface
/// `net` by its pcurve `on`, as the module docs say: within [`RIB_ANGLE`].
///
/// Work: one unit of `budget` per piece.
///
/// # Errors
///
/// [`CornerError::RibOffRound`] where a piece is not proved, or the pcurve is not shown to keep to
/// the net; [`CornerError::Exhausted`] and
/// [`CornerError::Stopped`].
// perf: first-order boxes, some hundreds of pieces a rib; only on net rounds at this corner
pub(crate) fn prove(
    edge: EdgeId,
    net: &Surface,
    on: &Curve2,
    curve: &Curve,
    centre: &[Point3; 4],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let off = CornerError::RibOffRound { edge };
    let Surface::Nurbs(n) = net else {
        return Err(CornerError::NotNet { edge });
    };
    let dom = n.domain();
    if !within(on, dom) {
        return Err(off);
    }
    // a box of the pcurve's, rounded outward, cut where the net ends
    let cut = |x: Ivl, lo: f64, hi: f64| Extent1d::new(x.lo.max(lo), x.hi.min(hi));
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]);
    let path = knots
        .and_then(|k| NurbsCurve::new(k, centre.map(Point3::to_array).to_vec(), None))
        .map(|c| Curve::Nurbs(Arc::new(c)))
        .map_err(|_| off)?;
    let length = |v: Vec3<Ivl>| (v.x.square() + v.y.square() + v.z.square()).sqrt();
    let most = scx_num::fmath::tan(RIB_ANGLE);
    let mut side: Option<bool> = None;
    let mut pieces = vec![(0.0_f64, 1.0_f64, 0_u32)];
    while let Some((a, b, depth)) = pieces.pop() {
        budget.charge(1).map_err(CornerError::Exhausted)?;
        stop.check().map_err(|_| CornerError::Stopped)?;
        let proved = || {
            let uv = on.enclose_over(a, b);
            let uv = Extent2d::from_intervals(
                cut(uv.x, dom.x_min(), dom.x_max())?,
                cut(uv.y, dom.y_min(), dom.y_max())?,
            );
            let normal = net.normal_over(uv)?;
            let rib = curve.enclose_jet_over(a, b);
            let [speed] = rib.d;
            let field = rib.point - path.enclose_over(a, b);
            let along = normal.dot(field);
            let way = match along {
                x if x.lo > 0.0 => true,
                x if x.hi < 0.0 => false,
                _ => return None,
            };
            let lean = length(normal.cross(field)).hi;
            (length(speed).lo > 0.0 && lean <= most * along.mig()).then_some(way)
        };
        if let Some(way) = proved() {
            if side.is_some_and(|s| s != way) {
                return Err(off);
            }
            side = Some(way);
            continue;
        }
        let m = 0.5 * (a + b);
        if depth == MAX_DEPTH || !(a < m && m < b) {
            return Err(off);
        }
        pieces.push((m, b, depth + 1));
        pieces.push((a, m, depth + 1));
    }
    Ok(())
}
