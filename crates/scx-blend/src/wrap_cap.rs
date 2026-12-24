// Written for solidcorex. Apache-2.0.
//! How far a wrap's shared face turns under the ball (row `PF6826`): the scope of the wrap that
//! takes a seam leaving its section plane ([`crate::insert`]'s `off_section`).
//!
//! A ball of radius `r` rolls round a concave round's arc in contact with the face all three
//! rounds share, the cap. Its centre stands `r N` under its foot there, `N` the cap's unit
//! normal out of the material, so while `N` keeps to one direction `N0` the centres run on one
//! level under the cap and the ball passes the round's seams wherever its rail crosses them.
//! What decides is so how far the offset vector moves, `r sup |N - N0|`, over the part of the
//! cap the ball can touch: it is held against what the arc leaves of the placement tolerance.
//! The same test for every kind of support. That a net lies near a plane is not asked, and
//! would not do: a net within the tolerance of one everywhere may turn fast under the ball.
//!
//! The scope only. That the ball does roll there, on the supports as they are, is read in the
//! pass's own trace before anything is drawn (`off_round`).

use core::f64::consts::PI;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_num::budget::Budget;
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::SurfaceError;

use crate::{InsertError, TraceError};

/// Whether the offset vector of the cap `[cap, _]` at `size` changes by no more than the
/// placement tolerance `tol` has left over the ball's contact region round `arc`, between the
/// cap and the concave round `[_, round]` (module docs). `N0` is the cap's normal at the arc's
/// middle. `false` where it is not proved.
///
/// What is left is `tol` less the arc's own record: how far it already stands from its faces.
///
/// The region: with `phi` the angle between the two faces' normals out of the material, the
/// ball touches the round `r (1 - cos phi)` below the cap and `r sin phi` across from its foot
/// there. Up the round's steepest way from that contact to the cap, `|cot phi|` across per unit
/// up, lies the arc. So a foot is within `r (1 + (1 - cos phi) |cot phi|)` of the arc, at the
/// most of that over the angles proved for the round ([`Surface::normal_angle_over`]), and the
/// cap's pieces proved farther from the arc's box are left out. Where no such angles are proved
/// the whole face is the region.
///
/// # Errors
///
/// [`InsertError`] where the budget runs out or the call is stopped.
pub(crate) fn holds_still(
    at: &Brep,
    [cap, round]: [FaceId; 2],
    arc: EdgeId,
    size: f64,
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(edge) = at.edge(arc) else {
        return Ok(false);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(false);
    };
    let spent = edge.accuracy().map_or(0.0, |r| r.acc.length().mm());
    let left = tol - spent;
    if !(left > 0.0 && size > 0.0) {
        return Ok(false);
    }
    let middle = match crate::chain::read(at, arc, interval.mid(), budget, cx.stop) {
        Ok(r) => r,
        Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(TraceError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(false),
    };
    let Some(i) = middle.faces.iter().position(|f| *f == cap) else {
        return Ok(false);
    };
    let Some(&n0) = middle.n.get(i) else {
        return Ok(false);
    };
    let (Some(s), Some(over)) = (at.face(cap).map(scx_brep::Face::surface), over(at, cap)) else {
        return Ok(false);
    };
    // `|N - N0| = 2 sin(angle / 2)`
    let share = 0.5 * left / size;
    let angle = if share >= 1.0 {
        PI
    } else {
        2.0 * fmath::asin(share) * (1.0 - gamma(16))
    };
    // a cap still over its whole face needs no region, whose reading costs far more than this
    let whole = answered(s.normal_within(over, n0, angle, &mut |_| false, budget, cx.stop))?;
    if whole == Some(true) {
        return Ok(true);
    }
    let reach = match crate::chain::outward(at, cap, n0) {
        Some(out) => reach(at, round, out, size, budget, cx)?,
        None => None,
    };
    let Some(reach) = reach else {
        return Ok(false);
    };
    let e = curve.enclose_over(interval.min(), interval.max());
    let rim = Extent3d::from_corners(
        Point3::new(e.x.lo, e.y.lo, e.z.lo),
        Point3::new(e.x.hi, e.y.hi, e.z.hi),
    );
    // the arc stands within its record of the cap
    let region = rim.map(|rim| (rim, (reach + tol) * (1.0 + gamma(16))));
    let mut outside = |r: Extent2d| {
        region.is_some_and(|(rim, reach)| {
            s.box_over(r)
                .is_some_and(|b| b.min_distance(&rim) * (1.0 - gamma(16)) > reach)
        })
    };
    answered(s.normal_within(over, n0, angle, &mut outside, budget, cx.stop))
        .map(|x| x == Some(true))
}

/// How far from the arc the ball's foot on the cap can be ([`holds_still`]), `out` the cap's
/// normal out of the material; `None` where the round's angles to it are not proved strictly
/// between nothing and half a turn.
fn reach(
    at: &Brep,
    round: FaceId,
    out: Vec3,
    size: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<f64>, InsertError> {
    let (Some(s), Some(over)) = (at.face(round).map(scx_brep::Face::surface), over(at, round))
    else {
        return Ok(None);
    };
    // the round's outward normals against `out`: its natural ones against `out` turned alike
    let Some(d) = crate::chain::outward(at, round, out) else {
        return Ok(None);
    };
    let angles = answered(s.normal_angle_over(over, d, &mut |_| false, budget, cx.stop))?.flatten();
    Ok(angles.and_then(|[lo, hi]| {
        let cot = |x: f64| (fmath::cos(x) / fmath::sin(x)).abs();
        let reach = size * (1.0 + (1.0 - fmath::cos(hi)) * cot(lo).max(cot(hi)));
        (lo > 0.0 && hi < PI && reach.is_finite()).then_some(reach)
    }))
}

/// The uv box of `face`, clipped to its surface's own domain where that is bounded.
fn over(at: &Brep, face: FaceId) -> Option<Extent2d> {
    let f = at.face(face)?;
    crate::flat::clipped(f.surface(), f.uv_box()?)
}

/// `r`'s answer; `None` where the surface refused the question.
fn answered<T>(r: Result<T, SurfaceError>) -> Result<Option<T>, InsertError> {
    match r {
        Ok(x) => Ok(Some(x)),
        Err(SurfaceError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(SurfaceError::Stopped) => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    }
}
