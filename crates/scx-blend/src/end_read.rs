// Written for solidcorex. Apache-2.0.
//! Whether an edge's two faces are tangent at one of its ends (row PF7170), by the normals the
//! faces have there as the edge runs into the end.
//!
//! Away from a pole that is each surface's normal at the end. At a pole a surface has no normal
//! of its own, and what its partials give there is their rounding: a net whose pole is stored as
//! a row of points a rounding apart gives any direction at all. What it has is a limit along the
//! line the edge comes in on, and that is read: a net's by [`NurbsSurface::pole_normal`], which
//! encloses the first term of `S_u x S_v` along that line that does not vanish, a revolution's by
//! the same first term in closed form. The line is the one the edge's own pcurve ends on.
//!
//! **What counts as a pole.** A round of size `r` between faces that open by the sine `s` is `r s`
//! wide, so the caller's `within`, its tolerance over `r`, is the opening whose section is no wider
//! than the tolerance, in mm. A net whose side is one point to that tolerance, taken as one point,
//! moves by no more than the section may, so its side is read as a pole.
//!
//! **What is proved.** Each normal carries a bound ([`End::held`] where both do and the opening is
//! clear of `within` by them). A pole of higher order, a surface with no normal and no pole line,
//! and a point with no foot leave the end unread: nothing here guesses at it.
//!
//! [`NurbsSurface::pole_normal`]: scx_nurbs_surface::NurbsSurface::pole_normal

use scx_brep::{Brep, EdgeId, FaceId, UseGeom};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::{dot_error, gamma, unit_error, unit_error_of};
use scx_num::domain::ParamDomain;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::TraceError;
use crate::chain::{curve_of, read};

/// An edge's end, as its faces' normals there give it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct End {
    /// Whether the faces are tangent there, to the sine asked.
    pub(crate) tangent: bool,
    /// Whether that is proved: by the bounds of both normals.
    pub(crate) held: bool,
}

/// The end of `e` at its parameter `t`: whether each face's direction into it lies in the other's
/// tangent plane to the sine `within`, and the two run on into each other. `tol` is the length two
/// points may be apart and be one, `within` the same over the round's size (module docs).
///
/// # Errors
///
/// A spent budget or a stop. An end that does not read is not tangent and not held; an edge
/// without two faces is not tangent, and that is held.
pub(crate) fn end(
    body: &Brep,
    e: EdgeId,
    t: f64,
    (tol, within): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<End, TraceError> {
    let unread = End {
        tangent: false,
        held: false,
    };
    let plain = match read(body, e, t, budget, stop) {
        Ok(r) => Some(r),
        Err(x @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(x),
        Err(TraceError::NotTwoFaces { .. }) => {
            return Ok(End {
                held: true,
                ..unread
            });
        }
        Err(_) => None,
    };
    let Some(edge) = body.edge(e) else {
        return Ok(unread);
    };
    let (curve, _) = curve_of(body, e)?;
    let jet = curve.jet::<1>(t, Approach::Above);
    let Some(run) = jet.d[0].normalized().map(UnitVec3::as_vec) else {
        return Ok(unread);
    };
    let mut sides = Vec::with_capacity(2);
    for (k, u) in edge.uses().enumerate() {
        let from = plain.and_then(|r| {
            let of = |k: usize| Some((*r.faces.get(k)?, *r.uv.get(k)?, *r.n.get(k)?));
            of(k)
        });
        let (UseGeom::Pcurve { curve, interval }, face) = (u.geom(), u.face()) else {
            return Ok(unread);
        };
        let mid = 0.5 * (interval.min() + interval.max());
        let (side, way) = if t <= mid {
            (Approach::Above, 1.0)
        } else {
            (Approach::Below, -1.0)
        };
        let into = curve
            .tangent_dir(t, side)
            .map_or([0.0; 2], |d| [way * d.x, way * d.y]);
        let at = (curve.point(t), into);
        budget.charge(1)?;
        let own = from.filter(|&(f, ..)| f == face.id());
        let Some((n, error)) = normal(face.surface(), at, (jet.point, tol), own) else {
            return Ok(unread);
        };
        let run = if u.sense() == Sense::Forward {
            run
        } else {
            -run
        };
        let Some(b) = n.cross(run).normalized() else {
            return Ok(unread);
        };
        // the product with the edge's direction turns the normal's error with it, and is made unit
        sides.push((n, b.as_vec(), error, 2.0 * error + unit_error()));
    }
    let &[(n0, b0, e0, d0), (n1, b1, e1, d1)] = sides.as_slice() else {
        return Ok(unread);
    };
    let (s0, s1) = (b1.dot(n0).abs(), b0.dot(n1).abs());
    let (r0, r1) = (dot_error(d1, e0), dot_error(d0, e1));
    let (on, turn) = (b0.dot(b1), dot_error(d0, d1));
    let tangent = s0 <= within && s1 <= within && on <= 0.0;
    let held = if tangent {
        s0 + r0 <= within && s1 + r1 <= within && on + turn <= 0.0
    } else {
        s0 - r0 > within || s1 - r1 > within || on - turn > 0.0
    };
    Ok(End { tangent, held })
}

/// The unit normal of `s` that an edge ending at the point `p` comes in to, along `S_u x S_v`, and
/// a bound on its error; its pcurve ends at `at` and leaves it along `into`. `own` is what the
/// surface reads at the foot of `p` ([`read`]), which stands where that is no pole. `None` where
/// the normal is not read, or a net's is not bounded.
fn normal(
    s: &Surface,
    (at, into): (Point2, [f64; 2]),
    (p, tol): (Point3, f64),
    own: Option<(FaceId, Point2, Vec3)>,
) -> Option<(Vec3, f64)> {
    let net = match s {
        Surface::Nurbs(n) => Some(&**n),
        Surface::Procedural(q) => q.exact_net(),
        _ => None,
    };
    if let Some(net) = net {
        return net_normal(net, (at, into), tol, own.map(|(_, foot, _)| foot));
    }
    let pole = s
        .pole_lines()
        .into_iter()
        .flatten()
        .find(|q| (q.point - p).length() <= tol);
    match (s, pole) {
        // a horn torus's pole: its formula's normal is one factor times a unit vector that does not
        // vanish with it, so the pcurve's own station has the limit
        (Surface::Torus(k), Some(q)) => {
            Some((k.normal(Point2::new(at.x, q.v)).as_vec(), unit_error()))
        }
        // `S_u = 0` along the pole's line, so past it `S_u x S_v` is the step across times
        // `S_uv x S_v`. A sphere's normal is its own there
        (Surface::Cone(_) | Surface::Procedural(_), Some(q)) => {
            let up = match s.domain().v {
                ParamDomain::AtLeast { .. } => true,
                ParamDomain::Bounded(v) => q.v - v.min() <= v.max() - q.v,
                _ => false,
            };
            let (side, way) = if up {
                (Approach::Above, 1.0)
            } else {
                (Approach::Below, -1.0)
            };
            let j = s.jet::<2>(Point2::new(at.x, q.v), [Approach::Above, side]);
            let (suv, sv) = (j.get(1, 1)?, j.get(0, 1)?);
            let n = suv.cross(sv) * way;
            let error = unit_error_of(gamma(64) * suv.length() * sv.length(), n.length());
            Some((n.normalized()?.as_vec(), 2.0 * error))
        }
        _ => own.map(|(_, _, n)| (n, unit_error())),
    }
}

/// [`normal`] on a net: at the foot `own` along `into`, or where the net's side there is one point
/// to `tol`, at the pcurve's own station on that side, straight into the net.
fn net_normal(
    net: &NurbsSurface<3>,
    (at, into): (Point2, [f64; 2]),
    tol: f64,
    own: Option<Point2>,
) -> Option<(Vec3, f64)> {
    let (lo, hi) = (net.domain().min(), net.domain().max());
    let on = net.on_range(at.to_array(), into);
    let on = net.domain().clamp_point(Point2::new(on[0], on[1]));
    let inward = |x: f64, lo: f64, hi: f64| if x - lo <= hi - x { 1.0 } else { -1.0 };
    let collapse = net.collapse(on.to_array(), tol).ok()?;
    let (at, into) = if collapse.along(ParamAxis::U) {
        (on, [0.0, inward(on.y, lo.y, hi.y)])
    } else if collapse.along(ParamAxis::V) {
        (on, [inward(on.x, lo.x, hi.x), 0.0])
    } else {
        // the foot is the point's own; a pcurve is within a fit of it
        (own.map_or(on, |foot| net.domain().clamp_point(foot)), into)
    };
    // a direction is asked for even where the normal does not turn on it
    let into = if into == [0.0; 2] {
        [inward(at.x, lo.x, hi.x), inward(at.y, lo.y, hi.y)]
    } else {
        into
    };
    let limit = net.pole_normal(at.to_array(), into, tol).ok()?;
    let n = Vec3::from_array(limit.normal);
    limit.error.is_finite().then_some((n, limit.error))
}

#[cfg(test)]
mod tests;
