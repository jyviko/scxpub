// Written for solidcorex. Apache-2.0.
//! [`tangent_all_along`]: whether the two faces across an edge meet within an angle at
//! every point of it (research 74 §25).

use scx_brep::{Brep, EdgeId, FaceId};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_surface::Surface;

use crate::along::{Edge, Faces, Proof, angle_claim};
use crate::error::BodyqError;

/// Whether an edge's faces meet within an angle all along it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Tangency {
    /// Proved at every point: the normals' angle is below the asked angle everywhere, and
    /// below `bound` (an upper bound over the edge, from the enclosures that proved it).
    Tangent {
        /// An upper bound on the angle between the normals over the edge, radians.
        bound: f64,
    },
    /// Refuted: at the parameter `at` the angle is certainly above the asked angle.
    NotTangent {
        /// The edge curve's parameter of the witness.
        at: f64,
        /// The angle's bracket there, radians.
        angle: Ivl,
    },
    /// Neither: at `at` the angle's bracket straddles the asked angle (or the faces have no
    /// normal there to compare), and nothing elsewhere refuted it.
    Undecided {
        /// The edge curve's parameter where it could not be told.
        at: f64,
        /// The angle's bracket there (whole where there is no normal).
        angle: Ivl,
    },
}

/// Whether the oriented normals of the two faces across `edge` make an angle below
/// `max_angle` (radians, in `[0, pi)`) at every point of its curve.
///
/// A proof, not a sample: `Tangent` comes from Taylor-model enclosures of the normals over
/// pieces of the curve that cover it; `NotTangent` from a certified bracket at one
/// parameter. Where neither can be had (the angle is `max_angle` itself, to rounding) the
/// answer is `Undecided` at the worst such place. The pieces are split as the proof needs,
/// each enclosure and each bracket charging one unit to `budget`: one budget for the edge,
/// with no cap on depth of its own.
///
/// The normals are each face's surface normal at the foot of the curve's point along that
/// surface's normal field (a closed form on analytic surfaces; no pcurve is read), signed
/// to the faces' orientation across the edge, so a smooth edge's angle is 0 and a box edge's
/// is pi / 2. A seam, or any edge with one analytic surface on both sides oriented alike,
/// is `Tangent` with bound 0. A NURBS face, or a blend (its surface is its placed net), has
/// no such field: its normal is read at its use's pcurve point on its NURBS form, the pin's
/// route (the crate's `net_use` module), and a NURBS seam is decided like any other edge.
///
/// A circle about whose axis both faces' closed-form fields turn exactly (a round about a
/// cylinder's or a plane's axis, its frames exactly orthonormal) has the same angle at
/// every point, by symmetry: it is decided at one point, and a bracket there that
/// straddles the angle is the `Undecided` answer.
///
/// # Errors
///
/// Refused for an edge the body does not have, a collapsed edge, an edge with fewer than
/// two faces ([`OneSided`](crate::BodyqRefusal::OneSided)), or an angle not finite,
/// negative or not below pi ([`Tolerance`](crate::BodyqRefusal::Tolerance)). Unsupported
/// for more than two faces, or a face with neither a closed-form field nor a NURBS form
/// read through a pcurve (a swept or offset face, a use with no pcurve). Exhausted or cancelled by `budget` and `stop`.
pub fn tangent_all_along(
    body: &Brep,
    edge: EdgeId,
    max_angle: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Tangency, BodyqError> {
    let claim = angle_claim(max_angle)?;
    let e = Edge::of(body, edge)?;
    let proof = match &e.faces {
        Faces::Same => return Ok(Tangency::Tangent { bound: 0.0 }),
        Faces::Two(f) => match claim.turned(&e, f, budget, stop)? {
            Some(proof) => proof,
            None => claim.along(&e, f, budget, stop)?,
        },
        Faces::Uses { sides, net } => claim.along_uses(&e, sides, *net, budget, stop)?,
    };
    Ok(answer(&proof))
}

/// A curve's image on a face's surface, at the curve's own parameter, and the sense in which
/// the face's loop runs along it: the face lies left of the loop.
pub type Image<'a> = (&'a Curve2, Sense);

/// Whether two faces not yet joined in one body meet within `max_angle` (radians, in
/// `[0, pi)`) all along `curve` over `interval`, a curve lying on both their surfaces:
/// [`tangent_all_along`] for an edge they will share once sewn (the pin's
/// `tangent_all_along` on a merged patch's edge, read before the merge).
///
/// Each of `faces` is its surface, the face it names (for errors only) and whether its
/// oriented normal is the surface's normal reversed; the angle is between the two oriented
/// normals, so two faces of one sheet across a smooth edge make 0. The proof is
/// [`tangent_all_along`]'s, over the closed-form normal fields: one analytic surface
/// oriented alike on both sides is `Tangent` with bound 0. A face with no such field (a
/// NURBS surface, or a blend's placed net) is read through `pcurves`' entry for it, the
/// curve's image on its surface at the curve's own parameter, as [`tangent_all_along`]
/// reads such a face through its edge use's pcurve (the pin's route); the other entry is
/// not read where its surface has a field. With it goes the sense in which the face's loop
/// runs along the curve, the loop as it is on the surface itself, whichever way the face is
/// oriented: the face lies left of its loops, and where the curve runs along a knot line past
/// which the net turns a corner, only that side's normal is the face's. The two senses do not
/// say how the normals compare; `faces`' third entries do.
///
/// # Errors
///
/// Refused for an angle not finite, negative or not below pi
/// ([`Tolerance`](crate::BodyqRefusal::Tolerance)). Unsupported for a surface with neither a
/// closed-form normal field nor a NURBS form and a pcurve (a procedural surface with no
/// exact net, or a NURBS one given no pcurve; [`Nurbs`](crate::BodyqUnsupported::Nurbs)
/// naming its face). Exhausted or cancelled by
/// `budget` and `stop`.
pub fn tangent_between(
    curve: &Curve,
    interval: Extent1d,
    faces: [(&Surface, FaceId, bool); 2],
    pcurves: [Option<Image<'_>>; 2],
    max_angle: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Tangency, BodyqError> {
    let claim = angle_claim(max_angle)?;
    let [(sa, fa, ra), (sb, fb, rb)] = faces;
    let [pa, pb] = pcurves;
    let turn = if ra == rb { 1.0 } else { -1.0 };
    let pair = Faces::between_read([(sa, fa, pa), (sb, fb, pb)], interval, turn)?;
    let e = Edge::across(curve, interval.min(), interval.max(), pair);
    let proof = match &e.faces {
        Faces::Same => return Ok(Tangency::Tangent { bound: 0.0 }),
        Faces::Two(f) => match claim.turned(&e, f, budget, stop)? {
            Some(proof) => proof,
            None => claim.along(&e, f, budget, stop)?,
        },
        Faces::Uses { sides, net } => claim.along_uses(&e, sides, *net, budget, stop)?,
    };
    Ok(answer(&proof))
}

/// A proof read as a [`Tangency`].
fn answer(proof: &Proof) -> Tangency {
    match *proof {
        Proof::Holds(r) => Tangency::Tangent { bound: r.hi },
        Proof::Fails(at, angle) => Tangency::NotTangent { at, angle },
        Proof::Open(at, angle) => Tangency::Undecided { at, angle },
    }
}
