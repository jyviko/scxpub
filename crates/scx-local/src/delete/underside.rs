// Written for solidcorex. Apache-2.0.
//! The underside of a post that hangs over the edge of the face it stands on: a plane face in
//! the plane of that face and facing the other way.
//!
//! With the post's cap and walls deleted and its underside left, two faces of one plane, one
//! looking up and one down, border the gap. No edge can lie between them, so the neighbours do
//! not close it. A deletion takes no face that was not picked, so it is refused and the
//! undersides are named ([`DeleteRefusal::LeavesUnderside`]), as the pin's Delete Face names
//! the faces that are left with nothing to close against (`open_gap_with_faces_to_add`).

use std::collections::BTreeSet;

use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_brep::{Brep, FaceId, FaceSide};
use scx_curve::CurveError;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::math::EFF_ZERO_RAD;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{DeleteRefusal, DeleteUnsupported};
use crate::error::{LocalCause, LocalError, LocalRefusal};

/// A point of plane face `f` and its normal out of the material; `None` for another surface or
/// a face with material on both sides or neither.
fn outward(body: &Brep, f: FaceId) -> Option<(Point3, Vec3)> {
    let face = body.face(f)?;
    let Surface::Plane(p) = face.surface() else {
        return None;
    };
    let n = *p.frame().z();
    let solid = |s| face.shell(s).region().is_solid();
    match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (true, false) => Some((p.frame().origin(), -n)),
        (false, true) => Some((p.frame().origin(), n)),
        _ => None,
    }
}

/// Whether `f` and `g` are plane faces of one plane that face opposite ways: every end of an
/// edge of `f` within `tol` of `g`'s plane.
pub(super) fn back_to_back(body: &Brep, f: FaceId, g: FaceId, tol: f64) -> bool {
    let (Some((_, n)), Some((o, m))) = (outward(body, f), outward(body, g)) else {
        return false;
    };
    n.dot(m) < 0.0
        && body.face(f).is_some_and(|f| {
            f.uses()
                .all(|u| (u.start().point() - o).dot(m).abs() <= tol)
        })
}

/// How the edges plane face `f` shares with the deleted faces `gone` turn: whether one is proved
/// concave, and whether all are proved convex.
fn turns(
    body: &Brep,
    f: FaceId,
    gone: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(bool, bool), LocalError> {
    let (mut concave, mut convex) = (false, true);
    for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
        if !u.edge().fins().any(|x| gone.contains(&x.face)) {
            continue;
        }
        match convex_along(body, u.edge().id(), EFF_ZERO_RAD, budget, stop) {
            Ok(ConvexAlong::Convex) => {}
            Ok(turn) => {
                convex = false;
                concave |= turn == ConvexAlong::Concave;
            }
            Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
            Err(BodyqError::Exhausted { limit }) => {
                return Err(CurveError::Exhausted(Exhausted { limit }).into());
            }
            Err(_) => convex = false,
        }
    }
    Ok((concave, convex))
}

/// The faces left by deleting `gone` that are undersides of it, ascending: back to back with
/// another neighbour of the gap ([`back_to_back`]) that the deleted faces stand on (an edge to
/// them concave), and itself ending at them in convex edges alone.
fn undersides(
    body: &Brep,
    gone: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceId>, LocalError> {
    let tol = body.resolution().zone().mm();
    let around: BTreeSet<FaceId> = gone
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(scx_brep::Face::uses)
        .flat_map(|u| u.edge().fins().map(|x| x.face).collect::<Vec<_>>())
        .filter(|f| !gone.contains(f))
        .collect();
    let mut found = Vec::new();
    for &f in &around {
        for &g in around.iter().filter(|&&g| g != f) {
            if back_to_back(body, f, g, tol)
                && turns(body, f, gone, budget, stop)?.1
                && turns(body, g, gone, budget, stop)?.0
            {
                found.push(f);
                break;
            }
        }
    }
    Ok(found)
}

/// `refused`, the refusal of deleting `faces`, or the one that names their undersides where the
/// gap was refused for its neighbours and some are left.
pub(super) fn named(
    body: &Brep,
    faces: &[FaceId],
    refused: LocalError,
    budget: &mut Budget,
    stop: &Stop,
) -> LocalError {
    let neighbours = matches!(
        &refused,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose { .. }))
            | LocalError::Unsupported(LocalCause::Delete(
                DeleteUnsupported::NeighbourCount { .. } | DeleteUnsupported::Junction { .. }
            ))
    );
    if !neighbours {
        return refused;
    }
    match undersides(body, &faces.iter().copied().collect(), budget, stop) {
        Ok(faces) if faces.is_empty() => refused,
        Ok(faces) => DeleteRefusal::LeavesUnderside { faces }.into(),
        Err(e) => e,
    }
}
