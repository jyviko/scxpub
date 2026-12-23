// Written for solidcorex. Apache-2.0.
//! An open flat that cuts an open dome off (row `PF7214`; Brett, D126, 2026-12-23): a cylinder
//! under a half ball cut off square, hollowed with the ball and the flat both open.
//!
//! The flat meets no wall, only the dome, so no wall's offset has it for an end. What the wall
//! beside the dome runs up to is the outside of the body: its inside goes on past the tangent
//! circle to the ball, or to the flat where that comes first, and leaves a ring of the face it
//! meets, as it does under a whole dome, under a flat open alone, and under a cone band with its
//! flat. That is the body less the cavity of the body with the dome run on over the flat, so the
//! flat is taken from the cavity's source with the faces of [`crate::drop`]. Decided up front from
//! the faces; the same route whichever of the two the wall reaches, so the shell changes
//! smoothly with the height of the cut and not at all with how the dome is split
//! (`crate::shell::one_dome` joins it first).
//!
//! The pin stops the wall at the tangent circle for a cut up to 13.1 of the ball's 15 and runs it
//! on for one at 14 (its `a_capsule_open_at_a_split_dome_keeps_the_dome_up_to_the_inner_wall`,
//! solidcraft#34154, asserts the first at 12).

use std::collections::BTreeSet;

use scx_brep::{Brep, FaceId, FaceSide};
use scx_surface::Surface;

use crate::extinct::one_sided;

/// The plane faces of `opened` whose every edge is shared with a face of `opened` on one ball,
/// one loop each, the material on the ball's own side.
pub(crate) fn flats(body: &Brep, opened: &BTreeSet<FaceId>) -> BTreeSet<FaceId> {
    opened
        .iter()
        .copied()
        .filter(|&f| cuts_a_dome(body, f, opened).unwrap_or(false))
        .collect()
}

/// [`flats`] of one face; `None` where it is no plane, or an edge of it is no edge of two faces.
fn cuts_a_dome(body: &Brep, flat: FaceId, opened: &BTreeSet<FaceId>) -> Option<bool> {
    let face = body.face(flat)?;
    if !matches!(face.surface(), Surface::Plane(_)) || face.loops().len() != 1 {
        return None;
    }
    let mut ball: Option<&Surface> = None;
    for u in face.uses() {
        let mut others = u.edge().fins().map(|n| n.face).filter(|&f| f != flat);
        let dome = others.next()?;
        if others.next().is_some() || !opened.contains(&dome) || !one_sided(body, dome) {
            return None;
        }
        let dome = body.face(dome)?;
        let on = dome.surface();
        // the sphere's natural normal points away from its centre: the material behind it
        let holds = dome.shell(FaceSide::Back).region().is_solid();
        if !matches!(on, Surface::Sphere(_)) || !holds || ball.is_some_and(|b| b != on) {
            return None;
        }
        ball = Some(on);
    }
    Some(ball.is_some())
}
