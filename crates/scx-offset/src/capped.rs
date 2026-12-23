// Written for solidcorex. Apache-2.0.
//! An open flat that cuts an open dome off (row `PF7214`; Brett, D126, 2026-12-23): a cylinder
//! under a half ball cut off square, hollowed with the ball and the flat both open.
//!
//! The flat meets no wall, only the dome, so no wall's offset has it for an end. What the wall
//! beside the dome runs up to is the outside of the body: its inside goes on past the tangent
//! circle to the ball, or to the flat where that comes first, and leaves a ring of the face it
//! meets, as it does under a whole dome, under a flat open alone, and under a cone band with its
//! flat. That is the body less the cavity of the body with the dome run on over the flat, so the
//! cavity's source is made from the body with the dome written whole ([`scx_local::cap_run_on`]:
//! the cap its other rim bounds, so neither the flat's rim nor the ball's old seam and poles are
//! left in the way of the wall's new rim), before the faces of [`crate::drop`] go. Decided up front
//! from the faces, for a dome that one circle bounds beside its flats and whose ball has its poles
//! on that circle's axis; any other is offset as it is, and is not built today (`PF7214`). The
//! route is the same whichever of the two the wall reaches, so the shell changes smoothly with the
//! height of the cut and not at all with how the dome is split (`crate::shell::one_dome` joins it
//! first).
//!
//! The pin stops the wall at the tangent circle for a cut up to 13.1 of the ball's 15 and runs it
//! on for one at 13.5 (its `a_split_dome_cut_off_below_the_crossing_is_bridged_as_a_whole_one`,
//! solidcraft#34154, asserts the first at 12).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, FaceId, FaceSide};
use scx_surface::Surface;

use crate::extinct::one_sided;

/// A body with its open domes run on over the open flats that cut them off.
#[derive(Clone, Debug)]
pub(crate) struct RunOn {
    pub(crate) body: Brep,
    /// From the body with the flats.
    pub(crate) changes: Changes,
    pub(crate) flats: BTreeSet<FaceId>,
    /// The domes: what the cavity keeps of one need not lie on what the body has of it, which
    /// ends at the flat.
    pub(crate) domes: BTreeSet<FaceId>,
}

/// `body` with each dome of `opened` run on over the plane faces of `opened` that cut it off, where
/// what is then left of the dome's rims is one circle; `None` where there is none.
pub(crate) fn run_on(body: &Brep, opened: &BTreeSet<FaceId>, cx: &Cx<'_>) -> Option<RunOn> {
    let mut domes: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    for &f in opened {
        if let Some(dome) = dome_of(body, f, opened) {
            domes.entry(dome).or_default().insert(f);
        }
    }
    let mut out: Option<RunOn> = None;
    for (dome, flats) in domes {
        let now = out.as_ref().map_or(body, |o| &o.body);
        let Some((made, changes)) = scx_local::cap_run_on(now, dome, &flats, cx) else {
            continue;
        };
        out = Some(match out {
            None => RunOn {
                body: made,
                changes,
                flats,
                domes: BTreeSet::from([dome]),
            },
            Some(mut before) => {
                before.flats.extend(flats);
                before.domes.insert(dome);
                RunOn {
                    changes: before.changes.then(changes, &made, |o| o),
                    body: made,
                    flats: before.flats,
                    domes: before.domes,
                }
            }
        });
    }
    out
}

/// The dome that the plane face `flat` cuts off: the one face of `opened` beside every edge of
/// it, a sphere's with the material on the ball's own side.
fn dome_of(body: &Brep, flat: FaceId, opened: &BTreeSet<FaceId>) -> Option<FaceId> {
    let face = body.face(flat)?;
    if !matches!(face.surface(), Surface::Plane(_)) || face.loops().len() != 1 {
        return None;
    }
    let mut found: Option<FaceId> = None;
    for u in face.uses() {
        let mut others = u.edge().fins().map(|n| n.face).filter(|&f| f != flat);
        let dome = others.next()?;
        if others.next().is_some() || found.is_some_and(|d| d != dome) {
            return None;
        }
        found = Some(dome);
    }
    let dome = found.filter(|d| opened.contains(d) && one_sided(body, *d))?;
    let ball = body.face(dome)?;
    // the sphere's natural normal points away from its centre: the material behind it
    let holds = ball.shell(FaceSide::Back).region().is_solid();
    (matches!(ball.surface(), Surface::Sphere(_)) && holds).then_some(dome)
}
