// Written for solidcorex. Apache-2.0.
//! What a profile on a partial wall is drawn round (PF7632): windows, parts of the body that stand on the
//! wall, and other faces of the wall itself.
//!
//! The wall's face has a loop for each of them, and the loop alone does not tell them apart. Its edges do:
//! where the face across an edge falls away from the wall, the wall ends at an opening; where it rises from
//! it, the body goes on up. A face on the same cylinder with its material on the same side is more of the
//! wall (a printed outline, the land inside a groove).

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, ConvexAlong, angle_about, convex_along};
use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, Face, FaceId, VertexId};
use scx_num::math::EFF_ZERO_RAD;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::Point3;
use scx_planar::{Place, Region};

use super::{EmbossCause, Laid, Wall, cylinder_of};
use crate::emboss::rims;

/// What lies inside a profile.
#[derive(Debug, Clone, Default)]
pub(super) struct Within {
    /// The faces of the wall that have a part under the profile but the one it is drawn on.
    pub(super) land: BTreeSet<FaceId>,
    /// The faces at the windows' sides, each with a point of the window's rim on it.
    pub(super) windows: BTreeMap<FaceId, Point3>,
    /// The windows' rims.
    pub(super) rims: BTreeSet<EdgeId>,
    /// The faces that rise from the wall, at the feet of what stands on it, each with a point of the foot.
    pub(super) standing: BTreeMap<FaceId, Point3>,
}

/// Which way the body goes on across an edge of the wall.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Side {
    /// Away from the wall, into the material: the wall ends at an opening.
    Falls,
    /// Up from the wall: something stands there.
    Rises,
}

/// What `region`, `profile` from 1, holds of the body: it lies on `w`, laid there by `laid`, round the loops
/// `round` of its face. `raised` by its depth, or sunk.
///
/// # Errors
///
/// [`EmbossCause::Meets`] where a raised profile is drawn round something that stands on the wall, and where
/// a sunk one is drawn round a window and something standing that share a rim, or a window with more of the wall
/// inside it. [`EmbossCause::Unsettled`] where an edge is not told to rise or to fall, or a face of the wall to be
/// inside the profile or outside it; [`EmbossCause::Fit`] for a query that failed.
pub(super) fn read(
    body: &Brep,
    w: &Wall,
    round: &[usize],
    (profile, region, laid): (usize, &Region, &Laid),
    raised: bool,
    tol: f64,
    cx: &Cx<'_>,
) -> Result<Within, EmbossCause> {
    let mut out = Within::default();
    if round.is_empty() {
        return Ok(out);
    }
    let unsettled = |at| EmbossCause::Unsettled { profile, at };
    let meets = || EmbossCause::Meets { raised };
    for f in body.faces().filter(|f| f.id() != w.face) {
        if !same_wall(body, f.id(), w, tol) {
            continue;
        }
        // The profile's boundary is on the first face, clear of its edges: another is inside it or outside
        // it as a whole.
        let Some(p) = f.uses().next().map(|u| u.start().point()) else {
            continue;
        };
        if holds(region, laid, w, p).ok_or_else(|| unsettled(Some(p)))? {
            out.land.insert(f.id());
        }
    }
    let of_wall = |f: FaceId| f == w.face || out.land.contains(&f);
    let first = body.face(w.face).into_iter().flat_map(Face::loops);
    let edges: BTreeMap<EdgeId, Edge<'_>> = first
        .enumerate()
        .filter(|(i, _)| round.contains(i))
        .flat_map(|(_, l)| l.uses())
        .chain(
            out.land
                .iter()
                .filter_map(|&f| body.face(f))
                .flat_map(Face::uses),
        )
        .map(|u| (u.edge().id(), u.edge()))
        .collect();

    let mut budget = cx.budget();
    // The rims of what is inside, in runs joined at their ends.
    let mut runs: Vec<(Side, BTreeSet<VertexId>)> = Vec::new();
    for (&id, &e) in &edges {
        let Some(by) = e.fins().map(|f| f.face).find(|&f| !of_wall(f)) else {
            continue;
        };
        let at = rims::middle(e).ok_or_else(|| unsettled(None))?;
        let side = match convex_along(body, id, EFF_ZERO_RAD, &mut budget, cx.stop) {
            Ok(ConvexAlong::Convex) => Side::Falls,
            Ok(ConvexAlong::Concave) => Side::Rises,
            Ok(_) => return Err(unsettled(Some(at))),
            Err(why @ (BodyqError::Exhausted { .. } | BodyqError::Cancelled)) => {
                let at = Some(at);
                return Err(EmbossCause::Interrupted { profile, at, why });
            }
            Err(e) => return Err(EmbossCause::Fit(e)),
        };
        if side == Side::Falls {
            out.windows.entry(by).or_insert(at);
            out.rims.insert(id);
        } else {
            out.standing.entry(by).or_insert(at);
        }
        let mut run = (side, BTreeSet::from([e.start().id(), e.end().id()]));
        let (joins, apart): (Vec<_>, Vec<_>) = runs
            .into_iter()
            .partition(|(_, at)| !at.is_disjoint(&run.1));
        // A window beside something that stands on its rim: what is under the one is not told from what is
        // under the other.
        if joins.iter().any(|(s, _)| *s != side) {
            return Err(meets());
        }
        run.1.extend(joins.into_iter().flat_map(|(_, at)| at));
        runs = apart;
        runs.push(run);
    }
    if raised {
        return if out.standing.is_empty() {
            Ok(out)
        } else {
            Err(meets())
        };
    }
    // Sunk round something standing, the cut is made over the wall with its windows closed, each a loop of its
    // own in the wall's own face.
    if !out.standing.is_empty() {
        let own = body.face(w.face).into_iter().flat_map(Face::loops);
        let closed: BTreeSet<EdgeId> = own
            .filter(|l| l.uses().all(|u| out.rims.contains(&u.edge().id())))
            .flat_map(|l| l.uses().map(|u| u.edge().id()))
            .collect();
        if closed != out.rims {
            return Err(meets());
        }
    }
    Ok(out)
}

/// Whether `face` is on the wall's cylinder within `tol`, its material on the same side.
fn same_wall(body: &Brep, face: FaceId, w: &Wall, tol: f64) -> bool {
    cylinder_of(body, face).is_some_and(|(o, a, r, outside)| {
        let off = o - w.o;
        outside == w.outside
            && (r - w.r).abs() <= tol
            && a.dot(w.axis).abs() > 1.0 - 1e-8
            && (off - w.axis * off.dot(w.axis)).length() <= tol
    })
}

/// Whether the point `p` of the wall lies inside `region`, on whichever turn; `None` where it comes to the
/// region's boundary.
fn holds(region: &Region, laid: &Laid, w: &Wall, p: Point3) -> Option<bool> {
    let turn = core::f64::consts::TAU * w.r;
    let (lo, hi) = laid.region_extent(region, 0);
    let x = angle_about(p, w.o, w.axis, w.radial, w.round) * w.r;
    let y = (p - w.o).dot(w.axis);
    // The profile is on one turn of the wall: the point is looked for on the one nearest its middle.
    let x = x + ((0.5 * (lo + hi) - x) / turn).round() * turn;
    match region.classify(laid.back(Vec2::new(x, y))) {
        Ok(Place::Inside) => Some(true),
        Ok(Place::Outside) => Some(false),
        _ => None,
    }
}
