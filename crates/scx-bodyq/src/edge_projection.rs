// Written for solidcorex. Apache-2.0.
//! A body's edges projected onto a sketch plane without changing the body (the pin's ops
//! `spline_projection` edge readers). Each reads the edge's curve over its interval and
//! hands it to [`scx_planar`]'s exact projections; the tolerance is the body's zone, except
//! for [`end_tangent_circle_projection`], which reads to the caller's tolerance as the pin's
//! does (the app reads a variable round's end as its ball's circle to a looser one).
//!
//! | pin (ops `spline_projection`) | here |
//! |---|---|
//! | `project_edges(body, plane, edges, tol)` | [`project_edges`] ([`scx_planar::read_in_plane`]) |
//! | `projected_edge(body, plane, index, tol, limit, max_coord)` | [`projected_edge`] ([`scx_planar::project_edge_curve`]) |
//! | `has_parallel_projection(body, plane, index, tol)` | [`edge_has_parallel_projection`] |
//! | `cylinder_edge_projection(body, plane, index, tol)` | [`cylinder_edge_projection`] |
//! | `circle_edge(body, plane, index, tol, max_coord)` | [`circle_edge_projection`] |
//! | `end_tangent_circle_projection(body, plane, index, tol)` | [`end_tangent_circle_projection`] |
//! | `edge_ends` | not needed: an scx edge's curve ends on its vertices, and the reads take its own ends |
//! | `project_edges_within`, `projected_edge_within`, `has_parallel_projection_within` (and `NET_WORK`) | the same entries under [`Cx::metered`] with the caller's shared budget (module notes) |
//! | `is_big_net`, `edge_cost_bound` | not needed: every net is charged, none refused by its size |
//! | `kernel_spline`, `record_spline`, `record_pieces` | not needed: no record conversion |
//!
//! An edge id the body does not have, or a collapsed edge, has no projection (`None`,
//! `false`), as the pin's out-of-range index.
//!
//! **Budget.** Each read charges its work to the call's budget (`cx.budget()`, one unit per
//! point evaluated and per control point read, tested or merged; the arc certificate's own
//! work) and polls `cx.stop`; the work is noted on `cx.scratch`. A budget too small refuses
//! ([`SketchProjectionError::Exhausted`]), a stop refuses
//! ([`SketchProjectionError::Stopped`]). The pin's `*_within` forms (`project_edges_within`,
//! `projected_edge_within`, `has_parallel_projection_within`) are these same entries: a caller
//! that shares one budget among every read of a body (the pin's `NET_WORK`) runs them under
//! [`Cx::metered`] with its own [`scx_num::budget::Budget`]. Unlike the pin, every net is
//! charged, not only those past 4096 controls, none is refused by its size alone (the pin's
//! 9500-control and degree-9 caps), and a budget too small refuses where the pin leaves the
//! edge unread or a spline unmerged, so an answer never depends on the budget left.

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_planar::{Seg2, SketchImage, SketchPiece, SketchProjectionError};
use scx_surface::Surface;

fn edge_curve(body: &Brep, edge: EdgeId) -> Option<(&Curve, Extent1d)> {
    match body.edge(edge)?.shape() {
        EdgeShape::Curve { curve, interval } => Some((curve, *interval)),
        EdgeShape::Collapsed => None,
    }
}

fn tol(body: &Brep) -> f64 {
    body.resolution().zone().mm()
}

/// Runs `read` with the call's budget and the caller's stop, noting the work it charged.
fn metered<R>(
    cx: &mut Cx<'_>,
    read: impl FnOnce(&mut scx_num::budget::Budget, &scx_num::budget::Stop) -> R,
) -> R {
    let mut budget = cx.budget();
    let made = read(&mut budget, cx.stop);
    cx.scratch.note_charged(budget.used());
    made
}

/// Each of `edges` read exactly in the `target` plane ([`scx_planar::read_in_plane`]),
/// `None` where it is not read; the edges share the call's budget, in the order given.
///
/// # Errors
///
/// [`SketchProjectionError::Exhausted`] and [`SketchProjectionError::Stopped`] (module notes).
pub fn project_edges(
    body: &Brep,
    target: &Frame,
    edges: &[EdgeId],
    cx: &mut Cx<'_>,
) -> Result<Vec<Option<Vec<SketchPiece>>>, SketchProjectionError> {
    metered(cx, |budget, stop| {
        edges
            .iter()
            .map(|&e| match edge_curve(body, e) {
                Some((curve, extent)) => {
                    scx_planar::read_in_plane(curve, extent, target, tol(body), budget, stop)
                }
                None => Ok(None),
            })
            .collect()
    })
}

/// Edge `edge` projected onto `target` as sketch geometry
/// ([`scx_planar::project_edge_curve`] within `limit` controls and `max_coord`); `Ok(None)`
/// when it is not read.
///
/// # Errors
///
/// As [`scx_planar::project_edge_curve`] (module notes for the budget).
pub fn projected_edge(
    body: &Brep,
    edge: EdgeId,
    target: &Frame,
    limit: usize,
    max_coord: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<SketchImage>>, SketchProjectionError> {
    let Some((curve, extent)) = edge_curve(body, edge) else {
        return Ok(None);
    };
    metered(cx, |budget, stop| {
        scx_planar::project_edge_curve(
            curve,
            extent,
            target,
            tol(body),
            limit,
            max_coord,
            budget,
            stop,
        )
    })
}

/// Whether edge `edge` is proved to lie in a plane parallel to `target` within the body's zone
/// ([`scx_planar::has_parallel_projection`]). One-sided as that is: `false` says there is no
/// proof (an edge that is not there or has no curve, too), not that the edge is out of plane.
///
/// # Errors
///
/// [`SketchProjectionError::Exhausted`] and [`SketchProjectionError::Stopped`] (module notes).
pub fn edge_has_parallel_projection(
    body: &Brep,
    edge: EdgeId,
    target: &Frame,
    cx: &mut Cx<'_>,
) -> Result<bool, SketchProjectionError> {
    let Some((curve, extent)) = edge_curve(body, edge) else {
        return Ok(false);
    };
    metered(cx, |budget, stop| {
        scx_planar::has_parallel_projection(curve, extent, target, tol(body), budget, stop)
    })
}

/// A boundary of a cylinder face held as an ellipse or a free-form curve, projected along the
/// cylinder's axis ([`scx_planar::cylinder_projection`]): the arc of the support's circle.
/// `None` for a line or a circle (they keep their own projection), an edge on no cylinder face,
/// or one whose cylinder faces give different arcs (ambiguous). The pin passes over an ellipse
/// too, but holds as a spline the edges scx holds as exact elliptic arcs, such as where two
/// equal rounds of a box's corner meet: an ellipse on the cylinder is read here, as the pin
/// reads the spline it holds there.
#[must_use]
pub fn cylinder_edge_projection(body: &Brep, edge: EdgeId, target: &Frame) -> Option<Vec<Seg2>> {
    let (curve, extent) = edge_curve(body, edge)?;
    if matches!(curve, Curve::Line(_) | Curve::Circle(_)) {
        return None;
    }
    let mut found: Option<Vec<Seg2>> = None;
    for u in body.edge(edge)?.uses() {
        let Surface::Cylinder(cy) = u.face().surface() else {
            continue;
        };
        let Some(arcs) = scx_planar::cylinder_projection(
            curve,
            extent,
            (cy.frame(), cy.radius().mm()),
            target,
            tol(body),
        ) else {
            continue;
        };
        if found.as_ref().is_some_and(|f| *f != arcs) {
            return None;
        }
        found = Some(arcs);
    }
    found
}

/// Edge `edge` projected as the circular arc it is proved to be
/// ([`scx_planar::circle_edge`]); `Ok(None)` when it is no such arc.
///
/// # Errors
///
/// As [`scx_planar::circle_edge`] (module notes for the budget).
pub fn circle_edge_projection(
    body: &Brep,
    edge: EdgeId,
    target: &Frame,
    max_coord: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<SketchImage>>, SketchProjectionError> {
    let Some((curve, extent)) = edge_curve(body, edge) else {
        return Ok(None);
    };
    metered(cx, |budget, stop| {
        scx_planar::circle_edge(curve, extent, target, tol(body), max_coord, budget, stop)
    })
}

/// A planar edge held as an ellipse or a free-form curve, read in `target` as the arc of the
/// circle its ends and the directions it leaves them in give ([`scx_planar::end_tangent_circle`]),
/// the edge proved to keep within `tolerance` of it: the end of a variable round, whose radius
/// there is that circle's. `Ok(None)` for a line or a circle (they keep their own reading), a
/// `tolerance` not above zero, and an edge that is no such arc. The caller checks that the edge
/// lies in a plane parallel to `target` ([`edge_has_parallel_projection`]). The pin's ops
/// `spline_projection::end_tangent_circle_projection`, which takes its `tol` from the caller
/// too: a variable round's end bulges off the ball it ends on by about
/// `((sqrt 2 - 1)^2 / 2) r r'^2` where the radius changes, so it is read as that ball's circle
/// only to a tolerance looser than the body's zone (SolidCraft's drawing dimensions pass `1e-5`
/// of the part's size, the pin's `round_edge_tolerance_at`). The pin holds that end as a spline
/// and passes over an ellipse; scx holds the end of a straight law between two planes as an
/// exact elliptic arc, so an ellipse is read too, as the pin reads the spline it holds there.
/// A whole ellipse has no ends and gives no such circle.
///
/// # Errors
///
/// [`SketchProjectionError::Exhausted`] and [`SketchProjectionError::Stopped`] (module notes).
pub fn end_tangent_circle_projection(
    body: &Brep,
    edge: EdgeId,
    target: &Frame,
    tolerance: Length,
    cx: &mut Cx<'_>,
) -> Result<Option<Seg2>, SketchProjectionError> {
    let Some((curve, extent)) = edge_curve(body, edge) else {
        return Ok(None);
    };
    if matches!(curve, Curve::Line(_) | Curve::Circle(_)) {
        return Ok(None);
    }
    metered(cx, |budget, stop| {
        scx_planar::end_tangent_circle(curve, extent, target, tolerance.mm(), budget, stop)
    })
}
