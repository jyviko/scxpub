// Written for solidcorex. Apache-2.0.
//! A ball's own seam at a corner on the ball's pole is no edge of it (rows `PF7447`, `PF7490`).
//!
//! The seam of a ball's face runs from the face's boundary to a pole, with the face on both its
//! sides. A round's rail crosses it as it crosses any edge, and it is left where it is. At a corner
//! that is itself on a pole every meridian ends, so the seam has no direction of its own to be
//! crossed in: the same corner has it along one of its edges, or between two, or out over the ball,
//! as the chart was laid. That is read from the body before anything is drawn.
//!
//! There the corner reads its edges without the seam ([`parted`]). The blend is built so, and the
//! seam is laid again on the ball's own line at its longitude, from the pole to where it first
//! meets the face's new boundary ([`crate::insert`]'s `pole_seat`): nothing of the ball is turned,
//! and the seam is cut where it crosses the blend, whichever edge that is. Where the blend takes
//! the pole too, the seam goes with it.
//!
//! The seam at a corner on a pole may run to the other one. The two are read apart: the pole
//! at the corner stays on the face's boundary where an edge of the face runs on over it, or comes to
//! lie inside, or goes.
//!
//! **Not these.** The vertex of a closed edge or of a closed chain is no corner: the seam there is
//! read by [`crate::short_seam`]. A seam cut short of its pole by another edge of the body, and
//! the seams of other surfaces, stay the corner's edges.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_surface::Surface;

/// A ball's own seam that ends at a corner, and what it is laid again from.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct BallSeam {
    pub(crate) seam: EdgeId,
    /// The ball's face, on both its sides.
    pub(crate) face: FaceId,
    /// The vertex on the pole it runs to.
    pub(crate) pole: VertexId,
    /// The pole's collapsed edges, all on `face`.
    pub(crate) collapsed: Vec<EdgeId>,
    /// Where the corner itself is on the other pole: that pole's collapsed edges on `face`.
    pub(crate) here: Option<Vec<EdgeId>>,
}

/// `seam`, an edge at the corner `v` on a ball's pole, as the ball's own seam from there to the
/// other pole; `None` where it is not one.
pub(crate) fn no_edge(body: &Brep, v: VertexId, seam: EdgeId) -> Option<BallSeam> {
    own(body, v, seam).filter(|s| s.here.is_some())
}

/// `seam`, an edge at `v`, as a ball's own seam from there to a pole; `None` where it is not one.
fn own(body: &Brep, v: VertexId, seam: EdgeId) -> Option<BallSeam> {
    let edge = body.edge(seam)?;
    let mut fins = edge.fins();
    let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
        return None;
    };
    let face = a.face;
    if b.face != face || !matches!(edge.shape(), EdgeShape::Curve { .. }) {
        return None;
    }
    let f = body.face(face)?;
    let Surface::Sphere(ball) = f.surface() else {
        return None;
    };
    let zone = body.resolution().zone().mm();
    let on_pole = |w: &scx_brep::Vertex<'_>| {
        let at = w.point();
        ball.poles().iter().any(|p| p.point.distance(at) <= zone)
    };
    let (near, far) = match [edge.start(), edge.end()] {
        [s, e] if s.id() == v => (s, e),
        [s, e] if e.id() == v => (e, s),
        _ => return None,
    };
    if !on_pole(&far) {
        return None;
    }
    let mut collapsed = Vec::new();
    for e in far.edges().filter(|e| e.id() != seam) {
        let own = matches!(e.shape(), EdgeShape::Collapsed) && e.fins().all(|x| x.face == face);
        if !own {
            return None;
        }
        collapsed.push(e.id());
    }
    if collapsed.is_empty() {
        return None;
    }
    let here = on_pole(&near).then(|| {
        let at = near
            .edges()
            .filter(|e| matches!(e.shape(), EdgeShape::Collapsed));
        at.filter(|e| e.fins().all(|x| x.face == face))
            .map(scx_brep::Edge::id)
            .collect()
    });
    Some(BallSeam {
        seam,
        face,
        pole: far.id(),
        collapsed,
        here,
    })
}

/// The corner `v`'s `others`, its edges besides the asked ones, parted into those that are and
/// the balls' own seams among them that are not ([`no_edge`]).
pub(crate) fn parted(
    body: &Brep,
    v: VertexId,
    others: Vec<EdgeId>,
) -> (Vec<EdgeId>, Vec<BallSeam>) {
    let mut seams = Vec::new();
    let mut rest = Vec::with_capacity(others.len());
    for x in others {
        match no_edge(body, v, x) {
            Some(s) => seams.push(s),
            None => rest.push(x),
        }
    }
    (rest, seams)
}
