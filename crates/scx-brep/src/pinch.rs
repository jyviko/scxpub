// Written for solidcorex. Apache-2.0.
//! Where a body touches itself at a vertex alone: the pass behind the full check's
//! `vertex_not_manifold` ([`pinched`]) and the one behind an operation's
//! [`WarningKind::Pinched`] ([`touches`], row `PF8581`).
//!
//! The faces round a vertex form its *link*: a node for each end of an edge there (an edge, and
//! which of its two ends) and an arc for each corner of a face (a use ending at the vertex, and the
//! next use of its loop that is not a collapsed point, which joins the two nodes the corner
//! touches). One block's corner is a circle, a sheet's border vertex a path, a cone's apex a loop
//! on one node: each is one piece. Two solids that touch at one vertex, two sheets that meet at
//! one, and a face that touches itself at one are two.
//!
//! The two passes differ in what else counts as a piece:
//!
//! - a wire edge ending at a corner is one for the check, and none for the warning: nothing touches
//!   by surprise where a wire was asked for;
//! - a point loop, a vertex inside a face, is one for the warning: a ball resting on a plate touches
//!   it whichever of the two has an edge there. The check passes such a vertex, whose faces are each
//!   whole there (`PF3336`).
//!
//! Records only: no geometry, no budget, one walk over the uses.

use std::collections::BTreeMap;

use scx_num::frame::Sense;
use scx_num::vector3d::Point3;

use crate::check::Sets;
use crate::op::{Mm, Warning, WarningKind};
use crate::{Brep, EdgeId, EdgeShape, Entity, Use, VertexId};

/// A vertex whose link is in more than one piece.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Pinch {
    /// The vertex.
    pub vertex: VertexId,
    /// The pieces its link falls into, at least two.
    pub pieces: usize,
}

/// A node of a vertex's link: one end of an edge there (`0` is the edge's start).
type Node = (EdgeId, u8);

/// The node of the use's edge that the use starts at, or ends at.
fn node(u: Use<'_>, end_of_use: bool) -> Node {
    let end = match (u.sense(), end_of_use) {
        (Sense::Forward, false) | (Sense::Reversed, true) => 0,
        (Sense::Forward, true) | (Sense::Reversed, false) => 1,
    };
    (u.edge().id(), end)
}

/// What is asked of a link.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Asked {
    /// The check's question: wires are pieces, point loops are not.
    Manifold,
    /// The warning's: point loops are pieces, wires are not.
    Touch,
}

/// The vertices whose link is not connected, in id order. A vertex with no corner (a wire's
/// or a lone one) is not examined.
#[must_use]
pub fn pinched(body: &Brep) -> Vec<Pinch> {
    links(body, Asked::Manifold)
}

/// The vertices of `body` at which it touches itself there alone, in id order: as [`pinched`], a
/// vertex inside a face counted as a piece and a wire not (see the [module](self)).
fn touches(body: &Brep) -> Vec<Pinch> {
    links(body, Asked::Touch)
}

fn links(body: &Brep, asked: Asked) -> Vec<Pinch> {
    let mut arcs: Vec<(VertexId, Node, Node)> = Vec::new();
    for f in body.faces() {
        for lp in f.loops() {
            // Collapsed uses sit at one vertex: a corner joins the uses either side of them.
            let mut kept = lp
                .uses()
                .filter(|u| !matches!(u.edge().shape(), EdgeShape::Collapsed));
            let Some(first) = kept.next() else {
                if asked == Asked::Touch
                    && let Some(u) = lp.uses().next()
                {
                    arcs.push((u.end().id(), node(u, false), node(u, false)));
                }
                continue;
            };
            let mut last = first;
            for u in kept.chain([first]) {
                arcs.push((last.end().id(), node(last, true), node(u, false)));
                last = u;
            }
        }
    }
    arcs.sort_unstable();
    let mut wires: BTreeMap<VertexId, Vec<Node>> = BTreeMap::new();
    if asked == Asked::Manifold {
        for e in body.shells().flat_map(|s| s.wires()) {
            if !matches!(e.shape(), EdgeShape::Collapsed) {
                let [a, b] = e.ends();
                wires.entry(a).or_default().push((e.id(), 0));
                wires.entry(b).or_default().push((e.id(), 1));
            }
        }
    }
    let mut out = Vec::new();
    let mut nodes: Vec<Node> = Vec::new();
    for at in arcs.chunk_by(|a, b| a.0 == b.0) {
        let Some(&(vertex, ..)) = at.first() else {
            continue;
        };
        nodes.clear();
        nodes.extend(at.iter().flat_map(|&(_, a, b)| [a, b]));
        nodes.extend(wires.get(&vertex).into_iter().flatten().copied());
        nodes.sort_unstable();
        nodes.dedup();
        let slot = |n: Node| nodes.binary_search(&n).unwrap_or(0);
        let mut sets = Sets::new(nodes.len());
        let mut pieces = nodes.len();
        for &(_, a, b) in at {
            pieces -= usize::from(sets.join(slot(a), slot(b)));
        }
        if pieces > 1 {
            out.push(Pinch { vertex, pieces });
        }
    }
    out
}

/// A touch and where it is: its pieces, its point and how far from there the vertex may be.
struct Placed {
    vertex: VertexId,
    pieces: usize,
    at: Point3,
    reach: f64,
}

fn placed(body: &Brep) -> impl Iterator<Item = Placed> + '_ {
    let zone = body.resolution().zone().mm();
    touches(body).into_iter().filter_map(move |t| {
        let v = body.vertex(t.vertex)?;
        Some(Placed {
            vertex: t.vertex,
            pieces: t.pieces,
            at: v.point(),
            reach: v.accuracy().map_or(zone, |a| a.acc.length().mm().max(zone)),
        })
    })
}

impl Placed {
    fn warning(&self) -> Warning {
        Warning {
            entity: Entity::Vertex(self.vertex),
            kind: WarningKind::Pinched {
                at: [self.at.x, self.at.y, self.at.z].map(Mm::new),
            },
        }
    }
}

const fn says_pinched(w: &Warning) -> bool {
    matches!(w.kind, WarningKind::Pinched { .. })
}

/// `warnings` with its [`WarningKind::Pinched`] ones made those of `body`, an operation on
/// `operands`: one for each vertex at which it touches itself alone and none of `operands` did, in
/// as many pieces, at the same place (within the two vertices' accuracies).
///
/// The operands are walked only where the result has such a vertex.
pub(crate) fn say(warnings: &mut Vec<Warning>, body: &Brep, operands: &[&Brep]) {
    warnings.retain(|w| !says_pinched(w));
    let now: Vec<Placed> = placed(body).collect();
    if now.is_empty() {
        return;
    }
    let had: Vec<Placed> = operands.iter().flat_map(|b| placed(b)).collect();
    warnings.extend(now.iter().filter_map(|t| {
        let old = had
            .iter()
            .any(|h| h.pieces >= t.pieces && h.at.distance(t.at) <= h.reach.max(t.reach));
        (!old).then(|| t.warning())
    }));
    warnings.sort();
}

/// Settles the [`WarningKind::Pinched`] warnings an operation's steps gave on its last body: each
/// is kept once under the vertex `body` has at that place, and one whose place touches nothing any
/// more (a later step filled it or cut it away) goes. No walk where there is none.
pub(crate) fn settle(warnings: &mut Vec<Warning>, body: &Brep) {
    let said: Vec<Point3> = warnings
        .iter()
        .filter_map(|w| match w.kind {
            WarningKind::Pinched { at } => {
                let [x, y, z] = at.map(Mm::mm);
                Some(Point3::new(x, y, z))
            }
            _ => None,
        })
        .collect();
    if said.is_empty() {
        return;
    }
    warnings.retain(|w| !says_pinched(w));
    warnings.extend(placed(body).filter_map(|t| {
        said.iter()
            .any(|p| p.distance(t.at) <= t.reach)
            .then(|| t.warning())
    }));
    warnings.sort();
}
