// Written for solidcorex. Apache-2.0.
//! The edges one link of a chain runs over, in the order it runs over them (row `PF7118`).
//!
//! A support's own seam can end inside a blended edge and part it in two. The parts are one
//! edge of the shape, so the link, its run and its face are over both. Every reader therefore
//! says which question it asks: whether an edge is one the link runs over
//! ([`EdgePieces::covers`]), what to call the link in a refusal ([`EdgePieces::lead`]), or the one edge
//! whose curve, ends or uses it reads ([`EdgePieces::sole`]).
//!
//! Every link holds one piece today: the chain does not join any yet.

use scx_brep::EdgeId;

/// The edges a link runs over, first to last: never none, and none twice.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct EdgePieces {
    lead: EdgeId,
    rest: Vec<EdgeId>,
}

impl From<EdgeId> for EdgePieces {
    fn from(lead: EdgeId) -> Self {
        Self {
            lead,
            rest: Vec::new(),
        }
    }
}

impl EdgePieces {
    /// The first edge: what refusals and records call the link. Not the edge to read a curve,
    /// an end or a use from ([`EdgePieces::sole`]).
    #[must_use]
    pub const fn lead(&self) -> EdgeId {
        self.lead
    }

    /// Whether `edge` is one of them.
    #[must_use]
    pub fn covers(&self, edge: EdgeId) -> bool {
        self.iter().any(|e| e == edge)
    }

    /// The edges, first to last.
    pub fn iter(&self) -> impl Iterator<Item = EdgeId> + '_ {
        core::iter::once(self.lead).chain(self.rest.iter().copied())
    }

    /// The edge, for a reader of its curve, its ends or its uses that knows only links of one
    /// piece.
    pub(crate) fn sole(&self) -> EdgeId {
        debug_assert!(
            self.rest.is_empty(),
            "a link over several edges read as one: {self:?}"
        );
        self.lead
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_link_covers_each_of_its_edges_and_is_named_by_the_first() {
        let [a, b, c, other] = [3, 1, 2, 7].map(EdgeId::from_raw);
        let one = EdgePieces::from(a);
        assert_eq!((one.lead(), one.sole()), (a, a));
        assert!(one.covers(a) && !one.covers(b));

        let many = EdgePieces {
            lead: a,
            rest: vec![b, c],
        };
        assert_eq!(many.lead(), a);
        assert_eq!(many.iter().collect::<Vec<_>>(), [a, b, c]);
        assert!([a, b, c].iter().all(|e| many.covers(*e)) && !many.covers(other));
    }
}
