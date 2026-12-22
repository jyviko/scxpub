// Written for solidcorex. Apache-2.0.
//! The tables a body is made of, shared by a [`Brep`](crate::Brep) and its
//! [`Draft`](crate::Draft)s: cloning bumps six reference counts (01 §2.3)
//! and copies the short lists of features left out ([`crate::Brep::removed`]) and of sampled
//! decisions and retries taken ([`crate::Brep::noted`]).

use std::sync::Arc;

use scx_num::cert::Basis;
use scx_surface::Surface;

use crate::changes::Operand;
use crate::id::{EdgeId, FaceId, RegionId, ShellId, VertexId};
use crate::line_piece::LinePiece;
use crate::op::Removed;
use crate::record::{EdgeAdj, EdgeGeom, FaceRecord, RegionRecord, ShellRecord, VertexRecord};
use crate::table::Table;

/// Every table of one body.
///
/// Faces are one `Arc` each, so that a write copies one face, not every face (research 51).
/// An edge's two parts are two tables in step, slot for slot, so that a write to the radial
/// order copies no geometry (01 §3.2).
#[derive(Debug, Clone)]
pub(crate) struct Tables {
    pub(crate) regions: Table<RegionId, RegionRecord>,
    pub(crate) shells: Table<ShellId, ShellRecord>,
    pub(crate) faces: Table<FaceId, Arc<FaceRecord>>,
    pub(crate) edges: Table<EdgeId, EdgeGeom>,
    pub(crate) adjacency: Table<EdgeId, EdgeAdj>,
    pub(crate) vertices: Table<VertexId, VertexRecord>,
    /// The features the operations that made the body left out ([`crate::Brep::removed`]).
    /// Boxed, and absent while empty, as the notes are.
    pub(crate) left_out: Option<Box<LeftOut>>,
    /// The sampled decisions and retries the operations that made the body took
    /// ([`crate::Brep::noted`]): each [`Basis::Sampled`] or [`Basis::Decided`] once, in the order
    /// first noted. Boxed, and absent while empty, so a body that notes nothing (most bodies)
    /// pays one word for it.
    pub(crate) noted: Option<Box<Noted>>,
}

/// The list [`Tables::noted`] holds.
#[derive(Debug, Clone, Default)]
pub(crate) struct Noted(Vec<Basis>);

/// What [`Tables::left_out`] holds.
#[derive(Debug, Clone, Default)]
pub(crate) struct LeftOut {
    /// The features thinner than the resolution, in the order they were left out.
    pub(crate) removed: Vec<Removed>,
    /// The contacts some of them were collapsed into ([`crate::Brep::removed_on`]), by the
    /// feature's index, each feature once.
    along: Vec<Along>,
    /// A draft's alone: the contacts features carried from an operand were collapsed into
    /// ([`crate::Draft::carry_operand`]), their edges that operand's, read as the draft's own at
    /// its finish.
    pub(crate) carried: Vec<(Operand, Along)>,
}

/// The contact a feature left out was collapsed into: the bounded piece of the line it was
/// read on, and the edges lying along it.
#[derive(Debug, Clone)]
pub(crate) struct Along {
    /// The feature's index in [`LeftOut::removed`].
    pub(crate) feature: usize,
    /// The contact, as the operation that left the feature out read it.
    pub(crate) piece: LinePiece,
    /// The edges that run along some of it: ascending, each once, at least one.
    pub(crate) edges: Vec<EdgeId>,
    /// The surfaces at its edges when it was noted ([`surfaces_at`]), carried by the edits that
    /// move them all: the feature's two walls where they are two. An edge is the contact's only
    /// while both are at it. Two, or none where no face was at the edges yet.
    pub(crate) walls: Vec<Surface>,
    /// A draft's alone: what the edges and walls were, where they were moved as one since the
    /// draft was made. Its log's records of them, of before the move, say nothing then of an edit
    /// of their shape.
    pub(crate) stood: Option<Box<Stood>>,
}

/// A contact's edges and faces as a move of all of them left them ([`Along::stood`]), its feature's
/// bound moved with them: what a later edit in the same draft is read against.
#[derive(Debug, Clone)]
pub(crate) struct Stood {
    /// How long each straight edge was: what it was before the move, scaled with it.
    pub(crate) lengths: Vec<(EdgeId, f64)>,
    /// The surface of each face at the edges.
    pub(crate) faces: Vec<(FaceId, Surface)>,
}

impl Along {
    /// Whether the surfaces `at` an edge hold both walls. A contact noted where no face was yet has
    /// none to ask for.
    pub(crate) fn supported(&self, at: &[Surface]) -> bool {
        self.walls.is_empty()
            || (self.walls.len() == 2 && self.walls.iter().all(|w| at.contains(w)))
    }
}

/// The surfaces of the faces at `edges`, each once.
pub(crate) fn surfaces_at(
    edges: &[EdgeId],
    adjacency: &Table<EdgeId, EdgeAdj>,
    faces: &Table<FaceId, Arc<FaceRecord>>,
) -> Vec<Surface> {
    let mut out: Vec<Surface> = Vec::new();
    for fin in edges
        .iter()
        .filter_map(|&e| adjacency.get(e))
        .flat_map(|a| &a.fins)
    {
        if let Some(f) = faces.get(fin.face)
            && !out.contains(&f.surface)
        {
            out.push(f.surface.clone());
        }
    }
    out
}

impl LeftOut {
    /// The contacts the features were collapsed into, by the feature's index.
    pub(crate) fn along(&self) -> &[Along] {
        &self.along
    }

    /// The contacts, to move with the body: their feature and edges are not to be changed.
    pub(crate) fn along_mut(&mut self) -> impl Iterator<Item = &mut Along> {
        self.along.iter_mut()
    }

    /// Adds the contact of the feature last left out, so the last by its feature's index; one with
    /// no edge is not kept.
    pub(crate) fn push_along(&mut self, mut x: Along) {
        x.edges.sort_unstable();
        x.edges.dedup();
        if !x.edges.is_empty() {
            self.along.push(x);
        }
    }

    /// Sets [`LeftOut::along`]; a contact with no edge left is dropped (its feature stays, of
    /// no known place).
    pub(crate) fn set_along(&mut self, mut along: Vec<Along>) {
        for x in &mut along {
            x.edges.sort_unstable();
            x.edges.dedup();
        }
        along.retain(|x| !x.edges.is_empty());
        along.sort_by_key(|x| x.feature);
        self.along = along;
    }
}

impl Tables {
    /// The features left out, empty where nothing was.
    pub(crate) fn removed(&self) -> &[Removed] {
        self.left_out.as_deref().map_or(&[], |x| &x.removed)
    }

    /// [`LeftOut::along`], empty where nothing was left out.
    pub(crate) fn along(&self) -> &[Along] {
        self.left_out.as_deref().map_or(&[], LeftOut::along)
    }

    /// The features left out, to add to.
    pub(crate) fn leaving_out(&mut self) -> &mut LeftOut {
        self.left_out.get_or_insert_default()
    }

    /// The tables of an empty body: the outside region alone.
    pub(crate) fn empty() -> Self {
        Self {
            regions: Table::with_first(RegionRecord::new(false)),
            shells: Table::default(),
            faces: Table::default(),
            edges: Table::default(),
            adjacency: Table::default(),
            vertices: Table::default(),
            left_out: None,
            noted: None,
        }
    }

    /// Adds `note` to [`Tables::noted`] where it is a [`Basis::Sampled`] or [`Basis::Decided`]
    /// the list does not hold yet; any other basis is no body-level note.
    pub(crate) fn note(&mut self, note: Basis) {
        if matches!(note, Basis::Sampled { .. } | Basis::Decided { .. })
            && !self.noted().contains(&note)
        {
            self.noted.get_or_insert_default().0.push(note);
        }
    }

    /// [`Tables::noted`] as a list, empty where nothing was noted.
    pub(crate) fn noted(&self) -> &[Basis] {
        self.noted.as_deref().map_or(&[], |n| n.0.as_slice())
    }
}
