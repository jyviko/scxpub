// Written for solidcorex. Apache-2.0.
//! The walls an operand has inside its own material: faces between two of its solid regions
//! (a cellular merge's cells). The regularised selections keep a face between a solid and a
//! void cell, so such a wall, one operand's cell on both its sides, was dropped with its two
//! regions made one (row PF6526).
//!
//! The pin (#33558, solidcraft#33520, `merge/p4.rs` `adjacent_solid_regions` in
//! `editing_stages`) keeps the solid flags of the regions either side of such a wall.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, FaceId, FaceSide, RegionId};

use crate::cells::{Faces, Labels, Membership, Rule};
use crate::classify::{Class, Classes};
use crate::error::{BooleanDefect, BooleanError};
use crate::geom::{Operands, Side};
use crate::imprint::Imprint;

/// An operand's region.
type Cell = (Side, RegionId);

/// The solid regions of `body` on the two sides of its face `of`, front then back.
fn beside(body: &Brep, of: FaceId) -> Result<[Option<RegionId>; 2], BooleanError> {
    let face = body
        .face(of)
        .ok_or(BooleanError::Defect(BooleanDefect::Build))?;
    Ok([FaceSide::Front, FaceSide::Back].map(|side| {
        let region = face.shell(side).region();
        region.is_solid().then(|| region.id())
    }))
}

/// The operands' solid regions that a union makes one, each set by its least.
#[derive(Default)]
struct Joined(BTreeMap<Cell, Cell>);

impl Joined {
    fn find(&self, mut c: Cell) -> Cell {
        while let Some(&up) = self.0.get(&c) {
            c = up;
        }
        c
    }

    fn join(&mut self, a: Cell, b: Cell) {
        let (a, b) = (self.find(a), self.find(b));
        if a != b {
            self.0.insert(a.max(b), a.min(b));
        }
    }
}

/// The pieces of the operands' own walls that lie in or out of the other operand (none on a
/// face of it), each with the cell it lies in where `rule` keeps it as a wall of the result
/// and `None` where it goes. Empty where no operand has one, and for a selection over more
/// than two operands' cells or one that says itself which walls stay.
///
/// A wall stays where its operand's material there is what makes the result solid: a union
/// keeps it out of the other operand, an intersection in it, a subtraction `a`'s out of `b`
/// (as [`keeps_sheet`](crate::cells::keeps_sheet) keeps a sheet). A union also makes one
/// region of any two of the operands' regions that overlap or lie face to face, so a wall
/// whose two regions the other operand joins has one region on both sides, parts nothing
/// and goes.
pub(super) fn walls(
    ops: Operands<'_>,
    m: &Imprint,
    cls: &Classes,
    rule: &Rule<'_>,
    labels: Labels<'_>,
) -> Result<BTreeMap<FaceId, Option<Membership>>, BooleanError> {
    let mut found = BTreeMap::new();
    if labels.cells.is_some() || !matches!(rule.faces, Faces::Boundary) {
        return Ok(found);
    }
    // perf: one pass over the operands' faces for a body with no such wall.
    let mut parts: BTreeSet<(Side, FaceId)> = BTreeSet::new();
    for side in [Side::A, Side::B] {
        let body = ops.of(side);
        if body.regions().filter(|r| r.is_solid()).count() < 2 {
            continue;
        }
        for face in body.faces() {
            if beside(body, face.id())?.iter().all(Option::is_some) {
                parts.insert((side, face.id()));
            }
        }
    }
    if parts.is_empty() {
        return Ok(found);
    }
    let solid = rule.solid;
    let unites = [Membership::A, Membership::B, Membership::BOTH]
        .into_iter()
        .all(solid);
    let joined = if unites {
        joined(ops, m, cls)?
    } else {
        Joined::default()
    };
    for (&f, &(side, of)) in &cls.owner {
        if !parts.contains(&(side, of)) {
            continue;
        }
        let (own, other) = match side {
            Side::A => (Membership::A, Membership::B),
            Side::B => (Membership::B, Membership::A),
        };
        let without = match cls.class.get(&f) {
            Some(Class::In(_)) => other,
            Some(Class::Out(_)) => Membership::NONE,
            Some(Class::On { .. }) | None => continue,
        };
        let cell = without.union(own);
        let [front, back] = beside(ops.of(side), of)?.map(|r| r.map(|r| joined.find((side, r))));
        let stays = solid(cell) && !solid(without) && front != back;
        found.insert(f, stays.then_some(cell));
    }
    Ok(found)
}

/// The solid regions of the two operands that overlap (a piece of one's boundary lies in the
/// other) or lie face to face (a coincident pair of pieces, on one set of edges).
fn joined(ops: Operands<'_>, m: &Imprint, cls: &Classes) -> Result<Joined, BooleanError> {
    let mut joined = Joined::default();
    let mut on: BTreeMap<BTreeSet<EdgeId>, Vec<Cell>> = BTreeMap::new();
    for (&f, &(side, of)) in &cls.owner {
        let mine = beside(ops.of(side), of)?
            .into_iter()
            .flatten()
            .map(|r| (side, r));
        match cls.class.get(&f) {
            Some(&Class::In(r)) => mine.for_each(|c| joined.join(c, (side.other(), r))),
            Some(Class::On { .. }) => {
                let g = cls.lying.get(&f);
                if let Some(&g) = g {
                    let theirs = beside(ops.of(side.other()), g)?;
                    for c in mine {
                        for r in theirs.into_iter().flatten() {
                            joined.join(c, (side.other(), r));
                        }
                    }
                } else if let Some(piece) = m.draft.face(f) {
                    let edges = piece.uses().map(|u| u.record().edge).collect();
                    on.entry(edges).or_default().extend(mine);
                }
            }
            Some(Class::Out(_)) | None => {}
        }
    }
    for cells in on.values() {
        for pair in cells.windows(2) {
            if let &[a, b] = pair {
                joined.join(a, b);
            }
        }
    }
    Ok(joined)
}
