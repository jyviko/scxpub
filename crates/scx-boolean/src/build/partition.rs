// Written for solidcorex. Apache-2.0.
//! The walls an operand has inside its own material: faces between two of its solid regions
//! (a cellular merge's cells). The regularised selections keep a face between a solid and a
//! void cell, so such a wall, one operand's cell on both its sides, was dropped with its two
//! regions made one (row PF6526).
//!
//! The pin (#33558, solidcraft#33520, `merge/p4.rs` `adjacent_solid_regions` in
//! `editing_stages`) keeps the solid flags of the regions either side of such a wall.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, FaceId, FaceSide, RegionId};

use crate::cells::{Faces, Labels, Membership, Rule, keeps_sheet};
use crate::classify::{Class, Classes};
use crate::error::{BooleanDefect, BooleanError};
use crate::geom::{Operands, Side};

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

/// What becomes of a piece at a wall.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Place {
    /// It stays, with this cell on both its sides.
    Stays(Membership),
    /// It goes.
    Goes,
    /// It lies between these two cells, front then back, and is picked as any piece is.
    Between([Membership; 2]),
}

/// The pieces of the operands' own walls, and those of the other operand that lie on one, each
/// with what becomes of it; a piece not named goes by the selection. Empty where no operand has
/// a wall, and for a selection over more than two operands' cells or one that says itself which
/// walls stay.
///
/// A wall stays where its operand's material there is what makes the result solid: a union
/// keeps it out of the other operand, an intersection in it, a subtraction `a`'s out of `b`
/// (as [`keeps_sheet`] keeps a sheet). A union also makes one region of any two of the
/// operands' regions that overlap or lie face to face, so a wall whose two regions the other
/// operand joins has one region on both sides, parts nothing and goes.
///
/// Where the piece lies on a face of the other operand ([`Classes::hosts`]):
/// - a sheet's has no material: the wall is out of the other operand there, and the sheet in the
///   wall's material, gone where the wall stays;
/// - another wall's has the other operand's material on both sides: one of the two goes for both;
/// - a boundary's lies between two cells that both hold the wall's operand.
///
/// `lone` tells a piece lying on a face with no copy of it drawn there, which goes by its
/// partner's selection.
///
/// # Errors
///
/// [`BooleanDefect::Classify`] for a piece on a face of the other operand that is not known:
/// which cells lie beside it is then not known, and the selection would take material on one
/// side only.
pub(super) fn walls(
    ops: Operands<'_>,
    cls: &Classes,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    lone: impl Fn(&FaceId) -> bool,
) -> Result<BTreeMap<FaceId, Place>, BooleanError> {
    let mut found = BTreeMap::new();
    if labels.cells.is_some() || !matches!(rule.faces, Faces::Boundary) {
        return Ok(found);
    }
    // perf: one pass over the operands' faces for a body with no such wall.
    let mut parts: BTreeSet<(Side, FaceId)> = BTreeSet::new();
    for side in Side::BOTH {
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
        joined(ops, cls)?
    } else {
        Joined::default()
    };
    for (&f, &(side, of)) in &cls.owner {
        let wall = parts.contains(&(side, of));
        let (own, other) = match side {
            Side::A => (Membership::A, Membership::B),
            Side::B => (Membership::B, Membership::A),
        };
        let without = match cls.class.get(&f) {
            Some(Class::In(_)) if wall => other,
            Some(Class::Out(_)) if wall => Membership::NONE,
            Some(Class::On { .. }) => {
                let host = host(cls, f, side, of)?;
                let theirs = beside(ops.of(side.other()), host)?;
                let mine = beside(ops.of(side), of)?;
                match (wall, parts.contains(&(side.other(), host))) {
                    (true, false) if theirs == [None; 2] => Membership::NONE,
                    // No wall here, or `a`'s on a boundary of `b`: a coincident pair as any other.
                    (_, false) => continue,
                    (true, true) if side == Side::A => other,
                    (true, true) => {
                        found.insert(f, Place::Goes);
                        continue;
                    }
                    (false, true) if mine == [None; 2] => {
                        let wall_stays = solid(other) && !solid(Membership::NONE);
                        let stays = !wall_stays && keeps_sheet(rule, other, own).is_some();
                        found.insert(
                            f,
                            if stays {
                                Place::Stays(other)
                            } else {
                                Place::Goes
                            },
                        );
                        continue;
                    }
                    (false, true) => {
                        if side == Side::A && !lone(&f) {
                            let cell = |r: Option<RegionId>| r.map_or(Membership::NONE, |_| own);
                            let sides = mine.map(|r| cell(r).union(other));
                            found.insert(f, Place::Between(sides));
                        }
                        continue;
                    }
                }
            }
            _ => continue,
        };
        let cell = without.union(own);
        let [front, back] = beside(ops.of(side), of)?.map(|r| r.map(|r| joined.find((side, r))));
        let stays = solid(cell) && !solid(without) && front != back;
        found.insert(
            f,
            if stays {
                Place::Stays(cell)
            } else {
                Place::Goes
            },
        );
    }
    Ok(found)
}

/// The face of the other operand that the piece `f` of `side`'s face `of` lies on.
fn host(cls: &Classes, f: FaceId, side: Side, of: FaceId) -> Result<FaceId, BooleanError> {
    let unknown = BooleanDefect::Classify {
        operand: side.operand(),
        face: of,
    };
    (cls.hosts.get(&f).copied()).ok_or(BooleanError::Defect(unknown))
}

/// The solid regions of the two operands that overlap (a piece of one's boundary lies in the
/// other) or lie face to face (a piece on the other's face, its regions with that face's). Only
/// a region of one operand with one of the other: two of one operand are joined through the
/// other's material, never by lying on one face.
fn joined(ops: Operands<'_>, cls: &Classes) -> Result<Joined, BooleanError> {
    let mut joined = Joined::default();
    for (&f, &(side, of)) in &cls.owner {
        let theirs = match cls.class.get(&f) {
            Some(&Class::In(r)) => [Some(r), None],
            Some(Class::On { .. }) => beside(ops.of(side.other()), host(cls, f, side, of)?)?,
            Some(Class::Out(_)) | None => continue,
        };
        for mine in beside(ops.of(side), of)?.into_iter().flatten() {
            for r in theirs.into_iter().flatten() {
                joined.join((side, mine), (side.other(), r));
            }
        }
    }
    Ok(joined)
}
