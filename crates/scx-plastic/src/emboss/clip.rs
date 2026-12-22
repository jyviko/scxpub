// Written for solidcorex. Apache-2.0.
//! What the face an emboss is put on leaves of a profile (PF6541, PF6657; ruling D105).
//!
//! The slab an emboss cuts its pieces from ends where the wall does, at its openings and its ends, and
//! a side of the slab is labelled with the face of the body across the wall's edge there ([`Labels`]).
//! Each face of a piece is followed back through the Booleans: one that comes from such a side is
//! where the profile was cut off. A piece in several parts keeps those that stand on the wall
//! ([`landed`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, ContactError, PointClass, classify_point, faces_contact};
use scx_brep::op::{Cx, Done};
use scx_brep::{
    Brep, Carry, Changes, Edge, EdgeShape, Face, FaceId, FaceSide, PartError, RegionId, carry,
};
use scx_num::budget::Budget;
use scx_num::vector3d::Point3;
use scx_surface::Aim;

use super::{Miss, Missed};

/// What a face of a step's body comes from. Where one lies on another it is the first of the two, so
/// a side of the profile flush with the wall's end is the profile's own.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum From {
    /// A side of a profile's prism.
    Sketch,
    /// The wall the profiles are put on, where the slab starts.
    Wall,
    /// The slab's other end: the wall's offset by the depth.
    Cap,
    /// This other face of the body.
    Beside(FaceId),
}

/// What each face of a body comes from.
pub(super) type Labels = BTreeMap<FaceId, From>;

struct Origins;

impl Carry<From> for Origins {
    fn split(&self, from: &From) -> Option<From> {
        Some(*from)
    }

    /// A face made of several. Where a side of the profile runs flush with the wall's end and steps
    /// out past it, the face there is made of the side and of the cut: it is a cut.
    fn merge(&self, values: &[&From]) -> Option<From> {
        let all = || values.iter().map(|v| **v);
        let cut = all().filter(|v| matches!(v, From::Beside(_))).min();
        all()
            .find(|v| *v == From::Wall)
            .or(cut)
            .or_else(|| all().min())
    }

    fn coincident(&self, onto: Option<&From>, from: &From) -> Option<From> {
        Some(onto.map_or(*from, |o| *o.min(from)))
    }

    fn offset(&self, from: &From) -> Option<From> {
        Some(*from)
    }
}

/// The labels of a step's result: `own` the edited body's, `with` the other operands' in order.
pub(super) fn traced(changes: &Changes, own: &Labels, with: &[&Labels]) -> Labels {
    let operands: Vec<&Labels> = core::iter::once(own).chain(with.iter().copied()).collect();
    carry(&changes.faces, own, &operands, &Origins)
}

/// The faces of the body that cut `piece` off, each with a point of the cut.
pub(super) fn clips(piece: &Brep, faces: &Labels) -> BTreeMap<FaceId, Point3> {
    let mut out = BTreeMap::new();
    for f in piece.faces() {
        if let Some(From::Beside(by)) = faces.get(&f.id())
            && let Some(at) = f
                .inner_point()
                .or_else(|| f.uses().find_map(|u| middle(u.edge())))
        {
            out.entry(*by).or_insert(at);
        }
    }
    out
}

fn middle(e: Edge<'_>) -> Option<Point3> {
    match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            Some(curve.point(0.5 * (interval.min() + interval.max())))
        }
        EdgeShape::Collapsed => None,
    }
}

/// The parts of `piece`, a prism met with the slab, that stand on the wall over an area, with their
/// labels; `None` where no part does. The slab starts at the wall, so such a part has a patch of the
/// slab's own start for a face. A prism that leans on the face can pass an opening's far side above
/// or below the face alone, and that part adds or removes nothing of the letter's.
///
/// # Errors
///
/// The parts are not told apart from the rest ([`Brep::part`]).
pub(super) fn landed(
    piece: Brep,
    mut faces: Labels,
    cx: &Cx<'_>,
) -> Result<Option<(Brep, Labels)>, PartError> {
    let kept: BTreeSet<RegionId> = piece
        .faces()
        .filter(|f| faces.get(&f.id()) == Some(&From::Wall))
        .flat_map(solids)
        .collect();
    if kept.is_empty() {
        return Ok(None);
    }
    if piece.lumps().all(|r| kept.contains(&r)) {
        return Ok(Some((piece, faces)));
    }
    let kept: Vec<RegionId> = kept.into_iter().collect();
    // Faces keep their ids in it.
    let (part, _) = piece.part(&kept, cx.doc)?;
    faces.retain(|&f, _| part.face(f).is_some());
    Ok(Some((part, faces)))
}

/// The solids a face bounds.
pub(super) fn solids(f: Face<'_>) -> impl Iterator<Item = RegionId> {
    [FaceSide::Front, FaceSide::Back]
        .map(|s| f.shell(s).region())
        .into_iter()
        .filter(|r| r.is_solid())
        .map(scx_brep::Region::id)
}

/// Why and where a profile whose prism is `prism` has none of the `wall` of `body` under it.
///
/// # Errors
///
/// A prism or a wall the search does not take. One that ends early gives the nearest point it reached.
pub(super) fn missed(
    profile: usize,
    prism: &Brep,
    body: &Brep,
    wall: &[FaceId],
    tol: f64,
    cx: &Cx<'_>,
) -> Result<Missed, BodyqError> {
    let sides: Vec<FaceId> = prism.faces().map(Face::id).collect();
    let near = Aim::Width(tol);
    let found = match faces_contact(prism, &sides, body, wall, near, &mut cx.budget(), cx.stop) {
        Ok(found) => found,
        Err(ContactError::Short { reached, .. }) => reached,
        Err(ContactError::Query(e)) => return Err(e),
    };
    Ok(Missed {
        profile,
        at: found.witness.map(|w| w.a.point),
        why: if found.gap.upper() <= tol {
            Miss::Sliver
        } else {
            Miss::Off
        },
    })
}

/// Where the profiles' pieces joined to or cut from the body touch it, or one another, along a line
/// alone: an edge of more than two faces.
pub(super) fn contact<C>(done: &Done<C>) -> Option<Point3> {
    done.body
        .edges()
        .filter(|e| e.fins().len() > 2)
        .find_map(middle)
}

/// Whether `at` is in `piece` or on it.
pub(super) fn holds(
    piece: &Brep,
    at: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, BodyqError> {
    let of = classify_point(piece, at, budget, cx.stop)?;
    Ok(of != PointClass::In(piece.outside().id()))
}
