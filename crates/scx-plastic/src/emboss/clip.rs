// Written for solidcorex. Apache-2.0.
//! Where each face of an emboss's pieces comes from, followed through the Booleans.

use std::collections::BTreeMap;

use scx_brep::{Carry, Changes, FaceId, carry};

/// What a face of a step's body comes from. Where one lies on another it is the first of the two, so
/// a side of the profile flush with the wall's end is the profile's own.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum From {
    /// A side of a profile's prism.
    Sketch,
    /// The wall the profiles are put on.
    Wall,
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
