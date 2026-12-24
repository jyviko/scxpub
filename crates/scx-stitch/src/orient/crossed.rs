// Written for solidcorex. Apache-2.0.
//! Whether the faces a filled space leaves cross each other (row PF6547). The sheets come as
//! separate bodies and only their rims are joined, so nothing says that two sheets on one solid
//! do not run through each other: a cube with a hood on its top and one from its bottom through
//! the first would be one solid counting the overlap twice.
//!
//! Faces of one connected set share edges, where their distance is nought, so
//! [`skin`](super::skin) cannot answer. The pairs are asked of
//! [`scx_check::faces_cross_pairs`], the full check's own test, which takes out what two faces
//! share: the space is left unfilled where that check would name the body. It proves in every
//! mode; a pair it cannot settle leaves the space unfilled too.

use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::{Brep, Entity, FaceId};
use scx_check::{CheckError, Finding, Undecided};
use scx_num::budget::Budget;

use super::{is_sheet, lost, not_solid};
use crate::error::{NestingPending, SolidFault, StitchError, StitchUnsupported};
use crate::stitch::Build;

impl Build<'_> {
    // perf: the full check's crossing test on each pair of faces whose boxes meet, one of them
    // of a filled set, before the result is given (row PF6547)
    /// Why the faces of `body` left with the spaces filled may not stand: two of them cross, or
    /// are not proved not to. `sets` are the faces of the connected sets with a space to fill,
    /// `gone` the faces the filling removes. A pair is asked where one of the two is of `sets`,
    /// but for two faces one solid came with, which the stitch did not bring together. Faces
    /// that lie on each other over an area cross; in a line or a point they only touch.
    pub(super) fn crossed(
        &self,
        body: &Brep,
        sets: &BTreeSet<FaceId>,
        gone: &[FaceId],
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Option<StitchError>, StitchError> {
        let gone: BTreeSet<FaceId> = gone.iter().copied().collect();
        let mut pairs = BTreeSet::new();
        for &a in sets.difference(&gone) {
            let f = body.face(a).ok_or_else(lost)?;
            let bx = f.bounding_box().ok_or_else(|| self.face_query(a))?;
            let own = (!is_sheet(&self.draft, a)?).then(|| self.name_face(a).0);
            for b in body.faces_meeting(bx).map(scx_brep::Face::id) {
                budget.charge(1)?;
                if a == b || gone.contains(&b) {
                    continue;
                }
                if own.is_some_and(|own| own == self.name_face(b).0) && !is_sheet(&self.draft, b)? {
                    continue;
                }
                pairs.insert((a.min(b), a.max(b)));
            }
        }
        let pairs: Vec<_> = pairs.into_iter().collect();
        let (found, open) =
            scx_check::faces_cross_pairs(body, &pairs, budget, cx.stop).map_err(|e| match e {
                CheckError::Exhausted { limit } => StitchError::Exhausted { limit },
                CheckError::Cancelled => StitchError::Cancelled,
                _ => lost(),
            })?;
        // the sheet's face of the two, for the solid's stood before it
        let named = |a: FaceId, b: FaceId| -> Result<_, StitchError> {
            let at = if is_sheet(&self.draft, a)? { a } else { b };
            let (operand, face) = self.name_face(at);
            Ok((operand, Entity::Face(face)))
        };
        for f in &found {
            if let Finding::FacesCross { a, b, .. } = *f {
                let (operand, at) = named(a, b)?;
                return Ok(Some(not_solid(operand, at, SolidFault::Crossing)));
            }
        }
        let Some(open) = open.first() else {
            return Ok(None);
        };
        let (operand, at) = match *open {
            Undecided::FacesCross { a, b, .. }
            | Undecided::SsiRefused { a, b, .. }
            | Undecided::FacesTangent { a, b, .. } => named(a, b)?,
            // the pairs' test leaves nothing else open
            _ => return Err(lost()),
        };
        Ok(Some(StitchError::Unsupported(StitchUnsupported::Nesting {
            operand,
            at,
            why: NestingPending::Touching,
        })))
    }
}
