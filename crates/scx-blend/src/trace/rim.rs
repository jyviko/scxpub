// Written for solidcorex. Apache-2.0.
//! The spine of a chamfer held from its edge ([`scx_surface::blend::Size::Chords`]): the curve
//! the edge's two faces meet in ([`scx_surface::blend::rim`], row `PF5548`), not the curve
//! fitted to it that the edge carries.
//!
//! Which of the two defines an edge is read from its faces, before anything is solved
//! ([`crate::wedge::keeps_side`]): where they are proved to cross at a fold all along it, their
//! own meeting; where the crease closes at an end the faces are tangent there and share no
//! direction, and the edge's curve is all there is; so it is where the proof settles neither. On an edge whose faces cross, a meeting not
//! solved, or further from the edge than the edge's own accuracy, is an error: the edge's curve
//! does not stand in for it.
//!
//! The meeting is measured between the places it is written at, not bounded, in every mode
//! (`Owed::RimBetween`, on every face built from a run that reads one, [`super::Run::rim`]). What
//! runs on it proves nothing by it: a run on a bending face is sampled as it is
//! (`Owed::ChamferAlong`), and the finished sheet is asked on its own points whether it turns back.

use scx_brep::{Brep, EdgeId, EdgeMeeting, MeetingOff};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_surface::blend::{RimError, RimOff, rim};

use crate::TraceError;

/// The part of the tolerance the rim's own errors may move a foot by.
const SHARE: f64 = 0.125;

/// The curve the faces of edge `e` meet in, on the edge's parameter, for a chamfer of depth up
/// to `depth` (mm); `None` where `curve`, the edge's own over `over`, defines it: a line, a
/// circle or another closed form, or an edge whose crease closes at an end.
///
/// The curvature is aimed at so that a foot at `depth`, whose rate along the rim it is off by
/// `depth` times as much, is moved by no more than [`SHARE`] of the tolerance over the whole
/// edge; the direction, so that the section's turn moves no foot by more than that.
///
/// Kept on `body` for the next that asks ([`Brep::edge_meeting`]): an edge's rim is read by its
/// own run, by its neighbours' past their joints, by each plan of the blend and by the judges of
/// its cuts.
///
/// # Errors
///
/// [`TraceError::Rim`]; as [`crate::wedge::keeps_side`]; the budget's and the stop's.
#[allow(clippy::too_many_arguments)]
pub(super) fn held(
    body: &Brep,
    e: EdgeId,
    curve: &Curve,
    [ta, tb]: [f64; 2],
    depth: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Curve>, TraceError> {
    if let Some(kept) = body.edge_meeting(e, [ta, tb], depth) {
        stop.check().map_err(|_| TraceError::Stopped)?;
        budget.charge(kept.work)?;
        return Ok(kept.curve.clone());
    }
    let before = budget.used();
    let (rim, off) = written(body, e, curve, [ta, tb], depth, budget, stop)?;
    body.keep_edge_meeting(
        e,
        EdgeMeeting {
            over: [ta, tb],
            depth,
            curve: rim.clone(),
            off,
            work: budget.used() - before,
        },
    );
    Ok(rim)
}

/// [`held`], written anew, and how far it was measured from the faces' own meeting.
fn written(
    body: &Brep,
    e: EdgeId,
    curve: &Curve,
    [ta, tb]: [f64; 2],
    depth: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Option<Curve>, Option<MeetingOff>), TraceError> {
    let Curve::Nurbs(own) = curve else {
        return Ok((None, None));
    };
    let closes = match crate::wedge::keeps_side(body, e, budget, stop) {
        // not settled either way: no crossing is proved, so the edge's curve is the spine
        // (row PF1992; its run owes the wedge, `Owed::WedgeKept`)
        Err(TraceError::LeavesWedge { turns: false, .. }) => true,
        closes => closes?,
    };
    if closes {
        return Ok((None, None));
    }
    let Some(over) = Extent1d::new(ta, tb) else {
        return Ok((None, None));
    };
    let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
    let within = crate::chain::accuracy(body, edge);
    let share = SHARE * body.resolution().approx().mm();
    // no shorter than the run: the length of the control polygon
    let long = own
        .points()
        .windows(2)
        .map(|w| match w {
            [[ax, ay, az], [bx, by, bz]] => {
                scx_num::fmath::hypot(scx_num::fmath::hypot(bx - ax, by - ay), bz - az)
            }
            _ => 0.0,
        })
        .sum::<f64>();
    let aim = RimOff {
        off: share,
        turn: share / depth,
        bend: share / (depth * long),
    };
    let made = crate::wedge::Sides::of(body, e)?
        .meeting(|faces| rim(faces, own, over, aim, budget, stop))
        .map_err(|cause| match cause {
            RimError::Exhausted(e) => TraceError::Exhausted(e),
            RimError::Stopped => TraceError::Stopped,
            cause => TraceError::Rim { edge: e, cause },
        })?;
    // the branch found is the edge: within its accuracy of it, with the aim's own part
    if !(made.moved <= within + share) {
        return Err(TraceError::Rim {
            edge: e,
            cause: RimError::Strays { by: made.moved },
        });
    }
    let RimOff { off, turn, bend } = made.off;
    let off = MeetingOff {
        distance: off,
        turn,
        bend,
        missed: made.missed,
    };
    Ok((Some(Curve::Nurbs(made.curve)), Some(off)))
}
