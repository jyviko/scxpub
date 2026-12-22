// Written for solidcorex. Apache-2.0.
//! A planar NURBS face that folds over itself (rows `PF3003`, `PF6936`): [`run`] lists each
//! face whose surface turns both ways inside its trims as [`Finding::FaceFolds`].
//!
//! The pin has no counterpart: it accepts a planar spline face that folds (its plane edit
//! builds one, the dart of row `PF2987`'s review), and no test of `AssertValid` sees it. A
//! face's region must be one sheet; a fold covers part of it twice.
//!
//! **The faces asked.** Every face on a [`Surface::Nurbs`] with clamped knots and positive
//! weights whose net lies within a slab thinner than the body's zone, whatever its trims: a net
//! may fold outside its face (`PF2850`), and the part cut away does not count. A curved face is
//! not asked: its normal has no one side to be compared with.
//!
//! **The test** is [`NurbsSurface::planar_fold`]: both orientations proved inside the trims,
//! each over a disc wider than the zone. A fold that turns back by less is no fold here, as
//! points closer than the zone are one point. A face the search cannot settle is
//! [`Undecided::FaceFolds`].
//!
//! The work charged is each net's size, and the pieces the search examines.
//!
//! [`NurbsSurface::planar_fold`]: scx_nurbs_surface::NurbsSurface::planar_fold

use scx_brep::{Brep, UvSide};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_nurbs_surface::{NurbsSurfaceError, PlanarFold, TrimSide};
use scx_surface::Surface;

use crate::error::CheckError;
use crate::findings::{Finding, Undecided};

/// The faces proved to fold, and those not settled.
#[derive(Default)]
pub(crate) struct Folds {
    pub(crate) list: Vec<Finding>,
    pub(crate) undecided: Vec<Undecided>,
}

/// The faces of `body` that fold over themselves.
pub(crate) fn run(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<Folds, CheckError> {
    let zone = body.resolution().zone().mm();
    let exhausted = |e: Exhausted| CheckError::Exhausted { limit: e.limit };
    let mut out = Folds::default();
    for face in body.faces() {
        let Surface::Nurbs(net) = face.surface() else {
            continue;
        };
        stop.check().map_err(|_| CheckError::Cancelled)?;
        budget
            .charge(net.points().points().len() as u64)
            .map_err(exhausted)?;
        let mut cells = face.cell_sides();
        let mut side = |cell| match cells.side_of(cell) {
            Some(UvSide::Inside) => TrimSide::Inside,
            Some(UvSide::Outside) => TrimSide::Outside,
            Some(UvSide::Near) | None => TrimSide::Near,
        };
        let face = face.id();
        match net.planar_fold(zone, &mut side, stop) {
            Ok((fold, pieces)) => {
                budget.charge(pieces as u64).map_err(exhausted)?;
                match fold {
                    PlanarFold::NotPlanar | PlanarFold::Unfolded => {}
                    PlanarFold::Folds(at) => out.list.push(Finding::FaceFolds { face, at }),
                    PlanarFold::Undecided => out.undecided.push(Undecided::FaceFolds { face }),
                }
            }
            Err(NurbsSurfaceError::Stopped(_)) => return Err(CheckError::Cancelled),
            Err(_) => out.undecided.push(Undecided::FaceFolds { face }),
        }
    }
    Ok(out)
}
