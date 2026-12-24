// Written for solidcorex. Apache-2.0.

//! What the ring route reads a body's net faces as (rows `PF6508`, `PF6451`).
//!
//! A ball or a plane written as a rational net is that ball or plane, and the rounds of its rims
//! are decided and measured from the same numbers. A [`Nets`] holds those readings, each proved
//! over the whole face within the approximation tolerance by [`scx_surface::recognize`]'s
//! certificate. Nothing is taken from samples, and nothing of the body is changed: the Booleans
//! meet the nets themselves and the result keeps them, so this is no geometry promotion (row
//! `PF6194`) and does not ask that setting. A face not proved has no entry, and is what it is
//! written as.

use std::collections::BTreeMap;

use scx_brep::{Brep, EdgeId, Face, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_surface::Surface;

use crate::flat::{Halt, proved_plane_or_ball};

/// The readings of a body's net faces (module docs). The empty one reads every face as it is
/// written.
#[derive(Default)]
pub(crate) struct Nets(BTreeMap<FaceId, Surface>);

impl Nets {
    /// Reads `face` as the plane or the sphere it is proved to be within `tol`, where it is a net.
    ///
    /// # Errors
    ///
    /// [`Halt`] where the budget runs out or the call is stopped.
    ///
    /// perf: at most one recognition a net face, on a plan of ball rims only.
    pub(crate) fn read(
        &mut self,
        body: &Brep,
        face: FaceId,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Halt> {
        let net = matches!(body.face(face).map(Face::surface), Some(Surface::Nurbs(_)));
        if net
            && !self.0.contains_key(&face)
            && let Some(s) = proved_plane_or_ball(body, face, tol, budget, stop)?
        {
            self.0.insert(face, s);
        }
        Ok(())
    }

    /// Reads the net faces beside `edges`.
    ///
    /// # Errors
    ///
    /// [`Nets::read`]'s.
    pub(crate) fn read_beside(
        &mut self,
        body: &Brep,
        edges: impl IntoIterator<Item = EdgeId>,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Halt> {
        for e in edges.into_iter().filter_map(|e| body.edge(e)) {
            for f in e.fins() {
                self.read(body, f.face, tol, budget, stop)?;
            }
        }
        Ok(())
    }

    /// The surface `face` is read as: its reading, or its own.
    pub(crate) fn surface<'s>(&'s self, body: &'s Brep, face: FaceId) -> Option<&'s Surface> {
        self.of(face).or_else(|| body.face(face).map(Face::surface))
    }

    /// The plane or sphere a net `face` is read as.
    pub(crate) fn of(&self, face: FaceId) -> Option<&Surface> {
        self.0.get(&face)
    }
}
