// Written for solidcorex. Apache-2.0.
//! The side of a round's edge on which a tangent wall, moved in, meets the round (row `PF7800`,
//! solidcore #37586).
//!
//! A plane tangent to a cylinder or a cone along a ruling, moved in parallel to itself, meets it
//! again on both sides of that ruling: in two rulings of a cylinder, in the two arms of a
//! parabola on a cone (a rolling ball round whose radius grows evenly along its edge). The round
//! stands on one side only, so its wall runs on to that one, whichever crossing is nearer the
//! old corner. On a cylinder cut square the two are as near as each other. On a cone they are
//! not: the section across it is an ellipse, and the wall's end moves along the ruling too.

use scx_brep::{EdgeShape, FaceId, UseGeom, VertexId};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::flip::plane;
use super::{SIDES, Work};

impl Work<'_, '_> {
    /// For each ruling at the vertex `v` between a cylinder or cone that keeps its surface and a
    /// plane tangent to it there, moved parallel to itself: the direction into the round's
    /// face, square to the ruling.
    pub(super) fn into_rounds(&self, v: VertexId) -> Vec<Vec3> {
        let Some(vx) = self.body.vertex(v) else {
            return Vec::new();
        };
        vx.edges()
            .filter_map(|e| {
                let fins: Vec<FaceId> = e.fins().map(|fin| fin.face).collect();
                let &[a, b] = fins.as_slice() else {
                    return None;
                };
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return None;
                };
                let run = curve.as_line().map(|l| {
                    let ends: [Point3; 2] = [l.point(interval.min()), l.point(interval.max())];
                    ends[1] - ends[0]
                })?;
                [(a, b), (b, a)]
                    .into_iter()
                    .find_map(|(round, wall)| self.into_round(round, wall, (e.id(), run)))
            })
            .collect()
    }

    /// [`Self::into_rounds`] for one ruling, `run` from end to end.
    fn into_round(
        &self,
        round: FaceId,
        wall: FaceId,
        (edge, run): (scx_brep::EdgeId, Vec3),
    ) -> Option<Vec3> {
        let after = self.new.get(&wall).and_then(plane)?.1.normalized()?;
        let before = plane(self.body.face(wall)?.surface())?.1.normalized()?;
        let reach = run.length();
        if self.new.contains_key(&round) || before.cross(*after).length() * reach > self.tol {
            return None;
        }
        let face = self.body.face(round)?;
        let s = face.surface();
        if !matches!(s, Surface::Cylinder(_) | Surface::Cone(_)) {
            return None;
        }
        let u = face.uses().find(|u| u.edge().id() == edge)?;
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            return None;
        };
        // The face is on the left of a forward use, seen from the surface's front.
        let along = curve.jet::<1>(interval.mid(), Approach::Above).d[0];
        let left = u.sense().sign();
        let j = s.jet::<1>(curve.point(interval.mid()), SIDES);
        let into = (j.get(1, 0)? * -along.y + j.get(0, 1)? * along.x) * left;
        let along = run.normalized()?;
        let into = (into - *along * into.dot(*along)).normalized()?;
        // tangent there: the plane holds the direction round the round
        (into.dot(*before).abs() * reach <= self.tol).then_some(*into)
    }
}
