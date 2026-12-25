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
//!
//! A plane that crosses the round there meets it in a second ruling already, and runs on from its
//! own: such a cut keeps the ordinary order. The two are told apart by how deep the plane stands in
//! the round between those rulings ([`touches`]), never by how long they are.
//!
//! The old edge may stand beside the line the plane touches the round along (row `PF8594`: a
//! conic corner a hair off a circle, held as the cylinder that touches both its sides 2.4e-5 past
//! its ends). By the tolerance the plane is tangent all the same, and of its two crossings once
//! moved in the one off the round can be the nearer.

use scx_brep::{EdgeId, EdgeShape, FaceId, UseGeom, VertexId};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::flip::plane;
use super::{SIDES, Work};

/// The way into a round's face from its ruling with a tangent wall that moves in.
#[derive(Debug, Clone, Copy)]
pub(super) struct Into {
    /// The ruling.
    pub(super) edge: EdgeId,
    /// The wall that moves.
    pub(super) wall: FaceId,
    /// Into the round's face, square to the ruling.
    pub(super) way: Vec3,
}

/// Whether a plane along the rulings of a round of radius `bend`, at the angle of sine `turn` to its
/// tangent plane at one of them, touches the round there by the tolerance: between that ruling and
/// its other one it stands no deeper than `tol` in the round, `bend (1 - cos)`.
pub(super) fn touches(bend: f64, turn: f64, tol: f64) -> bool {
    let sin2 = turn * turn;
    sin2 <= 1.0 && bend * sin2 / (1.0 + sqrt(1.0 - sin2)) <= tol
}

impl Work<'_, '_> {
    /// For each ruling at the vertex `v` between a cylinder or cone that keeps its surface and a
    /// plane tangent to it there, moved parallel to itself: the way into the round's
    /// face.
    pub(super) fn round_sides(&self, v: VertexId) -> Vec<Into> {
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
                let ends = curve
                    .as_line()
                    .map(|l| [interval.min(), interval.max()].map(|t| l.point(t)))?;
                [(a, b), (b, a)].into_iter().find_map(|(round, wall)| {
                    let way = self.round_side(round, wall, (e.id(), ends))?;
                    Some(Into {
                        edge: e.id(),
                        wall,
                        way,
                    })
                })
            })
            .collect()
    }

    /// [`Self::round_sides`] for one ruling between its `ends`.
    fn round_side(
        &self,
        round: FaceId,
        wall: FaceId,
        (edge, ends): (EdgeId, [Point3; 2]),
    ) -> Option<Vec3> {
        let after = self.new.get(&wall).and_then(plane)?.1.normalized()?;
        let before = plane(self.body.face(wall)?.surface())?.1.normalized()?;
        if self.new.contains_key(&round) || !super::same_direction(*before, *after) {
            return None;
        }
        let face = self.body.face(round)?;
        let s = face.surface();
        // the radius of the section across the ruling, a cone's at its wide end
        let bend = match s {
            Surface::Cylinder(c) => c.radius().mm(),
            Surface::Cone(c) => {
                let (o, axis) = (c.frame().origin(), c.frame().z().as_vec());
                let off = ends.map(|p| (p - o).cross(axis).length());
                off[0].max(off[1]) / fmath::cos(c.half_angle())
            }
            _ => return None,
        };
        let u = face.uses().find(|u| u.edge().id() == edge)?;
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            return None;
        };
        // The face is on the left of a forward use, seen from the surface's front.
        let along = curve.jet::<1>(interval.mid(), Approach::Above).d[0];
        let left = u.sense().sign();
        let j = s.jet::<1>(curve.point(interval.mid()), SIDES);
        let into = (j.get(1, 0)? * -along.y + j.get(0, 1)? * along.x) * left;
        let along = (ends[1] - ends[0]).normalized()?;
        let into = (into - *along * into.dot(*along)).normalized()?;
        touches(bend, into.dot(*before), self.tol).then_some(*into)
    }
}
