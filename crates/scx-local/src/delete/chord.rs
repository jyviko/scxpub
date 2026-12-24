// Written for solidcorex. Apache-2.0.
//! Faces the heal of a straight round never reaches (row PF7800, pin #37215): a sheet's bend has a
//! round on each side, their boxes one inside the other, and one of them is deleted.
//!
//! A cylinder round between two planes tangent to it heals to the two planes' meeting line. All
//! the heal adds lies on those two planes and on the planes its ends stand on, between the
//! round's arc and that line: outside the round's cylinder, and past the plane through its two
//! rails. So a face strictly inside the cylinder, or strictly on the near side of the rails'
//! plane, is clear of it.

use scx_brep::{Brep, EdgeShape, Face, FaceId};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::held::Held;

/// How far a unit direction may lean on the round's axis and still run square to it: the
/// rounding of a unit vector's components.
const SQUARE: f64 = 1e-12;

/// What bounds the heal of one deleted round.
struct Fill {
    /// The round's axis.
    origin: Point3,
    axis: Vec3,
    radius: f64,
    /// Unit, square to the axis, from it towards the edge the heal makes.
    out: Vec3,
    /// The rails' plane: this far along `out` from the axis.
    rails: f64,
}

impl Fill {
    /// The heal's bounds where the deleted face `g` is such a round, else `None`.
    fn of(body: &Brep, g: FaceId, gone: &[FaceId], tol: f64) -> Option<Self> {
        let face = body.face(g)?;
        let Surface::Cylinder(c) = face.surface() else {
            return None;
        };
        let (origin, axis, radius) = (c.frame().origin(), c.frame().z().as_vec(), c.radius().mm());
        let mut sides: Vec<Vec3> = Vec::new();
        let mut across = Vec::new();
        for u in face.uses() {
            let e = u.edge();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            for n in e.fins().map(|x| x.face).filter(|&n| n != g) {
                let Surface::Plane(p) = body.face(n)?.surface() else {
                    return None;
                };
                if gone.contains(&n) {
                    return None;
                }
                let normal = p.frame().z().as_vec();
                if normal.dot(axis).abs() > SQUARE {
                    across.push(curve.point(interval.mid()));
                    continue;
                }
                let off = (p.frame().origin() - origin).dot(normal);
                if (off.abs() - radius).abs() > tol {
                    return None;
                }
                let side = if off > 0.0 { normal } else { -normal };
                if sides.iter().all(|s| (*s - side).length() > SQUARE) {
                    sides.push(side);
                }
            }
        }
        let &[a, b] = sides.as_slice() else {
            return None;
        };
        let out = (a + b).normalized()?.as_vec();
        let rails = radius * a.dot(out);
        // the face is the arc towards that edge, not the rest of the cylinder
        let near = across.iter().all(|p| (*p - origin).dot(out) > rails);
        (rails > tol && near && !across.is_empty()).then_some(Self {
            origin,
            axis,
            radius,
            out,
            rails,
        })
    }

    /// Whether `face`, held by the box with `corners`, is clear of the heal.
    fn clears(&self, face: Face<'_>, corners: &[Point3], tol: f64) -> bool {
        let off = |p: Point3| {
            let w = p - self.origin;
            (w - self.axis * w.dot(self.axis)).length()
        };
        let inside = match face.surface() {
            Surface::Cylinder(c) if c.frame().z().as_vec().cross(self.axis).length() <= SQUARE => {
                off(c.frame().origin()) + c.radius().mm() < self.radius - tol
            }
            _ => corners.iter().all(|p| off(*p) < self.radius - tol),
        };
        inside
            || corners
                .iter()
                .all(|p| (*p - self.origin).dot(self.out) < self.rails - tol)
    }
}

/// Of `near`, the faces clear of all that healing over the deleted faces `faces` adds, where each
/// of those is a straight round between planes (module docs); none otherwise.
pub(super) fn clear_of_rounds(
    body: &Brep,
    near: &[FaceId],
    faces: &[FaceId],
    held: Held,
    zone: f64,
    tol: f64,
) -> Vec<FaceId> {
    if near.is_empty() {
        return Vec::new();
    }
    let fills: Option<Vec<Fill>> = faces
        .iter()
        .map(|&g| Fill::of(body, g, faces, tol))
        .collect();
    let Some(fills) = fills else {
        return Vec::new();
    };
    let clear = |f: FaceId| {
        let face = body.face(f)?;
        let corners = held.corners(&held.face(face, zone)?);
        Some(fills.iter().all(|x| x.clears(face, &corners, tol)))
    };
    near.iter()
        .copied()
        .filter(|&f| clear(f) == Some(true))
        .collect()
}
