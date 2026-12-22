// Written for solidcorex. Apache-2.0.
// Ported from SolidCraft's `cad_geom::placed_copy` at the pin 784a872481 (PF5078, research 107 S12).
//! [`is_placed_copy`]: whether one display mesh is another moved by a placement, so a saved
//! picture may keep a part placed many times once. Nothing about a model is decided by it.

use scx_num::extent3d::Extent3d;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

/// How far a moved vertex may lie from the copy's, per coordinate, as a fraction of the copy's
/// largest side (of one millimetre for a smaller one): far above the rounding of a placement, far
/// below anything a picture shows.
pub const PLACED_COPY_TOLERANCE: f64 = 1e-6;

/// How far a turned shading normal may lie from the copy's, per coordinate: normals have length
/// one, whatever the mesh's size.
pub const PLACED_COPY_NORMAL_TOLERANCE: f64 = 1e-6;

/// A mesh as it is drawn: vertices, their shading normals (or none), and triangles by index.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DrawnMesh<'a> {
    /// The vertices.
    pub positions: &'a [Point3],
    /// A unit normal a vertex, or none at all.
    pub normals: &'a [Vec3],
    /// The triangles.
    pub triangles: &'a [[u32; 3]],
}

/// Whether `copy` is `of` moved by `placement`: the same triangles over as many vertices, every
/// vertex of `of` moved within [`PLACED_COPY_TOLERANCE`] of the copy's own, and every normal of
/// `of` under the placement's linear part within [`PLACED_COPY_NORMAL_TOLERANCE`] of the copy's,
/// so the copy is shaded as its own mesh is. The vertex tolerance follows the copy's size, not
/// where it lies: of its largest extent, or of 1 mm where that is less. A mesh with no vertices, or with a number that is not finite, is no copy.
#[must_use]
pub fn is_placed_copy(of: &DrawnMesh<'_>, copy: &DrawnMesh<'_>, placement: &Affine) -> bool {
    if of.positions.len() != copy.positions.len()
        || of.normals.len() != copy.normals.len()
        || of.triangles != copy.triangles
    {
        return false;
    }
    let Some(extent) = Extent3d::hull(copy.positions.iter().copied()) else {
        return false;
    };
    let size = extent.size().max_dimension();
    let tolerance = PLACED_COPY_TOLERANCE * size.max(1.0);
    // A difference with a number that is not finite is not within any tolerance.
    let near = |gap: Vec3, tolerance: f64| gap.to_array().iter().all(|d| d.abs() <= tolerance);
    let moved = |(a, b): (&Point3, &Point3)| near(placement.apply(*a) - *b, tolerance);
    let turned =
        |(a, b): (&Vec3, &Vec3)| near(placement.apply_vec(*a) - *b, PLACED_COPY_NORMAL_TOLERANCE);
    size.is_finite()
        && of.positions.iter().zip(copy.positions).all(moved)
        && of.normals.iter().zip(copy.normals).all(turned)
}
