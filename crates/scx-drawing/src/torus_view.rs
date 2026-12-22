// Written for solidcorex. Apache-2.0.
//! A torus as a drawing view shows it (PF5075, research 107 slice S9; SolidCraft's
//! `cad_geom::torus_view`): where its tube reads its radius true, and where it reaches farthest.
//!
//! Seen square to its axis, a torus shows its tube as a circle on each side of the axis: the
//! view's plane through the axis cuts the ring there, and each cut is a circle of the tube's
//! radius flat on the view. Any other view shows the tube as no circle.
//!
//! | SolidCraft (`cad_geom::torus_view`) | here |
//! |---|---|
//! | `tube_centres`, `tangents_along`, `same_torus` of loose numbers | [`TorusShape`]'s methods |
//! | `NoTubeCircle::Leans`, `NoTubeCircle::NoDirection` | `None`; a direction is a [`UnitVec3`] |
//! | `circle_point` | [`circle_point`] |

use scx_num::fmath;
use scx_num::vector3d::{Point3, UnitVec3};

/// A torus by its numbers. Not `scx_surface`'s torus, which is a ring or a horn: a dimension also
/// reads a face whose tube is wider than its ring (a turned barrel's side) or is about the ring
/// point across the axis (a lemon's, its `major` below 0).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TorusShape {
    /// The ring's centre.
    pub centre: Point3,
    /// Its axis, either way round.
    pub axis: UnitVec3,
    /// The ring's radius.
    pub major: f64,
    /// The tube's radius.
    pub minor: f64,
}

/// A point of a torus whose tangent plane is square to a direction.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Reach {
    /// How far along the direction it is from the torus's centre.
    pub along: f64,
    /// The point.
    pub at: Point3,
}

impl TorusShape {
    /// The centres of the two circles its tube shows on a view with `normal`: first the one
    /// `normal x axis` points to. `None` for a view that is not square to the axis, to a sine
    /// of `lean`: the tube shows as no circle there.
    #[must_use]
    pub fn tube_centres(&self, normal: UnitVec3, lean: f64) -> Option<[Point3; 2]> {
        if !is_square(normal, self.axis, lean) {
            return None;
        }
        let side = *normal.cross(*self.axis).normalized()? * self.major;
        Some([self.centre + side, self.centre - side])
    }

    /// The four points whose tangent planes are square to `way`, a direction square to the axis
    /// (to a sine of `lean`, `None` past it), the farthest along it first. They are on the plane
    /// through the axis and `way`, where a line square to `way` touches one of the tube's two
    /// circles: at `major + minor`, `major - minor` and the two opposite. The farthest that is on
    /// a face of the torus is where that face reaches farthest, unless an edge of it does.
    #[must_use]
    pub fn tangents_along(&self, way: UnitVec3, lean: f64) -> Option<[Reach; 4]> {
        if !is_square(way, self.axis, lean) {
            return None;
        }
        // Square to the axis exactly, so the points are on the torus.
        let way = (*way - *self.axis * way.dot(*self.axis)).normalized()?;
        let (outer, inner) = (self.major + self.minor, self.major - self.minor);
        let mut along = [outer, inner, -inner, -outer];
        along.sort_by(|a, b| b.total_cmp(a));
        Some(along.map(|along| Reach {
            along,
            at: self.centre + *way * along,
        }))
    }

    /// Whether `other` is this torus: centres and radii within `tol`, and axes, which read
    /// either way, with a cosine above `same_way`.
    #[must_use]
    pub fn is_same(&self, other: &Self, tol: f64, same_way: f64) -> bool {
        self.centre.distance(other.centre) < tol
            && self.axis.dot(*other.axis).abs() > same_way
            && (self.major - other.major).abs() < tol
            && (self.minor - other.minor).abs() < tol
    }
}

/// Whether two directions are square to a sine of `lean`; never to one that is not a number.
fn is_square(a: UnitVec3, b: UnitVec3, lean: f64) -> bool {
    a.dot(*b).abs() <= lean
}

/// The point at `angle` radians, from `x` towards `y`, on the circle of `radius` about `centre`
/// that lies flat on a view with the paper axes `x` and `y`.
#[must_use]
pub fn circle_point(centre: Point3, x: UnitVec3, y: UnitVec3, radius: f64, angle: f64) -> Point3 {
    let (sin, cos) = fmath::sin_cos(angle);
    centre + (*x * cos + *y * sin) * radius
}
