// Written for solidcorex. Apache-2.0.
//! A ball's net taken for its sphere with its rounded poles made points (rows `PF7505`, `PF8809`):
//! what a caller asks that puts such a face on the sphere and says it repaired the net.

use scx_brep::op::{Mm, Warning, WarningKind};
use scx_brep::{EdgeShape, Entity, Face, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Recognized, Surface, SurfaceError};

/// A net taken for the sphere it is with its rounded poles made points ([`repaired`]), mm.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Repair {
    /// How far at most that moved the net.
    pub by: f64,
    /// How far at most the sphere is from the stored net, `by` included.
    pub within: f64,
}

impl Repair {
    /// What an operation says of `face`, put on its sphere so ([`WarningKind::PolesMadePoints`]).
    #[must_use]
    pub const fn warning(self, face: FaceId) -> Warning {
        Warning {
            entity: Entity::Face(face),
            kind: WarningKind::PolesMadePoints {
                by: Mm::new(self.by),
                within: Mm::new(self.within),
            },
        }
    }
}

/// Whether the net of `f` may be put on the sphere `r` names though its side is owed beside a pole
/// ([`Owed::RoundedPole`] alone, row `PF7505`): with its rounded poles made points it is proved to take the
/// sphere's side over all of `over` ([`scx_surface::repaired_side`]), the sphere is within `acc` of the net and
/// that repair together, and each pole over `over` is a collapsed edge of the face, the face having no other.
/// `r` is of the net over `over` or more. The net's own debt stands; the edit that takes it says the net
/// was repaired ([`Repair`]). `None` where any of it is not so.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] and [`SurfaceError::Stopped`]; nothing else.
pub fn repaired(
    f: Face<'_>,
    r: &Recognized,
    over: &Extent2d,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Repair>, SurfaceError> {
    if r.owed != [Owed::RoundedPole] || !matches!(r.surface, Surface::Sphere(_)) {
        return Ok(None);
    }
    let side = match scx_surface::repaired_side(&r.surface, f.surface(), over, budget, stop) {
        Ok(Some(side)) => side,
        Err(e @ (SurfaceError::Exhausted(_) | SurfaceError::Stopped)) => return Err(e),
        Ok(None) | Err(_) => return Ok(None),
    };
    let tol = acc.length().mm();
    let ends: Vec<Point3> = collapsed(f).collect();
    let poles: Vec<Point3> = side.poles.iter().map(|p| p.point).collect();
    let near = |a: &Point3, on: &[Point3]| on.iter().any(|b| (*a - *b).length() <= tol);
    let within = (r.deviation.mm() + side.by.mm()).next_up();
    let holds = !side.opposed
        && within <= tol
        && ends.len() == poles.len()
        && ends.iter().all(|p| near(p, &poles))
        && poles.iter().all(|p| near(p, &ends));
    Ok(holds.then_some(Repair {
        by: side.by.mm(),
        within,
    }))
}

/// Whether every pole of `f` (its collapsed edges) is within `tol` of a pole of the sphere `s`; `true`
/// for any other surface.
#[must_use]
pub fn poles_stay(f: Face<'_>, s: &Surface, tol: f64) -> bool {
    let Surface::Sphere(b) = s else {
        return true;
    };
    let (o, z) = (
        b.frame().origin(),
        Vec3::from(b.frame().z()) * b.radius().mm(),
    );
    collapsed(f).all(|p| {
        let d = p - o;
        (d - z).length().min((d + z).length()) <= tol
    })
}

/// Where the collapsed edges of `f` are.
fn collapsed(f: Face<'_>) -> impl Iterator<Item = Point3> + '_ {
    f.uses()
        .map(scx_brep::Use::edge)
        .filter(|e| matches!(e.shape(), EdgeShape::Collapsed))
        .map(|e| e.start().point())
}
