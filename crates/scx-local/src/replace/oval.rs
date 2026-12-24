// Written for solidcorex. Apache-2.0.
//! An open net read as a round: the cylinder it is, or the one an elliptic cylinder is drawn out
//! to (row `PF7671`).
//!
//! An elliptic cylinder stretched along its short axis until the two are equal is a cylinder, and
//! what [`super::across`] asks of a round is told by it there: a stretch takes planes to planes, a
//! tangent plane to one tangent along the same ruling, and leaves the order round the axis and
//! the heights along it alone. Only a square end has to be placed before it is stretched, as the
//! stretch keeps no right angle, and a distance is no longer than it reads: nothing is
//! drawn together.
//!
//! The stretch is a guess: the conic through five points of the net's section across the ruling. What
//! proves it is the stretched net, every point of which [`recognize_kinds`] must hold within the
//! zone of one cylinder; the net itself is then as near to the ellipse.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{atan2, cos, sin};
use scx_num::math::Affine;
use scx_num::matrix::Matrix;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_surface::{Cylinder, RecognizeKinds, Surface, SurfaceError, recognize_kinds};

/// An open net proved a round.
#[derive(Debug, Clone)]
pub(crate) struct OpenRound {
    /// The cylinder it is, once stretched where it is elliptic.
    pub(crate) cylinder: Cylinder,
    /// The stretch, where it is elliptic.
    pub(crate) oval: Option<Box<Oval>>,
}

/// The stretch that makes an elliptic cylinder round.
#[derive(Debug, Clone)]
pub(crate) struct Oval {
    /// The stretch, along the ellipse's short axis about its centre.
    map: Affine,
    /// What it does to a plane's normal, up to its length.
    normals: Affine,
    /// The most it draws a length out.
    pub(crate) widest: f64,
    /// The net, stretched, at its own parameters.
    pub(crate) net: Surface,
}

impl Oval {
    /// Where the stretch takes `p`.
    pub(crate) fn point(&self, p: Point3) -> Point3 {
        self.map.apply(p)
    }

    /// The plane through a point with a normal, stretched.
    pub(crate) fn plane(&self, (at, n): (Point3, Vec3)) -> (Point3, Vec3) {
        (self.map.apply(at), self.normals.apply_vec(n))
    }

    /// The elliptic round's own tangent plane at its point `p`, `c` the cylinder it is stretched to.
    pub(super) fn tangent(&self, c: &Cylinder, p: Point3) -> Option<(Point3, Vec3)> {
        let (o, z) = (c.frame().origin(), *c.frame().z());
        let q = self.point(p) - o;
        let out = *(q - z * q.dot(z)).normalized()? * c.sense().sign();
        // the stretch is its own transpose
        Some((p, *self.map.apply_vec(out).normalized()?))
    }
}

/// `net` over `over` as a round about `along`, the way a ruling of it runs; `None` where it is not
/// proved one.
pub(super) fn read(
    net: &Surface,
    over: &Extent2d,
    along: Vec3,
    accuracy: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<OpenRound>, SurfaceError> {
    let mut cylinder = |s: &Surface| -> Result<Option<Cylinder>, SurfaceError> {
        let kinds = RecognizeKinds::Cylinder;
        let found = recognize_kinds(s, over, accuracy, kinds, budget, stop)?;
        // What a stated exception left unread is no proof.
        Ok(found
            .filter(|found| found.owed.is_empty())
            .and_then(|found| match found.surface {
                Surface::Cylinder(c) => Some(c),
                _ => None,
            }))
    };
    if let Some(cylinder) = cylinder(net)? {
        let oval = None;
        return Ok(Some(OpenRound { cylinder, oval }));
    }
    let Some((map, normals, widest)) = stretch(net, over, along) else {
        return Ok(None);
    };
    let Ok((net, _)) = net.transformed(&map) else {
        return Ok(None);
    };
    Ok(cylinder(&net)?.map(|cylinder| OpenRound {
        cylinder,
        oval: Some(Box::new(Oval {
            map,
            normals,
            widest,
            net,
        })),
    }))
}

/// The stretch across `along` that makes the ellipse through five points of `net` round, what it
/// does to a normal, and by how much it stretches; `None` where the section is no ellipse.
fn stretch(net: &Surface, over: &Extent2d, along: Vec3) -> Option<(Affine, Affine, f64)> {
    let z = *along.normalized()?;
    let least = [Vec3::X, Vec3::Y, Vec3::Z]
        .into_iter()
        .min_by(|a, b| a.dot(z).abs().total_cmp(&b.dot(z).abs()))?;
    let x = *z.cross(least).normalized()?;
    let y = z.cross(x);
    // Across both parameters at once: one of them goes round, whichever it is.
    let at = [0.1, 0.3, 0.5, 0.7, 0.9].map(|s| net.point(over.evaluate(s, s)));
    let from = at[0];
    let mean = at.iter().fold(Vec3::ZERO, |m, p| m + (*p - from) * 0.2);
    let flat = at.map(|p| {
        let q = p - from - mean;
        [q.dot(x), q.dot(y)]
    });
    let size = flat
        .iter()
        .fold(0.0_f64, |m, [a, b]| m.max(a.abs()).max(b.abs()));
    if !(size > 0.0 && size.is_finite()) {
        return None;
    }
    // a x^2 + b x y + c y^2 + d x + e y = 1: the mean of points of an arc is not on it.
    let rows = flat
        .iter()
        .map(|[p, q]| [p / size, q / size])
        .flat_map(|[p, q]| [p * p, p * q, q * q, p, q])
        .collect();
    let rows = Matrix::from_row_major(5, 5, rows).ok()?;
    let conic = rows.solve_linear_system(&[1.0; 5]).ok()?.x;
    let [a, b, c, d, e] = conic[..] else {
        return None;
    };
    let det = 4.0 * a * c - b * b;
    if !(det > 0.0 && det.is_finite()) {
        return None;
    }
    let [m, n] = [(b * e - 2.0 * c * d) / det, (b * d - 2.0 * a * e) / det];
    let level = 1.0 + a * m * m + b * m * n + c * n * n;
    let [a, b, c] = [a, b, c].map(|q| q / level);
    let (half, off) = (0.5 * (a + c), 0.5 * (a - c));
    let spread = sqrt(off * off + 0.25 * b * b);
    // One over the squares of the two half axes, the long one's first.
    let (long, short) = (half - spread, half + spread);
    if !(long > 0.0 && short.is_finite()) {
        return None;
    }
    let widest = sqrt(short / long);
    let turn = 0.5 * atan2(b, a - c);
    let axis = x * cos(turn) + y * sin(turn);
    let o = from + mean + (x * m + y * n) * size;
    let by = |k: f64, at: Point3| {
        let of = |v: Vec3| v + axis * ((k - 1.0) * axis.dot(v));
        let moved = at.to_vec() - of(at.to_vec());
        Affine::from_axes(
            of(Vec3::X),
            of(Vec3::Y),
            of(Vec3::Z),
            Point3::ORIGIN + moved,
        )
    };
    let (map, normals) = (by(widest, o), by(1.0 / widest, Point3::ORIGIN));
    (map.is_finite() && normals.is_finite()).then_some((map, normals, widest))
}
