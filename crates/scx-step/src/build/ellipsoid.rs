// Written for solidcorex. Apache-2.0.
//! The ellipsoid a whole circle or ellipse turned about its own axis sweeps, and what lies in
//! it and on it, for the half of the conic a face is on ([`Reading::ellipsoid_half`]).
//!
//! An edge is on a surface here where each point of it is within the allowance of it, decided
//! on its exact NURBS form: on an ellipsoid, a cylinder or a cone a point's share of the
//! surface's size squared (1 on it) is a ratio of two polynomials along a Bezier piece, the
//! lower positive, so between the least and the greatest ratio of their Bernstein coefficients
//! ([`shares`]). For a circle or an ellipse written about the surface's axis the ratios are all
//! one, so the bound is the distance itself.
//!
//! [`Reading::ellipsoid_half`]: super::Reading::ellipsoid_half

use scx_brep::EdgeId;
use scx_curve::Curve;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::bezier::product_matrix;
use scx_surface::Surface;

use crate::assemble::Assembler;

/// The most times a Bezier piece is halved to bring its control points close to it.
const HALVINGS: u32 = 5;

/// The ellipsoid a whole revolved circle or ellipse sweeps.
#[derive(Clone, Copy, Debug)]
pub(super) struct Ellipsoid {
    pub(super) centre: Point3,
    pub(super) axis: Vec3,
    /// Its reach along the axis and off it.
    reach: [f64; 2],
    /// How far a point off it still counts as on it.
    within: f64,
}

/// A surface of straight lines: a bounded face on one is inside the hull of its edges, and of
/// the tip of a cone.
#[derive(Clone, Copy, Debug)]
pub(super) struct Ruled {
    /// A point of the plane, or of the axis where the radius is `radius`.
    origin: Point3,
    /// The plane's normal, or the axis.
    axis: Vec3,
    /// The radius at the origin and its growth along the axis; `None` on a plane.
    round: Option<[f64; 2]>,
    /// A cone's tip.
    pub(super) tip: Option<Point3>,
}

/// A homogeneous control point about an origin and an axis: its height, its offset from the
/// axis and its weight, each times the weight.
struct Placed {
    height: f64,
    off: Vec3,
    weight: f64,
}

fn placed(h: &[f64; 4], origin: Point3, axis: Vec3) -> Placed {
    let weight = h[3];
    let d = Vec3::new(
        h[0] - origin.x * weight,
        h[1] - origin.y * weight,
        h[2] - origin.z * weight,
    );
    let height = d.dot(axis);
    Placed {
        height,
        off: d - axis * height,
        weight,
    }
}

/// The least and the greatest of `upper / lower` over a Bezier piece, each a sum of squares of
/// the piece's coordinates given by `upper(a, b)` and `lower(a, b)`, the products of two control
/// points' parts: over the Bernstein coefficients of the two polynomials. `None` where a
/// coefficient of `lower` is not positive.
fn shares(
    piece: &[Placed],
    upper: impl Fn(&Placed, &Placed) -> f64,
    lower: impl Fn(&Placed, &Placed) -> f64,
) -> Option<[f64; 2]> {
    let p = piece.len().checked_sub(1)?;
    let m = product_matrix(p, p).ok()?;
    let mut range = [f64::INFINITY, f64::NEG_INFINITY];
    for (k, row) in m.iter().enumerate() {
        let sum = |f: &dyn Fn(&Placed, &Placed) -> f64| -> f64 {
            row.iter()
                .zip(piece)
                .enumerate()
                .filter_map(|(i, (&c, a))| Some(c * f(a, piece.get(k.checked_sub(i)?)?)))
                .sum()
        };
        let below = sum(&lower);
        if below.is_nan() || below <= 0.0 {
            return None;
        }
        let share = sum(&upper) / below;
        if share.is_nan() {
            return None;
        }
        range = [range[0].min(share), range[1].max(share)];
    }
    Some(range)
}

/// Whether points whose squared share of a surface's size is in `range`, none farther than
/// `far` from what the size is measured from, are within `within` of the surface: the point at
/// share 1 on the same line is `|1 - 1 / share|` of the way off.
fn near([lo, hi]: [f64; 2], far: f64, within: f64) -> bool {
    lo > 0.0
        && [lo, hi]
            .into_iter()
            .all(|share| far * (1.0 - 1.0 / share.sqrt()).abs() <= within)
}

impl Ellipsoid {
    /// The surface `conic` sweeps about the axis along the unit `axis`, its centre `off` from
    /// it, where the conic is centred on the axis with one of its own axes along it, both to
    /// `within` at its reach; else it is no ellipsoid.
    pub(super) fn of(
        conic: &Curve,
        (centre, off, axis): (Point3, Vec3, Vec3),
        within: f64,
    ) -> Option<Self> {
        let (frame, [a, b]) = match conic {
            Curve::Circle(k) => (*k.frame(), [k.radius().mm(); 2]),
            Curve::Ellipse(k) => (*k.frame(), [k.semi_x().mm(), k.semi_y().mm()]),
            _ => return None,
        };
        let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
        // Its plane holds the axis, and unless it is a circle so does one of its own axes.
        let [along, across] = if x.dot(axis).abs() >= y.dot(axis).abs() {
            [a, b]
        } else {
            [b, a]
        };
        let lean = if a == b {
            frame.z().as_vec().dot(axis).abs()
        } else {
            x.cross(axis).length().min(y.cross(axis).length())
        };
        (off.length() <= within && lean * a.max(b) <= within && along > 0.0 && across > 0.0)
            .then_some(Self {
                centre,
                axis,
                reach: [along, across],
                within,
            })
    }

    /// `p`'s share of the ellipsoid's size: 1 on it, less inside.
    fn share(&self, p: Point3) -> f64 {
        let w = p - self.centre;
        let h = w.dot(self.axis);
        let r = (w - self.axis * h).length();
        fmath::hypot(h / self.reach[0], r / self.reach[1])
    }

    /// Whether `p` is inside it, or outside by no more than its `within`: past it by less than
    /// the way in along the line to its centre.
    pub(super) fn holds(&self, p: Point3) -> bool {
        let share = self.share(p);
        share <= 1.0 || (p - self.centre).length() * (1.0 - 1.0 / share) <= self.within
    }

    /// Whether it holds edge `e`: its Bezier pieces' control points, whose hull holds the
    /// curve, a piece they reach out of halved.
    pub(super) fn holds_edge(&self, asm: &Assembler<'_>, e: EdgeId) -> bool {
        let Some(pieces) = asm.edge_beziers(e) else {
            return false;
        };
        let mut todo: Vec<(Vec<[f64; 4]>, u32)> = pieces.into_iter().map(|p| (p, 0)).collect();
        while let Some((piece, halvings)) = todo.pop() {
            let inside = piece
                .iter()
                .all(|h| self.holds(Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])));
            if inside {
                continue;
            }
            let (Ok((lo, hi)), true) = (scx_nurbs::bezier::split(&piece, 0.5), halvings < HALVINGS)
            else {
                return false;
            };
            todo.extend([(lo, halvings + 1), (hi, halvings + 1)]);
        }
        true
    }

    /// Whether edge `e` and its written ends are on it, to its `within`.
    pub(super) fn has_on_it(&self, asm: &Assembler<'_>, e: EdgeId) -> bool {
        let [a, b] = self.reach.map(|r| 1.0 / (r * r));
        let ends = asm.edge_ends(e).is_some_and(|ends| {
            ends.into_iter().all(|p| {
                let share = self.share(p);
                near([share * share; 2], (p - self.centre).length(), self.within)
            })
        });
        ends && asm.edge_beziers(e).is_some_and(|pieces| {
            pieces.iter().all(|piece| {
                let piece: Vec<Placed> = piece
                    .iter()
                    .map(|h| placed(h, self.centre, self.axis))
                    .collect();
                // No point of an edge on it is farther off than its longer reach.
                shares(
                    &piece,
                    |p, q| a * p.height * q.height + b * p.off.dot(q.off),
                    |p, q| p.weight * q.weight,
                )
                .is_some_and(|range| {
                    let far = self.reach[0].max(self.reach[1]) * range[1].max(1.0).sqrt();
                    near(range, far, self.within)
                })
            })
        })
    }
}

impl Ruled {
    /// `surface`, a plane, a cylinder or a cone.
    pub(super) fn of(surface: &Surface) -> Option<Self> {
        let of = |f: &scx_num::frame::Frame, round, tip| Self {
            origin: f.origin(),
            axis: f.z().as_vec(),
            round: Some(round),
            tip,
        };
        match surface {
            Surface::Plane(p) => {
                let uv = scx_num::vector2d::Point2::ORIGIN;
                Some(Self {
                    origin: p.point(uv),
                    axis: p.normal(uv).as_vec(),
                    round: None,
                    tip: None,
                })
            }
            Surface::Cylinder(c) => Some(of(c.frame(), [c.radius().mm(), 0.0], None)),
            Surface::Cone(c) => {
                // `r + k v` at the height `v` up the cone's own axis, its frame's z by its sense.
                let grows = c.slope() * c.sense().sign();
                Some(of(
                    c.frame(),
                    [c.radius().mm(), grows],
                    Some(c.pole().point),
                ))
            }
            _ => None,
        }
    }

    /// Whether edge `e` and its written ends are on it, to the assembler's allowance.
    pub(super) fn has_on_it(&self, asm: &Assembler<'_>, e: EdgeId) -> bool {
        let within = asm.allowance();
        let (Some(pieces), Some(ends)) = (asm.edge_beziers(e), asm.edge_ends(e)) else {
            return false;
        };
        let Some([r, k]) = self.round else {
            let off = |p: Point3| (p - self.origin).dot(self.axis).abs() <= within;
            return ends.into_iter().all(off)
                && pieces
                    .iter()
                    .flatten()
                    .all(|h| off(Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])));
        };
        let ends = ends.map(|p| vec![[p.x, p.y, p.z, 1.0]]);
        pieces.iter().chain(&ends).all(|piece| {
            let piece: Vec<Placed> = piece
                .iter()
                .map(|h| placed(h, self.origin, self.axis))
                .collect();
            let wall = |p: &Placed| r * p.weight + k * p.height;
            // The wall's radius beside the piece, at most: over its control points.
            let far = piece.iter().map(|p| wall(p) / p.weight).fold(0.0, f64::max);
            shares(&piece, |p, q| p.off.dot(q.off), |p, q| wall(p) * wall(q))
                .is_some_and(|range| near(range, far * range[1].max(1.0).sqrt(), within))
        })
    }
}

#[cfg(test)]
mod tests {
    use super::{Placed, near, placed, shares};
    use scx_num::vector3d::{Point3, Vec3};

    /// A quarter circle of `radius` at height `h` about z, as its rational quadratic Bezier.
    fn quarter(radius: f64, h: f64) -> Vec<Placed> {
        let w = core::f64::consts::FRAC_1_SQRT_2;
        [
            [radius, 0.0, h, 1.0],
            [radius * w, radius * w, h * w, w],
            [0.0, radius, h, 1.0],
        ]
        .iter()
        .map(|p| placed(p, Point3::ORIGIN, Vec3::Z))
        .collect()
    }

    /// A circle about the axis is as far off a cylinder as the two radii differ, and the bound
    /// is that distance: 1e-5 less a billionth of a millimetre is on it, 1e-5 more is not.
    #[test]
    fn a_circle_off_a_wall_is_told_to_a_billionth() {
        for (gap, on) in [(0.0, true), (1e-5 - 1e-9, true), (1e-5 + 1e-9, false)] {
            for r in [5.0 + gap, 5.0 - gap] {
                let range = shares(
                    &quarter(r, 2.0),
                    |p, q| p.off.dot(q.off),
                    |p, q| 25.0 * p.weight * q.weight,
                )
                .unwrap();
                assert_eq!(near(range, r, 1e-5), on, "{r}: {range:?}");
            }
        }
    }
}
