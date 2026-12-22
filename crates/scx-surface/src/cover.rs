// Written for solidcorex. Apache-2.0.
//! [`Surface::covers`]: whether a region of another surface lies on this one within a
//! tolerance (row `PT65b`; research 88, `PT64b` as built).
//!
//! The pin's test, `surface::surface::p3::Surface::cover_coincident_surface_inner`, ported at
//! the level of its logic:
//!
//! | pin step | here |
//! |---|---|
//! | one drop of the region's middle first ("rules out most") | the same, and the normals there must agree in sense ([`Cover::Opposite`]) |
//! | the four corners dropped within `tol` | the same |
//! | bilinear on both sides: done after the corners | not taken: the grid runs for every kind (more drops, the same answer on a bilinear pair) |
//! | a 6 x 6 grid in serpentine order, each drop seeded by the last foot | the same ([`COVER_SAMPLES`]); the seed is the certified search's warm start, so it changes the work only |
//! | a drop is the pin's `step_inversion_in` over the surface grown to its "max analytic domain" | the certified nearest point ([`Surface::invert`]) over the surface's own domain; a foot outside it is [`Cover::Outside`] (growing the surface to cover is Open) |
//! | the seam check of each drop (`check_seam_drop`) | not needed: the foot is the nearest point over the whole surface, not a local solve that may stop on the far side of a seam |
//! | a sphere covering a sphere: a drop within `tol` of a pole fixes only its `v`, its `u` the last foot's (`pole_drop`, `add_drop`, `with_pole_v`; solidcraft#20980) | the same: the feet's box takes the pole's `v` only, grown in `v` to it where other feet give it a `u` extent; every foot on a pole is [`Cover::Outside`] (no domain, as the pin refuses it) |
//! | the boundary walk: 15 points a side ([`COVER_BOUNDARY_SAMPLES`]), corners left off, each side from its first corner's foot, each drop seeded by the last | the same; its feet join [`Cover::Within::reached`] (the seam-crossing check of each step is not needed: the foot is global, and a periodic direction's domain is never adjusted here) |
//! | the domain grown (the feet's box widened by 2%, within the reach) and the fold rule | [`Surface::covers_grown`] |
//!
//! A [`Cover::Within`] is [`Basis::Sampled`], owed [`Owed::SurfaceCover`]: the samples are
//! within `tol`, the surface between them is not bounded.

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::extent2d::Extent2d;
use scx_num::invert::{Foot, Inversion};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;

use crate::Surface;
use crate::error::SurfaceError;

mod along;
mod grow;
pub use along::ContinuedAlong;
pub use grow::{GrownCover, Growth};

/// The grid's points a side, corners included (the pin's `NUM_SAMPLES`).
pub const COVER_SAMPLES: usize = 6;

/// The boundary walk's points a side, corners included (the pin's `NUM_BDRY_SAMPLES`: odd,
/// so each side's middle, often its extreme, is one).
pub const COVER_BOUNDARY_SAMPLES: usize = 15;

/// The boundary walk's last sample index.
const fn last_boundary_sample() -> usize {
    COVER_BOUNDARY_SAMPLES - 1
}

/// What [`Surface::covers`] found.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Cover {
    /// Every point dropped lies within the tolerance.
    Within {
        /// The largest distance found, mm.
        max: f64,
        /// The box of the feet on this surface.
        reached: Extent2d,
        /// [`Basis::Sampled`], owed [`Owed::SurfaceCover`].
        basis: Basis,
    },
    /// The point of the other surface at `at` lies `distance` mm from this one, past the
    /// tolerance.
    Apart {
        /// The other surface's parameter.
        at: Point2,
        /// The distance to its nearest point here, mm.
        distance: f64,
    },
    /// The nearest point here to the other surface's point at `at` lies outside this
    /// surface's domain.
    Outside {
        /// The other surface's parameter.
        at: Point2,
    },
    /// The normals at the region's middle point against each other (or one of them is not
    /// defined there).
    Opposite,
}

impl Surface {
    /// Whether the `region` of `other` lies on this surface within `tol` mm, as the
    /// [module](self) says. The order of the drops is the pin's: the middle, the corners,
    /// then the grid; the first that fails is returned.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::Exhausted`], [`SurfaceError::Stopped`] and
    /// [`SurfaceError::Defect`] from a NURBS drop ([`Surface::invert`]).
    pub fn covers(
        &self,
        other: &Self,
        region: &Extent2d,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Cover, SurfaceError> {
        const SIDE: [Approach; 2] = [Approach::Above, Approach::Above];
        let mut reached: Option<Extent2d> = None;
        // The `v`s of the feet on a pole (the pin's `pole_v`): a sphere covering a sphere
        // only, as the pin's (a cap split along a meridian whose two faces reach the pole).
        let mut pole_v: Option<(f64, f64)> = None;
        let poles = match (self, other) {
            (Self::Sphere(s), Self::Sphere(_)) => Some(s.poles()),
            _ => None,
        };
        let mut max = 0.0_f64;
        let mut guess: Option<Point2> = None;
        let mut drop = |at: Point2,
                        guess: &mut Option<Point2>,
                        budget: &mut Budget|
         -> Result<Option<Cover>, SurfaceError> {
            let p = other.point(at);
            let mut foot = match self.invert(p, *guess, None, budget, stop)? {
                Inversion::Inside(f) => f,
                Inversion::Outside(_) => return Ok(Some(Cover::Outside { at })),
            };
            // A foot within `tol` of a pole (the pin's `LocationType::Pole`, within the
            // tolerance's angle of it) is one point for every `u`: its `u` is the last
            // foot's (the pin's `pole_drop`), and it adds only its `v` (`add_drop`).
            let at_pole = poles.is_some_and(|ps| {
                ps.iter()
                    .any(|pole| (foot.point - pole.point).length() <= tol)
            });
            if at_pole && let Some(g) = *guess {
                let uv = Point2::new(g.x, foot.at.y);
                let point = self.point(uv);
                foot = Foot {
                    at: uv,
                    point,
                    distance: (p - point).length(),
                };
            }
            // A NaN distance is never within.
            if !foot.is_on(Length::from_mm(tol)) {
                return Ok(Some(Cover::Apart {
                    at,
                    distance: foot.distance,
                }));
            }
            max = max.max(foot.distance);
            *guess = Some(foot.at);
            if at_pole {
                let v = foot.at.y;
                pole_v = Some(pole_v.map_or((v, v), |(lo, hi)| (lo.min(v), hi.max(v))));
                return Ok(None);
            }
            let b = Extent2d::from_bounds(foot.at.x, foot.at.y, foot.at.x, foot.at.y);
            reached = match (reached, b) {
                (Some(r), Some(b)) => Some(r.union(b)),
                (r, b) => r.or(b),
            };
            Ok(None)
        };
        // The middle first.
        let mid = region.evaluate(0.5, 0.5);
        if let Some(c) = drop(mid, &mut guess, budget)? {
            return Ok(c);
        }
        let same_sense = match (
            other.normal(mid, SIDE),
            guess.and_then(|g| self.normal(g, SIDE)),
        ) {
            (Some(a), Some(b)) => a.as_vec().dot(b.as_vec()) > 0.0,
            _ => false,
        };
        if !same_sense {
            return Ok(Cover::Opposite);
        }
        // The corners, each from no seed; their feet seed the boundary walk.
        let mut corner = [None; 4];
        for ((i, j), foot) in [(0.0, 0.0), (0.0, 1.0), (1.0, 0.0), (1.0, 1.0)]
            .into_iter()
            .zip(&mut corner)
        {
            if let Some(c) = drop(region.evaluate(i, j), foot, budget)? {
                return Ok(c);
            }
        }
        let [c00, c01, c10, c11] = corner;
        // The grid, back and forth on the inner loop, each drop seeded by the last.
        let last = COVER_SAMPLES - 1;
        let denom = last as f64;
        let mut seed = None;
        for i in 0..COVER_SAMPLES {
            for j in 0..COVER_SAMPLES {
                let k = if i % 2 == 1 { last - j } else { j };
                if (i == 0 || i == last) && (k == 0 || k == last) {
                    continue;
                }
                let at = region.evaluate(i as f64 / denom, k as f64 / denom);
                if let Some(c) = drop(at, &mut seed, budget)? {
                    return Ok(c);
                }
            }
        }
        // The boundary walk: each side of the region from its first corner's foot, the
        // corners left off, each drop seeded by the last (the pin's walk: the bottom left to
        // right, the right side up, the top right to left, the left side down).
        let walk = last_boundary_sample();
        let denom = walk as f64;
        for (start, side) in [(c00, 0_u8), (c10, 1), (c11, 2), (c01, 3)] {
            let mut seed = start;
            for j in 1..walk {
                let f = j as f64 / denom;
                let (fu, fv) = match side {
                    0 => (f, 0.0),
                    1 => (1.0, f),
                    2 => (1.0 - f, 1.0),
                    _ => (0.0, 1.0 - f),
                };
                if let Some(c) = drop(region.evaluate(fu, fv), &mut seed, budget)? {
                    return Ok(c);
                }
            }
        }
        // Feet that all fell on a pole give no `u`, so no domain (the pin refuses them).
        let Some(mut reached) = reached else {
            return Ok(Cover::Outside { at: mid });
        };
        // The box grown in `v` to the poles reached (the pin's `with_pole_v`).
        if let Some((lo, hi)) = pole_v
            && let Some(grown) = Extent2d::from_bounds(
                reached.x_min(),
                reached.y_min().min(lo),
                reached.x_max(),
                reached.y_max().max(hi),
            )
        {
            reached = grown;
        }
        Ok(Cover::Within {
            max,
            reached,
            basis: Basis::Sampled {
                owed: Owed::SurfaceCover,
            },
        })
    }
}

#[cfg(test)]
mod tests;
