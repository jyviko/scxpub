// Written for solidcorex. Apache-2.0.
//! A drafted wall read piece by piece from its definition (row PF7701): the pieces its
//! generator's breaks cut `u` into, and the wall's partials on one of them enclosed over a box,
//! as [`NurbsSurface::partials_over_piece`](scx_nurbs_surface::NurbsSurface::partials_over_piece)
//! gives a net's. A proof along an edge of the wall reads these, never the fitted net, whose
//! second partials say nothing of the wall's.
//!
//! **What is exact.** `S(u, v) = G(u) + v (k + t n(u))` is affine in `v`, so every partial of
//! order two or more in `v` is zero. The others take `G` and its derivatives to one order past
//! the partial's (`n` is the direction of `k x G'`): a NURBS generator's from its own piece's
//! polynomial, a conic's from its quarter arc's formula, each continued past the piece where
//! the box reaches out of it, as a net's piece is.

use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;

use super::super::path::profile_breaks;
use super::super::{Closed, Shape};
use super::{DraftWall, affine_in_v};
use crate::approximate::BoxJet;

/// The highest total order [`DraftWall::partials_over_piece`] gives: a proof's Taylor sum to
/// order 6 of the second partials.
pub const MAX_WALL_ORDER: usize = 8;

/// The storage of the generator's jet: its derivatives to order [`MAX_WALL_ORDER`]` + 1`.
const V: usize = MAX_WALL_ORDER + 2;

/// The storage of the wall's: its partials to order [`MAX_WALL_ORDER`].
const W: usize = MAX_WALL_ORDER + 1;

/// How far past the ends of a conic generator's range a box may reach and be read on the end
/// arc: the rounding of a pcurve's end. Farther out the definition is the next arc's.
const PAST: f64 = 1e-9;

impl DraftWall {
    /// The values of `u` strictly inside the wall's range where its formula changes: the
    /// generator's knots, a conic's quarter turns. Increasing, each once. The wall is one
    /// analytic piece between two of them, and in all of `v`.
    #[must_use]
    pub fn breaks(&self) -> Vec<f64> {
        profile_breaks(&self.profile)
    }

    /// The partials `S^(i,j)`, `i + j <= N`, over the box `u` x `v` of the piece `piece` of the
    /// wall (two neighbours of its range's start, [`DraftWall::breaks`] and its range's end),
    /// certified: each interval holds that partial of the piece's formula, continued past the
    /// piece where the box reaches out of it, at every point of the box.
    ///
    /// `None` for `N` above [`MAX_WALL_ORDER`], a box that is not finite or a piece the
    /// generator does not have, and past an end of a conic's range by more than rounding (the
    /// wall there is not the end arc's). An end of an interval may be infinite where the
    /// generator's tangent may run along the direction over the box.
    #[must_use]
    pub fn partials_over_piece<const N: usize>(
        &self,
        piece: (f64, f64),
        u: Ivl,
        v: Ivl,
    ) -> Option<SurfaceJet<[Ivl; 3], N>> {
        let finite = [u.lo, u.hi, v.lo, v.hi].iter().all(|x| x.is_finite());
        if N > MAX_WALL_ORDER || !finite || piece.0 >= piece.1 {
            return None;
        }
        let middle = piece.0 + (piece.1 - piece.0) / 2.0;
        let g: Point3<BoxJet<V>> = match &self.profile.shape {
            Shape::Closed(c) => {
                let range = self.profile.range;
                if matches!(c, Closed::Conic { .. })
                    && (u.lo < range.min() - PAST || u.hi > range.max() + PAST)
                {
                    return None;
                }
                c.point(BoxJet::variable(u, 0), middle)
            }
            Shape::Nurbs(n) => {
                let span = n.knot_vector().span(middle, Approach::Above).ok()?;
                let (p, d) = n.jet_on_piece::<Ivl, { V - 1 }>(span, u)?;
                let axis = |k: usize| {
                    BoxJet::from_partials(|i, j| {
                        let of = match (i, j) {
                            (0, 0) => p.get(k),
                            (i, 0) => d.get(i - 1).and_then(|d| d.get(k)),
                            _ => return Ivl::from(0.0),
                        };
                        of.copied().unwrap_or_else(Ivl::whole)
                    })
                };
                Point3::new(axis(0), axis(1), axis(2))
            }
            Shape::Meridian(_) => return None,
        };
        let (g, w): (Point3<BoxJet<W>>, _) = self.line_of(g);
        let p = self.at(g, w, BoxJet::variable(v, 1));
        Some(affine_in_v(&BoxJet::partials(&[p.x, p.y, p.z])))
    }
}
