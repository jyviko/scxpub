// Written for solidcorex. Apache-2.0.
//! What an offset leaves of a round's radius, and whether that is anything (row `PF8767`): the
//! one decision for the faces an inset drops ([`crate::drop`]), the rounds made again at their
//! new radius and those asked themselves, and a law round's values ([`crate::blends`]).
//!
//! A round `r` whose placement scales by `k` (made by a blend, or `k = 1`), offset by `d` towards
//! its ball's centre, keeps `k r - d`. Beside a large radius a small rest is lost if anything is
//! rounded before the subtraction, so the product is kept whole ([`two_prod`]) and the signs are
//! read exactly. The scale itself is as the map states it, or known within bounds
//! ([`BlendSurface::scale_bounds`]: a scale composed with a turn). Where the sign differs over
//! those bounds, a rest whose greatest, enclosed outward, is within the tolerance the offset states
//! (the body's section tolerance) is none: the sharp edge stands for it within that. Any other is
//! not decided, and the caller declines.

use scx_num::eft::two_prod;
use scx_num::expansion::Expansion;
use scx_num::interval::Ivl;
use scx_surface::blend::Size;
use scx_surface::{BlendSurface, Surface};

/// What is left of a radius, `k r - by` for a `k` within bounds.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Left {
    /// `k r`, exactly, as the double nearest it and the rest: at the scale read, and at its
    /// least and greatest.
    at: [(f64, f64); 3],
    by: f64,
}

impl Left {
    /// Of the length `r`, zero or more, scaled by `k` within `bounds`.
    pub(crate) fn of(r: f64, (k, [least, most]): (f64, [f64; 2]), by: f64) -> Self {
        Self {
            at: [k, least, most].map(|k| two_prod(k, r)),
            by,
        }
    }

    /// Of a length `r` as it stands.
    pub(crate) fn plain(r: f64, by: f64) -> Self {
        Self::of(r, (1.0, [1.0; 2]), by)
    }

    /// Of the constant round `b`, the surface of `face`, offset by `along` along the surface's
    /// normal, both where the body stands. `None` for a round whose size varies, under a map
    /// that is no similarity, or whose side is not read
    /// ([`towards_centre`](crate::surface::towards_centre)).
    pub(crate) fn of_round(face: &Surface, b: &BlendSurface, along: f64) -> Option<Self> {
        let Size::Constant(r) = b.base().blend().size() else {
            return None;
        };
        let k = b.scale()?;
        let toward = crate::surface::towards_centre(face, b, k)?;
        Some(Self::of(r.mm(), (k, b.scale_bounds()?), toward * along))
    }

    /// The radius left, `0` where it is none: zero or less, or less than `least`. `None` where
    /// the scale's bounds do not decide that and what could be left is over `resolution`.
    pub(crate) fn radius(&self, least: f64, resolution: f64) -> Option<f64> {
        let none = |sign: i32| sign < 0 || (sign == 0 && least == 0.0);
        let [_, lo, hi] = self.at;
        match (none(self.sign(lo, least)), none(self.sign(hi, least))) {
            (true, true) => Some(0.0),
            (false, false) => Some(self.mm().max(least)),
            _ => (self.rest(hi).hi <= resolution).then_some(0.0),
        }
    }

    /// What is left with its sign, `0` where its sign is not decided within `resolution`;
    /// `None` where it is not decided at all.
    pub(crate) fn value(&self, resolution: f64) -> Option<f64> {
        let [_, lo, hi] = self.at;
        if self.sign(lo, 0.0) == self.sign(hi, 0.0) {
            return Some(self.mm());
        }
        (self.rest(hi).hi <= resolution && self.rest(lo).lo >= -resolution).then_some(0.0)
    }

    /// The double by the rest at the scale read: the subtraction first, exact where the two are
    /// near each other.
    fn mm(&self) -> f64 {
        let [(p, e), ..] = self.at;
        (p - self.by) + e
    }

    /// The sign of `p + e - by - least`, exactly.
    fn sign(&self, (p, e): (f64, f64), least: f64) -> i32 {
        Expansion::difference(p, self.by)
            .add(&Expansion::difference(e, least))
            .sign()
    }

    /// `p + e - by`, enclosed outward.
    fn rest(&self, (p, e): (f64, f64)) -> Ivl {
        Expansion::difference(p, self.by)
            .add(&Expansion::of(e))
            .enclosure()
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    const RES: f64 = 1e-5;

    fn two(n: i32) -> f64 {
        scx_num::fmath::powi(2.0, n)
    }

    /// The hair of 1281Q's two examples at sizes where it is over the resolution, and 1278A's:
    /// each leaves a round.
    #[test]
    fn a_small_rest_of_a_large_radius_counts() {
        let exact = |k: f64| (k, [k, k]);
        let mean = (1.4 + 1.4 + 1.4) / 3.0;
        for (r, k, by, rest) in [
            (two(36), 1.4, mean * two(36), two(-16)),
            (1.1 * two(38), 1.25, 1.375 * two(38), two(-15)),
            (two(27), 0.5, two(26) - two(-14), two(-14)),
        ] {
            let left = Left::of(r, exact(k), by);
            assert_eq!(left.radius(0.0, RES), Some(rest));
            assert_eq!(left.value(RES), Some(rest));
        }
        assert_eq!(Left::plain(1.0, 1.0).radius(0.0, RES), Some(0.0));
        assert_eq!(Left::plain(1.0, -1.0).radius(0.0, RES), Some(2.0));
        assert_eq!(Left::plain(1.0, 3.0).radius(0.0, RES), Some(0.0));
        assert_eq!(Left::plain(1.0, 3.0).value(RES), Some(-2.0));
    }

    /// A least radius is met exactly at it, and not a hair under.
    #[test]
    fn a_least_radius_is_told_from_a_hair_under_it() {
        let least = two(-17);
        let left = |by: f64| Left::of(1.0, (1.25, [1.25, 1.25]), by).radius(least, RES);
        assert_eq!(left(1.25 - least), Some(least));
        assert_eq!(left((1.25 - least).next_up()), Some(0.0));
    }

    /// A scale known within bounds: a wall of the radius itself leaves nothing at an ordinary
    /// size, where what could be left is far under the resolution, and is not decided on a body
    /// so large that it is over.
    #[test]
    fn a_rest_the_scale_does_not_decide_is_none_within_the_resolution_or_declined() {
        let k = 1.4;
        let scale = (k, [k * (1.0 - two(-46)), k * (1.0 + two(-46))]);
        let at = |r: f64, by: f64| Left::of(r, scale, by);
        assert_eq!(at(1.0, k).radius(0.0, RES), Some(0.0));
        assert_eq!(at(1.0, k).value(RES), Some(0.0));
        assert_eq!(at(1.0, k - RES).radius(RES, 2.0 * RES), Some(0.0));
        assert_eq!(at(two(36), k * two(36)).radius(0.0, RES), None);
        assert_eq!(at(two(36), k * two(36)).value(RES), None);
        // clear of the bounds it is decided at any size
        assert!(at(two(36), two(36)).radius(0.0, RES).unwrap() > 0.0);
        assert_eq!(at(two(36), two(37)).radius(0.0, RES), Some(0.0));
    }
}
