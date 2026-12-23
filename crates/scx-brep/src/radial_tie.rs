// Written for solidcorex. Apache-2.0.
//! The one rule for when two faces leaving an edge part by no more than a lens thinner
//! than the reach (PF3410). Every reader of an edge's radial order calls it:
//! [`crate::Draft::radial_order`] (the build), the finish's radial check, and scx-check's
//! radial pass and contract (`Contacts::Radial`). So the build and the checks never
//! disagree.
//!
//! **The rule.** At a sample of the edge, two faces `x` and `y` leave it in directions
//! `gap` radians apart (the normal plane's angle, `0 <= gap`). Each face's section by the
//! plane square to the edge bends by its normal curvature along its direction (`bend`,
//! larger further counter-clockwise, as the readers define it). Where the bends order the
//! two against their directions, the faces cross: once at the edge, and again where the
//! section that leaves ahead bends back across the other. The faces are *tied by a lens*
//! when the most they part between the two crossings is no more than `rho`, the reach the
//! edge is read within. Then the lens between them is no place at the resolution (Brett's
//! 12-10 sub-resolution ruling (a)), and the bends order them: that is their order past the
//! lens, wherever they stand apart by more than `rho`.
//!
//! **Why the bound holds.** Both sections lie in the plane square to the edge at the
//! sample, which holds each face's normal and leaving direction: they are the faces' normal
//! sections there. Take the direction of the face with the larger bend as the abscissa `X` and
//! the side it bends to as the ordinate; the other leaves `phi <= gap` ahead of it and bends
//! less. Their graphs `h_x` and `h_y` have `h_x'(0) = 0` and `h_y'(0) = tan phi`. Let `b` be a
//! lower bound on `h_x'' - h_y''` over `[0, L]`, `L = 4 tan gap / diff`, `diff` the bends'
//! difference. Then `g = h_y - h_x` has `g(0) = 0`, `g'(0) = tan phi`, `g'' <= -b`, so
//! `g(X) <= X tan phi - b X^2 / 2`: at most `tan^2 phi / (2 b)`, and back to zero (the second
//! crossing) by `2 tan phi / b`, inside `[0, L]` where `b >= diff / 2`. A point of one section
//! stands from the other by no more than its ordinate gap, so the faces part by at most
//! `tan^2 gap / (2 b)` between the crossings. The rule asks that this be within `rho`, and that
//! `b >= diff / 2`.
//!
//! **The second derivatives of quadrics' sections** (row PF6787). A plane's, sphere's,
//! cylinder's or cone's normal section is the conic `2 (1 + a s) z + b z^2 = kappa s^2`
//! ([`scx_surface::Surface::quadric_tan`]) in its own direction `s` and normal `z`. Put
//! `s = X c + h e`, `z = -X e + h c`, `c = cos phi`, `e = sin phi`: a quadratic in `h`,
//! `P h^2 + 2 (c + q X) h + (...) = 0`, with
//!
//! - `P = 2 a e c + b c^2 - kappa e^2`,
//! - `q = a (c^2 - e^2) - (b + kappa) e c`.
//!
//! Its discriminant over `4 c^2` is `n(X) = 1 + 2 p X + r X^2`, `p = (c q + P e) / c^2`,
//! `r = (q^2 + P (2 a c e - b e^2 + kappa c^2)) / c^2`, and the graph through the point is the
//! root that is 0 there, one branch for as long as `n > 0`. A root of a quadratic whose other
//! coefficients are of degree one and two in `X` has `h'' = const / n^(3/2)`; at `X = 0` it is
//! `kappa (1 + tan^2 phi)^(3/2)`. So, exactly,
//!
//! `h''(X) = kappa / (c^3 n(X)^(3/2))`.
//!
//! It is read in interval arithmetic over all of `X` in `[0, L]`, `phi` in `[0, gap]` and either
//! sign of `a` (the ruling may run either way), `n` as `(1 + p X)^2 + (r - p^2) X^2`: a section
//! that turns sharply inside the lens, as one running at a cone's apex does, has `n` near 0
//! there and ties nothing. No slope or curvature is assumed bounded.
//!
//! **The bend's move between the sample and the edge** (row PF6831). The sample may stand `rho`
//! from the edge. A bend there is taken to move by `4 k^2 rho`, `k = kmax`, plus the curvatures'
//! rounding, as every radial reader takes it (`bend_spread` in the finish check, the tie slack in
//! [`crate::Draft::radial_order`]), and on a cone of half-angle tangent `T` by `3 T k^2 rho` more.
//! On a quadric that is a bound where `k rho (1 + T)^2 <= 1/16` ([`Leave::still`]). A plane's and
//! a sphere's bend is the same everywhere. A cone's section along the unit tangent `d` bends by
//! `k (1 - (d . g)^2)`, `g` its ruling, and it is `1 / (k T)` from its apex. Let the point move by
//! `rho` along it, `x = k rho` and `y = T x`, the share of the way to the apex. Then
//!
//! - `k` changes by at most `k y / (1 - y)`;
//! - the ruling turns by at most `y / (1 - y)` and the normal by `x / (1 - y)`;
//! - `d`, square to the normal and to the edge's tangent, turns by at most the normal's turn over
//!   its cosine;
//! - so `d . g` changes by some `w <= 1.02 x + y / (1 - y)`, and the bend by
//!   `k (y / (1 - y) + 2 w + w^2)`.
//!
//! That is `k (2 x + 3 y)` and terms of the second order, which are under `0.3 k x` where the
//! condition holds: `y <= 1/64`, `y <= 1 / (16 T)`, `x + y <= 1 / (16 (1 + T))`. The allowance leaves
//! `2 k x` for them. A cylinder is `T = 0`. The edge's tangent is taken to lie in both faces at the
//! sample, as every reader takes it.
//!
//! **What is an estimate** ([`Lens::Estimated`], owed [`LensBends`](scx_num::cert::Owed::LensBends)).
//! - The same allowance on any other surface, or on a quadric past that condition.
//! - A torus, a NURBS or a procedural surface has no such conic. Its `h''` is taken within
//!   `4 kmax^2 L + 3 kmax sigma^2` of its bend, `sigma = tan gap + kmax L`: the readers' allowance
//!   for a change of curvature that the second partials do not bound.
//!
//! A reader that takes such a tie records it.
//!
//! **Two faces within their spread** (row PF6972) are ordered by their bends too, where those part
//! by more than the same allowance. The directions at the edge may still be apart by the gap read
//! and the spread together, against the bends: that is a lens again, and the order is proved where
//! it is one under the reach by bounds alone ([`spread_tied`]). Anywhere else it is an estimate.
//!
//! No constant beyond the readers' own: `rho` is the edge's reach, the bends and largest
//! curvatures are the faces' own.

use scx_num::cert::Owed;
use scx_num::interval::{Ivl, round_up};

/// The relative rounding of a curvature read from a surface's second partials, as the
/// radial readers count it (generous for the analytic kinds, not certified for NURBS).
pub const CURVATURE_SLACK: f64 = 1e-9;

/// What a tie by a lens rests on (module docs).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Lens {
    /// Bounds alone.
    Proved,
    /// An estimate of how a face's bend changes.
    Estimated,
}

impl Lens {
    /// The proof it owes: what a reader that takes it records.
    #[must_use]
    pub const fn owed(self) -> Option<Owed> {
        match self {
            Self::Proved => None,
            Self::Estimated => Some(Owed::LensBends),
        }
    }
}

/// One face leaving an edge at a sample, as the lens rule reads it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Leave {
    /// Its section's bend along its direction (larger further counter-clockwise).
    pub bend: f64,
    /// Its surface's largest principal curvature there.
    pub kmax: f64,
    /// Its surface's [`scx_surface::Surface::quadric_tan`].
    pub quadric: Option<f64>,
}

impl Leave {
    /// The bounds of its section's second derivative over the abscissas `[0, length]`, the
    /// abscissa turned from its direction by an angle of sine and cosine `(e, c)` (module docs).
    /// `None` where the section is not one graph all along, or no bound is finite.
    fn second(&self, (e, c): (Ivl, Ivl), tan: f64, length: f64) -> Option<Ivl> {
        let (kappa, k) = (self.bend, self.kmax);
        let Some(t) = self.quadric else {
            let sigma = tan + k * length;
            if sigma > 1.0 {
                return None;
            }
            let by = 4.0 * k * k * length + 3.0 * k * sigma * sigma;
            return Some(Ivl::new(kappa - by, kappa + by));
        };
        let at = |x: f64| Ivl::from(x);
        let (one, two) = (at(1.0), at(2.0));
        let x = Ivl::new(0.0, length);
        // `a` is `k T cos theta`, `k cos^2 theta` being `k - |kappa|` read with its rounding.
        let oblique = (k - kappa.abs()).max(0.0) + CURVATURE_SLACK * k;
        let a = round_up(t * round_up(round_up(k * oblique).sqrt()) * (1.0 + CURVATURE_SLACK));
        let a = Ivl::new(-a, a);
        let b = at(k.copysign(kappa)) * (at(t) * at(t) - one);
        let kap = at(kappa);
        let (cc, ee, ce) = (c.square(), e.square(), c * e);
        let lead = two * a * ce + b * cc - kap * ee;
        let q = a * (cc - ee) - (b + kap) * ce;
        let p = (c * q + lead * e) / cc;
        let r = (q.square() + lead * (two * a * ce - b * ee + kap * cc)) / cc;
        let n = (one + p * x).square() + (r - p.square()) * x.square();
        if !(n.is_finite() && n.is_positive()) {
            return None;
        }
        let out = kap / (cc * c * n * n.sqrt());
        out.is_finite().then_some(out)
    }

    /// Whether [`Self::second`] and [`Self::moved`] are bounds and not estimates (module docs).
    fn still(&self, rho: f64) -> bool {
        self.quadric
            .is_some_and(|t| 16.0 * self.kmax * rho * (1.0 + t) * (1.0 + t) <= 1.0)
    }

    /// How far its bend may move between the sample and the edge (module docs).
    fn moved(&self, rho: f64) -> f64 {
        let k = self.kmax;
        (4.0 + 3.0 * self.quadric.unwrap_or(0.0)) * k * k * rho
            + CURVATURE_SLACK * k.max(self.bend.abs())
    }
}

/// Whether faces `x` and `y`, leaving an edge `gap` radians apart with their bends ordering
/// them the other way, part by no more than `rho` between their two crossings, so their
/// bends order them (module docs). `gap` is the most their directions may be apart, the
/// readers' spreads already added; the caller checks the bends disagree with the
/// directions. `None` where the bends do not part by more than their moves over the lens,
/// the gap is past an eighth of a turn, or any input is not finite. A tie says whether it is
/// proved: a caller that takes an estimated one records what it owes ([`Lens::owed`]).
#[must_use]
pub fn lens_tied(gap: f64, [x, y]: [Leave; 2], rho: f64) -> Option<Lens> {
    let diff = (x.bend - y.bend).abs();
    if !(gap.is_finite() && diff.is_finite() && rho.is_finite()) || diff <= 0.0 {
        return None;
    }
    if gap.abs() >= 0.25 * core::f64::consts::PI {
        return None;
    }
    let gap = gap.abs();
    let tan = round_up(scx_num::fmath::tan(gap));
    let (sin, cos) = scx_num::fmath::sin_cos(gap);
    // The one that bends more is the abscissa's; the other leaves ahead of it.
    let (most, least) = if x.bend >= y.bend { (x, y) } else { (y, x) };
    // The lens is at most `2 tan / b` long, with `b >= diff / 2` asked below.
    let length = round_up(4.0 * tan / diff);
    let still = (Ivl::from(0.0), Ivl::from(1.0));
    let turned = (
        Ivl::new(0.0, round_up(sin)),
        Ivl::new(scx_num::interval::round_down(cos), 1.0),
    );
    let up = most.second(still, tan, length)?;
    let down = least.second(turned, tan, length)?;
    let b = up.lo - down.hi - most.moved(rho) - least.moved(rho);
    (b >= 0.5 * diff && tan * tan <= 2.0 * b * rho).then(|| {
        if x.still(rho) && y.still(rho) {
            Lens::Proved
        } else {
            Lens::Estimated
        }
    })
}

/// What the order of two faces rests on that leave within their spread and are ordered by their
/// bends, `gap` the most their directions may be apart (module docs, row PF6972). It decides no
/// order: the caller has found the bends to part by more than its allowance.
#[must_use]
pub fn spread_tied(gap: f64, pair: [Leave; 2], rho: f64) -> Lens {
    lens_tied(gap, pair, rho).unwrap_or(Lens::Estimated)
}

#[cfg(test)]
mod tests {
    use super::{Leave, Lens, lens_tied};

    /// A cone (bend about 0.3) and a cylinder of radius 1 crossing along a ruling at
    /// `gap`: tied by a lens only while `gap^2 / (2 b)` is within the reach.
    #[test]
    fn a_shallow_crossing_is_a_lens_within_the_reach() {
        let x = Leave {
            bend: 1.0,
            kmax: 1.0,
            quadric: Some(0.0),
        };
        let y = Leave {
            bend: -0.3,
            kmax: 0.3,
            quadric: Some(0.3),
        };
        let rho = 1e-5;
        // b is about 1.3 less its move: gap 4e-3 parts by about 6.2e-6.
        assert_eq!(lens_tied(4e-3, [x, y], rho), Some(Lens::Proved));
        assert_eq!(lens_tied(4e-3, [y, x], rho), Some(Lens::Proved));
        // gap 6e-3 parts by about 1.4e-5: a lens past the reach.
        assert_eq!(lens_tied(6e-3, [x, y], rho), None);
        // Equal bends: no second crossing.
        assert_eq!(lens_tied(1e-6, [x, x], rho), None);
    }

    /// Bends that part by less than their move over the lens tie no lens.
    #[test]
    fn bends_within_their_move_tie_no_lens() {
        let x = Leave {
            bend: 1.0,
            kmax: 1.0,
            quadric: Some(0.0),
        };
        let y = Leave {
            bend: 1.0 - 1e-6,
            kmax: 1.0,
            quadric: Some(0.0),
        };
        assert_eq!(lens_tied(1e-9, [x, y], 1e-5), None);
    }

    /// A wall for the tests: largest curvature `k`, a cone of tangent `t` (0 a cylinder), its
    /// direction `theta` from the ruling away from the apex; its bend positive.
    #[derive(Clone, Copy, Debug)]
    struct Wall {
        k: f64,
        t: f64,
        theta: f64,
    }

    impl Wall {
        fn leave(self) -> Leave {
            let s = scx_num::fmath::sin(self.theta);
            Leave {
                bend: self.k * s * s,
                kmax: self.k,
                quadric: Some(self.t),
            }
        }

        /// The ordinates of its section at `steps` even abscissas to `end`, its direction `phi`
        /// ahead: Newton on the conic itself from each to the next, not the closed form.
        /// Shorter where the graph ends.
        fn section(self, phi: f64, end: f64, steps: u32) -> Vec<f64> {
            let (e, c) = scx_num::fmath::sin_cos(phi);
            let (a, b) = (
                self.k * self.t * scx_num::fmath::cos(self.theta),
                self.k * (self.t * self.t - 1.0),
            );
            let kappa = self.leave().bend;
            let mut h = 0.0_f64;
            let mut out = Vec::new();
            for i in 0..=steps {
                let x = end * f64::from(i) / f64::from(steps);
                let mut left = f64::INFINITY;
                for _ in 0..60 {
                    let (s, z) = (x * c + h * e, h * c - x * e);
                    let f = 2.0 * (1.0 + a * s) * z + b * z * z - kappa * s * s;
                    let fs = 2.0 * a * z - 2.0 * kappa * s;
                    let fz = 2.0 * (1.0 + a * s) + 2.0 * b * z;
                    let step = f / (fs * e + fz * c);
                    h -= step;
                    left = step.abs();
                    if left <= 1e-15 * end {
                        break;
                    }
                }
                if left.is_nan() || left > 1e-12 * end {
                    break;
                }
                out.push(h);
            }
            out
        }
    }

    /// Row PF6787, t2's control: a circle of 1 and a cone of largest curvature 0.01 and tangent
    /// 20000, running at its apex all but along a ruling. Inside the lens the cone's section
    /// turns with a curvature near 1000, so the bends at the edge say nothing of it. Bounds that
    /// held each bend's move to the bends' difference, not to the wall's own, tied it.
    #[test]
    fn a_section_that_turns_sharply_inside_the_lens_ties_nothing() {
        let one = Wall {
            k: 1.0,
            t: 0.0,
            theta: core::f64::consts::FRAC_PI_2,
        };
        let sine = 1e-5;
        for theta in [sine, core::f64::consts::PI - sine] {
            let cone = Wall {
                k: 0.01,
                t: 2e4,
                theta,
            };
            let gap = scx_num::fmath::atan(0.003);
            assert!(
                lens_tied(gap, [one.leave(), cone.leave()], 1e-5).is_none(),
                "{theta}"
            );
            assert!(
                lens_tied(gap, [cone.leave(), one.leave()], 1e-5).is_none(),
                "{theta}"
            );
        }
    }

    /// Every pair the rule ties parts by no more than the reach between its two crossings, read
    /// off the sections' equations: walls bending one way by nearly as much and by far less,
    /// cones of any steepness and rulings run either way. Some tied come near the reach.
    #[test]
    fn what_the_rule_ties_parts_by_no_more_than_the_reach() {
        let rho = 1e-5;
        let (mut tied, mut near, mut towards, mut away) = (0, 0.0_f64, 0, 0);
        for k in [0.02, 0.5, 1.9, 2.0, 2.2] {
            for t in [0.0, 0.05, 0.6, 3.0, 50.0, 2e4] {
                for degrees in [0.01_f64, 5.0, 40.0, 89.9, 90.0, 140.0, 175.0, 179.99] {
                    let wall = Wall {
                        k,
                        t,
                        theta: degrees.to_radians(),
                    };
                    for r in [0.5, 2.09, 2.3] {
                        let rod = Wall {
                            k: r,
                            t: 0.0,
                            theta: core::f64::consts::FRAC_PI_2,
                        };
                        for gap in [1e-5, 1e-4, 3e-4, 1e-3, 1.5e-3, 3e-3, 5e-3] {
                            if lens_tied(gap, [wall.leave(), rod.leave()], rho).is_none() {
                                continue;
                            }
                            tied += 1;
                            if degrees < 90.0 {
                                away += 1;
                            } else if degrees > 90.0 {
                                towards += 1;
                            }
                            let (most, least) = if wall.leave().bend >= rod.leave().bend {
                                (wall, rod)
                            } else {
                                (rod, wall)
                            };
                            let diff = most.leave().bend - least.leave().bend;
                            let end = 4.0 * scx_num::fmath::tan(gap) / diff;
                            let (low, high) =
                                (most.section(0.0, end, 400), least.section(gap, end, 400));
                            let tag = format!("{wall:?} {rod:?} {gap:e}");
                            assert_eq!((low.len(), high.len()), (401, 401), "{tag}");
                            let part: Vec<f64> =
                                high.iter().zip(&low).map(|(y, x)| y - x).collect();
                            assert!(part.iter().skip(1).any(|&g| g <= 0.0), "{tag}: no crossing");
                            let most = part
                                .iter()
                                .skip(1)
                                .take_while(|&&g| g > 0.0)
                                .fold(0.0, |a: f64, &g| a.max(g));
                            assert!(most <= rho, "{tag}: {most:e}");
                            near = near.max(most / rho);
                        }
                    }
                }
            }
        }
        assert!(
            tied > 100 && towards > 20 && away > 20,
            "{tied} {towards} {away}"
        );
        assert!(near > 0.5, "{near}");
    }

    /// Row PF6787: a rod of 0.5 turned by `w` about a ruling of a cone from 0.5 to 0.05 over 9,
    /// both bending one way, 2.0 against 2.09 to 2.31, the lens between them `w^2 / (2 (k - k'))`
    /// at most: tied at every place from 3e-5 to 1e-3 (5.5e-6), as the readers' spreads widen it,
    /// and not where the lens passes the reach. Surfaces of no known form and the same bends are
    /// tied only where they bend apart enough for any change of theirs.
    #[test]
    fn walls_that_bend_one_way_are_tied_while_the_lens_is_within_the_reach() {
        let rho = 1e-5;
        for z in [0.45, 0.9, 1.35] {
            let slant = scx_num::fmath::atan(0.05);
            let wall = Wall {
                k: scx_num::fmath::cos(slant) / (0.5 - 0.05 * z),
                t: 0.05,
                theta: core::f64::consts::FRAC_PI_2,
            };
            let rod = Wall {
                k: 2.0,
                t: 0.0,
                theta: core::f64::consts::FRAC_PI_2,
            };
            let pair = || [wall.leave(), rod.leave()];
            let spread = 2.0 * (wall.k + rod.k) * rho;
            for w in [3e-5, 1e-4, 3e-4, 1e-3] {
                assert_eq!(
                    lens_tied(w + spread, pair(), rho),
                    Some(Lens::Proved),
                    "{z} {w:e}"
                );
            }
            // the lens at its widest is `w^2 / (2 (k - k'))`
            let limit = (2.0 * (wall.k - rod.k) * rho).sqrt();
            assert_eq!(lens_tied(1.05 * limit, pair(), rho), None, "{z}");
            let any = pair().map(|l| Leave { quadric: None, ..l });
            let want = (z > 1.0).then_some(Lens::Estimated);
            assert_eq!(lens_tied(1e-4 + spread, any, rho), want, "{z}");
        }
    }

    /// Row PF6831: what a cone's bend moves by within `rho` along it is under the allowance
    /// wherever [`Leave::still`] says it is a bound: read off the cone itself, a wall at `s` from
    /// its apex along a ruling, moved every way, its direction square to one edge tangent.
    #[test]
    fn a_cones_bend_moves_by_less_than_its_allowance_where_it_is_still() {
        use scx_num::vector3d::Vec3;
        let (mut still, mut most) = (0, 0.0_f64);
        for t in [0.0_f64, 0.05, 0.6, 1.0, 3.0, 50.0, 2e4] {
            for x in [1e-6, 1e-3, 1.0 / 64.0, 1.0 / 16.0] {
                let rho = 1e-5;
                let k = x / rho / ((1.0 + t) * (1.0 + t));
                let (cos, sin) = (
                    1.0 / scx_num::fmath::hypot(1.0, t),
                    t / scx_num::fmath::hypot(1.0, t),
                );
                // The ruling and the normal at the azimuth `phi`, and the curvature `s` on from the
                // sample; a cylinder's rulings are parallel.
                let at = |phi: f64, s: f64| {
                    let out = Vec3::new(scx_num::fmath::cos(phi), scx_num::fmath::sin(phi), 0.0);
                    let g = out * sin + Vec3::Z * cos;
                    (g, out * cos - Vec3::Z * sin, k / (1.0 + k * t * s))
                };
                let bend = |(g, n, k): (Vec3, Vec3, f64), along: Vec3| {
                    let d = n.cross(along).normalized().unwrap().as_vec();
                    k * (1.0 - d.dot(g) * d.dot(g))
                };
                for degrees in [0.0_f64, 10.0, 45.0, 80.0, 90.0, 135.0] {
                    let (e, c) = scx_num::fmath::sin_cos(degrees.to_radians());
                    let (g, n, _) = at(0.0, 0.0);
                    let along = g * c + n.cross(g) * e;
                    let own = bend(at(0.0, 0.0), along);
                    let leave = Leave {
                        bend: own,
                        kmax: k,
                        quadric: Some(t),
                    };
                    assert!(leave.still(rho * (1.0 - 1e-9)), "{t} {x}");
                    still += 1;
                    for way in 0..24 {
                        let way = f64::from(way) * core::f64::consts::TAU / 24.0;
                        let (up, round) = scx_num::fmath::sin_cos(way);
                        let s = rho * up;
                        // the way round, at the radius nearer the apex: at least as far
                        let r = cos / k * (1.0 + k * t * s.min(0.0));
                        let moved = bend(at(rho * round / r, s), along);
                        let by = (moved - own).abs();
                        assert!(by <= leave.moved(rho), "{t} {x} {degrees} {way}: {by:e}");
                        most = most.max(by / leave.moved(rho));
                    }
                }
            }
        }
        assert!(still > 100 && most > 0.3, "{still} {most}");
        let steep = Leave {
            bend: 1.0,
            kmax: 1.0,
            quadric: Some(2e4),
        };
        assert!(!steep.still(1e-5));
    }
}
