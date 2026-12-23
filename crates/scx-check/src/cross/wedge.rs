// Written for solidcorex. Apache-2.0.
//! A straight touch item that leaves a shared vertex outside a face's corner (row `PF2077`).
//!
//! A cylinder's wall slid aslant is cut on its silhouette: the silhouette ruling's slid
//! plane and the slid bottom rim's wall (an oblique extrusion of the rim arc) are tangent
//! along the rim point's slide, a line through the bottom silhouette vertex `V`. On the
//! plane that line is the face's own edge; on the rim wall it lies outside the face, whose
//! corner at `V` is the wedge between the rim and the wall's section by the cylinder. The
//! line leaves that corner at an angle `theta` (about 19 degrees there), so its points at
//! `s` from `V` lie only about `s sin(theta)` outside the face: within the allowance `a`
//! out to `a / sin(theta)`, past [`super::kept`]'s radius `r_v`, and the touch search reads
//! the stretch as a touch. It is the vertex's: the faces meet nowhere else near `V`.
//!
//! **The hold.** For a line item through (within `r_v` of) a vertex `q` the faces share, with
//! claim `c`, and a face `k` of the pair whose boundary has exactly two edges ending at `q`:
//! on each side `w` of the item's foot of `q` that runs past `kept`'s radius, the first-order
//! departure `sigma0` is the least over the two rims of `sin` of the angle between `w` and
//! the rim's tangent leaving `q` (1 past a right angle), and `sigma = 3 sigma0 / 4` (room for
//! the rims' and the surface's bending). The proof is the face's own signed distance
//! ([`Pair::sd`], 1-Lipschitz with its slack, as the search reads it): at
//! `s_i = s_0 (1 + rho)^i`, `rho = sigma / 2`, from `s_0` (where `kept` stops holding) to
//! the hold's end, each sample is `sd + slack + c <= -sigma s_i`. Between two samples the
//! Lipschitz bound gives `sd <= -(sigma - rho) s_i`, so over the whole stretch every point
//! of the item lies outside face `k` by at least `gamma s`, `gamma = (sigma - rho) / (1 +
//! rho)`: its distance from the face grows away from `q` and it does not come back. The
//! hold's end is `2 (a + c) / gamma + a`, where the search, past it, reads the item at least
//! `2 (a + c)` outside the face and decides it; no tolerance is chosen. The hold's radius
//! (as [`super::held_below`] reads it) is that end plus `a`.
//!
//! **A straight corner** (row `PF6758`). The samples grow as `1 / theta`, so a shallow departure
//! ran out of them and was read as a touch, and past the hold the search cuts such an item
//! as fine. Where face `k` is a plane, or a net asked as its plane, and its two rims at `q` are
//! straight, one step does.
//! From `s_0`, where the vertex's own reach stops, on, it asks that the item is already outside and
//! only gets farther; a line that leaves the corner's half-plane later, having passed over the
//! face first, is not the vertex's however it ends.
//! - *Leaving.* For a unit `m` out of the face, let every edge end `x` the claim is about lie at
//!   `m . (x - q) <= d`. The edges are lines, so all of them do, and the face within `t` of that,
//!   `t` what its pcurves are measured off the edges and its net off its plane. The item's point
//!   at `s` from its foot `f` lies at `m . (f - q) + s m . w`, within its claim `c'`. With
//!   `h = m . w > 0` and `h s_0 > d + t + c' - m . (f - q)` the item is outside at `s_0`, and its
//!   distance past `m`'s line grows by `h` from there on. The rounding of each term is counted.
//! - *Past the whole face.* `m` across one rim, away from the other, and every edge end of the
//!   face: holes, notches and all lie behind it, and the whole item is held.
//! - *Past the corner only.* Else the same of the two rims alone: out across one of them, or, at a
//!   corner of more than half a turn, out across both. The item then meets neither rim past `s_0`, and
//!   no other edge while `s < L - e`, `L` the least distance of those from `q` and `e` how far the foot and
//!   the rims' ends pass from it: its side of the face, read at one point, is its side all along. Held
//!   so far as the rims stay the nearest, `(L - e) / (1 + sin(theta))`, if outside.
//!
//! The item is past the allowance of the rims by the step `s` at which that distance is `5 a / 4`,
//! which must come before either rim ends: an edge that has not left the other face by then is no
//! vertex's contact, and is a touch.
//!
//! **Held only so.** A line item, scored against both faces; a face with exactly two rims at
//! `q`; every sample proved, at most [`SAMPLES`] a side (a departure so shallow it needs more
//! is left to the search). The hold is the item's own: any other item, or an isolated point,
//! keeps `kept`'s radius, so a second touch near `q` is still found, and an item leaving
//! into the corner fails its first sample.

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::math::UnitVec3;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::{Halt, Item, Lean, Pair, Target, box_lower, pcurves_on_curves};
use crate::gaps::lift_to;

/// The most samples one side's proof may take (module doc).
const SAMPLES: usize = 64;

/// The rounding of a length read off a few products and sums, for each unit of their size.
const ROUND: f64 = 32.0 * f64::EPSILON;

/// How an item leaves the line across `m` (module doc, "Leaving").
struct Leaving {
    /// `h`, rounded down.
    rate: f64,
    /// How far outside it is at `s_0`, before `t` is taken off.
    clear: f64,
    /// The step at which it is `5 a / 4` outside, before `t` is added.
    step: f64,
}

impl Leaving {
    /// Of an item from `foot` (relative to the vertex) along `w`, outward `m`, past the points `ends`
    /// (relative to the vertex), its points `off` from where they are read; `None` where it is not
    /// outside at `s0` or does not leave.
    fn of(
        m: Vec3,
        w: Vec3,
        foot: Vec3,
        ends: &[Vec3],
        [s0, off, allowed]: [f64; 3],
    ) -> Option<Self> {
        let rate = m.dot(w) - ROUND;
        let past = ends
            .iter()
            .map(|d| m.dot(*d) + ROUND * d.length())
            .fold(f64::NEG_INFINITY, f64::max);
        let behind = past + off + ROUND * foot.length() - m.dot(foot);
        let clear = rate * s0 * (1.0 - ROUND) - behind;
        let step = (1.25 * allowed + behind) / rate;
        (rate > 0.0 && clear > 0.0 && step.is_finite()).then_some(Self { rate, clear, step })
    }
}

impl Pair<'_> {
    /// The hold of a line item leaving a shared vertex outside a face's corner (module doc):
    /// `(q, radius)` for the first vertex and face that prove it; `None` where none does.
    pub(super) fn wedge_hold(
        &self,
        it: &Item<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Point3, f64)>, Halt> {
        let Curve::Line(line) = it.curve else {
            return Ok(None);
        };
        if !matches!(it.target, Target::Both) {
            return Ok(None);
        }
        let (o, d) = (line.origin(), line.direction());
        let speed = d.length();
        let Some(u) = d.normalized() else {
            return Ok(None);
        };
        let u = u.as_vec();
        let (a, c) = (self.allowed, it.claim);
        for &(q, r) in &self.kept {
            // `kept` holds the points within `r - a` of `q`.
            let held = r - a;
            let along = (q - o).dot(u);
            let foot = o + u * along;
            let off = (foot - q).length();
            let s0 = held - off;
            let t_foot = along / speed;
            // The item runs this far past its foot on each side.
            let reach = [(it.s1 - t_foot) * speed, (t_foot - it.s0) * speed];
            if s0.is_nan() || s0 <= 0.0 || reach.iter().any(|x| x.is_nan() || *x <= -held) {
                continue;
            }
            for k in 0..2 {
                // The claim is three times what the item's points are off by; with it the
                // rounding of the points read here.
                let size = [q, o].map(|p| p.to_vec().length());
                let off = c / 3.0 + ROUND * (size[0] + size[1] + along.abs());
                if let Some(radius) =
                    self.straight_wedge(k, q, foot, u, s0, reach, held, [c, off], budget, stop)?
                {
                    return Ok(Some((q, radius)));
                }
                let Some(rims) = self.rims_at(k, q, held) else {
                    continue;
                };
                if let Some(radius) =
                    self.wedge_side(k, foot, u, rims, s0, reach, c, budget, stop)?
                {
                    return Ok(Some((q, radius)));
                }
            }
        }
        Ok(None)
    }

    /// The hold's radius where face `k` is flat with two straight rims at `q` (module doc, "A
    /// straight corner").
    #[allow(clippy::too_many_arguments)]
    fn straight_wedge(
        &self,
        k: usize,
        q: Point3,
        foot: Point3,
        u: Vec3,
        s0: f64,
        reach: [f64; 2],
        held: f64,
        [c, item_off]: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, Halt> {
        let (Some(face), Some(bounds)) = (self.faces.get(k), self.bounds.get(k)) else {
            return Ok(None);
        };
        // How far the face is off its plane.
        let off = match (face.surface(), self.flat.get(k)) {
            (Surface::Plane(_), _) => 0.0,
            (_, Some(Some((Lean::Plane(_, Some(off)), _)))) => *off,
            _ => return Ok(None),
        };
        if !pcurves_on_curves(*face) {
            return Ok(None);
        }
        let mut rims = Vec::with_capacity(2);
        let mut miss = (foot - q).length();
        // The least distance of the other edges, and of the rims' far ends; the edges' ends,
        // while every one is a line.
        let (mut others, mut ends) = (f64::INFINITY, f64::INFINITY);
        let mut corners = Some(Vec::with_capacity(2 * bounds.len()));
        for b in bounds.iter() {
            let [p0, p1] = [b.over.min(), b.over.max()].map(|t| b.curve.point(t));
            match &mut corners {
                Some(all) if matches!(b.curve, Curve::Line(_)) => all.extend([p0 - q, p1 - q]),
                _ => corners = None,
            }
            let at = [p0, p1].map(|p| (p - q).length());
            if at.iter().all(|&d| d > held) {
                others = others.min(box_lower(q, &b.bx));
                continue;
            }
            let (true, Some(d)) = (matches!(b.curve, Curve::Line(_)), (p1 - p0).normalized())
            else {
                return Ok(None);
            };
            miss = miss.max(at[0].min(at[1]));
            ends = ends.min(at[0].max(at[1]));
            // The direction out of the vertex, the end there and the far end.
            rims.push(if at[0] <= at[1] {
                (d.as_vec(), p0 - q, p1 - q)
            } else {
                (d.as_vec() * -1.0, p1 - q, p0 - q)
            });
        }
        let [(x, x0, x1), (y, y0, y1)] = rims[..] else {
            return Ok(None);
        };
        // The unit vector across rim `t`, away from `o`.
        let across = |t: Vec3, o: Vec3| (t * o.dot(t) - o).normalized().map(UnitVec3::as_vec);
        let (Some(mx), Some(my)) = (across(x, y), across(y, x)) else {
            return Ok(None);
        };
        let from = foot - q;
        // How far the hold is proved, and how far the item runs.
        let (mut proved, mut runs) = (f64::INFINITY, 0.0_f64);
        // Each side's way out, and the face's side to read on it, where the hold is local.
        let mut ways = Vec::with_capacity(2);
        for (w, reach) in [(u, reach[0]), (u * -1.0, reach[1])] {
            if reach <= s0 {
                continue;
            }
            runs = runs.max(reach);
            let of = |m: Vec3, ends: &[Vec3]| {
                Leaving::of(m, w, from, ends, [s0, item_off, self.allowed])
            };
            let best = |ends: &[Vec3]| {
                [of(mx, ends), of(my, ends)]
                    .into_iter()
                    .flatten()
                    .max_by(|a, b| a.clear.total_cmp(&b.clear))
            };
            if let Some(way) = corners.as_deref().and_then(best).filter(|x| x.step < ends) {
                ways.push((way, None));
                continue;
            }
            // Out across one rim, both behind it; or across both, each behind its own.
            let way = best(&[x0, x1, y0, y1]).or_else(|| {
                let one = of(mx * -1.0, &[x0, x1, y0])?;
                let two = of(my * -1.0, &[y0, y1, x0])?;
                Some(Leaving {
                    rate: one.rate.min(two.rate),
                    clear: one.clear.min(two.clear),
                    step: one.step.max(two.step),
                })
            });
            let Some(way) = way else {
                return Ok(None);
            };
            let sin = [x, y]
                .iter()
                .map(|t| {
                    if w.dot(*t) <= 0.0 {
                        1.0
                    } else {
                        w.cross(*t).length()
                    }
                })
                .fold(1.0_f64, f64::min);
            ways.push((way, Some((w, (others - miss) / (1.0 + sin)))));
        }
        // How far the face's boundary is off its edges, asked as finely as the least clearance
        // needs: the gaps' allowance is as wide as the vertex's reach, and would leave none.
        // perf: PF6758: one certified lift of each edge of the face, for an item that leaves a
        // shared corner and is outside already where the vertex's reach ends.
        let clear = ways.iter().map(|x| x.0.clear).fold(f64::INFINITY, f64::min) - off;
        if ways.is_empty() || clear <= 0.0 {
            return Ok(None);
        }
        let mut laid = off;
        for e in face.uses() {
            stop.check().map_err(|_| Halt::Cancelled)?;
            let Some(l) = lift_to(e, 0.25 * clear) else {
                return Ok(None);
            };
            laid = laid.max(l + off);
        }
        for (way, local) in ways {
            let to = way.step + laid / way.rate;
            if way.clear <= laid || to.is_nan() || to >= ends {
                return Ok(None);
            }
            let Some((w, near)) = local else {
                continue;
            };
            if near.is_nan() || to >= near {
                return Ok(None);
            }
            stop.check().map_err(|_| Halt::Cancelled)?;
            budget.charge(1).map_err(|_| Halt::Exhausted)?;
            let (sd, gap, _) = self.sd(k, foot + w * to, budget, stop)?;
            let need = sd.hi + 2.0 * gap + c;
            if need.is_nan() || need >= 0.0 {
                return Ok(None);
            }
            proved = proved.min(near);
        }
        // One radius for both sides: the whole item, or the nearer of the two limits.
        let end = proved.min(runs);
        Ok((end > 0.0).then_some(end + self.allowed))
    }

    /// The unit tangents of face `k`'s two boundary edges leaving `q` (an end within `held`
    /// of it); `None` unless there are exactly two.
    pub(super) fn rims_at(&self, k: usize, q: Point3, held: f64) -> Option<[Vec3; 2]> {
        let mut out = Vec::with_capacity(2);
        for b in self.bounds.get(k)?.iter() {
            for (t, side, sign) in [
                (b.over.min(), Approach::Above, 1.0),
                (b.over.max(), Approach::Below, -1.0),
            ] {
                if (b.curve.point(t) - q).length() <= held {
                    let jet = b.curve.jet::<1>(t, side);
                    out.push(jet.d[0].normalized()?.as_vec() * sign);
                }
            }
        }
        let [x, y] = out[..] else {
            return None;
        };
        Some([x, y])
    }

    /// The hold's radius for face `k` (module doc): each side of the item past `s0` proved
    /// outside the face out to the hold's end, or `None`.
    #[allow(clippy::too_many_arguments)]
    fn wedge_side(
        &self,
        k: usize,
        foot: Point3,
        u: Vec3,
        rims: [Vec3; 2],
        s0: f64,
        reach: [f64; 2],
        c: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, Halt> {
        let a = self.allowed;
        // Each side's direction, departure and the end its proof must reach.
        let mut sides = Vec::with_capacity(2);
        for (w, reach) in [(u, reach[0]), (u * -1.0, reach[1])] {
            if reach <= s0 {
                continue;
            }
            let sin0 = rims
                .iter()
                .map(|t| {
                    let cos = w.dot(*t);
                    if cos <= 0.0 {
                        1.0
                    } else {
                        w.cross(*t).length()
                    }
                })
                .fold(1.0_f64, f64::min);
            let sigma = 0.75 * sin0;
            let rho = 0.5 * sigma;
            let gamma = (sigma - rho) / (1.0 + rho);
            if gamma.is_nan() || gamma <= 0.0 {
                return Ok(None);
            }
            sides.push((w, reach, sigma, rho, 2.0 * (a + c) / gamma + a));
        }
        let end = sides.iter().map(|x| x.4).fold(0.0_f64, f64::max);
        if sides.is_empty() || !end.is_finite() {
            return Ok(None);
        }
        for &(w, reach, sigma, rho, _) in &sides {
            let last = end.min(reach);
            let mut s = s0;
            for n in 0.. {
                if n >= SAMPLES {
                    return Ok(None);
                }
                stop.check().map_err(|_| Halt::Cancelled)?;
                budget.charge(1).map_err(|_| Halt::Exhausted)?;
                let (sd, gap, _) = self.sd(k, foot + w * s, budget, stop)?;
                let need = sd.hi + 2.0 * gap + c;
                if need.is_nan() || need > -sigma * s {
                    return Ok(None);
                }
                if s >= last {
                    break;
                }
                s = (s * (1.0 + rho)).min(last);
            }
        }
        Ok(Some(end + a))
    }
}
