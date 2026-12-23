// Written for solidcorex. Apache-2.0.
//! How far an arc from a node is shown to stay within both extents (row PF6453).
//!
//! The points a first step from a node ends at say nothing of the way to them: a patch may turn
//! back in its parameter, so the arc leaves the extent and comes back. A step over that would
//! join two arcs across the gap, and take the seed the second starts from. So the way is
//! enclosed, not looked at. By the node, no curve on the surfaces of twice the step's length
//! gets to an edge ([`March::clear_about`]). From there, or from the resolution on, the arc is
//! taken in pieces between two planes across its direction, each from a solved point of it, with
//! its parameters' rates enclosed over a box it is shown not to leave ([`March::rates_along`]).
//!
//! An arc past an edge by no more than the coincidence counts as within: there each of its
//! points has a point of the extent within the coincidence, as an edge only touched has
//! ([`March::touches`]). So does its start within the resolution of the node, or within the
//! node's own distance to the curve: that part stands for the node.

use super::{
    Corr, Fix, Frame, Ivl, March, NEAR, Point2, Point3, SsiError, State, Vec2, Vec3, ahead,
    certify, coord, frame, iv, up,
};

/// A piece of the way is cut no shorter than this share of its distance from the node.
const LEAST_SHARE: f64 = 1.0 / 256.0;

/// A solved point of the arc is this share of the coincidence from it at most.
const POINT: f64 = 1.0 / 64.0;

/// How far along its direction an arc from a node is shown to stay within the extents.
#[derive(Debug)]
pub(super) struct Held {
    /// Shown to here, a distance along the direction.
    pub(super) to: f64,
    /// It is past an edge by more than the coincidence soon after.
    pub(super) left: bool,
    /// Not decided past `to`.
    stuck: bool,
    /// Followed to here: past `to` where it runs on neither shown within the coincidence of an
    /// edge nor past it by more.
    seen: f64,
    /// The arc's point at `seen`; `None` before the first piece.
    at: Option<Box<State>>,
    /// The next piece's length as a share of `seen`.
    share: f64,
    /// The pieces' ends and where the arc's parameters are in each.
    pieces: Vec<(f64, [[Ivl; 2]; 2])>,
}

impl Held {
    /// Whether nothing is decided past [`Self::to`].
    pub(super) const fn stuck(&self) -> bool {
        self.stuck
    }

    /// Whether nothing past [`Self::to`] can be shown within the extents any more.
    pub(super) fn ended(&self) -> bool {
        self.left || self.stuck || self.seen > self.to
    }

    /// Whether the point at `uv`, `h` along the direction, is where the arc is shown to be,
    /// within `reach` in each parameter.
    pub(super) fn holds(
        &self,
        uv: &[Point2; 2],
        h: f64,
        reach: impl Fn(usize, usize) -> f64,
    ) -> bool {
        if h > self.to {
            return false;
        }
        let Some((_, bx)) = self.pieces.iter().find(|(end, _)| h <= *end) else {
            return true;
        };
        bx.iter().enumerate().all(|(k, b)| {
            b.iter().enumerate().all(|(axis, i)| {
                let (x, e) = (coord(uv, k, axis), reach(k, axis));
                x >= i.lo - e && x <= i.hi + e
            })
        })
    }
}

impl March<'_, '_> {
    /// The arc from the node at `at` along `d` before any piece of it: shown within the
    /// extents to the greatest halving of `far` that [`Self::clear_about`] shows.
    pub(super) fn held_about(&self, at: &[Point2; 2], far: f64) -> Held {
        let mut to = far;
        while to >= self.res && !self.clear_about(at, 2.0 * to) {
            to *= 0.5;
        }
        let to = if to >= self.res { to } else { 0.0 };
        Held {
            to,
            seen: to,
            left: false,
            stuck: false,
            at: None,
            share: 0.5,
            pieces: Vec::new(),
        }
    }

    /// Whether no curve on either surface from `at`, `l` long, gets to an edge or a seam of its
    /// extent: over a box within the extent no parameter moves faster than `|S_v| / |S_u x S_v|`
    /// (and the like), nor so out of the box in `l`.
    fn clear_about(&self, at: &[Point2; 2], l: f64) -> bool {
        let Some(st) = self.state(*at) else {
            return false;
        };
        (0..2).all(|k| {
            let sd = self.side(k);
            let Some(j) = st.j.get(k) else { return false };
            let area = j.su.cross(j.sv).length();
            let room = [j.sv, j.su].map(|s| 1.5 * l * s.length() / area);
            let [ru, rv] = room;
            let bx = [(0, ru), (1, rv)].map(|(axis, r)| {
                let x = coord(at, k, axis);
                Ivl::new(x - r, x + r)
            });
            let [bu, bv] = bx;
            let within = |b: Ivl, axis: usize| b.lo >= sd.lo(axis) && b.hi <= sd.hi(axis);
            if !(within(bu, 0) && within(bv, 1)) {
                return false;
            }
            let Some([su, sv]) = sd.n.as_deref().and_then(|n| certify::firsts(n, bx)) else {
                return false;
            };
            let area = su.cross(sv).norm().lo;
            area > 0.0
                && [(sv, ru), (su, rv)]
                    .iter()
                    .all(|(s, r)| up(up(s.norm().hi / area) * l) < *r)
        })
    }

    /// The point of the arc `x` along `d` from `np`, solved from `guess`. Near the node the
    /// surfaces' gap says little of the distance to the arc, which is the gap over the sine of
    /// their angle: that is held to [`POINT`] of the coincidence.
    fn arc_point(&self, np: Point3, d: Vec3, guess: [Point2; 2], x: f64) -> Option<Box<State>> {
        let fix = Fix::Free {
            x0: np + d * x,
            n: d,
        };
        let off = POINT * self.tol;
        let Corr::Done(q) = self.correct_to(guess, fix, self.tol, off) else {
            return None;
        };
        let [ja, jb] = &q.j;
        let sin = ja.normal()?.cross(jb.normal()?).length();
        (q.gap <= off * sin).then_some(q)
    }

    /// How far the arc's parameters may be from a solved point's, as a share of a length's in
    /// them: the surfaces' gap there, and its rounding, over the sine of their angle; four times
    /// that, for a patch whose parameter lines are not square to each other.
    fn point_error(st: &State) -> f64 {
        let [ja, jb] = &st.j;
        let (Some(na), Some(nb)) = (ja.normal(), jb.normal()) else {
            return f64::INFINITY;
        };
        let size = ja.p.max_dimension().max(jb.p.max_dimension());
        4.0 * (st.gap + 16.0 * f64::EPSILON * size) / na.cross(nb).length()
    }

    /// The coincidence in surface `k`'s parameter across `axis` at `st`.
    fn coincidence(&self, st: &State, k: usize, axis: usize) -> f64 {
        self.uv_tol(st, k, axis) / NEAR
    }

    /// Takes `held`, of the arc from node `n` at `at` along `d` with the uv velocities `vel`,
    /// on to `to`, or to where the arc leaves or nothing is shown.
    ///
    /// perf: a solve and two enclosures of first partials a piece, about two pieces a doubling
    /// of the distance from the node; none where the node is clear of the edges.
    pub(super) fn hold(
        &mut self,
        held: &mut Held,
        n: usize,
        d: Vec3,
        at: &[Point2; 2],
        vel: &[Vec2; 2],
        to: f64,
    ) -> Result<(), SsiError> {
        let Some((np, err)) = self.nodes.get(n).map(|r| (r.point, r.err)) else {
            return Ok(());
        };
        while held.seen < to && !held.left && !held.stuck {
            self.budget.charge(1)?;
            self.stop.check()?;
            let Some(p) = held.at.take() else {
                // The first point: where the node is clear to, or the first past what stands
                // for the node.
                let clear = held.to >= self.res;
                let mut x = if clear { held.to } else { self.res };
                let least = 2.0 * self.res.max(err);
                let mut first = self.arc_point(np, d, ahead(at, vel, x), x);
                while first.is_none() && !clear && 2.0 * x <= least {
                    self.budget.charge(1)?;
                    x *= 2.0;
                    first = self.arc_point(np, d, ahead(at, vel, x), x);
                }
                match first {
                    Some(p) if self.off_edges(&p) < -1.0 / NEAR => held.left = true,
                    Some(p) => {
                        (held.to, held.seen) = (x, x);
                        held.at = Some(p);
                    }
                    None => held.stuck = true,
                }
                continue;
            };
            let most = held.share * held.seen;
            // The last piece ends at `to` itself.
            let (x, dx) = if held.seen + most < to {
                (held.seen + most, most)
            } else {
                (to, to - held.seen)
            };
            if let Some((q, bx)) = self.piece(np, d, &p, x, dx) {
                let on_edge = held.seen > held.to;
                let off = self.off_edges(&q);
                if off < -1.0 / NEAR {
                    held.left = true;
                    continue;
                }
                if !on_edge && self.within_coincidence(&bx, &p, &q) {
                    held.pieces.push((x, bx));
                    (held.to, held.seen) = (x, x);
                    held.share = (2.0 * held.share).min(0.5);
                    held.at = Some(q);
                    continue;
                }
                // About a coincidence past the edge, where neither can be shown: followed on, no
                // more of it held, until it is clearly out. Back toward the edge: undecided.
                if off > -0.5 / NEAR && on_edge {
                    held.stuck = true;
                    continue;
                }
                if off < -0.5 / NEAR && held.share <= 0.0625 {
                    held.seen = x;
                    held.at = Some(q);
                    continue;
                }
            }
            held.at = Some(p);
            held.share *= 0.5;
            held.stuck = held.share < LEAST_SHARE;
        }
        Ok(())
    }

    /// The arc's next point, `x` along `d` from the node at `np` and `dx` past `p`, and where
    /// its parameters are on the way; `None` where that is not shown.
    ///
    /// The point solved is the arc's own: on the plane across `d` through it, the crossings of
    /// the two surfaces in the box follow each other with the sign of `(N_A x N_B) . d` changing,
    /// and [`Self::rates_along`] shows one sign at all of them, so there is one.
    fn piece(
        &self,
        np: Point3,
        d: Vec3,
        p: &State,
        x: f64,
        dx: f64,
    ) -> Option<(Box<State>, [[Ivl; 2]; 2])> {
        let toward = |st: &State| {
            let f = frame(st)?;
            let along = f.t.dot(d);
            (along != 0.0).then(|| f.vel.map(|v| v * (1.0 / along)))
        };
        let v = toward(p)?;
        let q = self.arc_point(np, d, ahead(&p.uv, &v, dx), x)?;
        let w = toward(&q)?;
        let error = Self::point_error(p);
        let mut bx = [[Ivl::whole(); 2]; 2];
        for (k, b) in bx.iter_mut().enumerate() {
            for (axis, i) in b.iter_mut().enumerate() {
                let (a, b) = (coord(&p.uv, k, axis), coord(&q.uv, k, axis));
                let of = |v: &[Vec2; 2]| v.get(k).map(|v| if axis == 0 { v.x } else { v.y });
                let turn = (of(&w)? - of(&v)?).abs() * dx;
                // Room for the solved point's own error twice over, and aside for an eighth of the
                // piece: the arms of a node may be close, so it shrinks with the piece.
                let aside = (2.0 * error + 0.125 * dx) * self.coincidence(p, k, axis) / self.tol;
                let r = 0.25 * ((b - a).abs() + turn) + aside;
                *i = Ivl::new(a.min(b) - r, a.max(b) + r);
            }
        }
        if (0..2).any(|k| self.side(k).n.is_none()) {
            let on = self.read_way(d, p, &q)?;
            return Some((q, on));
        }
        let rates = self.rates_along(bx, p, d)?;
        let way = iv(up((q.p - p.p).dot(d)).max(0.0));
        let way = Ivl::new(0.0, way.hi);
        let mut on = bx;
        for (k, (b, r)) in on.iter_mut().zip(rates).enumerate() {
            for (axis, (i, r)) in b.iter_mut().zip(r).enumerate() {
                let x = coord(&p.uv, k, axis);
                let e = error * self.coincidence(p, k, axis) / self.tol;
                let to = Ivl::new(x - e, x + e) + r * way;
                if !(to.lo > i.lo && to.hi < i.hi) {
                    return None;
                }
                *i = to;
            }
        }
        Some((q, on))
    }

    /// Where the arc's parameters are from `p` to `q` where a surface has no NURBS form to
    /// enclose: under the sampled rule alone, the hulls of the step's uv cubics where the step
    /// passes the pin's span test ([`Self::span_reads`], `Owed::MarchCert`'s arm).
    fn read_way(&self, d: Vec3, p: &State, q: &State) -> Option<[[Ivl; 2]; 2]> {
        let (fp, fq): (Frame, Frame) = (frame(p)?, frame(q)?);
        let sign = if fp.t.dot(d) >= 0.0 { 1.0 } else { -1.0 };
        if !self.rule.samples() || !self.span_reads(p, &fp, q, &fq, sign) {
            return None;
        }
        let third = sign * (q.p - p.p).length() / 3.0;
        let from = ahead(&p.uv, &fp.vel, third);
        let to = ahead(&q.uv, &fq.vel, -third);
        let hull = |k: usize, axis: usize| {
            let on = [&p.uv, &from, &to, &q.uv].map(|uv| iv(coord(uv, k, axis)));
            on.into_iter().reduce(Ivl::hull).unwrap_or(Ivl::whole())
        };
        Some([0, 1].map(|k| [hull(k, 0), hull(k, 1)]))
    }

    /// The uv rates over the box `bx` of the intersection's curves, per length along the unit
    /// `d`: `None` where one may run square to it. A curve that starts in the box goes on in it,
    /// and forward along `d`, as long as these rates do not take it out.
    ///
    /// The tangent is `N_A x N_B`, scaled to go 1 along `d`: `T = d + a e + b f` with `e` and
    /// `f` square to `d`, so only what the curve goes aside is enclosed by a quotient. On each
    /// surface `u' = (T x S_v) . N / |N|^2` and `v' = (S_u x T) . N / |N|^2`.
    fn rates_along(&self, bx: [[Ivl; 2]; 2], p: &State, d: Vec3) -> Option<[[Ivl; 2]; 2]> {
        let first = |k: usize| certify::firsts(self.side(k).n.as_deref()?, *bx.get(k)?);
        let (sa, sb) = (first(0)?, first(1)?);
        let t = match self.tangent_about(bx, p) {
            Some(t) => t,
            None => sa[0].cross(sa[1]).cross(sb[0].cross(sb[1])),
        };
        let e = Vec3::from(d.normalized()?.any_perp());
        let f = d.cross(e);
        let of = |v: Vec3| v.map(iv);
        let along = t.dot(of(d));
        if !(along.lo > 0.0 || along.hi < 0.0) {
            return None;
        }
        let (a, b) = (t.dot(of(e)) / along, t.dot(of(f)) / along);
        let part = |d: f64, e: f64, f: f64| iv(d) + a * iv(e) + b * iv(f);
        let t = Vec3::new(
            part(d.x, e.x, f.x),
            part(d.y, e.y, f.y),
            part(d.z, e.z, f.z),
        );
        let rates = |[u, v]: [Vec3<Ivl>; 2]| {
            let n = u.cross(v);
            let size = n.x.square() + n.y.square() + n.z.square();
            [t.cross(v).dot(n) / size, u.cross(t).dot(n) / size]
        };
        let r = [rates(sa), rates(sb)];
        r.iter().flatten().all(|r| r.is_finite()).then_some(r)
    }

    /// `N_A x N_B` at the intersection's points in the box `bx` about `p`: `None` where a
    /// surface's first partials jump there.
    ///
    /// Near a node of two surfaces that bend alike the normals part by far less than each turns
    /// over the box, and enclosed apart they decide nothing. So it is read from its value at `p`
    /// by the mean value theorem, `T(p) + T_a da + T_b db`, and `db` goes with `da`, as the two
    /// points are one: `B db = g + A da`, `A` and `B` the first partials over the box and `g` the
    /// gap at `p`. With any left inverse `P` of `B`, `db = P (g + A da) + (1 - P B) db`; then
    /// `T_a + T_b P A` holds the difference of the two bends.
    fn tangent_about(&self, bx: [[Ivl; 2]; 2], p: &State) -> Option<Vec3<Ivl>> {
        let [na, nb] = [self.side(0).n.as_deref()?, self.side(1).n.as_deref()?];
        let ([ba, bb], [ua, ub]) = (bx, p.uv);
        let at = |n, uv: Point2| certify::firsts(n, [iv(uv.x), iv(uv.y)]);
        let ([au0, av0], [bu0, bv0]) = (at(na, ua)?, at(nb, ub)?);
        let (ja, jb) = (certify::seconds(na, ba)?, certify::seconds(nb, bb)?);
        let ([au, av, ..], [bu, bv, ..]) = (ja, jb);
        let (n_a, n_b) = (au.cross(av), bu.cross(bv));
        // The normals' partials.
        let turns = |[u, v, uu, uv, vv]: [Vec3<Ivl>; 5]| {
            [uu.cross(v) + u.cross(uv), uv.cross(v) + u.cross(vv)]
        };
        let ta = turns(ja).map(|n| n.cross(n_b));
        let tb = turns(jb).map(|n| n_a.cross(n));
        // The left inverse of `B` at its middle.
        let [mu, mv] = [bu, bv].map(|v| v.map(Ivl::mid));
        let (e, f, g) = (mu.dot(mu), mu.dot(mv), mv.dot(mv));
        let det = e * g - f * f;
        if det.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return None;
        }
        let inv = [
            (mu * g - mv * f) * (1.0 / det),
            (mv * e - mu * f) * (1.0 / det),
        ];
        let inv = inv.map(|v| v.map(iv));
        let size = p.j.iter().fold(0.0_f64, |m, j| m.max(j.p.max_dimension()));
        let gap = up(p.gap + 16.0 * f64::EPSILON * size);
        let gap = Vec3::splat(Ivl::new(-gap, gap));
        let step = |b: [Ivl; 2], at: Point2| [b[0] - iv(at.x), b[1] - iv(at.y)];
        let (da, db) = (step(ba, ua), step(bb, ub));
        // `T_b P`, of a displacement.
        let by = |w: Vec3<Ivl>| tb[0] * inv[0].dot(w) + tb[1] * inv[1].dot(w);
        let mut t = au0.cross(av0).cross(bu0.cross(bv0)) + by(gap);
        for ((ta, a), d) in ta.into_iter().zip([au, av]).zip(da) {
            t = t + (ta + by(a)) * d;
        }
        for ((tb, b), d) in tb.into_iter().zip([bu, bv]).zip(db) {
            t = t + (tb - by(b)) * d;
        }
        t.to_array().iter().all(|x| x.is_finite()).then_some(t)
    }

    /// Whether the arc from `p` to `q`, its parameters in `bx`, is past no edge by more than the
    /// coincidence. A seam is no edge.
    fn within_coincidence(&self, bx: &[[Ivl; 2]; 2], p: &State, q: &State) -> bool {
        bx.iter().enumerate().all(|(k, b)| {
            let sd = self.side(k);
            b.iter().enumerate().all(|(axis, i)| {
                let e = self
                    .coincidence(p, k, axis)
                    .min(self.coincidence(q, k, axis));
                sd.seam.get(axis).copied().unwrap_or(false)
                    || (i.lo >= sd.lo(axis) - e && i.hi <= sd.hi(axis) + e)
            })
        })
    }
}
