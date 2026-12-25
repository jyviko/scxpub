// Written for solidcorex. Apache-2.0.
//! Which spans of its surface a held chamfer's section runs over (row `PF1992`, t2 1245A).
//!
//! The section of a surface by the station's plane is read at a few nodes along its chord. On a
//! surface of many spans (a net, a sweep of a spline) a span between two nodes is one no node says
//! anything of: a rib narrower than the nodes' spacing adds nothing to the length and hides nothing
//! from the chord. [`cover`] follows the section from its foot to its start and gives the places it
//! crosses from one span to the next, so each span it runs over has nodes of its own.
//!
//! It is followed in stretches. A stretch is taken only where a box of parameters is proved to hold
//! it: the section's rates by `tau`, from the surface's first partials enclosed over the box, do not
//! carry it out of the box from the stretch's end. In a direction the rate has one sign in, the
//! section meets each knot line between the stretch's ends once and no other. In one where it has
//! none, no line may be in the box, but for one the section is shown to run along, and one the box
//! reaches past so little that the span beyond cannot have left the one before by more than a
//! [`GROWN`] part of itself: a section that touches a line. A stretch that shows neither is halved. What is still not known at [`SHORTEST`] is not
//! known, and the section does not read.
//!
//! Where no crossing of a line is found in a stretch, one of its ends stands for it only where the
//! section is shown to run along the line, or to cross it no farther off than a node may stand
//! ([`runs_along`], [`Graph::crossing`]); else the stretch is halved. Such a section is read
//! on the span above the line. The line's points are both spans'
//! own, so the length is the same from either side, on a crease too.
//!
//! What is left to the nodes is the quadrature's error on spans they stand in, stated as sampled
//! (`Owed::ChamferAlong`).

use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Boundary, ParamAxis};

use super::{ABOVE, Work};
use crate::enclose::nurbs_jet_parts;
use crate::patch::Patch;
use crate::{Definition, Generator, Surface};

/// The shortest stretch the section is followed in, as a part of its chord.
const SHORTEST: f64 = 1.0 / 4096.0;

/// The shortest beside a pole, where the parameters turn the faster the nearer the section comes.
const SHORTEST_BY_POLE: f64 = 1.0 / 65536.0;

/// How many of those the way past a pole itself is, of which no box can say anything: a thousandth of
/// the chord.
const PAST_POLE: f64 = 64.0;

/// The part of its size a span may have grown apart from the one before it as far past their line as a
/// box reaches, and still count as not run over: where they agree up to their `c`th derivative it is
/// the depth, as a part of the span's width, to the power of `c + 1`.
const GROWN: f64 = 1e-6;

/// Two crossings nearer than this along the chord are asked whether they are one place
/// ([`Graph::one_place`]); farther ones have room for the nodes between them.
const CLOSE: f64 = 1e-9;

/// Of the steps that close a bracket on a crossing ([`Graph::crossing`]) each this-many-th halves it.
const HALVED: usize = 6;

/// How many steps such a bracket is given: fifty halvings, a metre to under [`WALKED`].
const CLOSING: usize = 50 * HALVED;

/// The surface read at a node's parameters: its two plane equations there, the inverse of their
/// Jacobian, the point and the first partials.
#[derive(Clone, Copy)]
pub(super) struct Read {
    pub(super) g: [f64; 2],
    pub(super) inv: [f64; 4],
    pub(super) p: Vec3,
    su: Vec3,
    sv: Vec3,
}

/// How far, in millimetres, a node may stand from its two planes: Newton's own ending is far under
/// it, and a start in another part of the net does not come near it.
pub(super) const WALKED: f64 = 1e-9;

/// The section of `s` by the plane through `c` square to `d`, from `from`, as a graph over its chord
/// `e`: the point at `tau` solves `(P - c) . d = 0`, `(P - from) . e = tau |e|^2`.
pub(super) struct Graph<'a> {
    pub(super) s: &'a Surface,
    c: Vec3,
    d: Vec3,
    from: Vec3,
    e: Vec3,
    ee: f64,
}

/// A place on the section: its `tau`, the parameters and what is read there.
pub(super) type Place = (f64, Point2, Read);

impl<'a> Graph<'a> {
    /// Of the section from `from` to the foot at `uv`; `None` where the foot has no point.
    pub(super) fn new(
        s: &'a Surface,
        (c, d): (Vec3, Vec3),
        from: Vec3,
        uv: Point2,
    ) -> Option<Self> {
        // the chord in the section's plane: a foot off it, as one of Newton's starts is, would
        // else ask for nodes the surface has no point at
        let e = s.jet::<1>(uv, ABOVE).get(0, 0)? - from;
        let e = e - d * (e.dot(d) / d.dot(d));
        let ee = e.dot(e);
        Some(Self {
            s,
            c,
            d,
            from,
            e,
            ee,
        })
    }

    /// The system at `uv` for the node `tau`, on the piece `side` picks.
    pub(super) fn read(&self, uv: Point2, tau: f64, side: [Approach; 2]) -> Option<Read> {
        let j = self.s.jet::<1>(uv, side);
        let (p, su, sv) = (j.get(0, 0)?, j.get(1, 0)?, j.get(0, 1)?);
        let Self {
            c, d, from, e, ee, ..
        } = *self;
        let g = [(p - c).dot(d), (p - from).dot(e) - tau * ee];
        let (a, b, cc, dd) = (su.dot(d), sv.dot(d), su.dot(e), sv.dot(e));
        let det = a * dd - b * cc;
        (det != 0.0 && det.is_finite()).then_some(Read {
            g,
            inv: [dd / det, -b / det, -cc / det, a / det],
            p,
            su,
            sv,
        })
    }

    /// `dP/dtau` where `at` was read.
    pub(super) fn along(&self, at: &Read) -> Vec3 {
        at.su * (at.inv[1] * self.ee) + at.sv * (at.inv[3] * self.ee)
    }

    /// Newton from `x` onto the node's point, and the system there; `None` where it does not settle.
    pub(super) fn settled(&self, mut x: Point2, node: f64) -> Option<Place> {
        for _ in 0..8 {
            let Read { g, inv, .. } = self.read(x, node, ABOVE)?;
            let du = inv[0] * g[0] + inv[1] * g[1];
            let dv = inv[2] * g[0] + inv[3] * g[1];
            x = Point2::new(x.x - du, x.y - dv);
            if du.abs() + dv.abs() <= f64::EPSILON * (1.0 + x.x.abs() + x.y.abs()) {
                break;
            }
        }
        let at = self.read(x, node, ABOVE)?;
        let off = (at.g[0].abs() / self.d.length()).max(at.g[1].abs() / self.ee.sqrt());
        (off <= WALKED + 64.0 * f64::EPSILON * at.p.length()).then_some((node, x, at))
    }

    /// The parameters the tangent at `now` runs to at the node `to`.
    pub(super) fn ahead(&self, (tau, x, at): &Place, to: f64) -> Point2 {
        let step = to - tau;
        Point2::new(
            x.x + at.inv[1] * step * self.ee,
            x.y + at.inv[3] * step * self.ee,
        )
    }

    /// The node `to` from the place `now`: Newton from the tangent's end, or from the surface's point
    /// nearest where a step in space comes to. Where the section passes beside a pole of a net the
    /// parameters of two nodes on either side are far apart, and only the second finds it.
    pub(super) fn node(&self, now: &Place, to: f64, work: &mut Work<'_>) -> Option<Place> {
        if let Some(found) = self.settled(self.ahead(now, to), to) {
            return Some(found);
        }
        let (tau, _, at) = now;
        let near = Point3::ORIGIN + at.p + self.along(at) * (to - tau);
        let start = work.foot(self.s, near)?;
        self.settled(start, to)
    }

    /// The section's rates in the parameters over the box `[u, v]`: `None` where the partials are not
    /// enclosed there or the section may turn square to its chord.
    fn rates(&self, cut: &Cut, [u, v]: [Ivl; 2], work: &mut Work<'_>) -> Option<[Ivl; 2]> {
        let over = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)?;
        let [d, e] = [self.d, self.e].map(|w| w.map(Ivl::from));
        let ee = Ivl::from(self.ee);
        let (mut out, mut sign): (Option<[Ivl; 2]>, Option<bool>) = (None, None);
        // span by span, and their hull last: the speeds of a thin span and of the wide one beside it
        // have no quotient worth reading once they are one interval (t2 1246W)
        for (su, sv) in cut.partials(self.s, over, work)? {
            let (a, b, cc, dd) = (su.dot(d), sv.dot(d), su.dot(e), sv.dot(e));
            let det = a * dd - b * cc;
            // one way round on every span: where two of them fold, no graph goes on past their line
            let up = det.lo > 0.0;
            if !(up || det.hi < 0.0) || sign.is_some_and(|s| s != up) {
                return None;
            }
            sign = Some(up);
            let [ru, rv] = [-(b / det * ee), a / det * ee];
            if !(ru.is_finite() && rv.is_finite()) {
                return None;
            }
            out = Some(out.map_or([ru, rv], |[u, v]| [u.hull(ru), v.hull(rv)]));
        }
        out
    }

    /// Whether a pole of the surface is within `reach` of `p`.
    fn beside_pole(&self, x: Point2, p: Vec3, reach: f64) -> bool {
        let near = |q: Vec3| (q - p).length() <= reach;
        let lines = self.s.pole_lines();
        if lines
            .iter()
            .flatten()
            .any(|q| near(q.point - Point3::ORIGIN))
        {
            return true;
        }
        let Surface::Nurbs(n) = self.s else {
            return false;
        };
        let (lo, hi) = (n.domain().min(), n.domain().max());
        Boundary::ALL.into_iter().any(|side| {
            let at = match side {
                Boundary::UMin => Point2::new(lo.x, x.y),
                Boundary::UMax => Point2::new(hi.x, x.y),
                Boundary::VMin => Point2::new(x.x, lo.y),
                Boundary::VMax => Point2::new(x.x, hi.y),
            };
            self.s.jet::<0>(at, ABOVE).get(0, 0).is_some_and(near) && self.s.collapsed_side(side)
        })
    }

    /// What a `tau` read off a point of the section is known to, by the rounding of the points alone,
    /// with room for the nodes of a stretch to be told apart.
    fn told(&self) -> f64 {
        let size = self.from.length().max((self.from + self.e).length());
        64.0 * f64::EPSILON * (1.0 + size.max(self.c.length()) / self.ee.sqrt())
    }

    /// Whether the section from the place `a` to `b`, `gap` of its chord on, is no longer than
    /// [`WALKED`], how far each node may stand off its planes: two lines crossed at their common
    /// point, or a piece too short to add anything (t2 1257M point 1). Proved over a box of
    /// parameters the section's rates do not carry it out of; `false` where they are not enclosed.
    fn one_place(&self, cut: &Cut, [a, b]: [Point2; 2], gap: f64, work: &mut Work<'_>) -> bool {
        if a == b {
            return true;
        }
        let Some(at) = self.read(a, 0.0, ABOVE) else {
            return false;
        };
        let gap = gap + self.told();
        let ends = [
            (a.x, b.x, at.inv[1] * self.ee),
            (a.y, b.y, at.inv[3] * self.ee),
        ];
        let held = ends.map(|(p, q, rate)| {
            let room =
                (p - q).abs() + 4.0 * (rate * gap).abs() + 1e3 * f64::EPSILON * (1.0 + p.abs());
            Ivl::new(p.min(q) - room, p.max(q) + room)
        });
        let Some(rates) = self.rates(cut, held, work) else {
            return false;
        };
        let runs = rates.map(|r| r.mag() * gap);
        let inside = (ends.iter().zip(&held).zip(runs))
            .all(|(((p, _, _), h), run)| h.lo < p - run && p + run < h.hi);
        let over = Extent2d::from_bounds(held[0].lo, held[1].lo, held[0].hi, held[1].hi);
        let Some(parts) = over.and_then(|over| cut.partials(self.s, over, work)) else {
            return false;
        };
        let speed = |v: Vec3<Ivl>| v.dot(v).hi.max(0.0).sqrt();
        inside
            && (parts.into_iter())
                .all(|(su, sv)| speed(su) * runs[0] + speed(sv) * runs[1] <= WALKED)
    }

    /// Where the section crosses the line `k` of `axis` between the places `a` and `b`. `held` is the
    /// box proved to hold the section, over which its rate across the line has one sign: so has the
    /// plane's distance's rate along the line, and in the box the line meets the plane once at most, with
    /// the distance's sign changed from one end of the box to the other. That bracket is closed by
    /// Newton's steps, halved where they leave it or are slow, until the way along the line in it is no
    /// longer in space than [`WALKED`], by the partial enclosed there: a small distance from the plane
    /// says nothing of where the meeting is (t2 1282Z). One found past an end, but no farther from it
    /// than that, is at that end: the end's own rounding, over a small angle to the line. `None` where
    /// the sign does not change, the bracket does not close, or the meeting is not between the two.
    pub(super) fn crossing(
        &self,
        cut: &Cut,
        (axis, k): (usize, f64),
        [a, b]: [&Place; 2],
        held: [Ivl; 2],
        work: &mut Work<'_>,
    ) -> Option<(f64, Point2)> {
        let pair = |p: Point2| if axis == 0 { [p.x, p.y] } else { [p.y, p.x] };
        let on = |w: f64| {
            if axis == 0 {
                Point2::new(k, w)
            } else {
                Point2::new(w, k)
            }
        };
        // the plane's distance at `w`, its rate along the line and the line's speed
        let read = |w: f64| {
            let j = self.s.jet::<1>(on(w), ABOVE);
            let across = if axis == 0 {
                j.get(0, 1)?
            } else {
                j.get(1, 0)?
            };
            let far = (j.get(0, 0)? - self.c).dot(self.d);
            Some((far, across.dot(self.d), across.length()))
        };
        let ([ka, wa], [kb, wb]) = (pair(a.1), pair(b.1));
        let within = if axis == 0 { held[1] } else { held[0] };
        let (mut lo, mut hi) = (within.lo, within.hi);
        let (below, above) = (read(lo)?.0, read(hi)?.0);
        if !(below <= 0.0 && above >= 0.0 || below >= 0.0 && above <= 0.0) {
            return None;
        }
        let rises = below < above;
        let mut w = wa + (wb - wa) * ((k - ka) / (kb - ka));
        // perf: the bracket and the enclosure below make reading a bent sheet's section 1.1 to 1.4 times
        // as long as Newton alone did (row PF8352)
        let mut closed = false;
        for n in 0..CLOSING {
            if n % HALVED == HALVED - 1 || !(lo < w && w < hi) {
                w = 0.5 * (lo + hi);
            }
            let (far, rate, speed) = read(w)?;
            if far == 0.0 {
                (lo, hi) = (w, w);
            } else if (far < 0.0) == rises {
                lo = w;
            } else {
                hi = w;
            }
            if (hi - lo) * speed <= 0.5 * WALKED || hi <= lo.next_up() {
                closed = true;
                break;
            }
            // a little past where the step ends, for the bracket to close from its other side too
            let step = far / rate;
            w -= step + (0.125 * WALKED / speed).copysign(step);
        }
        if !closed {
            return None;
        }
        // the way along the line in the bracket, over every span in it
        let [line, along] = [Ivl::from(k), Ivl::new(lo.next_down(), hi.next_up())];
        let [u, v] = if axis == 0 {
            [line, along]
        } else {
            [along, line]
        };
        let over = Extent2d::from_bounds(u.lo.next_down(), v.lo, u.hi.next_up(), v.hi)?;
        let way = (along.hi - along.lo).next_up();
        let short = cut
            .partials(self.s, over, work)?
            .into_iter()
            .all(|(su, sv)| {
                let s = if axis == 0 { sv } else { su };
                s.dot(s).hi.max(0.0).sqrt() * way <= WALKED
            });
        if !short {
            return None;
        }
        // and the best place in it, for two lines met at one point to be read there alike
        for _ in 0..4 {
            let (far, rate, _) = read(w)?;
            let step = far / rate;
            if !step.is_finite() {
                break;
            }
            w = (w - step).clamp(lo, hi);
            if step.abs() <= 4.0 * f64::EPSILON * (1.0 + w.abs()) {
                break;
            }
        }
        let p = self.s.jet::<0>(on(w), ABOVE).get(0, 0)?;
        let off = (p - self.c).dot(self.d).abs() / self.d.length();
        let tau = (p - self.from).dot(self.e) / self.ee;
        let at_end = [a, b].iter().any(|end| (end.2.p - p).length() <= WALKED);
        let between = at_end || (tau <= a.0 + self.told() && tau >= b.0 - self.told());
        (between && off <= WALKED + 64.0 * f64::EPSILON * p.length())
            .then_some((tau.clamp(b.0, a.0), on(w)))
    }
}

/// The lines a surface's spans meet along, and which of its partials are enclosed how.
pub(super) struct Cut {
    /// By axis, in increasing order, the domain's ends among them where it has any, each with how
    /// deep a box may reach past it, as a part of the span beyond ([`GROWN`]).
    lines: [Vec<(f64, f64)>; 2],
    /// By axis, how far apart the copies of a closed net's lines are.
    period: [Option<f64>; 2],
    /// The net the surface's points are exactly, where that is not the surface as given.
    net: Option<Surface>,
}

impl Cut {
    /// Of `s`; `None` where it is one span.
    pub(super) fn of(s: &Surface) -> Option<Self> {
        let lines = |kv: &KnotVector| {
            let d = kv.domain();
            let runs = kv.knots().chunk_by(|a, b| a == b);
            let runs = runs.filter_map(|run| Some((*run.first()?, run.len())));
            runs.filter(|(k, _)| (d.min()..=d.max()).contains(k))
                .map(|(k, times)| {
                    let depth = match kv.degree().saturating_sub(times) {
                        0 => GROWN,
                        1 => GROWN.sqrt(),
                        _ => scx_num::fmath::cbrt(GROWN),
                    };
                    (k, depth)
                })
                .collect::<Vec<_>>()
        };
        let both = |n: &scx_nurbs_surface::NurbsSurface<3>| {
            [ParamAxis::U, ParamAxis::V].map(|a| lines(n.knot_vector(a)))
        };
        let along = |g: &Generator| match g {
            Generator::Nurbs(n) | Generator::Meridian { source: n, .. } => lines(n.knot_vector()),
            Generator::Line { .. } | Generator::Conic { .. } => Vec::new(),
        };
        let (mut period, mut net) = ([None; 2], None);
        let lines = match s {
            Surface::Nurbs(n) => {
                period = [ParamAxis::U, ParamAxis::V].map(|a| n.period(a));
                both(n)
            }
            Surface::Procedural(p) => match p.definition() {
                Definition::Revolution(r) => [Vec::new(), along(&r.generator())],
                Definition::Extrusion(e) => [along(&e.generator()), Vec::new()],
                Definition::DraftWall(w) => [along(&w.generator()), Vec::new()],
                Definition::Blend(b) => {
                    net = Some(Surface::Nurbs(b.shared_net().clone()));
                    both(b.net())
                }
                // their fits are cut at every line of what they are fits of
                Definition::Sweep(_) | Definition::InVolume(_) | Definition::Offset(_) => {
                    both(p.net())
                }
            },
            _ => return None,
        };
        let inside = lines.iter().any(|l| l.len() > 2) || period.iter().any(Option::is_some);
        inside.then_some(Self { lines, period, net })
    }

    /// The lines of `axis` strictly between `lo` and `hi`, increasing, each with the widths of the
    /// depths a box may reach below and above it. No span is past a domain's end: its end pieces run on.
    fn between(&self, axis: usize, lo: f64, hi: f64) -> Vec<(f64, [f64; 2])> {
        let mut out = Vec::new();
        let (Some(own), Some(period)) = (self.lines.get(axis), self.period.get(axis)) else {
            return out;
        };
        let (Some((first, _)), Some((last, _))) = (own.first(), own.last()) else {
            return out;
        };
        let copies = match period {
            None => vec![0.0],
            Some(p) => {
                let (mut k, to) = (((lo - last) / p).floor(), ((hi - first) / p).ceil());
                // the caller's box is no wider than a few turns
                let mut all = Vec::new();
                while k <= to && all.len() < 8 {
                    all.push(k * p);
                    k += 1.0;
                }
                all
            }
        };
        for by in copies {
            for (i, line) in own.iter().enumerate() {
                let (k, depth) = *line;
                let width = |a: Option<&(f64, f64)>, b: Option<&(f64, f64)>| match (a, b) {
                    (Some((a, _)), Some((b, _))) => Some(b - a),
                    _ => None,
                };
                let below = width(i.checked_sub(1).and_then(|j| own.get(j)), Some(line));
                let above = width(Some(line), own.get(i + 1));
                let (below, above) = match (below, above, period) {
                    (Some(b), Some(a), _) => (b, a),
                    // the cut of a closed net: its first line, its last the next copy's
                    (None, Some(a), Some(_)) => {
                        let n = own.len();
                        (
                            last - own.get(n.saturating_sub(2)).map_or(*last, |(k, _)| *k),
                            a,
                        )
                    }
                    _ => continue,
                };
                let k = k + by;
                if lo < k && k < hi {
                    out.push((k, [below * depth, above * depth]));
                }
            }
        }
        out
    }

    /// The first partials of `s` over the box `over`, on each span it meets.
    fn partials(
        &self,
        s: &Surface,
        over: Extent2d,
        work: &mut Work<'_>,
    ) -> Option<Vec<(Vec3<Ivl>, Vec3<Ivl>)>> {
        if let Surface::Procedural(p) = s
            && let Definition::Offset(o) = p.definition()
        {
            work.charge(1)?;
            return Some(vec![o.slopes_over(over)?]);
        }
        let s = self.net.as_ref().unwrap_or(s);
        let mut parts = Vec::new();
        if let Surface::Nurbs(n) = s {
            nurbs_jet_parts(n, over, &mut parts)?;
        } else {
            let (lo, hi) = (over.min(), over.max());
            let cuts = |axis: usize, lo: f64, hi: f64| {
                let inner = self.between(axis, lo, hi);
                let mut at = vec![lo];
                at.extend(inner.iter().map(|(k, _)| *k));
                at.push(hi);
                at
            };
            let (us, vs) = (cuts(0, lo.x, hi.x), cuts(1, lo.y, hi.y));
            for u in us.windows(2) {
                for v in vs.windows(2) {
                    if let (&[u0, u1], &[v0, v1]) = (u, v) {
                        parts.push((Ivl::new(u0, u1), Ivl::new(v0, v1)));
                    }
                }
            }
        }
        work.charge(parts.len() as u64)?;
        (parts.into_iter())
            .map(|(u, v)| {
                let j = Patch::at(s, Point2::new(u.mid(), v.mid()))?.jet1(u, v)?;
                Some((j.su, j.sv))
            })
            .collect()
    }
}

/// Whether the place `p` stands on the line `k` of `axis`, to what a place's parameters are known to.
fn stands_on(axis: usize, k: f64, p: &Place) -> bool {
    let x = if axis == 0 { p.1.x } else { p.1.y };
    (x - k).abs() <= 1e3 * f64::EPSILON * (1.0 + k.abs())
}

/// Whether the section's way across from the place `p` to the line `k` of `axis` is no longer in space
/// than [`WALKED`], how far each node may stand off its planes: by the partial across the line,
/// enclosed over the box between them, `held` in the other direction. Nearness in the parameter says
/// nothing of it: whole spans may lie within its rounding (t2 1277O).
fn beside(
    g: &Graph<'_>,
    cut: &Cut,
    (axis, k): (usize, f64),
    p: &Place,
    held: [Ivl; 2],
    work: &mut Work<'_>,
) -> bool {
    let x = if axis == 0 { p.1.x } else { p.1.y };
    let across = Ivl::new(x.min(k).next_down(), x.max(k).next_up());
    let [u, v] = if axis == 0 {
        [across, held[1]]
    } else {
        [held[0], across]
    };
    let over = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi);
    let Some(parts) = over.and_then(|over| cut.partials(g.s, over, work)) else {
        return false;
    };
    let way = (across.hi - across.lo).next_up();
    parts.into_iter().all(|(su, sv)| {
        let s = if axis == 0 { su } else { sv };
        s.dot(s).hi.max(0.0).sqrt() * way <= WALKED
    })
}

/// Whether the section runs along the line `k` of `axis` from `a` to `b`: both stand on it, in the
/// parameter and in space ([`beside`]), and the whole line lies in the section's plane.
fn along(
    g: &Graph<'_>,
    cut: &Cut,
    (axis, k): (usize, f64),
    [a, b]: [&Place; 2],
    held: [Ivl; 2],
    work: &mut Work<'_>,
) -> bool {
    let mut on = |p| stands_on(axis, k, p) && beside(g, cut, (axis, k), p, held, work);
    if !(on(a) && on(b)) {
        return false;
    }
    let net = match g.s {
        Surface::Nurbs(n) => &**n,
        Surface::Procedural(p) => p.net(),
        _ => return false,
    };
    let line = if axis == 0 {
        ParamAxis::U
    } else {
        ParamAxis::V
    };
    let far = |q: &[f64; 3]| {
        let p = Vec3::from_array(*q);
        let off = (p - g.c).dot(g.d).abs() / g.d.length();
        off > WALKED + 64.0 * f64::EPSILON * p.length()
    };
    net.iso(line, k)
        .is_ok_and(|curve| !curve.points().iter().any(far))
}

/// Whether the section runs along the line of `axis` it has one end beside over the whole stretch
/// `step` of its chord long: its velocity across, at every place of the stretch, times the stretch is
/// no longer than [`WALKED`], so no place of it is farther from the line, on either span. An end near
/// the line does not show it: the section may leave the line far from that end (t2 1279K).
fn runs_along(
    g: &Graph<'_>,
    cut: &Cut,
    (axis, rate): (usize, Ivl),
    held: [Ivl; 2],
    step: f64,
    work: &mut Work<'_>,
) -> bool {
    let over = Extent2d::from_bounds(held[0].lo, held[1].lo, held[0].hi, held[1].hi);
    let Some(parts) = over.and_then(|over| cut.partials(g.s, over, work)) else {
        return false;
    };
    parts.into_iter().all(|(su, sv)| {
        let s = if axis == 0 { su } else { sv };
        s.dot(s).hi.max(0.0).sqrt() * rate.mag() * step <= WALKED
    })
}

/// The lines crossed in the stretch from `a` back to `b`, or `None` where the stretch is not proved.
fn stretch(
    g: &Graph<'_>,
    cut: &Cut,
    a: &Place,
    b: &Place,
    work: &mut Work<'_>,
) -> Option<Vec<(f64, Point2)>> {
    let step = a.0 - b.0;
    let sketch = g.ahead(a, b.0);
    let ends = [[a.1.x, b.1.x, sketch.x], [a.1.y, b.1.y, sketch.y]];
    // room for what the section bends by, as its end is off its tangent's
    let mut held = ends.map(|[p, q, tangent]| {
        let room = 0.25 * (p - q).abs()
            + (q - tangent).abs()
            + 1e3 * f64::EPSILON * (1.0 + p.abs() + q.abs());
        Ivl::new(p.min(q) - room, p.max(q) + room)
    });
    let back = Ivl::new(-step, 0.0);
    let mut run = None;
    for _ in 0..2 {
        let rates = g.rates(cut, held, work)?;
        let from = |x: f64, rate: Ivl| Ivl::from(x) + back * rate;
        let to = [from(a.1.x, rates[0]), from(a.1.y, rates[1])];
        let inside = to
            .iter()
            .zip(&held)
            .all(|(t, h)| h.lo < t.lo && t.hi < h.hi);
        if inside {
            run = Some((rates, to));
            break;
        }
        // once more over the box the section may have reached
        for (h, t) in held.iter_mut().zip(to) {
            let room = 0.125 * (t.hi - t.lo);
            *h = Ivl::new(h.lo.min(t.lo - room), h.hi.max(t.hi + room));
        }
    }
    let (rates, to) = run?;
    let mut crossed = Vec::new();
    for (axis, ((rate, to), [p, q, _])) in rates.into_iter().zip(to).zip(ends).enumerate() {
        if rate.lo >= 0.0 || rate.hi <= 0.0 {
            // one the stretch ends on is its own, one it starts on the last one's
            let (lo, hi) = if q < p {
                (q.next_down(), p)
            } else {
                (p, q.next_up())
            };
            for (k, _) in cut.between(axis, lo, hi) {
                // of a section along the line the plane may meet it past the stretch, by the ends' own
                // rounding, or nowhere (row PF8352)
                let met = match g.crossing(cut, (axis, k), [a, b], held, work) {
                    Some(met) => met,
                    None if runs_along(g, cut, (axis, rate), held, step, work) => (b.0, b.1),
                    None => return None,
                };
                crossed.push(met);
            }
            continue;
        }
        let thin = |(k, [below, above]): &(f64, [f64; 2])| {
            to.hi - k <= *above
                || k - to.lo <= *below
                || along(g, cut, (axis, *k), [a, b], held, work)
        };
        if !cut.between(axis, to.lo, to.hi).iter().all(thin) {
            return None;
        }
    }
    crossed.sort_by(|x, y| y.0.total_cmp(&x.0));
    Some(crossed)
}

/// Whether the place `at` at `tau` is one of its own after the last of `out`: not where the section
/// between them is proved too short to count ([`Graph::one_place`]). `None` where it is not and the
/// two are too near along the chord for a node between them: what lies there is not read.
fn apart(
    g: &Graph<'_>,
    cut: &Cut,
    out: &[(f64, Option<Point2>)],
    (tau, at): (f64, Point2),
    work: &mut Work<'_>,
) -> Option<bool> {
    let &(last, last_at) = out.last()?;
    let gap = last - tau;
    if gap > CLOSE.max(g.told()) {
        return Some(true);
    }
    if g.one_place(cut, [last_at?, at], gap.max(0.0), work) {
        return Some(false);
    }
    (gap > g.told()).then_some(true)
}

/// The places from the foot back to the start, `tau` from 1 to 0, between each two of which the
/// section runs over one span of its surface, but for lines met at one place ([`Graph::one_place`]):
/// the ends alone on a surface of one span. The start has
/// no parameters of its own where the section ends at a pole. `None` where the section is not
/// followed to its start, where two lines are crossed too near each other to read the span between
/// them ([`apart`]), or `work` ended first.
pub(super) fn cover(
    g: &Graph<'_>,
    uv: Point2,
    work: &mut Work<'_>,
) -> Option<Vec<(f64, Option<Point2>)>> {
    let mut out = vec![(1.0, Some(uv))];
    let Some(cut) = Cut::of(g.s) else {
        out.push((0.0, None));
        return Some(out);
    };
    // the foot's place on the plane: one of Newton's iterates stands off it, and beside a line the way
    // from there to the next node is no section's (case 15858: 8.9e-5 mm off, the line between them)
    let mut now: Place = match g.settled(uv, 1.0) {
        Some(on) => on,
        None => (1.0, uv, g.read(uv, 1.0, ABOVE)?),
    };
    if let Some(first) = out.first_mut() {
        first.1 = Some(now.1);
    }
    // perf: the whole section first, which a flat one passes in one box
    let mut step = 1.0;
    while now.0 > 0.0 {
        work.charge(1)?;
        let to = if now.0 - step <= 0.5 * SHORTEST_BY_POLE {
            0.0
        } else {
            now.0 - step
        };
        let next = g.settled(g.ahead(&now, to), to);
        let taken = next.and_then(|b| Some((stretch(g, &cut, &now, &b, work)?, b)));
        if let Some((crossed, b)) = taken {
            for (tau, at) in crossed {
                if apart(g, &cut, &out, (tau, at), work)? {
                    out.push((tau, Some(at)));
                }
            }
            now = b;
            step *= 2.0;
            continue;
        }
        if work.ended() {
            return None;
        }
        let length = g.along(&now.2).length();
        let least = if step > SHORTEST || !g.beside_pole(now.1, now.2.p, 0.125 * length) {
            SHORTEST
        } else {
            SHORTEST_BY_POLE
        };
        if step > least {
            step *= 0.5;
            continue;
        }
        // a pole has every parameter along its side, so no box holds the way through it: a stretch
        // as short as this one stays beside it
        let over = PAST_POLE * SHORTEST_BY_POLE;
        if !g.beside_pole(now.1, now.2.p, over * length) {
            return None;
        }
        if now.0 <= over {
            break;
        }
        now = g.node(&now, now.0 - over, work)?;
    }
    let start = (now.0 == 0.0).then_some(now.1);
    // a line met at the start itself has no span behind it
    if let Some(at) = start
        && out.len() > 1
        && !apart(g, &cut, &out, (0.0, at), work)?
    {
        out.pop();
    }
    out.push((0.0, start));
    Some(out)
}
