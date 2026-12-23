// Written for solidcorex. Apache-2.0.
//! Two extrusions along one line (row PF7702): the walls of two profiles of one sketch, say,
//! which meet along the whole rulings where the profiles cross, wherever that is: inside both
//! walls, or on the seam of either or of both.
//!
//! Each net is read as an extrusion as [`super`] reads one ([`Swept`]). Seen along the sweep the
//! pair is two plane curves, `F(p, q) = A(p) - B(q)`, and the walls meet along the rulings
//! through its zeros, over the heights both have there. This is the pin's
//! `IntersectWithSurfOfExtrusion` (`sm_IntersectGenerators`).
//!
//! # The proof
//!
//! The profiles are cut at their knots and halved. A pair of pieces is settled when
//!
//! - their hulls stand further apart than the tolerance along one of a few directions;
//! - they cross at one angle and a meeting is found: with positive weights a piece's tangent is
//!   a sum of its control points' differences `P_j - P_i`, `i < j`, with weights of 0 and more
//!   (the collocation matrix is totally positive), so when every difference of one crosses
//!   every difference of the other the same way, at a sine above `s`, any two chords of
//!   the pieces do. Then `F` is injective over the pair, `|F(x) - F(x')|` is at least
//!   `s` times either chord, and there is one zero at most: every other near
//!   approach within the tolerance is that meeting's own neighbourhood; or
//! - they bend apart from a touch: both are graphs over one direction `d`, `h` the difference
//!   of their heights, and the interval enclosure of `h''` has one sign, so `h` has one
//!   extremum and what lies within the tolerance beside it is one stretch about it.
//!
//! A crossing is the zero of `F` or, where a profile ends short of the other by no more than
//! the tolerance, the nearest approach at that end. A touch is the extremum of `h` where it is
//! no more than the tolerance (the rule of [`super`]: the surfaces part there by no more), or the
//! end of a piece that near and within the tangent angle; two profiles that end where they
//! meet, one either side, meet there alone whatever `h''` is. A pair with neither is halved. What
//! is left undecided at [`MIN_SPLIT`] or after [`HALVINGS`] falls through to the general
//! method: profiles that run together or cross within the tangent angle, and one that touches
//! the other at its own corner.

use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::super::{Contact, Intersection, IntersectionCurve, IntersectionPoint, TANGENT_SINE};
use super::{MIN_SPLIT, REL_SLACK, Swept, pt, read_side, vc};

/// The most Newton steps for one pair of pieces: from inside a pair crossing at one angle a
/// zero takes a handful, and a pair they do not settle is halved.
const STEPS: usize = 32;

/// The most halvings of a pair: a crossing or a touch is isolated in a few dozen, and profiles that
/// run together never are.
const HALVINGS: usize = 512;

/// One operand: its profile, its window, and the height of each ruling's ends over its profile
/// point, along the pair's direction.
struct Wall {
    sw: Swept,
    /// The profile's period where the net repeats along it: a closed curve in one wall, whose
    /// window may run over its seam.
    period: Option<f64>,
    window: [f64; 2],
    heights: [f64; 2],
}

/// A piece of a profile: its range and its control points.
#[derive(Clone)]
struct Piece {
    range: [f64; 2],
    hull: Vec<Vec3>,
}

/// Where the profiles meet.
#[derive(Clone, Copy)]
struct Meet {
    /// The parameters.
    at: [f64; 2],
    /// The distance there.
    gap: f64,
    contact: Contact,
    /// How far along the profiles another meeting is this one again, found from another pair:
    /// the tolerance about one placed at its zero or extremum; about one at a piece's end, the
    /// longest stretch within the tolerance it can lie on.
    reach: f64,
    placed: bool,
}

impl Wall {
    /// `sw` over the extent `ne`, its heights along `e`, which its sweep runs along or against.
    fn of((sw, period): (Swept, Option<f64>), ne: &Extent2d, e: Vec3) -> Option<Self> {
        let ([s0, s1], window) = sw.windows(ne);
        let a = sw.lambda.point(s0, Approach::Above).ok()?[0];
        let b = sw.lambda.point(s1, Approach::Below).ok()?[0];
        let sign = if e.dot(sw.e) < 0.0 { -1.0 } else { 1.0 };
        let heights = [(sign * a).min(sign * b), (sign * a).max(sign * b)];
        let whole = window[1] > window[0] && heights[1] > heights[0];
        let domain = sw.profile.knot_vector().ends();
        let inside = period.is_some() || (window[0] >= domain.0 && window[1] <= domain.1);
        (whole && inside).then_some(Self {
            sw,
            period,
            window,
            heights,
        })
    }

    fn piece(&self, a: f64, b: f64) -> Option<Piece> {
        let by = self.turns(0.5 * (a + b), Approach::Above);
        let (lo, hi) = self.sw.profile.knot_vector().ends();
        let part = Extent1d::new((a - by).max(lo), (b - by).min(hi))?;
        let c: NurbsCurve<3> = self.sw.profile.trimmed(part).ok()?;
        Some(Piece {
            range: [a, b],
            hull: c.points().iter().map(|&p| vc(p)).collect(),
        })
    }

    /// The window cut at the profile's knots.
    fn spans(&self) -> Option<Vec<Piece>> {
        let [p0, p1] = self.window;
        let mut cuts = vec![p0];
        let inside = |k: &f64| *k > p0 && *k < p1;
        let knots = self.sw.profile.knots();
        if let Some(l) = self.period {
            let (from, to) = (
                self.turns(p0, Approach::Above),
                self.turns(p1, Approach::Below),
            );
            let mut by = from;
            while by <= to + 0.5 * l {
                cuts.extend(knots.iter().map(|k| k + by).filter(inside));
                by += l;
            }
        } else {
            cuts.extend(knots.iter().copied().filter(inside));
        }
        cuts.push(p1);
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        cuts.windows(2)
            .map(|w| self.piece(*w.first()?, *w.last()?))
            .collect()
    }

    /// The whole periods from the profile's own domain to the copy `p` lies in on `side`.
    fn turns(&self, p: f64, side: Approach) -> f64 {
        let Some(l) = self.period else {
            return 0.0;
        };
        let n = (p - self.sw.profile.knot_vector().ends().0) / l;
        l * match side {
            Approach::Below => n.ceil() - 1.0,
            Approach::Above => n.floor(),
        }
    }

    /// The profile's point and derivative at `p`, read from `side`.
    fn read(&self, p: f64, side: Approach) -> Option<[Vec3; 2]> {
        let d = self.sw.profile.derivs::<2>(p - self.turns(p, side), side);
        Some(d.ok()?.map(vc))
    }

    fn at(&self, p: f64) -> Option<[Vec3; 2]> {
        self.read(p, read_side(p, self.window))
    }

    fn scale(&self) -> f64 {
        let points = self.sw.profile.points().iter().flatten();
        let reach = self.heights[0].abs().max(self.heights[1].abs());
        points.fold(0.0_f64, |m, x| m.max(x.abs())) + reach
    }
}

/// The two nets' meeting (module docs), `None` where the pair falls through.
pub(in super::super) fn pair(
    a: &NurbsSurface<3>,
    ae: &Extent2d,
    b: &NurbsSurface<3>,
    be: &Extent2d,
    tol: f64,
    res: f64,
) -> Option<Intersection> {
    let ways = |n: &NurbsSurface<3>| -> Vec<(Swept, Option<f64>)> {
        let axes = [(ParamAxis::U, ParamAxis::V), (ParamAxis::V, ParamAxis::U)];
        axes.into_iter()
            .filter(|&(axis, _)| n.period(axis).is_none())
            .filter_map(|(axis, across)| Some((Swept::along(n, axis, res)?, n.period(across))))
            .collect()
    };
    let (first, mut second) = (ways(a), Vec::new());
    if !first.is_empty() {
        second = ways(b);
    }
    // a flat net may be swept along either axis
    let (x, y) = first.iter().find_map(|x| {
        let along = |y: &&(Swept, Option<f64>)| y.0.e.cross(x.0.e).length() <= TANGENT_SINE;
        second.iter().find(along).map(|y| (x.clone(), y.clone()))
    })?;
    let e = x.0.e;
    let (a, b) = (Wall::of(x, ae, e)?, Wall::of(y, be, e)?);
    // a ruling of `b` leans off `e`: over its heights, and over the profile's own
    let scale = 1.0 + a.scale() + b.scale();
    let lean = b.sw.e.cross(e).length() * scale;
    let w = a.sw.off + b.sw.off + lean + REL_SLACK * scale;
    if w.is_nan() || w > 0.25 * tol {
        return None;
    }
    let view = View { e, w, tol };
    let meets = view.meets(&a, &b)?;
    let (mut curves, mut points) = (Vec::new(), Vec::new());
    for m in meets {
        let ([p, dp], [q, dq]) = (a.at(m.at[0])?, b.at(m.at[1])?);
        if !view.holds(&a, &b, &m)? {
            return None;
        }
        let across = view.flat((p + q) * 0.5);
        let (ha, hb) = (p.dot(e), q.dot(e));
        let t0 = (ha + a.heights[0]).max(hb + b.heights[0]);
        let t1 = (ha + a.heights[1]).min(hb + b.heights[1]);
        if t1 < t0 - tol {
            continue;
        }
        let origin = pt([across.x, across.y, across.z]);
        let contact = m.contact;
        if t1 - t0 <= tol {
            points.push(IntersectionPoint {
                point: origin + e * (0.5 * (t0 + t1)),
                contact,
            });
            continue;
        }
        let (na, nb) = (a.sw.normal_of(dp), b.sw.normal_of(dq));
        let back = contact == Contact::Transversal && na.cross(nb).dot(e) < 0.0;
        let (d, span) = if back {
            (-e, Extent1d::new(-t1, -t0)?)
        } else {
            (e, Extent1d::new(t0, t1)?)
        };
        curves.push(IntersectionCurve::new(
            Curve::Line(Line::new(origin, d).ok()?),
            span,
            contact,
        ));
    }
    Some(Intersection::pieces(curves, points))
}

/// The plane the profiles are seen in, square to `e`.
struct View {
    e: Vec3,
    /// How far a point of either surface may stand from what is read.
    w: f64,
    tol: f64,
}

impl View {
    fn flat(&self, x: Vec3) -> Vec3 {
        x - self.e * x.dot(self.e)
    }

    /// The sine of the turn from `x` to `y`, seen along `e`.
    fn sine(&self, x: Vec3, y: Vec3) -> f64 {
        let (x, y) = (self.flat(x), self.flat(y));
        x.cross(y).dot(self.e) / (x.length() * y.length())
    }

    fn meets(&self, a: &Wall, b: &Wall) -> Option<Vec<Meet>> {
        let mut todo: Vec<(Piece, Piece)> = Vec::new();
        let others = b.spans()?;
        for x in a.spans()? {
            todo.extend(others.iter().map(|y| (x.clone(), y.clone())));
        }
        let narrowest = [a, b].map(|c| (c.window[1] - c.window[0]) * MIN_SPLIT);
        let mut out: Vec<Meet> = Vec::new();
        let mut halvings = 0;
        while let Some((x, y)) = todo.pop() {
            if self.apart(&x, &y) {
                continue;
            }
            let met = if self.one_way(&x, &y) {
                self.meet(a, b, x.range, y.range)
            } else {
                self.touch(a, b, x.range, y.range)
            };
            if let Some(m) = met {
                out.push(m);
                continue;
            }
            halvings += 1;
            if halvings > HALVINGS {
                return None;
            }
            // the longer is halved
            let turn = self.size(&x) >= self.size(&y);
            let (cut, wall, least) = if turn {
                (&x, a, narrowest[0])
            } else {
                (&y, b, narrowest[1])
            };
            let [lo, hi] = cut.range;
            if hi - lo <= least {
                return None;
            }
            let mid = 0.5 * (lo + hi);
            for half in [wall.piece(mid, hi)?, wall.piece(lo, mid)?] {
                todo.push(if turn {
                    (half, y.clone())
                } else {
                    (x.clone(), half)
                });
            }
        }
        self.once(a, out)
    }

    /// Each meeting once: those placed first, then the pieces' ends by their distance, each
    /// dropped where it is one kept already ([`Meet::reach`]).
    fn once(&self, a: &Wall, mut found: Vec<Meet>) -> Option<Vec<Meet>> {
        found.sort_by(|x, y| {
            (y.placed.cmp(&x.placed))
                .then(x.gap.total_cmp(&y.gap))
                .then(x.at[0].total_cmp(&y.at[0]))
        });
        let mut kept: Vec<(Meet, Vec3)> = Vec::new();
        for m in found {
            let p = self.flat(a.at(m.at[0])?[0]);
            if !kept.iter().any(|(_, o)| (p - *o).length() <= m.reach) {
                kept.push((m, p));
            }
        }
        kept.sort_by(|x, y| x.0.at[0].total_cmp(&y.0.at[0]));
        Some(kept.into_iter().map(|k| k.0).collect())
    }

    fn size(&self, x: &Piece) -> f64 {
        let ends = x.hull.first().zip(x.hull.last());
        ends.map_or(0.0, |(p, q)| {
            let far = |r: &Vec3| self.flat(*r - *p).length();
            x.hull
                .iter()
                .map(far)
                .fold(self.flat(*q - *p).length(), f64::max)
        })
    }

    /// Whether the hulls stand further apart than the tolerance along a direction between
    /// them or square to either's chord.
    fn apart(&self, x: &Piece, y: &Piece) -> bool {
        let middle =
            |c: &Piece| c.hull.iter().fold(Vec3::ZERO, |m, &p| m + p) / c.hull.len() as f64;
        let chord = |c: &Piece| match (c.hull.first(), c.hull.last()) {
            (Some(&p), Some(&q)) => (q - p).cross(self.e),
            _ => Vec3::ZERO,
        };
        [middle(y) - middle(x), chord(x), chord(y)]
            .into_iter()
            .any(|d| {
                let Some(d) = self.flat(d).normalized() else {
                    return false;
                };
                let d = Vec3::from(d);
                let over = |c: &Piece| {
                    let along = c.hull.iter().map(|p| p.dot(d));
                    along.fold([f64::INFINITY, f64::NEG_INFINITY], |[l, h], t| {
                        [l.min(t), h.max(t)]
                    })
                };
                let ([a0, a1], [b0, b1]) = (over(x), over(y));
                (b0 - a1).max(a0 - b1) > self.tol + self.w
            })
    }

    /// Whether every difference of `x`'s points crosses every one of `y`'s the same way, past
    /// the tangent angle (module docs).
    fn one_way(&self, x: &Piece, y: &Piece) -> bool {
        let steps = |c: &Piece| -> Vec<Vec3> {
            let mut out = Vec::new();
            for (i, &p) in c.hull.iter().enumerate() {
                out.extend(c.hull.iter().skip(i + 1).map(|&q| self.flat(q - p)));
            }
            out.retain(|d| d.length() > 0.0);
            out
        };
        let (dx, dy) = (steps(x), steps(y));
        let mut way = 0.0;
        for &p in &dx {
            for &q in &dy {
                let s = self.sine(p, q);
                if s.is_nan() || s.abs() <= TANGENT_SINE || s * way < 0.0 {
                    return false;
                }
                way = s;
            }
        }
        way != 0.0
    }

    /// The meeting of two pieces that cross at one angle: the zero of `F` by Newton's steps
    /// kept to the pieces, else the nearest of the steps' last point and the pieces' ends
    /// within the tolerance.
    fn meet(&self, a: &Wall, b: &Wall, x: [f64; 2], y: [f64; 2]) -> Option<Meet> {
        let read = |p: f64, q: f64| -> Option<(Vec3, Vec3, Vec3)> {
            let ([g, dg], [h, dh]) = (a.at(p)?, b.at(q)?);
            Some((self.flat(g - h), self.flat(dg), self.flat(dh)))
        };
        let (mut p, mut q) = (0.5 * (x[0] + x[1]), 0.5 * (y[0] + y[1]));
        for _ in 0..STEPS {
            let (f, dg, dh) = read(p, q)?;
            // f + dg dp - dh dq = 0
            let det = dg.cross(dh).dot(self.e);
            if det == 0.0 {
                break;
            }
            let dp = -f.cross(dh).dot(self.e) / det;
            let dq = -f.cross(dg).dot(self.e) / det;
            let to = [(p + dp).clamp(x[0], x[1]), (q + dq).clamp(y[0], y[1])];
            if to == [p, q] {
                break;
            }
            [p, q] = to;
        }
        let mut best: Option<Meet> = None;
        let ends = [[x[0], y[0]], [x[0], y[1]], [x[1], y[0]], [x[1], y[1]]];
        for at in core::iter::once([p, q]).chain(ends) {
            let (f, dg, dh) = read(at[0], at[1])?;
            let (gap, sine) = (f.length(), self.sine(dg, dh).abs());
            if gap <= self.tol && sine > 0.0 && best.is_none_or(|m| gap < m.gap) {
                let placed = gap <= self.w;
                best = Some(Meet {
                    at,
                    gap,
                    contact: Contact::Transversal,
                    reach: if placed {
                        self.tol
                    } else {
                        2.0 * self.tol / sine
                    },
                    placed,
                });
            }
        }
        best
    }

    /// The touch of two pieces that bend apart (module docs), `None` where they are not proved to
    /// or hold none.
    fn touch(&self, a: &Wall, b: &Wall, x: [f64; 2], y: [f64; 2]) -> Option<Meet> {
        let mid = |r: [f64; 2]| 0.5 * (r[0] + r[1]);
        let [o, along] = a.at(mid(x))?;
        let (o, d) = (self.flat(o), Vec3::from(self.flat(along).normalized()?));
        let n = self.e.cross(d);
        // the second derivative of each piece's height over `d`, over which it is a graph
        let bend = |c: &Wall, r: [f64; 2]| -> Option<Ivl> {
            let profile = &c.sw.profile;
            let by = c.turns(mid(r), Approach::Above);
            let knots = profile.knot_vector();
            let span = knots.span(mid(r) - by, Approach::Above).ok()?;
            let u = Ivl::new(r[0], r[1]) - Ivl::from(by);
            let (_, [v, k]) = profile.jet_on_piece::<Ivl, 2>(span, u)?;
            let on = |v: [Ivl; 3], w: Vec3| {
                let [x, y, z] = v;
                x * Ivl::from(w.x) + y * Ivl::from(w.y) + z * Ivl::from(w.z)
            };
            let (xd, yd) = (on(v, d), on(v, n));
            let over = xd * xd * xd;
            let turns = xd * on(k, n) - yd * on(k, d);
            (over.lo > 0.0 || over.hi < 0.0).then(|| turns / over)
        };
        let (bend_a, bend_b) = (bend(a, x)?, bend(b, y)?);
        // both over the heights' common stretch
        let across = |c: &Wall, p: f64| Some((self.flat(c.at(p)?[0]) - o).dot(d));
        let (a0, a1) = (across(a, x[0])?, across(a, x[1])?);
        let (b0, b1) = (across(b, y[0])?, across(b, y[1])?);
        let (lo, hi) = (a0.min(a1).max(b0.min(b1)), a0.max(a1).min(b0.max(b1)));
        if hi < lo - self.tol {
            return None;
        }
        let (lo, hi) = (lo.min(hi), hi.max(lo));
        // the height difference and its slope over `t`, and the parameters there
        let read = |t: f64| -> Option<(f64, f64, [f64; 2])> {
            let (p, q) = (self.foot(a, x, o, d, t)?, self.foot(b, y, o, d, t)?);
            let ([g, dg], [h, dh]) = (a.at(p)?, b.at(q)?);
            let slope = |v: Vec3| v.dot(n) / v.dot(d);
            Some(((g - h).dot(n), slope(dg) - slope(dh), [p, q]))
        };
        let (left, right) = (read(lo)?, read(hi)?);
        // Two profiles that end where the other does, one either side: they meet there alone,
        // however they bend.
        let [p, q] = left.2;
        if hi - lo <= self.tol && a.window.contains(&p) && b.window.contains(&q) {
            let met = left.0.abs() <= self.tol && left.1.abs() <= TANGENT_SINE;
            return met.then_some(Meet {
                at: [p, q],
                gap: left.0.abs(),
                contact: Contact::Tangent,
                reach: 2.0 * self.tol,
                placed: false,
            });
        }
        let least = (bend_a - bend_b).mig();
        if least.is_nan() || least <= 0.0 {
            return None;
        }
        let flat = |(h, s, at): (f64, f64, [f64; 2]), placed: bool| Meet {
            at,
            gap: h.abs(),
            contact: Contact::Tangent,
            reach: if placed {
                self.tol
            } else {
                4.0 * (self.tol / least).sqrt()
            },
            placed: placed || s == 0.0,
        };
        if left.1 * right.1 < 0.0 {
            let slope = |t: f64| read(t).map(|r| r.1);
            let found = read(super::root(&slope, lo, hi)?)?;
            return (found.0.abs() <= self.tol).then(|| flat(found, true));
        }
        let (near, far) = if left.0.abs() <= right.0.abs() {
            (left, right)
        } else {
            (right, left)
        };
        // past `near` the pieces may still cross
        let through = near.0.abs() > self.w && near.0 * far.0 < 0.0;
        let square = near.1.abs() > TANGENT_SINE;
        (near.0.abs() <= self.tol && !through && !square).then(|| flat(near, false))
    }

    /// The parameter in `r`, over which `c` is a graph over `d`, whose point stands at `t` along
    /// `d` from `o`, by Newton's steps kept to a bracket.
    fn foot(&self, c: &Wall, r: [f64; 2], o: Vec3, d: Vec3, t: f64) -> Option<f64> {
        let read = |p: f64| -> Option<(f64, f64)> {
            let [g, dg] = c.at(p)?;
            Some(((self.flat(g) - o).dot(d) - t, dg.dot(d)))
        };
        let [mut lo, mut hi] = r;
        let rising = read(0.5 * (lo + hi))?.1 > 0.0;
        let mut p = 0.5 * (lo + hi);
        for _ in 0..2 * STEPS {
            let (f, df) = read(p)?;
            if f == 0.0 {
                break;
            }
            if (f > 0.0) == rising {
                hi = p;
            } else {
                lo = p;
            }
            let step = (p - f / df).clamp(r[0], r[1]);
            let next = if step >= lo && step <= hi {
                step
            } else {
                0.5 * (lo + hi)
            };
            if next == p {
                break;
            }
            p = next;
        }
        Some(p)
    }

    /// Whether the profiles meet at `m` as its contact says on both sides of it: a corner of one
    /// inside its window may only touch the other, or turn off a touch.
    fn holds(&self, a: &Wall, b: &Wall, m: &Meet) -> Option<bool> {
        let sides = |c: &Wall, p: f64| -> Option<Vec<Vec3>> {
            let [lo, hi] = c.window;
            let mut out = Vec::new();
            for (there, side) in [(p > lo, Approach::Below), (p < hi, Approach::Above)] {
                if there {
                    out.push(c.read(p, side)?[1]);
                }
            }
            Some(out)
        };
        let (da, db) = (sides(a, m.at[0])?, sides(b, m.at[1])?);
        let turns = da.iter().flat_map(|&x| db.iter().map(move |&y| (x, y)));
        let sines: Vec<f64> = turns.map(|(x, y)| self.sine(x, y)).collect();
        Some(if m.contact == Contact::Tangent {
            sines.iter().all(|s| s.abs() <= TANGENT_SINE)
        } else {
            sines.iter().all(|&s| s > 0.0) || sines.iter().all(|&s| s < 0.0)
        })
    }
}

#[cfg(test)]
mod tests;
