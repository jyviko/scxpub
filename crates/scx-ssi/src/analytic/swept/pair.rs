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
//! - the surfaces over them stand further apart than the tolerance along one of a few
//!   directions, each hull taken over its wall's whole heights, so that a direction that is not
//!   quite square to the sweep proves no more than it should;
//! - they cross at one angle and a meeting is found: with positive weights a piece's tangent is
//!   a sum of its control points' differences `P_j - P_i`, `i < j`, with weights of 0 and more
//!   (the collocation matrix is totally positive), so when every difference of one crosses
//!   every difference of the other the same way, at a sine above `s`, any two chords of
//!   the pieces do. Then `F` is injective over the pair, `|F(x) - F(x')|` is at least
//!   `s` times either chord, and there is one zero at most: every other near
//!   approach within the tolerance is that meeting's own neighbourhood; or
//! - they bend apart from a touch: both are graphs over one direction `d`, `h` the difference
//!   of their heights, and the interval enclosure of `h''` has one sign, so `h` has one
//!   extremum. Where that is within the tolerance, what is so near beside it is one stretch about
//!   it, a touch, though `h` may have two zeros there. Where it is not, `h` falls or rises over
//!   each side of it, and a side with both signs has one zero, a crossing.
//!
//! A crossing is the zero of `F` or, where a profile ends short of the other by no more than
//! the tolerance, the nearest approach at that end. A touch is the extremum of `h` where it is
//! no more than the tolerance (the rule of [`super`]: the surfaces part there by no more), a zero
//! of `h` past an extremum that is more (two crossings within the tangent angle, however near one
//! another; their contact is `Tangent`, by the angle), or the
//! end of a piece that near and within the tangent angle; two profiles that end where they
//! meet, one either side, meet there alone whatever `h''` is. A wall that ends on the
//! other, bows off it within the tolerance and goes through it beyond (row PF7411: a flare that
//! leaves its rim 3e-6 upwards and goes through 6e-3 on) meets it at both places, and one ruling
//! for the touch is neither: such a pair falls through to the general method, which answers the rim
//! and the crossing of that flare. So does one whose walls end on each other at two places with no
//! more than the tolerance between them all the way: neither end stands for the other. A pair with neither is halved. What
//! is left undecided at [`MIN_SPLIT`] or after [`HALVINGS`] falls through to the general
//! method: profiles that run together, or cross within the tangent angle and are not proved to
//! bend apart, and one that touches the other at its own corner. So do walls of more than
//! [`MAX_PIECES`] spans or [`MAX_PAIRS`] pairs of them, and a window its own parameters cannot
//! be halved in.
//!
//! # One meeting found twice
//!
//! A meeting on a cut, or that near one, is found from the pieces either side. Two are one only
//! where both profiles run from the one to the other beside it, in space, and the heights both
//! walls have there end alike, within the tolerance. A profile need not lie square to the
//! sweep, so two of its branches, or one that leaves in height and comes back, may pass one
//! point seen along it: those are two meetings where their stretches of the sweep are apart,
//! and else the pair falls through; neither is cut to the other or joined with it. Within the
//! tangent angle, where a touch may be long, the profiles must also be proved to stay within
//! the tolerance of one another all the way: where they part past it between, the two are two,
//! and undecided the pair falls through. Only what is left after the cut to the heights both
//! walls have there is compared, and one counted in another must cross or touch the same way.

use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::super::{Contact, Intersection, IntersectionCurve, IntersectionPoint, TANGENT_SINE};
use super::{MAX_PIECES, MIN_SPLIT, REL_SLACK, Swept, pt, vc};

/// The most Newton steps for one pair of pieces: from inside a pair crossing at one angle a
/// zero takes a handful, and a pair they do not settle is halved.
const STEPS: usize = 32;

/// The most halvings of a pair: a crossing or a touch is isolated in a few dozen, and profiles that
/// run together never are.
const HALVINGS: usize = 512;

/// The most pairs of whole spans looked at.
const MAX_PAIRS: usize = 1 << 16;

/// One operand: its profile, its window, and the height of each ruling's ends over its profile
/// point, along the pair's direction.
struct Wall {
    sw: Swept,
    /// The profile's period where the net repeats along it: a closed curve in one wall, whose
    /// window may run over its seam.
    period: Option<f64>,
    window: [f64; 2],
    heights: [f64; 2],
    /// The sweep's direction, turned to run along the pair's.
    up: Vec3,
}

/// A stretch of a profile between two of its cuts: its range, within one span and in the
/// profile's own domain whichever period of the window it is from, and whether either end is
/// the window's.
#[derive(Clone, Copy)]
struct Cut {
    range: [f64; 2],
    ends: [bool; 2],
}

/// A piece of a profile and its control points.
#[derive(Clone)]
struct Piece {
    range: [f64; 2],
    ends: [bool; 2],
    hull: Vec<Vec3>,
}

/// A stretch of a way between two meetings, proved a graph over a direction ([`View::runs`]).
struct Run {
    piece: Piece,
    /// What it covers along the direction.
    over: [f64; 2],
    /// Whether it runs along it with the parameter.
    rising: bool,
    /// The second derivative of its height.
    bend: Ivl,
}

impl Piece {
    /// The side to read `p` from, for the piece's own derivative.
    fn side(&self, p: f64) -> Approach {
        if p < self.range[1] {
            Approach::Above
        } else {
            Approach::Below
        }
    }

    fn mid(&self) -> f64 {
        0.5 * (self.range[0] + self.range[1])
    }

    /// Whether `p` is where the window ends.
    fn is_end(&self, p: f64) -> bool {
        (self.ends[0] && p <= self.range[0]) || (self.ends[1] && p >= self.range[1])
    }
}

/// How a meeting is placed, the surest first.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Place {
    /// The extremum of a touch, where the profiles meet.
    Extremum,
    /// The end of a wall that lies on the other (row PF7411).
    Rim,
    /// The extremum of a touch, off the other profile within the tolerance.
    Bow,
    /// One with a wall's end on the other in the same piece.
    Arch,
    /// A piece's end no further than the tolerance from one.
    Level,
    /// A zero.
    Zero,
    /// A piece's end within the tolerance, the meeting itself there or past it.
    End,
}

/// Where the profiles meet.
#[derive(Clone, Copy)]
struct Meet {
    /// The parameters, in the profiles' own domains.
    at: [f64; 2],
    /// The distance there.
    gap: f64,
    contact: Contact,
    /// How far along the profiles another meeting is this one again, found from another pair:
    /// the tolerance about one placed; about one at a piece's end, the longest stretch within
    /// the tolerance it can lie on.
    reach: f64,
    /// That about a touch's extremum, of which a zero beside it is part.
    stretch: f64,
    place: Place,
}

impl Meet {
    /// How far off `k` this one may be `k` again. Two zeros are two crossings, unless both are
    /// beside one extremum within the tolerance. About a wall's end on the other the longer reach of
    /// the two is asked, to see what the wall does past it: what joins it from beyond the tolerance
    /// is not counted in it but hands the pair off ([`View::once`]).
    fn reach_to(&self, k: &Self) -> f64 {
        if k.place == Place::Rim {
            self.stretch.max(k.stretch)
        } else if k.place <= Place::Level {
            self.stretch
        } else {
            self.reach
        }
    }
}

/// A meeting with the profiles' points and derivatives there, and the sines between them on
/// every side of it each has.
struct Found {
    meet: Meet,
    points: [Vec3; 2],
    slopes: [Vec3; 2],
    sines: Vec<f64>,
}

impl Found {
    /// Whether the profiles meet as the contact says on both sides: a corner of one inside its
    /// window may only touch the other, or turn off a touch.
    fn holds(&self) -> bool {
        if self.meet.contact == Contact::Tangent {
            self.sines.iter().all(|s| s.abs() <= TANGENT_SINE)
        } else {
            self.sines.iter().all(|&s| s > 0.0) || self.sines.iter().all(|&s| s < 0.0)
        }
    }
}

impl Wall {
    /// `sw` over the extent `ne`, its heights along `e`, which its sweep runs along or against.
    fn of((sw, period): (Swept, Option<f64>), ne: &Extent2d, e: Vec3) -> Option<Self> {
        let ([s0, s1], window) = sw.windows(ne);
        let a = sw.lambda.point(s0, Approach::Above).ok()?[0];
        let b = sw.lambda.point(s1, Approach::Below).ok()?[0];
        let sign = if e.dot(sw.e) < 0.0 { -1.0 } else { 1.0 };
        let heights = [(sign * a).min(sign * b), (sign * a).max(sign * b)];
        let up = sw.e * sign;
        let whole = window[1] > window[0] && heights[1] > heights[0];
        let domain = sw.profile.knot_vector().ends();
        let inside = period.is_some() || (window[0] >= domain.0 && window[1] <= domain.1);
        (whole && inside).then_some(Self {
            sw,
            period,
            window,
            heights,
            up,
        })
    }

    fn piece(&self, cut: Cut) -> Option<Piece> {
        let [a, b] = cut.range;
        let c: NurbsCurve<3> = self.sw.profile.trimmed(Extent1d::new(a, b)?).ok()?;
        Some(Piece {
            range: cut.range,
            ends: cut.ends,
            hull: c.points().iter().map(|&p| vc(p)).collect(),
        })
    }

    /// The two halves of `x`, `None` where no parameter lies between its ends.
    fn halves(&self, x: &Piece) -> Option<[Piece; 2]> {
        let ([lo, hi], mid) = (x.range, x.mid());
        if mid <= lo || mid >= hi {
            return None;
        }
        let [first, last] = x.ends;
        let part = |range, ends| self.piece(Cut { range, ends });
        Some([
            part([lo, mid], [first, false])?,
            part([mid, hi], [false, last])?,
        ])
    }

    /// The window cut at the profile's knots, `None` past [`MAX_PIECES`] or where the window
    /// is too short beside its parameters to be halved down to [`MIN_SPLIT`].
    fn cuts(&self) -> Option<Vec<Cut>> {
        let [p0, p1] = self.window;
        let coarse = p0.abs().max(p1.abs()) * f64::EPSILON;
        // (not finite: neither holds)
        let fine = coarse <= (p1 - p0) * MIN_SPLIT;
        if !fine {
            return None;
        }
        let (lo, hi) = self.sw.profile.knot_vector().ends();
        let mut knots = self.sw.profile.knots().to_vec();
        knots.dedup();
        let (from, turns, l) = match self.period {
            None => (0.0, 1, 0.0),
            Some(l) => {
                let from = ((p0 - lo) / l).floor();
                let turns = ((p1 - lo) / l).ceil() - from;
                let few = turns >= 1.0 && turns * knots.len() as f64 <= MAX_PIECES as f64;
                (from, few.then_some(turns as usize)?, l)
            }
        };
        if knots.len() > MAX_PIECES {
            return None;
        }
        let mut out: Vec<Cut> = Vec::new();
        for i in 0..turns {
            let by = (from + i as f64) * l;
            let (a, b) = ((p0 - by).max(lo), (p1 - by).min(hi));
            let mut at = a;
            let inside = knots.iter().copied().filter(|&k| k > a && k < b);
            for k in inside.chain([b]) {
                if k > at {
                    out.push(Cut {
                        range: [at, k],
                        ends: [false; 2],
                    });
                    at = k;
                }
            }
        }
        out.first_mut()?.ends[0] = true;
        out.last_mut()?.ends[1] = true;
        Some(out)
    }

    /// The profile's point and derivative at `p`, read from `side`.
    fn read(&self, p: f64, side: Approach) -> Option<[Vec3; 2]> {
        Some(self.sw.profile.derivs::<2>(p, side).ok()?.map(vc))
    }

    /// The point and derivative of the piece `x` at `p`.
    fn at(&self, x: &Piece, p: f64) -> Option<[Vec3; 2]> {
        self.read(p, x.side(p))
    }

    /// The derivatives at `p` of `x` on each side of it the window has, over the seam of a
    /// closed profile too.
    fn sides(&self, x: &Piece, p: f64) -> Option<Vec<Vec3>> {
        let (lo, hi) = self.sw.profile.knot_vector().ends();
        let mut out = Vec::new();
        if !(x.ends[0] && p <= x.range[0]) {
            let q = if p > lo { p } else { hi };
            out.push(self.read(q, Approach::Below)?[1]);
        }
        if !(x.ends[1] && p >= x.range[1]) {
            let q = if p < hi { p } else { lo };
            out.push(self.read(q, Approach::Above)?[1]);
        }
        Some(out)
    }

    /// The second derivative of the profile's height along `n` over `d`, over the range `[r0, r1]` of one
    /// span; `None` where it is not proved a graph over `d` there.
    fn bend(&self, [r0, r1]: [f64; 2], [d, n]: [Vec3; 2]) -> Option<Ivl> {
        let profile = &self.sw.profile;
        // The range's own span, the one above its start and below its end: a point between
        // them may round to either and name a neighbour.
        let knots = profile.knot_vector();
        let span = knots.span(r0, Approach::Above).ok()?;
        if knots.span(r1, Approach::Below).ok()? != span {
            return None;
        }
        let (_, [v, k]) = profile.jet_on_piece::<Ivl, 2>(span, Ivl::new(r0, r1))?;
        let on = |v: [Ivl; 3], w: Vec3| {
            let [x, y, z] = v;
            x * Ivl::from(w.x) + y * Ivl::from(w.y) + z * Ivl::from(w.z)
        };
        let (xd, yd) = (on(v, d), on(v, n));
        let over = xd * xd * xd;
        let turns = xd * on(k, n) - yd * on(k, d);
        (over.lo > 0.0 || over.hi < 0.0).then(|| turns / over)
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
    for (m, [t0, t1]) in view.once(&a, &b, meets)? {
        let ([p, q], [dp, dq]) = (m.points, m.slopes);
        let across = view.flat((p + q) * 0.5);
        let origin = pt([across.x, across.y, across.z]);
        let contact = m.meet.contact;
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

    fn meets(&self, a: &Wall, b: &Wall) -> Option<Vec<Found>> {
        let (xs, ys) = (a.cuts()?, b.cuts()?);
        if xs.len() * ys.len() > MAX_PAIRS {
            return None;
        }
        let whole = |c: &Wall, cuts: Vec<Cut>| -> Option<Vec<Piece>> {
            cuts.into_iter().map(|k| c.piece(k)).collect()
        };
        let (xs, ys) = (whole(a, xs)?, whole(b, ys)?);
        let mut todo: Vec<(Piece, Piece)> = Vec::new();
        for x in &xs {
            let near = ys.iter().filter(|y| !self.apart((a, x), (b, y)));
            todo.extend(near.map(|y| (x.clone(), y.clone())));
        }
        let narrowest = [a, b].map(|c| (c.window[1] - c.window[0]) * MIN_SPLIT);
        let mut out: Vec<Found> = Vec::new();
        let mut halvings = 0;
        while let Some((x, y)) = todo.pop() {
            let met = if self.one_way(&x, &y) {
                self.meet(a, b, &x, &y)
            } else {
                self.touch(a, b, &x, &y)
            };
            if let Some(m) = met {
                out.push(self.found((a, &x), (b, &y), m)?);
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
            for half in wall.halves(cut)? {
                let (x, y) = if turn {
                    (half, y.clone())
                } else {
                    (x.clone(), half)
                };
                if !self.apart((a, &x), (b, &y)) {
                    todo.push((x, y));
                }
            }
        }
        Some(out)
    }

    fn found(&self, (a, x): (&Wall, &Piece), (b, y): (&Wall, &Piece), meet: Meet) -> Option<Found> {
        let [p, q] = meet.at;
        let ([g, dg], [h, dh]) = (a.at(x, p)?, b.at(y, q)?);
        let (da, db) = (a.sides(x, p)?, b.sides(y, q)?);
        let turns = da.iter().flat_map(|&s| db.iter().map(move |&t| (s, t)));
        Some(Found {
            meet,
            points: [g, h],
            slopes: [dg, dh],
            sines: turns.map(|(s, t)| self.sine(s, t)).collect(),
        })
    }

    /// The heights both walls have at `m`, `None` where they are further apart than the
    /// tolerance.
    fn heights(&self, a: &Wall, b: &Wall, m: &Found) -> Option<[f64; 2]> {
        let [ha, hb] = m.points.map(|p| p.dot(self.e));
        let t0 = (ha + a.heights[0]).max(hb + b.heights[0]);
        let t1 = (ha + a.heights[1]).min(hb + b.heights[1]);
        (t1 >= t0 - self.tol).then_some([t0, t1])
    }

    /// Each meeting once, with the heights both walls have there (module docs): those placed
    /// first, then the pieces' ends by their distance. `None` where one does not hold on its
    /// own or with those counted in it, or may or may not be another.
    fn once(&self, a: &Wall, b: &Wall, found: Vec<Found>) -> Option<Vec<(Found, [f64; 2])>> {
        let mut found: Vec<(Found, [f64; 2])> = found
            .into_iter()
            .filter_map(|m| self.heights(a, b, &m).map(|t| (m, t)))
            .collect();
        let along =
            |x: &Meet, y: &Meet| (x.at[0].total_cmp(&y.at[0])).then(x.at[1].total_cmp(&y.at[1]));
        found.sort_by(|(x, _), (y, _)| {
            let (x, y) = (&x.meet, &y.meet);
            (x.place.cmp(&y.place))
                .then(x.gap.total_cmp(&y.gap))
                .then(along(x, y))
        });
        let mut kept: Vec<(Found, [f64; 2])> = Vec::new();
        'found: for (m, t) in found {
            if !m.holds() || m.meet.place == Place::Arch {
                return None;
            }
            for (k, s) in &mut kept {
                let [p, q] = [m.points[0], k.points[0]].map(|p| self.flat(p));
                let reach = m.meet.reach_to(&k.meet);
                if (p - q).length() > reach {
                    continue;
                }
                let apart = t[0].max(s[0]) - t[1].min(s[1]) > self.tol;
                let alike = t
                    .iter()
                    .zip(s.iter())
                    .all(|(x, y)| (x - y).abs() <= self.tol);
                let beside = self
                    .beside(a, 0, &m, k, reach)
                    .zip(self.beside(b, 1, &m, k, reach));
                // A touch's long reach holds along the one stretch that is within the tolerance,
                // and two ends near one another may be far apart along a profile.
                let shallow = [m.meet.contact, k.meet.contact].contains(&Contact::Tangent);
                if let Some(((_, x), (_, y))) = &beside
                    && shallow
                    && !self.joined(a, b, k, [x.as_slice(), y.as_slice()])?
                {
                    continue;
                }
                if alike
                    && beside
                        .as_ref()
                        .is_some_and(|((x, _), (y, _))| x.max(*y) <= self.tol)
                {
                    // the wall leaves its end on the other and comes back to it, through it or to
                    // another end (module docs)
                    let returns = match m.meet.place {
                        Place::Rim | Place::Bow | Place::Zero => true,
                        Place::Level => m.meet.gap > self.w,
                        _ => false,
                    };
                    if k.meet.place == Place::Rim && returns && (p - q).length() > self.tol {
                        return None;
                    }
                    k.sines.extend(m.sines);
                    if !k.holds() {
                        return None;
                    }
                    continue 'found;
                }
                if beside.is_some() || !apart {
                    return None;
                }
            }
            kept.push((m, t));
        }
        kept.sort_by(|(x, _), (y, _)| along(&x.meet, &y.meet));
        Some(kept)
    }

    /// How far along the sweep the profile of `c`, operand `i`, leaves `k` on its way there from
    /// `m`, and that way, straight or over its seam where it is closed; `None` where it does not
    /// stay beside `k` seen along the sweep.
    fn beside(
        &self,
        c: &Wall,
        i: usize,
        m: &Found,
        k: &Found,
        reach: f64,
    ) -> Option<(f64, Vec<[f64; 2]>)> {
        let get = |f: &Found| Some((*f.meet.at.get(i)?, *f.points.get(i)?));
        let ((p, _), (q, o)) = (get(m)?, get(k)?);
        let far = 2.0 * (reach + self.tol);
        // the stretch lies in the hull of its points
        let near = |lo: f64, hi: f64| -> Option<f64> {
            if lo >= hi {
                return Some(0.0);
            }
            let part = c.sw.profile.trimmed(Extent1d::new(lo, hi)?).ok()?;
            part.points().iter().try_fold(0.0_f64, |most, &x| {
                let off = vc(x) - o;
                (self.flat(off).length() <= far).then(|| most.max(off.dot(self.e).abs()))
            })
        };
        let (lo, hi) = (p.min(q), p.max(q));
        if let Some(most) = near(lo, hi) {
            return Some((most, vec![[lo, hi]]));
        }
        let domain = c.sw.profile.knot_vector().ends();
        let (s0, s1) = if c.period.is_some() {
            domain
        } else {
            (c.window[0], c.window[1])
        };
        let ends = c.read(s0, Approach::Above).zip(c.read(s1, Approach::Below));
        let closed = ends.is_some_and(|([x, _], [y, _])| (x - y).length() <= self.tol);
        if !closed {
            return None;
        }
        let most = near(s0, lo)?.max(near(hi, s1)?);
        Some((most, vec![[s0, lo], [hi, s1]]))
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

    /// Whether the walls over the two pieces stand further apart than the tolerance along a
    /// direction between them, square to either's chord or along the sweep. Any direction
    /// proves it: each wall is bounded over its hull and its whole heights, rounded outward.
    fn apart(&self, (a, x): (&Wall, &Piece), (b, y): (&Wall, &Piece)) -> bool {
        let middle =
            |c: &Piece| c.hull.iter().fold(Vec3::ZERO, |m, &p| m + p) / c.hull.len() as f64;
        let chord = |c: &Piece| match (c.hull.first(), c.hull.last()) {
            (Some(&p), Some(&q)) => (q - p).cross(self.e),
            _ => Vec3::ZERO,
        };
        [middle(y) - middle(x), chord(x), chord(y), self.e]
            .into_iter()
            .any(|d| {
                let Some(d) = d.normalized() else {
                    return false;
                };
                let d = Vec3::from(d);
                let dot = |v: Vec3| {
                    let on = |p: f64, q: f64| Ivl::from(p) * Ivl::from(q);
                    on(v.x, d.x) + on(v.y, d.y) + on(v.z, d.z)
                };
                let over = |w: &Wall, c: &Piece| {
                    let hull = c.hull.iter().map(|&p| dot(p)).reduce(Ivl::hull);
                    let [h0, h1] = w.heights;
                    hull.map_or(Ivl::whole(), |h| h + Ivl::new(h0, h1) * dot(w.up))
                };
                let (p, q) = (over(a, x), over(b, y));
                (q - p).lo.max((p - q).lo) > self.tol + self.w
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
    fn meet(&self, a: &Wall, b: &Wall, on_a: &Piece, on_b: &Piece) -> Option<Meet> {
        let (x, y) = (on_a.range, on_b.range);
        let read = |p: f64, q: f64| -> Option<(Vec3, Vec3, Vec3)> {
            let ([g, dg], [h, dh]) = (a.at(on_a, p)?, b.at(on_b, q)?);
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
                let reach = if placed {
                    self.tol
                } else {
                    2.0 * self.tol / sine
                };
                best = Some(Meet {
                    at,
                    gap,
                    contact: Contact::Transversal,
                    reach,
                    stretch: reach,
                    place: if placed { Place::Zero } else { Place::End },
                });
            }
        }
        best
    }

    /// The touch of two pieces that bend apart (module docs), `None` where they are not proved to
    /// or hold none.
    fn touch(&self, a: &Wall, b: &Wall, x: &Piece, y: &Piece) -> Option<Meet> {
        let [o, along] = a.at(x, x.mid())?;
        let (o, d) = (self.flat(o), Vec3::from(self.flat(along).normalized()?));
        let n = self.e.cross(d);
        let (bend_a, bend_b) = (a.bend(x.range, [d, n])?, b.bend(y.range, [d, n])?);
        // both over the heights' common stretch
        let across = |c: &Wall, r: &Piece, p: f64| Some((self.flat(c.at(r, p)?[0]) - o).dot(d));
        let (a0, a1) = (across(a, x, x.range[0])?, across(a, x, x.range[1])?);
        let (b0, b1) = (across(b, y, y.range[0])?, across(b, y, y.range[1])?);
        let (lo, hi) = (a0.min(a1).max(b0.min(b1)), a0.max(a1).min(b0.max(b1)));
        if hi < lo - self.tol {
            return None;
        }
        let (lo, hi) = (lo.min(hi), hi.max(lo));
        // the height difference and its slope over `t`, and the parameters there
        let read = |t: f64| -> Option<(f64, f64, [f64; 2])> {
            let (p, q) = (self.foot(a, x, o, d, t)?, self.foot(b, y, o, d, t)?);
            let ([g, dg], [h, dh]) = (a.at(x, p)?, b.at(y, q)?);
            let slope = |v: Vec3| v.dot(n) / v.dot(d);
            Some(((g - h).dot(n), slope(dg) - slope(dh), [p, q]))
        };
        let (left, right) = (read(lo)?, read(hi)?);
        // Two profiles that end where the other does, one either side: they meet there alone,
        // however they bend.
        let [p, q] = left.2;
        if hi - lo <= self.tol && x.is_end(p) && y.is_end(q) {
            let met = left.0.abs() <= self.tol && left.1.abs() <= TANGENT_SINE;
            return met.then_some(Meet {
                at: [p, q],
                gap: left.0.abs(),
                contact: Contact::Tangent,
                reach: 2.0 * self.tol,
                stretch: 2.0 * self.tol,
                place: Place::End,
            });
        }
        let least = (bend_a - bend_b).mig();
        if least.is_nan() || least <= 0.0 {
            return None;
        }
        let stretch = 4.0 * (self.tol / least).sqrt();
        let flat = |(h, s, at): (f64, f64, [f64; 2]), place: Place| Meet {
            at,
            gap: h.abs(),
            contact: Contact::Tangent,
            reach: match place {
                Place::Extremum | Place::Bow | Place::Arch => self.tol,
                Place::Level => 2.0 * self.tol,
                // two pieces that share it place it as near as the slope lets the slack
                Place::Rim | Place::Zero => self.tol.max(4.0 * self.w / s.abs()).min(stretch),
                Place::End => stretch,
            },
            stretch: match place {
                Place::Extremum | Place::Bow | Place::Arch => self.tol,
                Place::Level => 2.0 * self.tol,
                Place::Rim | Place::Zero | Place::End => stretch,
            },
            place,
        };
        // `p` is found by steps, so a rounding off the end: the two are told by their points
        let ends = |c: &Wall, r: &Piece, p: f64| {
            let near = |(on, e): (bool, f64)| {
                let to = c.at(r, e).zip(c.at(r, p));
                on && to.is_some_and(|([g, _], [h, _])| self.flat(g - h).length() <= self.w)
            };
            r.ends.into_iter().zip(r.range).any(near)
        };
        let rim = |r: &(f64, f64, [f64; 2])| {
            let [p, q] = r.2;
            r.0.abs() <= self.w && (ends(a, x, p) || ends(b, y, q))
        };
        if left.1 * right.1 < 0.0 {
            let slope = |t: f64| read(t).map(|r| r.1);
            let found = read(super::root(&slope, lo, hi)?)?;
            if found.0.abs() <= self.w {
                return Some(flat(found, Place::Extremum));
            }
            return (found.0.abs() <= self.tol).then(|| match (rim(&left), rim(&right)) {
                (false, false) => flat(found, Place::Bow),
                _ => flat(found, Place::Arch),
            });
        }
        // an extremum at a cut may show its slope's change on neither side of it
        let level =
            |r: &(f64, f64, [f64; 2])| r.0.abs() <= self.tol && r.1.abs() <= least * self.tol;
        if let Some(end) = [left, right].into_iter().find(level) {
            return Some(flat(end, Place::Level));
        }
        // `h` runs one way from here on
        let (near, far) = if left.0.abs() <= right.0.abs() {
            (left, right)
        } else {
            (right, left)
        };
        let (at, place) = if rim(&near) {
            (near, Place::Rim)
        } else if near.0.abs() <= self.w {
            (near, Place::Zero)
        } else if near.0 * far.0 < 0.0 {
            let height = |t: f64| read(t).map(|r| r.0);
            (read(super::root(&height, lo, hi)?)?, Place::Zero)
        } else {
            (near, Place::End)
        };
        (at.0.abs() <= self.tol && at.1.abs() <= TANGENT_SINE).then(|| flat(at, place))
    }

    /// Whether the profiles stay within the tolerance of one another all the way along `ways`,
    /// from another meeting to `k`: not where they part past it at a point between, and `None`
    /// where neither is proved, as where a way turns back.
    ///
    /// Where both ways keep that near `k` itself there is no more to ask. Else each must be a
    /// graph over one direction, that of the first at `k`, over which their heights are read. A
    /// height is no further from its chord than its greatest second derivative times an eighth
    /// of the chord's length squared.
    fn joined(&self, a: &Wall, b: &Wall, k: &Found, ways: [&[[f64; 2]]; 2]) -> Option<bool> {
        let most = self.tol + self.w;
        // whether the stretch `[lo, hi]` of `c`, in the hull of its points, keeps that near `x`
        let keeps = |c: &Wall, [lo, hi]: [f64; 2], x: Vec3| -> Option<bool> {
            if lo >= hi {
                return Some(true);
            }
            let part = c.sw.profile.trimmed(Extent1d::new(lo, hi)?).ok()?;
            let near = |&p: &[f64; 3]| self.flat(vc(p) - x).length() <= most;
            Some(part.points().iter().all(near))
        };
        let ([way_a, way_b], [at_a, at_b]) = (ways, k.points);
        let mut short = true;
        for (c, way, x) in [(a, way_a, at_b), (b, way_b, at_a)] {
            for &stretch in way {
                short = short && keeps(c, stretch, x)?;
            }
        }
        if short {
            return Some(true);
        }
        let [first, _] = k.slopes;
        let d = Vec3::from(self.flat(first).normalized()?);
        let axes = [d, self.e.cross(d)];
        let o = self.flat(at_a);
        let (xs, ys) = (self.runs(a, way_a, o, axes)?, self.runs(b, way_b, o, axes)?);
        let covers = |runs: &[Run]| {
            let ends = runs.iter().map(|r| r.over);
            ends.reduce(|[s, t], [u, v]| [s.min(u), t.max(v)])
        };
        let ([s0, s1], [t0, t1]) = (covers(&xs)?, covers(&ys)?);
        let both = [s0.max(t0), s1.min(t1)];
        if both[1] < both[0] {
            return None;
        }
        // what one covers past the other's end keeps near that end
        for (c, runs, other, others) in [(a, &xs, b, &ys), (b, &ys, a, &xs)] {
            for (end, below) in [(both[0], true), (both[1], false)] {
                let holds = |r: &&Run| r.over[0] <= end && end <= r.over[1];
                let there = others.iter().find(holds)?;
                let x = other.at(&there.piece, self.foot(other, &there.piece, o, d, end)?)?[0];
                for r in runs {
                    let past = if below {
                        r.over[0] < end
                    } else {
                        r.over[1] > end
                    };
                    if !past {
                        continue;
                    }
                    let [lo, hi] = r.piece.range;
                    let stretch = if holds(&r) {
                        let p = self.foot(c, &r.piece, o, d, end)?;
                        if r.rising == below { [lo, p] } else { [p, hi] }
                    } else {
                        [lo, hi]
                    };
                    if !keeps(c, stretch, x)? {
                        return None;
                    }
                }
            }
        }
        let mut todo = Vec::new();
        for x in &xs {
            for y in &ys {
                let (lo, hi) = (x.over[0].max(y.over[0]), x.over[1].min(y.over[1]));
                if lo <= hi {
                    todo.push((x, y, lo, hi));
                }
            }
        }
        let [_, n] = axes;
        let mut halvings = 0;
        while let Some((x, y, lo, hi)) = todo.pop() {
            let read = |t: f64| -> Option<(f64, [f64; 2])> {
                let p = self.foot(a, &x.piece, o, d, t)?;
                let q = self.foot(b, &y.piece, o, d, t)?;
                let gap = a.at(&x.piece, p)?[0] - b.at(&y.piece, q)?[0];
                Some((gap.dot(n).abs(), [p, q]))
            };
            let ((h0, [p0, q0]), (h1, [p1, q1])) = (read(lo)?, read(hi)?);
            if h0.max(h1) > most {
                return Some(false);
            }
            let bend = |c: &Wall, r: &Run, p: f64, q: f64| {
                c.bend([p.min(q), p.max(q)], axes).unwrap_or(r.bend)
            };
            let turns = (bend(a, x, p0, p1) - bend(b, y, q0, q1)).mag();
            if h0.max(h1) + 0.125 * turns * (hi - lo) * (hi - lo) <= most {
                continue;
            }
            halvings += 1;
            let mid = 0.5 * (lo + hi);
            if halvings > HALVINGS || mid <= lo || mid >= hi {
                return None;
            }
            todo.extend([(x, y, lo, mid), (x, y, mid, hi)]);
        }
        Some(true)
    }

    /// The stretches `way` of `c` cut at its knots and halved until each is proved a graph over
    /// `d`, seen from `o`; `None` where one is not, where they do not all run one way, or where
    /// one does not start where the last ended.
    fn runs(&self, c: &Wall, way: &[[f64; 2]], o: Vec3, [d, n]: [Vec3; 2]) -> Option<Vec<Run>> {
        let mut todo: Vec<[f64; 2]> = Vec::new();
        for &[lo, hi] in way {
            let knots = c.sw.profile.knots().iter().copied();
            let mut at = lo;
            for p in knots.filter(|&p| p > lo && p < hi).chain([hi]) {
                if p > at {
                    todo.push([at, p]);
                    at = p;
                }
            }
        }
        let mut out: Vec<Run> = Vec::new();
        let mut halvings = 0;
        while let Some([lo, hi]) = todo.pop() {
            let Some(bend) = c.bend([lo, hi], [d, n]) else {
                halvings += 1;
                let mid = 0.5 * (lo + hi);
                if halvings > HALVINGS || mid <= lo || mid >= hi {
                    return None;
                }
                todo.extend([[lo, mid], [mid, hi]]);
                continue;
            };
            let piece = Piece {
                range: [lo, hi],
                ends: [false; 2],
                hull: Vec::new(),
            };
            let on = |p: f64| Some((self.flat(c.at(&piece, p)?[0]) - o).dot(d));
            let (s, t) = (on(lo)?, on(hi)?);
            out.push(Run {
                piece,
                over: [s.min(t), s.max(t)],
                rising: t > s,
                bend,
            });
        }
        let rising = out.first()?.rising;
        if out.iter().any(|r| r.rising != rising) {
            return None;
        }
        out.sort_by(|x, y| x.over[0].total_cmp(&y.over[0]));
        let mut ends = out.iter().zip(out.iter().skip(1));
        let whole = ends.all(|(x, y)| (y.over[0] - x.over[1]).abs() <= self.w);
        whole.then_some(out)
    }

    /// The parameter in `r`, over which `c` is a graph over `d`, whose point stands at `t` along
    /// `d` from `o`, by Newton's steps kept to a bracket.
    fn foot(&self, c: &Wall, r: &Piece, o: Vec3, d: Vec3, t: f64) -> Option<f64> {
        let read = |p: f64| -> Option<(f64, f64)> {
            let [g, dg] = c.at(r, p)?;
            Some(((self.flat(g) - o).dot(d) - t, dg.dot(d)))
        };
        let [r0, r1] = r.range;
        let (mut lo, mut hi) = (r0, r1);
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
            let step = (p - f / df).clamp(r0, r1);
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
}

#[cfg(test)]
mod tests;
