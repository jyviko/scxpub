// Written for solidcorex. Apache-2.0.
//! A cone and a cylinder read as one touch along the generator they share, a crescent under
//! the resolution between them and the rest of their section (PF3410, PF3990;
//! [`scx_ssi::analytic::crescent_generator`]). Stage 2 places a rim's touch on the generator
//! ([`rim_touch`]), stage 4 answers the pair with it and keeps the reading
//! ([`FaceFace::crescents`](crate::faceface::FaceFace)), and the build names what the
//! selection leaves out along it ([`spans`]): one reading ([`read`]), over the faces' own
//! extents and at the pair's coincidence ([`pair_accuracy`]), for all three.

use scx_brep::{Edge, Face, FaceId};
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::consts::EPS_REL;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::{Contact, SharedCrescent, SharedGenerator};
use scx_surface::{Contact as HitContact, CurveSurfaceHit, Surface};

use crate::contact::{Touched, pair_accuracy};
use crate::error::BooleanError;
use crate::faceface::FaceFace;
use crate::geom::{Operands, Side};

/// Whether `a` and `b` are a cone and a cylinder, either way round.
pub(crate) fn cone_cylinder(a: &Surface, b: &Surface) -> bool {
    matches!(
        (a, b),
        (Surface::Cone(_), Surface::Cylinder(_)) | (Surface::Cylinder(_), Surface::Cone(_))
    )
}

/// How `a`'s face and `b`'s touch where the closed form reads them as one touch over the
/// crescent beside the generator they share, at the coincidence `reach`.
pub(crate) fn touch([a, b]: [Face<'_>; 2], reach: f64) -> Option<SharedCrescent> {
    if !cone_cylinder(a.surface(), b.surface()) {
        return None;
    }
    scx_ssi::analytic::shared_crescent(
        (a.surface(), &a.uv_box()?),
        (b.surface(), &b.uv_box()?),
        Length::from_mm(reach),
    )
}

/// The generator of [`touch`], where the faces touch along it.
pub(crate) fn read(faces: [Face<'_>; 2], reach: f64) -> Option<SharedGenerator> {
    match touch(faces, reach)? {
        SharedCrescent::Along(line) => Some(line),
        SharedCrescent::Beside(_) => None,
    }
}

/// Where the circle edge `ed` of `side`, touching the face `other` at `t`, meets the
/// generator one of its own faces shares with `other` ([`read`]). The intersector reads the
/// edge's two crossings with `other`, on the generator and on the rest of the pair's quartic,
/// as one touch between them (the edge lies in the crescent there, within a few 1e-11 of
/// `other`), but the pair's answer, the generator, ends where it meets the edge, so the
/// touch is placed there ([`on_rim`]). `None` for any other edge or pair, and where the edge
/// ends short of the generator: the touch stays where it was found.
///
/// # Errors
///
/// [`pair_accuracy`]'s.
// perf: the pair's accuracy, its class and the rest's spans, once per tangent hit of a circle
// edge of a cone or cylinder on the other.
pub(crate) fn rim_touch(
    (ops, side, touched): (Operands<'_>, Side, &Touched),
    ed: Edge<'_>,
    other: Face<'_>,
    (curve, interval, t): (&Curve, Extent1d, f64),
    over: &Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<CurveSurfaceHit>, BooleanError> {
    let Curve::Circle(c) = curve else {
        return Ok(None);
    };
    for fin in ed.fins() {
        let Some(own) = ops.of(side).face(fin.face) else {
            continue;
        };
        if !cone_cylinder(own.surface(), other.surface()) {
            continue;
        }
        // A face stage 2 does not hold is in no pair of stage 4's.
        let (Some(mine), Some(theirs)) = (
            touched.parts(side, own.id()),
            touched.parts(side.other(), other.id()),
        ) else {
            continue;
        };
        let faces = match side {
            Side::A => [(own, mine), (other, theirs)],
            Side::B => [(other, theirs), (own, mine)],
        };
        let [pa, pb] = pair_accuracy(ops, faces, budget, stop)?;
        let reach = ops.coincidence(pa, pb);
        let Some(line) = read(faces.map(|f| f.0), reach) else {
            continue;
        };
        let ends = ends_on(&line, own, ed, reach);
        let Some(t) = on_rim(&line, c, (interval, ends), t, reach) else {
            continue;
        };
        let point = c.point(t);
        let uv = match other.surface() {
            Surface::Cone(k) => k.invert(point, Some(over)).foot().at,
            Surface::Cylinder(k) => k.invert(point, Some(over)).foot().at,
            _ => continue,
        };
        return Ok(Some(CurveSurfaceHit::Point {
            t,
            uv,
            point,
            contact: HitContact::Tangent,
        }));
    }
    Ok(None)
}

/// The parameter in `interval` where the shared generator `line` meets the circle `c`, for a
/// touch at `t` on the crescent beside it (no farther off the generator than its widest chord,
/// to the coincidence `reach`): the generator's crossing with the circle's plane, on the
/// circle within `reach`, at the turn of its angle that lies inside `interval`, the nearest
/// to `t` of several. Where none does, an end of the interval that is the vertex of an edge
/// lying on the generator (`ends`, [`ends_on`]: a rim split at the seam or the generator edge
/// the walls touch along, PF3990) and that the generator runs through as far as the stored
/// numbers can tell ([`through`]). The rounding alone never makes an end the generator's: an
/// edge that ends short of it, by however little, does not meet it.
pub(crate) fn on_rim(
    line: &SharedGenerator,
    c: &Circle,
    (interval, ends): (Extent1d, [bool; 2]),
    t: f64,
    reach: f64,
) -> Option<f64> {
    let w = c.point(t) - line.apex;
    if (w - line.d * w.dot(line.d)).length() > line.wide.mm() + reach {
        return None;
    }
    let f = c.frame();
    let den = line.d.dot(f.z().as_vec());
    if den == 0.0 {
        return None;
    }
    let x = line.apex + line.d * ((f.origin() - line.apex).dot(f.z().as_vec()) / den);
    let w = x - f.origin();
    let angle = fmath::atan2(
        w.dot(f.y().as_vec()) * c.sense().sign(),
        w.dot(f.x().as_vec()),
    );
    let tau = core::f64::consts::TAU;
    let near = angle + ((t - angle) / tau).round() * tau;
    let nearest = |s: &f64, r: &f64| (s - t).abs().total_cmp(&(r - t).abs());
    let s = [near - tau, near, near + tau]
        .into_iter()
        .filter(|s| (interval.min()..=interval.max()).contains(s))
        .min_by(nearest)
        .or_else(|| {
            [interval.min(), interval.max()]
                .into_iter()
                .zip(ends)
                .filter(|&(end, held)| held && through(line, c, end))
                .map(|(end, _)| end)
                .min_by(nearest)
        })?;
    (c.point(s).distance(x) <= reach).then_some(s)
}

/// Whether each end of the edge `ed`, a rim of the face `own`, is the vertex of another edge of
/// that face lying on the generator `line` within `reach`: its seam, or an edge along the
/// generator that ends the face there.
pub(crate) fn ends_on(
    line: &SharedGenerator,
    own: Face<'_>,
    ed: Edge<'_>,
    reach: f64,
) -> [bool; 2] {
    ed.ends().map(|v| {
        own.loops().flat_map(scx_brep::Loop::uses).any(|u| {
            let e = u.edge();
            e.id() != ed.id()
                && e.ends().contains(&v)
                && matches!(e.shape(), scx_brep::EdgeShape::Curve { curve, interval }
                    if along(line, curve, *interval, reach).is_some())
        })
    })
}

/// Whether the stored numbers allow the generator `line` to run through the point of the circle
/// `c` at `end`: the enclosure of how far its crossing with the circle's plane stands off that
/// point along the circle holds zero, on the same half of the circle. The displacement is read
/// as a length along the tangent there, so no angle and no turn of one is rounded. Not where
/// the enclosure is wider than the numeric zero of the place's size ([`EPS_REL`]): the
/// generator meets the plane too flat, or its direction is too poorly held, to say. It rules
/// an end out and never in: [`on_rim`] asks which vertex the end is.
///
/// In interval arithmetic, along each axis apart (a rim far off along one is held no worse
/// along the others), with `o` the circle's centre, `z` its axis, `e` its point at `end`, `run =
/// (o - apex) . z / d . z` and the crossing `x = apex + run d`: `x - e = (run d - (o - apex)) -
/// (e - o)`, against the tangent `z x (e - o) / r`. The apex and `d` are held to the
/// generator's own bounds, `o` to `gamma_4` of each coordinate, `z` to `gamma_4`, and `e - o`, its
/// axes, radius, sine and cosine and their products and sum, to `gamma_16 r` and the stored `end`'s
/// `gamma_4 |end| r`.
fn through(line: &SharedGenerator, c: &Circle, end: f64) -> bool {
    let f = c.frame();
    let r = c.radius().mm();
    let held = |x: f64, by: f64| Ivl::checked(x - by, x + by);
    let vector = |v: Vec3, by: f64| [v.x, v.y, v.z].map(|x| held(x, by));
    let dot = |[a0, a1, a2]: [Ivl; 3], [b0, b1, b2]: [Ivl; 3]| a0 * b0 + a1 * b1 + a2 * b2;
    let (o, apex, [e0, e1, e2]) = (f.origin(), line.apex, line.off);
    let part = |o: f64, a: f64, by: f64| held(o, gamma(4) * o.abs()) - held(a, by);
    let q = [
        part(o.x, apex.x, e0),
        part(o.y, apex.y, e1),
        part(o.z, apex.z, e2),
    ];
    let z = vector(f.z().as_vec(), gamma(4));
    let d = vector(line.d, line.turn);
    let (sin, cos) = fmath::sin_cos(end);
    let arm = (f.x().as_vec() * cos + f.y().as_vec() * (sin * c.sense().sign())) * r;
    let arm = vector(arm, (gamma(16) + gamma(4) * end.abs()) * r);
    let den = dot(d, z);
    if den.mig() <= 0.0 {
        return false;
    }
    let run = dot(q, z) / den;
    // The crossing from the centre, and from the circle's point.
    let [x0, x1, x2] = [d[0] * run - q[0], d[1] * run - q[1], d[2] * run - q[2]];
    if !dot([x0, x1, x2], arm).is_positive() {
        return false;
    }
    let tangent = [
        z[1] * arm[2] - z[2] * arm[1],
        z[2] * arm[0] - z[0] * arm[2],
        z[0] * arm[1] - z[1] * arm[0],
    ];
    let slip = dot([x0 - arm[0], x1 - arm[1], x2 - arm[2]], tangent) / Ivl::from(r);
    let size = 1.0 + o.to_vec().length() + r;
    slip.lo <= 0.0 && slip.hi >= 0.0 && slip.hi - slip.lo <= 2.0 * EPS_REL * size
}

/// Where `p` is along `line`, from its `apex` along `d`, and how far off it.
pub(crate) fn place_along(line: &SharedGenerator, p: Point3) -> (f64, f64) {
    let w = p - line.apex;
    let along = w.dot(line.d);
    (along, (w - line.d * along).length())
}

/// The points of a hull of `curve`'s piece over `t`, in order along it ([`Curve::hull_points`]),
/// and how far each may stand from the exact one: the piece lies in their hull, and no plane
/// meets it more often than their polygon. Not the control points of the piece's NURBS form: a
/// hyperbola's takes its corner from where the end tangents meet, which has no answer on an arc as
/// straight as a cone's cut beside a ruling.
fn hull(curve: &Curve, t: Extent1d) -> Option<(Vec<Point3>, f64)> {
    let (points, rounding) = curve.hull_points(t.min(), t.max())?;
    Some((points, rounding * 3.0_f64.sqrt()))
}

/// Whether `curve` over `t` is proved to stay within `reach` of the crescent beside `line`, no
/// farther off the generator than its widest chord: the distance from a line is convex, so its
/// most over the piece's hull is its most over the piece.
pub(crate) fn within(line: &SharedGenerator, curve: &Curve, t: Extent1d, reach: f64) -> bool {
    let most = line.wide.mm() + reach;
    hull(curve, t).is_some_and(|(ps, off)| ps.iter().all(|&p| place_along(line, p).1 + off <= most))
}

/// A side of a place along a generator: towards the least place of a piece, or its most.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Toward {
    Least,
    Most,
}

/// A piece of the section beside a generator, running along it one way.
pub(crate) struct Along<'a> {
    line: &'a SharedGenerator,
    curve: &'a Curve,
    /// Its parameters at its least and its most place along the generator.
    t: [f64; 2],
    /// Those places.
    run: [f64; 2],
    /// The way it stands off the generator, square to it: its end farther off's. Both walls keep
    /// within the slack of the plane through the generator along it, over the crescent.
    off: Vec3,
}

impl<'a> Along<'a> {
    /// `curve` over `t`, where it is proved to run along `line` one way: its control points do.
    pub(crate) fn new(line: &'a SharedGenerator, curve: &'a Curve, t: Extent1d) -> Option<Self> {
        let (points, off) = hull(curve, t)?;
        let at: Vec<f64> = points.iter().map(|&p| place_along(line, p).0).collect();
        // Two pieces of the hull name their shared end twice, each to its rounding.
        let (&first, &last) = (at.first()?, at.last()?);
        let t = if first < last && at.is_sorted_by(|p, q| *q >= *p - 2.0 * off) {
            [t.min(), t.max()]
        } else if first > last && at.is_sorted_by(|p, q| *p >= *q - 2.0 * off) {
            [t.max(), t.min()]
        } else {
            return None;
        };
        let run = t.map(|t| place_along(line, curve.point(t)).0);
        let [p, q] = t.map(|t| across(line, curve.point(t)));
        let off = if p.length() < q.length() { q } else { p };
        Some(Self {
            line,
            curve,
            t,
            run,
            off: *off.normalized()?,
        })
    }

    /// Its parameter next to the place `at` along the generator, on the side of it `toward`: there
    /// its place is read at `at` or before it, or at `at` or past it. The parameters may be too
    /// coarse to hold `at` itself, and then it is the last on that side. The piece's end for a
    /// place past it.
    fn param(&self, at: f64, toward: Toward) -> f64 {
        let [mut a, mut b] = self.t;
        let [mut p, mut q] = self.run;
        if at <= p {
            return a;
        }
        if at >= q {
            return b;
        }
        let close = 4.0 * f64::EPSILON * (p.abs() + q.abs());
        // Aimed as far to the side asked as still counts as there: a place read on the other side
        // of `at` is never the answer.
        let aim = match toward {
            Toward::Least => at - close,
            Toward::Most => at + close,
        };
        // The place between, by the chord, and by halves each third time: the piece runs one way.
        for k in 0..192 {
            let half = 0.5 * (a + b);
            let chord = a + (b - a) * ((aim - p) / (q - p));
            let inside = chord > a.min(b) && chord < a.max(b);
            let m = if k % 3 < 2 && inside { chord } else { half };
            if m == a || m == b {
                break;
            }
            let x = place_along(self.line, self.curve.point(m)).0;
            let there = match toward {
                Toward::Least => x <= at,
                Toward::Most => x >= at,
            };
            if there && (x - aim).abs() <= close {
                return m;
            }
            if x < at || (x <= at && toward == Toward::Least) {
                (a, p) = (m, x);
            } else {
                (b, q) = (m, x);
            }
        }
        match toward {
            Toward::Least => a,
            Toward::Most => b,
        }
    }

    /// Its parameters over the stretch `run` of the generator, at its least place and at its
    /// most: they enclose it, as far as the piece goes ([`Self::param`]).
    fn enclosing(&self, [lo, hi]: [f64; 2]) -> [f64; 2] {
        [self.param(lo, Toward::Least), self.param(hi, Toward::Most)]
    }

    /// Its parameters over the stretch `run` of the generator, all of it the piece has
    /// ([`Self::enclosing`]), one alone for a stretch of no length. `None` for a stretch past
    /// either end.
    fn over(&self, run: [f64; 2]) -> Option<Extent1d> {
        if run[1] < self.run[0] || run[0] > self.run[1] {
            return None;
        }
        let [p, q] = self.enclosing(run);
        Extent1d::new(p.min(q), p.max(q))
    }

    /// The stretches of it no one of the runs `held` holds, in order, but for those that are one
    /// place with the end of a held one: all of the piece from that end to the far end of the
    /// stretch is proved within `reach` of its point at that end, in space. Along the generator
    /// alone the two ends are only at least so far apart. A held stretch no longer than `reach` is
    /// no such end, so no chain of short ones lets more go than the first of them would.
    // perf: the section is read only for a stretch no longer than `reach`.
    fn open(&self, held: &[[f64; 2]], reach: f64) -> Vec<[f64; 2]> {
        let held = joined(held.to_vec(), 0.0);
        let long = || held.iter().filter(|h| h.length() > reach);
        let mut gaps = uncovered(self.run, &held);
        gaps.retain(|&[lo, hi]| {
            let before = long().map(Extent1d::max).filter(|&e| e <= lo);
            let past = long().map(Extent1d::min).filter(|&e| e >= hi);
            let one_place = |run: [f64; 2], first: bool| {
                if run[1] - run[0] > reach || run[0] < self.run[0] || run[1] > self.run[1] {
                    return false;
                }
                let [s, t] = self.enclosing(run);
                let end = self.curve.point(if first { s } else { t });
                self.curve.stays_within(s, t, end, reach)
            };
            !(before
                .max_by(f64::total_cmp)
                .is_some_and(|e| one_place([e, hi], true))
                || past
                    .min_by(f64::total_cmp)
                    .is_some_and(|e| one_place([lo, e], false)))
        });
        gaps
    }

    /// Its parameters over what no one of the runs `held` holds ([`Self::open`]), in order: all of
    /// each such stretch, and by as much more as the parameters are coarse. Two that meet so are
    /// one. `None` where a stretch has no parameters: then none of the piece is shown to be held.
    pub(crate) fn left(&self, held: &[[f64; 2]], reach: f64) -> Option<Vec<Extent1d>> {
        let mut out: Vec<Extent1d> = Vec::new();
        for run in self.open(held, reach) {
            let t = self.over(run)?;
            match out.last_mut() {
                Some(last) if last.min() <= t.max() && t.min() <= last.max() => {
                    *last = Extent1d::new(last.min().min(t.min()), last.max().max(t.max()))?;
                }
                _ => out.push(t),
            }
        }
        Some(out)
    }

    /// Whether any of it that no one of the runs `held` holds ([`Self::open`]) is within `far` of
    /// `p` along the generator.
    pub(crate) fn open_near(&self, p: Point3, held: &[[f64; 2]], reach: f64, far: f64) -> bool {
        let at = place_along(self.line, p).0;
        self.open(held, reach)
            .iter()
            .any(|&[lo, hi]| at >= lo - far && at <= hi + far)
    }

    /// Its point at the place `at` along the generator.
    fn point(&self, at: f64) -> Point3 {
        self.curve.point(self.param(at, Toward::Least))
    }

    /// Whether `curve` over `t` is proved to run in the crescent this piece bounds: no farther off
    /// the generator than its widest chord ([`within`]), within `reach` of the plane the walls
    /// touch along, and on the piece's own side of the generator wherever the two run
    /// beside each other. A distance off the generator alone does not tell the two sides apart.
    /// Each is a half space or a ball about a line, so the hulls show it.
    pub(crate) fn beside(&self, curve: &Curve, t: Extent1d, reach: f64) -> bool {
        let square = self.line.d.cross(self.off);
        let own_side = |curve: &Curve, t: Extent1d| {
            hull(curve, t).is_some_and(|(ps, off)| {
                ps.iter()
                    .map(|&p| across(self.line, p))
                    .all(|w| w.dot(self.off) >= off - reach && w.dot(square).abs() + off <= reach)
            })
        };
        let [p, q] = [t.min(), t.max()].map(|t| place_along(self.line, curve.point(t)).0);
        within(self.line, curve, t, reach)
            && own_side(curve, t)
            && self
                .over([p.min(q), p.max(q)])
                .is_none_or(|t| own_side(self.curve, t))
    }

    /// Where a side of a face, the edge `side` from its parameter `from` towards `to`, stands as
    /// far off the generator as this piece does: the first such of the parameters a halving apart
    /// towards `from`. And the piece's own point there, where that is no farther than `gap` from the
    /// side's: the two cross. The distance off the generator alone does not show it. It is the same
    /// on the other side of the generator, and past an end of the piece.
    pub(crate) fn reached_by(
        &self,
        (side, from, to): (&Curve, f64, f64),
        gap: f64,
    ) -> Option<(f64, Option<Point3>)> {
        let past = |t: f64| {
            let (at, off) = place_along(self.line, side.point(t));
            off >= place_along(self.line, self.point(at)).1
        };
        if past(from) || !past(to) {
            return None;
        }
        let (mut a, mut b) = (from, to);
        for _ in 0..64 {
            let m = 0.5 * (a + b);
            if m == a || m == b {
                break;
            }
            if past(m) {
                b = m;
            } else {
                a = m;
            }
        }
        let p = side.point(a);
        let own = self.point(place_along(self.line, p).0);
        Some((a, (own.distance(p) <= gap).then_some(own)))
    }

    /// The most a side across the crescent may run along the generator, `lean` for each unit
    /// across it, and `reach`.
    pub(crate) fn widest(&self, lean: f64, reach: f64) -> f64 {
        lean * self.line.wide.mm() + reach
    }
}

/// How `p` stands off `line`, square to it.
fn across(line: &SharedGenerator, p: Point3) -> Vec3 {
    let w = p - line.apex;
    w - line.d * w.dot(line.d)
}

/// How far along the generator a side of either wall square to its axis, or to the generator, may
/// lean for each unit it runs across: `max(tan alpha, 1)`, `alpha` the cone's half angle.
pub(crate) fn lean(walls: [&Surface; 2]) -> f64 {
    walls
        .into_iter()
        .map(|w| match w {
            Surface::Cone(c) => fmath::tan(c.half_angle()).abs(),
            _ => 0.0,
        })
        .fold(1.0, f64::max)
}

/// The stretches of `run` no one of `held` holds, in order, however short. `held` is in order and
/// no two of it meet ([`joined`]).
fn uncovered(run: [f64; 2], held: &[Extent1d]) -> Vec<[f64; 2]> {
    let [mut at, end] = run;
    let mut out = Vec::new();
    for [lo, hi] in held.iter().map(|h| [h.min(), h.max()]).chain([[end, end]]) {
        let lo = lo.min(end);
        if lo > at {
            out.push([at, lo]);
        }
        at = at.max(hi);
    }
    out
}

/// The stretches of a pair's shared generator its faces touch along beside a crescent wider
/// than the slack.
pub(crate) struct Spans<'a> {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    pub(crate) line: &'a SharedGenerator,
    /// The connected stretches, as runs from the generator's `apex` along `d`, in order.
    pub(crate) runs: Vec<Extent1d>,
}

/// Each pair of `ff.crescents` whose crescent is wider than the slack, with the stretches of
/// its generator the faces touch along: its tangent sections on the generator, and the edges
/// of either operand's two walls lying on the other's along it (a seam on the ruling, where
/// stage 4 reads the edge and keeps no section, PF3990). Pieces that meet or overlap, the two
/// operands' seams lying on one another among them, are one stretch.
///
/// perf: nothing without such a pair; else one pass over the sections and the lying pieces.
pub(crate) fn spans<'a>(ops: Operands<'_>, ff: &'a FaceFace) -> Vec<Spans<'a>> {
    let wide = |line: &SharedGenerator| line.wide.mm() > 0.0;
    ff.crescents
        .iter()
        .filter(|(_, (line, _))| wide(line))
        .filter_map(|(&faces, (line, reach))| {
            let mut runs: Vec<[f64; 2]> = ff
                .sections
                .iter()
                .filter(|s| s.faces == faces && s.contact == Contact::Tangent)
                .filter_map(|s| along(line, &s.curve, s.t, *reach))
                .collect();
            for l in &ff.lying {
                let Some(ed) = ops.of(l.side).edge(l.edge) else {
                    continue;
                };
                let [mine, theirs] = match l.side {
                    Side::A => faces,
                    Side::B => [faces[1], faces[0]],
                };
                if l.face != theirs || !ed.fins().any(|f| f.face == mine) {
                    continue;
                }
                if let scx_brep::EdgeShape::Curve { curve, .. } = ed.shape() {
                    runs.extend(along(line, curve, l.t, *reach));
                }
            }
            let runs = joined(runs, *reach);
            (!runs.is_empty()).then_some(Spans { faces, line, runs })
        })
        .collect()
}

/// The connected stretches of `runs`, in order: pieces no more than `reach` apart are one.
pub(crate) fn joined(mut runs: Vec<[f64; 2]>, reach: f64) -> Vec<Extent1d> {
    runs.sort_by(|p, q| p[0].total_cmp(&q[0]));
    let mut out: Vec<[f64; 2]> = Vec::with_capacity(runs.len());
    for [lo, hi] in runs {
        match out.last_mut() {
            Some(last) if lo <= last[1] + reach => last[1] = last[1].max(hi),
            _ => out.push([lo, hi]),
        }
    }
    out.into_iter()
        .filter_map(|[lo, hi]| Extent1d::new(lo, hi))
        .collect()
}

/// The stretch of the generator `line` the straight `curve` runs along over `t`, both its ends
/// within `reach` of it.
pub(crate) fn along(
    line: &SharedGenerator,
    curve: &Curve,
    t: Extent1d,
    reach: f64,
) -> Option<[f64; 2]> {
    if !matches!(curve, Curve::Line(_)) {
        return None;
    }
    let mut runs = [0.0; 2];
    for (run, t) in runs.iter_mut().zip([t.min(), t.max()]) {
        let w = curve.point(t) - line.apex;
        *run = w.dot(line.d);
        if (w - line.d * *run).length() > reach {
            return None;
        }
    }
    let [p, q] = runs;
    Some([p.min(q), p.max(q)])
}

#[cfg(test)]
mod tests {
    use scx_curve::{Curve, Line};
    use scx_num::extent1d::Extent1d;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_ssi::analytic::SharedGenerator;

    use super::Along;

    /// The generator along z from the origin, the crescent beside it `1.5e-3` wide.
    fn along_z() -> SharedGenerator {
        SharedGenerator {
            apex: Point3::ORIGIN,
            d: Vec3::new(0.0, 0.0, 1.0),
            wide: Length::from_mm(1.5e-3),
            off: [0.0; 3],
            turn: 0.0,
        }
    }

    fn line(from: [f64; 3], d: [f64; 3]) -> Curve {
        let d = Vec3::new(d[0], d[1], d[2]);
        Curve::Line(Line::new(Point3::new(from[0], from[1], from[2]), d).unwrap())
    }

    fn over(lo: f64, hi: f64) -> Extent1d {
        Extent1d::new(lo, hi).unwrap()
    }

    /// PF6944: a side across the crescent is taken to the piece's own point, not to one as far off
    /// the generator on its other side; and only what runs on the piece's side is beside it.
    #[test]
    fn a_side_on_the_other_side_of_the_generator_is_not_beside_the_piece() {
        let gen_z = along_z();
        let section = line([1.4e-3, 0.0, 0.0], [0.0, 0.0, 1.0]);
        let piece = Along::new(&gen_z, &section, over(0.0, 5.0)).unwrap();
        // Square to the generator at z 2 through (1e-3, 0): the piece is 4e-4 off along +x, the
        // same distance from the generator 2.4e-3 off along -x.
        let side = line([1e-3, 0.0, 2.0], [1.0, 0.0, 0.0]);
        let (t, at) = piece.reached_by((&side, 0.0, 1.0), 1e-5).unwrap();
        assert!((t - 4e-4).abs() <= 1e-12, "{t}");
        assert!(at.unwrap().distance(Point3::new(1.4e-3, 0.0, 2.0)) <= 1e-12);
        let (t, at) = piece.reached_by((&side, 0.0, -1.0), 1e-5).unwrap();
        assert!((t + 2.4e-3).abs() <= 1e-12 && at.is_none(), "{t} {at:?}");
        assert!(piece.beside(&side, over(0.0, 4e-4), 1e-5));
        assert!(!piece.beside(&side, over(-2.4e-3, 0.0), 1e-5));
        // An edge along the generator: on the piece's side, on the other, and off the walls' plane.
        let edge = |x: f64, y: f64| line([x, y, 0.0], [0.0, 0.0, 1.0]);
        assert!(piece.beside(&edge(1e-3, 0.0), over(1.0, 3.0), 1e-5));
        assert!(!piece.beside(&edge(-1e-3, 0.0), over(1.0, 3.0), 1e-5));
        assert!(!piece.beside(&edge(0.0, 1e-3), over(1.0, 3.0), 1e-5));
    }

    /// Both ways along a line that starts `far` along the generator from `[x, y, 0]`, the piece of it
    /// over the places 0 to `most`.
    fn both_ways([x, y]: [f64; 2], far: f64, most: f64) -> [(Curve, Extent1d); 2] {
        [
            (line([x, y, -far], [0.0, 0.0, 1.0]), over(far, far + most)),
            (line([x, y, far], [0.0, 0.0, -1.0]), over(far - most, far)),
        ]
    }

    /// The places along the generator of what is left of `piece`, in order.
    fn places(piece: &Along<'_>, held: &[[f64; 2]]) -> Vec<[f64; 2]> {
        let z = |t: f64| piece.curve.point(t).z;
        let left = piece.left(held, 1e-5).unwrap();
        left.iter()
            .map(|t| [t.min(), t.max()].map(z))
            .map(|[p, q]| [p.min(q), p.max(q)])
            .collect()
    }

    /// PF6944: a stretch the parameters are too coarse for is left whole, with what they add at its
    /// ends, whichever way the piece runs. A line whose parameters start at 1e12 are 1.2e-4 apart
    /// there: the first gap has none inside it, the second two, both short of its ends.
    #[test]
    fn a_stretch_the_parameters_are_too_coarse_for_is_left_whole() {
        let gen_z = along_z();
        let grain = 1.3e-4;
        for (curve, t) in both_ways([1e-3, 0.0], 1e12, 1.0) {
            let piece = Along::new(&gen_z, &curve, t).unwrap();
            for gap in [[0.500_01, 0.500_06], [0.500_13, 0.500_60]] {
                let left = places(&piece, &[[-1.0, gap[0]], [gap[1], 2.0]]);
                let [[lo, hi]] = left[..] else {
                    panic!("{gap:?}: {left:?}");
                };
                assert!(lo <= gap[0] && hi >= gap[1], "{gap:?}: {lo} {hi}");
                assert!(lo > gap[0] - grain && hi < gap[1] + grain, "{lo} {hi}");
            }
            // Shorter than the coincidence, but the parameters cannot show it to be one place.
            assert_eq!(
                places(&piece, &[[-1.0, 0.500_01], [0.500_015, 2.0]]).len(),
                1
            );
            // Two with less than a parameter's step held between them are one.
            let held = [[-1.0, 0.5], [0.500_31, 0.500_32], [0.500_6, 2.0]];
            assert_eq!(places(&piece, &held).len(), 1);
            assert!(places(&piece, &[[-1.0, 2.0]]).is_empty());
            assert_eq!(places(&piece, &[]), [[0.0, 1.0]]);
        }
    }

    /// PF6944: a stretch short along the generator is not one place with the edge that ends there
    /// where the section runs across: here 5e-6 along it and 1e-4 in space, ten times the
    /// coincidence, at either end and either way along the curve.
    #[test]
    fn a_stretch_short_along_the_generator_and_long_in_space_is_left() {
        let gen_z = along_z();
        let (from, to) = ([1e-3, 0.0, 0.0], [1.2e-3, 0.0, 1e-5]);
        let d = [2e-4, 0.0, 1e-5];
        let half = 5e-6;
        for curve in [line(from, d), line(to, d.map(|x| -x))] {
            let piece = Along::new(&gen_z, &curve, over(0.0, 1.0)).unwrap();
            for (held, open, at) in [
                ([-1.0, half], [half, 1e-5], to),
                ([half, 1.0], [0.0, half], from),
            ] {
                let left = piece.left(&[held], 1e-5).unwrap();
                let [t] = left[..] else {
                    panic!("{left:?}");
                };
                assert!((t.length() - 0.5).abs() <= 1e-12, "{t:?}");
                let [p, q] = places(&piece, &[held])[0];
                assert!(p <= open[0] + 1e-18 && q >= open[1] - 1e-18, "{p} {q}");
                let near = Point3::new(at[0], at[1], at[2]);
                assert!(piece.open_near(near, &[held], 1e-5, 1e-12));
            }
            // The last 4e-7 along it is 8e-6 in space: one place with the end of the edge.
            assert!(piece.left(&[[-1.0, 9.6e-6]], 1e-5).unwrap().is_empty());
            assert!(piece.left(&[[4e-7, 1.0]], 1e-5).unwrap().is_empty());
        }
    }

    /// PF6944: what no edge in contact runs beside is left, and all of it: with none, with
    /// a part held at either end or in the middle, and between two that do not meet.
    #[test]
    fn what_no_edge_runs_beside_is_left() {
        let gen_z = along_z();
        for (curve, t) in both_ways([1e-3, 0.0], 0.0, 3.0) {
            let piece = Along::new(&gen_z, &curve, t).unwrap();
            let is = |held: &[[f64; 2]], want: &[[f64; 2]]| {
                let mut left = places(&piece, held);
                left.sort_by(|p, q| p[0].total_cmp(&q[0]));
                let same = |(p, q): (&[f64; 2], &[f64; 2])| {
                    p[0] <= q[0] && p[1] >= q[1] && q[0] - p[0] <= 1e-14 && p[1] - q[1] <= 1e-14
                };
                let all = left.len() == want.len() && left.iter().zip(want).all(same);
                assert!(all, "{held:?}: {left:?}, not {want:?}");
            };
            is(&[], &[[0.0, 3.0]]);
            is(&[[0.0, 3.0]], &[]);
            is(&[[-1.0, 4.0]], &[]);
            is(&[[0.0, 2.0]], &[[2.0, 3.0]]);
            is(&[[1.0, 3.0]], &[[0.0, 1.0]]);
            is(&[[1.0, 2.0]], &[[0.0, 1.0], [2.0, 3.0]]);
            // Outside the run, nothing of it.
            is(&[[-2.0, -1.0], [4.0, 5.0]], &[[0.0, 3.0]]);
            // A chain, found in any order and lying over one another, and one with a gap.
            is(&[[1.2, 3.0], [0.0, 1.2]], &[]);
            is(&[[0.0, 2.0], [0.5, 1.0], [1.5, 3.0]], &[]);
            is(&[[0.0, 1.2], [1.3, 3.0]], &[[1.2, 1.3]]);
            // Ends within the coincidence are one place, and no farther.
            is(&[[5e-6, 1.2], [1.200_005, 3.0 - 5e-6]], &[]);
            is(&[[2e-5, 3.0]], &[[0.0, 2e-5]]);
            // Held stretches shorter than the coincidence, each as near the next: they hold their own
            // and let go what the long one's end does, not a chain of it.
            let chain: Vec<[f64; 2]> = (0..10)
                .map(|i| f64::from(i) * 8e-6)
                .map(|z| [z, z])
                .collect();
            is(&chain, &[[0.0, 3.0]]);
            let mut after = vec![[-1.0, 0.0], [8e-5, 4.0]];
            after.extend(&chain);
            is(&after, &[[8e-6, 7.2e-5]]);
        }
        // A piece that short is left where no edge meets it, and one place with one that does.
        for (curve, t) in both_ways([1e-3, 0.0], 0.0, 5e-6) {
            let piece = Along::new(&gen_z, &curve, t).unwrap();
            let left = |held: &[[f64; 2]]| piece.left(held, 1e-5).unwrap().len();
            assert_eq!([left(&[]), left(&[[-2.0, -1.0], [1.0, 2.0]])], [1, 1]);
            assert_eq!([left(&[[-1.0, 0.0]]), left(&[[5e-6, 1.0]])], [0, 0]);
        }
    }
}
