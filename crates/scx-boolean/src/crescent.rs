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

    /// Its parameter at the place `at` along the generator, or at the end nearest that.
    fn param(&self, at: f64) -> f64 {
        let [mut a, mut b] = self.t;
        let [mut p, mut q] = self.run;
        if at <= p {
            return a;
        }
        if at >= q {
            return b;
        }
        let close = 4.0 * f64::EPSILON * (p.abs() + q.abs());
        // The place between, by the chord, and by halves each third time: the piece runs one way.
        for k in 0..192 {
            let half = 0.5 * (a + b);
            let chord = a + (b - a) * ((at - p) / (q - p));
            let inside = chord > a.min(b) && chord < a.max(b);
            let m = if k % 3 < 2 && inside { chord } else { half };
            if m == a || m == b {
                break;
            }
            let x = place_along(self.line, self.curve.point(m)).0;
            if (x - at).abs() <= close {
                return m;
            }
            if x < at {
                (a, p) = (m, x);
            } else {
                (b, q) = (m, x);
            }
        }
        0.5 * (a + b)
    }

    /// Its parameters over the stretch `run` of the generator.
    fn over(&self, run: [f64; 2]) -> Option<Extent1d> {
        let [p, q] = run.map(|at| self.param(at));
        Extent1d::new(p.min(q), p.max(q)).filter(|t| t.length() > 0.0)
    }

    /// Its parameters over what no one of the runs `held` holds ([`uncovered`]), in order. `None`
    /// where a stretch is left that no parameters of the piece hold: then none of the piece is
    /// shown to be held.
    pub(crate) fn left(&self, held: &[[f64; 2]], reach: f64) -> Option<Vec<Extent1d>> {
        uncovered(self.run, held, reach)
            .into_iter()
            .map(|run| self.over(run))
            .collect()
    }

    /// Whether any of it that no one of the runs `held` holds is within `far` of `p` along the
    /// generator.
    pub(crate) fn open_near(&self, p: Point3, held: &[[f64; 2]], reach: f64, far: f64) -> bool {
        let at = place_along(self.line, p).0;
        uncovered(self.run, held, reach)
            .iter()
            .any(|&[lo, hi]| at >= lo - far && at <= hi + far)
    }

    /// Its point at the place `at` along the generator.
    fn point(&self, at: f64) -> Point3 {
        self.curve.point(self.param(at))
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

/// The stretches of `run` no one of `held` holds, in order. One no longer than `reach` that a held
/// stretch meets is one place with that stretch's end; one that meets none is left however short
/// it is (PF6944).
fn uncovered(run: [f64; 2], held: &[[f64; 2]], reach: f64) -> Vec<[f64; 2]> {
    let mut sorted = held.to_vec();
    sorted.sort_by(|p, q| p[0].total_cmp(&q[0]));
    let [mut at, end] = run;
    let mut out = Vec::new();
    for [lo, hi] in sorted.into_iter().chain([[end, end]]) {
        let lo = lo.min(end);
        let met = || held.iter().any(|&[p, q]| p <= lo && q >= at);
        if lo - at > reach || (lo > at && !met()) {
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

    use super::{Along, uncovered};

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

    /// PF6944: a stretch no parameters hold is not dropped: the piece is not read as held. A line
    /// whose parameters start at 1e12 are 1.2e-4 apart there.
    #[test]
    fn a_stretch_no_parameters_hold_is_not_lost() {
        let gen_z = along_z();
        let far = line([1e-3, 0.0, -1e12], [0.0, 0.0, 1.0]);
        let piece = Along::new(&gen_z, &far, over(1e12, 1e12 + 1.0)).unwrap();
        let gap = [0.500_01, 0.500_06];
        let held = [[-1.0, gap[0]], [gap[1], 2.0]];
        assert_eq!(uncovered([0.0, 1.0], &held, 1e-5), [gap]);
        assert_eq!(piece.left(&held, 1e-5), None);
        assert_eq!(piece.left(&[[-1.0, 2.0]], 1e-5), Some(Vec::new()));
        assert!(piece.left(&[], 1e-5).is_some_and(|v| v.len() == 1));
    }

    /// PF6944: what no edge in contact runs beside is left, and all of it: with none, with
    /// a part held at either end or in the middle, and between two that do not meet.
    #[test]
    fn what_no_edge_runs_beside_is_left() {
        let left = |held: &[[f64; 2]]| uncovered([0.0, 3.0], held, 1e-5);
        assert_eq!(left(&[]), [[0.0, 3.0]]);
        assert!(left(&[[0.0, 3.0]]).is_empty() && left(&[[-1.0, 4.0]]).is_empty());
        assert_eq!(left(&[[0.0, 2.0]]), [[2.0, 3.0]]);
        assert_eq!(left(&[[1.0, 3.0]]), [[0.0, 1.0]]);
        assert_eq!(left(&[[1.0, 2.0]]), [[0.0, 1.0], [2.0, 3.0]]);
        // Outside the run, nothing of it.
        assert_eq!(left(&[[-2.0, -1.0], [4.0, 5.0]]), [[0.0, 3.0]]);
        // A chain, found in any order and lying over one another, and one with a gap.
        assert!(left(&[[1.2, 3.0], [0.0, 1.2]]).is_empty());
        assert!(left(&[[0.0, 2.0], [0.5, 1.0], [1.5, 3.0]]).is_empty());
        assert_eq!(left(&[[0.0, 1.2], [1.3, 3.0]]), [[1.2, 1.3]]);
        // Ends within the coincidence are one place, and no farther.
        assert!(left(&[[5e-6, 1.2], [1.200_005, 3.0 - 5e-6]]).is_empty());
        assert_eq!(left(&[[2e-5, 3.0]]), [[0.0, 2e-5]]);
        // A run that short is left where no edge meets it, and one place with an edge that does.
        let short = |held: &[[f64; 2]]| uncovered([0.0, 5e-6], held, 1e-5);
        assert_eq!(short(&[]), [[0.0, 5e-6]]);
        assert_eq!(short(&[[-2.0, -1.0], [1.0, 2.0]]), [[0.0, 5e-6]]);
        assert!(short(&[[-1.0, 0.0]]).is_empty() && short(&[[5e-6, 1.0]]).is_empty());
    }
}
