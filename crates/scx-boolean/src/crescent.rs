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
use scx_num::vector3d::Vec3;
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
        SharedCrescent::Beside => None,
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
