// Written for solidcorex. Apache-2.0.
//! The shape of each NURBS UV trim on its face (row `R10K1`): tests 11 and 13 of the pin's
//! curve check (`SmBSplineCurve::AssertValid`, which the pin's body check runs on every edge
//! use's UV trim with its face's surface, `nurbs::b_spline_curve::p3`). [`run`] runs them
//! under [`Scope::Full`](crate::Scope::Full) on each use whose pcurve is a NURBS curve:
//!
//! - test 11: the trim's speed in `(u, v)` against `tol = (|box| / |domain|) / 10^4`, its
//!   control box's diagonal over its parameter length (the pin's `bounded_scale`), away
//!   from the domain's ends;
//! - test 13: the radius of curvature of the trim mapped by the Cholesky factor of the
//!   surface's first fundamental form at the trim's middle (or at the centre of the
//!   surface's domain where the middle is a singular point; the fork's WR-560
//!   `sm_TrimMetric`), against the mapped box's diagonal over at most one parameter unit,
//!   over 10^4 (the pin's `bounded_radius_tol`, row PF4510: a radius is a length); on the trim
//!   itself against its own box so read where the surface has no metric at either point.
//!
//! **Whole spans of the use, not the whole trim** (row PF5004). The pin reads each use's own
//! trim. Here an edge may run over an interval of a curve shared by several edges (a loft's
//! section rim, one edge per side), and its pcurve then holds the whole rim's image: on a face
//! square to some of the rim's sides those sides map to a point, a span of zero speed outside
//! the edge (a pleat lofted flush with a slab's face, its top rim's cross sides on the face).
//! As the curve check reads the curve ([`crate::curves`]), the trim is read on the smallest
//! run of its own spans holding the use's interval: no knot added, so a rounding off a knot
//! leaves no sliver span. The piece only says where to read: the tolerances and the metric
//! stay the recorded trim's (its box, parameter length and middle), so a use read whole
//! answers as before and a shorter piece's smaller box does not move a reading across them
//! (a fillet's round-end trim, read at its edge's end over tiny spans, corpus case 24512#5).
//!
//! A reading below its tolerance is passed over only where [`certify_image`] proves the
//! trim's image on the surface clears it over the whole trim: its speed against the mapped
//! box's tolerance (the pin's #23062), its radius over the trim less its zero-speed end
//! stretches (the pin's WR-560 bound), and [`certify_stretch`] each stretch to half the
//! growth line it stands for. A trim the bound does not clear is a [`Finding::TrimShape`].
//!
//! **Zero-speed ends.** At an end whose two control points coincide and whose second
//! derivative does not vanish, the radius vanishes as `|t - t_end|`; within the stretch
//! where that growth puts it below the tolerance (the fork's WR-668
//! `sm_ZeroSpeedRadiusStretch`, on the mapped trim moved to the end) a reading is that
//! growth and is passed over.
//!
//! **Basis.** Each finding is [`Basis::Sampled`], owed [`Owed::TrimShape`]: the pin finds the
//! minima of the speed and the radius by its global search; here they are read at
//! [`SAMPLES`] points inside each span and at each knot from both sides, and the edge
//! condition of a stretch (the faces' normals parallel at the vertex, [`tangent_end`]) is
//! read at that one point. The bounds themselves are certified.
//!
//! A stretch counts only at an end that is a vertex of the trim's edge at which the edge's
//! faces are tangent ([`tangent_end`], the rest of the fork's `sm_IsZeroSpeedTangentEnd`), or
//! (solidcore after tangency-labs/solidcraft#26442) of an edge bounding a plane where the trim
//! stops exactly ([`bounds_plane`], [`scx_curve::exact_zero_leg`]: a letter's collapsed handle on a cap):
//! elsewhere coincident end control points are a kink, and the reading stands.
//!
//! The work charged is one unit per reading; the bound runs only on a trim with a reading
//! below its tolerance, at most once per test.
//!
//! **The memo (row `PF4571`).** The readings and bounds read the trim and its face's surface
//! and nothing else; of the use they ask only whether an end may have a zero-speed stretch
//! ([`tangent_end`]) and whether a sharp reading is a true knee ([`knee::true_knee`]). So
//! [`run`] keeps each use's reading in the caller's [`Scratch`] (the pin's incremental check,
//! solidcore `geom/check_memo.rs`, whose face digest holds each use's trim and its face's
//! surface), keyed by the surface's bits (the health memo's, [`crate::health`]), written and
//! folded once a face and shared by its uses' keys, and the trim's record bits with the ends
//! of the piece read, compared in full. The kept reading holds its faults,
//! its least true knee and each question asked with its answer; it is read only where each
//! question asked again of this use answers as it did, else the trim is read afresh, so a
//! use whose edge or neighbours changed is read as cold. A hit charges the recorded work,
//! the same count a recompute charges (the readings, charged before any is taken), so a warm
//! check spends and stops as a cold one. A trim or surface with no record is read without
//! the memo, as is a pcurve offered in place of a use's ([`crate::trim_shape`]).

use core::convert::Infallible;
use std::borrow::Cow;
use std::sync::Arc;

use scx_brep::op::{Memo, Scratch, Weigh, bits_key};
use scx_brep::{Brep, Edge, EdgeId, Use, UseGeom};
use scx_curve::{Curve2, bounded_radius_tol, zero_speed_stretch};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::domain::Clamp;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::hypot;
use scx_num::math::EFF_ZERO;
use scx_num::vector2d::Point2;
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_record::{Record, Writer};
use scx_surface::{ImageBound, Surface, certify_image, certify_stretch};

use crate::curves::spans_over;
use crate::error::CheckError;
use crate::findings::{Finding, TrimFault};
use crate::knee::{self, Knee};

/// The readings inside each span of a trim, besides its knots.
pub(crate) const SAMPLES: usize = 8;

/// The Cholesky factor `[a, b, c]` of a first fundamental form: `(u, v) -> (a u + b v, c v)`.
type Metric = [f64; 3];

/// The pin's `bounded_scale` tolerance of a curve whose box has diagonal `size` over a
/// parameter length `len`: a ten-thousandth of its average speed.
fn scale_tol(size: f64, len: f64) -> f64 {
    (size / len) / 10_000.0
}

/// The diagonal of the box round `pts`; `None` for no points or a non-finite one.
fn box_diagonal(pts: impl Iterator<Item = [f64; 2]>) -> Option<f64> {
    let mut lo = [f64::INFINITY; 2];
    let mut hi = [f64::NEG_INFINITY; 2];
    for [x, y] in pts {
        lo = [lo[0].min(x), lo[1].min(y)];
        hi = [hi[0].max(x), hi[1].max(y)];
    }
    let d = hypot(hi[0] - lo[0], hi[1] - lo[1]);
    d.is_finite().then_some(d)
}

fn map(l: Metric, [x, y]: [f64; 2]) -> [f64; 2] {
    [l[0] * x + l[1] * y, l[2] * y]
}

/// The surface's first fundamental form `[E, F, G]` at `uv`, taken from below in both
/// directions (as the pin), when it is positive definite.
fn form_at(surface: &Surface, uv: Point2) -> Option<[f64; 3]> {
    let jet = surface.jet::<1>(uv, [Approach::Below; 2]);
    let (du, dv) = (jet.get(1, 0)?, jet.get(0, 1)?);
    let efg = [du.dot(du), du.dot(dv), dv.dot(dv)];
    (efg[0] > 0.0 && efg[0] * efg[2] - efg[1] * efg[1] > 0.0).then_some(efg)
}

/// The trim metric (the fork's `sm_TrimMetric`): the Cholesky factor of the surface's first
/// fundamental form at the trim's middle, else at the centre of the surface's domain.
fn metric(trim: &NurbsCurve<2>, surface: &Surface, mid: f64) -> Option<Metric> {
    let at_mid = trim
        .point(mid, Approach::Above)
        .ok()
        .and_then(|[u, v]| form_at(surface, Point2::new(u, v)));
    let efg = at_mid.or_else(|| {
        let d = surface.domain();
        let centre = Point2::new(
            d.u.working(Clamp::Sample).mid(),
            d.v.working(Clamp::Sample).mid(),
        );
        form_at(surface, centre)
    })?;
    let a = efg[0].sqrt();
    Some([
        a,
        efg[1] / a,
        (efg[0] * efg[2] - efg[1] * efg[1]).sqrt() / a,
    ])
}

/// The parameters read on `trim`: each knot from both sides and [`SAMPLES`] points inside
/// each span between.
fn readings<const D: usize>(trim: &NurbsCurve<D>) -> Vec<(f64, Approach)> {
    let knots: Vec<f64> = trim.knot_vector().breakpoints().map(|(k, _)| k).collect();
    let mut out = Vec::with_capacity(knots.len() * (SAMPLES + 2));
    for (&a, &b) in knots.iter().zip(knots.iter().skip(1)) {
        out.push((a, Approach::Above));
        out.extend((0..SAMPLES).map(|j| {
            let f = (j as f64 + 0.5) / SAMPLES as f64;
            (a + f * (b - a), Approach::Above)
        }));
        out.push((b, Approach::Below));
    }
    out
}

/// The parameters, in order, at which an edge on `curve` reads a radius below the check's
/// tolerance: test 14's readings of the curve itself (at the trims' places: each knot from both
/// sides and [`SAMPLES`] points inside each span) and test 13's of each trim in `trims` on its
/// surface, each against the tolerance of its own whole box, no reading passed over as a true
/// knee ([`crate::knee`]). For a constructor that writes a crossing which turns that tightly: a
/// piece cut off about the turn is read against its own, smaller box (row PF6383, as PF4052 at
/// an edge's end). Readings, not a proof that the radius stays above the tolerance between them;
/// the check still asks each edge it is given.
///
/// # Errors
///
/// [`CheckError::Exhausted`]: the budget, charged a unit for each reading.
pub fn sharp_places(
    curve: &NurbsCurve<3>,
    trims: &[(&Surface, &NurbsCurve<2>)],
    budget: &mut Budget,
) -> Result<Vec<f64>, CheckError> {
    let mut out = Vec::new();
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in curve.points() {
        for ((l, h), &x) in lo.iter_mut().zip(hi.iter_mut()).zip(p) {
            *l = l.min(x);
            *h = h.max(x);
        }
    }
    let v = |[x, y, z]: [f64; 3]| scx_num::vector3d::Vec3::new(x, y, z);
    let dom = curve.domain();
    let tol = bounded_radius_tol((v(hi) - v(lo)).length(), dom.max() - dom.min());
    let at = readings(curve);
    budget
        .charge(at.len() as u64)
        .map_err(|e| CheckError::Exhausted { limit: e.limit })?;
    for (t, side) in at {
        if let Ok([_, d1, d2]) = curve.derivs::<3>(t, side)
            && knee::radius3(v(d1), v(d2)) < tol
        {
            out.push(t);
        }
    }
    for (surface, trim) in trims {
        // asked of each reading below the tolerance, `faults` lists none of them
        let place = |t, _| {
            out.push(t);
            true
        };
        faults(trim, trim, surface, |_| true, place, budget)?;
    }
    out.sort_by(f64::total_cmp);
    out.dedup();
    Ok(out)
}

/// The radius of curvature of a plane curve with derivatives `d1`, `d2`; infinite where it
/// does not turn.
fn radius_of(d1: [f64; 2], d2: [f64; 2]) -> f64 {
    let cross = (d1[0] * d2[1] - d1[1] * d2[0]).abs();
    let speed = hypot(d1[0], d1[1]);
    if cross > 0.0 {
        speed * speed * speed / cross
    } else {
        f64::INFINITY
    }
}

/// `trim` with its control points mapped by `l` (identity for `None`) and moved so that its
/// end `end` (0: the start, 1: the end) is at the origin.
fn moved(trim: &NurbsCurve<2>, l: Option<Metric>, end: usize) -> Option<NurbsCurve<2>> {
    let pts = trim.points();
    let at = |p: [f64; 2]| l.map_or(p, |l| map(l, p));
    let o = at(*if end == 0 { pts.first() } else { pts.last() }?);
    let points = pts
        .iter()
        .map(|&p| {
            let [x, y] = at(p);
            [x - o[0], y - o[1]]
        })
        .collect();
    let weights = trim.weights().map(<[f64]>::to_vec);
    NurbsCurve::new(trim.knot_vector().clone(), points, weights).ok()
}

/// The zero-speed stretch at end `end` (0: the start, 1: the end) of `trim` (the fork's
/// `sm_ZeroSpeedRadiusStretch`, WR-668): where its two end control points coincide and its
/// second derivative does not vanish, [`zero_speed_stretch`] of the trim mapped by `l` and
/// moved to the end (the reading the 3D curve check shares), the length over which the
/// radius's growth from the end keeps it below `radius_tol`. `0` for no stretch.
fn stretch(trim: &NurbsCurve<2>, l: Option<Metric>, end: usize, radius_tol: f64) -> f64 {
    let pts = trim.points();
    let pair = if end == 0 {
        pts.first().zip(pts.get(1))
    } else {
        pts.last()
            .zip(pts.len().checked_sub(2).and_then(|i| pts.get(i)))
    };
    let Some((&p_end, &p_next)) = pair else {
        return 0.0;
    };
    let scaled_zero = EFF_ZERO * (1.0 + p_end[0].abs().max(p_end[1].abs()));
    if hypot(p_end[0] - p_next[0], p_end[1] - p_next[1]) > scaled_zero {
        return 0.0;
    }
    let dom = trim.domain();
    let (param, side) = if end == 0 {
        (dom.min(), Approach::Above)
    } else {
        (dom.max(), Approach::Below)
    };
    if !trim
        .derivs::<3>(param, side)
        .is_ok_and(|[_, _, d2]| hypot(d2[0], d2[1]) > scaled_zero)
    {
        return 0.0;
    }
    moved(trim, l, end)
        .and_then(|local| zero_speed_stretch(&local, end, radius_tol))
        .unwrap_or(0.0)
}

/// The least reading of `found` (parameter, value), if any.
fn least(found: impl Iterator<Item = (f64, f64)>) -> Option<(f64, f64)> {
    found.fold(None, |best: Option<(f64, f64)>, (t, v)| match best {
        Some((_, b)) if b <= v => best,
        _ => Some((t, v)),
    })
}

/// A failed test: which, the parameter of the worst reading, its value and the tolerance.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Fault {
    kind: TrimFault,
    at: f64,
    value: f64,
    tol: f64,
}

/// Whether end `end` (0: the start, 1: the end) of the NURBS trim `trim` of the use `u`
/// (over the edge's `interval`) is a zero-speed tangent end as far as its edge goes (the
/// edge half of the fork's `sm_IsZeroSpeedTangentEnd`, WR-668; the curve half is
/// [`stretch`]): the trim's end is the edge's end, and the faces of the edge's uses are
/// tangent there ([`faces_tangent`]), or (solidcore after tangency-labs/solidcraft#26442) the
/// edge bounds a plane ([`bounds_plane`]) and the trim stops there exactly
/// ([`scx_curve::exact_zero_leg`]). Either way the stretch is then certified on the surface
/// ([`certify_stretch`]), the solidcore fix's `stretch_clears_on_surface`.
fn tangent_end(u: Use<'_>, trim: &NurbsCurve<2>, interval: Extent1d, end: usize) -> bool {
    let dom = trim.domain();
    let near = EFF_ZERO * (1.0 + (dom.max() - dom.min()));
    let (param, edge_end) = if end == 0 {
        (dom.min(), interval.min())
    } else {
        (dom.max(), interval.max())
    };
    (edge_end - param).abs() <= near
        && (faces_tangent(u.edge(), edge_end)
            || (bounds_plane(u.edge()) && scx_curve::exact_zero_leg(trim.points(), end)))
}

/// Whether the faces of the uses of `edge` are tangent at the edge's parameter `t`
/// (the face loop of the fork's `sm_IsZeroSpeedTangentEnd`): each face's normal at its
/// use's pcurve point there (taken from below, as the pin) parallel to the first one's
/// within [`PARALLEL_ANGLE_RAD`] (the pin's `SM_CONTINUITY_ANGLE`), and at least two such
/// faces. A use with no pcurve is passed over; a normal that cannot be read is `false`.
///
/// Where a NURBS face has no normal at the point (a singular corner, as a kinked concave
/// N x N fill's at `fa`/`fb`, row `PF2421`), its normal is its limit along the pcurve into the
/// edge ([`limit_normal`]); a face with none is `false`.
pub(crate) fn faces_tangent(edge: Edge<'_>, t: f64) -> bool {
    let mut first = None;
    let mut faces = 0usize;
    for other in edge.uses() {
        let UseGeom::Pcurve { curve, interval } = other.geom() else {
            continue;
        };
        let at = t.clamp(interval.min(), interval.max());
        let p = curve.point(at);
        let surface = other.face().surface();
        let Some(n) = surface
            .normal(p, [Approach::Below; 2])
            .or_else(|| limit_normal(surface, curve, *interval, at))
        else {
            return false;
        };
        match first {
            None => first = Some(n),
            Some(f) if !scx_num::tol::are_parallel(f.into(), n.into(), PARALLEL_ANGLE_RAD) => {
                return false;
            }
            Some(_) => {}
        }
        faces += 1;
    }
    faces >= 2
}

/// Whether `edge` bounds a planar outline (the pin's `EdgeEnds::bounds_plane`, solidcore after
/// tangency-labs/solidcraft#26442; `edge::bounds_plane` there): a face of its uses lies on a
/// plane, and the edge is not one that planes alone hold (two or more distinct planar faces
/// and nothing else meet along a line, where coincident control points are a
/// parametrisation's slip, not a letter's zero-speed end). Where it holds, a zero-speed end
/// at a vertex of the edge may stop the curve whatever the angle between the faces, on the
/// exact rule of [`scx_curve::EndSupport::BoundsPlane`].
pub(crate) fn bounds_plane(edge: Edge<'_>) -> bool {
    let mut planes: Vec<scx_brep::FaceId> = Vec::new();
    let mut other = false;
    for u in edge.uses() {
        let face = u.face();
        match face.surface() {
            Surface::Plane(_) => {
                if !planes.contains(&face.id()) {
                    planes.push(face.id());
                }
            }
            _ => other = true,
        }
    }
    !planes.is_empty() && (planes.len() == 1 || other)
}

/// The normal of the NURBS `surface` approached from `curve`'s point at `at` along the curve
/// into `interval` (one-sided: forward from its start, backward from its end, never an average
/// of sides): [`NurbsSurface::pole_normal`]'s first term of `S_u x S_v`'s expansion certified
/// not to vanish, searched no further than the patch's own degree. `None` off a NURBS surface,
/// where the curve has no direction there, or where no term within that order is certified
/// nonzero (no limit: the caller's check stays a finding).
fn limit_normal(
    surface: &Surface,
    curve: &Curve2,
    interval: Extent1d,
    at: f64,
) -> Option<scx_num::vector3d::UnitVec3> {
    let Surface::Nurbs(n) = surface else {
        return None;
    };
    let mid = 0.5 * (interval.min() + interval.max());
    let (side, sign) = if at <= mid {
        (Approach::Above, 1.0)
    } else {
        (Approach::Below, -1.0)
    };
    let d = curve.tangent_dir(at, side)?;
    let p = curve.point(at);
    let degree = n.degree(ParamAxis::U).max(n.degree(ParamAxis::V));
    let pole = n
        .pole_normal([p.x, p.y], [sign * d.x, sign * d.y], 0.0)
        .ok()
        .filter(|pole| pole.order <= degree)?;
    let [x, y, z] = pole.normal;
    scx_num::vector3d::Vec3::new(x, y, z).normalized()
}

/// Tests 11 and 13 on the UV trim `trim` on `surface`; `tangent(end)` says whether its end
/// `end` may have a zero-speed stretch ([`tangent_end`]), asked only of an end that has one;
/// `knee(t, side)` says whether a radius reading below the tolerance at `t` is the definition's
/// own knee ([`crate::knee`], PF2147), asked only of such a reading, which it then passes over.
fn faults(
    scale: &NurbsCurve<2>,
    trim: &NurbsCurve<2>,
    surface: &Surface,
    mut tangent: impl FnMut(usize) -> bool,
    mut knee: impl FnMut(f64, Approach) -> bool,
    budget: &mut Budget,
) -> Result<Vec<Fault>, CheckError> {
    let (lo, hi) = (trim.domain().min(), trim.domain().max());
    // The tolerances and the metric are the recorded trim's, `scale` (module docs, whole
    // spans): the piece only says where to read.
    let dom = scale.domain();
    let len = dom.max() - dom.min();
    // An unsized trim (the pin fails test 11) is a degenerate edge's concern.
    let Some(size) = box_diagonal(scale.points().iter().copied()).filter(|&d| d > 0.0) else {
        return Ok(Vec::new());
    };
    if !(len > 0.0 && len.is_finite()) {
        return Ok(Vec::new());
    }
    let tol = scale_tol(size, len);
    let l = metric(scale, surface, 0.5 * (dom.min() + dom.max()));
    // The mapped box's diagonal; `None` for a mapped trim that cannot be sized.
    let mapped_size = l
        .and_then(|l| box_diagonal(scale.points().iter().map(|&p| map(l, p))))
        .filter(|&d| d > 0.0);
    let mapped_tol = mapped_size.map(|d| scale_tol(d, len));
    // Row PF4510: a radius is a length, so test 14's tolerance is the box over at most one
    // parameter unit (the pin's `bounded_radius_tol`; on the surface, the mapped box's), not
    // the speed's box over the parameter length.
    let radius_tol = match l {
        Some(_) => mapped_size.map(|d| bounded_radius_tol(d, len)),
        None => Some(bounded_radius_tol(size, len)),
    };
    let ts = readings(trim);
    budget
        .charge(ts.len() as u64)
        .map_err(|e| CheckError::Exhausted { limit: e.limit })?;
    let at_end = EFF_ZERO * (1.0 + len);
    let mut slow = Vec::new();
    let mut sharp = Vec::new();
    for (t, side) in ts {
        let Ok([_, d1, d2]) = trim.derivs::<3>(t, side) else {
            continue;
        };
        let speed = hypot(d1[0], d1[1]);
        if speed < tol && t - lo > at_end && hi - t > at_end {
            slow.push((t, speed));
        }
        if let Some(rt) = radius_tol {
            let r = l.map_or_else(|| radius_of(d1, d2), |l| radius_of(map(l, d1), map(l, d2)));
            if r < rt && !knee(t, side) {
                sharp.push((t, r));
            }
        }
    }
    let mut out = Vec::new();
    let finding = |kind, (at, value), tol| Fault {
        kind,
        at,
        value,
        tol,
    };
    if let Some(worst) = least(slow.into_iter()) {
        let clears = mapped_tol
            .is_some_and(|st| certify_image(trim, surface, lo, hi, ImageBound::Speed(st)).is_ok());
        if !clears {
            out.push(finding(TrimFault::Slow, worst, tol));
        }
    }
    if let Some(rt) = radius_tol.filter(|_| !sharp.is_empty()) {
        let s = [0, 1].map(|end| {
            let s = stretch(trim, l, end, rt);
            if s > 0.0 && tangent(end) { s } else { 0.0 }
        });
        let others = sharp
            .into_iter()
            .filter(|&(t, _)| t - lo > s[0] && hi - t > s[1]);
        if let Some(worst) = least(others) {
            // The stretches: on the surface, at least half the growth line they stand for.
            let clears = l.is_some()
                && certify_image(trim, surface, lo + s[0], hi - s[1], ImageBound::Radius(rt))
                    .is_ok()
                && s.iter().enumerate().all(|(end, &len)| {
                    len <= 0.0 || certify_stretch(trim, surface, end, len, rt).is_ok()
                });
            if !clears {
                out.push(finding(TrimFault::Sharp, worst, rt));
            }
        }
    }
    Ok(out)
}

/// The trim faults of the body's NURBS UV trims, by face and use order, each use's reading
/// taken from `scratch` where it was read before (module docs, the memo), else read and kept.
/// Each radius reading passed over as a true knee is pushed to `knees` ([`crate::knee`]).
pub(crate) fn run(
    body: &Brep,
    scratch: &mut Scratch,
    knees: &mut Vec<Knee>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Finding>, CheckError> {
    run_on(body, scratch, None, knees, budget, stop)
}

/// [`run`] on the uses of the edges `only` (all where `None`).
pub(crate) fn run_on(
    body: &Brep,
    scratch: &mut Scratch,
    only: Option<&[EdgeId]>,
    knees: &mut Vec<Knee>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Finding>, CheckError> {
    let mut out = Vec::new();
    for face in body.faces() {
        // the surface's bits, written once a face, at its first NURBS trim
        // the surface's bits and their key word, written once a face, at its first NURBS trim
        let mut surface: Option<Option<(Arc<[u8]>, u64)>> = None;
        for lp in face.loops() {
            for u in lp.uses() {
                let UseGeom::Pcurve {
                    curve: Curve2::Nurbs(trim),
                    interval,
                } = u.geom()
                else {
                    continue;
                };
                if only.is_some_and(|o| !o.contains(&u.edge().id())) {
                    continue;
                }
                stop.check().map_err(|_| CheckError::Cancelled)?;
                let surface = surface.get_or_insert_with(|| {
                    crate::health::bits(face.surface()).map(|b| {
                        let word = bits_key(&b);
                        (Arc::from(b), word)
                    })
                });
                let scale = trim;
                let trim = &*piece(scale, *interval);
                let key = surface
                    .as_ref()
                    .and_then(|(bits, word)| kept_key(bits, *word, scale, trim.domain()));
                let read = match key {
                    Some((word, key)) => {
                        kept_read(u, scale, trim, *interval, word, key, scratch, budget)?
                    }
                    None => read(u, scale, trim, *interval, budget)?,
                };
                out.extend(found(u, read, knees));
            }
        }
    }
    Ok(out)
}

/// Tests 11 and 13 on `trim` read as the pcurve of the use `u` over the edge's `interval`
/// (`trim` may be `u`'s own pcurve or one offered in its place): the zero-speed ends' edge
/// condition ([`tangent_end`]) and the true knees ([`crate::knee`]) are read from `u`'s edge
/// and faces as they stand. The least true knee passed over is pushed to `knees` where the
/// trim has no [`TrimFault::Sharp`].
pub(crate) fn on_use(
    u: Use<'_>,
    trim: &NurbsCurve<2>,
    interval: Extent1d,
    knees: &mut Vec<Knee>,
    budget: &mut Budget,
) -> Result<Vec<Finding>, CheckError> {
    let read = read(u, trim, &piece(trim, interval), interval, budget)?;
    Ok(found(u, read, knees))
}

/// The part of `trim` read for a use over `interval` (module docs, whole spans): the smallest
/// run of its own spans holding the interval ([`crate::curves::spans_over`]), `trim` itself
/// where that is all of it. A trim whose domain does not hold the interval (the gaps report it)
/// is read whole.
fn piece(trim: &NurbsCurve<2>, interval: Extent1d) -> Cow<'_, NurbsCurve<2>> {
    let (lo, hi) = spans_over(trim, interval);
    match Extent1d::new(lo, hi) {
        Some(over) if over != trim.domain() => {
            trim.trimmed(over).map_or(Cow::Borrowed(trim), Cow::Owned)
        }
        _ => Cow::Borrowed(trim),
    }
}

/// One use's reading (module docs, the memo): the faults, the least true knee passed over
/// (its parameter, reading and radius), and each question asked of the use with its answer.
#[derive(Clone)]
struct Read {
    faults: Vec<Fault>,
    least_knee: Option<[f64; 3]>,
    /// [`tangent_end`] asked of an end.
    tangent: Vec<(usize, bool)>,
    /// [`knee::true_knee`] asked at a parameter with a reading.
    knees: Vec<(f64, f64, Option<f64>)>,
}

impl Weigh for Read {
    fn heap_bytes(&self) -> usize {
        self.faults.capacity() * size_of::<Fault>()
            + self.tangent.capacity() * size_of::<(usize, bool)>()
            + self.knees.capacity() * size_of::<(f64, f64, Option<f64>)>()
    }
}

impl Read {
    /// Whether each question, asked again of `u` reading `trim` over `interval`, answers as
    /// it did.
    fn holds(&self, u: Use<'_>, trim: &NurbsCurve<2>, interval: Extent1d) -> bool {
        self.tangent
            .iter()
            .all(|&(end, was)| tangent_end(u, trim, interval, end) == was)
            && self
                .knees
                .iter()
                .all(|&(t, r, was)| knee::true_knee(u.edge(), t, r) == was)
    }
}

/// `trim`'s reading as the pcurve of `u` over `interval`, asking `u` its questions: `trim` is
/// the [`piece`] of the recorded trim `scale` read for the use.
fn read(
    u: Use<'_>,
    scale: &NurbsCurve<2>,
    trim: &NurbsCurve<2>,
    interval: Extent1d,
    budget: &mut Budget,
) -> Result<Read, CheckError> {
    let surface = u.face().surface();
    let mut tangent = Vec::new();
    let mut knees = Vec::new();
    // the least true knee passed over on this trim (PF2147)
    let mut least_knee: Option<[f64; 3]> = None;
    let tangent_asked = |end| {
        let was = tangent_end(u, trim, interval, end);
        tangent.push((end, was));
        was
    };
    let knee = |t: f64, side: Approach| {
        let Ok([[pu, pv], d1, d2]) = trim.derivs::<3>(t, side) else {
            return false;
        };
        let Some(r) = knee::image_radius(surface, [pu, pv], d1, d2) else {
            return false;
        };
        let radius = knee::true_knee(u.edge(), t, r);
        knees.push((t, r, radius));
        let Some(radius) = radius else {
            return false;
        };
        if least_knee.is_none_or(|[_, k, _]| r < k) {
            least_knee = Some([t, r, radius]);
        }
        true
    };
    let faults = faults(scale, trim, surface, tangent_asked, knee, budget)?;
    Ok(Read {
        faults,
        least_knee,
        tangent,
        knees,
    })
}

/// [`read`] through `scratch` under `key`, found by its word (module docs, the memo).
fn kept_read(
    u: Use<'_>,
    scale: &NurbsCurve<2>,
    trim: &NurbsCurve<2>,
    interval: Extent1d,
    word: u64,
    key: Key,
    scratch: &mut Scratch,
    budget: &mut Budget,
) -> Result<Read, CheckError> {
    match scratch.memo::<Key, Read>(word, key) {
        Memo::Hit(hit) => {
            let work = hit.work();
            let Ok(kept) = hit.charge(|_| Ok::<(), Infallible>(()));
            if !kept.holds(u, trim, interval) {
                return read(u, scale, trim, interval, budget);
            }
            // the readings' one charge, as the recompute makes it
            budget
                .charge(work)
                .map_err(|e| CheckError::Exhausted { limit: e.limit })?;
            Ok(kept)
        }
        Memo::Miss(miss) => {
            let before = budget.used();
            let read = read(u, scale, trim, interval, budget)?;
            let work = budget.used() - before;
            miss.keep(scratch, read.clone(), work);
            Ok(read)
        }
    }
}

/// The key of a use's reading: its face's surface's bits ([`crate::health`]'s, shared by the
/// face's uses), then the recorded trim's record and the ends of the piece read, compared in
/// full.
#[derive(PartialEq)]
struct Key {
    surface: Arc<[u8]>,
    trim: Vec<u8>,
}

impl Weigh for Key {
    fn heap_bytes(&self) -> usize {
        self.surface.len() + self.trim.capacity()
    }
}

/// The key word and the key of a use's reading on a surface with bits `surface` and key word
/// `word`, reading the piece over `read` of the recorded trim `scale`; `None` where the trim
/// has no record.
fn kept_key(
    surface: &Arc<[u8]>,
    word: u64,
    scale: &NurbsCurve<2>,
    read: Extent1d,
) -> Option<(u64, Key)> {
    let mut w = Writer::new();
    scale.put(&mut w).ok()?;
    let mut trim = w.finish();
    trim.extend(read.min().to_bits().to_le_bytes());
    trim.extend(read.max().to_bits().to_le_bytes());
    let mut words = word.to_le_bytes().to_vec();
    words.extend(bits_key(&trim).to_le_bytes());
    let key = Key {
        surface: Arc::clone(surface),
        trim,
    };
    Some((bits_key(&words), key))
}

/// The findings of `read` on the use `u`; its least true knee goes to `knees` where it has no
/// [`TrimFault::Sharp`].
fn found(u: Use<'_>, read: Read, knees: &mut Vec<Knee>) -> Vec<Finding> {
    let face = u.face().id();
    let edge = u.edge().id();
    if !read.faults.iter().any(|f| f.kind == TrimFault::Sharp) {
        knees.extend(read.least_knee.map(|[at, reading, radius]| Knee {
            edge,
            face: Some(face),
            at,
            reading,
            radius,
        }));
    }
    read.faults
        .into_iter()
        .map(|f| Finding::TrimShape {
            face,
            edge,
            fault: f.kind,
            at: f.at,
            value: f.value,
            tol: f.tol,
            basis: Basis::Sampled {
                owed: Owed::TrimShape,
            },
        })
        .collect()
}

#[cfg(test)]
mod tests;
