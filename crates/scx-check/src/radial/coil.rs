// Written for solidcorex. Apache-2.0.
//! A tie between a screw wall and a cylinder on the screw's axis, along the helix the wall's
//! profile touches the cylinder at (row PF7888, not the pin's: the pin reads every edge's order
//! at one point).
//!
//! **Why.** A coil that touches a rod meets it along a helix where both walls are tangent, so
//! their leaving directions tell no order, and neither wall's section square to the helix is one
//! [`super::sections`] or [`super::sides`] reads. The distance from the axis tells it: the
//! cylinder stands at its radius `R` everywhere, and the screw carries the wall onto itself, so
//! the wall stands as far from the axis as its profile does, all along the edge.
//!
//! **The certificate.** The edge runs along a row of the wall, at one profile parameter `v0`. On
//! the side of it the wall leaves by, `f = w^2 (d^2 - R^2)`, `d` the profile's distance from the
//! axis and `w` its weight, is held in Bernstein form in intervals
//! ([`NurbsCurve::radial_gap`](scx_nurbs::NurbsCurve::radial_gap)) over a stretch from `v0`. The wall
//! is on one side of the cylinder, `sigma`, where over the stretch
//! - `f`'s second differences all have the sign `sigma` (it bends to that side all the way),
//! - `sigma f` stands under zero by no more than the band allows, and
//! - at its far end it is past the band,
//!
//! the band being the contact tolerance less how far the two axes, the wall's own surface and the
//! uses stand from what is read. The faces then meet only within the contact tolerance beside
//! the edge, and part to `sigma` past it, as [`super::sides`] asks of a plane's two sides. The
//! stretch is the longest of `v0`'s knot span, halved toward `v0`, that shows it. Closed form,
//! nothing sampled.

use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::{Cylinder, Definition, Motion, Procedural, Surface};

use super::{Edgewise, Leg};

/// The most halvings of the stretch.
const HALVINGS: usize = 40;

/// How far, relative to its size, the row's profile parameter may move along the edge: the
/// rounding of the enclosure of a row's pcurve.
const ROW: f64 = 1e-12;

/// The angles of `w`'s pairs round the edge, each tied pair a screw wall and a cylinder on its
/// axis (module doc), the others' at the middle: `None` keeps the tie undecided. `contact` is
/// the body's contact tolerance.
pub(super) fn tie_angles(w: &Edgewise<'_>, contact: Length) -> Option<Vec<f64>> {
    let count = w.pairs.len();
    // A tie among three or more fins in one direction: two sides cannot order it.
    let tied = |k: usize| w.pairs.get(k).is_some_and(|q| q.tied());
    if (0..count).any(|k| tied(k) && tied((k + 1) % count)) {
        return None;
    }
    let s = 0.5 * (w.lo + w.hi);
    let p = w.curve.point(s);
    let tan = w.curve.tangent_dir(s, Approach::Above)?.as_vec();
    w.pairs
        .iter()
        .map(|q| {
            if !q.tied() {
                return Some(w.untied_theta(q));
            }
            let (la, lb) = (w.legs.get(q.a)?, w.legs.get(q.b)?);
            // `apart`: which of the two stands farther out, `a` where positive.
            let (wall, screw, rod, apart) = match (la.surface, lb.surface) {
                (Surface::Procedural(m), Surface::Cylinder(c)) => (la, m, c, 1.0),
                (Surface::Cylinder(c), Surface::Procedural(m)) => (lb, m, c, -1.0),
                _ => return None,
            };
            let side = side(w, wall, screw, rod, tan, contact.mm())?;
            let z = rod.frame().z().as_vec();
            let r = p - rod.frame().origin();
            let r = r - z * r.dot(z);
            let out = (r - tan * r.dot(tan)).normalized()?.as_vec();
            let d = leaving(la, s, tan)?;
            // `a` leaves at `d + e out` where it stands farther out, `b` at `d - e out`: the angle
            // from `a` to `b` about the edge has the sign of `-(d x out) . t`.
            let turn = -(d.cross(out).dot(tan)).signum() * side * apart;
            Some(turn * q.spread)
        })
        .collect()
}

/// The unit way the face of `leg` leaves the edge at `s`, whose tangent is `tan`.
fn leaving(leg: &Leg<'_>, s: f64, tan: Vec3) -> Option<Vec3> {
    let n = leg.surface.normal(leg.pc.point(s), [Approach::Above; 2])?;
    Some(
        (n.as_vec().cross(tan) * leg.sense.lo)
            .normalized()?
            .as_vec(),
    )
}

/// The side of the cylinder `rod` the wall `screw` of the fin `leg` stands on beside the edge,
/// `1` outside and `-1` inside (module doc).
fn side(
    w: &Edgewise<'_>,
    leg: &Leg<'_>,
    screw: &Procedural,
    rod: &Cylinder,
    tan: Vec3,
    contact: f64,
) -> Option<f64> {
    let Definition::Sweep(sweep) = screw.definition() else {
        return None;
    };
    let Motion::Screw(m) = sweep.motion() else {
        return None;
    };
    if m.law().is_some() || leg.stalled {
        return None;
    }
    let profile = sweep.generator_nurbs()?;
    // The row the edge runs along.
    let over = leg.pc.enclose_over(w.lo, w.hi);
    let v0 = over.y.mid();
    if !(over.y.hi - over.y.lo <= ROW * (1.0 + v0.abs())) {
        return None;
    }
    // Which way along the profile the wall leaves.
    let s = 0.5 * (w.lo + w.hi);
    let uv = leg.pc.point(s);
    let along = screw_rate(leg.surface, uv)?.dot(leaving(leg, s, tan)?);
    let range = sweep.range();
    let v0 = v0.clamp(range.min(), range.max());
    let knots = || profile.knot_vector().breakpoints().map(|(k, _)| k);
    let end = if along > 0.0 {
        knots().find(|&k| k > v0 + ROW * (1.0 + v0.abs()))?
    } else if along < 0.0 {
        knots()
            .filter(|&k| k < v0 - ROW * (1.0 + v0.abs()))
            .last()?
    } else {
        return None;
    };
    let (o, k) = (m.origin(), m.axis().as_vec());
    let radius = rod.radius().mm().abs();
    // How far off the axis `rod` turns about stands over the edge, and the surfaces from what
    // is read here.
    let z = rod.frame().z().as_vec();
    let rel = o - rod.frame().origin();
    let reach = [w.lo, s, w.hi]
        .map(|t| w.curve.point(t).distance(o))
        .into_iter()
        .fold(0.0, f64::max)
        + w.curve.point(w.lo).distance(w.curve.point(w.hi));
    let off = (rel - z * rel.dot(z)).length() + z.cross(k).length() * reach;
    let lift = w.legs.iter().map(|l| l.lift).fold(0.0, f64::max);
    let band = contact - off - screw.bound() - 2.0 * lift;
    if !(band > 0.0 && band < radius) {
        return None;
    }
    let x = k.normalized()?.any_perp().as_vec();
    let y = k.cross(x);
    let mut far = end;
    for _ in 0..=HALVINGS {
        let (a, b) = (v0.min(far), v0.max(far));
        if !(a < b) {
            return None;
        }
        // A `v0` a rounding past a knot has no span of its own: its stretch starts at the knot.
        let a = knots()
            .filter(|&k| k > a && k - a <= ROW * (1.0 + k.abs()))
            .last()
            .unwrap_or(a);
        let b = knots()
            .find(|&k| k < b && b - k <= ROW * (1.0 + k.abs()))
            .unwrap_or(b);
        let (gap, weight) = profile.radial_gap(a, b, o, x, y, radius)?;
        if let Some(side) = parts(&gap, &weight, along > 0.0, (radius, band)) {
            return Some(side);
        }
        far = 0.5 * (v0 + far);
    }
    None
}

/// The wall's rate along its profile at `uv`.
fn screw_rate(surface: &Surface, uv: Point2) -> Option<Vec3> {
    surface.jet::<1>(uv, [Approach::Above; 2]).get(0, 1)
}

/// The sign `f` parts to over a stretch, from its Bernstein coefficients `gap` and the weight's,
/// the edge at the first where `forward` (module doc); `None` where the stretch does not show it.
fn parts(gap: &[Ivl], weight: &[Ivl], forward: bool, (radius, band): (f64, f64)) -> Option<f64> {
    let bends = gap.windows(3).map(|c| match c {
        &[a, b, c] => (c - b) - (b - a),
        _ => Ivl::whole(),
    });
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for x in bends {
        (lo, hi) = (lo.min(x.lo), hi.max(x.hi));
    }
    let side = if lo > 0.0 && lo <= hi {
        1.0
    } else if hi < 0.0 && lo <= hi {
        -1.0
    } else {
        return None;
    };
    // `d` is within `band` of the radius where `|f| <= (2 R band - band^2) w^2`, and past it
    // where `|f| > (2 R band + band^2) w^2`.
    let (r, c) = (Ivl::from(radius), Ivl::from(band));
    let least = weight.iter().map(|w| w.lo).fold(f64::INFINITY, f64::min);
    let within = ((Ivl::from(2.0) * r * c - c * c) * Ivl::from(least).square()).lo;
    let toward = |x: &Ivl| if side > 0.0 { x.lo } else { -x.hi };
    let (end, w_end) = if forward {
        (gap.last()?, weight.last()?)
    } else {
        (gap.first()?, weight.first()?)
    };
    let past = ((Ivl::from(2.0) * r * c + c * c) * w_end.square()).hi;
    (gap.iter().map(toward).all(|x| x >= -within) && toward(end) > past).then_some(side)
}
