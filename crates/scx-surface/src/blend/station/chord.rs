// Written for solidcorex. Apache-2.0.
//! Whether the chord of a chamfer held from the edge stays inside its faces' sections (row
//! `PF6641`).

use scx_algo::bernstein::{Bounded, Bounded3};
use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs_surface::{Boundary, NurbsSurface};

use super::{ABOVE, GAUSS8, heading, seam_point, walk_section};
use crate::blend::{Blend, ChordCrossing, ChordError, Size, StationError};
use crate::{Surface, SurfaceError};

/// How often a cubic is halved to settle its sign: past 2^-20 of a node's interval it touches
/// zero.
const HALVED: usize = 20;

/// A piece of a support's section: along `surface` from `from` to its point at `uv`; `off` on the
/// face the foot rolled off.
#[derive(Clone, Copy)]
struct Leg<'a> {
    off: bool,
    surface: &'a Surface,
    from: Vec3,
    uv: Point2,
}

/// A section from the spine's point to its foot: one leg, or two across the seam a foot rolled
/// over.
struct Path<'a> {
    first: Leg<'a>,
    then: Option<Leg<'a>>,
    foot: Vec3,
}

impl Blend {
    /// The first section the chord is not clear of short of its foot, of the station at `t` with
    /// its feet at `uv`, by its support and which side of the seam it is on; `None` where the
    /// chord stays inside both, and for every size but [`Size::Chords`]. `tol` is how far apart
    /// two points are one. A section that only touches the chord, that runs along it at the foot,
    /// or that comes too near it to be told apart by halving is not clear of it either.
    ///
    /// Such a chamfer holds each foot its distance along its face's section from the spine's
    /// point `c`, however the face bends on the way. What it cuts off is the region between the
    /// two sections and the chord, so both sections run on `c`'s side of the chord from `c` to
    /// their feet. Where a face falls away and rises again, a foot past the valley sees the
    /// other one only through the face: the chord leaves the body and comes back, and no chamfer
    /// of that size is there.
    ///
    /// Read in the station's plane by the signed distance from the chord's line, at the points
    /// and slopes of the section at its ends and at the nodes its length is read at, by the cubic
    /// between each two: sampled, as the length is (`Owed::ChamferAlong`). At the foot the
    /// distance is zero and its slope decides. At a leg's start the slope is that of the plane's
    /// trace on the surface's tangent plane, by its normal there: a pole of a net, where the edge
    /// may run, has a normal and no partials to walk by (row `PF6850`). A
    /// plane's section is a straight line from `c`, which meets the chord at the foot alone.
    ///
    /// # Errors
    ///
    /// [`StationError::NoSection`] where a section does not read; [`ChordError::Exhausted`] and
    /// [`ChordError::Stopped`] where `budget` runs out or `stop` is set, here or in the inversion
    /// of a seam's point.
    pub fn chord_crosses(
        &self,
        t: f64,
        uv: [Point2; 2],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<ChordCrossing>, ChordError> {
        if !matches!(self.size(), Size::Chords(_)) {
            return Ok(None);
        }
        budget.charge(1)?;
        stop.check()?;
        let (c, d) = heading(self, t);
        let unread = |support| StationError::NoSection { t, support };
        let [uv0, uv1] = uv;
        let p0 = self
            .path(0, t, (c, d), uv0, tol, budget, stop)?
            .ok_or_else(|| unread(0))?;
        let p1 = self
            .path(1, t, (c, d), uv1, tol, budget, stop)?
            .ok_or_else(|| unread(1))?;
        // the chord's normal in the plane, toward the spine's point
        let across = d.cross(p1.foot - p0.foot);
        let from = (c - p0.foot).dot(across);
        let across = if from < 0.0 { -across } else { across };
        for (support, path) in [p0, p1].iter().enumerate() {
            for (leg, ends) in path.legs() {
                if !leg
                    .stays((c, d), across, path.foot, ends, tol, budget, stop)?
                    .ok_or_else(|| unread(support))?
                {
                    return Ok(Some(ChordCrossing {
                        support,
                        rolled_off: leg.off,
                    }));
                }
            }
        }
        Ok(None)
    }

    /// The section of support `k` to its foot at `uv`; `None` where it does not read.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's, from the inversion of the seam's point.
    #[allow(clippy::too_many_arguments)]
    fn path(
        &self,
        k: usize,
        t: f64,
        (c, d): (Vec3, Vec3),
        uv: Point2,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Path<'_>>, ChordError> {
        let Some(support) = self.supports().get(k) else {
            return Ok(None);
        };
        let surface = support.surface();
        let Some(foot) = surface.jet::<0>(uv, ABOVE).get(0, 0) else {
            return Ok(None);
        };
        let own = |from| Leg {
            off: false,
            surface,
            from,
            uv,
        };
        let whole = |from| Path {
            first: own(from),
            then: None,
            foot,
        };
        let Some(lead) = support.lead_at(t) else {
            return Ok(Some(whole(c)));
        };
        let Some(seam) = seam_point(lead, c, d, foot) else {
            // as the length: at a joint the section is the support's own
            return Ok(lead.past.is_some().then(|| whole(c)));
        };
        let x = seam - Point3::ORIGIN;
        if (x - c).length() <= tol {
            return Ok(Some(whole(x)));
        }
        let at_seam = match lead.surface.point_near(seam, lead.seed, budget, stop) {
            Ok(Some(at)) => at,
            Err(SurfaceError::Exhausted(e)) => return Err(e.into()),
            Err(SurfaceError::Stopped) => return Err(ChordError::Stopped),
            Ok(None) | Err(_) => return Ok(None),
        };
        let first = Leg {
            off: true,
            surface: &lead.surface,
            from: c,
            uv: at_seam,
        };
        // a foot on the seam, or short of it by the faces' tolerance, ends the first leg
        if (foot - x).length() <= tol || (foot - x).dot(x - c) < 0.0 {
            return Ok(Some(Path {
                first,
                then: None,
                foot: x,
            }));
        }
        Ok(Some(Path {
            first,
            then: Some(own(x)),
            foot,
        }))
    }
}

impl<'a> Path<'a> {
    /// Its legs from the spine's point on, each with whether it ends at the foot.
    fn legs(&self) -> impl Iterator<Item = (Leg<'a>, bool)> {
        [(self.first, self.then.is_none())]
            .into_iter()
            .chain(self.then.map(|leg| (leg, true)))
    }
}

impl Leg<'_> {
    /// Whether the leg stays on the side `across` points to of the line through `on` square to
    /// `across`; `ends` where the leg ends at `on`, `tol` how far apart two points are one. `None`
    /// where it does not read.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's, from [`Self::leaving`].
    #[allow(clippy::too_many_arguments)]
    fn stays(
        &self,
        (c, d): (Vec3, Vec3),
        across: Vec3,
        on: Vec3,
        ends: bool,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<bool>, ChordError> {
        let side = |p: Vec3| (p - on).dot(across);
        let Some(end) = self.surface.jet::<0>(self.uv, ABOVE).get(0, 0) else {
            return Ok(None);
        };
        if matches!(self.surface, Surface::Plane(_)) {
            return Ok(Some(side(self.from) > 0.0 && (ends || side(end) > 0.0)));
        }
        let inner = || GAUSS8.iter().rev().map(|&(node, _)| node);
        // the distance and its rate by `tau`, from the foot back
        let mut read = Vec::with_capacity(GAUSS8.len() + 2);
        let nodes = core::iter::once(1.0).chain(inner());
        let last = walk_section(self.surface, (c, d), self.from, self.uv, nodes, |p, v| {
            read.push((side(p), v.dot(across)));
        });
        let Some(last) = last else {
            return Ok(None);
        };
        let Some(leaving) = self.leaving(d, end - self.from, last, tol, budget, stop)? else {
            return Ok(None);
        };
        read.push((side(self.from), leaving.dot(across)));
        Ok(clear(&read, ends))
    }

    /// `dP/dtau` at the start of the section the plane square to `d` cuts, `tau` along `e` as
    /// [`walk_section`] has it: along `n x d`, `n` the surface's normal at the start. Read from the
    /// normal and not from the walk's own system because the normal is there at every start:
    /// where the partials vanish it is their limit ([`NurbsSurface::pole_normal`] at a pole,
    /// [`Surface::stalled_normal`] at a side the surface stands still across), and beside a pole
    /// the parameters turn too fast for the walk's step to follow. `last` is the parameters of the
    /// point nearest the start the walk read; the start's own are the foot found from there, at most
    /// `tol` from it. `None` where there is none, no normal, a pole of higher order or one
    /// with more than one tangent plane ([`one_plane`]: which of its normals the section leaves by is
    /// not read), or the section starts square to `e`.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's, from the inversion of the start and from [`one_plane`].
    fn leaving(
        &self,
        d: Vec3,
        e: Vec3,
        last: Point2,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec3>, ChordError> {
        let normal = if let Some((net, side, at, into)) = self.pole(last, tol) {
            let pole = net.pole_normal(at.to_array(), into, 0.0);
            // a pole of higher order leaves by no field of first partials
            let Some(normal) = pole.ok().filter(|n| n.order == 1) else {
                return Ok(None);
            };
            let normal = Vec3::from_array(normal.normal);
            // the start then moves the section by at most `tol` over its run to the first node
            let [(first, _), ..] = GAUSS8;
            let lean = tol / (first * e.length());
            one_plane(net, side, normal, (d, e), lean, budget, stop)?.then_some(normal)
        } else {
            let start = Point3::ORIGIN + self.from;
            let at = match self.surface.point_near(start, last, budget, stop) {
                Ok(Some(at)) => at,
                Err(SurfaceError::Exhausted(e)) => return Err(e.into()),
                Err(SurfaceError::Stopped) => return Err(ChordError::Stopped),
                Ok(None) | Err(_) => return Ok(None),
            };
            let normal = self.surface.normal(at, ABOVE);
            let normal = normal.or_else(|| self.surface.stalled_normal(at));
            normal.map(UnitVec3::as_vec).filter(|_| {
                let miss = self.surface.jet::<0>(at, ABOVE).get(0, 0);
                miss.is_some_and(|p| (p - self.from).length() <= tol)
            })
        };
        Ok(normal.and_then(|n| {
            let t = n.cross(d);
            let v = t * (e.dot(e) / e.dot(t));
            (v.x.is_finite() && v.y.is_finite() && v.z.is_finite()).then_some(v)
        }))
    }

    /// The pole the leg starts at: its net and side, the pole's parameters and the direction into the
    /// net there. A side of the net that is one point, the leg's start to `tol`, at the parameter along
    /// it of `last`. `None` where the leg starts at none.
    #[allow(clippy::type_complexity)]
    fn pole(
        &self,
        last: Point2,
        tol: f64,
    ) -> Option<(&NurbsSurface<3>, Boundary, Point2, [f64; 2])> {
        let Surface::Nurbs(net) = self.surface else {
            return None;
        };
        let (lo, hi) = (net.domain().min(), net.domain().max());
        let last = net.domain().clamp_point(last);
        Boundary::ALL.into_iter().find_map(|side| {
            if !self.surface.collapsed_side(side) {
                return None;
            }
            let (at, into) = match side {
                Boundary::UMin => (Point2::new(lo.x, last.y), [1.0, 0.0]),
                Boundary::UMax => (Point2::new(hi.x, last.y), [-1.0, 0.0]),
                Boundary::VMin => (Point2::new(last.x, lo.y), [0.0, 1.0]),
                Boundary::VMax => (Point2::new(last.x, hi.y), [0.0, -1.0]),
            };
            let point = self.surface.jet::<0>(at, ABOVE).get(0, 0)?;
            ((point - self.from).length() <= tol).then_some((&**net, side, at, into))
        })
    }
}

/// Whether every iso-line leaves the pole side `side` of `net` in one plane as the section square
/// to `d` sees it: whichever of the pole's normals it leaves by, its slope is the one the normal `n`
/// gives, to `lean`. `e` is the way the section runs.
///
/// In the plane square to `d`, by `e` and `f = d x e`, a normal `N` gives the slope
/// `-(N . e) / (N . f)`. It is within `lean` of `n`'s where two forms linear in `N` have one sign, and
/// their sum, the divisor times `2 lean`, keeps `N . f` and `N` off zero. [`NurbsSurface::pole_normals`]
/// are polynomials, so both are proved for every iso-line of the side, their rounding counted. A
/// control point alone tells nothing of it: beside the pole it may stand on it, or lean far while
/// the net is long the other way. A side that is one point to rounding alone has no such normals and
/// is not read.
///
/// # Errors
///
/// The budget's and the stop's: each span is charged by the size of the net it is cut from, each
/// halving one unit.
fn one_plane(
    net: &NurbsSurface<3>,
    side: Boundary,
    n: Vec3,
    (d, e): (Vec3, Vec3),
    lean: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, ChordError> {
    let Ok(mut normals) = net.pole_normals(side) else {
        return Ok(false);
    };
    let f = d.cross(e);
    let e = e - d * e.dot(d);
    let slope = -n.dot(e) / n.dot(f);
    let bounds = [e + f * (slope + lean), -(e + f * (slope - lean))];
    let along = |normal: &Bounded3, a: Vec3| {
        let sum = normal.x.scale(a.x).plus_scaled(&normal.y, a.y).ok()?;
        sum.plus_scaled(&normal.z, a.z).ok()
    };
    let work = 1 + net.points().points().len() as u64 / 16;
    // the side's normals may all point the other way: one sign, the first value's
    let mut sign = None;
    loop {
        budget.charge(work)?;
        stop.check()?;
        let normal = match normals.next() {
            Some(Ok(normal)) => normal,
            Some(Err(_)) => return Ok(false),
            None => return Ok(sign.is_some()),
        };
        for a in bounds {
            let Some(form) = along(&normal, a) else {
                return Ok(false);
            };
            let sign = *sign.get_or_insert_with(|| {
                let first = form.f.coefficients().first();
                first.map_or(1.0, |&c| 1.0_f64.copysign(c))
            });
            if !above_zero(&form.scale(sign), HALVED, budget, stop)? {
                return Ok(false);
            }
        }
    }
}

/// Whether the polynomial `form` is above zero over its whole range, its rounding counted, by its
/// coefficients and `halved` halvings at most.
///
/// # Errors
///
/// The budget's and the stop's, by the halving.
fn above_zero(
    form: &Bounded,
    halved: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, ChordError> {
    if !form.is_finite() {
        return Ok(false);
    }
    if form.f.min_coefficient() > form.err {
        return Ok(true);
    }
    // the end coefficients are values
    let c = form.f.coefficients();
    let ends = [c.first(), c.last()];
    if halved == 0 || ends.iter().any(|v| v.is_none_or(|&v| v <= form.err)) {
        return Ok(false);
    }
    budget.charge(1)?;
    stop.check()?;
    for half in &form.halves_u() {
        if !above_zero(half, halved - 1, budget, stop)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether a section stays clear of the chord's line by `read`, its distance from the line and
/// that by `tau` at 1, at [`GAUSS8`]'s nodes and at 0; `ends` where it ends on the line. `None`
/// where a value is not finite.
fn clear(read: &[(f64, f64)], ends: bool) -> Option<bool> {
    let nodes = GAUSS8.iter().rev().map(|&(node, _)| node);
    let taus = core::iter::once(1.0).chain(nodes).chain([0.0]);
    let taus: Vec<f64> = taus.collect();
    // from the foot back: each cubic from the point nearer the start
    for (k, (tau, at)) in taus.windows(2).zip(read.windows(2)).enumerate() {
        let (&[far, near], &[(q1, v1), (q0, v0)]) = (tau, at) else {
            return None;
        };
        let third = (far - near) / 3.0;
        let foot = ends && k == 0;
        let q1 = if foot { 0.0 } else { q1 };
        let cubic = [q0, q0 + v0 * third, q1 - v1 * third, q1];
        if !cubic.iter().all(|b| b.is_finite()) {
            return None;
        }
        if !positive(cubic, foot, HALVED) {
            return Some(false);
        }
    }
    Some(true)
}

/// Whether the cubic of the Bernstein coefficients `b` stays above zero, but for its end where
/// that is zero (`foot`).
fn positive(b: [f64; 4], foot: bool, halved: usize) -> bool {
    let [b0, b1, b2, b3] = b;
    // before a zero end the cubic has the sign of the coefficient next to it
    if b0 <= 0.0 || if foot { b2 <= 0.0 } else { b3 <= 0.0 } {
        return false;
    }
    if b1 > 0.0 && b2 > 0.0 {
        return true;
    }
    if halved == 0 {
        return false;
    }
    let mid = |a: f64, b: f64| 0.5 * (a + b);
    let (ab, bc, cd) = (mid(b0, b1), mid(b1, b2), mid(b2, b3));
    let (abc, bcd) = (mid(ab, bc), mid(bc, cd));
    let m = mid(abc, bcd);
    positive([b0, ab, abc, m], false, halved - 1) && positive([m, bcd, cd, b3], foot, halved - 1)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_algo::bernstein::Bernstein2;
    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::extent2d::Extent2d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Vec2;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use super::*;
    use crate::Plane;
    use crate::blend::{RolledOff, Section, Side, Support};

    /// The sheet over `x` in `[-5, 5]` of the cubic through `z` at `y = from, from + 1, ..`:
    /// `y` is `from + 3 v`.
    fn sheet(from: f64, z: [f64; 4]) -> Surface {
        let mut net = Vec::new();
        for x in [-5.0, 5.0] {
            for (y, z) in [0.0, 1.0, 2.0, 3.0].into_iter().zip(z) {
                net.push([x, from + y, z]);
            }
        }
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let net = Net::new(2, 4, net).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
    }

    /// The plane through the origin of normal `z`, its `u` along `x`.
    fn level() -> Surface {
        let x = Vec3::new(1.0, 0.0, 0.0);
        let f = Frame::new(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), x).unwrap();
        Surface::Plane(Plane::new(f))
    }

    const T: f64 = 0.3;
    /// The feet of [`led`]: the first by its face, the second one down the wall.
    fn feet(first: Point2) -> [Point2; 2] {
        [first, Point2::new(T, 1.0)]
    }

    /// A chamfer held from the `x` axis between the wall `y = 0` below it and `onto`, whose foot
    /// rolled off `off` over the seam `y = 3, z = 0`.
    fn led(off: Surface, seed: Point2, onto: Surface) -> Blend {
        let x = Vec3::new(1.0, 0.0, 0.0);
        let line = |o| Curve::Line(Line::new(o, x).unwrap());
        let rail = || Curve2::Line(Line2::new(Point2::new(0.0, 1.0), Vec2::new(1.0, 0.0)).unwrap());
        let wall = Frame::new(Point3::ORIGIN, Vec3::new(0.0, 1.0, 0.0), x).unwrap();
        let wall = Surface::Plane(Plane::new(wall));
        let lead = RolledOff {
            surface: Arc::new(off),
            seam: line(Point3::new(0.0, 3.0, 0.0)),
            span: [-5.0, 5.0],
            seed,
            past: None,
        };
        let mm = Length::from_mm;
        Blend::new(
            [
                Support::new(Arc::new(onto), Side::Front, rail()).led_by(lead),
                Support::new(Arc::new(wall), Side::Front, rail()),
            ],
            line(Point3::ORIGIN),
            Size::Chords([mm(4.0), mm(1.0)]),
            Section::Chord,
        )
        .unwrap()
    }

    fn crossing(blend: &Blend, first: Point2) -> Option<ChordCrossing> {
        blend
            .chord_crosses(T, feet(first), 1e-6, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
    }

    /// The leg the chord comes out through is the one named. The chord runs from `(0, -1)` in
    /// `(y, z)`. To a foot at `(4, 0)` on a level face it stands at -0.75 at `y = 1`: the sheet
    /// rolled off is at `-4 (4/9)` = -1.78 there with its control at -4, and at -0.44 with it at
    /// -1, which the chord clears; the level leg stays above it. With the level face rolled off,
    /// the foot at `y = 5.94` near the end of a sheet falling to `-4 (4/9)` at `y = 5`, only
    /// that sheet is crossed.
    #[test]
    fn the_leg_the_chord_crosses_is_named() {
        let near = Point2::new(0.5, 0.9);
        let on = Point2::new(T, 4.0);
        let deep = led(sheet(0.0, [0.0, -4.0, 0.0, 0.0]), near, level());
        let named = |rolled_off| {
            Some(ChordCrossing {
                support: 0,
                rolled_off,
            })
        };
        assert_eq!(crossing(&deep, on), named(true));
        let shallow = led(sheet(0.0, [0.0, -1.0, 0.0, 0.0]), near, level());
        assert_eq!(crossing(&shallow, on), None);
        let past = led(
            level(),
            Point2::new(T, 2.9),
            sheet(3.0, [0.0, 0.0, -4.0, 0.0]),
        );
        let foot = Point2::new((T + 5.0) / 10.0, 0.98);
        assert_eq!(crossing(&past, foot), named(false));
    }

    /// The sheet over `x` in `[-5, 5]` with `y = 3 v` whose section in `z` is the cubic spline with
    /// a triple knot at `v = a`: the cubic of the controls `0, dip, 0, 0` before it, zero after.
    fn dipping(a: f64, dip: f64) -> Surface {
        let ys = [0.0, a, 2.0 * a, 3.0 * a, 1.0 + 2.0 * a, 2.0 + a, 3.0];
        let mut net = Vec::new();
        for x in [-5.0, 5.0] {
            for (k, y) in ys.into_iter().enumerate() {
                net.push([x, y, if k == 1 { dip } else { 0.0 }]);
            }
        }
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let v = vec![0.0, 0.0, 0.0, 0.0, a, a, a, 1.0, 1.0, 1.0, 1.0];
        let v = KnotVector::new(3, v).unwrap();
        let net = Net::new(2, 7, net).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
    }

    /// A regular start's slope is read: the sheet dips between the edge and the first node of the
    /// walk, and is level at every node. At `v = a / 3` its `z` is `4 / 9` of the control, -1.33 at
    /// -3, where the chord from `(0, -1)` to `(4, 0)` stands at `-1 + a / 4`, -0.995; at -1 it is
    /// -0.44, above the chord.
    #[test]
    fn a_dip_before_the_first_node_is_read_by_the_starts_slope() {
        let (near, on) = (Point2::new(0.5, 0.9), Point2::new(T, 4.0));
        let deep = led(dipping(0.019, -3.0), near, level());
        let named = ChordCrossing {
            support: 0,
            rolled_off: true,
        };
        assert_eq!(crossing(&deep, on), Some(named));
        let shallow = led(dipping(0.019, -1.0), near, level());
        assert_eq!(crossing(&shallow, on), None);
    }

    /// The slope a leg from the origin to `uv` starts with in the plane `x = 0`, its foot's point
    /// and whether it stays above the line through `on` along `y`.
    fn started(surface: &Surface, uv: Point2, on: Vec3) -> (Vec3, Vec3, Option<bool>) {
        let from = Vec3::ZERO;
        let leg = Leg {
            off: false,
            surface,
            from,
            uv,
        };
        let (d, up) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let (mut free, stop) = (Budget::unlimited(), Stop::new());
        let e = surface.jet::<0>(uv, ABOVE).get(0, 0).unwrap();
        let last = Point2::new(uv.x, 0.1 * uv.y);
        let slope = leg.leaving(d, e, last, 1e-6, &mut free, &stop);
        let stays = leg.stays((from, d), up, on, false, 1e-6, &mut free, &stop);
        (slope.unwrap().unwrap(), e, stays.unwrap())
    }

    /// A net that stands still across its edge has no partial there and still a slope: the sheet of
    /// `(y, z) = 3 v^2 (1 - v) (3, a) + v^3 (3, 0)` leaves `v = 0` along `(3, a)`.
    #[test]
    fn a_start_the_net_stands_still_at_is_read_by_its_limit_normal() {
        for a in [0.0, -1.0] {
            let mut net = Vec::new();
            for x in [-5.0, 5.0] {
                for (y, z) in [(0.0, 0.0), (0.0, 0.0), (3.0, a), (3.0, 0.0)] {
                    net.push([x, y, z]);
                }
            }
            let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let v = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
            let net = Net::new(2, 4, net).unwrap();
            let still = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()));
            let on = Vec3::new(0.0, 0.0, -1.0);
            let (slope, e, stays) = started(&still, Point2::new(0.5, 0.5), on);
            let along = Vec3::new(0.0, 3.0, a);
            let want = along * (e.dot(e) / e.dot(along));
            assert!((slope - want).length() < 1e-6, "{a}: {slope:?} {want:?}");
            assert_eq!(stays, Some(true), "{a}");
        }
    }

    /// The sheet that leaves the pole `v = 0` by a different plane at each `u`:
    /// `(8 v (u - f), 3 v, -K (u - 3/4)^2 t (1 - t)^2)` with `t = v / a`, `a = 1/64` and
    /// `f = 1/4 + (4 t^3 - 3 t^4) / 2` to `v = a`, and `(8 v (u - 3/4), 3 v, 0)` past it. Its section
    /// at `x = 0` runs along `u = f`, from `u = 1/4` at the pole.
    fn sharp(k: f64) -> Surface {
        sharp_as(k, |_| ())
    }

    /// [`sharp`] with its net of three rows of eleven changed by `edit`.
    fn sharp_as(k: f64, edit: impl Fn(&mut [[f64; 3]])) -> Surface {
        let a = 1.0 / 64.0;
        let shift = [0.0, 0.0, 0.0, 0.0, 0.4, 0.5];
        let dip = [0.0, 0.2, 0.2, 0.1, 0.0, 0.0];
        let mut net = Vec::new();
        for (u, h) in [(0.0, 9.0 / 16.0), (0.5, -3.0 / 16.0), (1.0, 1.0 / 16.0)] {
            for ((t, s), z) in (0..6).map(|j| f64::from(j) / 5.0).zip(shift).zip(dip) {
                net.push([8.0 * a * (t * (u - 0.25) - s), 3.0 * a * t, -k * h * z]);
            }
            for j in 1..=5 {
                let v = a + (1.0 - a) * f64::from(j) / 5.0;
                net.push([8.0 * v * (u - 0.75), 3.0 * v, 0.0]);
            }
        }
        edit(&mut net);
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let v = [vec![0.0; 6], vec![a; 5], vec![1.0; 6]].concat();
        let v = KnotVector::new(5, v).unwrap();
        let net = Net::new(3, 11, net).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
    }

    /// At a sharp pole the section leaves by the plane of one iso-line, which the first node does
    /// not tell: there `u = 3/4`, where the sheet is level, and at the pole `u = 1/4`, where it falls
    /// at `-16 K` by `v`. At `K = 36` it is at `z = -1.140` at `v = a / 4`, under the chord's -0.997
    /// (t2, 1222oA), at 12 above it. Neither is read: both are refused by name. So are two nets whose
    /// row beside the pole looks level (t2, 1222pN): at `K = 72` with that row on the pole itself,
    /// a pole of higher order, its section at `z = -1.100` against the chord's -0.997; and at
    /// `K = 36` stretched along `x` by `2^27`, its section at `x = 0` the same as before.
    #[test]
    fn a_section_from_a_sharp_pole_is_refused() {
        let repeated = sharp_as(72.0, |net| {
            for row in net.chunks_mut(11) {
                row[1] = row[0];
            }
        });
        let stretched = sharp_as(36.0, |net| {
            for p in net {
                p[0] *= 134_217_728.0;
            }
        });
        for (k, sheet) in [
            ("36", sharp(36.0)),
            ("12", sharp(12.0)),
            ("repeated", repeated),
            ("stretched", stretched),
        ] {
            let blend = led(sheet, Point2::new(0.75, 0.9), level());
            let feet = [Point2::new(0.0, 4.0), Point2::new(0.0, 1.0)];
            let got = blend.chord_crosses(0.0, feet, 1e-6, &mut Budget::unlimited(), &Stop::new());
            let unread = StationError::NoSection { t: 0.0, support: 0 };
            assert_eq!(got, Err(ChordError::Station(unread)), "{k}");
        }
    }

    /// The fan `(s t, t, 1 + rise s)` over `spans` spans of `s`, its side `t = 0` a pole at
    /// `(0, 0, 1)` for `rise` zero, and what the leg up its middle from there reads in the plane
    /// square to `(1, 0, 1)`.
    fn fan(
        rise: f64,
        spans: u32,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec3>, ChordError> {
        let knots = |n: u32| {
            let inner = (0..=n).map(|k| f64::from(k) / f64::from(n));
            let all = core::iter::once(0.0).chain(inner).chain([1.0]).collect();
            KnotVector::new(1, all).unwrap()
        };
        let row = (0..=spans).map(|k| f64::from(k) / f64::from(spans));
        let net = row.flat_map(|s| [0.0, 1.0].map(|t| [s * t, t, 1.0 + rise * s]));
        let rows = usize::try_from(spans).unwrap() + 1;
        let net = Net::new(rows, 2, net.collect()).unwrap();
        let net = NurbsSurface::new(knots(spans), knots(1), net, None).unwrap();
        assert!(net.boundary_collapsed(Boundary::VMin, 0.0).unwrap());
        let half = core::f64::consts::FRAC_1_SQRT_2;
        let leg = Leg {
            off: false,
            surface: &Surface::Nurbs(Arc::new(net)),
            from: Vec3::new(0.0, 0.0, 1.0),
            uv: Point2::new(0.0, 1.0),
        };
        let (d, e) = (Vec3::new(half, 0.0, half), Vec3::new(0.0, 1.0, 0.0));
        leg.leaving(d, e, Point2::new(0.5, 0.02), 1e-6, budget, stop)
    }

    /// The fan is the plane `z = 1` and leaves its pole along `y`. With its side drawn out by one
    /// unit in the last place, a pole to rounding still, its normals at the side are level and not
    /// the ones it is approached by (t2, 1222qZ): that side is not read.
    #[test]
    fn a_side_that_is_a_pole_to_rounding_alone_is_not_read() {
        let free = &mut Budget::unlimited();
        let stop = Stop::new();
        for spans in [1, 7] {
            let slope = fan(0.0, spans, free, &stop).unwrap().unwrap();
            let along = Vec3::new(0.0, 1.0, 0.0);
            assert!((slope - along).length() < 1e-12, "{spans}: {slope:?}");
            assert_eq!(fan(f64::EPSILON, spans, free, &stop), Ok(None), "{spans}");
        }
    }

    /// The read of a pole pays for each span of its side by the size of the net, ends where the
    /// budget does and polls the stop.
    #[test]
    fn a_poles_read_is_charged_by_its_spans_and_polls_the_stop() {
        let free = Stop::new();
        let mut whole = Budget::unlimited();
        assert!(fan(0.0, 320, &mut whole, &free).unwrap().is_some());
        // 642 points: 41 units for each of the 320 spans and for the end
        assert!(whole.used() >= 321 * 41, "{}", whole.used());
        let mut short = Budget::new(whole.used() - 1);
        let got = fan(0.0, 320, &mut short, &free);
        assert!(matches!(got, Err(ChordError::Exhausted(_))), "{got:?}");
        // out at the third span, not after the side
        let mut few = Budget::new(100);
        let got = fan(0.0, 320, &mut few, &free);
        assert!(matches!(got, Err(ChordError::Exhausted(e)) if e.limit == 100));
        assert!(few.used() < 200, "{}", few.used());
        let set = Stop::new();
        set.set();
        let got = fan(0.0, 320, &mut Budget::unlimited(), &set);
        assert_eq!(got, Err(ChordError::Stopped));
    }

    /// A ball of 10 whose edge runs through the pole of its frame, on itself and on its nets over
    /// half a turn and a whole one: from an edge at any angle from the pole, at it and on both
    /// sides, the section square to the edge starts along `y`, and the chord to a point 1 out along
    /// the radius is clear. At 5e-4 the walk of a net's parameters to the edge itself found no
    /// partials (CI, `Prove`).
    #[test]
    fn a_section_starts_at_and_beside_a_pole_as_everywhere() {
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let ball = crate::Sphere::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap();
        let ball = Surface::Sphere(ball);
        let net = |turn: f64| {
            let over = Extent2d::from_bounds(0.0, 0.0, turn, 1.0).unwrap();
            Surface::Nurbs(Arc::new(ball.to_nurbs(&over).unwrap()))
        };
        let (half, whole) = (net(0.5), net(1.0));
        let free = &mut Budget::unlimited();
        let stop = Stop::new();
        for (name, s) in [("ball", &ball), ("half", &half), ("whole", &whole)] {
            for angle in [
                0.0, 1e-12, 1e-9, 1e-8, 9e-8, 1.1e-7, 1e-6, 1e-5, 1e-4, 5e-4, 1e-3, 1.6e-3, 3e-3,
                1e-2, 0.1, 0.5,
            ] {
                for angle in [angle, -angle] {
                    let what = format!("{name} {angle:e}");
                    let (sin, cos) = (fmath::sin(angle), fmath::cos(angle));
                    let c = Vec3::new(10.0 * sin, 0.0, 10.0 * cos);
                    let d = Vec3::new(cos, 0.0, -sin);
                    let foot = c * fmath::cos(0.1) + Vec3::new(0.0, 10.0 * fmath::sin(0.1), 0.0);
                    let at = s.invert(Point3::ORIGIN + foot, None, None, free, &stop);
                    let uv = at.unwrap().foot().at;
                    let leg = Leg {
                        off: false,
                        surface: s,
                        from: c,
                        uv,
                    };
                    let e = foot - c;
                    let last = s.invert(Point3::ORIGIN + c + e * 0.02, None, None, free, &stop);
                    let last = last.unwrap().foot().at;
                    let slope = leg.leaving(d, e, last, 1e-6, free, &stop).unwrap();
                    let want = Vec3::new(0.0, e.dot(e) / e.y, 0.0);
                    let slope = slope.unwrap_or_else(|| panic!("{what}: no slope"));
                    assert!((slope - want).length() < 1e-7, "{what}: {slope:?} {want:?}");
                    let across = d.cross(c * 1.1 - foot);
                    let across = across * (c - foot).dot(across).signum();
                    let stays = leg.stays((c, d), across, foot, true, 1e-6, free, &stop);
                    assert_eq!(stays, Ok(Some(true)), "{what}");
                }
            }
        }
    }

    /// A stop set, or a budget spent, while the seam's point is inverted on the sheet rolled off
    /// comes out as itself, never as a section with no answer.
    #[test]
    fn a_walk_cut_short_in_the_seams_inversion_says_why() {
        let b = led(
            sheet(0.0, [0.0, -1.0, 0.0, 0.0]),
            Point2::new(0.5, 0.9),
            level(),
        );
        let foot = Point2::new(T, 4.0);
        let set = Stop::new();
        set.set();
        // the leg's own read, past the poll each station starts with
        let got = b.path(
            0,
            T,
            heading(&b, T),
            foot,
            1e-6,
            &mut Budget::unlimited(),
            &set,
        );
        assert_eq!(got.err(), Some(ChordError::Stopped));
        let free = Stop::new();
        let walk =
            |budget: &mut Budget, stop: &Stop| b.chord_crosses(T, feet(foot), 1e-6, budget, stop);
        assert_eq!(
            walk(&mut Budget::unlimited(), &set),
            Err(ChordError::Stopped)
        );
        // one unit is the station's: the inversion's first step has none
        let mut one = Budget::new(1);
        let got = walk(&mut one, &free);
        assert!(matches!(got, Err(ChordError::Exhausted(e)) if e.limit == 1));
        let mut whole = Budget::unlimited();
        assert_eq!(walk(&mut whole, &free), Ok(None));
        assert!(whole.used() > 1);
        // and no limit under what the walk takes is read as anything but spent
        for limit in 0..whole.used() {
            let got = walk(&mut Budget::new(limit), &free);
            assert!(
                matches!(got, Err(ChordError::Exhausted(_))),
                "{limit}: {got:?}"
            );
        }
    }

    /// Cubics by their Bernstein coefficients: above zero throughout, dipping below it between
    /// its ends, touching it, and ending at zero from above and from below.
    #[test]
    fn a_cubic_is_read_between_its_ends() {
        assert!(positive([1.0, 1.0, 1.0, 1.0], false, 20));
        // its middle is (1 - 3 + 3 (-1) + 1) / 8 < 0
        assert!(!positive([1.0, -1.0, -1.0, 1.0], false, 20));
        // its middle is (1 - 0.3 - 0.3 + 1) / 8 > 0, its inner coefficients below zero
        assert!(positive([1.0, -0.1, -0.1, 1.0], false, 20));
        // 3 (1 - 2 t)^2: a double zero at the middle
        assert!(!positive([3.0, -1.0, -1.0, 3.0], false, 20));
        assert!(positive([1.0, 1.0, 0.1, 0.0], true, 20));
        assert!(!positive([1.0, 1.0, -0.1, 0.0], true, 20));
        assert!(!positive([1.0, 1.0, 0.0, 0.0], true, 20));
        // dips and comes back above zero before the zero end
        assert!(!positive([1.0, -2.0, 0.5, 0.0], true, 20));
    }

    /// Quadratics by their coefficients: `1 - 3 t (1 - t)` is 1/4 at its least with a coefficient
    /// below zero, `(1 - 2 t)^2` touches zero, and neither a value under the rounding nor one that is
    /// no number is above zero.
    #[test]
    fn a_form_is_read_above_zero_past_its_rounding() {
        let above_zero = |form: &Bounded, halved| {
            above_zero(form, halved, &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        let form = |c: [f64; 3], err| Bounded {
            f: Bernstein2::new(2, 0, c.to_vec()).unwrap(),
            err,
        };
        assert!(above_zero(&form([1.0, -0.5, 1.0], 0.0), HALVED));
        assert!(above_zero(&form([1.0, -0.5, 1.0], 0.2), HALVED));
        assert!(!above_zero(&form([1.0, -0.5, 1.0], 0.3), HALVED));
        assert!(!above_zero(&form([1.0, -1.0, 1.0], 0.0), HALVED));
        assert!(!above_zero(&form([1.0, f64::NAN, 1.0], 0.0), HALVED));
        assert!(!above_zero(&form([0.0; 3], 0.0), HALVED));
    }
}
