// Written for solidcorex. Apache-2.0.
//! Whether the chord of a chamfer held from the edge stays inside its faces' sections (row
//! `PF6641`).

use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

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
    /// and slopes of the section at the nodes its length is read at and at both its ends, by the
    /// cubic between each two: sampled, as the length is (`Owed::ChamferAlong`). At the foot the
    /// distance is zero and its slope decides. A plane's section is a straight line from `c`,
    /// which meets the chord at the foot alone.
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
                    .stays((c, d), across, path.foot, ends)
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
    /// `across`; `ends` where the leg ends at `on`. `None` where it does not read.
    fn stays(&self, (c, d): (Vec3, Vec3), across: Vec3, on: Vec3, ends: bool) -> Option<bool> {
        let side = |p: Vec3| (p - on).dot(across);
        if matches!(self.surface, Surface::Plane(_)) {
            let end = self.surface.jet::<0>(self.uv, ABOVE).get(0, 0)?;
            return Some(side(self.from) > 0.0 && (ends || side(end) > 0.0));
        }
        let nodes = || {
            let inner = GAUSS8.iter().rev().map(|&(node, _)| node);
            core::iter::once(1.0).chain(inner).chain([0.0])
        };
        let mut read = Vec::with_capacity(GAUSS8.len() + 2);
        walk_section(self.surface, (c, d), self.from, self.uv, nodes(), |p, v| {
            read.push((side(p), v.dot(across)));
        })?;
        let taus: Vec<f64> = nodes().collect();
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

    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Vec2;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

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
}
