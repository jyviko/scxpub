// Written for solidcorex. Apache-2.0.
//! A net that is a cylinder, a cone or a torus, continued round its axis without coming round
//! onto itself (row `PF8667`).
//!
//! How far a part of the net turns is proved, not read at points: a step between two points says
//! which way they lie from each other, not how often the net went round between them (t2 1280W: four
//! arcs of 300 degrees whose middle two take a hundredth of the parameter were read as 60 the other
//! way, and grown to 380). The part is cut at its knots into Bezier patches with bounded
//! coefficients. The radial image of a patch (its points less the axis, seen along it) is within the
//! cone of its coefficients' directions, the weights being positive. Where that cone is within an
//! open half-plane each point of the patch has one angle from the cone's middle, under a quarter turn
//! either way. Two patches that share a side are then placed by a point of it, so the whole part has
//! one continuous angle, and its least and most are bounded. A patch whose cone is wider is halved.

use core::f64::consts::TAU;
use std::collections::VecDeque;

use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::bezier::{Hb, patches_within};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::{extend, extend_by_margin};
use crate::Surface;

/// The times a part's patches are halved both ways before it is left unproved. A quadratic of
/// positive weights turns under half a turn and needs none; a patch that holds the axis is never
/// proved.
const HALVED: u32 = 4;

/// The halvings that find where a side has turned as far as it may: the place only sizes the
/// box, a billionth of it is enough. Each place kept is proved.
const HALVINGS: u32 = 30;

/// [`extend_by_margin`] of `s` over the face box `fb`, where [`crate::recognize`] proves `s` the
/// surface `known` there to `within`, stopped short of coming round onto itself: past each side the
/// continuation turns round `known`'s axis by at most half of the turn the face leaves open.
///
/// A net has no period to say so, so without this the wall of a bore open at a plate's side, 286
/// degrees of a cylinder, is continued past both sides over part of itself. Each point there has
/// two places on the net, and an edge's pcurve found from the wrong one runs off the net's end. The
/// margin does not bound it: the box is grown at the speed of the chord across the face, which is
/// short where the face goes nearly all the way round.
///
/// The turn is proved over the whole box (the module docs). Growth that is not proved is not made:
/// a side is drawn in to where it is, and a face whose own turn is not proved is not continued. So
/// a cone's net is not continued past its apex, but by `within` at most.
///
/// The pin stops at a quarter of the open turn (`analytic_extended_sides`). Half is what a net
/// with a period is given ([`super::grown_by_sides`]): the two sides then meet and no part of the
/// surface is out of reach. A direction with a period is left to that rule. A sphere has no one
/// axis and is continued as by [`extend_by_margin`]; so is every other kind. A torus's turn round
/// its tube is not bounded here.
///
/// perf: the patches of the face and of each grown side; where a side is stopped, its patches 30
/// times.
#[must_use]
pub fn extend_short_of_itself(
    s: &Surface,
    fb: Extent2d,
    margin: f64,
    known: &Surface,
    within: Accuracy,
) -> (Surface, Extent2d) {
    let (grown, to) = extend_by_margin(s, fb, margin);
    let axis = match known {
        Surface::Cylinder(c) => c.frame(),
        Surface::Cone(c) => c.frame(),
        Surface::Torus(t) => t.frame(),
        _ => return (grown, to),
    };
    let Surface::Nurbs(net) = &grown else {
        return (grown, to);
    };
    if to == fb {
        return (grown, to);
    }
    let about = About {
        surface: &grown,
        net,
        axis,
        within: within.length().mm(),
    };
    let Some(short) = about.stopped(fb, to) else {
        return (s.clone(), fb);
    };
    if short == to {
        return (grown, to);
    }
    match extend(s, short) {
        Ok(made) => (made.surface, short),
        Err(_) => (s.clone(), fb),
    }
}

/// A net about an axis it goes round.
struct About<'a> {
    surface: &'a Surface,
    /// The surface's net.
    net: &'a NurbsSurface<3>,
    axis: &'a Frame,
    /// How far the net may stand off the surface the axis is of: nearer the axis than this a
    /// point is on it (a cone's apex), and has no angle.
    within: f64,
}

/// A direction round the axis, seen along it.
type Radial = [f64; 2];

/// A patch whose radial image is within an open half-plane: every point's angle is that of
/// `middle` and from `least` to `most` more.
struct Wedge {
    over: Extent2d,
    middle: Radial,
    least: f64,
    most: f64,
}

/// A part of the net on which the angle is one continuous function: its patches, each with the
/// angle of its middle.
struct Turn {
    wedges: Vec<(Wedge, f64)>,
    /// The farthest a coefficient stands from the axis.
    radius: f64,
}

impl Turn {
    /// The least and the most angle on it.
    fn range(&self) -> (f64, f64) {
        self.wedges
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), (w, at)| {
                (lo.min(at + w.least), hi.max(at + w.most))
            })
    }
}

impl About<'_> {
    /// The box `to`, `fb` grown, each side drawn in to where the net past it is proved to turn by
    /// no more than half of what the net over `fb` leaves of a turn; `None` where the turn over
    /// `fb` is not proved.
    fn stopped(&self, fb: Extent2d, to: Extent2d) -> Option<Extent2d> {
        let d = self.net.domain();
        // a direction with a period is taken whole: what is grown along it repeats
        let along = |axis: ParamAxis, e: Extent1d, whole: Extent1d| {
            if self.net.period(axis).is_some() {
                Some(whole)
            } else {
                e.intersect(whole)
            }
        };
        let u = along(ParamAxis::U, fb.x_interval(), d.x_interval())?;
        let v = along(ParamAxis::V, fb.y_interval(), d.y_interval())?;
        let mut had = boxed(u, v)?;
        let mid = had.mid();
        let face = self.turn(had, had.mid(), 0.0)?;
        let (least, most) = face.range();
        let half = 0.5 * (TAU - (most - least)).max(0.0);
        // the angle the net's own distance off its surface takes up
        let slack = self.within / face.radius;
        let mut out = [to.x_min(), to.x_max(), to.y_min(), to.y_max()];
        for ((axis, high), end) in [
            (ParamAxis::U, false),
            (ParamAxis::U, true),
            (ParamAxis::V, false),
            (ParamAxis::V, true),
        ]
        .into_iter()
        .zip(&mut out)
        {
            if self.net.period(axis).is_some() {
                continue;
            }
            let (u, v) = (had.x_interval(), had.y_interval());
            let (across, own) = match axis {
                ParamAxis::U => (v, u),
                ParamAxis::V => (u, v),
            };
            let side = if high { own.max() } else { own.min() };
            let past = if high { *end > side } else { *end < side };
            if !past {
                continue;
            }
            let strip = |t: f64| {
                let e = Extent1d::new(side.min(t), side.max(t))?;
                match axis {
                    ParamAxis::U => boxed(e, across),
                    ParamAxis::V => boxed(across, e),
                }
            };
            // the middle of the face's own side, and its angle
            let at = match axis {
                ParamAxis::U => Point2::new(side, mid.y),
                ParamAxis::V => Point2::new(mid.x, side),
            };
            // a side is bounded once: one along `v` is as wide as what is grown along `u`, whose
            // ends are at the bound already
            let spare = match axis {
                ParamAxis::U => slack,
                ParamAxis::V => 2.0 * slack,
            };
            let angle = self.angle(&face, at);
            let fits = |t: f64| {
                angle
                    .and_then(|angle| self.turn(strip(t)?, at, angle))
                    .is_some_and(|turn| {
                        let (lo, hi) = turn.range();
                        lo >= least - half - spare && hi <= most + half + spare
                    })
            };
            if !fits(*end) {
                let (mut kept, mut lost) = (side, *end);
                for _ in 0..HALVINGS {
                    let t = 0.5 * (kept + lost);
                    if fits(t) {
                        kept = t;
                    } else {
                        lost = t;
                    }
                }
                *end = kept;
            }
            if *end != side {
                had = had.union(strip(*end)?);
            }
        }
        // a side not grown keeps the face's own
        let [u0, u1, v0, v1] = out;
        Extent2d::from_bounds(u0, v0, u1, v1)
    }

    /// The net over `over` with one continuous angle, `angle` at its point `at`; `None` where
    /// that is not proved.
    fn turn(&self, over: Extent2d, at: Point2, angle: f64) -> Option<Turn> {
        let (mut us, mut vs) = (
            self.lines(ParamAxis::U, over.x_interval()),
            self.lines(ParamAxis::V, over.y_interval()),
        );
        for _ in 0..=HALVED {
            match self.wedges(&us, &vs) {
                Ok((wedges, radius)) => {
                    return self.placed(wedges, radius, us.len() - 1, vs.len() - 1, at, angle);
                }
                Err((i, j)) => {
                    halve(&mut us, i);
                    halve(&mut vs, j);
                }
            }
        }
        None
    }

    /// The ends of `e` and the knots within it.
    fn lines(&self, axis: ParamAxis, e: Extent1d) -> Vec<f64> {
        let within = |k: &f64| e.min() < *k && *k < e.max();
        let knots = self.net.knots(axis).iter().copied().filter(within);
        let mut all: Vec<f64> = [e.min()]
            .into_iter()
            .chain(knots)
            .chain([e.max()])
            .collect();
        all.dedup();
        all
    }

    /// The patches between the lines `us` and `vs`, `u` outer, each proved within an open
    /// half-plane, and the farthest coefficient from the axis; the columns and rows with one that
    /// is not.
    #[allow(clippy::type_complexity)] // the lines to halve, once
    fn wedges(
        &self,
        us: &[f64],
        vs: &[f64],
    ) -> Result<(Vec<Wedge>, f64), (Vec<usize>, Vec<usize>)> {
        let (mut out, mut radius) = (Vec::new(), 0.0_f64);
        let (mut columns, mut rows) = (Vec::new(), Vec::new());
        for (i, u) in us.windows(2).enumerate() {
            for (j, v) in vs.windows(2).enumerate() {
                let over = match (u, v) {
                    (&[u0, u1], &[v0, v1]) => Extent2d::from_bounds(u0, v0, u1, v1),
                    _ => None,
                };
                if let Some((wedge, far)) = over.and_then(|over| self.wedge(over)) {
                    out.push(wedge);
                    radius = radius.max(far);
                } else {
                    columns.push(i);
                    rows.push(j);
                }
            }
        }
        if columns.is_empty() {
            return Ok((out, radius));
        }
        columns.dedup();
        rows.sort_unstable();
        rows.dedup();
        Err((columns, rows))
    }

    /// The patch over `over`, within one span each way, where its radial image is proved within
    /// an open half-plane, and the farthest coefficient from the axis.
    fn wedge(&self, over: Extent2d) -> Option<(Wedge, f64)> {
        let patches = patches_within(self.net, &over)?;
        let [patch] = patches.as_slice() else {
            return None;
        };
        let mut far = 0.0_f64;
        let mut sum = [0.0; 2];
        let mut images = Vec::with_capacity(patch.net.len());
        for h in &patch.net {
            let (image, weight) = self.radial(h)?;
            let [x, y] = image.map(Ivl::mid);
            let (rho, w) = (fmath::hypot(x, y), weight.mid());
            // on the axis, to what the net is known to: a pole's row
            if rho <= self.within * w {
                continue;
            }
            far = far.max(rho / w);
            sum = [sum[0] + x / rho, sum[1] + y / rho];
            images.push(image);
        }
        let long = fmath::hypot(sum[0], sum[1]);
        if images.is_empty() || long <= 0.0 {
            return None;
        }
        let middle = sum.map(|x| x / long);
        let [mx, my] = middle.map(Ivl::from);
        let (mut least, mut most) = (0.0_f64, 0.0_f64);
        for [x, y] in images {
            let (ahead, aside) = (x * mx + y * my, y * mx - x * my);
            if !ahead.is_positive() {
                return None;
            }
            let slope = aside / ahead;
            // the arc tangent's own rounding
            let give = 4.0 * f64::EPSILON;
            least = least.min(fmath::atan(slope.lo) - give);
            most = most.max(fmath::atan(slope.hi) + give);
        }
        (least.is_finite() && most.is_finite()).then_some((
            Wedge {
                over,
                middle,
                least,
                most,
            },
            far,
        ))
    }

    /// The weighted radial image of a homogeneous point and its weight, proved positive.
    fn radial(&self, (h, e): &Hb) -> Option<([Ivl; 2], Ivl)> {
        let [x, y, z, w] = [0, 1, 2, 3].map(|k| {
            let (h, e) = (h.get(k), e.get(k));
            h.zip(e)
                .map_or_else(Ivl::whole, |(h, e)| Ivl::checked(h - e, h + e))
        });
        if !w.is_positive() {
            return None;
        }
        let o = self.axis.origin();
        let off = [
            x - w * Ivl::from(o.x),
            y - w * Ivl::from(o.y),
            z - w * Ivl::from(o.z),
        ];
        let along = |d: Vec3| {
            let [x, y, z] = off;
            x * Ivl::from(d.x) + y * Ivl::from(d.y) + z * Ivl::from(d.z)
        };
        let image = [along(self.axis.x().into()), along(self.axis.y().into())];
        image
            .iter()
            .all(|x| x.lo.is_finite() && x.hi.is_finite())
            .then_some((image, w))
    }

    /// The angle from `middle` to the net's point at `at`, in a patch about `middle`; `None` on
    /// the axis.
    fn past_middle(&self, middle: Radial, at: Point2) -> Option<f64> {
        let p = self.axis.to_local(self.surface.point(at));
        let [mx, my] = middle;
        let (ahead, aside) = (p.x * mx + p.y * my, p.y * mx - p.x * my);
        (fmath::hypot(p.x, p.y) > self.within).then(|| fmath::atan2(aside, ahead))
    }

    /// `wedges`, `nu` by `nv` of them, each placed from a neighbour by the middle of the side they
    /// share, from the one that holds `at`, whose angle is `angle`; `None` where one is not
    /// reached.
    fn placed(
        &self,
        wedges: Vec<Wedge>,
        radius: f64,
        nu: usize,
        nv: usize,
        at: Point2,
        angle: f64,
    ) -> Option<Turn> {
        let first = wedges.iter().position(|w| w.over.contains_point(at, 0.0))?;
        let mut angles: Vec<Option<f64>> = vec![None; wedges.len()];
        *angles.get_mut(first)? = Some(angle - self.past_middle(wedges.get(first)?.middle, at)?);
        let mut next = VecDeque::from([first]);
        while let Some(k) = next.pop_front() {
            let (i, j) = (k / nv, k % nv);
            let (from, turned) = (wedges.get(k)?, (*angles.get(k)?)?);
            let beside = [
                (i > 0).then(|| k - nv),
                (i + 1 < nu).then_some(k + nv),
                (j > 0).then(|| k - 1),
                (j + 1 < nv).then_some(k + 1),
            ];
            for n in beside.into_iter().flatten() {
                if angles.get(n)?.is_some() {
                    continue;
                }
                let to = wedges.get(n)?;
                let shared = from.over.intersect(to.over)?.mid();
                // a side on the axis places nothing
                let (Some(a), Some(b)) = (
                    self.past_middle(from.middle, shared),
                    self.past_middle(to.middle, shared),
                ) else {
                    continue;
                };
                *angles.get_mut(n)? = Some(turned + a - b);
                next.push_back(n);
            }
        }
        let angles = angles.into_iter().collect::<Option<Vec<f64>>>()?;
        Some(Turn {
            wedges: wedges.into_iter().zip(angles).collect(),
            radius,
        })
    }

    /// The angle of the net's point at `at` on `turn`.
    fn angle(&self, turn: &Turn, at: Point2) -> Option<f64> {
        turn.wedges
            .iter()
            .filter(|(w, _)| w.over.contains_point(at, 0.0))
            .find_map(|(w, middle)| Some(middle + self.past_middle(w.middle, at)?))
    }
}

fn boxed(u: Extent1d, v: Extent1d) -> Option<Extent2d> {
    (u.length() > 0.0 && v.length() > 0.0)
        .then(|| Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max()))?
}

/// `lines` with the middle of each of the parts `at` (in order) put in.
fn halve(lines: &mut Vec<f64>, at: Vec<usize>) {
    for i in at.into_iter().rev() {
        if let (Some(&a), Some(&b)) = (lines.get(i), lines.get(i + 1)) {
            lines.insert(i + 1, 0.5 * (a + b));
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::sync::Arc;

    use scx_num::frame::Sense;
    use scx_num::units::Length;
    use scx_num::vector3d::Point3;

    use super::*;
    use crate::Cone;

    /// A cone's net, 286 degrees round, from `from` to 6 from its apex, continued half as far again
    /// past each side, past the apex to 3 beyond it and out to 9. The part past the apex is the other
    /// way from the axis: no angle is proved over both, so that side stops at the apex, and the rest
    /// goes a turn round and out to 9. Where the face starts at the apex, a row there is one point.
    #[test]
    fn a_cone_s_net_stops_at_its_apex() {
        let axis = Frame::new(
            Point3::new(100.0, -20.0, 7.0),
            Vec3::new(0.2, 0.3, 1.0),
            Vec3::new(1.0, 0.0, -0.2),
        )
        .unwrap();
        let cone = Cone::new(axis, Length::from_mm(0.0), TAU / 8.0, Sense::Forward).unwrap();
        let turn = Surface::Cone(cone).domain().u.period().unwrap();
        for from in [1.0, 0.01, 0.0] {
            let fb = Extent2d::from_bounds(0.0, from, turn * 286.0 / 360.0, 6.0).unwrap();
            let s = Surface::Nurbs(Arc::new(cone.to_nurbs(&fb).unwrap()));
            let out = 0.5 * fb.x_interval().length();
            // a side at the apex is one point and is not asked for more
            let low = if from > 0.0 { -3.0 } else { from };
            let to = Extent2d::from_bounds(-out, low, fb.x_max() + out, 9.0).unwrap();
            let grown = extend(&s, to).unwrap().surface;
            let Surface::Nurbs(net) = &grown else {
                panic!("a net's continuation is a net");
            };
            let about = About {
                surface: &grown,
                net,
                axis: &axis,
                within: 1e-6,
            };
            let short = about.stopped(fb, to).unwrap();
            assert_eq!(short.y_max(), 9.0, "{from}");
            for u in [short.x_min(), 1.0, short.x_max()] {
                let up = axis.to_local(grown.point(Point2::new(u, short.y_min()))).z;
                assert!(up.abs() < 1e-5, "{from}: {up}");
            }
            let whole = about.turn(short, fb.mid(), 0.0).unwrap();
            let (lo, hi) = whole.range();
            // the net's distance off the cone, 1e-6, at 6 from the apex and more
            assert!((hi - lo - TAU).abs() < 1e-5, "{from}: {}", hi - lo);
        }
    }
}
