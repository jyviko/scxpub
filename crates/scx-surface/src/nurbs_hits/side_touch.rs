// Written for solidcorex. Apache-2.0.
//! A touch whose run reaches a side of the extent is placed where the curve meets that side
//! (row `PF5365`).
//!
//! A run of the curve within `tol` of the surface is read as one touch at its nearest point
//! (both arms: [`Search::answer`]'s nearest turning point, [`Search::seeded`]'s nearest root).
//! Where the surface meets the curve to a high order, the run is long and its nearest point
//! is ill-conditioned: a G2 round's rail on a plane, the plane's circle crossing the rail, has
//! a gap `c s^3` off the rail along the circle, so the Newton of the seeded arm stops 6e-3 mm
//! off the rail (the pin's 20 steps, converging linearly to a triple root) and the certified
//! search's nearest turn 1e-3 mm off, where the curve is within `tol` of the surface but the
//! true meeting, on the rail, is past the coincidence: the face is then cut at a place that is
//! not where the curve meets it, a sliver edge between the two.
//!
//! The analytic reading places such a touch at the curve's end where its run holds one and the
//! end is no farther off the surface than the turn ([`crate::intersect`], "Tangency at the
//! tolerance": the curve is within `tol` over the run, so the end stands for it). The extent's
//! side is the same kind of end, for the surface: here a touch whose run reaches a side line
//! of the extent (no seam) is placed on it, at the curve's nearest approach to the side's iso
//! curve, where the curve meets the side there (the approach within the rounding of a touch,
//! [`TOUCH_REL`] of the point's size, and no farther than the touch is from the surface) and the
//! curve's middle point between the two lies within `tol` of the surface (one run, as
//! [`Search::seeded`] joins two roots into one). On the rail the approach is the exact
//! meeting. A near miss (a ray passing a sphere 5e-6 off) has no meeting on a side and keeps
//! its touch at its least gap.

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;

use super::{Halt, Search, TOUCH_REL};
use crate::intersect::{Contact, CurveSurfaceHit};

impl Search<'_> {
    /// `hits` with each touch whose run reaches a side line of the extent placed on that side
    /// (module docs).
    pub(super) fn touches_to_sides(
        &self,
        hits: Vec<CurveSurfaceHit>,
        budget: &mut Budget,
    ) -> Result<Vec<CurveSurfaceHit>, Halt> {
        let mut out = Vec::with_capacity(hits.len());
        for h in hits {
            let CurveSurfaceHit::Point {
                t,
                uv,
                point,
                contact: Contact::Tangent,
            } = h
            else {
                out.push(h);
                continue;
            };
            let Some(on) = self.surface_at(uv) else {
                out.push(h);
                continue;
            };
            let mut best: Option<(f64, f64, Point2)> = None;
            let mut near = (point - on).length();
            for (axis, at) in self.plain_sides() {
                let Some((t2, uv2, gap)) = self.nearest_on_side(t, uv, axis, at, budget)? else {
                    continue;
                };
                // the curve meets the side there (within the rounding of a touch,
                // `TOUCH_REL`), a true meeting nearer than the touch; a near miss whose least
                // gap lies beside the side keeps its touch
                let scale = 1.0 + point.to_vec().length();
                if gap > TOUCH_REL * scale || gap > near || !self.one_run(t, uv, t2, uv2, budget)? {
                    continue;
                }
                near = gap;
                best = Some((t2, gap, uv2));
            }
            match best.and_then(|(t2, _, uv2)| self.point_hit(t2, uv2, Contact::Tangent)) {
                Some(moved) => out.push(moved),
                None => out.push(h),
            }
        }
        Ok(out)
    }

    /// The sides of the extent that are no seam (as [`Search::seeded`]'s edge lines): each
    /// its parameter's axis (`0` for `u`) and value.
    fn plain_sides(&self) -> Vec<(usize, f64)> {
        let d = self.n.domain();
        let ends = [d.x_interval(), d.y_interval()];
        let mut sides = Vec::with_capacity(4);
        for (a, (c, e)) in self.clip.iter().zip(ends).enumerate() {
            let seam = self.seams.get(a).copied().flatten().is_some();
            if !(seam && c.lo <= e.min()) {
                sides.push((a, c.lo));
            }
            if !(seam && c.hi >= e.max()) {
                sides.push((a, c.hi));
            }
        }
        sides
    }

    /// The surface's point at `uv`.
    fn surface_at(&self, uv: Point2) -> Option<Point3> {
        let j = self.n.jet::<0>(uv.to_array(), [Approach::Above; 2]).ok()?;
        j.get(0, 0).map(|a: [f64; 3]| Point3::new(a[0], a[1], a[2]))
    }

    /// The curve's nearest approach, from `t`, to the side's iso curve where parameter `axis`
    /// is `at`, from the touch's other parameter: Gauss-Newton on half the squared distance
    /// in `(t, s)`, clamped to the curve's extent and the side's, at most
    /// [`scx_algo::krawczyk::NEWTON_STEPS`] steps. The curve's parameter, the side's point's
    /// `uv` and the distance; `None` where the iso curve or a jet is not had.
    fn nearest_on_side(
        &self,
        t: f64,
        uv: Point2,
        axis: usize,
        at: f64,
        budget: &mut Budget,
    ) -> Result<Option<(f64, Point2, f64)>, Halt> {
        let (dir, other, s0) = if axis == 0 {
            (ParamAxis::U, self.clip[1], uv.y)
        } else {
            (ParamAxis::V, self.clip[0], uv.x)
        };
        let Ok(iso) = self.n.iso(dir, at) else {
            return Ok(None);
        };
        let iso = Curve::Nurbs(Arc::new(iso));
        let (lo, hi) = (self.ce.min(), self.ce.max());
        let (mut t, mut s) = (t.clamp(lo, hi), s0.clamp(other.lo, other.hi));
        for _ in 0..scx_algo::krawczyk::NEWTON_STEPS {
            self.tick(budget)?;
            let (a, b) = (
                self.c.jet::<1>(t, Approach::Above),
                iso.jet::<1>(s, Approach::Above),
            );
            let (ca, ib) = (a.d[0], b.d[0]);
            let r = a.point - b.point;
            // Gauss-Newton: [[C'.C', -C'.I'], [-C'.I', I'.I']] d = -[r.C', -r.I']
            let (h00, h01, h11) = (ca.dot(ca), -ca.dot(ib), ib.dot(ib));
            let (g0, g1) = (r.dot(ca), -r.dot(ib));
            let det = h00 * h11 - h01 * h01;
            if !(det.is_finite() && det > 0.0) {
                break;
            }
            let dt = -(h11 * g0 - h01 * g1) / det;
            let ds = -(h00 * g1 - h01 * g0) / det;
            let next = ((t + dt).clamp(lo, hi), (s + ds).clamp(other.lo, other.hi));
            let step = (next.0 - t).abs().max((next.1 - s).abs());
            (t, s) = next;
            let scale = 1.0 + t.abs().max(s.abs());
            if step.is_nan() || step <= 4.0 * f64::EPSILON * scale {
                break;
            }
        }
        if !(t.is_finite() && s.is_finite()) {
            return Ok(None);
        }
        let gap = (self.c.point(t) - iso.point(s)).length();
        let uv = if axis == 0 {
            Point2::new(at, s)
        } else {
            Point2::new(s, at)
        };
        Ok(Some((t, uv, gap)))
    }

    /// Whether the curve's point half way between `t` and `t2` lies within `tol` of the
    /// surface, its foot found from half way between `uv` and `uv2`.
    pub(super) fn one_run(
        &self,
        t: f64,
        uv: Point2,
        t2: f64,
        uv2: Point2,
        budget: &mut Budget,
    ) -> Result<bool, Halt> {
        self.tick(budget)?;
        let tm = 0.5 * (t + t2);
        let um = [0.5 * (uv.x + uv2.x), 0.5 * (uv.y + uv2.y)];
        let Some(f) = self.float_foot(tm, um) else {
            return Ok(false);
        };
        Ok(self
            .surface_at(Point2::new(f[0], f[1]))
            .is_some_and(|q| (self.c.point(tm) - q).length() <= self.tol))
    }
}
