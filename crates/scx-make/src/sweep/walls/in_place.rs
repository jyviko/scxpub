// Written for solidcorex. Apache-2.0.
//! The walls beside a profile vertex that turns in place on a bend's axis
//! ([`turns`](super::turns)), with how far their edges run off them (row `PF7114`).
//!
//! Such a vertex takes one place for its places in all the sections it joins, less than the
//! resolution from each. The walls stay the profile lines' own: a plane along a leg, a cone round
//! the bend. So each straight edge that ends at the vertex leaves its walls toward it, and a cone's
//! collapsed side stands off it by the small circle it turns. Each use says how far, enclosed; the
//! vertex records how far its places lie apart. An edge that stays on its wall to the rounding of
//! its coordinates (a side square to the axis) says nothing.

use super::past_axis::{over, reach_of, runs_off};
use super::{
    AngleAxis, AngleLine2, Arc, Arcs, Build, Curve2, Defect, EdgeId, EdgeUse, Extent1d, FaceId,
    Line2, LoopRecord, MakeError, Point2, Point3, Run, Sense, Surface, UseGeom, Vec2, gamma,
};
use scx_num::interval::Ivl;

/// Whether `off` is more than the rounding of places as far out as `scale`, so a real gap.
pub(super) fn real(off: f64, scale: f64) -> bool {
    off.is_nan() || off > gamma(64) * scale
}

/// `off` as a use's reach, where it is a gap at all ([`real`]).
fn said(off: f64, scale: f64) -> Option<Arc<super::Recorded>> {
    if real(off, scale) {
        reach_of(off).map(Arc::new)
    } else {
        None
    }
}

fn far_out(p: Point3) -> f64 {
    (p - Point3::ORIGIN).length()
}

impl Build<'_, '_> {
    /// Whether outer vertex `j` in section `k` is one place for places apart.
    fn moved(&self, k: usize, j: usize) -> Result<bool, MakeError> {
        let j = self.corner(0, j);
        let (k, _) = self.section(self.first_section(k, |p| self.on_axis(p, 0, j)))?;
        let turn = self.plan.turns.get(&(k, j));
        Ok(turn.is_some_and(|(_, _, removed)| removed.is_some()))
    }

    /// The wall of outer line `i` along piece `p` on `surface`, its uses with their reaches, where
    /// an end of it turns in place on a plane or a cone; else `None`.
    pub(super) fn beside_turned(
        &mut self,
        p: usize,
        i: usize,
        surface: &Surface,
    ) -> Result<Option<FaceId>, MakeError> {
        let ends = [(p, i), (p, i + 1), (p + 1, i), (p + 1, i + 1)];
        let mut moved = [false; 4];
        for (m, (k, j)) in moved.iter_mut().zip(ends) {
            *m = self.moved(k, j)?;
        }
        let [from_i, from_next, to_i, to_next] = moved;
        if !moved.contains(&true) || self.plan.sections.len() == 1 {
            return Ok(None);
        }
        let sides = self
            .sides
            .first()
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))?;
        match surface {
            Surface::Plane(plane) => {
                let mut uses = vec![self.rim(p, 0, i)?];
                let mut leaves = vec![from_i || from_next];
                if !self.on_axis(p, 0, i + 1) {
                    uses.push(self.rail(p, 0, i + 1)?);
                    leaves.push(from_next || to_next);
                }
                let (back, sense) = self.rim(p + 1, 0, i)?;
                uses.push((back, sense.reversed()));
                leaves.push(to_i || to_next);
                if !self.on_axis(p, 0, i) {
                    let (down, sense) = self.rail(p, 0, i)?;
                    uses.push((down, sense.reversed()));
                    leaves.push(from_i || to_i);
                }
                let mut bounds = Vec::with_capacity(uses.len());
                for (&(e, _), leaves) in uses.iter().zip(leaves) {
                    if !leaves {
                        bounds.push(None);
                        continue;
                    }
                    let (curve, along) = self
                        .asm
                        .curve(e)
                        .ok_or(MakeError::Defect(Defect::Interval))?;
                    let off =
                        runs_off(plane, curve, along).ok_or(MakeError::Defect(Defect::Interval))?;
                    let mut scale = far_out(plane.frame().origin())
                        + far_out(curve.point(along.min())).max(far_out(curve.point(along.max())));
                    if let super::Curve::Circle(c) = curve {
                        scale += far_out(c.frame().origin()) + c.radius().mm();
                    }
                    bounds.push(said(off, scale));
                }
                Ok(Some(self.asm.face_within(
                    surface.clone(),
                    &uses,
                    bounds,
                    sides,
                )?))
            }
            Surface::Cone(_) => self.cone_beside_turned(p, i, surface, sides),
            _ => Ok(None),
        }
    }

    /// [`Build::beside_turned`] for a cone, its pcurves written out: the generators at the two
    /// sections over the line's own heights, each edge and its generator affine at one rate, so
    /// farthest apart at an end. `None` for a vertex on the axis itself: the cone's own apex.
    fn cone_beside_turned(
        &mut self,
        p: usize,
        i: usize,
        surface: &Surface,
        sides: [super::ShellId; 2],
    ) -> Result<Option<FaceId>, MakeError> {
        let interval = || MakeError::Defect(Defect::Interval);
        let defect = |e| MakeError::Defect(Defect::Curve(e));
        let (
            Surface::Cone(cone),
            Some(Run::Arc {
                foot, axis, angle, ..
            }),
        ) = (surface, self.plan.runs.get(p).copied())
        else {
            return Ok(None);
        };
        let (_, place) = self.section(p)?;
        let s = self.segment(0, i)?;
        let places = [s.start(), s.end()].map(|q| place.point(q));
        let on = [self.on_axis(p, 0, i), self.on_axis(p, 0, i + 1)];
        for (j, _) in on.iter().enumerate().filter(|(_, on)| **on) {
            let v = self.vertex(p, 0, i + j)?;
            let w = self.asm.point(v)? - foot;
            let scale = (foot - Point3::ORIGIN).length() + w.length();
            if (w - axis * w.dot(axis)).length() <= gamma(32) * scale {
                return Ok(None);
            }
        }
        // the cone's height runs along its own axis, times its sense
        let up = cone.frame().z().as_vec() * cone.sense().sign();
        let v = places.map(|q| (q - cone.frame().origin()).dot(up));
        let arcs = Arcs::turn(1.0);
        let end_u = arcs.parameter(angle);
        let ivl = |p: Point3| p.map(Ivl::from);
        // (the cone's places are read from its frame's origin along its height)
        let size = far_out(cone.frame().origin())
            + v.iter().fold(0.0_f64, |m, v| m.max(v.abs()))
            + places.iter().fold(0.0_f64, |m, &p| m.max(far_out(p)));
        let gap = |a: Point3<Ivl>, b: Point3<Ivl>| {
            let d = b - a;
            let gap = (d.x.square() + d.y.square() + d.z.square()).sqrt().hi;
            gap.is_finite().then_some(gap)
        };
        // the rim in the section at `u`
        let rim = |build: &mut Self, k: usize, u: f64, way: Sense| {
            let (e, sense) = build.rim(k, 0, i)?;
            let [from, to] = if sense == Sense::Forward {
                v
            } else {
                [v[1], v[0]]
            };
            let (curve, along) = build.asm.curve(e).ok_or_else(interval)?;
            let rate = (to - from) / (along.max() - along.min());
            let mut off = 0.0_f64;
            for (t, v) in [(along.min(), from), (along.max(), to)] {
                let wall = over(surface, (u, u), v).ok_or_else(interval)?;
                off = off.max(gap(curve.enclose_over(t, t), wall).ok_or_else(interval)?);
            }
            let line = Line2::new(
                Point2::new(u, from - rate * along.min()),
                Vec2::new(0.0, rate),
            )
            .map_err(defect)?;
            let geom = UseGeom::Pcurve {
                curve: Curve2::Line(line),
                interval: along,
            };
            let sense = if way == Sense::Forward {
                sense
            } else {
                sense.reversed()
            };
            let mut u = EdgeUse::new(e, sense, geom);
            u.bound = said(off, size);
            Ok::<_, MakeError>(u)
        };
        let bottom = rim(self, p, 0.0, Sense::Forward)?;
        let top = rim(self, p + 1, end_u, Sense::Reversed)?;
        let side = |build: &mut Self, j: usize, way: Sense| {
            let v = *v.get(j).ok_or_else(interval)?;
            if on.get(j) != Some(&true) {
                let (e, sense) = build.rail(p, 0, i + j)?;
                let line = AngleLine2::new(arcs, AngleAxis::U, 0.0, Sense::Forward, v, 0.0)
                    .map_err(defect)?;
                let geom = UseGeom::Pcurve {
                    curve: Curve2::AngleLine(line),
                    interval: Extent1d::new(0.0, angle).ok_or_else(interval)?,
                };
                let sense = if way == Sense::Forward {
                    sense
                } else {
                    sense.reversed()
                };
                return Ok::<_, MakeError>(EdgeUse::new(e, sense, geom));
            }
            let at = build.vertex(p, 0, i + j)?;
            let e: EdgeId = build.asm.collapsed(at)?;
            let (from, d) = match way {
                Sense::Forward => (0.0, end_u),
                Sense::Reversed => (end_u, -end_u),
            };
            // the whole circle the wall closes on, against the vertex
            let ring = over(surface, (0.0, end_u), v).ok_or_else(interval)?;
            let off = gap(ivl(build.asm.point(at)?), ring).ok_or_else(interval)?;
            let line = Line2::new(Point2::new(from, v), Vec2::new(d, 0.0)).map_err(defect)?;
            let geom = UseGeom::Pcurve {
                curve: Curve2::Line(line),
                interval: Extent1d::new(0.0, 1.0).ok_or_else(interval)?,
            };
            let mut u = EdgeUse::new(e, Sense::Forward, geom);
            u.bound = said(off, size);
            Ok(u)
        };
        let end = side(self, 1, Sense::Forward)?;
        let start = side(self, 0, Sense::Reversed)?;
        let uses = vec![bottom, end, top, start];
        self.asm
            .face_records_between(surface.clone(), vec![LoopRecord::new(uses)], sides)
            .map(Some)
    }
}
