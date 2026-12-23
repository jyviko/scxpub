// Written for solidcorex. Apache-2.0.
//! The walls beside a profile vertex that turns in place on a bend's axis
//! ([`turns`](super::turns)), with how far their edges run off them (row `PF7114`).
//!
//! Such a vertex takes one place for its places in all the sections it joins, less than the
//! resolution from each. The walls stay the profile lines' own: a plane along a leg, a cone round
//! the bend. So each straight edge that ends at the vertex leaves its walls toward it, and a cone's
//! collapsed side stands off it by the small circle it turns. Each use says how far, enclosed; the
//! vertex records how far its places lie apart.
//!
//! Two things say nothing, by how they are made and not by how small they are ([`Moved`]): a plane
//! the vertex moved in (along a leg both sides of which hold its line, or square to a bend's
//! axis), and a vertex exactly on every axis it turns about ([`on_line`]), a cone's own apex.

use super::past_axis::{over, runs_off};
use super::{
    AngleAxis, AngleLine2, Arc, Arcs, Build, Curve, Curve2, Defect, EdgeId, EdgeUse, Extent1d,
    FaceId, Line2, LoopRecord, MakeError, Place, Plane, Point2, Point3, Recorded, Run, Sense,
    Surface, UseGeom, Vec2, Vec3,
};
use crate::assembly::{lift_gap, runs_off_by};
use scx_num::expansion::Expansion;
use scx_num::interval::Ivl;

/// Where a vertex that turned in place moved, by how its place was made ([`turns`](super::turns)):
/// which walls it left is read off this, not measured.
#[derive(Debug, Clone, Copy)]
pub(super) struct Moved {
    /// The direction of every axis it turns about, where they are one: it moved square to it.
    axis: Option<Vec3>,
    /// Whether it is a lone bend's foot on the axis, which the walls there pass (`Turning`).
    foot: bool,
    /// Whether it is on the plane of the leg before the turn, or of the path's cap there: it moved
    /// along the leg, or in the cap. And after the turn.
    legs: [bool; 2],
}

fn along(a: Vec3, b: Vec3) -> bool {
    a == b || a == b * -1.0
}

impl Moved {
    pub(super) fn new(axes: &[Vec3], foot: bool, legs: [bool; 2]) -> Self {
        let axis = axes
            .first()
            .copied()
            .filter(|&a| axes.iter().all(|&b| along(a, b)));
        Self {
            axis,
            foot,
            // the legs' lines meet only where the turn is in one plane
            legs: legs.map(|on| on && axis.is_some()),
        }
    }

    /// Whether it is on the plane of the leg or the cap before the turn, or `after` it.
    fn on_leg(&self, after: bool) -> bool {
        let [before, behind] = self.legs;
        if after { behind } else { before }
    }

    /// Whether it stayed on the plane a side makes along `run`, whose start it stands at, or whose
    /// end: a plane along a leg, or one square to a bend's axis.
    fn on_plane(&self, run: Run, start: bool) -> bool {
        match run {
            Run::Line => self.on_leg(start),
            Run::Arc { axis, .. } => self.foot || self.axis.is_some_and(|a| along(a, axis)),
        }
    }
}

/// Whether the profile's point `q` in the section `place` is on the line through `foot` along
/// `axis`, exactly.
pub(super) fn on_line(place: &Place, q: Point2, foot: Point3, axis: Vec3) -> bool {
    let (x, y) = (Expansion::of(q.x), Expansion::of(q.y));
    let off = |at: f64, ex: f64, ey: f64, foot: f64| {
        Expansion::difference(at, foot)
            .add(&Expansion::of(ex).mul(&x))
            .add(&Expansion::of(ey).mul(&y))
    };
    let (at, ex, ey) = (place.at, place.ex, place.ey);
    let w = [
        off(at.x, ex.x, ey.x, foot.x),
        off(at.y, ex.y, ey.y, foot.y),
        off(at.z, ex.z, ey.z, foot.z),
    ];
    let a = [axis.x, axis.y, axis.z].map(Expansion::of);
    let [wx, wy, wz] = &w;
    let [ax, ay, az] = &a;
    [(wy, az, wz, ay), (wz, ax, wx, az), (wx, ay, wy, ax)]
        .into_iter()
        .all(|(p, q, r, s)| p.mul(q).sub(&r.mul(s)).sign() == 0)
}

/// An upper bound on how far the circle the profile's point `q` in the section `place` turns on
/// about the line through `foot` along `axis` reaches from `point`: its centre's distance and its
/// radius, enclosed. Not zero where it is a circle at all.
pub(super) fn ring_reach(
    place: &Place,
    q: Point2,
    (foot, axis): (Point3, Vec3),
    point: Point3,
) -> Option<f64> {
    let v = |v: Vec3| v.map(Ivl::from);
    let (foot, a) = (foot.map(Ivl::from), v(axis));
    let w = (place.at.map(Ivl::from) - foot)
        + v(place.ex) * Ivl::from(q.x)
        + v(place.ey) * Ivl::from(q.y);
    let dot = |a: Vec3<Ivl>, b: Vec3<Ivl>| a.x * b.x + a.y * b.y + a.z * b.z;
    let size = |d: Vec3<Ivl>| (d.x.square() + d.y.square() + d.z.square()).sqrt();
    let centre = a * (dot(w, a) / dot(a, a));
    let to = point.map(Ivl::from) - foot;
    let reach = (size(w - centre) + size(to - centre)).hi;
    reach.is_finite().then_some(reach)
}

impl Build<'_, '_> {
    /// Where outer vertex `j` in section `k` moved, if it did.
    fn moved(&self, k: usize, j: usize) -> Result<Option<Moved>, MakeError> {
        let j = self.corner(0, j);
        let (k, _) = self.section(self.first_section(k, |p| self.on_axis(p, 0, j)))?;
        Ok(self.plan.turns.get(&(k, j)).and_then(|t| t.3))
    }

    /// How far `e` runs off `plane`.
    fn off_plane(&self, e: EdgeId, plane: &Plane) -> Result<Option<Recorded>, MakeError> {
        let interval = || MakeError::Defect(Defect::Interval);
        let (curve, along) = self.asm.curve(e).ok_or_else(interval)?;
        Ok(runs_off_by(
            runs_off(plane, curve, along).ok_or_else(interval)?,
        ))
    }

    /// How far the rim `e` of item `i` in section `k` runs off the path's cap there, at its `end`
    /// or its start, where a vertex of it moved off the cap.
    pub(super) fn off_cap(
        &self,
        (k, l, i): (usize, usize, usize),
        e: EdgeId,
        cap: &Plane,
        end: bool,
    ) -> Result<Option<Recorded>, MakeError> {
        // (an arc's edge there is its own circle in the cap, whatever its end moved to)
        if l != 0 || !matches!(self.asm.curve(e), Some((Curve::Line(_), _))) {
            return Ok(None);
        }
        for j in [i, i + 1] {
            if self.moved(k, j)?.is_some_and(|m| !m.on_leg(end)) {
                return self.off_plane(e, cap);
            }
        }
        Ok(None)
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
        let mut moved = [None; 4];
        for (m, (k, j)) in moved.iter_mut().zip(ends) {
            *m = self.moved(k, j)?;
        }
        if moved.iter().all(Option::is_none) || self.plan.sections.len() == 1 {
            return Ok(None);
        }
        let run = *self
            .plan
            .runs
            .get(p)
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let sides = self
            .sides
            .first()
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))?;
        match surface {
            Surface::Plane(plane) => {
                let [from_i, from_next, to_i, to_next] = {
                    let left =
                        |m: Option<Moved>, start| m.is_some_and(|m: Moved| !m.on_plane(run, start));
                    let [a, b, c, d] = moved;
                    [left(a, true), left(b, true), left(c, false), left(d, false)]
                };
                if !(from_i || from_next || to_i || to_next) {
                    return Ok(None);
                }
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
                    bounds.push(if leaves {
                        self.off_plane(e, plane)?
                    } else {
                        None
                    });
                }
                Ok(Some(self.asm.face_within(
                    surface.clone(),
                    &[uses],
                    bounds,
                    sides,
                )?))
            }
            // a lone bend's cone has its apex at the foot
            Surface::Cone(_) if moved.iter().flatten().all(|m| m.foot) => Ok(None),
            Surface::Cone(_) => self.cone_beside_turned(p, i, surface, sides),
            _ => Ok(None),
        }
    }

    /// [`Build::beside_turned`] for a cone, its pcurves written out: the generators at the two
    /// sections over the line's own heights, each edge and its generator affine at one rate, so
    /// farthest apart at an end.
    fn cone_beside_turned(
        &mut self,
        p: usize,
        i: usize,
        surface: &Surface,
        sides: [super::ShellId; 2],
    ) -> Result<Option<FaceId>, MakeError> {
        let interval = || MakeError::Defect(Defect::Interval);
        let defect = |e| MakeError::Defect(Defect::Curve(e));
        let (Surface::Cone(cone), Some(Run::Arc { angle, .. })) =
            (surface, self.plan.runs.get(p).copied())
        else {
            return Ok(None);
        };
        let (_, place) = self.section(p)?;
        let s = self.segment(0, i)?;
        let places = [s.start(), s.end()].map(|q| place.point(q));
        let on = [self.on_axis(p, 0, i), self.on_axis(p, 0, i + 1)];
        // the cone's height runs along its own axis, times its sense
        let up = cone.frame().z().as_vec() * cone.sense().sign();
        let v = places.map(|q| (q - cone.frame().origin()).dot(up));
        let arcs = Arcs::turn(1.0);
        let end_u = arcs.parameter(angle);
        let ivl = |p: Point3| p.map(Ivl::from);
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
            let line = Line2::new(
                Point2::new(u, from - rate * along.min()),
                Vec2::new(0.0, rate),
            )
            .map_err(defect)?;
            // the line as written, whose ends are not `from` and `to` to the bit
            let line = Curve2::Line(line);
            let off = lift_gap(surface, &line, curve, along).ok_or_else(interval)?;
            let geom = UseGeom::Pcurve {
                curve: line,
                interval: along,
            };
            let sense = if way == Sense::Forward {
                sense
            } else {
                sense.reversed()
            };
            let mut u = EdgeUse::new(e, sense, geom);
            u.bound = runs_off_by(off).map(Arc::new);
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
            u.bound = runs_off_by(off).map(Arc::new);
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
