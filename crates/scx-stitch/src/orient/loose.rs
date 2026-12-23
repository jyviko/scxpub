// Written for solidcorex. Apache-2.0.
//! Lone vertices and wires against a space about to be made material (row PF6547): one in the
//! space, or one that may touch or cross its faces, leaves the space unfilled.
//!
//! A lone vertex is one point, classified against the space ([`classify_point`]). A wire is
//! that at an end, and every part of its curve proved clear of the space's faces: a wire with
//! both ends outside may cross the space between them. A part is enclosed in a ball, clear of a
//! face where a certified lower bound of the centre's distance from it is more than the ball's
//! radius and both records; a straight part is clear of a plane face too where both its ends
//! lie past one side of the face's rectangle. A part not clear is halved. Nothing is sampled:
//! what is not proved is [`NestingPending::Touching`].

use scx_bodyq::{BodyqError, PointClass, classify_point};
use scx_brep::need::reach;
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, Face, Finished, RegionId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::interval::{Ivl, round_up};
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{lost, not_solid};
use crate::error::{NestingPending, SolidFault, StitchError, StitchUnsupported};
use crate::stitch::Build;

/// The most parts one wire is cut into against one space: a limit on the work, past which the
/// wire is not proved clear.
const MAX_PARTS: usize = 4096;

/// A piece of the outside with no face.
#[derive(Clone, Copy)]
pub(super) enum Loose {
    /// A lone vertex.
    Vertex(VertexId),
    /// A wire edge.
    Wire(EdgeId),
}

impl Loose {
    /// The lone vertices and wires of `body`'s outside.
    pub(super) fn of(body: &Brep) -> Vec<Self> {
        let mut out = Vec::new();
        for s in body.shells() {
            let rec = s.record();
            if rec.region == RegionId::OUTSIDE {
                out.extend(rec.lone_vertices.iter().map(|&v| Self::Vertex(v)));
                out.extend(rec.wires.iter().map(|&e| Self::Wire(e)));
            }
        }
        out
    }

    /// Its box in `body`, grown by its record.
    pub(super) fn bounding_box(self, body: &Brep) -> Option<Extent3d> {
        match self {
            Self::Vertex(v) => body.vertex(v)?.bounding_box(),
            Self::Wire(e) => body.edge(e)?.bounding_box(),
        }
    }
}

/// Whether the vertex `v` of `body` is in the solid `region` of `alone`; `None` where it is on
/// the boundary, or its record is wide enough to reach it: such a point tells no side.
pub(super) fn side_of(
    alone: &Brep,
    region: RegionId,
    body: &Brep,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, BodyqError> {
    let Some(v) = body.vertex(v) else {
        return Ok(None);
    };
    let res = body.resolution();
    let PointClass::In(r) = classify_point(alone, v.point(), budget, stop)? else {
        return Ok(None);
    };
    // the classifier leaves the zone about a face to `On`, a wider record is read here
    let by = reach(v.accuracy(), res);
    if by > res.zone().mm() {
        let at = Part {
            centre: v.point(),
            radius: 0.0,
            ends: None,
        };
        if !at.clear(alone, by, res, budget)? {
            return Ok(None);
        }
    }
    Ok(Some(r == region))
}

/// What holds a part of a wire, or a lone vertex.
struct Part {
    /// The centre and radius of a ball that holds it.
    centre: Point3,
    radius: f64,
    /// The ends of a straight part.
    ends: Option<[Point3; 2]>,
}

impl Part {
    /// `curve` over `[a, b]`; `None` where no finite ball is known.
    fn of(curve: &Curve, a: f64, b: f64) -> Option<Self> {
        let e = curve.enclose_over(a, b);
        let bx = Extent3d::from_corners(
            Point3::new(e.x.lo, e.y.lo, e.z.lo),
            Point3::new(e.x.hi, e.y.hi, e.z.hi),
        )?;
        let centre = Point3::new(e.x.mid(), e.y.mid(), e.z.mid());
        let radius = round_up(bx.max_distance_to_point(centre));
        radius.is_finite().then(|| Self {
            centre,
            radius,
            ends: matches!(curve, Curve::Line(_)).then(|| [curve.point(a), curve.point(b)]),
        })
    }

    /// Whether every face of `alone` is proved more than `by` from the part, past its own
    /// record.
    fn clear(
        &self,
        alone: &Brep,
        by: f64,
        res: Resolution,
        budget: &mut Budget,
    ) -> Result<bool, BodyqError> {
        for f in alone.faces() {
            budget.charge(1)?;
            if !self.clear_of(f, by, res) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    fn clear_of(&self, f: Face<'_, Finished>, by: f64, res: Resolution) -> bool {
        let (p, ball) = (self.centre, self.radius + by);
        // the box is grown by the face's records already
        if f.bounding_box()
            .is_some_and(|b| b.min_distance_to_point(p) > round_up(ball))
        {
            return true;
        }
        let zone = res.zone().mm();
        let own = f.rim_accuracy().map_or(zone, |a| a.length().mm().max(zone));
        let uv = f.uv_box();
        let surface = f.surface();
        let want = round_up(ball + own);
        if surface
            .distance_floor(p, uv.as_ref(), want)
            .is_some_and(|d| d > want)
        {
            return true;
        }
        let (Surface::Plane(s), Some(uv)) = (surface, uv) else {
            return false;
        };
        beside(s.frame(), &uv, &[p], want)
            || self
                .ends
                .is_some_and(|e| beside(s.frame(), &uv, &e, round_up(by + own)))
    }
}

/// Whether `points` all lie more than `by` past one side of the rectangle `uv` of the plane
/// `f`, the plane's two sides among them: whatever is straight between them is then more than
/// `by` from it. In intervals; the frame's axes are square and of unit length to rounding, far
/// within the zone that is in `by`.
fn beside(f: &Frame, uv: &Extent2d, points: &[Point3], by: f64) -> bool {
    let o = f.origin();
    let past = |axis: Vec3, lo: f64, hi: f64| {
        let along = |p: &Point3| {
            [(p.x, o.x, axis.x), (p.y, o.y, axis.y), (p.z, o.z, axis.z)]
                .map(|(a, b, n)| (Ivl::from(a) - Ivl::from(b)) * Ivl::from(n))
                .into_iter()
                .fold(Ivl::from(0.0), |s, x| s + x)
        };
        points.iter().all(|p| (Ivl::from(lo) - along(p)).lo > by)
            || points.iter().all(|p| (along(p) - Ivl::from(hi)).lo > by)
    };
    past(*f.x(), uv.min().x, uv.max().x)
        || past(*f.y(), uv.min().y, uv.max().y)
        || past(f.z().as_vec(), 0.0, 0.0)
}

/// Whether `curve` over `range` is proved more than `by` from every face of `alone`.
fn runs_clear(
    alone: &Brep,
    curve: &Curve,
    range: Extent1d,
    by: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let mut parts = vec![(range.min(), range.max())];
    for _ in 0..MAX_PARTS {
        let Some((a, b)) = parts.pop() else {
            return Ok(true);
        };
        stop.check()?;
        let held = Part::of(curve, a, b);
        if let Some(part) = &held
            && part.clear(alone, by, res, budget)?
        {
            continue;
        }
        let m = 0.5 * (a + b);
        // no longer than its own record: halving it proves nothing more
        if held.is_some_and(|p| p.radius <= by) || !(a < m && m < b) {
            return Ok(false);
        }
        parts.push((m, b));
        parts.push((a, m));
    }
    Ok(parts.is_empty())
}

impl Build<'_> {
    /// Refuses a draft with a wire or a lone vertex, which is no part of a solid.
    pub(crate) fn nothing_loose(&self) -> Result<(), StitchError> {
        for s in self.draft.shells() {
            let rec = s.record();
            let (x, why) = if let Some(&e) = rec.wires.first() {
                (Loose::Wire(e), SolidFault::Wire)
            } else if let Some(&v) = rec.lone_vertices.first() {
                (Loose::Vertex(v), SolidFault::LoneVertex)
            } else {
                continue;
            };
            let (operand, at) = self.name_loose(x);
            return Err(not_solid(operand, at, why));
        }
        Ok(())
    }

    /// Refuses where `x` of `body` lies in the solid `region` of `alone`, or is not proved
    /// clear of it.
    pub(super) fn keeps_out(
        &self,
        alone: &Brep,
        region: RegionId,
        body: &Brep,
        x: Loose,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), StitchError> {
        let v = match x {
            Loose::Vertex(v) => v,
            Loose::Wire(e) => body.edge(e).ok_or_else(lost)?.geometry().ends[0],
        };
        let side = side_of(alone, region, body, v, budget, stop)
            .map_err(|e| self.nesting_error(e, self.name_loose(x), v))?;
        match side {
            Some(true) => return Err(self.loose_pending(x, NestingPending::Buried)),
            None => return Err(self.loose_pending(x, NestingPending::Touching)),
            Some(false) => {}
        }
        let Loose::Wire(e) = x else { return Ok(()) };
        let edge = body.edge(e).ok_or_else(lost)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(());
        };
        let res = body.resolution();
        let by = reach(edge.geometry().accuracy.as_deref(), res);
        if runs_clear(alone, curve, *interval, by, res, budget, stop)
            .map_err(|e| self.nesting_error(e, self.name_loose(x), v))?
        {
            Ok(())
        } else {
            Err(self.loose_pending(x, NestingPending::Touching))
        }
    }

    /// `x` as it was given.
    fn name_loose(&self, x: Loose) -> (scx_brep::Operand, Entity) {
        match x {
            Loose::Vertex(v) => {
                let (operand, v) = self.name_vertex(v);
                (operand, Entity::Vertex(v))
            }
            Loose::Wire(e) => {
                let (operand, e) = self.name_edge(e);
                (operand, Entity::Edge(e))
            }
        }
    }

    pub(super) fn loose_pending(&self, x: Loose, why: NestingPending) -> StitchError {
        let (operand, at) = self.name_loose(x);
        StitchError::Unsupported(StitchUnsupported::Nesting { operand, at, why })
    }
}
