// Written for solidcorex. Apache-2.0.
//! Open the vanishing ends of a wall between two cuts. The supporting
//! surfaces and the stroke stay fixed. Trim the two fans back to
//! their own vertices.
//!
//! No accuracy is raised. Each shortened end must stand within the
//! zone of its new vertex, both in space and lifted from its chart.
//! The two tips of a point contact fit in two strips of length s and
//! width 2 zones. Count both sides for the area bound.
//!
//! A contact that is the only link between two parts is no wall and stays
//! one vertex (row PF8475). An edge shared by two contacts is trimmed at
//! each of its own ends.

use super::{Kept, Side};
use crate::error::{BooleanDefect, BooleanError};
use scx_brep::{
    Draft, Drafting, EdgeId, EdgeShape, EdgeUse, Entity, Face, FaceId, Origin, RegionId, UseGeom,
    VertexId, VertexRecord,
    op::{Removal, Removed, Warning, WarningKind},
};
use scx_curve::Curve;
use scx_num::{
    budget::Stop,
    extent1d::Extent1d,
    frame::Sense,
    interval::Ivl,
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
use scx_nurbs::Approach;
use scx_surface::Surface;
use std::collections::{BTreeMap, BTreeSet};

type End = (EdgeId, usize);

#[derive(Clone, Copy)]
struct Tip {
    end: End,
    t: f64,
    rate: f64,
    direction: Vec3,
    bend: f64,
}

impl Tip {
    fn read(d: &Draft, end: End) -> Option<Self> {
        let e = d.edge(end.0)?;
        let EdgeShape::Curve { curve, interval } = e.shape()? else {
            return None;
        };
        let (t, sign, side) = if end.1 == 0 {
            (interval.min(), 1., Approach::Above)
        } else {
            (interval.max(), -1., Approach::Below)
        };
        let [a, b] = curve.jet::<2>(t, side).d;
        let rate = sign / a.length();
        let direction = a * rate;
        let bend = b.length() * rate * rate;
        (bend.is_finite() && direction.length() > 0.).then_some(Self {
            end,
            t,
            rate,
            direction,
            bend,
        })
    }
}

struct Corner {
    v: VertexId,
    p: Point3,
    axis: Vec3,
    tips: Vec<Tip>,
}

impl Corner {
    fn read(d: &Draft, v: VertexId, ends: &[End]) -> Option<Self> {
        let tips = ends
            .iter()
            .map(|&end| Tip::read(d, end))
            .collect::<Option<Vec<_>>>()?;
        let axis = tips.iter().find(|t| t.bend == 0.).map(|t| t.direction)?;
        Some(Self {
            v,
            p: d.vertex(v)?.point(),
            axis,
            tips,
        })
    }
}

struct Cut {
    end: End,
    t: f64,
    side: usize,
}

struct Opening {
    v: VertexId,
    points: [Point3; 2],
    cuts: Vec<Cut>,
}

impl Corner {
    // A distance along the common tangent. Taylor's remainder over each
    // trimmed span, including its initial position and tangent error, must
    // fit inside the existing resolution. Two opposite ends use the same
    // distance even when the curvatures at the caps differ.
    fn trim(&self, d: &Draft, s: f64, zone: f64) -> Option<Opening> {
        let points = [self.p + self.axis * s, self.p - self.axis * s];
        let mut cuts = Vec::new();
        for tip in &self.tips {
            let e = d.edge(tip.end.0)?;
            let EdgeShape::Curve { curve, interval } = e.shape()? else {
                return None;
            };
            let cosine = tip.direction.dot(self.axis);
            let side = usize::from(cosine < 0.);
            let target = *points.get(side)?;
            // A scaled vertex can stand well along the tangent from
            // the analytic rim. Measure each run from its own curve,
            // not from that vertex. The linear part's transverse miss
            // is bounded by its two end misses (convexity).
            let start = curve.point(tip.t);
            let from = start - self.p;
            let along = from.dot(self.axis);
            let shift = target - start;
            let run = tip.direction.dot(shift);
            if !(run > 0. && along.abs() < s) {
                return None;
            }
            let dt = tip.rate * run;
            let t = tip.t + dt;
            if !(t > interval.min() && t < interval.max()) {
                return None;
            }
            let whole = Ivl::new(t.min(tip.t), t.max(tip.t));
            let a = curve.enclose_derivs_over::<2>(whole).d[1].norm().hi;
            let miss = (from - self.axis * along)
                .length()
                .max((tip.direction * run - shift).length());
            let error = miss + 0.5 * a * dt * dt;
            if !(error < zone
                && scx_surface::vertex_curve_gap(target, curve, t)
                    .ok()?
                    .upper()
                    < zone)
            {
                return None;
            }
            for fin in e.fins() {
                let face = d.face(fin.face)?;
                let u = face
                    .uses()
                    .find(|u| u.record().edge == tip.end.0 && u.sense() == fin.sense)?;
                let lifted = face.surface().point(profile(u.record(), t)?);
                if (lifted - target).length() >= zone {
                    return None;
                }
            }
            cuts.push(Cut {
                end: tip.end,
                t,
                side,
            });
        }
        Some(Opening {
            v: self.v,
            points,
            cuts,
        })
    }
}

fn end(u: &EdgeUse, after: bool) -> End {
    (u.edge, usize::from(after == (u.sense == Sense::Forward)))
}

fn around(d: &Draft, f: FaceId, e: EdgeId, sense: Sense) -> Option<[&EdgeUse; 2]> {
    for l in &d.face(f)?.record().loops {
        let us = &l.uses;
        if let Some(i) = us.iter().position(|u| u.edge == e && u.sense == sense) {
            let prev = us.get((i + us.len() - 1) % us.len())?;
            let next = us.get((i + 1) % us.len())?;
            return Some([prev, next]);
        }
    }
    None
}

impl Opening {
    fn cut(&self, end: End) -> Option<&Cut> {
        self.cuts.iter().find(|c| c.end == end)
    }
    // Each surviving corner has its own closed fan, read from consecutive
    // uses, including both ends of a single circular edge.
    fn connected(&self, d: &Draft) -> Option<()> {
        for c in &self.cuts {
            let edge = d.edge(c.end.0)?;
            if edge.fins().len() != 2 {
                return None;
            }
            for fin in edge.fins() {
                let [before, after] = around(d, fin.face, c.end.0, fin.sense)?;
                let neighbor = if (c.end.1 == 0) == (fin.sense == Sense::Forward) {
                    end(before, true)
                } else {
                    end(after, false)
                };
                if self.cut(neighbor)?.side != c.side {
                    return None;
                }
            }
        }
        Some(())
    }
    fn apply(&self, d: &mut Draft) -> Option<()> {
        let [p, q] = self.points;
        // Both points are new. The old vertex may have a wider reach
        // carried through a scale. All incident ends have just been
        // bounded against the document zone at the new parameters.
        *d.vertex_mut(self.v)? = VertexRecord::new(p);
        let next = d.add_vertex(VertexRecord::new(q)).ok()?;
        d.derive(next, Origin::Vertex(self.v)).ok()?;
        let ids = [self.v, next];
        for c in &self.cuts {
            let (id, i) = c.end;
            let e = d.edge_mut(id)?;
            let EdgeShape::Curve { interval, .. } = &mut e.shape else {
                return None;
            };
            *interval = if i == 0 {
                Extent1d::new(c.t, interval.max())
            } else {
                Extent1d::new(interval.min(), c.t)
            }?;
            *e.ends.get_mut(i)? = *ids.get(c.side)?;
            let range = *interval;
            let fs = d
                .edge(id)?
                .fins()
                .map(|fin| fin.face)
                .collect::<BTreeSet<_>>();
            for f in fs {
                for u in d.face_mut(f)?.loops.iter_mut().flat_map(|l| &mut l.uses) {
                    if u.edge == id
                        && let UseGeom::Pcurve { interval, .. } = &mut u.geom
                    {
                        *interval = range;
                    }
                }
            }
        }
        Some(())
    }
}

/// How far along the common tangent the ends are taken back: where the most curved one has left
/// it by half the zone. `None` for straight ends alone, or a bend the zone does not resolve.
fn extent(c: &Corner, zone: f64) -> Option<f64> {
    let k = c.tips.iter().map(|t| t.bend).fold(0., f64::max);
    let s = scx_num::vector3d::sqrt(zone / k);
    (s.is_finite() && s > zone).then_some(s)
}

fn record(d: &mut Draft, w: &mut Vec<Warning>, v: VertexId, area: f64, zone: f64) {
    let how = Removal::Opened;
    d.note_removed(Removed {
        how,
        area,
        bound: area * zone,
    });
    w.push(Warning {
        entity: Entity::Vertex(v),
        kind: WarningKind::FeatureRemoved { how },
    });
}

fn point(d: &Draft, v: VertexId, ends: &[End], zone: f64) -> Option<(Opening, f64)> {
    if ends.len() != 6 {
        return None;
    }
    let c = Corner::read(d, v, ends)?;
    let mut straight = 0;
    for &(id, _) in ends {
        match d.edge(id)?.shape()? {
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } => straight += 1,
            EdgeShape::Curve {
                curve:
                    Curve::Circle(_) | Curve::Hyperbola(_) | Curve::Ellipse(_) | Curve::Parabola(_),
                ..
            } => {}
            _ => return None,
        }
    }
    if straight != 2 {
        return None;
    }
    let s = extent(&c, zone)?;
    let o = c.trim(d, s, zone)?;
    if o.cuts.iter().filter(|x| x.side == 0).count() != 3 {
        return None;
    }
    o.connected(d)?;
    Some((o, 8. * s * zone))
}

fn profile(u: &EdgeUse, t: f64) -> Option<Point2> {
    let UseGeom::Pcurve { curve, .. } = &u.geom else {
        return None;
    };
    Some(curve.point(t))
}

/// Whether the two fans of `o` are the two thin ends of one body's material, which taking each
/// back thins no further than the resolution: at each straight edge two planes meet, and the
/// end's third edge leaves each of them to its material side. Two hollows that meet at a point
/// inside material are the same edges with the sides the other way round, and stay.
fn narrows(d: &Draft, o: &Opening) -> Option<bool> {
    for side in 0..2 {
        let own: Vec<&Cut> = o.cuts.iter().filter(|c| c.side == side).collect();
        let ridge = own.iter().find(|c| {
            d.edge(c.end.0).is_some_and(|e| {
                matches!(
                    e.shape(),
                    Some(EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    })
                )
            })
        })?;
        for fin in d.edge(ridge.end.0)?.fins() {
            let face = d.face(fin.face)?;
            let Surface::Plane(plane) = face.surface() else {
                return Some(false);
            };
            let out = match solids(d, face)? {
                [None, Some(_)] => plane.frame().z().as_vec(),
                [Some(_), None] => -plane.frame().z().as_vec(),
                _ => return Some(false),
            };
            let third = own.iter().find(|c| {
                d.edge(c.end.0)
                    .is_some_and(|e| e.fins().all(|f| f.face != fin.face))
            })?;
            let EdgeShape::Curve { curve, .. } = d.edge(third.end.0)?.shape()? else {
                return None;
            };
            if (curve.point(third.t) - plane.frame().origin()).dot(out) >= 0. {
                return Some(false);
            }
        }
    }
    Some(true)
}

/// The solid region on each side of `face`, its front and its back; a void side has none.
fn solids(d: &Draft, face: Face<'_, Drafting<'_>>) -> Option<[Option<RegionId>; 2]> {
    let [front, back] = face
        .record()
        .sides
        .map(|s| d.region(d.shell(s)?.record().region));
    Some([front?, back?].map(|r| r.is_solid().then(|| r.id())))
}

/// Whether the two fans of `o` belong to one piece of material without the contact: their faces
/// are joined across edges of two fins, or bound one solid region as two shells. A contact that
/// alone holds two parts together is their link, and stays as it is (ruling B of `PF3057`, which
/// [`crate::mouth::sole_links`] reads for a line). Every contact at a point, and every edge of
/// four fins, is left out at once, so two that only together hold the parts both stay.
// perf: one pass over the edges, only for a contact that is otherwise opened.
fn linked(d: &Draft, o: &Opening) -> Option<bool> {
    let of = |side: usize| {
        let c = o.cuts.iter().find(|c| c.side == side)?;
        d.face(d.edge(c.end.0)?.fins().next()?.face)
    };
    let (one, two) = (of(0)?, of(1)?);
    let mut parts = crate::classify::Joins::new(d.faces().map(Face::id));
    for e in d.edges() {
        if let [f, g] = e.fins().map(|x| x.face).collect::<Vec<_>>()[..] {
            parts.join(f, g);
        }
    }
    if parts.root(one.id()) == parts.root(two.id()) {
        return Some(true);
    }
    let (own, other) = (solids(d, one)?, solids(d, two)?);
    Some(own.iter().flatten().any(|r| other.contains(&Some(*r))))
}

/// Opens each vertex where the cut left two thin ends of one body meeting at a point: six edge
/// ends, on pieces of both operands, whichever of them has the plane.
pub(super) fn open(
    d: &mut Draft,
    kept: &BTreeMap<FaceId, Kept>,
    zone: f64,
    w: &mut Vec<Warning>,
    stop: &Stop,
) -> Result<(), BooleanError> {
    // perf: one pass over the edges and one sort, on every cut that leaves a plain solid.
    let mut ends: Vec<(VertexId, End)> = Vec::new();
    for e in d.edges() {
        let [a, b] = e.ends();
        ends.extend([(a, (e.id(), 0)), (b, (e.id(), 1))]);
    }
    ends.sort_unstable();
    let mut found = Vec::new();
    for at in ends.chunk_by(|a, b| a.0 == b.0) {
        let [(v, _), _, _, _, _, _] = at else {
            continue;
        };
        stop.check()?;
        let es: Vec<End> = at.iter().map(|&(_, e)| e).collect();
        let on = |side: Side| {
            es.iter()
                .filter_map(|&(e, _)| d.edge(e))
                .flat_map(|e| e.fins().map(|f| f.face))
                .any(|f| kept.get(&f).is_some_and(|k| k.side == side))
        };
        if on(Side::A)
            && on(Side::B)
            && let Some((o, area)) = point(d, *v, &es, zone)
            && narrows(d, &o) == Some(true)
            && linked(d, &o) == Some(true)
        {
            found.push((o, area));
        }
    }
    for (o, area) in found {
        o.apply(d)
            .ok_or(BooleanError::Defect(BooleanDefect::Build))?;
        record(d, w, o.v, area, zone);
    }
    Ok(())
}
