// Written for solidcorex. Apache-2.0.
//! Open the vanishing ends of a wall between two cuts. The supporting
//! surfaces and the stroke stay fixed. Trim the two fans back to
//! their own vertices.
//!
//! The contact is read over the whole coincidence (row PF8475): a plane up to
//! the zone off it meets the rim twice, or not at all, and the build has
//! made one vertex of that. Past it the ends are taken back to where they
//! meet and on until the most curved one has turned by half the zone; short of it by
//! that turn alone. A new vertex stands midway between its ends and
//! records how far they are where that is past the zone, always less than the
//! one vertex held. The trimmed ends lie within `width` of the straight
//! one: two strips of length s and that width, both sides counted, bound the area.
//!
//! A contact that is the only link between two parts is no wall and stays
//! one vertex (row PF8475). An edge shared by two contacts is trimmed at
//! each of its own ends.

use super::{Kept, Side};
use crate::error::{BooleanDefect, BooleanError};
use crate::imprint::EndsRaised;
use scx_brep::{
    Draft, Drafting, EdgeId, EdgeShape, EdgeUse, Entity, Face, FaceId, Origin, RegionId, UseGeom,
    VertexId, VertexRecord,
    op::{Removal, Removed, Warning, WarningKind},
};
use scx_curve::Curve;
use scx_num::{
    budget::Stop,
    cert::{Basis, Recorded},
    certified::gamma,
    extent1d::Extent1d,
    frame::Sense,
    interval::Ivl,
    units::{Accuracy, Length},
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
use scx_nurbs::Approach;
use scx_surface::Surface;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

type End = (EdgeId, usize);

#[derive(Clone, Copy)]
struct Tip {
    end: End,
    t: f64,
    rate: f64,
    direction: Vec3,
    bend: f64,
    turn: Vec3,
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
        let turn = b * (rate * rate);
        let bend = turn.length();
        (bend.is_finite() && direction.length() > 0.).then_some(Self {
            end,
            t,
            rate,
            direction,
            bend,
            turn,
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
    /// Each new vertex, with the farthest its ends or their lifts stand from it.
    points: [(Point3, f64); 2],
    cuts: Vec<Cut>,
    /// The farthest a trimmed span stands from the straight edge beside it.
    width: f64,
}

/// An end as the opening reads it: its side of the contact, how far along the tangent it
/// already starts, and its place, slope and bend across the tangent there.
struct Reach {
    side: usize,
    along: f64,
    across: Vec3,
    slope: Vec3,
    bend: Vec3,
}

impl Corner {
    fn across(&self, x: Vec3) -> Vec3 {
        x - self.axis * x.dot(self.axis)
    }

    fn reach(&self, d: &Draft, tip: &Tip) -> Option<Reach> {
        let e = d.edge(tip.end.0)?;
        let EdgeShape::Curve { curve, .. } = e.shape()? else {
            return None;
        };
        let cosine = tip.direction.dot(self.axis);
        let side = usize::from(cosine < 0.);
        let from = curve.point(tip.t) - self.p;
        Some(Reach {
            side,
            along: from.dot(self.axis) * cosine.signum(),
            across: self.across(from),
            slope: self.across(tip.direction) * (1. / cosine.abs()),
            bend: self.across(tip.turn),
        })
    }

    /// How far along the common tangent the ends are taken back. The curved ends leave the straight
    /// one as `w + b s^2 / 2`; where the plane is past the rim they come back to it at one `s`,
    /// the crossing itself, and there the opening takes nothing away. From there (from the
    /// contact where they do not come back) it goes on until the most curved one has turned
    /// by half the zone. `None` for straight ends alone, or a bend the zone does not resolve.
    fn extent(&self, ends: &[Reach], zone: f64) -> Option<f64> {
        let (mut crossing, mut k) = (0.0_f64, 0.0_f64);
        for (tip, r) in self.tips.iter().zip(ends) {
            if tip.bend == 0. {
                continue;
            }
            let straight = self
                .tips
                .iter()
                .zip(ends)
                .find(|(t, x)| t.bend == 0. && x.side == r.side)?
                .1;
            let b = r.bend.length();
            // where it would stand at the contact, read back along its own bend
            let w =
                r.across - straight.across - r.slope * r.along + r.bend * (0.5 * r.along * r.along);
            crossing = crossing.max(-2. * w.dot(r.bend) / (b * b));
            k = k.max(b);
        }
        let s = scx_num::vector3d::sqrt(crossing + zone / k);
        (s.is_finite() && s > zone).then_some(s)
    }

    /// The ends taken back to `s` along the common tangent, the same distance on both sides even when
    /// the curvatures there differ. Each trimmed span is held to the straight end beside it by its
    /// quadratic's control points and the third derivative's remainder.
    fn trim(&self, d: &Draft, ends: &[Reach], s: f64, zone: f64) -> Option<Opening> {
        let mut cuts = Vec::new();
        let mut at: [Vec<Point3>; 2] = [Vec::new(), Vec::new()];
        let mut width = 0.0_f64;
        for (tip, r) in self.tips.iter().zip(ends) {
            let e = d.edge(tip.end.0)?;
            let EdgeShape::Curve { curve, interval } = e.shape()? else {
                return None;
            };
            let run = (s - r.along) / tip.direction.dot(self.axis).abs();
            if run.is_nan() || run <= 0. {
                return None;
            }
            let dt = tip.rate * run;
            let t = tip.t + dt;
            if !(t > interval.min() && t < interval.max()) {
                return None;
            }
            let straight = self
                .tips
                .iter()
                .zip(ends)
                .find(|(x, y)| x.bend == 0. && y.side == r.side)?
                .1
                .across;
            let whole = Ivl::new(t.min(tip.t), t.max(tip.t));
            let third = curve.enclose_derivs_over::<3>(whole).d[2].norm().hi;
            let last = curve.point(t);
            let hull = [
                r.across,
                r.across + r.slope * (0.5 * (s - r.along)),
                self.across(last - self.p),
            ];
            let far = hull
                .iter()
                .map(|&x| (x - straight).length())
                .fold(0., f64::max);
            width = width.max(far + third * (dt * dt * dt).abs() / 3.);
            at.get_mut(r.side)?.push(last);
            cuts.push(Cut {
                end: tip.end,
                t,
                side: r.side,
            });
        }
        // Two places of one coincidence stand up to two zones apart, and the turn adds half
        // of one: anything wider is no contact of this kind.
        if width.is_nan() || width >= 3. * zone {
            return None;
        }
        let [one, two] = at.map(|at| middle(&at));
        let mut points = [(one?, 0.), (two?, 0.)];
        for c in &cuts {
            let (p, miss) = points.get_mut(c.side)?;
            *miss = f64::max(*miss, stands(d, c, *p)?);
        }
        Some(Opening {
            v: self.v,
            points,
            cuts,
            width,
        })
    }
}

/// Midway between the two of `at` that are farthest apart.
fn middle(at: &[Point3]) -> Option<Point3> {
    let mut best: Option<(f64, Point3)> = None;
    for (i, &a) in at.iter().enumerate() {
        for &b in at.iter().skip(i + 1) {
            let l = a.distance(b);
            if best.is_none_or(|(m, _)| l > m) {
                best = Some((l, a + (b - a) * 0.5));
            }
        }
    }
    best.map(|(_, p)| p)
}

/// The farthest the end `c` stands from `p`, on its curve and lifted from each of its charts.
fn stands(d: &Draft, c: &Cut, p: Point3) -> Option<f64> {
    let e = d.edge(c.end.0)?;
    let EdgeShape::Curve { curve, .. } = e.shape()? else {
        return None;
    };
    let mut far = scx_surface::vertex_curve_gap(p, curve, c.t).ok()?.upper();
    for fin in e.fins() {
        let face = d.face(fin.face)?;
        let u = face
            .uses()
            .find(|u| u.record().edge == c.end.0 && u.sense() == fin.sense)?;
        let lifted = face.surface().point(profile(u.record(), c.t)?);
        far = far.max((lifted - p).length());
    }
    far.is_finite().then_some(far)
}

/// How far something stands from its vertex at `p`, `off` as computed and its rounding there.
fn apart(off: f64, p: Point3) -> Option<Accuracy> {
    Accuracy::new(Length::from_mm(
        off + gamma(64) * p.x.abs().max(p.y.abs()).max(p.z.abs()),
    ))
}

/// The record of what stands `off` from its place: `had` within the zone, or where that holds more.
fn holding(had: Option<Arc<Recorded>>, off: Accuracy, zone: f64) -> Option<Arc<Recorded>> {
    if off.length().mm() <= zone || had.as_ref().is_some_and(|r| r.acc >= off) {
        return had;
    }
    let basis = had.map_or(Basis::Measured, |r| Basis::Measured.join(r.basis));
    Some(Arc::new(Recorded { acc: off, basis }))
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
    fn apply(&self, d: &mut Draft, raised: &EndsRaised, zone: f64) -> Option<()> {
        // Both points are new, so neither keeps what the one vertex held.
        let made = |(point, miss): (Point3, f64)| {
            let mut r = VertexRecord::new(point);
            r.accuracy = holding(None, apart(miss, point)?, zone);
            Some(r)
        };
        let [p, q] = self.points.map(made);
        *d.vertex_mut(self.v)? = p?;
        let next = d.add_vertex(q?).ok()?;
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
            self.rerecord(d, c, raised, zone)?;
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

impl Opening {
    /// The edge's record at its new end. Where the build raised it only to reach the one vertex
    /// it is again what it was before, unless its other end still needs it.
    fn rerecord(&self, d: &mut Draft, c: &Cut, raised: &EndsRaised, zone: f64) -> Option<()> {
        let (id, i) = c.end;
        let e = d.edge(id)?;
        let EdgeShape::Curve { curve, interval } = e.shape()? else {
            return None;
        };
        let (other, far) = if i == 0 {
            (interval.max(), e.ends()[1])
        } else {
            (interval.min(), e.ends()[0])
        };
        let far = d.vertex(far)?.point().distance(curve.point(other));
        let mut had = e.geometry().accuracy.clone();
        if let (Some(now), Some((before, by))) = (&had, raised.get(&id))
            && Arc::ptr_eq(now, by)
            && far <= zone
        {
            had.clone_from(before);
        }
        let (p, _) = *self.points.get(c.side)?;
        let off = apart(p.distance(curve.point(c.t)), p)?;
        d.edge_mut(id)?.accuracy = holding(had, off, zone);
        Some(())
    }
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
    let reach = (c.tips.iter())
        .map(|t| c.reach(d, t))
        .collect::<Option<Vec<_>>>()?;
    let s = c.extent(&reach, zone)?;
    let o = c.trim(d, &reach, s, zone)?;
    if o.cuts.iter().filter(|x| x.side == 0).count() != 3 {
        return None;
    }
    o.connected(d)?;
    let area = 8. * s * o.width;
    Some((o, area))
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
    raised: &EndsRaised,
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
        o.apply(d, raised, zone)
            .ok_or(BooleanError::Defect(BooleanDefect::Build))?;
        record(d, w, o.v, area, zone);
    }
    Ok(())
}
