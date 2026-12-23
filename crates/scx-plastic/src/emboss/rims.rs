// Written for solidcorex. Apache-2.0.
//! Which of the faces beside the wall a cut of a profile runs along (PF6541, PF6657).
//!
//! A side of the slab, or a hole carried on through it, can stand along several of the wall's edges
//! with another face of the body across each: a bore in two halves, a block's side in two faces. The
//! side is one face, so a cut keeps every edge of it by lineage ([`super::clip`]), and which of them the
//! cut really runs along is read here from its shape. The side is ruled, by the wall's normals or along
//! the bore, so the rulings at the ends of those edges part it into one stretch for each edge.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, closest_to_point, outward_normal_near};
use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};

use super::wrap;

/// How the slab's side goes on from one of the wall's edges.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Rule {
    /// Along the wall's normals, this one all over a flat wall.
    Square(Option<Vec3>),
    /// Along the axis of the bore the edge is on: a point of it and its direction.
    Bore(Point3, Vec3),
}

/// An edge of the wall.
#[derive(Debug, Clone, Copy)]
pub(super) struct Rim {
    /// The face of the body across it.
    pub(super) by: FaceId,
    /// The wall's face at it.
    pub(super) wall: FaceId,
    /// How the slab's side goes on from it.
    pub(super) rule: Rule,
}

/// The wall's edges, by their ids in the body the slab was made from.
pub(super) type Rims = BTreeMap<EdgeId, Rim>;

/// The edges `edges` of a wall, `flat` its plane where it is flat, that `within` holds one face of.
pub(super) fn read<'a>(
    edges: impl Iterator<Item = Edge<'a>>,
    within: &BTreeSet<FaceId>,
    flat: Option<&Frame>,
) -> Rims {
    let rule = Rule::Square(flat.map(|on| Vec3::from(on.z())));
    edges
        .filter_map(|e| {
            let of = |inside: bool| {
                e.fins()
                    .map(|f| f.face)
                    .find(|f| within.contains(f) == inside)
            };
            let (wall, by) = (of(true)?, of(false)?);
            Some((e.id(), Rim { by, wall, rule }))
        })
        .collect()
}

/// The faces of `body` that `cut` runs along, each with a point of it there: `cut` is on a side of the slab
/// along those of `body`'s edges `edges`. A stretch no longer than `tol` past the end of an edge is not one.
pub(super) fn cutters(
    cut: Face<'_>,
    edges: &BTreeSet<EdgeId>,
    rims: &Rims,
    body: &Brep,
    tol: f64,
    cx: &Cx<'_>,
) -> Result<BTreeMap<FaceId, Point3>, BodyqError> {
    let mut out = BTreeMap::new();
    let mut groups: Vec<(Rule, Vec<(EdgeId, Rim)>)> = Vec::new();
    for (&e, rim) in edges.iter().filter_map(|e| rims.get_key_value(e)) {
        match groups.iter_mut().find(|(rule, _)| *rule == rim.rule) {
            Some((_, of)) => of.push((e, *rim)),
            None => groups.push((rim.rule, vec![(e, *rim)])),
        }
    }
    let mut budget = cx.budget();
    for (rule, of) in groups {
        let by: BTreeSet<FaceId> = of.iter().map(|(_, r)| r.by).collect();
        let at = || {
            cut.inner_point()
                .or_else(|| cut.uses().find_map(|u| middle(u.edge())))
        };
        if by.len() > 1 {
            let side = Side { body, rule, of };
            for (by, at) in side.stretches(cut, tol, &mut budget, cx.stop)? {
                out.entry(by).or_insert(at);
            }
        } else if let (Some(&by), Some(at)) = (by.first(), at()) {
            out.entry(by).or_insert(at);
        }
    }
    Ok(out)
}

/// A side of the slab along several edges.
struct Side<'a> {
    body: &'a Brep,
    rule: Rule,
    of: Vec<(EdgeId, Rim)>,
}

impl Side<'_> {
    /// The faces across the edges `cut` runs along, each with the middle of the longest piece of the
    /// cut's own boundary found there. Every ruling that passes through the cut meets its boundary, so
    /// the boundary runs along just the edges the cut does.
    fn stretches(
        &self,
        cut: Face<'_>,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<BTreeMap<FaceId, Point3>, BodyqError> {
        let ends = self.ends(budget, stop)?;
        let mut found: BTreeMap<FaceId, (f64, Point3)> = BTreeMap::new();
        for u in cut.uses() {
            let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                continue;
            };
            let mut open = vec![(interval.min(), interval.max())];
            while let Some((lo, hi)) = open.pop() {
                budget.charge(1)?;
                stop.check()?;
                let mid = 0.5 * (lo + hi);
                let at = curve.point(mid);
                match Parted::of(curve, (lo, hi), &ends, tol) {
                    Parted::Clear => {
                        let Some(by) = self.across(at, budget, stop)? else {
                            continue;
                        };
                        let long =
                            (curve.point(hi) - at).length() + (at - curve.point(lo)).length();
                        let best = found.entry(by).or_insert((long, at));
                        if long > best.0 {
                            *best = (long, at);
                        }
                    }
                    Parted::Open if mid > lo && mid < hi => open.extend([(mid, hi), (lo, mid)]),
                    // Within a ruling's reach, or too short to cut: it runs along no edge of its own.
                    Parted::Within | Parted::Open => {}
                }
            }
        }
        Ok(found.into_iter().map(|(by, (_, at))| (by, at)).collect())
    }

    /// The rulings where the edges of this side end, but for those between two with one face across: a
    /// point of each and its direction, of length 1.
    fn ends(&self, budget: &mut Budget, stop: &Stop) -> Result<Vec<(Point3, Vec3)>, BodyqError> {
        let mut at: BTreeMap<VertexId, (Point3, Vec<Rim>)> = BTreeMap::new();
        for &(e, rim) in &self.of {
            let Some(e) = self.body.edge(e) else { continue };
            for v in [e.start(), e.end()] {
                at.entry(v.id())
                    .or_insert_with(|| (v.point(), Vec::new()))
                    .1
                    .push(rim);
            }
        }
        let mut out = Vec::new();
        for (p, by) in at.into_values() {
            if let [a, b] = by[..]
                && a.by == b.by
            {
                continue;
            }
            let along = match self.rule {
                Rule::Bore(_, a) => Some(a),
                Rule::Square(Some(n)) => Some(n),
                Rule::Square(None) => match by.first() {
                    Some(r) => outward_normal_near(self.body, r.wall, p, budget, stop)?,
                    None => None,
                },
            };
            // Where the wall has no normal its side has no ruling: a pole is no end of an edge's stretch.
            out.extend(along.and_then(Vec3::normalized).map(|a| (p, a.into())));
        }
        Ok(out)
    }

    /// The face across the edge whose stretch of the side `at` is in.
    fn across(
        &self,
        at: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<FaceId>, BodyqError> {
        let edge = match self.rule {
            // A point's nearest on the wall is the foot of its ruling.
            Rule::Square(_) => {
                let edges: Vec<EdgeId> = self.of.iter().map(|(e, _)| *e).collect();
                closest_to_point(self.body, &[], &edges, at, budget, stop)?.and_then(|n| {
                    match n.member {
                        Entity::Edge(e) => Some(e),
                        _ => None,
                    }
                })
            }
            // The rim goes round the bore once, one way: an edge has the turn from its start to its end
            // that its middle is in.
            Rule::Bore(foot, axis) => self.of.iter().map(|(e, _)| *e).find(|&e| {
                self.body
                    .edge(e)
                    .is_some_and(|e| turns_past(e, (foot, axis), at) == Some(true))
            }),
        };
        Ok(edge.and_then(|e| self.of.iter().find(|(of, _)| *of == e).map(|(_, r)| r.by)))
    }
}

/// Whether `at` is, round the axis, in the turn `e` takes.
fn turns_past(e: Edge<'_>, (foot, axis): (Point3, Vec3), at: Point3) -> Option<bool> {
    if e.start().id() == e.end().id() {
        return Some(true);
    }
    let from = |p: Point3| {
        let w = p - foot;
        w - axis * (w.dot(axis) / axis.dot(axis))
    };
    let x = from(e.start().point());
    let y = axis.cross(x) / axis.length();
    let turn = |p: Point3| {
        let w = from(p);
        fmath::atan2(w.dot(y), w.dot(x)).rem_euclid(core::f64::consts::TAU)
    };
    let end = turn(e.end().point());
    Some((turn(at) <= end) == (turn(middle(e)?) <= end))
}

/// How a piece of a cut's boundary lies to the rulings that part the side.
enum Parted {
    /// It meets none of them.
    Clear,
    /// All of it is within the resolution of one.
    Within,
    /// Neither is known.
    Open,
}

impl Parted {
    fn of(curve: &Curve, (lo, hi): (f64, f64), ends: &[(Point3, Vec3)], tol: f64) -> Self {
        let at = curve.point(0.5 * (lo + hi));
        let rate = curve.enclose_derivs_over::<1>(Ivl::new(lo, hi)).d[0];
        let mut clear = true;
        for &(p, along) in ends {
            let far = (at - p).cross(along).length();
            let sway = rate.cross(Vec3::new(along.x, along.y, along.z).map(Ivl::from));
            // no point of the piece is further than this from its middle, seen along the ruling
            let sway = 0.5 * (hi - lo) * sway.norm_squared().hi.max(0.0).sqrt();
            if far + sway <= tol {
                return Self::Within;
            }
            clear &= far > sway;
        }
        if clear { Self::Clear } else { Self::Open }
    }
}

/// The middle of an edge.
pub(super) fn middle(e: Edge<'_>) -> Option<Point3> {
    match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            Some(curve.point(0.5 * (interval.min() + interval.max())))
        }
        EdgeShape::Collapsed => None,
    }
}

/// The rule of an edge of the wall on the bore `by`.
pub(super) fn bore(body: &Brep, by: FaceId) -> Option<Rule> {
    let (o, a, _, _) = wrap::cylinder_of(body, by)?;
    Some(Rule::Bore(o, a))
}
