// Written for solidcorex. Apache-2.0.
//! Where the shells a blend left alone lie once it is made (rows `PF7378`, `PF7217`).
//!
//! The room check ([`crate::room`]) finds a new face that crosses a wall. A cavity, or a loose
//! solid, wholly inside what a blend takes or fills crosses nothing: its shell is kept as it
//! was and stands on the wrong side of the blended skin, a negative shell in the air or a solid
//! in the material. So each connected piece of the result's boundary (a *skin*: shells joined
//! by their faces) is asked for its side of every skin the blend made a face of.
//!
//! **The proof.** A closed skin parts space in two, and a second one that does not cross it lies
//! whole on one side: one point of it, certified off the first skin, says which. The body's
//! regions say which side it is recorded on (the regions joined by every other skin); the
//! point's class ([`classify_point`]) against the blended skin alone, the others taken away,
//! says where it is. The two must agree. That the skins do not cross is the room check's
//! premise, not proved here. A skin of which no point is certified off the blended one touches
//! it, or cannot be told from it, and is refused by its place too: undecided never passes.
//!
//! **Which skins are asked.** What a blend takes and fills is bounded by the old faces it took and
//! the new ones it left, so its farthest points along any axis are on what the blend's record
//! changed: on a curved face or edge, or, where only planes and lines were changed, at a vertex
//! ([`changed`]). A skin whose box is off the box of those lies in neither, and is on the side it
//! was on: it is not asked. Every other skin is.
//!
//! Asked of the finished blend, whichever route built it, so of a cavity passed over, of one that
//! holds a loose solid, and of a loose solid that a fill takes in, alike.
//!
//! perf: PF7378: a result of one skin (two shells) is counted and no more. One of several has its
//! skins joined and their boxes read; where one is met by the changed box, each blended skin is
//! copied once as a body and one point of each skin met is classified against it.
//! Instructions of one round, before and after, Sample: a plain box 3.02M and 3.02M; 64 cavities
//! out of reach 10.85M and 11.39M; one near cavity missed 2.89M and 3.22M, eight 4.76M and 5.57M.

use std::collections::BTreeSet;

use scx_bodyq::{BodyqError, PointClass, classify_point};
use scx_brep::op::Cx;
use scx_brep::{
    Brep, Changes, Edge, EdgeShape, EntityChanges, Face, FaceId, FaceSide, RegionId, Shell,
    ShellId, Vertex,
};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted};
use scx_num::extent3d::Extent3d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::room::Breaker;
use crate::{Blended, InsertError};

/// The sets of `0..n` joined so far.
struct Joined(Vec<usize>);

impl Joined {
    fn new(n: usize) -> Self {
        Self((0..n).collect())
    }

    fn of(&self, mut i: usize) -> usize {
        while let Some(&up) = self.0.get(i)
            && up != i
        {
            i = up;
        }
        i
    }

    /// The least of the two sets' names is their one name.
    fn join(&mut self, a: usize, b: usize) {
        let (a, b) = (self.of(a), self.of(b));
        if let Some(up) = self.0.get_mut(a.max(b)) {
            *up = a.min(b);
        }
    }
}

/// A connected piece of a body's boundary.
struct Skin {
    shells: Vec<ShellId>,
    faces: BTreeSet<FaceId>,
}

/// `body`'s skins, in the order of their first shells; a shell with no face is on none.
fn skins(body: &Brep) -> Vec<Skin> {
    let ids: Vec<ShellId> = body.shells().map(Shell::id).collect();
    let at = |s: ShellId| ids.binary_search(&s).unwrap_or(0);
    let mut joined = Joined::new(ids.len());
    for f in body.faces() {
        let [a, b] = FaceSide::BOTH.map(|side| at(f.shell(side).id()));
        joined.join(a, b);
    }
    let mut all: Vec<Skin> = ids
        .iter()
        .map(|_| Skin {
            shells: Vec::new(),
            faces: BTreeSet::new(),
        })
        .collect();
    for (i, &s) in ids.iter().enumerate() {
        if let Some(skin) = all.get_mut(joined.of(i)) {
            skin.shells.push(s);
        }
    }
    for f in body.faces() {
        if let Some(skin) = all.get_mut(joined.of(at(f.shell(FaceSide::Front).id()))) {
            skin.faces.insert(f.id());
        }
    }
    all.retain(|s| !s.faces.is_empty());
    all
}

/// The region each of `body`'s regions is once every skin but `but` is taken away: the
/// outside for those joined to it, else the first of those joined.
struct Without {
    ids: Vec<RegionId>,
    joined: Joined,
}

impl Without {
    fn new(body: &Brep, skins: &[Skin], but: usize) -> Self {
        // the outside first, so that it names the set it is in
        let mut ids = vec![RegionId::OUTSIDE];
        ids.extend(
            body.regions()
                .map(scx_brep::Region::id)
                .filter(|&r| r != RegionId::OUTSIDE),
        );
        let mut it = Self {
            joined: Joined::new(ids.len()),
            ids,
        };
        for (_, skin) in skins.iter().enumerate().filter(|&(i, _)| i != but) {
            let mut on = skin
                .shells
                .iter()
                .filter_map(|&s| body.shell(s))
                .map(|s| it.at(s.region().id()))
                .collect::<Vec<_>>()
                .into_iter();
            if let Some(first) = on.next() {
                for r in on {
                    it.joined.join(first, r);
                }
            }
        }
        it
    }

    fn at(&self, r: RegionId) -> usize {
        self.ids.iter().position(|&x| x == r).unwrap_or(0)
    }

    fn name(&self, r: RegionId) -> RegionId {
        self.ids
            .get(self.joined.of(self.at(r)))
            .copied()
            .unwrap_or(RegionId::OUTSIDE)
    }
}

/// `skin` of `body` as a body of its own, the space on its bounded sides made solid, its
/// regions named by `regions`.
fn alone(body: &Brep, skin: &Skin, regions: &Without, cx: &Cx<'_>) -> Result<Brep, InsertError> {
    let (mut edges, mut vertices) = (BTreeSet::new(), BTreeSet::new());
    for u in skin
        .faces
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(Face::uses)
    {
        edges.insert(u.edge().id());
        vertices.extend(u.edge().ends());
    }
    let mut d = body.edit();
    for f in body.faces().filter(|f| !skin.faces.contains(&f.id())) {
        d.remove_face(f.id());
    }
    for e in body.edges().filter(|e| !edges.contains(&e.id())) {
        d.remove_edge(e.id());
    }
    for v in body.vertices().filter(|v| !vertices.contains(&v.id())) {
        d.remove_vertex(v.id());
    }
    let mut used = BTreeSet::new();
    for s in body.shells() {
        if !skin.shells.contains(&s.id()) {
            d.remove_shell(s.id());
            continue;
        }
        let name = regions.name(s.region().id());
        used.insert(name);
        if let Some(rec) = d.shell_mut(s.id()) {
            rec.region = name;
            rec.wires.clear();
            rec.lone_vertices.clear();
        }
    }
    for r in body
        .regions()
        .map(scx_brep::Region::id)
        .filter(|&r| r != RegionId::OUTSIDE)
    {
        if !used.contains(&r) {
            d.remove_region(r);
        } else if let Some(rec) = d.region_mut(r) {
            rec.solid = true;
        }
    }
    d.finish(cx.doc)
        .map(|(b, _)| b)
        .map_err(|u| InsertError::Finish(Box::new(u.cause)))
}

/// `None` where `skin` of `body` is proved to lie in the region `on` of `against`; else the point
/// that says it does not or, where none is certified off `against`, a point of it.
fn stray(
    body: &Brep,
    skin: &Skin,
    (against, on): (&Brep, RegionId),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Point3>, InsertError> {
    let faces = || skin.faces.iter().filter_map(|&f| body.face(f));
    let ends = faces().flat_map(Face::uses).map(|u| u.start().point());
    let middles = faces()
        .flat_map(Face::uses)
        .filter_map(|u| match u.edge().shape() {
            EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
            EdgeShape::Collapsed => None,
        });
    // a whole closed surface has no edge: any of its points is the face's
    let whole = faces()
        .filter(|f| f.loops().len() == 0)
        .map(|f| f.surface().point(Point2::new(0.0, 0.0)));
    let mut first = None;
    for p in ends.chain(middles).chain(whole) {
        first.get_or_insert(p);
        match classify_point(against, p, budget, cx.stop) {
            Ok(PointClass::In(r)) => return Ok((r != on).then_some(p)),
            Err(BodyqError::Exhausted { limit }) => {
                return Err(InsertError::Exhausted(Exhausted { limit }));
            }
            Err(BodyqError::Cancelled) => return Err(InsertError::Stopped),
            // on the blended skin, or not decided against it: the next point's
            Ok(_) | Err(_) => {}
        }
    }
    Ok(Some(first.unwrap_or_else(|| Point3::new(0.0, 0.0, 0.0))))
}

/// The ids `c` names in the body before (`old`) or after the edit.
fn touched<I: Copy>(c: &EntityChanges<I>, old: bool) -> Vec<I> {
    let mut ids: Vec<I> = c.replaced.iter().map(|r| r.0).collect();
    if old {
        ids.extend(&c.removed);
        ids.extend(c.split.iter().map(|s| s.from));
        ids.extend(c.merged.iter().flat_map(|m| &m.absorbed));
    } else {
        ids.extend(c.created.iter().map(|r| r.0));
        ids.extend(c.split.iter().flat_map(|s| &s.pieces));
        ids.extend(c.merged.iter().map(|m| m.survivor));
    }
    ids
}

/// A box that holds all that lies between `before` and `after`, `c` the edit from one to the
/// other (module docs, **Which skins are asked**); `None` where something changed has no box.
fn changed(before: &Brep, after: &Brep, c: &Changes) -> Option<Extent3d> {
    let mut whole: Option<Extent3d> = None;
    let mut take = |b: Option<Extent3d>| -> Option<()> {
        let b = b?;
        whole = Some(whole.map_or(b, |w| w.union(b)));
        Some(())
    };
    for (body, old) in [(before, true), (after, false)] {
        for v in touched(&c.vertices, old)
            .into_iter()
            .filter_map(|v| body.vertex(v))
        {
            take(Vertex::bounding_box(v))?;
        }
        for e in touched(&c.edges, old)
            .into_iter()
            .filter_map(|e| body.edge(e))
        {
            let straight = matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                } | EdgeShape::Collapsed
            );
            if !straight {
                take(Edge::bounding_box(e))?;
            }
        }
        for f in touched(&c.faces, old)
            .into_iter()
            .filter_map(|f| body.face(f))
        {
            if !matches!(f.surface(), Surface::Plane(_)) {
                take(Face::bounding_box(f))?;
            }
        }
    }
    whole
}

/// Whether some face of `skin` of `body` has a box that meets `within`, or has none.
fn meets(body: &Brep, skin: &Skin, within: Extent3d) -> bool {
    let tol = body.resolution().zone().mm();
    skin.faces
        .iter()
        .filter_map(|&f| body.face(f))
        .filter_map(Face::bounding_box)
        .reduce(Extent3d::union)
        .is_none_or(|b| !b.are_disjoint(&within, tol))
}

/// Refuses `done`, the blend of `before`, where a skin of its body lies on the other side of a blended one than the
/// body records (module docs).
///
/// # Errors
///
/// [`InsertError::BreaksThrough`] for such a skin, naming the size at which the round reaches
/// it where that has a closed form; a spent budget, a stop, and [`InsertError::Finish`] where
/// a skin alone is no body.
pub(crate) fn placed(before: &Brep, done: &Blended, cx: &Cx<'_>) -> Result<(), InsertError> {
    let body = &done.done.body;
    if body.shells().len() <= 2 {
        return Ok(());
    }
    let skins = skins(body);
    if skins.len() < 2 {
        return Ok(());
    }
    let within = changed(before, body, &done.done.changes);
    let asked: Vec<bool> = skins
        .iter()
        .map(|s| within.is_none_or(|w| meets(body, s, w)))
        .collect();
    let new: Vec<(FaceId, Breaker)> = crate::room::new_faces(&done.made, &done.fills);
    let mut budget = cx.budget();
    for (i, blended) in skins.iter().enumerate() {
        let by: Vec<(FaceId, Breaker)> = new
            .iter()
            .copied()
            .filter(|(f, _)| blended.faces.contains(f))
            .collect();
        let Some((&first, rest)) = by.split_first() else {
            continue;
        };
        let others = || {
            skins
                .iter()
                .zip(&asked)
                .enumerate()
                .filter(move |&(j, (_, &asked))| j != i && asked)
                .map(|(_, (skin, _))| skin)
        };
        if others().next().is_none() {
            continue;
        }
        let regions = Without::new(body, &skins, i);
        // an open sheet parts nothing
        let sides: BTreeSet<RegionId> = blended
            .shells
            .iter()
            .filter_map(|&s| body.shell(s))
            .map(|s| regions.name(s.region().id()))
            .collect();
        if sides.len() < 2 {
            continue;
        }
        let against = alone(body, blended, &regions, cx)?;
        let beside: BTreeSet<RegionId> = blended
            .shells
            .iter()
            .filter_map(|&s| body.shell(s))
            .map(|s| s.region().id())
            .collect();
        let mut at = None;
        let mut reached = Vec::new();
        for skin in others() {
            let mut on = skin
                .shells
                .iter()
                .filter_map(|&s| body.shell(s))
                .map(|s| s.region().id());
            let Some(side) = on.clone().next() else {
                continue;
            };
            if let Some(p) = stray(body, skin, (&against, regions.name(side)), &mut budget, cx)? {
                at.get_or_insert(p);
                // what stands in it is reached after it is
                if on.any(|r| beside.contains(&r)) {
                    reached.extend(skin.faces.iter().copied());
                }
            }
        }
        if let Some(at) = at {
            return Err(crate::room::swallows(
                body,
                &done.made,
                (first, rest),
                at,
                &reached,
            ));
        }
    }
    Ok(())
}
