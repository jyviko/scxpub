// Written for solidcorex. Apache-2.0.
//! The faces a moved face takes with it where it passes the end of a hole or a boss in it
//! (rows PF8476 and PF8492).
//!
//! A moved face sweeps its own region, which has a gap where a hole opens on it or a boss
//! stands on it. Past the hole's floor, or the boss's top, nothing is left in the gap: at that
//! height the floor lies in the face's plane, the two are one face, and one face goes on. The
//! raw offset of the asked faces alone keeps the gap instead, so a post stays under the floor,
//! or a pit over the boss. Here the floor is found from the body as it stands, and asked to go
//! to the moved face's plane too. The raw offset then has no gap, and the fill rule does the
//! rest.
//!
//! **Which faces.** The moved face is a front that starts at each of its inner loops and
//! climbs the walls there, the way the move goes. It crosses an edge once it is as far as the
//! edge's nearest point. A face that turns the same way as the moved one (a *tread*) joins
//! where the front comes to it no later than its own height. So a floor under a deeper floor
//! joins in its turn, but not the top of a pin that stands on the floor (the front meets the
//! pin's foot, already past its top), nor the floor of a hole down a boss (the front comes to
//! the hole at the boss's top, past the floor).
//!
//! **Not joined.**
//! - A tread beside the moved face's outer outline: a step's shelf, the plate a boss stands
//!   on, a notch in the side. The face keeps its own footprint there and passes it by
//!   (rulings D108 and D129, rows PF7508 and PF7643).
//! - The stock seen through a hole that goes all through a post and ends where the post does:
//!   a tube's end pushed into the plate cuts a ring (D129 again).
//! - Where the move adds, one reached through a window: from a wall's outline into a hole of that
//!   wall. A slot through a boss is left as it is, passed or not.
//! - One that has no part in the gap.
//! - Where the move adds, one with material over all of it before the target: the floor of a
//!   slot through a boss. The boss goes on over it, and the slot is left as a void, as a bore
//!   is. Where the move cuts, what lies past the floor goes in any case.
//!
//! **Refused** ([`topology`]): a joined tread that reaches out past the moved face's own
//! outline (a boss with an arm over the plate's side), which moved whole would take along
//! what the face never sweeps.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, Face, FaceId, FaceSide, Loop, RegionId, Use};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;

use super::{
    Arranged, Cover, In, SAME_DIR, SQUARE, ZERO, arrange, clip, exhausted, get, inputs, sampled,
    topology, wind,
};
use crate::error::OffsetError;
use scx_surface::Surface;

/// A loop of the body: its face and its place in it.
type At = (FaceId, usize);

/// `asks` on `body` with the faces that go along with them (module docs), or `None` where
/// none does or `body` is not the winding path's input.
///
/// # Errors
///
/// [`topology`] where a face that goes along reaches past the moved face's outline, or the
/// cut comes to another solid of the body; [`OffsetError::Exhausted`];
/// [`OffsetError::Stopped`].
pub(crate) fn past_ends(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<(FaceId, Length)>>, OffsetError> {
    let tol = body.resolution().zone().mm();
    // The cheap reading first: only a face with a loop inside another has a gap.
    let gapped = |f: FaceId| body.face(f).is_some_and(|f| f.loops().nth(1).is_some());
    if !asks.iter().any(|&(f, d)| d.mm().abs() > tol && gapped(f)) {
        return Ok(None);
    }
    let Some(ins) = inputs(body, asks) else {
        return Ok(None);
    };
    let ins: BTreeMap<FaceId, In> = ins.into_iter().map(|i| (i.id, i)).collect();
    // How far each face that goes along moves out along its normal: the farthest of the faces
    // that take it.
    let mut along: BTreeMap<FaceId, f64> = BTreeMap::new();
    for &(f, _) in asks {
        let Some(front) = Front::of(body, &ins, f, tol) else {
            continue;
        };
        for (g, d) in front.joined(asks, budget, stop)? {
            let far = along.entry(g).or_insert(d);
            if d * front.way > *far * front.way {
                *far = d;
            }
        }
    }
    if along.is_empty() {
        return Ok(None);
    }
    let kept = asks.iter().filter(|a| !along.contains_key(&a.0)).copied();
    let taken = along.iter().map(|(&f, &d)| (f, Length::from_mm(d)));
    Ok(Some(kept.chain(taken).collect()))
}

/// A moved face as it sweeps: heights are read from its plane along the way it goes.
struct Front<'b> {
    body: &'b Brep,
    ins: &'b BTreeMap<FaceId, In>,
    me: In,
    face: Face<'b>,
    /// `1` where it moves out along its normal (the move adds), `-1` where it moves in.
    way: f64,
    /// How far it goes.
    travel: f64,
    x: Vec3,
    y: Vec3,
    tol: f64,
}

/// How a face stands to the front.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Turn {
    /// It faces as the moved face does.
    Tread,
    /// It faces the other way.
    Lid,
    Wall,
}

/// A loop as a polygon in the front's plane.
type Outline = Vec<Point2>;

impl<'b> Front<'b> {
    fn of(body: &'b Brep, ins: &'b BTreeMap<FaceId, In>, f: FaceId, tol: f64) -> Option<Self> {
        let me = *ins.get(&f)?;
        if me.d.abs() <= tol {
            return None;
        }
        let hint = if me.n.x.abs() < 0.6 { Vec3::X } else { Vec3::Y };
        let frame = Frame::new((me.n * me.h).to_point(), me.n, hint)?;
        Some(Self {
            body,
            ins,
            me,
            face: body.face(f)?,
            way: me.d.signum(),
            travel: me.d.abs(),
            x: frame.x().as_vec(),
            y: frame.y().as_vec(),
            tol,
        })
    }

    fn height(&self, p: Vec3) -> f64 {
        (self.me.n.dot(p) - self.me.h) * self.way
    }

    fn flat(&self, p: Vec3) -> Point2 {
        Point2::new(p.dot(self.x), p.dot(self.y))
    }

    fn turn(&self, g: &In) -> Turn {
        if (g.n - self.me.n).max_dimension() <= SAME_DIR {
            Turn::Tread
        } else if (g.n + self.me.n).max_dimension() <= SAME_DIR {
            Turn::Lid
        } else {
            Turn::Wall
        }
    }

    /// The treads that join the front, each with its distance along its normal to the front's
    /// target. Every inner loop is its own gap.
    fn joined(
        &self,
        asks: &[(FaceId, Length)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<(FaceId, f64)>, OffsetError> {
        let mut all: Vec<(FaceId, f64)> = Vec::new();
        for gap in self.face.loops().filter(|l| !outer(*l)) {
            for (tread, d) in self.climbed(gap, asks, budget, stop)? {
                if !all.iter().any(|a| a.0 == tread) {
                    all.push((tread, d));
                }
            }
        }
        if all.is_empty() {
            return Ok(all);
        }
        self.alone(asks)?;
        Ok(all)
    }

    /// The treads the front comes to from the loop `gap` and joins, by the least height at
    /// which it can come to each loop of a face.
    fn climbed(
        &self,
        gap: Loop<'b>,
        asks: &[(FaceId, Length)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<(FaceId, f64)>, OffsetError> {
        let mut out = Vec::new();
        // The loops the front has yet to climb, and those it has.
        let mut open: BTreeMap<At, f64> = BTreeMap::new();
        let mut done: BTreeSet<At> = BTreeSet::from([at(gap)]);
        self.cross(gap, 0.0, &mut open);
        loop {
            stop.check().map_err(|_| OffsetError::Stopped)?;
            let next = open
                .iter()
                .min_by(|a, b| a.1.total_cmp(b.1))
                .map(|(&l, &level)| (l, level));
            let Some((by, level)) = next else {
                return Ok(out);
            };
            open.remove(&by);
            let id = by.0;
            if !done.insert(by) {
                continue;
            }
            budget.charge(1).map_err(exhausted)?;
            let (Some(face), Some(g)) = (self.body.face(id), self.ins.get(&id)) else {
                continue;
            };
            if id == self.me.id {
                continue;
            }
            if self.turn(g) == Turn::Tread {
                let own = (g.h - self.me.h) * self.way;
                // where an asked tread goes itself
                let goes = own + g.d * self.way;
                if level <= own + self.tol
                    && goes < self.travel - self.tol
                    && !self.stands_on(own)
                    && self.takes(gap, face, own, asks, budget, stop)?
                {
                    out.push((id, self.me.h + self.me.d - g.h));
                    // One face with the front now: it goes on from every loop.
                    for l in face.loops() {
                        done.insert(at(l));
                        self.cross(l, own, &mut open);
                    }
                }
                continue;
            }
            // A wall that moves itself carries the gap elsewhere.
            if g.d != 0.0 {
                continue;
            }
            for l in face.loops() {
                // Round the loop it came by, and from a hole in the face out to its outline.
                // In at a window only where it cuts: what is found there beside the gap has no
                // part in it, and a bar across the gap has.
                if at(l) == by || outer(l) || self.way < 0.0 {
                    done.insert(at(l));
                    self.cross(l, level, &mut open);
                }
            }
        }
    }

    /// Whether the move cuts and every wall at the moved face's outline ends at `own` on a
    /// tread: the face is the end of a post, and what a hole through the post shows there is
    /// the stock it stands on.
    fn stands_on(&self, own: f64) -> bool {
        let ends = |wall: Loop<'b>| {
            wall.uses().flat_map(across).any(|l| {
                self.ins.get(&l.face().id()).is_some_and(|g| {
                    self.turn(g) == Turn::Tread
                        && ((g.h - self.me.h) * self.way - own).abs() <= self.tol
                })
            })
        };
        self.way < 0.0
            && self
                .face
                .loops()
                .filter(|l| outer(*l))
                .flat_map(Loop::uses)
                .flat_map(across)
                .all(ends)
    }

    /// Notes the loops across the edges of `l`, each at the height the front, now at `level`,
    /// can cross to it.
    fn cross(&self, l: Loop<'b>, level: f64, open: &mut BTreeMap<At, f64>) {
        for u in l.uses() {
            let ends = [u.start(), u.end()].map(|v| self.height(v.point().to_vec()));
            let near = ends[0].min(ends[1]).max(level);
            if near >= self.travel - self.tol {
                continue;
            }
            for l in across(u) {
                let to = open.entry(at(l)).or_insert(near);
                *to = to.min(near);
            }
        }
    }

    /// Whether the front takes the tread `face` at the height `own` along: it has a part in
    /// the gap `gap`, and where the move adds, a part with nothing over it before the target.
    fn takes(
        &self,
        gap: Loop<'b>,
        face: Face<'b>,
        own: f64,
        asks: &[(FaceId, Length)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let tread: Vec<Outline> = face
            .loops()
            .map(|l| {
                l.uses()
                    .map(|u| self.flat(u.start().point().to_vec()))
                    .collect()
            })
            .collect();
        let room = self.carried(gap, own);
        let outline: Vec<Outline> = self
            .face
            .loops()
            .filter(|l| outer(*l))
            .map(|l| self.carried(l, own))
            .collect();
        let over = if self.way > 0.0 {
            self.over(own)
        } else {
            Vec::new()
        };
        let lines: Vec<&Outline> = tread.iter().chain([&room]).chain(&outline).collect();
        let cells = cells(&lines, &over, self.tol, budget, stop)?;
        let on = |q: Point2| tread.iter().map(|l| wind(l, q)).sum::<i32>() != 0;
        let taken = cells
            .iter()
            .any(|&q| on(q) && wind(&room, q) != 0 && over.iter().all(|c| wind(&c.pts, q) == 0));
        if taken
            && cells
                .iter()
                .any(|&q| on(q) && outline.iter().all(|l| wind(l, q) == 0))
        {
            return Err(topology(asks));
        }
        Ok(taken)
    }

    /// The faces that look back at the front between `own` and its target, clipped to there.
    fn over(&self, own: f64) -> Vec<Cover> {
        let mut covers = Vec::new();
        for face in self.body.faces() {
            let faces_back = self.ins.get(&face.id()).is_some_and(|g| {
                let up = g.n.dot(self.me.n) * self.way;
                up < -SQUARE
            });
            if !faces_back {
                continue;
            }
            for l in face.loops() {
                let mut pts: Vec<Vec3> = l.uses().map(|u| u.start().point().to_vec()).collect();
                for (level, above) in [(own, true), (self.travel, false)] {
                    let ids: Vec<usize> = (0..pts.len()).collect();
                    let side: Vec<f64> = pts
                        .iter()
                        .map(|&p| {
                            let s = self.height(p) - level;
                            if s.abs() <= self.tol { 0.0 } else { s }
                        })
                        .collect();
                    pts = clip(&ids, &pts, &side, above).0;
                }
                if pts.len() >= 3 {
                    covers.push(Cover::new(pts.iter().map(|&p| self.flat(p)).collect()));
                }
            }
        }
        covers
    }

    /// The loop `l` of the moved face as it stands once the front is at `at`: each corner run
    /// along the line its two walls meet in, or straight on where they are parallel.
    fn carried(&self, l: Loop<'b>, at: f64) -> Outline {
        let uses: Vec<Use<'b>> = l.uses().collect();
        let walls: Vec<Vec3> = uses
            .iter()
            .map(|&u| {
                across(u)
                    .next()
                    .and_then(|l| self.ins.get(&l.face().id()))
                    .map_or(self.me.n, |g| g.n)
            })
            .collect();
        let k = uses.len();
        uses.iter()
            .enumerate()
            .map(|(i, u)| {
                let line = get(&walls, (i + k - 1) % k, self.me.n).cross(get(&walls, i, self.me.n));
                let rise = line.dot(self.me.n) * self.way;
                let step = if rise.abs() > SQUARE {
                    line * (at / rise)
                } else {
                    self.me.n * (self.way * at)
                };
                self.flat(u.start().point().to_vec() + step)
            })
            .collect()
    }

    /// Refuses a cut that comes to another solid of the body: the fill rule would cut it too,
    /// though nobody picked it. Read by boxes, so it may refuse one it only passes near.
    fn alone(&self, asks: &[(FaceId, Length)]) -> Result<(), OffsetError> {
        if self.way > 0.0 {
            return Ok(());
        }
        let own = solid_of(self.face);
        let start = self.face.bounding_box();
        let swept = start.map(|b| {
            let go = self.me.n * (self.way * self.travel);
            b.corners()
                .iter()
                .filter_map(|&c| Extent3d::from_corners(c + go, c + go))
                .fold(b, Extent3d::union)
        });
        let meets = |f: Face<'_>| match (swept, f.bounding_box()) {
            (Some(a), Some(b)) => !a.are_disjoint(&b, self.tol),
            _ => true,
        };
        if self.body.faces().any(|f| solid_of(f) != own && meets(f)) {
            return Err(topology(asks));
        }
        Ok(())
    }
}

/// The loops across the edge of `u`.
fn across<'b>(u: Use<'b>) -> impl Iterator<Item = Loop<'b>> {
    let from = u.fin();
    u.edge()
        .uses()
        .filter(move |v| v.fin() != from)
        .map(Use::lp)
}

fn at(l: Loop<'_>) -> At {
    (l.face().id(), l.index())
}

/// Whether `l` bounds its face from outside, or cannot be shown not to.
fn outer(l: Loop<'_>) -> bool {
    l.record().is_outer(l.face().surface()) != Some(false)
}

/// Whether the cut of `f` by `travel` passes the floor of a hole in it on a body that is not all
/// planes, where the floor is not taken along yet (row PF8500): the face's own footprint would
/// leave the stock under the floor standing. Read one wall deep: a floor behind a wider chamber
/// is not found. A hole through a post that ends where the post does is not asked, as in
/// [`Front::stands_on`].
pub(crate) fn cuts_past_floor(body: &Brep, f: FaceId, travel: f64) -> bool {
    let tol = body.resolution().zone().mm();
    let Some((face, (p, out))) = body
        .face(f)
        .and_then(|f| Some((f, crate::thin::outward_plane(f)?)))
    else {
        return false;
    };
    if face.loops().nth(1).is_none() {
        return false;
    }
    // How deep each tread across `wall` lies.
    let treads = |wall: Loop<'_>| -> Vec<f64> {
        wall.face()
            .uses()
            .flat_map(across)
            .filter(|l| l.face().id() != f)
            .filter_map(|l| crate::thin::outward_plane(l.face()))
            .filter(|(_, n)| (*n - out).max_dimension() <= SAME_DIR)
            .map(|(q, _)| (p - q).dot(out))
            .collect()
    };
    let stands_on = |own: f64| {
        face.loops()
            .filter(|l| outer(*l))
            .flat_map(Loop::uses)
            .flat_map(across)
            .all(|w| treads(w).iter().any(|z| (z - own).abs() <= tol))
    };
    face.loops()
        .filter(|l| !outer(*l))
        .flat_map(Loop::uses)
        .flat_map(across)
        .flat_map(treads)
        .any(|z| z > tol && z < travel - tol && !stands_on(z))
}

/// The solid `face` bounds.
fn solid_of(face: Face<'_>) -> Option<RegionId> {
    [FaceSide::Front, FaceSide::Back]
        .map(|s| face.shell(s).region())
        .into_iter()
        .find(|r| r.is_solid())
        .map(scx_brep::Region::id)
}

/// A point in every cell that `lines` and the outlines of `over` part the plane into, but the
/// slivers the arrangement joins.
fn cells(
    lines: &[&Outline],
    over: &[Cover],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Point2>, OffsetError> {
    let none = Point2::new(0.0, 0.0);
    let segs: Vec<[Point2; 2]> = lines
        .iter()
        .copied()
        .chain(over.iter().map(|c| &c.pts))
        .flat_map(|l| (0..l.len()).map(|i| [get(l, i, none), get(l, (i + 1) % l.len(), none)]))
        .collect();
    let Arranged { pieces, .. } = arrange(&segs, tol, budget, stop)?;
    budget
        .charge((pieces.len() * (segs.len() + 1)) as u64)
        .map_err(exhausted)?;
    Ok(pieces
        .iter()
        .enumerate()
        .flat_map(|(k, &piece)| {
            let (l, r) = sampled(&pieces, k, piece, &[]);
            [l, r]
        })
        .collect())
}
