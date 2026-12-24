// Written for solidcorex. Apache-2.0.
//! Where a support's seam that ends on a blended chain leaves the strip the blend takes (row
//! `PF7074`). The seam's foot is a vertex of the chain where two links run on smoothly
//! ([`JoinKind::Plain`]), so it lies inside the removed strip. The strip's border on the
//! support is the chain's rails, and the seam may leave it across any of them: a rail of its
//! own two links, or one further along (a sphere's seam meeting the junction loop of a box
//! just short of the box's rounded upright edge leaves across that corner's rail).
//!
//! Every rail of the chain on the seam's face is read, on the one reading of a seam
//! ([`scx_brep::seam::SeamPiece::meets`]), before anything is written. The seam is not moved: its one
//! transversal crossing from the strip into the kept face is where it ends from then on.

use super::{
    CornerKind, EdgeId, FaceId, FaceRail, Insert, InsertError, JoinKind, Point3, VertexId, spend,
};
use crate::geom::BlendFace;
use core::cell::OnceCell;
use scx_brep::seam::{
    Bound, Contacts, Found, Met, OnWall, SeamEdge, Stand, Turn, Unread, seam_edges,
};
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_surface::{Aim, GapError, Short, curve_curve_gap};
use std::collections::{BTreeMap, BTreeSet};

/// Where on a rail a seam leaves the strip.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum At {
    /// Inside its run, at this parameter: the rail is cut there.
    Inside(f64),
    /// At its start (0) or end (1), whose vertex the seam takes.
    End(usize),
}

/// A seam's one exit from the strip of its chain.
#[derive(Debug, Clone)]
pub(super) struct SeamExit {
    /// The seam's edge at the chain, and the chain's vertex it ends at.
    pub(super) foot: (EdgeId, VertexId),
    /// The rail it leaves across: its chain, face and side.
    pub(super) rail: [usize; 3],
    pub(super) at: At,
    /// The piece of the seam that leaves (`foot`'s own unless the seam is split inside the
    /// strip), and that piece's vertex on the strip's side.
    pub(super) leaves: (EdgeId, VertexId),
    /// The pieces wholly inside the strip, each with its far vertex: they go.
    pub(super) gone: Vec<(EdgeId, VertexId)>,
    /// What it owes where a rail read to find it was not decided by proof ([`owes`]).
    pub(super) owed: Option<Owed>,
}

/// What [`Insert::seam_exits`] read before anything is written.
#[derive(Debug, Default)]
pub(super) struct SeamExits {
    /// Each seam read, by its edge and vertex on the chain: no other search looks for it.
    read: Vec<(EdgeId, VertexId)>,
    exits: Vec<SeamExit>,
    /// Each chain vertex whose seam was found to leave across no rail, where that is not
    /// proved, with what it owes.
    unproved: Vec<(VertexId, Owed)>,
}

impl SeamExits {
    /// Whether the seam `x` ending at `v` was read here.
    pub(super) fn holds(&self, x: EdgeId, v: VertexId) -> bool {
        self.read.contains(&(x, v))
    }

    /// What is owed at `v` where a seam ending there was found to cross no rail, and that is not
    /// proved.
    pub(super) fn unproved_at(&self, v: VertexId) -> Option<Owed> {
        self.unproved
            .iter()
            .find(|&&(w, _)| w == v)
            .map(|&(_, o)| o)
    }

    /// The exits across one rail.
    pub(super) fn across(&self, rail: [usize; 3]) -> impl Iterator<Item = &SeamExit> {
        self.exits.iter().filter(move |e| e.rail == rail)
    }

    /// The exit of seam `x` ending at `v`.
    pub(super) fn of(&self, x: EdgeId, v: VertexId) -> Option<&SeamExit> {
        self.exits.iter().find(|e| e.foot == (x, v))
    }
}

/// What two readings owe together: the first's, unless only the second owes, or the first owes no
/// more than a rail's own gap ([`Owed::RailEnd`]) and the second something else.
fn owes(a: Option<Owed>, b: Option<Owed>) -> Option<Owed> {
    match (a, b) {
        (None | Some(Owed::RailEnd), Some(b)) => Some(b),
        (a, _) => a,
    }
}

/// One rail read against one piece of a seam: what it owes, `None` where it is proved.
struct Reading {
    owed: Option<Owed>,
}

/// One end of a rail that stands on the seam.
struct Standing {
    point: Point3,
    piece: usize,
    rail: [usize; 3],
    end: usize,
    /// Whether the face's loop arrives at the seam by this end, or leaves it.
    arrives: bool,
    /// The side the rail runs on beside the end: positive where the kept face lies ahead.
    side: f64,
}

/// One passage of the strip's border over the seam.
struct Passage {
    point: Point3,
    piece: usize,
    rail: [usize; 3],
    at: At,
    /// From the strip into the kept face, going along the seam from its foot.
    out: bool,
}

impl Insert<'_> {
    /// Each seam's exit from its chain's strip, over every chain of `all`.
    ///
    /// # Errors
    ///
    /// [`InsertError::SeamUndecided`] where a rail's crossings with a seam are not decided, or
    /// the seam does not leave the strip exactly once.
    pub(super) fn seam_exits(
        &self,
        all: &[Vec<BlendFace>],
        budget: &mut Budget,
    ) -> Result<SeamExits, InsertError> {
        let mut out = SeamExits::default();
        // perf: both are made for the first seam that asks, and most blends have none
        let turns = OnceCell::new();
        for (chain, got) in all.iter().enumerate() {
            let strip = OnceCell::new();
            let mut joins: Vec<VertexId> = Vec::new();
            let mut closed = Vec::new();
            for f in got {
                let Some(ends) = self.draft.edge(f.sole()).map(scx_brep::Edge::ends) else {
                    continue;
                };
                if ends[0] == ends[1] {
                    closed.push(ends[0]);
                }
                joins.extend(ends);
            }
            joins.sort_unstable();
            joins.dedup();
            // a closed edge's rail is split at its own vertex (row BL33)
            joins.retain(|v| !closed.contains(v));
            for v in joins {
                let Some(corner) = self
                    .plan
                    .corner(v)
                    .filter(|c| c.kind() == CornerKind::Join(JoinKind::Plain))
                else {
                    continue;
                };
                for &x in corner.others() {
                    if self.rolls.removes(x)
                        || self.rolls.sliver_reend(x, v).is_some()
                        || self.back_over(x, v).is_some()
                        || self.rolled_past(v, x).is_some()
                    {
                        continue;
                    }
                    let Some((face, run)) = self.seam_run(x, v) else {
                        continue;
                    };
                    spend(budget, self.stop)?;
                    out.read.push((x, v));
                    let strip = strip.get_or_init(|| {
                        self.strip(all, chain, turns.get_or_init(|| self.turns(all)))
                    });
                    let (exit, owed) = self.seam_exit(strip, (x, v), face, &run, budget)?;
                    if let (None, Some(owed)) = (&exit, owed) {
                        out.unproved.push((v, owed));
                    }
                    out.exits.extend(exit);
                }
            }
        }
        Ok(out)
    }

    /// The chains whose rails border one strip with those of `chain`: itself, and each chain that
    /// goes on from one of them at a Turn, where the two rounds' rails end at one mitre. A seam
    /// whose foot is within a round of the corner leaves across the next chain's rail.
    fn strip<'b>(
        &self,
        all: &'b [Vec<BlendFace>],
        chain: usize,
        turns: &BTreeMap<VertexId, Vec<usize>>,
    ) -> Vec<(usize, &'b [BlendFace])> {
        let mut on = vec![chain];
        let mut held = BTreeSet::from([chain]);
        let mut next = 0;
        while let Some(got) = on.get(next).and_then(|&k| all.get(k)) {
            next += 1;
            for v in self.ends_of(got) {
                for &k in turns.get(&v).into_iter().flatten() {
                    if held.insert(k) {
                        on.push(k);
                    }
                }
            }
        }
        on.into_iter()
            .filter_map(|k| Some((k, all.get(k)?.as_slice())))
            .collect()
    }

    /// The ends of a chain's edges.
    fn ends_of(&self, got: &[BlendFace]) -> impl Iterator<Item = VertexId> {
        got.iter()
            .filter_map(|f| self.draft.edge(f.sole()))
            .flat_map(scx_brep::Edge::ends)
    }

    /// The chains that end at each Turn.
    fn turns(&self, all: &[Vec<BlendFace>]) -> BTreeMap<VertexId, Vec<usize>> {
        let mut at: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
        for (k, got) in all.iter().enumerate() {
            for v in self.ends_of(got) {
                if (self.plan.corner(v)).is_some_and(|c| c.kind() == CornerKind::Turn) {
                    at.entry(v).or_default().push(k);
                }
            }
        }
        at
    }

    /// The seam from edge `x` at its end `v`, on into the pieces a vertex of the seam alone
    /// splits it in, and its face. `None` where `x` is no seam.
    fn seam_run(&self, x: EdgeId, v: VertexId) -> Option<(FaceId, Vec<SeamEdge>)> {
        let e = self.draft.edge(x)?;
        let mut fins = e.fins().map(|f| f.face);
        let (face, twin) = (fins.next()?, fins.next()?);
        if face != twin || fins.next().is_some() || e.ends()[0] == e.ends()[1] {
            return None;
        }
        let pieces = seam_edges(self.draft, face, self.body.resolution().zone().mm()).ok()?;
        let mut run: Vec<SeamEdge> = Vec::new();
        let (mut at, mut next) = (v, x);
        loop {
            let s = pieces.iter().find(|s| s.edge == next)?;
            if s.slit {
                return None;
            }
            let far = if s.ends[0] == at {
                s.ends[1]
            } else {
                s.ends[0]
            };
            run.push(s.clone());
            let on: Vec<EdgeId> = self
                .draft
                .vertex(far)?
                .edges()
                .map(scx_brep::Edge::id)
                .collect();
            // on through a vertex only the seam's two pieces end at
            let more = match on.as_slice() {
                [a, b] if a != b => pieces
                    .iter()
                    .map(|s| s.edge)
                    .find(|e| on.contains(e) && !run.iter().any(|r| r.edge == *e)),
                _ => None,
            };
            let Some(more) = more else {
                return Some((face, run));
            };
            (at, next) = (far, more);
        }
    }

    /// Whether the loop of `face` runs along the rail of `f` against its parameter.
    fn runs_back(&self, f: &BlendFace, face: FaceId) -> Option<bool> {
        let (old, against) = self.rolls.replaced(face, f.sole(), &self.cleared);
        let against = against != f.against;
        let mut uses = self
            .draft
            .face(face)?
            .record()
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .filter(|u| u.edge == old);
        let (one, None) = (uses.next()?, uses.next()) else {
            return None;
        };
        Some((one.sense == Sense::Reversed) != against)
    }

    /// The one exit of the seam `run` of `face` from the `strip` of its chains. `None`
    /// where no rail crosses it: the rails' common end by the foot is then its new end, or its
    /// re-end refuses. With it, what the readings owe where not all are proved.
    fn seam_exit(
        &self,
        strip: &[(usize, &[BlendFace])],
        (x, v): (EdgeId, VertexId),
        face: FaceId,
        run: &[SeamEdge],
        budget: &mut Budget,
    ) -> Result<(Option<SeamExit>, Option<Owed>), InsertError> {
        let undecided = |edge: EdgeId| InsertError::SeamUndecided {
            face,
            seam: x,
            edge,
        };
        // the vertex each piece starts from, going from the foot
        let mut from = Vec::with_capacity(run.len());
        let mut at = v;
        for s in run {
            from.push(at);
            at = if s.ends[0] == at {
                s.ends[1]
            } else {
                s.ends[0]
            };
        }
        let mut standing: Vec<Standing> = Vec::new();
        let mut passed: Vec<Passage> = Vec::new();
        let mut owed = None;
        let links = strip
            .iter()
            .flat_map(|&(chain, got)| got.iter().enumerate().map(move |(i, f)| (chain, i, f)));
        for (chain, i, f) in links {
            for (j, r) in f.rails().iter().enumerate() {
                if r.is_pole() || r.face() != face {
                    continue;
                }
                for (piece, (s, &start)) in run.iter().zip(&from).enumerate() {
                    let read = self
                        .read_rail(
                            ([chain, i, j], f, r),
                            (piece, s, start),
                            (&mut standing, &mut passed),
                            budget,
                        )?
                        .ok_or_else(|| undecided(f.lead()))?;
                    owed = owes(owed, read.owed);
                }
            }
        }
        // the two rails' ends at one vertex are one place: a passage where the border changes
        // sides there, else a touch, which is no exit
        while let Some(one) = standing.pop() {
            let mut here = vec![one];
            let mut k = 0;
            while k < standing.len() {
                let near = standing
                    .get(k)
                    .is_some_and(|s| here.iter().any(|h| h.point.distance(s.point) <= self.reach));
                if near {
                    here.push(standing.swap_remove(k));
                    k = 0;
                } else {
                    k += 1;
                }
            }
            // at a vertex between two pieces the later one's reading is taken
            let piece = here.iter().map(|h| h.piece).max().unwrap_or(0);
            here.retain(|h| h.piece == piece);
            let (a, b) = match here.as_slice() {
                [a, b] | [b, a] if a.arrives && !b.arrives => (a, b),
                _ => return Err(undecided(x)),
            };
            if a.side == 0.0 || b.side == 0.0 {
                return Err(undecided(x));
            }
            if (a.side > 0.0) != (b.side > 0.0) {
                passed.push(Passage {
                    point: a.point,
                    piece,
                    rail: a.rail,
                    at: At::End(a.end),
                    out: b.side > 0.0,
                });
            }
        }
        // one passage read on both pieces at the vertex between them
        passed.sort_by_key(|p| core::cmp::Reverse(p.piece));
        let mut places: Vec<Passage> = Vec::new();
        for p in passed {
            if !places.iter().any(|q| {
                q.piece == p.piece + 1
                    && q.rail == p.rail
                    && q.point.distance(p.point) <= self.reach
            }) {
                places.push(p);
            }
        }
        let p = match places.as_slice() {
            [] => return Ok((None, owed)),
            [p] if p.out => p,
            _ => return Err(undecided(x)),
        };
        let (Some(last), Some(&start)) = (run.get(p.piece), from.get(p.piece)) else {
            return Err(undecided(x));
        };
        let gone = run
            .iter()
            .zip(from.iter().skip(1))
            .take(p.piece)
            .map(|(s, &far)| (s.edge, far))
            .collect();
        let exit = SeamExit {
            foot: (x, v),
            rail: p.rail,
            at: p.at,
            leaves: (last.edge, start),
            gone,
            owed,
        };
        Ok((Some(exit), owed))
    }

    /// Whether rail `r` between its parameters `a` and `b` stays within the zone of the piece `s`
    /// of the seam, proved either way; `None` where neither is.
    // perf: one gap search, only for a crossing beside an end that stands on the seam
    fn stays_within(
        &self,
        r: &FaceRail,
        (a, b): (f64, f64),
        s: &SeamEdge,
        budget: &mut Budget,
    ) -> Result<Option<bool>, InsertError> {
        let Some(over) = Extent1d::new(a.min(b), a.max(b)) else {
            return Ok(None);
        };
        let zone = self.body.resolution().zone().mm();
        let (seam, its) = (s.piece.curve(), s.piece.interval());
        let near = Aim::near(zone);
        match curve_curve_gap(r.curve(), &over, seam, &its, near, budget, self.stop) {
            Ok(gap) => Ok(gap.exceeds(zone).map(|past| !past)),
            Err(GapError::Undecided { why, reached }) => match why {
                Short::Stopped => Err(InsertError::Stopped),
                Short::Exhausted(e) => Err(e.into()),
                _ => Ok(reached.exceeds(zone).map(|past| !past)),
            },
            Err(_) => Ok(None),
        }
    }

    /// Reads one rail against one piece `s` of the seam, which starts at `start` going from
    /// the foot: its passages, and its ends that stand on the piece. What the reading owes where it
    /// is not proved (a rail's own gap unproved: [`Owed::RailEnd`]); `None` where undecided.
    #[allow(clippy::type_complexity)]
    fn read_rail(
        &self,
        (rail, f, r): ([usize; 3], &BlendFace, &FaceRail),
        (piece, s, start): (usize, &SeamEdge, VertexId),
        (standing, passed): (&mut Vec<Standing>, &mut Vec<Passage>),
        budget: &mut Budget,
    ) -> Result<Option<Reading>, InsertError> {
        spend(budget, self.stop)?;
        let over = r.over();
        let on_wall = OnWall {
            curve: r.curve(),
            pcurve: r.on_support(),
            over,
            gap: match (r.bound(), f.sampled()) {
                (None, _) => Bound::Unknown,
                // a closed form's 0 on a net states no measure ([`FaceRail::bound`])
                (Some(b), None) if b == 0.0 && r.closed_form() && f.exact().is_none() => {
                    Bound::Unknown
                }
                (Some(b), None) => Bound::Proved(b),
                (Some(b), Some(_)) => Bound::Sampled(b),
            },
            // no end of a rail is a vertex of the seam yet
            held: [None; 2],
        };
        let first = s.piece.meets(&on_wall, budget, self.stop);
        // perf: where the rail's gap alone is in doubt (too loose, not known, or measured at
        // samples: main's closed forms on a net state none, a rail traced sampled no proved one)
        // it is measured against its curve, by proof, and the rail read once more
        let near = match &first {
            Ok(Met::Undecided(u))
                if (u.unproved.as_ref()).is_none_or(|u| u.as_pcurve || u.owed.is_none()) =>
            {
                s.piece.gap_of(&on_wall, budget, self.stop)
            }
            _ => Ok(None),
        };
        let read = match near {
            Ok(None) => first,
            Ok(Some(gap)) => {
                let gap = Bound::Proved(gap);
                (s.piece).meets(&OnWall { gap, ..on_wall }, budget, self.stop)
            }
            Err(e) => Err(e),
        };
        let (found, owed) = match read {
            Ok(Met::Miss) => return Ok(Some(Reading { owed: None })),
            Ok(Met::Contacts(c)) => (c, None),
            // taken in either mode, and owed: no proof stands beside it yet
            Ok(Met::Undecided(u)) => {
                let Some(u) = u.unproved else {
                    return Ok(None);
                };
                let owed = Some(u.owed.unwrap_or(Owed::RailEnd));
                match u.found {
                    Found::Miss => return Ok(Some(Reading { owed })),
                    Found::Contacts(c) => (c, owed),
                }
            }
            Err(Unread::Stopped) => return Err(InsertError::Stopped),
            Err(Unread::Exhausted) => {
                // the budget's own refusal
                budget.charge(budget.remaining().saturating_add(1))?;
                return Ok(None);
            }
        };
        let Contacts {
            events,
            ends: on,
            along,
        } = found;
        if !along.is_empty() {
            return Ok(None);
        }
        let mut owed = owed;
        let Some(back) = self.runs_back(f, r.face()) else {
            return Ok(None);
        };
        let ends = [over.min(), over.max()].map(|t| r.curve().point(t));
        // the piece's sides are told along it, from its start
        let turned = s.ends[0] != start;
        let foot = usize::from(turned);
        for e in &events {
            // a touch is no way out
            let Turn::Cross { ahead } = e.turn else {
                continue;
            };
            // through the foot itself, a vertex the rails go round
            if e.stand == Stand::End(foot) && piece == 0 {
                return Ok(None);
            }
            let point = r.curve().point(e.t);
            // so near an end that the cut's vertex is the end's
            let near = ends.iter().position(|p| p.distance(point) <= self.reach);
            // or the rail runs on from here to an end that itself stands within the zone of the
            // seam: what lies between them is narrower than the zone, no face, so the seam ends at
            // the rail's end.
            let along = || {
                let last = [events.first(), events.last()];
                (0..2).find(|&k| {
                    on.get(k).is_some_and(Option::is_some)
                        && last.get(k).copied().flatten().is_some_and(|l| l.t == e.t)
                })
            };
            let at = match (near, near.map_or_else(along, |_| None)) {
                (Some(k), _) => At::End(k),
                (None, None) => At::Inside(e.t),
                (None, Some(k)) => {
                    let end = if k == 0 { over.min() } else { over.max() };
                    match self.stays_within(r, (end, e.t), s, budget)? {
                        Some(true) => At::End(k),
                        Some(false) => At::Inside(e.t),
                        // its two ends are so near; that all between them is, is not proved
                        None => {
                            owed = owes(owed, Some(Owed::RailEnd));
                            At::End(k)
                        }
                    }
                }
            };
            passed.push(Passage {
                point,
                piece,
                rail,
                at,
                out: (ahead != back) != turned,
            });
        }
        for (end, (on, point)) in on.iter().zip(ends).enumerate() {
            if let Some(on) = on {
                standing.push(Standing {
                    point,
                    piece,
                    rail,
                    end,
                    arrives: (end == 1) != back,
                    side: if turned { -on.side } else { on.side },
                });
            }
        }
        Ok(Some(Reading { owed }))
    }
}
