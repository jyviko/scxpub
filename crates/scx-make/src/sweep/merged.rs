// Written for solidcorex. Apache-2.0.
//! Whole sides' straight runs (PF2632): before a joined sweep, each run of lines that carry on
//! one another in a straight line, where the joins ask for it, becomes the one line it is, as
//! the pin's `whole_side_pieces` merges them (`merged_lines(continues_straight)`, #1788) and as
//! [`extrude_joined`](crate::extrude_joined) does (PF2619, [`continues_straight`]). The swept
//! profile then has one segment there, so the run makes one plane, one ruled wall or one
//! revolution, and every segment of the run names that wall in [`SweepFaces`].

use core::f64::consts::TAU;

use scx_brep::FaceId;
use scx_num::frame::Sense;
use scx_num::predicates::orient2d;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_planar::{Region, STRAIGHT_ULPS, Segment, surely_one_curve};

use super::walls::SweepFaces;
use crate::MakeError;
use crate::extrude::{continues_straight, loops_of};
use crate::pieces::{loop_index, renamed};
use crate::revolve::Wall;

/// A profile with its straight runs merged ([`merged`]).
pub(super) struct Merged {
    /// The merged profile, each loop given as the original was, from a segment no run
    /// carries on through.
    pub region: Region,
    /// Its joins, by loop, as given to it: each merged line's as its run's first segment's.
    pub joins: Vec<Vec<bool>>,
    /// For each original loop, each given segment's index in the merged loop.
    pub from: Vec<Vec<usize>>,
}

/// `profile` with each run of lines that `joins` joins and that carry on straight
/// ([`continues_straight`]) made one line; `None` where no such run is asked. A joint at a
/// pinch stays (the pinch is a vertex of more than one loop there).
///
/// With `own` (a sweep whose law shapes its sections, PF7381) also the lines of one line and the
/// arcs of one circle ([`one_support`]), asked or not, the whole run on one: a run of arcs is one arc, or the circle
/// from its first one's start where they go all the way round.
pub(super) fn merged(
    profile: &Region,
    joins: &[Vec<bool>],
    own: bool,
) -> Result<Option<Merged>, MakeError> {
    let pinches = profile.pinches();
    let own = own && pinches.is_empty();
    if !own && !joins.iter().flatten().any(|&j| j) {
        return Ok(None);
    }
    let res = profile.resolution();
    let mut any = false;
    let mut loops: Vec<Vec<Segment>> = Vec::new();
    let mut new_joins = Vec::new();
    let mut from = Vec::new();
    for (k, (lp, turned, _)) in loops_of(profile).enumerate() {
        let stored = lp.segments();
        let n = stored.len();
        // the loop as given to `Region::new`
        let given: Vec<Segment> = if turned {
            stored.iter().rev().map(Segment::reversed).collect()
        } else {
            stored.to_vec()
        };
        let asked = |i: usize| joins.get(k).and_then(|l| l.get(i)).copied() == Some(true);
        let before = |i: usize| {
            given
                .get((i + n - 1) % n)
                .zip(given.get(i))
                .filter(|_| n > 1)
        };
        let asked_on = |i: usize| {
            before(i).is_some_and(|(a, b)| {
                asked(i) && continues_straight(a, b) && !pinches.contains(&b.start())
            })
        };
        let merges = |i: usize| {
            asked_on(i) || (own && before(i).is_some_and(|(a, b)| one_support(a, b, res)))
        };
        if let Some(circle) =
            whole_circle(&given, res).filter(|_| own && (0..n).all(|i| !asked_on(i) && merges(i)))
        {
            loops.push(vec![circle]);
            new_joins.push(vec![false]);
            from.push(vec![0; n]);
            any = true;
            continue;
        }
        // start where no run carries on into (a closed loop cannot be one straight run)
        let start = (0..n).find(|&i| !merges(i)).unwrap_or(0);
        let mut segs: Vec<Segment> = Vec::with_capacity(n);
        let mut lj = Vec::with_capacity(n);
        let mut map = vec![0; n];
        // the circle of the run's arcs so far
        let mut round: Option<Round> = None;
        for j in 0..n {
            let i = (start + j) % n;
            let Some(&s) = given.get(i) else { continue };
            // neighbours alike in pairs can drift from the first one, so what nobody asked for is
            // held against the whole run: the line made of it so far, or its first arc's circle
            let with = round.and_then(|r| r.with(&s, res));
            let goes_on = asked_on(i)
                || match s {
                    Segment::Line { .. } => segs.last().is_some_and(|run| one_line(run, &s)),
                    _ => with.is_some(),
                };
            if j > 0 && merges(i) && goes_on {
                round = with;
                if let Some(last) = segs.last_mut() {
                    *last = match *last {
                        Segment::Arc {
                            centre,
                            start,
                            sense,
                            ..
                        } => Segment::arc(centre, start, s.end(), sense),
                        _ => Segment::line(last.start(), s.end()),
                    };
                }
                any = true;
            } else {
                round = Round::of(&s, res);
                segs.push(s);
                lj.push(asked(i));
            }
            if let Some(m) = map.get_mut(i) {
                *m = segs.len().saturating_sub(1);
            }
        }
        loops.push(segs);
        new_joins.push(lj);
        from.push(map);
    }
    if !any {
        return Ok(None);
    }
    let mut it = loops.into_iter();
    let outer = it.next().unwrap_or_default();
    let holes: Vec<Vec<Segment>> = it.collect();
    let region = if pinches.is_empty() {
        Region::new(outer, holes, res)
    } else {
        Region::with_pinches(outer, holes, res)
    }
    .map_err(|e| error(e.into(), &from))?;
    Ok(Some(Merged {
        region,
        joins: new_joins,
        from,
    }))
}

/// Whether `b` surely runs on from `a` ([`surely_one_curve`]) on the very same line or circle, so
/// the two are one line ([`one_line`]) or one arc ([`Round`]). Lines and arcs that only meet
/// smoothly are not. A region's loop does not cross itself, so its arcs lap no part of their
/// circle twice.
fn one_support(a: &Segment, b: &Segment, res: Resolution) -> bool {
    let one = one_line(a, b) || Round::of(a, res).and_then(|r| r.with(b, res)).is_some();
    one && surely_one_curve(a, b, res, &[])
}

/// Whether two lines lie on one line exactly, all four ends. Being exact, it holds for a whole
/// run where it holds for each pair: a tolerance here, however small, adds up along a run of
/// many short lines, whose one chord then misses them by far more. Lines alike but for rounding
/// keep their pieces, and join as pieces do ([`skin`](super::skin)).
fn one_line(a: &Segment, b: &Segment) -> bool {
    let (Segment::Line { start, end }, Segment::Line { start: on, end: to }) = (*a, *b) else {
        return false;
    };
    start != end && [on, to].iter().all(|&q| orient2d(start, end, q).is_eq())
}

/// The circle of a run of arcs, about the first one's centre through its start.
#[derive(Clone, Copy)]
struct Round {
    centre: Point2,
    sense: Sense,
    radius: f64,
    /// The largest coordinate of the run's points, and the farthest of them off the circle.
    size: f64,
    off: f64,
}

impl Round {
    /// The run of the one arc `s`; `None` for another segment, or an arc whose end is off its own
    /// circle ([`Self::holds`]).
    fn of(s: &Segment, res: Resolution) -> Option<Self> {
        let Segment::Arc {
            centre,
            start,
            sense,
            ..
        } = *s
        else {
            return None;
        };
        let first = Self {
            centre,
            sense,
            radius: start.distance(centre),
            size: centre.x.abs().max(centre.y.abs()).max(1.0),
            off: 0.0,
        };
        first.with(s, res)
    }

    /// The run with the arc `s` after it, where that is about the same centre, the same way, and
    /// every end of the run is on the circle.
    fn with(mut self, s: &Segment, res: Resolution) -> Option<Self> {
        let Segment::Arc {
            centre,
            start,
            end,
            sense,
        } = *s
        else {
            return None;
        };
        for q in [start, end] {
            self.size = self.size.max(q.x.abs()).max(q.y.abs());
            self.off = self.off.max((q.distance(self.centre) - self.radius).abs());
        }
        (centre == self.centre && sense == self.sense && self.holds(res)).then_some(self)
    }

    /// Whether every end is on the circle to [`STRAIGHT_ULPS`] roundings of the largest
    /// coordinate, and a thousandth of the zone.
    fn holds(&self, res: Resolution) -> bool {
        self.off <= (STRAIGHT_ULPS * f64::EPSILON * self.size).min(res.zone().mm() * 1e-3)
    }
}

/// The circle the arcs of a loop make from the first one's start, where all of them are on it
/// ([`Round`]) and turn once round; `None` for any other loop.
fn whole_circle(arcs: &[Segment], res: Resolution) -> Option<Segment> {
    let &Segment::Arc {
        centre,
        start,
        sense,
        ..
    } = arcs.first()?
    else {
        return None;
    };
    let first = Round::of(arcs.first()?, res)?;
    arcs.iter().try_fold(first, |r, s| r.with(s, res))?;
    let turned: f64 = arcs.iter().map(|s| turn_of(s, sense)).sum();
    let seam = (start - centre).normalized()?;
    // a sum of whole turns but for rounding: the circle once, or not
    ((turned - TAU).abs() < 1.0)
        .then(|| Segment::circle_from(centre, start.distance(centre), seam, sense))
}

/// The angle the arc `s` turns, from 0 to a whole turn; NaN for another segment.
fn turn_of(s: &Segment, way: Sense) -> f64 {
    let Segment::Arc {
        centre,
        start,
        end,
        sense,
    } = *s
    else {
        return f64::NAN;
    };
    if sense != way {
        return f64::NAN;
    }
    let (u, v) = (start - centre, end - centre);
    let by = sense.sign() * scx_num::fmath::atan2(u.x * v.y - u.y * v.x, u.x * v.x + u.y * v.y);
    if by > 0.0 { by } else { by + TAU }
}

/// `e`, a refusal of the merged profile, naming the original profile's segments through `from`: a
/// straight run by one of its own.
pub(super) fn error(e: MakeError, from: &[Vec<usize>]) -> MakeError {
    renamed(e, |at| {
        let map = from.get(loop_index(at))?;
        map.iter().position(|&m| m == at.segment)
    })
}

/// `faces`, made from the merged profile, named by the original profile's segments through
/// `from`: each segment of a straight run names the run's wall, and what the run leaves past a
/// corner. A segment that leaves nothing there keeps its empty place.
pub(super) fn named(mut faces: SweepFaces, from: &[Vec<usize>]) -> SweepFaces {
    let spread_walls = |per_loop: &[Vec<Wall>]| -> Vec<Vec<Wall>> {
        from.iter()
            .zip(per_loop)
            .map(|(map, walls)| map.iter().filter_map(|&m| walls.get(m).cloned()).collect())
            .collect()
    };
    faces.walls = faces.walls.iter().map(|p| spread_walls(p)).collect();
    for c in &mut faces.corners {
        c.leads = from
            .iter()
            .zip(&c.leads)
            .map(|(map, leads)| -> Vec<Vec<FaceId>> {
                let of = |&m: &usize| leads.get(m).cloned().unwrap_or_default();
                map.iter().map(of).collect()
            })
            .collect();
    }
    faces
}
