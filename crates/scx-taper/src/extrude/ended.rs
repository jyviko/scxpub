// Written for solidcorex. Apache-2.0.
//! Where a tapered extrusion, or an opening through it, ends short of the span's end (row
//! `PF7500`, Brett's D128), read off the planned stages: the extrusion says where its walls
//! meet, nothing is read back from the body.
//!
//! A stage that closes to an apex or a ridge under the span's end ends there. At an event the
//! section goes on, and what ended is what the section above leaves out: a stretch of a
//! wall's top that no wall above goes on from is a ridge, where that wall met the one across
//! it (an arm, a neck, a slot), and a loop none of whose walls goes on closed to a point (a
//! hole). A wall that ends at a point between two that go on is neither: its neighbours meet
//! and the section keeps its end. Stretches that touch are one place. A place that runs from
//! one part of the section above to another is a neck: the end splits, and both parts go on,
//! so nothing ends there. One with a loose end, on no wall above, is an end.
//!
//! What is said ([`said`]): where no cap reaches the span's end, the one end asked for is
//! missed once, at the highest place ([`Ended::Part`]); where one does, each place is a piece
//! that ends while the rest goes on. The section only shrinks inward (`slope > 0`), so that
//! piece is of the part ([`Ended::Arm`]); outward it only grows, and it is an opening
//! ([`Ended::Opening`]).

use scx_brep::Entity;
use scx_brep::op::{Ended, Mm, Warning, WarningKind};
use scx_brep::{RegionId, VertexId};
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_planar::{PlanPiece, PlanRef, Segment};

use super::{Build, Stage, Top};

/// A stretch of a wall's top, by its ends: the same point twice for a loop closed to one.
type Stretch = [Point2; 2];

/// A place where walls meet short of the span's end.
pub(super) struct Short {
    at: [Mm; 3],
    /// The height over the span's start.
    height: f64,
    entity: Entity,
}

/// The warnings of the places `short`, where a cap reaches the span's end (`capped`) or none
/// does, `apart` from its start.
pub(super) fn said(short: Vec<Short>, capped: bool, slope: f64, apart: f64) -> Vec<Warning> {
    let warning = |s: Short, what| Warning {
        entity: s.entity,
        kind: WarningKind::EndedShort {
            at: s.at,
            reached: Some(Mm::new(s.height)),
            asked: Mm::new(apart),
            lost: None,
            what,
        },
    };
    if !capped {
        let top = short
            .into_iter()
            .reduce(|a, b| if b.height > a.height { b } else { a });
        return top.map(|s| warning(s, Ended::Part)).into_iter().collect();
    }
    let what = if slope > 0.0 {
        Ended::Arm
    } else {
        Ended::Opening
    };
    let mut out: Vec<_> = short.into_iter().map(|s| warning(s, what)).collect();
    out.sort();
    out
}

fn dist(a: Point2, b: Point2) -> f64 {
    fmath::hypot(a.x - b.x, a.y - b.y)
}

/// The distance from `p` to the straight stretch `s`.
fn off(s: Stretch, p: Point2) -> f64 {
    let [a, b] = s;
    let (dx, dy) = (b.x - a.x, b.y - a.y);
    let len2 = dx * dx + dy * dy;
    if len2 == 0.0 {
        return dist(a, p);
    }
    let t = (((p.x - a.x) * dx + (p.y - a.y) * dy) / len2).clamp(0.0, 1.0);
    dist(Point2::new(a.x + t * dx, a.y + t * dy), p)
}

fn touch(a: Stretch, b: Stretch, tol: f64) -> bool {
    b.iter().any(|&p| off(a, p) <= tol) || a.iter().any(|&p| off(b, p) <= tol)
}

/// Whether `p` stands on the segment `s`, its ends included.
fn stands_on(s: &Segment, p: Point2, tol: f64) -> bool {
    if let Segment::Circle { centre, radius, .. } = *s {
        return (dist(centre, p) - radius).abs() <= tol;
    }
    dist(s.start(), p) <= tol || dist(s.end(), p) <= tol || super::along(s, p, tol).is_some()
}

/// `top` less the stretches `on` that go on above, each longer than `tol`. A stretch that
/// goes on is cut out by where its ends lie along `top`'s chord: a wall's top is a line, or
/// an arc of the one circle its pieces above keep.
fn left_over(top: Stretch, on: &[Stretch], tol: f64) -> Vec<Stretch> {
    let [a, b] = top;
    let len = dist(a, b);
    if len <= tol {
        return Vec::new();
    }
    let (ux, uy) = ((b.x - a.x) / len, (b.y - a.y) / len);
    let along = |p: Point2| (p.x - a.x) * ux + (p.y - a.y) * uy;
    let mut cuts: Vec<(f64, f64, Stretch)> = on
        .iter()
        .map(|&[p, q]| {
            let (s, t) = (along(p), along(q));
            if s <= t {
                (s, t, [p, q])
            } else {
                (t, s, [q, p])
            }
        })
        .collect();
    cuts.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut out = Vec::new();
    let (mut from, mut at) = (0.0, a);
    for (s, t, [p, q]) in cuts {
        if s - from > tol {
            out.push([at, p]);
        }
        if t > from {
            (from, at) = (t, q);
        }
    }
    if len - from > tol {
        out.push([at, b]);
    }
    out
}

impl Build<'_> {
    /// The places the stage `si`, just written, ends short of the span's end. `tops` are its
    /// joints at its top and `top_v` their vertices, ring by ring.
    pub(super) fn ended(
        &self,
        stages: &[Stage],
        si: usize,
        tops: &[Vec<Point2>],
        top_v: &[Vec<VertexId>],
    ) -> Vec<Short> {
        let Some(st) = stages.get(si) else {
            return Vec::new();
        };
        let reached = st.h0 + st.h_top;
        if self.apart - reached <= self.tol {
            return Vec::new();
        }
        let mut places: Vec<Vec<Stretch>> = match st.top {
            Top::Cap => return Vec::new(),
            Top::Close(super::Closing::Apex(p)) => vec![vec![[p, p]]],
            Top::Close(super::Closing::Ridge(p, q)) => vec![vec![[p, q]]],
            Top::Event => Vec::new(),
        };
        if places.is_empty() {
            for s in Self::gone(st, stages, si, tops, self.tol) {
                // the places it touches become one
                let (mut one, rest): (Vec<_>, Vec<_>) = places
                    .into_iter()
                    .partition(|p| p.iter().any(|&q| touch(q, s, self.tol)));
                places = rest;
                let mut joined = vec![s];
                joined.extend(one.drain(..).flatten());
                places.push(joined);
            }
            // a neck's ends both stand on walls that go on
            let above: Vec<Segment> = stages
                .iter()
                .filter(|c| c.parent.as_ref().is_some_and(|(p, _)| *p == si))
                .flat_map(|c| core::iter::once(c.region.outer()).chain(c.region.holes()))
                .flat_map(|l| l.segments().iter().copied())
                .collect();
            let on = |p: Point2| above.iter().any(|s| stands_on(s, p, self.tol));
            places.retain(|place| place.iter().flatten().any(|&p| !on(p)));
        }
        let ends = || tops.iter().flatten().zip(top_v.iter().flatten());
        places
            .into_iter()
            .filter_map(|place| {
                let pts: Vec<Point2> = place.into_iter().flatten().collect();
                let n = pts.len() as f64;
                let mid = Point2::new(
                    pts.iter().map(|p| p.x).sum::<f64>() / n,
                    pts.iter().map(|p| p.y).sum::<f64>() / n,
                );
                let &first = pts.first()?;
                // a whole circle has no joint: its one vertex stands at its centre
                let entity = ends()
                    .min_by(|a, b| dist(*a.0, first).total_cmp(&dist(*b.0, first)))
                    .filter(|(p, _)| dist(**p, first) <= self.tol)
                    .map(|(_, &v)| v)
                    .or_else(|| match top_v {
                        [one] => one.first().copied(),
                        _ => self.event_vertex(si, first),
                    })
                    .map_or(Entity::Region(RegionId::OUTSIDE), Entity::Vertex);
                let p = self.place.at(mid, st.h_top);
                Some(Short {
                    at: [Mm::new(p.x), Mm::new(p.y), Mm::new(p.z)],
                    height: reached,
                    entity,
                })
            })
            .collect()
    }

    /// What the regions above the event that tops `st` leave out of its section there.
    fn gone(
        st: &Stage,
        stages: &[Stage],
        si: usize,
        tops: &[Vec<Point2>],
        tol: f64,
    ) -> Vec<Stretch> {
        let Some((_, plan)) = &st.off else {
            return Vec::new();
        };
        // Each segment above with the pieces it goes on from.
        let above: Vec<(Stretch, &[PlanRef])> = stages
            .iter()
            .filter_map(|c| {
                let (p, sources) = c.parent.as_ref()?;
                (*p == si).then_some((&c.region, sources))
            })
            .flat_map(|(region, sources)| {
                core::iter::once(region.outer())
                    .chain(region.holes())
                    .zip(sources)
                    .flat_map(|(l, of)| l.segments().iter().zip(of))
                    .map(|(s, of)| ([s.start(), s.end()], of.as_slice()))
            })
            .collect();
        let mut out = Vec::new();
        for (ring, (r, joints)) in plan.iter().zip(tops).enumerate() {
            if !above
                .iter()
                .any(|(_, of)| of.iter().any(|p| p.ring == ring))
                && let Some(p) = closed_to(&r.pieces, joints, tol)
            {
                out.push([p, p]);
                continue;
            }
            let n = joints.len();
            for (piece, &end) in joints.iter().enumerate() {
                let Some(&start) = joints.get((piece + n - 1) % n) else {
                    continue;
                };
                let at = PlanRef { ring, piece };
                let on: Vec<Stretch> = above
                    .iter()
                    .filter(|(_, of)| of.contains(&at))
                    .map(|&(s, _)| s)
                    .collect();
                out.extend(left_over([start, end], &on, tol));
            }
        }
        out
    }
}

/// The point a ring none of whose walls goes on closed to: its joints' one place, or a whole
/// circle's centre. `None` where the joints are apart (a ridge, read wall by wall).
fn closed_to(pieces: &[PlanPiece], joints: &[Point2], tol: f64) -> Option<Point2> {
    let Some(&p) = joints.first() else {
        let [one] = pieces else { return None };
        return super::moved_circle(one, 0.0).ok().map(|c| c.0);
    };
    joints.iter().all(|&q| dist(p, q) <= tol).then_some(p)
}
