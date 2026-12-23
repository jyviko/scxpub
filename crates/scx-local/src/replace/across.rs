// Written for solidcorex. Apache-2.0.
//! Walls that pass each other on a shell's open cylinder round (row `PF7356`).
//!
//! Two planes tangent to a round along two of its rulings, moved in, each meet the round's
//! cylinder again a way round it. Where the ways add up to the round between the rulings, neither
//! plane has a crossing of its own left there: the walls meet each other first, and the cavity
//! they close leaves the round shut. Each then ends square where the round begins
//! (`super::step`), one wall thick, and the round is open all the way across (the pin builds this
//! for a round split in two and refuses the whole one, solidcraft#33991).
//!
//! Closed form. With `r` the round's radius and `d` the moved plane's distance from the axis
//! towards its ruling (negative past the axis), the plane's line on the cylinder has gone round
//! by the angle `acos(d / r)`, the ruling at `d = r`. Angles are the true ones about the axis,
//! not the cylinder's `u`, which runs by rational quarters, and the round between two rulings is
//! taken from the one into the face, so neither the seam's place nor the turn `u` is read on
//! matters.
//!
//! Taken only where the arrangement is proved ([`Round::passing`]); else the edge is planned as
//! any other:
//! - each wall's edge has rulings across from it over its whole length, with nothing of the face's
//!   boundary between, and the two ways add up to the round there. What an edge covers is the
//!   stretch between the heights its use ends at, each checked against its line's own end and
//!   the gap taken off, never an enclosure of its pcurve, which can reach well past them; enclosures only say where the boundary may stand between;
//! - each of those, where its wall moves, is such an edge itself, so both walls end square or
//!   neither does;
//! - a wall across that moves otherwise than a tangent plane moved in (a curved one, a plane that
//!   turns or moves off) has an unknown way, and proves nothing. A side that stays goes no way,
//!   nor does another piece of the round's cylinder, offset about its axis;
//! - each square end stands clear of the other wall's inset.
//!
//! **A round held as a net** (row `PF7518`; a round stretched along its axis is written as one) is
//! read as its cylinder where [`recognize_kinds`] proves every point of the face's box within the
//! zone of one, a certified bound; no other net is read as a round. Its edges are read from their
//! own curves and accuracies, as its uv is not the cylinder's. The open pieces of one cylinder
//! are one round, whatever each is held as.

use core::f64::consts::{PI, TAU};

use std::collections::BTreeSet;

use scx_brep::{Edge, EdgeId, EdgeShape, FaceId, Use, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{acos, atan2, cos};
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, sqrt};
use scx_surface::{Cylinder, RecognizeKinds, Surface, recognize_kinds};

use super::flip::plane;
use super::step::Step;
use super::{GapCause, SIDES, Work, absent, gap};
use crate::error::{LocalDefect, LocalError};

/// How the side of a round moves along one of its rulings.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Way {
    /// It stays, or is a piece of the round's own cylinder moved about the axis: the wall
    /// between the two runs along the ruling, straight in to the axis.
    Stays,
    /// A plane tangent to the round there, moved in: how far from the axis it now stands,
    /// towards the ruling.
    In(f64),
    /// Any other move.
    Unknown,
}

/// One ruling that bounds a round's face.
#[derive(Debug, Clone, Copy)]
struct Ruling {
    /// The face across it, and its ends as the edge runs.
    wall: FaceId,
    ends: [Point3; 2],
    /// Its angle about the axis, and whether the face lies on the side the angle grows to.
    angle: f64,
    grows: bool,
    stretch: Stretch,
    /// A box that holds its pcurve: angles, and along the axis.
    hull: [[f64; 2]; 2],
    way: Way,
}

/// Where a ruling runs along the axis: between the heights its use ends at, each within `slop` of
/// its line's own end (the gap measured between them, and the edge's stated accuracy).
#[derive(Debug, Clone, Copy)]
struct Stretch {
    ends: [f64; 2],
    slop: f64,
}

impl Stretch {
    /// The stretch it holds for certain, to be credited with.
    const fn sure(self) -> [f64; 2] {
        [self.ends[0] + self.slop, self.ends[1] - self.slop]
    }

    /// The stretch it may hold, all of it to be covered.
    const fn most(self) -> [f64; 2] {
        [self.ends[0] - self.slop, self.ends[1] + self.slop]
    }
}

/// The part of a [`Ruling`] its edge and use give.
struct Run {
    angle: f64,
    grows: bool,
    stretch: Stretch,
}

/// The ends of `e` on its line, as it runs; `None` where it is not straight.
fn line_ends(e: &Edge<'_>) -> Option<[Point3; 2]> {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    let line = curve.as_line()?;
    Some([line.point(interval.min()), line.point(interval.max())])
}

/// The straight edge with the ends `ends`, used by a face of the cylinder `c` along `curve` over
/// `interval`, as a ruling of `c`: `None` unless the line follows the axis and the use runs along
/// that same ruling, between the same ends. `stated` is the edge's and its vertices' accuracy.
fn ruling(
    c: &Cylinder,
    ends: [Point3; 2],
    (curve, interval, sense): (&Curve2, Extent1d, Sense),
    stated: f64,
    tol: f64,
) -> Option<Run> {
    let arcs = c.arcs();
    let held = tol + stated;
    if (ends[1] - ends[0]).cross(*c.frame().z()).length() > held {
        return None;
    }
    let near = curve.enclose_boxed_over(interval.min(), interval.max());
    if (arcs.angle(near.x.hi) - arcs.angle(near.x.lo)) * c.radius().mm() > held {
        return None;
    }
    let uv = [interval.min(), interval.max()].map(|t| curve.point(t));
    let off = |by: [Point3; 2]| {
        c.point(uv[0])
            .distance(by[0])
            .max(c.point(uv[1]).distance(by[1]))
    };
    let gap = off(ends).min(off([ends[1], ends[0]]));
    if gap.is_nan() || gap > held {
        return None;
    }
    let [a, b] = uv.map(|p| p.y);
    Some(Run {
        angle: arcs.angle(curve.point(interval.mid()).x),
        // The face is on the left of a forward use, seen from the surface's front.
        grows: (b > a) != (sense == Sense::Forward),
        stretch: Stretch {
            ends: [a.min(b), a.max(b)],
            slop: stated + gap,
        },
    })
}

/// The accuracy `e` and its vertices state, in mm.
fn stated(e: &Edge<'_>) -> f64 {
    let of = |r: Option<&Recorded>| {
        r.and_then(Recorded::stated)
            .map_or(0.0, |a| a.length().mm())
    };
    of(e.accuracy())
        .max(of(e.start().accuracy()))
        .max(of(e.end().accuracy()))
}

/// `p` about the axis of `c`: its angle, its place along the axis and its distance from it.
fn about(c: &Cylinder, p: Point3) -> (f64, f64, f64) {
    let f = c.frame();
    let q = p - f.origin();
    let (x, y) = (q.dot(*f.x()), q.dot(*f.y()));
    (atan2(y, x), q.dot(*f.z()), sqrt(x * x + y * y))
}

/// [`ruling`] for a use `u` of a face not held as the cylinder `c` itself but proved on it: read
/// from the edge's line, on which the use lies within the edge's stated accuracy.
fn ruling_by_line(
    c: &Cylinder,
    surface: &Surface,
    u: &Use<'_>,
    ends: [Point3; 2],
    tol: f64,
) -> Option<Run> {
    let UseGeom::Pcurve { curve, interval } = u.geom() else {
        return None;
    };
    let edge = u.edge();
    let held = tol + stated(&edge);
    let [(turn, a, near), (_, b, far)] = ends.map(|p| about(c, p));
    let r = c.radius().mm();
    if (ends[1] - ends[0]).cross(*c.frame().z()).length() > held
        || (near - r).abs() > held
        || (far - r).abs() > held
    {
        return None;
    }
    // Which way the use runs along the axis on the surface, and which way round the axis its left
    // side lies: `S_u x S_v` out from the axis is the cylinder's own chart.
    let at = |t: f64| surface.point(curve.point(t));
    let own = [at(interval.min()), at(interval.max())];
    let along = (own[1] - own[0]).dot(*c.frame().z());
    if along.abs() <= held {
        return None;
    }
    // Where the ruling ends is measured: its line's ends against the use's and the vertices, not
    // taken as wide as the accuracy the edge states of its whole run.
    let gap = |by: [Point3; 2]| ends[0].distance(by[0]).max(ends[1].distance(by[1]));
    let slop = gap(own)
        .min(gap([own[1], own[0]]))
        .max(gap([edge.start().point(), edge.end().point()]));
    if slop.is_nan() || slop > held {
        return None;
    }
    let mid = curve.point(interval.mid());
    let out = surface.point(mid) - c.frame().origin();
    let out = out - *c.frame().z() * out.dot(*c.frame().z());
    let front = surface.normal(mid, SIDES)?.dot(out) > 0.0;
    Some(Run {
        angle: turn,
        grows: ((along > 0.0) != (u.sense() == Sense::Forward)) == front,
        stretch: Stretch {
            ends: [a.min(b), a.max(b)],
            slop,
        },
    })
}

/// A box (angles about the axis of `c`, stretch along it) that holds the curve of the edge `e`,
/// its angles widened by the accuracy it states: a line's or a NURBS curve's from its control
/// points, whose hull holds it and which the axis sees within the angle they span; any other's,
/// and one that may go half round, over a whole turn. Unbounded where nothing is known.
fn edge_box(c: &Cylinder, e: &Edge<'_>) -> [[f64; 2]; 2] {
    let all = [f64::NEG_INFINITY, f64::INFINITY];
    let turn = [0.0, TAU];
    let points: Vec<Point3> = match (e.shape(), line_ends(e)) {
        (_, Some(ends)) => ends.to_vec(),
        (
            EdgeShape::Curve {
                curve: Curve::Nurbs(n),
                interval,
            },
            _,
        ) if n.domain().min() <= interval.min()
            && interval.max() <= n.domain().max()
            && n.weights().is_none_or(|w| w.iter().all(|&w| w > 0.0)) =>
        {
            n.points()
                .iter()
                .map(|p| Point3::new(p[0], p[1], p[2]))
                .collect()
        }
        // A circle, as far along the axis as it leans.
        (
            EdgeShape::Curve {
                curve: Curve::Circle(k),
                ..
            },
            _,
        ) => {
            let at = about(c, k.frame().origin()).1;
            let tilt = k.frame().z().cross(*c.frame().z()).length() * k.radius().mm();
            return [turn, [at - tilt, at + tilt]];
        }
        _ => return [turn, all],
    };
    let slop = stated(e);
    let (mut angles, mut over) = ([0.0_f64; 2], [f64::INFINITY, f64::NEG_INFINITY]);
    let mut first = None;
    let mut near = f64::INFINITY;
    for p in points {
        let (a, h, r) = about(c, p);
        let from = *first.get_or_insert(a);
        let by = (a - from + PI).rem_euclid(TAU) - PI;
        angles = [angles[0].min(by), angles[1].max(by)];
        over = [over[0].min(h), over[1].max(h)];
        near = near.min(r);
    }
    let Some(from) = first else {
        return [turn, all];
    };
    let wide = slop / c.radius().mm();
    if angles[1] - angles[0] >= PI - 1e-6 || near <= slop {
        return [turn, over];
    }
    [[from + angles[0] - wide, from + angles[1] + wide], over]
}

/// An open round's boundary: its rulings, and each other edge's box (angles, stretch along the
/// axis).
struct Round {
    radius: f64,
    tol: f64,
    rulings: Vec<Ruling>,
    others: Vec<[[f64; 2]; 2]>,
}

impl Round {
    /// The boundary of the round `open` is a piece of; `None` where it is not proved a cylinder.
    fn read(work: &Work<'_, '_>, open: FaceId) -> Option<Self> {
        let c = work.open_round(open)?;
        let pieces = work.round_pieces(open);
        let arcs = c.arcs();
        let (mut rulings, mut others) = (Vec::new(), Vec::new());
        for &piece in &pieces {
            let face = work.body.face(piece)?;
            let own = matches!(face.surface(), Surface::Cylinder(own) if own == c);
            for u in face.uses() {
                let e = u.edge();
                // A seam or a line between two pieces bounds nothing.
                let mut across = e.fins().map(|fin| fin.face).filter(|f| !pieces.contains(f));
                let Some(wall) = across.next() else {
                    continue;
                };
                let UseGeom::Pcurve { curve, interval } = u.geom() else {
                    return None;
                };
                let ends = line_ends(&e);
                let (hull, run) = if own {
                    let near = curve.enclose_boxed_over(interval.min(), interval.max());
                    let turn = [arcs.angle(near.x.lo), arcs.angle(near.x.hi)];
                    let run = ends.and_then(|ends| {
                        ruling(c, ends, (curve, *interval, u.sense()), stated(&e), work.tol)
                    });
                    ([turn, [near.y.lo, near.y.hi]], run)
                } else {
                    let run =
                        ends.and_then(|ends| ruling_by_line(c, face.surface(), &u, ends, work.tol));
                    (edge_box(c, &e), run)
                };
                let (Some(ends), Some(run), None) = (ends, run, across.next()) else {
                    others.push(hull);
                    continue;
                };
                rulings.push(Ruling {
                    wall,
                    ends,
                    angle: run.angle,
                    grows: run.grows,
                    stretch: run.stretch,
                    hull,
                    way: way(work, c, wall, ends),
                });
            }
        }
        Some(Self {
            radius: c.radius().mm(),
            tol: work.tol,
            rulings,
            others,
        })
    }

    /// The angle from the ruling `p` into the face round to the angle `at`.
    fn into(p: &Ruling, at: f64) -> f64 {
        (if p.grows { at - p.angle } else { p.angle - at }).rem_euclid(TAU)
    }

    /// Whether the plane moved in at `p` and the side at `q` across the face pass each other,
    /// nothing of the boundary between them where they face each other, and the square ends
    /// stand clear of the walls (module docs).
    fn pass(&self, (i, p): (usize, &Ruling), (j, q): (usize, &Ruling)) -> bool {
        let slack = self.tol / self.radius;
        let (most, sure) = (p.stretch.most(), q.stretch.sure());
        let along = [most[0].max(sure[0]), most[1].min(sure[1])];
        let Way::In(d) = p.way else {
            return false;
        };
        if i == j || p.grows == q.grows || along[1] - along[0] <= self.tol {
            return false;
        }
        let mut between = Self::into(p, q.angle);
        if between <= slack {
            between += TAU;
        }
        let gone = |d: f64| acos((d / self.radius).clamp(-1.0, 1.0));
        let passed = match q.way {
            Way::Unknown => false,
            Way::Stays => gone(d) >= between - slack,
            // Each square end's foot stands `d` from the axis at its ruling's angle: not in the
            // other wall, nor on the other's foot.
            Way::In(e) => {
                let c = cos(between);
                gone(d) + gone(e) >= between - slack
                    && d * c <= e
                    && e * c <= d
                    && sqrt((d * d + e * e - 2.0 * d * e * c).max(0.0)) > self.tol
            }
        };
        let clear = |turn: [f64; 2], over: [f64; 2]| {
            let start = Self::into(p, if p.grows { turn[0] } else { turn[1] });
            let end = start + (turn[1] - turn[0]);
            over[1] <= along[0] + self.tol
                || over[0] >= along[1] - self.tol
                || (start >= between - slack || end <= slack) && end - TAU <= slack
        };
        passed
            && self.others.iter().all(|&[turn, over]| clear(turn, over))
            && self
                .rulings
                .iter()
                .enumerate()
                .all(|(k, x)| k == i || k == j || clear(x.hull[0], x.hull[1]))
    }

    /// Which of the rulings' walls, moved in, end square because the walls across have passed
    /// them, all along (module docs).
    fn passing(&self) -> Vec<bool> {
        let moves = |r: &Ruling| matches!(r.way, Way::In(_));
        let mut on: Vec<bool> = self.rulings.iter().map(moves).collect();
        let all = || self.rulings.iter().enumerate();
        loop {
            let left: Vec<bool> = all()
                .map(|(i, p)| {
                    let across = all().filter(|&(j, q)| {
                        (q.way == Way::Stays || on.get(j) == Some(&true))
                            && self.pass((i, p), (j, q))
                    });
                    on.get(i) == Some(&true)
                        && covered(
                            p.stretch.most(),
                            across.map(|(_, q)| q.stretch.sure()),
                            self.tol,
                        )
                })
                .collect();
            if left == on {
                return on;
            }
            on = left;
        }
    }
}

/// Whether the stretches `by` cover `over`, no gap longer than `tol`: one of them at least, however
/// short `over` is.
fn covered(over: [f64; 2], by: impl Iterator<Item = [f64; 2]>, tol: f64) -> bool {
    let mut by: Vec<[f64; 2]> = by.collect();
    by.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let reached = by.iter().fold(
        over[0],
        |at, s| {
            if s[0] <= at + tol { at.max(s[1]) } else { at }
        },
    );
    !by.is_empty() && reached >= over[1] - tol
}

/// How `wall` moves beside the cylinder `c` along the ruling with the ends `ends`.
fn way(work: &Work<'_, '_>, c: &Cylinder, wall: FaceId, ends: [Point3; 2]) -> Way {
    let Some(new) = work.new.get(&wall) else {
        return Way::Stays;
    };
    let old = work.body.face(wall).map(scx_brep::Face::surface);
    if let (Some(Surface::Cylinder(old)), Surface::Cylinder(new)) = (old, new)
        && work.one_cylinder(old, c)
        && work.coaxial(c, new)
    {
        return Way::Stays;
    }
    let (Some((_, before)), Some((at, after))) = (old.and_then(plane), plane(new)) else {
        return Way::Unknown;
    };
    let (o, z) = (c.frame().origin(), *c.frame().z());
    let run = ends[1] - ends[0];
    let foot = o + z * (ends[0] - o).dot(z);
    let (Some(out), Some(before), Some(after)) = (
        (ends[0] - foot).normalized(),
        before.normalized(),
        after.normalized(),
    ) else {
        return Way::Unknown;
    };
    let reach = run.length().max(c.radius().mm());
    if before.cross(*out).length() * reach > work.tol
        || after.cross(*out).length() * reach > work.tol
    {
        return Way::Unknown;
    }
    let d = (at - foot).dot(*after) / out.dot(*after);
    if d < c.radius().mm() - work.tol {
        Way::In(d)
    } else {
        Way::Unknown
    }
}

impl Work<'_, '_> {
    /// Reads the shell's open net faces beside the straight edges of `changed` as the cylinders
    /// they are proved to be (module docs), into [`Work::rounds`].
    pub(super) fn read_open_rounds(
        &mut self,
        changed: &BTreeSet<EdgeId>,
    ) -> Result<(), LocalError> {
        let body = self.body;
        let mut nets = BTreeSet::new();
        for &e in changed {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            if line_ends(&edge).is_some() {
                nets.extend(edge.fins().map(|fin| fin.face).filter(|&f| {
                    self.open.contains(&f)
                        && !self.new.contains_key(&f)
                        && body
                            .face(f)
                            .is_some_and(|x| matches!(x.surface(), Surface::Nurbs(_)))
                }));
            }
        }
        // perf: one recognition per open net face beside a straight edge that moves, on every
        // such shell; [`Work::widen`] makes the same one to continue the face.
        for f in nets {
            let face = body.face(f).ok_or_else(|| absent(f.into()))?;
            let Some(over) = face.uv_box() else {
                continue;
            };
            let found = recognize_kinds(
                face.surface(),
                &over,
                self.res.zone_accuracy(),
                RecognizeKinds::Cylinder,
                self.budget,
                self.stop,
            )
            .map_err(LocalDefect::Surface)?;
            // What a stated exception left unread is no proof.
            if let Some(found) = found
                && found.owed.is_empty()
                && let Surface::Cylinder(c) = found.surface
            {
                self.rounds.insert(f, c);
            }
        }
        Ok(())
    }

    /// The cylinder the shell's open face `f` is, its own or the one its net is proved to be.
    pub(super) fn open_round(&self, f: FaceId) -> Option<&Cylinder> {
        if !self.open.contains(&f) {
            return None;
        }
        self.rounds
            .get(&f)
            .or_else(|| match self.body.face(f)?.surface() {
                Surface::Cylinder(c) => Some(c),
                _ => None,
            })
    }

    /// The open faces of the round `open` is a piece of: those on its cylinder that it reaches
    /// across edges between them, itself first.
    pub(super) fn round_pieces(&self, open: FaceId) -> Vec<FaceId> {
        let mut out = vec![open];
        let Some(c) = self.open_round(open) else {
            return out;
        };
        let mut next = 0;
        while let Some(face) = out.get(next).and_then(|&f| self.body.face(f)) {
            next += 1;
            for g in face
                .uses()
                .flat_map(|u| u.edge().fins().map(|fin| fin.face).collect::<Vec<_>>())
            {
                if !out.contains(&g) && self.open_round(g).is_some_and(|d| self.one_cylinder(c, d))
                {
                    out.push(g);
                }
            }
        }
        out
    }

    /// Refuses a wall that the walls across an open round pass, where no step ends it square: run on
    /// to the round it would stand through the wall that does end there (row `PF7356`; a cylinder
    /// a millionth off the round's own edges gave one wall of the two its step).
    // perf: the round read once more for each straight edge beside it without a step.
    pub(super) fn passed_have_steps(
        &self,
        changed: &BTreeSet<EdgeId>,
        steps: &[Step],
    ) -> Result<(), LocalError> {
        for &e in changed {
            if steps.iter().any(|s| s.edge == e) {
                continue;
            }
            let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
            let Some(at) = line_ends(&edge) else {
                continue;
            };
            let fins: Vec<FaceId> = edge.fins().map(|fin| fin.face).collect();
            let [a, b] = fins[..] else {
                continue;
            };
            for (open, wall) in [(a, b), (b, a)] {
                if self.new.contains_key(&wall) && self.passes_over(wall, open, at) {
                    let cause = GapCause::EdgeVanishes { edge: e };
                    return Err(gap(vec![wall, open], cause).into());
                }
            }
        }
        Ok(())
    }

    /// Whether the plane `wall`, moved in beside a shell's open cylinder round `open` it was
    /// tangent to along `at`, is passed there by the walls across the round, so that it ends
    /// square where the round begins (module docs).
    pub(super) fn passes_over(&self, wall: FaceId, open: FaceId, at: [Point3; 2]) -> bool {
        // perf: the round's edges read once for each straight edge between a shell's open round
        // and a plane that moves, pairs of its rulings against them.
        self.open.contains(&open)
            && Round::read(self, open).is_some_and(|round| {
                round
                    .passing()
                    .iter()
                    .zip(&round.rulings)
                    .any(|(&on, r)| on && r.wall == wall && r.ends == at)
            })
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_curve::Line2;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    /// The pcurve along the ruling at `u` from `a` to `b` over `[0, 1]`: a line, or the same
    /// straight ruling as a rational cubic, its height `a + (b - a) t` exactly, whose control
    /// points stand as far again past both ends.
    fn along(u: f64, [a, b]: [f64; 2], cubic: bool) -> Curve2 {
        let at = |v: f64| Point2::new(u, v);
        if !cubic {
            return Curve2::Line(Line2::through(at(a), at(b)).unwrap());
        }
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let d = b - a;
        let heights = [a, a + 2.0 * d, a - d, b];
        Curve2::Nurbs(Arc::new(
            NurbsCurve::<2>::new(
                knots,
                heights.map(|v| [u, v]).to_vec(),
                Some(vec![6.0, 1.0, 1.0, 6.0]),
            )
            .unwrap(),
        ))
    }

    /// A quarter round of 5, 30 long. One side moves in by 2 all along; across it the stretch
    /// `middle` moves in by 2 and the rest stays. Two ways of `acos(3 / 5)` pass over the
    /// quarter, one does not. `cubic` for the long edge's pcurve and the
    /// middle one's. Whether each of the two is passed.
    fn passed(middle: [f64; 2], cubic: [bool; 2], reversed: bool) -> [bool; 2] {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let c = Cylinder::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
        let quarter = 2.5 * PI;
        // The face runs from the ruling at 0 to the one a quarter on, on the left of its uses.
        let side = |face: u32, u: f64, [lo, hi]: [f64; 2], way: Way, cubic: bool| {
            let (over, sense) = (
                if (u > 0.0) == reversed {
                    [hi, lo]
                } else {
                    [lo, hi]
                },
                if reversed {
                    Sense::Reversed
                } else {
                    Sense::Forward
                },
            );
            let curve = along(u, over, cubic);
            let ends = over.map(|v| c.point(Point2::new(u, v)));
            let unit = Extent1d::new(0.0, 1.0).unwrap();
            let run = ruling(&c, ends, (&curve, unit, sense), 0.0, 1e-6).unwrap();
            let hull = curve.enclose_boxed_over(0.0, 1.0).y;
            Ruling {
                wall: FaceId::from_raw(face),
                ends,
                angle: run.angle,
                grows: run.grows,
                stretch: run.stretch,
                hull: [[run.angle; 2], [hull.lo, hull.hi]],
                way,
            }
        };
        let mut rulings = vec![
            side(0, 0.0, [0.0, 30.0], Way::In(3.0), cubic[0]),
            side(1, quarter, middle, Way::In(3.0), cubic[1]),
        ];
        for (face, rest) in [(2, [0.0, middle[0]]), (3, [middle[1], 30.0])] {
            if rest[1] > rest[0] {
                rulings.push(side(face, quarter, rest, Way::Stays, false));
            }
        }
        let turn = [0.0, 0.5 * PI];
        let round = Round {
            radius: 5.0,
            tol: 1e-6,
            rulings,
            others: vec![[turn, [0.0; 2]], [turn, [30.0; 2]]],
        };
        let on = round.passing();
        [on[0], on[1]]
    }

    /// A wall is credited with what its straight edge covers, not with what its pcurve's control
    /// points reach: a middle third does not stand for the whole length, on a line or on a cubic
    /// whose hull is the whole length, whichever way the edges are used.
    #[test]
    fn a_wall_covers_what_its_edge_runs_not_what_its_pcurve_s_hull_holds() {
        let hull = along(0.0, [10.0, 20.0], true).enclose_boxed_over(0.0, 1.0);
        assert!(hull.y.lo <= 0.0 && hull.y.hi >= 30.0);
        for cubic in [[false, false], [false, true], [true, false], [true, true]] {
            for reversed in [false, true] {
                assert_eq!(passed([10.0, 20.0], cubic, reversed), [false; 2]);
                assert_eq!(passed([0.0, 30.0], cubic, reversed), [true; 2]);
            }
        }
    }

    /// No edge is covered by nothing, however short, and none by a stretch known too loosely.
    #[test]
    fn a_short_edge_is_covered_only_by_a_wall_across_from_it() {
        let covers = |by: &[[f64; 2]]| covered([1.0, 1.0 + 5e-7], by.iter().copied(), 1e-6);
        assert!(!covers(&[]));
        assert!(covers(&[[0.0, 2.0]]));
        let loose = Stretch {
            ends: [0.0, 30.0],
            slop: 1e-3,
        };
        assert!(!covered([0.0, 30.0], [loose.sure()].into_iter(), 1e-6));
        assert!(covered(loose.sure(), [[0.0, 30.0]].into_iter(), 1e-6));
    }

    /// A line that is no ruling, or a use along another ruling than its line's or over another
    /// stretch, is none.
    #[test]
    fn a_ruling_s_line_follows_the_axis_and_its_use_runs_along_it() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let c = Cylinder::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
        let at = |u: f64, v: f64| c.point(Point2::new(u, v));
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let read = |ends: [Point3; 2], curve: &Curve2| {
            ruling(&c, ends, (curve, unit, Sense::Forward), 0.0, 1e-6).is_some()
        };
        for cubic in [false, true] {
            let curve = along(1.0, [10.0, 20.0], cubic);
            assert!(read([at(1.0, 10.0), at(1.0, 20.0)], &curve));
            assert!(!read([at(1.0, 10.0), at(1.1, 20.0)], &curve));
            assert!(!read([at(2.0, 10.0), at(2.0, 20.0)], &curve));
            assert!(!read([at(1.0, 0.0), at(1.0, 30.0)], &curve));
        }
        let slant = Line2::through(Point2::new(1.0, 10.0), Point2::new(1.1, 20.0)).unwrap();
        assert!(!read([at(1.0, 10.0), at(1.0, 20.0)], &Curve2::Line(slant)));
    }
}
