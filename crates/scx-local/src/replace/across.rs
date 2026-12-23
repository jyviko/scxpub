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
//!   boundary between, and the two ways add up to the round there;
//! - each of those, where its wall moves, is such an edge itself, so both walls end square or
//!   neither does;
//! - a wall across that moves otherwise than a tangent plane moved in (a curved one, a plane that
//!   turns or moves off) has an unknown way, and proves nothing. A side that stays goes no way,
//!   nor does another piece of the round's cylinder, offset about its axis;
//! - each square end stands clear of the other wall's inset.

use core::f64::consts::TAU;

use scx_brep::{EdgeShape, FaceId, UseGeom};
use scx_curve::Curve;
use scx_num::fmath::{acos, cos};
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, sqrt};
use scx_surface::{Cylinder, Surface};

use super::Work;
use super::flip::plane;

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
    /// The stretch along the axis.
    over: [f64; 2],
    way: Way,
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
    /// The boundary of `open`, a cylinder face; `None` for another.
    fn read(work: &Work<'_, '_>, open: FaceId) -> Option<Self> {
        let face = work.body.face(open)?;
        let Surface::Cylinder(c) = face.surface() else {
            return None;
        };
        let arcs = c.arcs();
        let (mut rulings, mut others) = (Vec::new(), Vec::new());
        for u in face.uses() {
            let mut across = u.edge().fins().map(|fin| fin.face).filter(|&f| f != open);
            // A seam bounds nothing: the face is on both its sides.
            let Some(wall) = across.next() else {
                continue;
            };
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                return None;
            };
            let near = curve.enclose_boxed_over(interval.min(), interval.max());
            let over = [near.y.lo, near.y.hi];
            let turn = [arcs.angle(near.x.lo), arcs.angle(near.x.hi)];
            let ends = match u.edge().shape() {
                EdgeShape::Curve {
                    curve: Curve::Line(l),
                    interval,
                } => Some([l.point(interval.min()), l.point(interval.max())]),
                _ => None,
            };
            let (Some(ends), None) = (ends, across.next()) else {
                others.push([turn, over]);
                continue;
            };
            // The face is on the left of a forward use, seen from the surface's front.
            let up = curve.point(interval.max()).y > curve.point(interval.min()).y;
            rulings.push(Ruling {
                wall,
                ends,
                angle: arcs.angle(curve.point(interval.mid()).x),
                grows: up != (u.sense() == Sense::Forward),
                over,
                way: way(work, c, wall, ends),
            });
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
        let along = [p.over[0].max(q.over[0]), p.over[1].min(q.over[1])];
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
                .all(|(k, x)| k == i || k == j || clear([x.angle; 2], x.over))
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
                        && covered(p.over, across.map(|(_, q)| q.over), self.tol)
                })
                .collect();
            if left == on {
                return on;
            }
            on = left;
        }
    }
}

/// Whether the stretches `by` cover `over` within `tol`.
fn covered(over: [f64; 2], by: impl Iterator<Item = [f64; 2]>, tol: f64) -> bool {
    let mut by: Vec<[f64; 2]> = by.collect();
    by.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let reached = by.iter().fold(
        over[0],
        |at, s| {
            if s[0] <= at + tol { at.max(s[1]) } else { at }
        },
    );
    reached >= over[1] - tol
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
