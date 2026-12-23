// Written for solidcorex. Apache-2.0.
//! Contacts of two shells along the rims of faces that share a vertex (row `PF6988`).
//!
//! Before two faces are handed to the intersector the strips beside their rims are cut off: a
//! point there is within the allowance `a` of a rim, so no crossing. A contact may be there all
//! the same: a void's edge from the shared vertex lying in the skin. So every edge of either face
//! is asked against the other face by distance ([`curve_contact`], bracketed both ways).
//!
//! **What it proves.** A point of both faces that a strip took is within `a` of an edge. Where
//! faces touch without meeting, that edge may be up to `2 a` from the other face. So:
//! - within `a` of the other face the edge touches it;
//! - farther than `2 a` it leaves nothing in its strip;
//! - between the two the pair is undecided.
//!
//! **An edge from a shared vertex** starts at the other face, and near the vertex is the vertex's
//! own ([`super::kept`]). From where it leaves that ball it is cut into stretches, each twice as far
//! from its end as the one before, and the least distance of each is bracketed. The edge has left
//! where each stretch's least is proved past the one's before, and above zero, up to a stretch past
//! `2 a`; what is left of it is then asked as any other edge. A departure at the angle `theta` takes
//! `log2(2 a / (r theta))` stretches from the ball's radius `r`, however shallow.
//! - A straight edge and a flat face: the edge's height over the plane is linear, so where it is above
//!   zero as the edge leaves the ball and past `2 a` at its far end, it has left, with no search.
//! - An edge whose far end is within `a` never left: a touch.
//! - An edge lying on the face to rounding past the ball, or proved within `a` and no farther than
//!   before, is a touch: it runs along the face, or comes back to it.
//! - An edge whose stretches prove neither is undecided.

use scx_bodyq::{ContactError, CurveGap, curve_contact};
use scx_brep::{Brep, EdgeId, Face};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_surface::{Aim, Bracket, Short, Surface};

use super::{Bound, Corner, Halt, Why, box_far, boxed};
use crate::gaps::NEAR;

/// The most stretches one edge is cut into: 64 doublings span every ratio of lengths a body holds.
const STRETCHES: usize = 64;

/// How far from an edge's end its last point is read, as a share of the edge.
const LAST: f64 = 1.0 / (1_u64 << 30) as f64;

/// What the rims of a pair prove (module doc).
#[derive(Clone, Copy, Debug)]
pub(super) enum Rims {
    /// Nothing within the allowance of both faces lies beside a rim, but at the shared vertices.
    Clear,
    /// This point of one face's rim is within the allowance of the other face.
    Touch(Point3),
    /// Neither was proved.
    Open(Why),
}

/// The rims of `faces` (their edges in `bounds`), which share the vertices `corners`, asked against
/// each other (module doc). `size` is the body's largest coordinate.
// perf: PF6988: a certified distance search or two for each edge of the pair near the other face, and
// about a dozen for one that leaves a shared vertex.
pub(super) fn ask(
    body: &Brep,
    faces: [Face<'_>; 2],
    bounds: [&[Bound<'_>]; 2],
    corners: &[Corner],
    [allowed, size]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Rims, Halt> {
    let [a, b] = faces;
    let mut open = None;
    for (mine, other) in bounds.into_iter().zip([b, a]) {
        let near = other.bounding_box();
        for bd in mine {
            let [x, y, z] = &bd.bx;
            let apart = near.is_some_and(|n| {
                [
                    (x, n.min().x, n.max().x),
                    (y, n.min().y, n.max().y),
                    (z, n.min().z, n.max().z),
                ]
                .iter()
                .any(|&(i, lo, hi)| (lo - i.hi).max(i.lo - hi) > 3.0 * allowed)
            });
            if apart {
                continue;
            }
            let mut edge = Rim {
                body,
                bd,
                other,
                corners,
                allowed,
                // What a point's own search resolves at this size ([`Aim::finest`]).
                floor: match Aim::finest(size) {
                    Aim::Width(w) => w,
                    _ => NEAR * allowed,
                },
                budget: &mut *budget,
                stop,
            };
            match edge.ask()? {
                Rims::Clear => {}
                Rims::Open(why) => open = open.or(Some(why)),
                touch @ Rims::Touch(_) => return Ok(touch),
            }
        }
    }
    Ok(open.map_or(Rims::Clear, Rims::Open))
}

/// An edge of one face against the other face.
struct Rim<'a, 'w> {
    body: &'a Brep,
    bd: &'a Bound<'a>,
    other: Face<'a>,
    corners: &'a [Corner],
    allowed: f64,
    floor: f64,
    budget: &'w mut Budget,
    stop: &'a Stop,
}

impl Rim<'_, '_> {
    /// The verdict on the whole edge.
    fn ask(&mut self) -> Result<Rims, Halt> {
        let (lo, hi) = (self.bd.over.min(), self.bd.over.max());
        let id: EdgeId = self.bd.edge;
        let Some(edge) = self.body.edge(id) else {
            return Err(Halt::Enclosure);
        };
        // The radius each end's vertex holds, where the faces share it.
        let held = [edge.start().id(), edge.end().id()].map(|v| {
            let c = self.corners.iter().find(|c| c.vertex == v)?;
            Some((c.at, c.reach + self.allowed))
        });
        let mid = 0.5 * (lo + hi);
        match held {
            [None, None] => self.whole(lo, hi),
            [Some(q), None] => self.leaving(q, lo, hi),
            [None, Some(q)] => self.leaving(q, hi, lo),
            [Some(p), Some(q)] => match self.leaving(p, lo, mid)? {
                Rims::Clear => self.leaving(q, hi, mid),
                open @ Rims::Open(_) => match self.leaving(q, hi, mid)? {
                    touch @ Rims::Touch(_) => Ok(touch),
                    _ => Ok(open),
                },
                touch @ Rims::Touch(_) => Ok(touch),
            },
        }
    }

    /// The least distance of the edge between the parameters `s` and `t` from the other face, as
    /// far as the search gets to `aim`.
    fn near(&mut self, s: f64, t: f64, aim: Aim) -> Result<CurveGap, Halt> {
        let over = Extent1d::new(s.min(t), s.max(t)).ok_or(Halt::Enclosure)?;
        let faces = [self.other.id()];
        let (curve, body) = (self.bd.curve, self.body);
        match curve_contact(curve, over, body, &faces, &[], aim, self.budget, self.stop) {
            Ok(near) => Ok(near),
            Err(ContactError::Short { reached, why }) => match why {
                Short::Stopped => Err(Halt::Cancelled),
                Short::Exhausted(_) => Err(Halt::Exhausted),
                _ => Ok(reached),
            },
            Err(ContactError::Query(e)) => Err(e.into()),
        }
    }

    /// `allowance` asked to the width a verdict leaves open ([`NEAR`]).
    fn against(&self, allowance: f64) -> Aim {
        Aim::Decide {
            allowance,
            width: (NEAR * self.allowed).max(self.floor),
        }
    }

    /// The point that proves a touch: within the allowance, and no shared vertex's own.
    fn touch(&self, near: &CurveGap) -> Option<Point3> {
        let at = near.witness?.on_curve;
        let free = |c: &Corner| (at - c.at).length() > c.reach + self.allowed;
        (near.gap.upper() <= self.allowed && self.corners.iter().all(free)).then_some(at)
    }

    /// The verdict on a part of the edge that does not start at a shared vertex.
    fn whole(&mut self, s: f64, t: f64) -> Result<Rims, Halt> {
        let far = self.near(s, t, self.against(2.0 * self.allowed))?;
        if far.gap.lower() > 2.0 * self.allowed {
            return Ok(Rims::Clear);
        }
        let near = self.near(s, t, self.against(self.allowed))?;
        Ok(self
            .touch(&near)
            .map_or(Rims::Open(Why::AtAllowance), Rims::Touch))
    }

    /// The bracket on a stretch, past `2 a` or to a quarter of itself: an edge twice as far on the
    /// next stretch is then proved farther. No finer than the search resolves; an edge tangent to
    /// the face starts out that near.
    fn stretch(&mut self, s: f64, t: f64) -> Result<CurveGap, Halt> {
        let mut near = self.near(s, t, self.against(2.0 * self.allowed))?;
        while near.gap.lower() <= 2.0 * self.allowed {
            let want = (0.25 * near.gap.upper()).max(self.floor);
            if near.gap.width() <= want {
                break;
            }
            let finer = self.near(s, t, Aim::Width(want))?;
            // A search that cannot get there ends where it is.
            if finer.gap.width() > want {
                return Ok(finer);
            }
            near = finer;
        }
        Ok(near)
    }

    /// Whether the edge from `s` to `t` is a line that leaves the other face's plane, from off it at `s`
    /// to past `2 a` at `t` (module doc).
    // perf: PF6988: two heights in place of a search a stretch, on a line that leaves a flat face.
    fn over_a_plane(&self, s: f64, t: f64) -> bool {
        let (Curve::Line(_), Surface::Plane(plane)) = (self.bd.curve, self.other.surface()) else {
            return false;
        };
        let (n, o) = (plane.frame().z().as_vec(), plane.frame().origin());
        let height = |s: f64| {
            let p = self.bd.curve.point(s);
            let err = 64.0 * f64::EPSILON * (p.to_vec().length() + o.to_vec().length());
            ((p - o).dot(n), err)
        };
        let ((h0, e0), (h1, e1)) = (height(s), height(t));
        h0.signum() == h1.signum()
            && h0.abs() > e0
            && h1.abs() - e1 > h0.abs() + e0
            && h1.abs() - e1 > 2.0 * self.allowed
    }

    /// The verdict on the edge from its end `from`, at the shared vertex `q` that holds `held` about
    /// it, to `to`.
    fn leaving(&mut self, (q, held): (Point3, f64), from: f64, to: f64) -> Result<Rims, Halt> {
        let at = |f: f64| from + (to - from) * f;
        let inside = |f: f64| {
            let (s, t) = (from.min(at(f)), from.max(at(f)));
            s < t && box_far(q, &boxed(self.bd.curve.enclose_over(s, t))) <= held
        };
        if inside(1.0) {
            return Ok(Rims::Clear);
        }
        // The share of the way the vertex holds.
        let (mut first, mut past) = (0.0, 1.0);
        for _ in 0..60 {
            let f = 0.5 * (first + past);
            if inside(f) { first = f } else { past = f }
        }
        if first <= 0.0 {
            return Ok(Rims::Open(Why::Enclosure));
        }
        if self.over_a_plane(at(first), to) {
            return Ok(Rims::Clear);
        }
        let end = self.near(at(1.0 - LAST), to, self.against(self.allowed))?;
        if let Some(p) = self.touch(&end) {
            return Ok(Rims::Touch(p));
        }
        let mut before: Option<Bracket> = None;
        for _ in 0..STRETCHES {
            let last = 2.0 * first >= 1.0;
            let next = if last { to } else { at(2.0 * first) };
            let near = self.stretch(at(first), next)?;
            if near.gap.lower() > 2.0 * self.allowed {
                return if last {
                    Ok(Rims::Clear)
                } else {
                    self.whole(next, to)
                };
            }
            let back = before.is_some_and(|b| near.gap.upper() <= b.lower());
            if (back || near.gap.upper() <= self.floor)
                && let Some(p) = self.touch(&near)
            {
                return Ok(Rims::Touch(p));
            }
            let farther = before.is_none_or(|b| near.gap.lower() > b.upper());
            if !farther || near.gap.lower() <= 0.0 {
                return Ok(Rims::Open(Why::AtAllowance));
            }
            if last {
                // It leaves all the way: past `2 a` at its end, or it ends before that.
                let end = self.near(at(1.0 - LAST), to, self.against(2.0 * self.allowed))?;
                return Ok(if end.gap.lower() > 2.0 * self.allowed {
                    Rims::Clear
                } else {
                    Rims::Open(Why::AtAllowance)
                });
            }
            before = Some(near.gap);
            first *= 2.0;
        }
        Ok(Rims::Open(Why::Ceiling))
    }
}
