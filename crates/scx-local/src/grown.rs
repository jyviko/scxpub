// Written for solidcorex. Apache-2.0.
//! What a Delete Face that refuses may take along: the queries the pin's grown pick reads
//! (SolidCraft `kernel-solidcore/src/delete_face.rs`, `delete_faces_grown`, PF4915). The
//! policy itself (which rule first, the retry with the larger pick) is the app's; these only
//! answer which faces each rule would add.
//!
//! - [`stranded_faces`] (the pin's `stranded_faces`, #23699): faces the pick leaves bordering
//!   it with at most one other face to meet, which nothing can close against.
//! - [`emptied_rounds`] (the pin's `emptied_rounds` over `Gap::emptied`): the neighbours the
//!   closure shrinks to fewer than three corners, round by round.
//! - [`fallen_lump`] (the pin's `fallen_lump`): the rest of a boss or pocket that no longer
//!   closes round once the pick goes, decided by [`stands`].
//! - [`stands`] and [`open_direction`] (the pin's `solidcore_ops::lump::stands` over
//!   `solidcore::open_direction`): whether a lump short of some faces still closes round.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::budget::Budget;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::LocalError;

/// How one face of a lump bounds it ([`stands`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum LumpBound {
    /// A plane, with its outward normal (out of the material).
    Plane {
        /// The outward normal.
        n: Vec3,
    },
    /// The face a boss stands on (or a pocket opens into), with its own outward normal: it
    /// bounds the lump from the other side.
    Base {
        /// The base face's outward normal.
        n: Vec3,
    },
    /// A cylinder (or any face that lets only its axis through), with its axis's direction.
    Axis {
        /// The axis's direction.
        a: Vec3,
    },
    /// Any other face: it closes every direction.
    Closed,
}

/// A unit direction leaving a lump bounded by `bounds` without crossing any of them, or
/// `None` where it closes round (the pin's `solidcore::open_direction`). `tol` bounds the
/// sine of an angle: a direction within it of a plane runs along the plane, which does not
/// close it. No bounds at all are open.
///
/// Each bound rules directions out: a plane those that point out through it (a base those
/// that point into it), a cylinder all but its axis, any other face every direction. The
/// directions left are a polyhedral cone; when it holds one it holds one on an edge of it:
/// the negated normal of one plane, or the line where two planes (or one and a coordinate
/// plane) cross. Those are tried, the pin's order.
#[must_use]
pub fn open_direction(bounds: &[LumpBound], tol: f64) -> Option<Vec3> {
    let mut normals = Vec::new();
    let mut axes = Vec::new();
    for b in bounds {
        match *b {
            LumpBound::Plane { n } => normals.push(n.normalized()?.as_vec()),
            LumpBound::Base { n } => normals.push(-n.normalized()?.as_vec()),
            LumpBound::Axis { a } => axes.push(a.normalized()?.as_vec()),
            LumpBound::Closed => return None,
        }
    }
    let fits = |d: Vec3| {
        normals.iter().all(|n| n.dot(d) <= tol) && axes.iter().all(|a| a.cross(d).length() <= tol)
    };
    let mut tries: Vec<Vec3> = Vec::new();
    if let Some(a) = axes.first() {
        tries.extend([*a, -*a]);
    } else if normals.is_empty() {
        return Some(Vec3::new(0.0, 0.0, 1.0));
    } else {
        let world = [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ];
        for (i, n) in normals.iter().enumerate() {
            tries.push(-*n);
            let across = normals.iter().skip(i + 1).chain(&world);
            tries.extend(
                across
                    .filter_map(|m| {
                        n.cross(*m)
                            .normalized()
                            .map(scx_num::math::UnitVec3::as_vec)
                    })
                    .flat_map(|d| [d, -d]),
            );
        }
    }
    tries.into_iter().find(|d| fits(*d))
}

/// Whether a boss or pocket bounded by `bounds` (its faces left, each with its outward
/// normal, and its bases) still closes round: no direction leaves it without crossing one
/// ([`open_direction`]; `tol` bounds a sine). The pin's `solidcore_ops::lump::stands`.
#[must_use]
pub fn stands(bounds: &[LumpBound], tol: f64) -> bool {
    open_direction(bounds, tol).is_none()
}

/// The edges each face's loops use, in loop order, by face (each face once per edge use).
fn face_loops(body: &Brep) -> BTreeMap<FaceId, Vec<Vec<EdgeId>>> {
    body.faces()
        .map(|f| {
            let loops = f
                .record()
                .loops
                .iter()
                .map(|l| l.uses.iter().map(|u| u.edge).collect())
                .collect();
            (f.id(), loops)
        })
        .collect()
}

/// The faces on each edge, by edge, from [`face_loops`].
fn edge_faces(loops: &BTreeMap<FaceId, Vec<Vec<EdgeId>>>) -> BTreeMap<EdgeId, Vec<FaceId>> {
    let mut out: BTreeMap<EdgeId, Vec<FaceId>> = BTreeMap::new();
    for (&f, ls) in loops {
        for &e in ls.iter().flatten() {
            let on = out.entry(e).or_default();
            if !on.contains(&f) {
                on.push(f);
            }
        }
    }
    out
}

/// The faces `picked` leaves bordering it with at most one other face to meet: every edge
/// of theirs off the pick is shared with one face at most, so nothing closes the gap against
/// them (the last side of a wall whose top, ends and other side are picked, #23699). The pin's
/// `stranded_faces`; faces of `picked` not in `body` are ignored. In id order.
#[must_use]
pub fn stranded_faces(body: &Brep, picked: &[FaceId]) -> Vec<FaceId> {
    let del: BTreeSet<FaceId> = picked.iter().copied().collect();
    let loops = face_loops(body);
    let owners = edge_faces(&loops);
    loops
        .iter()
        .filter(|(f, _)| !del.contains(f))
        .filter(|&(f, ls)| {
            let across = || {
                ls.iter()
                    .flatten()
                    .filter_map(|e| owners.get(e))
                    .flatten()
                    .copied()
                    .filter(|g| g != f)
            };
            let met: BTreeSet<FaceId> = across().filter(|g| !del.contains(g)).collect();
            across().any(|g| del.contains(&g)) && met.len() <= 1
        })
        .map(|(f, _)| *f)
        .collect()
}

/// The sine bound [`fallen_lump`] decides [`stands`] with: the pin's (`fallen_lump`,
/// `lump::stands(&bounds, 1e-6)`).
const LUMP_SINE: f64 = 1e-6;

/// The rest of the boss or pocket `picked` is on, where what is left of it cannot stand (the
/// pin's `fallen_lump`): its faces reached from the pick across edges, never across a
/// footprint (an edge of a hole loop of the face across), bounded by whole hole loops of
/// faces outside it (its bases), and no longer closing round with them ([`stands`]). It stays
/// well inside the body: at most half the body's span across ([`Brep::span`]), leaving it at
/// least 4 faces. The faces added to the pick, in id order; `None` where any of that fails.
///
/// A loop is a hole where it bounds its face from inside ([`scx_brep::LoopRecord::is_outer`]
/// proved false); the pin reads a record loop after the first as one.
#[must_use]
pub fn fallen_lump(body: &Brep, picked: &[FaceId]) -> Option<Vec<FaceId>> {
    let del: BTreeSet<FaceId> = picked.iter().copied().collect();
    if del.iter().any(|f| body.face(*f).is_none()) {
        return None;
    }
    let n = body.faces().len();
    // Each face's loops, each with whether it is a hole of its face.
    let mut loops: BTreeMap<FaceId, Vec<(bool, Vec<EdgeId>)>> = BTreeMap::new();
    for f in body.faces() {
        let s = f.surface();
        let ls = f
            .record()
            .loops
            .iter()
            .map(|l| {
                (
                    l.is_outer(s) == Some(false),
                    l.uses.iter().map(|u| u.edge).collect(),
                )
            })
            .collect();
        loops.insert(f.id(), ls);
    }
    // Who uses each edge: (face, loop).
    let mut owners: BTreeMap<EdgeId, Vec<(FaceId, usize)>> = BTreeMap::new();
    for (&f, ls) in &loops {
        for (k, (_, es)) in ls.iter().enumerate() {
            for &e in es {
                owners.entry(e).or_default().push((f, k));
            }
        }
    }
    let hole = |g: FaceId, k: usize| loops.get(&g).and_then(|ls| ls.get(k)).is_some_and(|l| l.0);
    let edges_of = |f: FaceId| {
        loops
            .get(&f)
            .into_iter()
            .flatten()
            .flat_map(|l| l.1.iter().copied())
    };
    let mut lump: BTreeSet<FaceId> = del.clone();
    let mut bases: BTreeSet<(FaceId, usize)> = BTreeSet::new();
    let mut todo: Vec<FaceId> = del.iter().copied().collect();
    while let Some(f) = todo.pop() {
        for e in edges_of(f) {
            for &(g, k) in owners.get(&e).into_iter().flatten() {
                if g == f || lump.contains(&g) {
                    continue;
                }
                if hole(g, k) {
                    bases.insert((g, k));
                } else if lump.insert(g) {
                    if lump.len() + 4 > n {
                        return None;
                    }
                    todo.push(g);
                }
            }
        }
    }
    let foot_free = bases.iter().all(|&(g, k)| {
        !lump.contains(&g)
            && loops
                .get(&g)
                .and_then(|ls| ls.get(k))
                .into_iter()
                .flat_map(|l| &l.1)
                .all(|e| {
                    owners
                        .get(e)
                        .is_some_and(|os| os.iter().any(|(h, _)| lump.contains(h)))
                })
    });
    if bases.is_empty() || !foot_free || lump.len() == del.len() {
        return None;
    }
    // By the edges' curves, not their ends: a circle edge has one vertex.
    let mut span: Option<scx_num::extent3d::Extent3d> = None;
    for e in lump.iter().flat_map(|&f| edges_of(f)) {
        let b = body.edge(e)?.curve_box()?;
        span = Some(span.map_or(b, |s| s.union(b)));
    }
    let span = span?;
    if (span.max() - span.min()).length() > 0.5 * body.span() {
        return None;
    }
    let bound = |f: FaceId, base: bool| -> Option<LumpBound> {
        let face = body.face(f)?;
        Some(match face.surface() {
            Surface::Plane(_) => {
                let (_, n) = crate::outward_normal(body, f)?;
                if base {
                    LumpBound::Base { n }
                } else {
                    LumpBound::Plane { n }
                }
            }
            Surface::Cylinder(c) if !base => LumpBound::Axis {
                a: c.frame().z().as_vec(),
            },
            _ => LumpBound::Closed,
        })
    };
    let mut bounds = Vec::new();
    for &f in lump.iter().filter(|f| !del.contains(f)) {
        bounds.push(bound(f, false)?);
    }
    for &(g, _) in &bases {
        bounds.push(bound(g, true)?);
    }
    if stands(&bounds, LUMP_SINE) {
        return None;
    }
    Some(lump.difference(&del).copied().collect())
}

/// The faces the emptied rule adds to `picked`, round by round (at most 3, the pin's
/// `emptied_rounds`): each round the planar neighbours the closure of the selection so far
/// shrinks to fewer than three corners ([`emptied`]), added to it; each entry is every face
/// added so far, in id order. It stops at a round that adds nothing or would leave the body
/// no face. Empty where the pick has a face not in `body`. One budget ([`Cx::budget`]) is
/// drawn on by every round's plans, the last round's included: running out in any round is
/// the error below, never the rounds before it.
///
/// # Errors
///
/// [`LocalError::Stopped`] when the stop flag was set; a defect (the budget exhausted among
/// them) or a Boolean's or sew's failure in the closure's plan, as it is: a partial answer
/// could change which rule of the grown pick wins.
pub fn emptied_rounds(
    body: &Brep,
    picked: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Vec<Vec<FaceId>>, LocalError> {
    let del: BTreeSet<FaceId> = picked.iter().copied().collect();
    let n = body.faces().len();
    let mut set = del.clone();
    let mut rounds = Vec::new();
    // one budget for the whole query, every round's plans drawing on it (a round never
    // starts afresh: the last round, the one that finds nothing more, is paid for too)
    let mut budget = cx.budget();
    for _ in 0..3 {
        let more = emptied(body, &set, &mut budget, cx)?;
        if more.is_empty() || set.len() + more.len() >= n {
            break;
        }
        set.extend(more);
        rounds.push(set.difference(&del).copied().collect());
    }
    Ok(rounds)
}

/// The planar neighbours of `set` that its gap's closure shrinks to nothing (the pin's
/// `Gap::emptied`): every loop had three or more distinct corners and has fewer once the
/// vertices move where the closure puts them ([`crate::delete::closure_moves`]: the plan's
/// own choice where a part of the gap closes, an unambiguous candidate collapse where it is
/// refused, every independent part read) and the corners on the gap alone go. A loop of
/// round edges (a counterbore's floor) has fewer to start with and never counts. Corners are
/// one within a millionth of the body's span ([`Brep::span`]; the pin's `key` at ten times
/// `size * 1e-7`), grouped by distance ([`distinct`]) where the pin rounds them to a grid.
fn emptied(
    body: &Brep,
    set: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<FaceId>, LocalError> {
    let moved = crate::delete::closure_moves(body, set, budget, cx)?;
    let q = body.span() * 1e-6;
    let gone = |v: VertexId| {
        body.vertex(v)
            .is_none_or(|x| x.edges().all(|e| e.fins().any(|f| set.contains(&f.face))))
    };
    // the pin's `planes`: the gap's planar neighbours
    let neighbours: BTreeSet<FaceId> = set
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(|f| f.uses().collect::<Vec<_>>())
        .filter_map(|u| body.edge(u.record().edge))
        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        .filter(|f| !set.contains(f))
        .collect();
    let mut out = BTreeSet::new();
    for face in neighbours.iter().filter_map(|&f| body.face(f)) {
        if !matches!(face.surface(), Surface::Plane(_)) {
            continue;
        }
        let loops = &face.record().loops;
        let shrinks = !loops.is_empty()
            && loops.iter().all(|l| {
                let vertices: Vec<VertexId> = l
                    .uses
                    .iter()
                    .filter_map(|u| body.edge(u.edge))
                    .flat_map(|e| e.geometry().ends)
                    .collect();
                let before = vertices
                    .iter()
                    .filter_map(|&v| body.vertex(v))
                    .map(scx_brep::Vertex::point);
                let after = vertices.iter().filter_map(|&v| match moved.get(&v) {
                    Some(p) => Some(*p),
                    None if gone(v) => None,
                    None => body.vertex(v).map(scx_brep::Vertex::point),
                });
                distinct(before, q) >= 3 && distinct(after, q) < 3
            });
        if shrinks {
            out.insert(face.id());
        }
    }
    Ok(out)
}

/// How many representatives a greedy pass over `points` keeps: a point is kept when it is
/// farther than `q` from every point kept before it, so the kept ones are pairwise farther
/// apart than `q`. Which and how many are kept can depend on the order (points at 0, 0.75q
/// and 1.5q keep two starting from 0, one starting from the middle).
fn distinct(points: impl Iterator<Item = Point3>, q: f64) -> usize {
    let mut seen: Vec<Point3> = Vec::new();
    for p in points {
        if seen.iter().all(|s| s.distance(p) > q) {
            seen.push(p);
        }
    }
    seen.len()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use super::{LumpBound, open_direction, stands};
    use scx_num::vector3d::Vec3;

    fn plane(x: f64, y: f64, z: f64) -> LumpBound {
        LumpBound::Plane {
            n: Vec3::new(x, y, z),
        }
    }

    /// The pin's `a_box_boss_closes_and_opens_where_a_side_or_its_top_is_missing`
    /// (`open_direction.rs`): the boss's faces and its base, the base seen from the boss.
    #[test]
    fn a_box_boss_closes_and_opens_where_a_side_or_its_top_is_missing() {
        let all = [
            plane(1.0, 0.0, 0.0),
            plane(-1.0, 0.0, 0.0),
            plane(0.0, 1.0, 0.0),
            plane(0.0, -1.0, 0.0),
            plane(0.0, 0.0, 1.0),
            plane(0.0, 0.0, -1.0),
        ];
        assert_eq!(open_direction(&all, 1e-9), None);
        for k in 0..5 {
            let short: Vec<LumpBound> = all
                .iter()
                .enumerate()
                .filter(|(i, _)| *i != k)
                .map(|(_, b)| *b)
                .collect();
            let d = open_direction(&short, 1e-9).unwrap_or_else(|| panic!("{k}"));
            let LumpBound::Plane { n } = all[k] else {
                panic!("{k}")
            };
            assert!(n.dot(d) > 0.5, "{k}: {d:?}");
        }
    }

    /// The pin's `a_tetra_short_of_a_face_is_open_and_whole_is_closed`.
    #[test]
    fn a_tetra_short_of_a_face_is_open_and_whole_is_closed() {
        let sides = [
            plane(0.0, -2.0, 1.0),
            plane(2.0, 1.0, 1.0),
            plane(-2.0, 1.0, 1.0),
            plane(0.0, 0.0, -1.0),
        ];
        assert_eq!(open_direction(&sides, 1e-9), None);
        assert!(open_direction(&sides[1..], 1e-9).is_some());
    }

    /// The pin's `a_pin_is_open_without_its_wall_or_its_top_and_a_dome_closes`, and
    /// `a_pin_short_of_its_top_falls_and_whole_stands` (`solidcore-ops` `lump.rs`), the base
    /// given as a base.
    #[test]
    fn a_pin_is_open_without_its_wall_or_its_top_and_a_dome_closes() {
        let (wall, top, base) = (
            LumpBound::Axis {
                a: Vec3::new(0.0, 0.0, 1.0),
            },
            plane(0.0, 0.0, 1.0),
            LumpBound::Base {
                n: Vec3::new(0.0, 0.0, 1.0),
            },
        );
        assert_eq!(open_direction(&[wall, top, base], 1e-9), None);
        assert_eq!(
            open_direction(&[wall, base], 1e-9),
            Some(Vec3::new(0.0, 0.0, 1.0))
        );
        assert!(open_direction(&[top, base], 1e-9).is_some_and(|d| d.z.abs() < 1e-9));
        assert_eq!(open_direction(&[LumpBound::Closed, base], 1e-9), None);
        assert!(stands(&[wall, top, base], 1e-9));
        assert!(!stands(&[wall, base], 1e-9));
        assert!(stands(&[LumpBound::Closed, base], 1e-9));
    }

    /// The pin's `a_hex_prism_short_of_a_side_still_closes_and_short_of_two_opens`: the two
    /// sides beside a missing one lean over the gap.
    #[test]
    fn a_hex_prism_short_of_a_side_still_closes_and_short_of_two_opens() {
        let h = 3f64.sqrt() / 2.0;
        let mut sides = vec![
            plane(1.0, 0.0, 0.0),
            plane(0.5, h, 0.0),
            plane(-0.5, h, 0.0),
            plane(-1.0, 0.0, 0.0),
            plane(-0.5, -h, 0.0),
            plane(0.5, -h, 0.0),
            plane(0.0, 0.0, 1.0),
            plane(0.0, 0.0, -1.0),
        ];
        assert_eq!(open_direction(&sides, 1e-9), None);
        sides.remove(0);
        assert_eq!(open_direction(&sides, 1e-9), None);
        sides.remove(0);
        assert!(open_direction(&sides, 1e-9).is_some());
    }

    /// The plate with four V notches through its front at x = 9, 23, 37, 51 (as
    /// `tests/delete_grown.rs` `four_notches`): the body, one wall of each notch and the other
    /// walls, each in id order.
    fn four_notches() -> (scx_brep::Brep, Vec<scx_brep::FaceId>, Vec<scx_brep::FaceId>) {
        use scx_brep::op::PlainCx;
        use scx_num::budget::{Budget, Stop};
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_num::vector3d::Point3;
        let p3 = |p: [f64; 3]| Point3::new(p[0], p[1], p[2]);
        let d = scx_brep::Document::default();
        let up = Vec3::new(0.0, 0.0, 1.0);
        let frame = Frame::new(Point3::ORIGIN, up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let size = [60.0, 40.0, 10.0].map(Length::from_mm);
        let mut body = scx_make::block(&frame, size, &mut PlainCx::new().cx(&d))
            .unwrap()
            .body;
        let at = [9.0, 23.0, 37.0, 51.0];
        let prism: [&[usize]; 5] = [
            &[0, 1, 2],
            &[3, 4, 5],
            &[0, 1, 4, 3],
            &[1, 2, 5, 4],
            &[2, 0, 3, 5],
        ];
        for x in at {
            let pts: Vec<Point3> = [
                [x - 6.0, -1.0, -1.0],
                [x + 6.0, -1.0, -1.0],
                [x, 5.0, -1.0],
                [x - 6.0, -1.0, 11.0],
                [x + 6.0, -1.0, 11.0],
                [x, 5.0, 11.0],
            ]
            .map(p3)
            .to_vec();
            let mid = Point3::new(x, 1.0, 5.0);
            // each ring faces away from the notch's middle
            let rings: Vec<Vec<usize>> = prism
                .iter()
                .map(|r| {
                    let (a, b, c) = (pts[r[0]], pts[r[1]], pts[r[2]]);
                    if (b - a).cross(c - a).dot(a - mid) < 0.0 {
                        r.iter().rev().copied().collect()
                    } else {
                        r.to_vec()
                    }
                })
                .collect();
            let notch = scx_make::polyhedron(&pts, &rings, &mut PlainCx::new().cx(&d))
                .unwrap()
                .body;
            body = scx_boolean::boolean(
                &body,
                &notch,
                scx_boolean::BooleanOp::Subtract,
                &mut PlainCx::new().cx(&d),
            )
            .unwrap()
            .body;
        }
        let picked = |p: [f64; 3]| match scx_bodyq::classify_point(
            &body,
            p3(p),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        {
            scx_bodyq::PointClass::On(scx_brep::Entity::Face(f)) => f,
            other => panic!("{p:?} is not on one face: {other:?}"),
        };
        let mut walls: Vec<_> = at.iter().map(|&x| picked([x - 2.5, 2.5, 5.0])).collect();
        let mut mates: Vec<_> = at.iter().map(|&x| picked([x + 2.5, 2.5, 5.0])).collect();
        walls.sort_unstable();
        mates.sort_unstable();
        (body, walls, mates)
    }

    /// One budget for the whole query (t2 1218zzBM, 1218zzBY): the cost of each round is
    /// measured on [`emptied`] itself ([`Budget::used`](scx_num::budget::Budget::used)), not
    /// inferred from the public call's limits. Round one (the walls) names the mates; round two
    /// (walls and mates) finds nothing more and is paid for too. The public call answers at
    /// the two rounds' sum and is exhausted, with no partial answer, at one unit less and at
    /// round one's cost alone, where a budget made afresh per round would have answered.
    #[test]
    fn a_budget_spent_in_a_later_round_is_exhausted_not_partial() {
        use super::{emptied, emptied_rounds};
        use scx_brep::op::PlainCx;
        use scx_num::budget::Budget;
        use std::collections::BTreeSet;
        let (body, walls, mates) = four_notches();
        let d = scx_brep::Document::default();
        let cost = |set: &BTreeSet<scx_brep::FaceId>| {
            let mut budget = Budget::unlimited();
            let more = emptied(&body, set, &mut budget, &mut PlainCx::new().cx(&d)).unwrap();
            (more, budget.used())
        };
        let round_one: BTreeSet<_> = walls.iter().copied().collect();
        let (more, first) = cost(&round_one);
        assert_eq!(more.into_iter().collect::<Vec<_>>(), mates);
        let round_two: BTreeSet<_> = walls.iter().chain(&mates).copied().collect();
        let (nothing, second) = cost(&round_two);
        assert!(nothing.is_empty(), "{nothing:?}");
        assert!(first > 0 && second > 0, "{first} {second}");
        let query = |limit: u64| {
            let mut plain = PlainCx::with_budget(limit);
            emptied_rounds(&body, &walls, &mut plain.cx(&d))
        };
        let whole = first + second;
        let answer = query(whole).unwrap();
        assert_eq!(answer, [mates], "{answer:?}");
        for limit in [first, whole - 1] {
            let spent = query(limit);
            assert!(
                matches!(&spent, Err(e) if format!("{e:?}").contains("Exhausted")),
                "limit {limit} of {whole} ({first} + {second}): {spent:?}"
            );
        }
    }
}
