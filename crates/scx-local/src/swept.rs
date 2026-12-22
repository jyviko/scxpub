// Written for solidcorex. Apache-2.0.
//! Flat faces moved through, or onto, other faces of their body (SolidCraft's
//! `kernel-solidcore/src/swept_face.rs`, #36456).
//!
//! The replacement moves a face and extends or trims the faces beside it to meet it. It looks at
//! no other face: a pocket's floor moved out through the underside would leave a pocket that
//! hangs below the block, and a floor moved past a bore the whole bore inside the pocket. What
//! such a move means is the body less the space the face sweeps where it moves into the
//! material, or with that space where it moves out, and a Boolean with the swept space trims
//! it against every face.
//!
//! **The space.** The face's own region extruded along its normal, each side then put on the
//! surface of the face beside it there and the far cap on the moved plane
//! ([`replace_faces`]): the floor between drafted walls, or one that turns, sweeps no straight
//! prism. A side beside a face that holds the normal is that face already. A side beside a
//! round the plane was tangent to stays straight: the moved plane steps clear of the round
//! ([`beside_round`]).
//!
//! **When.** A face not beside a moved one must reach into the slab between the plane and where
//! it goes, past the zone or as a parallel face landed on, and into the space's box; without
//! one the replacement is all that is made. With one, the Boolean decides: where it changes none of those faces, nothing was passed,
//! and the replacement makes the move as ever. SolidCraft compares the two bodies' volumes
//! instead, and refuses the moves whose space is no straight prism; the truth of those is
//! the same Boolean, so they build here.
//!
//! perf: a move past a face whose box only comes near pays the space and one Boolean before the
//! replacement.
//!
//! The move is not taken here (`None`) where the space is not made: moved faces beside one
//! another, a moved plane that is not wholly to one side of where it was, an outline or side of
//! a kind the makers do not take.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanError, BooleanOp};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeId, EntityChanges, Face, FaceId, Origin, VertexId};
use scx_make::Span;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::Region;
use scx_surface::{Plane, Surface};

use crate::draft::out_side;
use crate::error::LocalError;
use crate::loops::plane_loops;
use crate::motion::{Beside, MoveRefusal, beside_round};
use crate::replace::{loops_hold, replace_faces};
use crate::wedge::tool_faces_as;

/// The least cosine between a plane and where it moves for heights over it to be read.
const SQUARE: f64 = 1e-9;

/// The space a face sweeps.
struct Space {
    body: Brep,
    /// The face of the part each of the space's faces lies on or stands for.
    lies: BTreeMap<FaceId, FaceId>,
    /// Whether the face moves out of the material: the space is added.
    add: bool,
}

/// The faces that share an edge with `f`.
fn beside(body: &Brep, f: FaceId) -> BTreeSet<FaceId> {
    body.face(f)
        .into_iter()
        .flat_map(|x| x.uses().collect::<Vec<_>>())
        .flat_map(|u| u.edge().fins().map(|x| x.face).collect::<Vec<_>>())
        .filter(|&n| n != f)
        .collect()
}

/// How far the plane face `f` on `from` rises along its own normal to the plane `to`, over its
/// uv box: `[least, most]`.
fn rises(f: Face<'_>, from: &Plane, to: &Plane) -> Option<[f64; 2]> {
    let fr = from.frame();
    let (n, o) = (to.frame().z().as_vec(), to.frame().origin());
    let up = fr.z().as_vec().dot(n);
    let uv = f.uv_box()?;
    if up.abs() < SQUARE {
        return None;
    }
    let (lo, hi) = (uv.min(), uv.max());
    let mut out = [f64::INFINITY, f64::NEG_INFINITY];
    for q in [lo, hi, Point2::new(lo.x, hi.y), Point2::new(hi.x, lo.y)] {
        let h = (o - from.point(q)).dot(n) / up;
        out = [out[0].min(h), out[1].max(h)];
    }
    Some(out)
}

/// The space `f` sweeps on its way to the plane `to` (module docs).
fn space(
    body: &Brep,
    f: FaceId,
    to: &Surface,
    cx: &mut Cx<'_>,
) -> Result<Option<Space>, LocalError> {
    let zone = cx.doc.resolution().zone().mm();
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let (from @ Surface::Plane(p), Surface::Plane(q)) = (face.surface(), to) else {
        return Ok(None);
    };
    let Some(out) = out_side(body, f)? else {
        return Ok(None);
    };
    let Some(outline) = plane_loops(face) else {
        return Ok(None);
    };
    let Some([least, most]) = rises(face, p, q) else {
        return Ok(None);
    };
    if least * most <= 0.0 || least.abs().min(most.abs()) <= zone {
        return Ok(None);
    }
    let level = most - least <= zone;
    let far = 0.5 * (least + most);
    let mut loops = outline.into_iter();
    let Some(outer) = loops.next() else {
        return Ok(None);
    };
    let Ok(region) = Region::new(outer, loops.collect(), cx.doc.resolution()) else {
        return Ok(None);
    };
    let span = Span::new(Length::from_mm(far.min(0.0)), Length::from_mm(far.max(0.0)));
    let made = match scx_make::extrude(&region, p.frame(), span, cx) {
        Ok(made) => made,
        Err(scx_make::MakeError::Stopped(_)) => return Err(LocalError::Stopped),
        Err(_) => return Ok(None),
    };
    let cap = if far > 0.0 {
        made.faces.end
    } else {
        made.faces.start
    };
    let mut lies = BTreeMap::from([(made.faces.start, f), (made.faces.end, f)]);
    let mut with: Vec<(FaceId, Surface)> = Vec::new();
    if !level {
        with.push((cap, to.clone()));
    }
    let z = p.frame().z().as_vec();
    for (lp, walls) in face.loops().zip(&made.faces.walls) {
        for (u, &side) in lp.uses().zip(walls) {
            let edge = u.edge();
            let mut across = edge.fins().map(|x| x.face).filter(|&n| n != f);
            let (Some(n), None) = (across.next(), across.next()) else {
                return Ok(None);
            };
            let Some(next) = body.face(n).map(Face::surface) else {
                return Ok(None);
            };
            let ends = [u.start().point(), u.end().point()];
            if beside_round(from, to, next, ends, zone) == Some(Beside::Step) {
                continue;
            }
            lies.insert(side, n);
            // How far the surface leaves the straight side over the space's height.
            let straight = match next {
                Surface::Plane(s) => {
                    s.frame().z().as_vec().dot(z).abs() * most.abs().max(least.abs()) <= zone
                }
                Surface::Cylinder(c) => {
                    c.frame().z().as_vec().cross(z).length() * most.abs().max(least.abs()) <= zone
                }
                _ => false,
            };
            if !straight {
                with.push((side, next.clone()));
            }
        }
    }
    let body = if with.is_empty() {
        made.body
    } else {
        match replace_faces(&made.body, &with, cx) {
            Ok(done) => done.body,
            Err(LocalError::Stopped) => return Err(LocalError::Stopped),
            Err(_) => return Ok(None),
        }
    };
    Ok(Some(Space {
        body,
        lies,
        add: (far > 0.0) == (out > 0.0),
    }))
}

/// Whether `changes` touch one of `faces`.
fn touches(changes: &EntityChanges<FaceId>, faces: &BTreeSet<FaceId>) -> bool {
    let named = |o: &Origin| matches!(o, Origin::Face(f) if faces.contains(f));
    changes.replaced.iter().any(|r| faces.contains(&r.0))
        || changes.removed.iter().any(|f| faces.contains(f))
        || changes.split.iter().any(|s| faces.contains(&s.from))
        || changes.created.iter().any(|c| c.1.iter().any(named))
        || changes.merged.iter().any(|m| {
            faces.contains(&m.survivor)
                || m.absorbed.iter().any(|f| faces.contains(f))
                || m.taken.iter().any(named)
        })
}

/// `body` with its plane faces moved onto the planes `with`, where one of them passes through
/// or lands on a face it is not beside; `None` where none does, or the space it sweeps is not
/// made (module docs).
///
/// # Errors
///
/// [`MoveRefusal::Separates`] where the move would cut the body into more pieces than it has,
/// [`MoveRefusal::Touches`] (or a face's loops touching, as [`replace_faces`]) where it would
/// leave the body meeting itself along a line or at a point,
/// [`LocalError::Stopped`] when the stop flag was set, [`LocalError::Boolean`] where the space
/// is made and its Boolean fails, and the defects of the body read.
pub fn moved_through<K>(
    body: &Brep,
    with: &[(FaceId, Surface)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<K>>, LocalError> {
    let zone = cx.doc.resolution().zone().mm();
    let moved: BTreeSet<FaceId> = with.iter().map(|w| w.0).collect();
    // The cheap reading first: a face past the moved one's plane, before its new one.
    let mut near: Vec<BTreeSet<FaceId>> = Vec::with_capacity(with.len());
    for (f, to) in with {
        let next = beside(body, *f);
        if !next.is_disjoint(&moved) {
            return Ok(None);
        }
        let (Some(Surface::Plane(p)), Surface::Plane(q)) = (body.face(*f).map(Face::surface), to)
        else {
            return Ok(None);
        };
        let (from, z) = (p.frame().origin(), p.frame().z().as_vec());
        let Some(own) = body.face(*f).and_then(Face::bounding_box) else {
            return Ok(None);
        };
        let (o, n) = (q.frame().origin(), q.frame().z().as_vec());
        let up = z.dot(n);
        if up.abs() < SQUARE {
            return Ok(None);
        }
        let reach = own
            .corners()
            .map(|c: Point3| (o - (c - z * (c - from).dot(z))).dot(n) / up);
        let lo = reach.iter().fold(0.0_f64, |a, &h| a.min(h));
        let hi = reach.iter().fold(0.0_f64, |a, &h| a.max(h));
        near.push(
            body.faces()
                .filter(|g| !moved.contains(&g.id()) && !next.contains(&g.id()))
                .filter(|g| {
                    g.surface_box().is_none_or(|b| {
                        let [a, z] = b.span_along(from, z);
                        let deep = z.min(hi) - a.max(lo);
                        // A parallel face is met as soon as it is not the zone clear (read a
                        // rounding under it); any other only where the way goes past it, not
                        // where it touches: a wall of no thickness is the replacement's to
                        // name.
                        if z - a <= zone {
                            deep > -zone * (1.0 - 1e-6)
                        } else {
                            deep > zone
                        }
                    })
                })
                .map(Face::id)
                .collect(),
        );
    }
    if near.iter().all(BTreeSet::is_empty) {
        return Ok(None);
    }
    let mut spaces = Vec::with_capacity(with.len());
    let mut passed = BTreeSet::new();
    for ((f, to), near) in with.iter().zip(near) {
        let Some(s) = space(body, *f, to, cx)? else {
            return Ok(None);
        };
        let Some(room) = s.body.bounding_box() else {
            return Ok(None);
        };
        passed.extend(near.into_iter().filter(|&g| {
            body.face(g)
                .and_then(Face::bounding_box)
                .is_none_or(|b| !b.are_disjoint(&room, zone))
        }));
        spaces.push(s);
    }
    if passed.is_empty() {
        return Ok(None);
    }
    let mut made: Option<Done<K>> = None;
    for s in &spaces {
        let from = made.as_ref().map_or(body, |d| &d.body);
        let op = if s.add {
            BooleanOp::Union
        } else {
            BooleanOp::Subtract
        };
        let step = match scx_boolean::boolean(from, &s.body, op, cx) {
            Ok(step) => step,
            Err(BooleanError::Cancelled) => return Err(LocalError::Stopped),
            Err(e) => return Err(LocalError::Boolean(e)),
        };
        let mut changes = step.changes;
        tool_faces_as(&mut changes, |g| {
            let f = *s.lies.get(&g)?;
            match &made {
                None => Some(f),
                Some(d) => crate::plug::carried(&d.body, &d.changes, f),
            }
        });
        let next = Done::new(step.body, changes, Report::empty(step.report.work));
        made = Some(match made.take() {
            None => next,
            Some(d) => d.then(next),
        });
    }
    let Some(made) = made.filter(|d| touches(&d.changes.faces, &passed)) else {
        return Ok(None);
    };
    if made.body.lumps().count() > body.lumps().count() {
        return Err(MoveRefusal::Separates {
            faces: moved.into_iter().collect(),
        }
        .into());
    }
    // A wall of no thickness left between the space and a face it only reaches is no solid.
    loops_hold(&made.body, &changed(&made))?;
    if touches_itself(&made.body, body) {
        return Err(MoveRefusal::Touches {
            faces: moved.into_iter().collect(),
        }
        .into());
    }
    Ok(Some(made))
}

/// The faces of the result that `done` changed or made.
fn changed<K>(done: &Done<K>) -> BTreeSet<FaceId> {
    let c = &done.changes.faces;
    let mut out: BTreeSet<FaceId> = c.replaced.iter().map(|r| r.0).collect();
    out.extend(c.created.iter().map(|x| x.0));
    out.extend(c.merged.iter().map(|m| m.survivor));
    out.extend(c.split.iter().flat_map(|s| s.pieces.iter().copied()));
    out.retain(|&f| done.body.face(f).is_some());
    out
}

/// Whether `made` meets itself along an edge or at a vertex where `body` did not.
fn touches_itself(made: &Brep, body: &Brep) -> bool {
    let edges = |b: &Brep| -> BTreeSet<EdgeId> {
        b.edges()
            .filter(|e| e.fins().count() > 2)
            .map(scx_brep::Edge::id)
            .collect()
    };
    let corners = |b: &Brep| -> BTreeSet<VertexId> {
        scx_check::pinched(b).iter().map(|p| p.vertex).collect()
    };
    !edges(made).is_subset(&edges(body)) || !corners(made).is_subset(&corners(body))
}
