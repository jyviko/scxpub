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
//! **Several faces.** Each moved face sweeps its own space, and a point of the result is in the
//! material where the body's own material (1 or 0), plus the added spaces that hold the point,
//! less the cut ones, is at least one: every moved face then stands at its target, whatever the
//! order of the picks. An added and a cut space that overlap outside the body leave air there
//! (a slab grown under a pocket whose floor goes down through it), so the slab is added first;
//! one that overlaps inside the body leaves material (a boss's top raised to where a plate's
//! underside was, the underside raised farther), so the cut is made first ([`order`]). An
//! overlap partly in the body, or a third space on it, is refused
//! ([`MoveRefusal::SweepsOverlap`]). A moved plane passes another only where it ends on the other
//! side of it somewhere over the face; two that have no height over each other, only where
//! their spaces share a solid ([`passes`]).
//!
//! **Landing.** A parallel face less than the zone past the new plane is landed on: the web
//! between is no wall at the resolution. The two heights are compared as they are, their
//! rounding enclosed: only a gap surely above nothing and under the zone over all of the space
//! is a web, and a space with any other ends where it was asked. The web is a
//! [`WarningKind::FeatureRemoved`] and on the body's record with its area and thickness.
//!
//! **When.** A face not beside a moved one must reach into the slab between the plane and where
//! it goes, past the zone or as a parallel face landed on, and into the space's box; without
//! one the replacement is all that is made. With one, the Boolean decides: where it changes none of those faces, nothing was passed,
//! and the replacement makes the move as ever. SolidCraft compares the two bodies' volumes
//! instead, and refuses the moves whose space is no straight prism; the truth of those is
//! the same Boolean, so they build here.
//!
//! A closed shell apart from the moved faces (a hollow, a loose lump) counts as any other face
//! ([`moved_through`]), so a move past one is the Boolean's. The moves of this crate do not count
//! it ([`Apart::Left`]): they end by taking out and putting back what they passed of it
//! ([`crate::engulfed`]). Where another face is passed too, the Boolean with the swept space cuts
//! the shell with the rest.
//!
//! perf: a move past a face whose box only comes near pays the space and one Boolean before the
//! replacement.
//!
//! **Faces beside one another.** Each sweeps its space on the body the faces before it moved in
//! ([`turns`]), so two of them make the corner between them once, and the spaces count as those of
//! any others do. Whether they pass a third face is read from the spaces, before the move is made
//! ([`in_turn`]).
//!
//! The move is not taken here where the space is not made: a curved face, a moved plane that is
//! not wholly to one side of where it was, an outline or side of a kind the makers do not take.
//! The replacement then makes it and is asked whether its faces cross; one whose faces do is
//! refused ([`crate::motion`]).
//!
//! perf: flat faces moved together that are beside one another pay their spaces, and one
//! replacement less than there are faces, before the move itself.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::Convexity;
use scx_boolean::{BooleanError, BooleanOp};
use scx_brep::op::{Cx, Done, Removal, Removed, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, Entity, EntityChanges, Face, FaceId, Origin, VertexId};
use scx_make::Span;
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::tol::coincidence_reach_3d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Region;
use scx_surface::{Plane, Surface};

use crate::draft::out_side;
use crate::error::{LocalDefect, LocalError};
use crate::loops::plane_loops;
use crate::motion::{Beside, MoveRefusal, beside_round};
use crate::replace::{loops_hold, replace_faces};
use crate::wedge::tool_faces_as;

/// The least cosine between a plane and where it moves for heights over it to be read.
const SQUARE: f64 = 1e-9;

/// The least cosine between two moved planes for one to be read as a height over the other.
const STEEP: f64 = 1e-3;

/// The space a face sweeps.
struct Space {
    body: Brep,
    /// The face of the part each of the space's faces lies on or stands for.
    lies: BTreeMap<FaceId, FaceId>,
    /// Whether the face moves out of the material: the space is added.
    add: bool,
    /// Where it ends on a face less than the zone past the new plane: how it closes the web
    /// between, its area at most, and its thickness at most (mm² and mm).
    web: Option<(Removal, f64, f64)>,
    /// The way it goes, along the face's normal.
    way: Vec3,
    /// The face it ends on.
    cap: FaceId,
}

/// A face the way ends less than the zone short of, over all of the way: its plane and the most
/// that is left, mm.
type Landing = (Surface, f64);

/// What [`read_through`] makes of a move.
pub(crate) enum Swept<K> {
    /// The body with the swept spaces added and cut: a face was passed or landed on.
    Made(Box<Done<K>>),
    /// No face not beside the moved ones is passed: the replacement is the move.
    Clear,
    /// Not told: a face or side that is not taken, or moved faces beside one another whose spaces
    /// change no face they are not beside.
    Unread,
}

/// Whether two planes are one direction to rounding: over any body their tilt is no length.
fn same_way(a: Vec3, b: Vec3) -> bool {
    a.cross(b).length() <= 4.0 * f64::EPSILON
}

fn dot(a: Vec3, b: Vec3) -> Ivl {
    let i = |x: f64| Ivl::new(x, x);
    i(a.x) * i(b.x) + i(a.y) * i(b.y) + i(a.z) * i(b.z)
}

/// The signed height of `at` over `from` along `z`, its rounding enclosed.
fn height(at: Point3, from: Point3, z: Vec3) -> Ivl {
    let i = |x: f64| Ivl::new(x, x);
    (i(at.x) - i(from.x)) * i(z.x) + (i(at.y) - i(from.y)) * i(z.y) + (i(at.z) - i(from.z)) * i(z.z)
}

/// The rectangle of the plane `on` that holds `b` seen along its normal, as ranges of its x and y.
fn rectangle(b: Extent3d, on: &Frame) -> [Ivl; 2] {
    let o = on.origin();
    [on.x(), on.y()].map(|d| {
        let d = d.as_vec();
        scx_bodyq::box_along(b, d) - dot(Vec3::new(o.x, o.y, o.z), d)
    })
}

/// How far the plane `past` lies from the plane `on` along `way`, over each corner of the
/// [`rectangle`] of `b`. The height is linear over the plane, so the corners speak for all of
/// it, wherever the two frames' origins lie. At `on`'s point `p` it is `m.(at - p) / m.n`, `m`
/// the normal of `past`, `at` a point of it and `n` the normal of `on` the way goes.
fn gaps(b: Extent3d, on: &Frame, past: &Frame, way: Vec3) -> [Ivl; 4] {
    let n = on.z().as_vec();
    let n = if n.dot(way) < 0.0 { -n } else { n };
    let m = past.z().as_vec();
    let up = dot(m, n);
    let base = height(past.origin(), on.origin(), m);
    // The axes of a frame are square to its normal to rounding only.
    let slope = |d: Vec3| dot(m, d) - up * dot(n, d);
    let (sx, sy) = (slope(on.x().as_vec()), slope(on.y().as_vec()));
    let [x, y] = rectangle(b, on);
    [(x.lo, y.lo), (x.lo, y.hi), (x.hi, y.lo), (x.hi, y.hi)]
        .map(|(x, y)| (base - Ivl::from(x) * sx - Ivl::from(y) * sy) / up)
}

/// Whether a gap is surely a web over each corner: above nothing and under the zone. One that
/// rounding leaves open is no web: the space then ends where it was asked.
fn is_web(gaps: &[Ivl; 4], zone: f64) -> bool {
    gaps.iter().all(|g| g.lo > 0.0 && g.hi < zone)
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

/// The area and the thickness, both at most, of the web between the plane `at` and the plane
/// `past` the space `s` ends on, `way` it goes; `None` where that is not surely a web over all
/// of it ([`is_web`]). The space runs past the plane asked for to that face, so the web lies in it,
/// wherever its sides lean, and in its box along the plane.
fn web_bound(s: &Brep, at: &Frame, past: &Frame, way: Vec3, zone: f64) -> Option<(f64, f64)> {
    let b = s.bounding_box()?;
    let gaps = gaps(b, at, past, way);
    if !is_web(&gaps, zone) {
        return None;
    }
    let [x, y] = rectangle(b, at).map(|i| Ivl::from(i.hi) - Ivl::from(i.lo));
    Some(((x * y).hi, gaps.iter().fold(0.0_f64, |a, g| a.max(g.hi))))
}

/// The space `f` sweeps on its way to the plane `to` (module docs).
fn space(
    body: &Brep,
    f: FaceId,
    to: &Surface,
    land: Option<&Landing>,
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
    // The cap goes on the plane asked for (or landed on); only a plane that is the extrusion's
    // own end to rounding is left as made.
    let level = same_way(p.frame().z().as_vec(), q.frame().z().as_vec())
        || same_way(p.frame().z().as_vec(), -q.frame().z().as_vec());
    let far = 0.5 * (least + most);
    let mut loops = outline.into_iter();
    let Some(outer) = loops.next() else {
        return Ok(None);
    };
    let Ok(region) = Region::new(outer, loops.collect(), cx.doc.resolution()) else {
        return Ok(None);
    };
    let span = Span::new(Length::from_mm(far.min(0.0)), Length::from_mm(far.max(0.0)));
    let made = scx_make::extrude(&region, p.frame(), span, cx);
    let Some(made) = crate::plug::made(made, cx)? else {
        return Ok(None);
    };
    let cap = if far > 0.0 {
        made.faces.end
    } else {
        made.faces.start
    };
    let mut lies = BTreeMap::from([(made.faces.start, f), (made.faces.end, f)]);
    let mut with: Vec<(FaceId, Surface)> = Vec::new();
    if let Some((onto, _)) = land {
        with.push((cap, onto.clone()));
    } else if !level {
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
            // The straight side is the neighbour's own surface, to rounding.
            let straight = match next {
                Surface::Plane(s) => s.frame().z().as_vec().dot(z).abs() <= 4.0 * f64::EPSILON,
                Surface::Cylinder(c) => {
                    let a = c.frame().z().as_vec();
                    same_way(a, z) || same_way(a, -z)
                }
                _ => false,
            };
            if !straight {
                with.push((side, next.clone()));
            }
        }
    }
    let part = body;
    let body = if with.is_empty() {
        made.body
    } else {
        match replace_faces(&made.body, &with, cx) {
            Ok(done) => {
                cx.scratch.note_unreported(done.report.work);
                done.body
            }
            Err(e) if matches!(e.kind(), ErrorKind::Cancelled | ErrorKind::Exhausted) => {
                return Err(e);
            }
            Err(_) => return Ok(None),
        }
    };
    let add = (far > 0.0) == (out > 0.0);
    let way = if far > 0.0 { z } else { -z };
    let web = match land {
        Some((Surface::Plane(past), _)) => {
            let Some((area, thick)) = web_bound(&body, q.frame(), past.frame(), way, zone) else {
                // The walls carry the way to where the web may be none, or a whole zone: it ends
                // where it was asked.
                return space(part, f, to, None, cx);
            };
            let how = if add {
                Removal::Closed
            } else {
                Removal::Opened
            };
            Some((how, area, thick))
        }
        _ => None,
    };
    Ok(Some(Space {
        body,
        lies,
        add,
        web,
        way,
        cap,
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
/// leave the body meeting itself along a line or at a point, [`MoveRefusal::SweepsOverlap`]
/// where an added and a cut space overlap and the faces' targets do not say what is there,
/// [`LocalError::Stopped`] when the stop flag was set, [`LocalError::Boolean`] where a space
/// is made and its Boolean fails, and the defects of the body read.
pub fn moved_through<K>(
    body: &Brep,
    with: &[(FaceId, Surface)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<K>>, LocalError> {
    Ok(match read_through(body, with, Apart::Counted, cx)? {
        Swept::Made(done) => Some(*done),
        Swept::Clear | Swept::Unread => None,
    })
}

/// What becomes of the closed shells apart from the moved faces.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Apart {
    /// They are passed as any other face is.
    Counted,
    /// They are left to the caller, who puts right what the move passed of them: only for one
    /// that hands the body it then makes to [`crate::without_engulfed`]. Without that a hollow
    /// the move passed whole would stay, in the air.
    Left,
}

/// [`moved_through`], saying where it makes no body whether the way is clear.
pub(crate) fn read_through<K>(
    body: &Brep,
    with: &[(FaceId, Surface)],
    apart: Apart,
    cx: &mut Cx<'_>,
) -> Result<Swept<K>, LocalError> {
    let since = cx.scratch.unreported();
    let mut done = through(body, with, apart, cx)?;
    // What the reading cost goes with the body it made. Where the move is left to the caller it
    // stays with the scratch, for the caller's own report.
    if let Swept::Made(done) = &mut done {
        done.report.work += cx.scratch.take_unreported(since);
    }
    Ok(done)
}

/// `body` with its plane faces moved onto the planes `with`, some of them beside one another
/// (module docs, "Faces beside one another"). Decided before the move is made: a space that comes
/// on a face not beside the one that sweeps it, or on the space of a face it passes, is asked of
/// the Boolean, and where that changes such a face the spaces are the move.
fn in_turn<K>(
    body: &Brep,
    with: &[(FaceId, Surface)],
    apart: Apart,
    cx: &mut Cx<'_>,
) -> Result<Swept<K>, LocalError> {
    let flat = with.iter().all(|(f, to)| {
        matches!(to, Surface::Plane(_))
            && matches!(body.face(*f).map(Face::surface), Some(Surface::Plane(_)))
    });
    // `scx-offset`'s sweep reads the crossings of such faces itself.
    if !flat || apart == Apart::Counted {
        return Ok(Swept::Unread);
    }
    let zone = cx.doc.resolution().zone().mm();
    let moved: BTreeSet<FaceId> = with.iter().map(|w| w.0).collect();
    let loose = crate::engulfed::loose(body, &moved);
    let with: Vec<(FaceId, Surface)> = turns(body, with)?
        .into_iter()
        .filter_map(|i| with.get(i).cloned())
        .collect();
    let with = with.as_slice();
    let mut spaces: Vec<Space> = Vec::with_capacity(with.len());
    let mut rooms: Vec<Extent3d> = Vec::with_capacity(with.len());
    let mut passed = BTreeSet::new();
    let mut so_far: Option<Brep> = None;
    for (i, (f, to)) in with.iter().enumerate() {
        let on = so_far.as_ref().unwrap_or(body);
        let Some(mut s) = space(on, *f, to, None, cx)? else {
            return Ok(Swept::Unread);
        };
        let Some(room) = s.body.bounding_box() else {
            return Ok(Swept::Unread);
        };
        // A step wall of a face moved before is no face of the body.
        s.lies.retain(|_, g| body.face(*g).is_some());
        let next = beside(on, *f);
        passed.extend(
            body.faces()
                .filter(|g| {
                    let g = g.id();
                    !moved.contains(&g) && !next.contains(&g) && !loose.contains(&g)
                })
                .filter(|g| g.bounding_box().is_none_or(|b| comes_in(b, room, zone)))
                .map(Face::id),
        );
        for ((g, _), other) in with.iter().zip(&rooms) {
            if !next.contains(g)
                && !other.are_disjoint(&room, zone)
                && passes(body, with, *f, *g) == Some(true)
            {
                passed.extend([*f, *g]);
            }
        }
        spaces.push(s);
        rooms.push(room);
        if i + 1 == with.len() {
            break;
        }
        match replace_faces(on, &[(*f, to.clone())], cx) {
            Ok(done) => {
                cx.scratch.note_unreported(done.report.work);
                so_far = Some(done.body);
            }
            Err(e) if matches!(e.kind(), ErrorKind::Cancelled | ErrorKind::Exhausted) => {
                return Err(e);
            }
            Err(_) => return Ok(Swept::Unread),
        }
    }
    if passed.is_empty() {
        return Ok(Swept::Unread);
    }
    // An overlap the targets do not settle: the replacement is made, and refused if it crosses.
    let Some(order) = order(body, &spaces, cx)? else {
        return Ok(Swept::Unread);
    };
    let Some(made) = summed(body, &spaces, order, cx)? else {
        return Ok(Swept::Unread);
    };
    if !touches(&made.changes.faces, &passed) {
        cx.scratch.note_unreported(made.report.work);
        return Ok(Swept::Unread);
    }
    sound(body, made, with, &spaces, cx).map(|d| Swept::Made(Box::new(d)))
}

/// Whether the box `b` of a face comes into the box `room` past the zone, or lies on it where
/// it is flat.
fn comes_in(b: Extent3d, room: Extent3d, zone: f64) -> bool {
    let (l, h, lo, hi) = (b.min(), b.max(), room.min(), room.max());
    [
        (l.x, h.x, lo.x, hi.x),
        (l.y, h.y, lo.y, hi.y),
        (l.z, h.z, lo.z, hi.z),
    ]
    .iter()
    .all(|&(l, h, lo, hi)| h.min(hi) - l.max(lo) > if h - l <= zone { -zone } else { zone })
}

/// The least angle between two moved faces for their edge to be a corner.
const CORNER: f64 = 1e-6;

/// The order the faces of `with` are taken in, as its indices. Of two beside one another, one
/// adding and one cutting, the one that makes the other smaller goes first: the adding one in a
/// corner of the air (a pocket's), the cutting one on a corner of the material (a boss's). Their
/// spaces then lie beside each other and not over. Any order counts the same; where the faces
/// ask for a ring of them, the rest are taken as given.
fn turns(body: &Brep, with: &[(FaceId, Surface)]) -> Result<Vec<usize>, LocalError> {
    let mut adds = Vec::with_capacity(with.len());
    for (f, to) in with {
        let rise = match (body.face(*f), to) {
            (Some(face), Surface::Plane(q)) => match face.surface() {
                Surface::Plane(p) => rises(face, p, q).map(|[a, b]| a + b),
                _ => None,
            },
            _ => None,
        };
        let out = out_side(body, *f)?;
        adds.push(rise.zip(out).map(|(r, o)| r * o > 0.0));
    }
    let mut before: Vec<(usize, usize)> = Vec::new();
    for (i, (f, _)) in with.iter().enumerate() {
        for (j, (g, _)) in with.iter().enumerate() {
            if adds.get(i) != Some(&Some(true)) || adds.get(j) != Some(&Some(false)) {
                continue;
            }
            for u in body.face(*f).into_iter().flat_map(Face::uses) {
                let e = u.edge();
                if !e.fins().any(|x| x.face == *g) {
                    continue;
                }
                match scx_bodyq::convex_mid(body, e.id(), CORNER) {
                    Ok(Convexity::Concave) => before.push((i, j)),
                    Ok(Convexity::Convex) => before.push((j, i)),
                    _ => {}
                }
            }
        }
    }
    let mut left: Vec<usize> = (0..with.len()).collect();
    let mut out = Vec::with_capacity(left.len());
    while !left.is_empty() {
        let free = left
            .iter()
            .position(|&i| !before.iter().any(|&(a, b)| b == i && left.contains(&a)));
        out.push(left.remove(free.unwrap_or(0)));
    }
    Ok(out)
}

/// [`moved_through`], what it only read noted as unreported.
fn through<K>(
    body: &Brep,
    with: &[(FaceId, Surface)],
    apart: Apart,
    cx: &mut Cx<'_>,
) -> Result<Swept<K>, LocalError> {
    let zone = cx.doc.resolution().zone().mm();
    let moved: BTreeSet<FaceId> = with.iter().map(|w| w.0).collect();
    // The cheap reading first: a face past the moved one's plane, before its new one.
    let mut near: Vec<BTreeSet<FaceId>> = Vec::with_capacity(with.len());
    let mut land: Vec<Option<Landing>> = Vec::with_capacity(with.len());
    let mut ways: BTreeMap<FaceId, Extent3d> = BTreeMap::new();
    let loose = match apart {
        Apart::Counted => BTreeSet::new(),
        Apart::Left => crate::engulfed::loose(body, &moved),
    };
    for (f, to) in with {
        let next = beside(body, *f);
        if !next.is_disjoint(&moved) {
            return in_turn(body, with, apart, cx);
        }
        let (Some(Surface::Plane(p)), Surface::Plane(q)) = (body.face(*f).map(Face::surface), to)
        else {
            return Ok(Swept::Unread);
        };
        let (from, z) = (p.frame().origin(), p.frame().z().as_vec());
        let Some(own) = body.face(*f).and_then(Face::bounding_box) else {
            return Ok(Swept::Unread);
        };
        let (o, n) = (q.frame().origin(), q.frame().z().as_vec());
        let up = z.dot(n);
        if up.abs() < SQUARE {
            return Ok(Swept::Unread);
        }
        let reach = own
            .corners()
            .map(|c: Point3| (o - (c - z * (c - from).dot(z))).dot(n) / up);
        let lo = reach.iter().fold(0.0_f64, |a, &h| a.min(h));
        let hi = reach.iter().fold(0.0_f64, |a, &h| a.max(h));
        let way = own
            .corners()
            .iter()
            .flat_map(|&c| [c, c + z * lo, c + z * hi])
            .filter_map(|c| Extent3d::from_corners(c, c))
            .reduce(Extent3d::union);
        let Some(way) = way else {
            return Ok(Swept::Unread);
        };
        ways.insert(*f, way);
        let parallel = same_way(z, n) || same_way(z, -n);
        let ahead = if hi > -lo { 1.0 } else { -1.0 };
        let mut onto: Option<Landing> = None;
        let mut met = BTreeSet::new();
        for g in body.faces() {
            if moved.contains(&g.id()) || next.contains(&g.id()) || loose.contains(&g.id()) {
                continue;
            }
            let Some(b) = g.surface_box() else {
                met.insert(g.id());
                continue;
            };
            let [a, b] = b.span_along(from, z);
            let deep = b.min(hi) - a.max(lo);
            let level = match g.surface() {
                Surface::Plane(s) => {
                    let m = s.frame().z().as_vec();
                    (parallel && (same_way(z, m) || same_way(z, -m))).then(|| s.frame())
                }
                _ => None,
            };
            if let Some(plane) = level {
                // How far the face lies past the new plane, and past the old one, over the way.
                let left = gaps(way, q.frame(), plane, z * ahead);
                let gone = gaps(way, p.frame(), plane, z * ahead);
                // One a zone off to rounding is met: the full check takes such a pair for one that
                // meets, so it may not stand, and the Boolean closes and names it.
                if gone.iter().any(|h| h.hi > 0.0) && left.iter().any(|h| h.lo < zone) {
                    met.insert(g.id());
                    // Landed on only where the web is surely one all over: a plane that may come to
                    // the new one, or leave it by the zone, somewhere over the way is only passed.
                    let most = left.iter().fold(0.0_f64, |a, h| a.max(h.hi));
                    if is_web(&left, zone)
                        && g.bounding_box().is_none_or(|b| !b.are_disjoint(&way, zone))
                        && onto.as_ref().is_none_or(|l| l.1 < most)
                    {
                        onto = Some((g.surface().clone(), most));
                    }
                }
            } else if deep > if b - a <= zone { -zone } else { zone } {
                // Any other face only where the way goes past it, not where it touches: a wall
                // of no thickness is the replacement's to name.
                met.insert(g.id());
            }
        }
        near.push(met);
        land.push(onto);
    }
    // Moved faces whose planes do not say whether they pass each other: their spaces do.
    let mut open: Vec<(usize, usize)> = Vec::new();
    for (i, (near, (f, _))) in near.iter_mut().zip(with).enumerate() {
        for (j, (g, _)) in with.iter().enumerate().filter(|&(j, _)| j != i) {
            match passes(body, with, *f, *g) {
                Some(true) => {
                    near.insert(*g);
                }
                Some(false) => {}
                None => open.push((i.min(j), i.max(j))),
            }
        }
    }
    open.sort_unstable();
    open.dedup();
    if open.is_empty() && near.iter().all(BTreeSet::is_empty) {
        return Ok(Swept::Clear);
    }
    let mut spaces = Vec::with_capacity(with.len());
    let mut passed = BTreeSet::new();
    for (((f, to), near), land) in with.iter().zip(near).zip(&land) {
        let Some(s) = space(body, *f, to, land.as_ref(), cx)? else {
            return Ok(Swept::Unread);
        };
        let Some(room) = s.body.bounding_box() else {
            return Ok(Swept::Unread);
        };
        passed.extend(near.into_iter().filter(|g| {
            ways.get(g)
                .copied()
                .or_else(|| body.face(*g).and_then(Face::bounding_box))
                .is_none_or(|b| !b.are_disjoint(&room, zone))
        }));
        spaces.push(s);
    }
    // Spaces that only meet along a line (two flats that close the arc between them) pass
    // nothing: the replacement closes or refuses what is between.
    for (i, j) in open {
        if let (Some(a), Some(b), Some(f), Some(g)) =
            (spaces.get(i), spaces.get(j), with.get(i), with.get(j))
            && share(&a.body, &b.body, cx)?
        {
            passed.extend([f.0, g.0]);
        }
    }
    if passed.is_empty() {
        return Ok(Swept::Clear);
    }
    let Some(order) = order(body, &spaces, cx)? else {
        // Two sweeps whose overlap the targets do not settle. Where neither passes anything the
        // plain move is the body, as ever.
        for s in &spaces {
            let alone = joined(body, &s.body, s.add, cx)?;
            cx.scratch.note_unreported(alone.report.work);
            if touches(&alone.changes.faces, &passed) {
                return Err(MoveRefusal::SweepsOverlap {
                    faces: moved.into_iter().collect(),
                }
                .into());
            }
        }
        return Ok(Swept::Clear);
    };
    let Some(made) = summed::<K>(body, &spaces, order, cx)? else {
        return Ok(Swept::Clear);
    };
    if !touches(&made.changes.faces, &passed) {
        cx.scratch.note_unreported(made.report.work);
        return Ok(Swept::Clear);
    }
    sound(body, made, with, &spaces, cx).map(|d| Swept::Made(Box::new(d)))
}

/// `body` with `spaces` added and cut in `order`; `None` where there is none.
fn summed<K>(
    body: &Brep,
    spaces: &[Space],
    order: Vec<usize>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<K>>, LocalError> {
    let mut made: Option<Done<K>> = None;
    for i in order {
        let Some(s) = spaces.get(i) else {
            continue;
        };
        let from = made.as_ref().map_or(body, |d| &d.body);
        let mut step = joined(from, &s.body, s.add, cx)?;
        raise_films(&mut step, from, s, cx)?;
        let mut changes = step.changes;
        tool_faces_as(&mut changes, |g| {
            let f = *s.lies.get(&g)?;
            match &made {
                None => Some(f),
                Some(d) => crate::plug::carried(&d.body, &d.changes, f),
            }
        });
        let next = Done::new(step.body, changes, step.report.kind());
        made = Some(match made.take() {
            None => next,
            Some(d) => d.then(next),
        });
    }
    Ok(made)
}

/// `made`, `body` with the faces of `with` moved by their `spaces`, where it is one body that
/// does not meet itself, with the webs on its record.
///
/// # Errors
///
/// As [`moved_through`]'s refusals.
fn sound<K>(
    body: &Brep,
    made: Done<K>,
    with: &[(FaceId, Surface)],
    spaces: &[Space],
    cx: &mut Cx<'_>,
) -> Result<Done<K>, LocalError> {
    let faces = || with.iter().map(|w| w.0).collect::<BTreeSet<_>>();
    if made.body.lumps().count() > body.lumps().count() {
        return Err(MoveRefusal::Separates {
            faces: faces().into_iter().collect(),
        }
        .into());
    }
    // A wall of no thickness left between the space and a face it only reaches is no solid.
    loops_hold(&made.body, &changed(&made))?;
    if touches_itself(&made.body, body) {
        return Err(MoveRefusal::Touches {
            faces: faces().into_iter().collect(),
        }
        .into());
    }
    webs_gone(made, with, spaces, cx)
}

/// `a` with the space `s` added or cut.
fn joined(
    a: &Brep,
    s: &Brep,
    add: bool,
    cx: &mut Cx<'_>,
) -> Result<Done<scx_boolean::NoItems>, LocalError> {
    let op = if add {
        BooleanOp::Union
    } else {
        BooleanOp::Subtract
    };
    both(a, s, op, cx)
}

/// The Boolean of `a` and `b`, its stop the operation's.
fn both(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    cx: &mut Cx<'_>,
) -> Result<Done<scx_boolean::NoItems>, LocalError> {
    scx_boolean::boolean(a, b, op, cx).map_err(|e| match e {
        BooleanError::Cancelled => LocalError::Stopped,
        e => LocalError::Boolean(e),
    })
}

/// Whether two spaces share a solid. Not where they lie on two sides of a plane along one of
/// their flat faces to within the zone: what they share is then no solid at the resolution.
/// The Boolean decides the rest.
///
/// # Errors
///
/// The stop, the budget spent, or the Boolean's refusal.
fn share(a: &Brep, b: &Brep, cx: &mut Cx<'_>) -> Result<bool, LocalError> {
    let zone = cx.doc.resolution().zone().mm();
    if let (Some(x), Some(y)) = (a.bounding_box(), b.bounding_box())
        && x.are_disjoint(&y, zone)
    {
        return Ok(false);
    }
    if parted(a, b, zone) {
        return Ok(false);
    }
    Ok(!is_empty(&read(a, b, BooleanOp::Intersect, cx)?))
}

/// Whether some plane along a flat face of `a` or `b` has them on its two sides, `zone` of
/// overlap allowed: by certified ranges, so `false` says nothing.
fn parted(a: &Brep, b: &Brep, zone: f64) -> bool {
    let along = |s: &Brep, d: Vec3| {
        s.faces().try_fold(None, |r: Option<Ivl>, f| {
            let x = scx_bodyq::face_range_along(f, d).ok()?;
            Some(Some(
                r.map_or(x, |r| Ivl::new(r.lo.min(x.lo), r.hi.max(x.hi))),
            ))
        })?
    };
    a.faces().chain(b.faces()).any(|f| {
        let Surface::Plane(p) = f.surface() else {
            return false;
        };
        let d = p.frame().z().as_vec();
        match (along(a, d), along(b, d)) {
            (Some(x), Some(y)) => {
                (Ivl::from(x.hi) - Ivl::from(y.lo)).hi < zone
                    || (Ivl::from(y.hi) - Ivl::from(x.lo)).hi < zone
            }
            _ => false,
        }
    })
}

fn is_empty(b: &Brep) -> bool {
    b.faces().len() == 0
}

/// The body of a Boolean that only answers a question: its work is noted as no report's
/// ([`scx_brep::op::Scratch::note_unreported`]), and its warnings are of a body not returned.
fn read(a: &Brep, b: &Brep, op: BooleanOp, cx: &mut Cx<'_>) -> Result<Brep, LocalError> {
    let done = both(a, b, op, cx)?;
    cx.scratch.note_unreported(done.report.work);
    Ok(done.body)
}

/// Whether the moved plane face `f` passes the moved plane of `g`, or comes onto it: `g`'s plane
/// is not on one side of `f`'s over the whole of `f`, both before and after. Two that lie in one
/// plane and stay in one are two floors, and do not. `None` where `g`'s plane has no one height
/// over `f`.
fn passes(body: &Brep, with: &[(FaceId, Surface)], f: FaceId, g: FaceId) -> Option<bool> {
    let of = |f: FaceId| {
        let Some(Surface::Plane(was)) = body.face(f).map(Face::surface) else {
            return None;
        };
        match &with.iter().find(|w| w.0 == f)?.1 {
            Surface::Plane(to) => Some([was.frame(), to.frame()]),
            _ => None,
        }
    };
    let ([f0, f1], [g0, g1]) = (of(f)?, of(g)?);
    let z = f0.z().as_vec();
    let zone = body.resolution().zone().mm();
    // The heights of `g`'s plane over `f`'s, before and after, one pair for each corner.
    // Heights over a plane are linear, so the corners of `f`'s box speak for all of it.
    let own = body.face(f)?.bounding_box()?;
    let over: Vec<[Ivl; 2]> = if [f1, g0, g1]
        .iter()
        .all(|x| same_way(x.z().as_vec(), z) || same_way(x.z().as_vec(), -z))
    {
        let (was, is) = (gaps(own, f0, g0, z), gaps(own, f1, g1, z));
        was.into_iter().zip(is).map(|(a, b)| [a, b]).collect()
    } else {
        let rise = |p: Point3, to: &Frame| {
            let n = to.z().as_vec();
            let up = z.dot(n);
            (up.abs() >= STEEP).then(|| (to.origin() - p).dot(n) / up)
        };
        // Rounding is far under this share of the zone.
        let near = |h: f64| Ivl::new(h - 1e-3 * zone, h + 1e-3 * zone);
        own.corners()
            .iter()
            .map(|&c| {
                let p = c - z * (c - f0.origin()).dot(z);
                let (a, b, c) = (rise(p, g0)?, rise(p, f1)?, rise(p, g1)?);
                Some([near(a), near(c - b)])
            })
            .collect::<Option<_>>()?
    };
    let all = |keep: &dyn Fn(&[Ivl; 2]) -> bool| over.iter().all(keep);
    let level = |h: Ivl| h.lo > -zone && h.hi < zone;
    Some(
        !(all(&|[was, is]| was.lo > 0.0 && is.lo >= zone)
            || all(&|[was, is]| was.hi < 0.0 && is.hi <= -zone)
            || all(&|&[was, is]| level(was) && level(is))),
    )
}

/// The order the spaces are added and cut in so that each point ends as the count of them says
/// (module docs), as indices of `spaces`; `None` where an added and a cut one overlap partly in
/// the body, a third space lies on an overlap, or no order serves all of them.
fn order(body: &Brep, spaces: &[Space], cx: &mut Cx<'_>) -> Result<Option<Vec<usize>>, LocalError> {
    let zone = cx.doc.resolution().zone().mm();
    let mut before: Vec<(usize, usize)> = Vec::new();
    let mut shared: Vec<(usize, usize, Brep)> = Vec::new();
    for (i, a) in spaces.iter().enumerate().filter(|s| s.1.add) {
        for (j, c) in spaces.iter().enumerate().filter(|s| !s.1.add) {
            let (Some(x), Some(y)) = (a.body.bounding_box(), c.body.bounding_box()) else {
                return Ok(None);
            };
            if x.are_disjoint(&y, zone) {
                continue;
            }
            let over = read(&a.body, &c.body, BooleanOp::Intersect, cx)?;
            if is_empty(&over) {
                continue;
            }
            if is_empty(&read(&over, body, BooleanOp::Intersect, cx)?) {
                before.push((i, j));
            } else if is_empty(&read(&over, body, BooleanOp::Subtract, cx)?) {
                before.push((j, i));
            } else {
                return Ok(None);
            }
            for (k, l, other) in &shared {
                if (*k == i || *l == j) && !is_empty(&read(&over, other, BooleanOp::Intersect, cx)?)
                {
                    return Ok(None);
                }
            }
            shared.push((i, j, over));
        }
    }
    let mut left: Vec<usize> = (0..spaces.len()).collect();
    let mut out = Vec::with_capacity(left.len());
    while !left.is_empty() {
        let free = left
            .iter()
            .position(|&i| !before.iter().any(|&(a, b)| b == i && left.contains(&a)));
        let Some(at) = free else {
            return Ok(None);
        };
        out.push(left.remove(at));
    }
    Ok(Some(out))
}

/// Raises the bounds `step`, the Boolean of `from` with the space `s`, put on the films it left
/// out there to [`film_bound`]: it states the area on one face times the zone, short where the
/// walls beside a film lean and carry it wider. PF7541 bounds that in the Boolean, for all it
/// leaves out, and takes this function away.
///
/// Every new record is raised, whichever pair it is of: a bound may be loose.
///
/// perf: the space's end replaced once more, and one height test per flat face, only where a film
/// was left out.
fn raise_films(
    step: &mut Done<scx_boolean::NoItems>,
    from: &Brep,
    s: &Space,
    cx: &mut Cx<'_>,
) -> Result<(), LocalError> {
    let mut old = from.removed().to_vec();
    let mut new = Vec::new();
    for (i, r) in step.body.removed().iter().enumerate() {
        match old.iter().position(|o| o == r) {
            Some(k) => {
                old.swap_remove(k);
            }
            None => new.push(i),
        }
    }
    if new.is_empty() {
        return Ok(());
    }
    let Some(bound) = film_bound(from, &step.body, s, cx)? else {
        return Ok(());
    };
    let mut draft = step.body.edit();
    for i in new {
        draft.raise_removed(i, bound);
    }
    // Only the records change: the changes stand as they are.
    step.body = draft
        .finish(cx.doc)
        .map_err(|un| LocalError::from(LocalDefect::Finish(un.cause)))?
        .0;
    Ok(())
}

/// The volume at most, mm³, of a film between the flat end of the space `s` and a flat face `g` of
/// `from`, read as one place with it by the Boolean that made `result`. Infinite where a body has
/// no box; `None` where the end is no plane.
///
/// Proof. What is left out is material of one of the two bodies, what is closed is material of the
/// result, so either lies in `whole`, the box of all three. Somewhere over it the end and `g` are
/// no more than the coincidence reach apart, `reach` by the largest coordinate and the largest
/// record of either body. So over all of it they are no more than `deep` apart along the end's
/// normal: `reach` and the rise of `g` over it. The film also lies within the space's own walls,
/// run on past the end by `deep` at most: in the box of the space made [`longer`] by `2 deep` along that
/// normal, whose second `deep` is far over the rounding of its corners on the same walls. So it
/// lies over that box's [`rectangle`] on the end, or over that of `whole` where the longer space is
/// not made, `deep` thick.
///
/// Not proved here: a film at a face that is not flat, or leans over [`STEEP`] against the end, or
/// along the space's sides.
fn film_bound(
    from: &Brep,
    result: &Brep,
    s: &Space,
    cx: &mut Cx<'_>,
) -> Result<Option<f64>, LocalError> {
    let Some(Surface::Plane(end)) = s.body.face(s.cap).map(Face::surface) else {
        return Ok(None);
    };
    let on = end.frame();
    let (Some(a), Some(b)) = (from.bounding_box(), s.body.bounding_box()) else {
        return Ok(Some(f64::INFINITY));
    };
    // Nothing is left of a body cut away whole.
    let whole = result
        .bounding_box()
        .into_iter()
        .fold(a.union(b), Extent3d::union);
    let far = whole
        .corners()
        .iter()
        .flat_map(|p| [p.x, p.y, p.z])
        .fold(0.0_f64, |a, x| a.max(x.abs()));
    let worst = |b: &Brep| {
        b.faces()
            .filter_map(Face::rim_accuracy)
            .fold(Accuracy::ZERO, |a, x| if x > a { x } else { a })
    };
    let reach = coincidence_reach_3d(cx.doc.resolution(), worst(from), worst(&s.body), far).mm();
    let n = on.z().as_vec();
    let tilt = from
        .faces()
        .filter_map(|g| match g.surface() {
            Surface::Plane(g) => {
                let tilt = g.frame().z().as_vec().cross(n).length() + 4.0 * f64::EPSILON;
                // Heights are linear, so the corners hold them all.
                let over = gaps(whole, on, g.frame(), s.way);
                let near = tilt <= STEEP
                    && over.iter().any(|h| h.lo <= 2.0 * reach)
                    && over.iter().any(|h| h.hi >= -2.0 * reach);
                near.then_some(tilt)
            }
            _ => None,
        })
        .fold(0.0_f64, f64::max);
    // The height over a plane grows by the tangent, no more than twice the sine here.
    let deep = reach + 2.0 * tilt * whole.size().length();
    let b = longer(s, 2.0 * deep, cx)?
        .and_then(|l| l.bounding_box())
        .unwrap_or(whole);
    let [x, y] = rectangle(b, on).map(|i| Ivl::from(i.hi) - Ivl::from(i.lo));
    Ok(Some((x * y * Ivl::from(deep)).hi))
}

/// The space `s` with its flat end moved out `by`, mm, along the end's own normal, its walls run
/// on; `None` where they do not close there.
fn longer(s: &Space, by: f64, cx: &mut Cx<'_>) -> Result<Option<Brep>, LocalError> {
    let Some(Surface::Plane(end)) = s.body.face(s.cap).map(Face::surface) else {
        return Ok(None);
    };
    let (on, n) = (end.frame(), end.frame().z().as_vec());
    // The end leans on the way by a cosine of `SQUARE` or more, so the sign is sure.
    let out = if n.dot(s.way) < 0.0 { -n } else { n };
    let Some(to) = Frame::new(on.origin() + out * by, n, on.x().as_vec()) else {
        return Ok(None);
    };
    match replace_faces(&s.body, &[(s.cap, Surface::Plane(Plane::new(to)))], cx) {
        Ok(done) => {
            cx.scratch.note_unreported(done.report.work);
            Ok(Some(done.body))
        }
        Err(e) if matches!(e.kind(), ErrorKind::Cancelled | ErrorKind::Exhausted) => Err(e),
        Err(_) => Ok(None),
    }
}

/// `made` with the webs its spaces closed on its record and in its report, each on the moved
/// face it lay against.
fn webs_gone<K>(
    mut made: Done<K>,
    with: &[(FaceId, Surface)],
    spaces: &[Space],
    cx: &mut Cx<'_>,
) -> Result<Done<K>, LocalError> {
    let webs: Vec<(FaceId, Removed)> = with
        .iter()
        .zip(spaces)
        .filter_map(|(w, s)| {
            let (how, area, left) = s.web?;
            Some((
                w.0,
                Removed {
                    how,
                    area,
                    bound: (Ivl::from(area) * Ivl::from(left)).hi,
                },
            ))
        })
        .collect();
    if webs.is_empty() {
        return Ok(made);
    }
    let mut draft = made.body.edit();
    for (face, removed) in webs {
        draft.note_removed(removed);
        made.report.warnings.push(Warning {
            entity: Entity::Face(face),
            kind: WarningKind::FeatureRemoved { how: removed.how },
        });
    }
    // Only the records change: the changes stand as they are.
    made.body = draft
        .finish(cx.doc)
        .map_err(|un| LocalError::from(LocalDefect::Finish(un.cause)))?
        .0;
    made.report.warnings.sort();
    made.report.warnings.dedup();
    Ok(made)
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

#[cfg(test)]
mod tests;
