// Written for solidcorex. Apache-2.0.
//! The seam step of the face replacement (research 80 `SE1d`, the seam proposal researched
//! by N3MI): [`replace_faces`](crate::replace_faces), and through it
//! [`move_faces`](crate::move_faces) and the offset of faces.
//!
//! Before the faces are replaced, each face that keeps its surface, meets a replaced face
//! along an edge and wraps about its axis has its seam turned clear of its own loops
//! ([`Region::Loops`]): a loop the replacement moves across that seam then stays inside one
//! period of the face. After the replacement the faces it kept turn back ([`turn_back`]).
//!
//! Only those neighbours are asked: a face no replaced face meets keeps its loops, so its
//! seam needs no room. A neighbour whose seam already sits clear pays the hull test alone.
//! A face the step cannot place or turn (no gap, a pole or apex the bound does not clear, a
//! rim of several edges) is left on its input seam, and the replacement runs on it as it did
//! before the step: any refusal is the replacement's own.
//!
//! A replaced face is not turned: its new surface, the caller's, carries its own seam.

use std::collections::{BTreeMap, BTreeSet};

use crate::error::LocalError;
use scx_brep::op::{Cx, Done};
use scx_brep::seam::{
    Hull, Region, SeamRoom, Turned, cut_frame, or_left, seam_frame, seam_room, seam_room_beside,
    seam_room_clear_of, turn_back, turn_seam, turn_seam_fitting,
};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, Face, FaceId};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Cone, CurveSurfaceHit, Plane, Surface, intersect_curve};

pub(crate) mod poles;
mod rim;

/// A body with its asked faces' seams turned clear of their loops.
pub(crate) struct Cleared {
    /// The turned body.
    pub(crate) body: Brep,
    changes: Changes,
    turned: Vec<Turned>,
}

/// Whether `face` lies on a surface a rotation turns and wraps about its axis: one of its
/// edges bounds it twice (its seam).
fn wraps(face: Face<'_>) -> bool {
    if !matches!(
        face.surface(),
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
    ) {
        return false;
    }
    let mut seen = Vec::new();
    for u in face.record().loops.iter().flat_map(|l| l.uses.iter()) {
        if seen.contains(&u.edge) {
            return true;
        }
        seen.push(u.edge);
    }
    false
}

/// The faces outside `replaced` that share an edge with one in it and wrap.
fn neighbours(body: &Brep, replaced: &BTreeSet<FaceId>) -> BTreeSet<FaceId> {
    let mut out = BTreeSet::new();
    for &f in replaced {
        let Some(face) = body.face(f) else { continue };
        for u in face.uses() {
            let Some(edge) = body.edge(u.record().edge) else {
                continue;
            };
            for fin in edge.fins() {
                if !replaced.contains(&fin.face) && !out.contains(&fin.face) {
                    out.insert(fin.face);
                }
            }
        }
    }
    out.retain(|&g| body.face(g).is_some_and(wraps));
    out
}

/// `body` with the seam of every wrapping neighbour of `replaced` turned clear of the face's
/// loops, and of the lens its new loop will cut off ([`lens`]) or of what its moved rim loses
/// ([`rim::passed`]), where one is to turn; `None`
/// where none is (the replacement runs on `body`). `with` are the replaced faces' new
/// surfaces.
///
/// # Errors
///
/// As [`room`].
pub(crate) fn clear(
    body: &Brep,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Result<Option<Cleared>, LocalError> {
    let mut draft = None;
    let mut turned = Vec::new();
    for g in neighbours(body, replaced) {
        let Some(room) = room(body, g, with, replaced, cx)? else {
            continue;
        };
        // A refused turn leaves the draft as it was: the face keeps its input seam.
        if let Ok(t) = or_left(
            turn_seam(draft.get_or_insert_with(|| body.edit()), g, &room, cx.doc),
            cx.trace,
        ) {
            turned.push(t);
        }
    }
    if turned.is_empty() {
        return Ok(None);
    }
    let finished = draft.and_then(|d| d.finish(cx.doc).ok());
    Ok(finished.map(|(body, changes)| Cleared {
        body,
        changes,
        turned,
    }))
}

/// The turn that clears the seam of wrapping neighbour `g` of its loops and of what the
/// replacement takes from the face: the lens its new loop cuts off ([`lens`]), or else what
/// its moved rim loses ([`rim::passed`]). `None` where the seam stays. Both are read on one
/// budget, the operation's for this face.
///
/// # Errors
///
/// [`LocalError::Stopped`], or the spent budget's cause ([`LocalError::spent`]): not an
/// answer that nothing is cut away. Whatever else is not read leaves the loops alone to say.
fn room(
    body: &Brep,
    g: FaceId,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Result<Option<SeamRoom>, LocalError> {
    let Some(face) = body.face(g) else {
        return Ok(None);
    };
    let mut budget = cx.budget();
    let uses = Uses::read(body, face, &mut budget, cx.stop)?;
    let room = if let Some(band) = lens(body, g, &uses, with, replaced, &mut budget, cx)? {
        seam_room_clear_of(body, g, &band)
    } else if let Some(band) = rim::passed(body, g, &uses, with, replaced, &mut budget, cx)? {
        seam_room_beside(body, g, &band)
    } else {
        seam_room(body, g, &Region::Loops)
    };
    Ok(or_left(room, cx.trace)
        .ok()
        .filter(|r| matches!(r, SeamRoom::Turn { .. })))
}

/// The edges of a wrapping face, its loops counted once for every reader of [`room`].
struct Uses {
    /// The edges its loops use once, in their order.
    once: Vec<EdgeId>,
    /// The edges they use more than once: its seams.
    seams: Vec<EdgeId>,
    /// The faces on those edges.
    beside: BTreeSet<FaceId>,
}

impl Uses {
    /// The uses of `face`, a unit of `budget` each.
    ///
    /// # Errors
    ///
    /// As [`turn`].
    fn read(
        body: &Brep,
        face: Face<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, LocalError> {
        let mut order = Vec::new();
        let mut times: BTreeMap<EdgeId, u32> = BTreeMap::new();
        let mut beside = BTreeSet::new();
        for u in face.record().loops.iter().flat_map(|l| l.uses.iter()) {
            turn(budget, stop)?;
            let seen = times.entry(u.edge).or_insert(0);
            *seen += 1;
            if *seen == 1 {
                order.push(u.edge);
                beside.extend(
                    body.edge(u.edge)
                        .iter()
                        .flat_map(|e| e.fins())
                        .map(|n| n.face),
                );
            }
        }
        let (once, seams) = order
            .into_iter()
            .partition(|e| times.get(e).is_some_and(|&n| n == 1));
        Ok(Self {
            once,
            seams,
            beside,
        })
    }
}

/// One turn of a loop over a face's edges or the asked surfaces: polls `stop` and charges a
/// unit.
///
/// # Errors
///
/// [`LocalError::Stopped`], or the spent budget's cause ([`LocalError::spent`]).
fn turn(budget: &mut Budget, stop: &Stop) -> Result<(), LocalError> {
    stop.check().map_err(|_| LocalError::Stopped)?;
    budget.charge(1).map_err(CurveError::from)?;
    Ok(())
}

/// `read`, `None` where it is refused; a stop or a spent budget is passed on.
fn unless_spent<T, E: Into<LocalError>>(read: Result<T, E>) -> Result<Option<T>, LocalError> {
    match read.map_err(Into::into) {
        Ok(t) => Ok(Some(t)),
        Err(e) if e.spent() => Err(e),
        Err(_) => Ok(None),
    }
}

/// A body with its seams turned, and the replaced faces' new surfaces turned with them.
pub(crate) type Aligned = (Cleared, Vec<(FaceId, Surface)>);

/// [`clear`] for the replacement's second try (the pin's `local_operation_for_thread`,
/// `Attempt::SeamsTurnedClear`, row PF4886): the wrapping neighbours as [`clear`] turns them,
/// and each replaced face on a cylinder or cone that wraps and whose new surface is a
/// cylinder or cone on the same axis turned clear of its loops and its rims' features too
/// ([`Region::Features`], the pin's `shell_seams::placement` as `clear_cone_seams` asks it
/// for a moving face with a seam edge), its new surface turned with it so that its seam lies
/// where the face's does (the pin's `align_replacement`). `with` again with those new
/// surfaces; `None` where no replaced face turns (the pin's attempt then returns without
/// running: nothing would differ from the first).
///
/// # Errors
///
/// As [`room`].
pub(crate) fn clear_moving(
    body: &Brep,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Result<Option<Aligned>, LocalError> {
    let mut draft = body.edit();
    let mut turned = Vec::new();
    let mut aligned = with.to_vec();
    let mut moved_any = false;
    let mut budget = cx.budget();
    for (f, new) in &mut aligned {
        if !replaced.contains(f) {
            continue;
        }
        let Some(face) = body.face(*f) else { continue };
        if !wraps(face) || !coaxial(face.surface(), new, body.resolution().zone().mm()) {
            continue;
        }
        let Ok(room @ SeamRoom::Turn { .. }) =
            or_left(seam_room(body, *f, &Region::Features), cx.trace)
        else {
            continue;
        };
        // A refused turn leaves the draft as it was: the face keeps its input seam.
        let Ok(t) = or_left(
            turn_seam_fitting(&mut draft, *f, &room, cx.doc, &mut budget, cx.stop),
            cx.trace,
        ) else {
            continue;
        };
        let Some(seam) = draft
            .face(*f)
            .and_then(|g| seam_frame(g.surface(), *f).ok())
            .map(|fr| fr.x())
        else {
            continue;
        };
        let Some(turned_new) = with_seam(new, seam.as_vec()) else {
            continue;
        };
        *new = turned_new;
        turned.push(t);
        moved_any = true;
    }
    if !moved_any {
        return Ok(None);
    }
    for g in neighbours(body, replaced) {
        let Some(room) = room(body, g, with, replaced, cx)? else {
            continue;
        };
        if let Ok(t) = or_left(turn_seam(&mut draft, g, &room, cx.doc), cx.trace) {
            turned.push(t);
        }
    }
    let finished = draft.finish(cx.doc).ok();
    Ok(finished.map(|(body, changes)| {
        let cleared = Cleared {
            body,
            changes,
            turned,
        };
        (cleared, aligned)
    }))
}

/// Whether `old` and `new` are cylinders or cones on one axis line: parallel axes (the pin's
/// `1e-9` on the cross of the unit axes) and `new`'s origin within `tol` of `old`'s axis.
fn coaxial(old: &Surface, new: &Surface, tol: f64) -> bool {
    let frame = |s: &Surface| match s {
        Surface::Cylinder(c) => Some(*c.frame()),
        Surface::Cone(c) => Some(*c.frame()),
        _ => None,
    };
    let (Some(a), Some(b)) = (frame(old), frame(new)) else {
        return false;
    };
    let z = a.z().as_vec();
    z.cross(b.z().as_vec()).length() <= 1e-9 && (b.origin() - a.origin()).cross(z).length() <= tol
}

/// Cylinder or cone `s` with its seam turned about its axis to run along `x` (the pin's
/// `align_replacement`): the same point set. `None` for another surface, or an `x` along the
/// axis.
fn with_seam(s: &Surface, x: Vec3) -> Option<Surface> {
    match s {
        Surface::Cylinder(c) => {
            let frame =
                scx_num::frame::Frame::from_axes(c.frame().origin(), x, c.frame().z().as_vec())
                    .ok()?;
            Some(Surface::Cylinder(
                scx_surface::Cylinder::new(frame, c.radius(), c.sense()).ok()?,
            ))
        }
        Surface::Cone(c) => {
            let frame =
                scx_num::frame::Frame::from_axes(c.frame().origin(), x, c.frame().z().as_vec())
                    .ok()?;
            Some(Surface::Cone(
                Cone::new(frame, c.radius(), c.half_angle(), c.sense()).ok()?,
            ))
        }
        _ => None,
    }
}

/// The stretches of wrapping face `g`'s own edges that a replaced face's new surface will
/// cut away (PF2012), as a hull on `g`'s seam frame; `None` where there are none, or where they
/// are not read (the face keeps [`Region::Loops`] alone).
///
/// A wall standing on a replaced face `f` has its foot carried along it onto `f`'s new surface.
/// Where the new surface passes the wall's other rim, that rim lies behind it (on `f`'s
/// material side) and the wall's loop crosses itself there: the replacement cuts the lens
/// between the crossings away (`crate::crossing::itself`). A seam inside it would have its
/// foot carried past its other end (`GapDoesNotClose`), so the seam is turned clear of those
/// stretches, as of the loops: the result does not hang on where the seam lay. Each edge of
/// `g` not on a replaced face and not its seam is cut where its curve meets the new surface
/// ([`intersect_curve`]); a piece whose middle stands behind the new surface by more than the
/// zone goes in the hull. An edge shown to be behind the old surface all along, a plane
/// ([`stays_behind`], a pocket's floor) or a cone ([`was_behind`]), is none that the move cuts
/// away (row PF5711). Decided up front, from the input and the asked surfaces.
///
/// # Errors
///
/// As [`room`].
fn lens(
    body: &Brep,
    g: FaceId,
    uses: &Uses,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Hull>, LocalError> {
    let Ok((frame, spread)) = or_left(cut_frame(body, g), cx.trace) else {
        return Ok(None);
    };
    let res = body.resolution();
    let zone = res.zone().mm();
    let Some(corners) = body.bounding_box().map(|b| b.corners()) else {
        return Ok(None);
    };
    let m = corners[0].distance(corners[7]);
    let mut hull = Hull::new();
    for (f, s) in with {
        let on_f = |e: EdgeId| body.edge(e).is_some_and(|e| e.fins().any(|n| n.face == *f));
        if !replaced.contains(f) || !uses.beside.contains(f) {
            continue;
        }
        let Ok(Some(out)) = crate::draft::out_side(body, *f) else {
            continue;
        };
        // `out` is the old face's: the new surface's normal is read against the old one's as
        // the replacement turns it (PF2064: a valley cylinder over a boss faces down where the
        // top it replaces faces up, and its material side is then the other one).
        let Some(old) = body.face(*f) else { continue };
        let points = crate::replace::side_points(old);
        let alike = crate::replace::faces_alike(old.surface(), s, points, budget, cx.stop);
        let Some(Some(alike)) = unless_spent(alike)? else {
            continue;
        };
        let new_out = if alike { out } else { -out };
        // The new surface's extent over the body's box (its feet, and the box's size past).
        let Some(se) = over_box(s, &corners, m, budget, cx)? else {
            return Ok(None);
        };
        // Not the seam (used twice), nor an edge the replaced face moves.
        for &e in &uses.once {
            turn(budget, cx.stop)?;
            if on_f(e) {
                continue;
            }
            let Some(edge) = body.edge(e) else {
                return Ok(None);
            };
            let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                // A collapsed edge (a pole or apex) is its vertex: on the axis, the hull holds
                // it as the axis where it stands behind.
                let p = edge.start().point();
                match behind(s, new_out, p, zone, budget, cx.stop)? {
                    None => return Ok(None),
                    Some(true) => hull.add_points(&frame, &[p], zone + spread.mm()),
                    Some(false) => {}
                }
                continue;
            };
            if let Surface::Plane(plane) = old.surface()
                && stays_behind(plane, out, curve, *interval, zone, budget, cx.stop)?
            {
                continue;
            }
            let hits = intersect_curve(curve, interval, s, &se, res, budget, cx.stop);
            let Some(hits) = unless_spent(hits)? else {
                return Ok(None);
            };
            let mut cuts: Vec<f64> = hits
                .iter()
                .filter_map(|h| match h {
                    CurveSurfaceHit::Point { t, .. } => Some(*t),
                    CurveSurfaceHit::Overlap { .. } => None,
                })
                .filter(|t| *t > interval.min() && *t < interval.max())
                .collect();
            cuts.sort_by(f64::total_cmp);
            let mut from = interval.min();
            // Whether the edge was read against the old surface and stays in the lens.
            let mut kept = false;
            for to in cuts.into_iter().chain([interval.max()]) {
                if to > from {
                    let mid = curve.point(0.5 * (from + to));
                    let Some(cut) = behind(s, new_out, mid, zone, budget, cx.stop)? else {
                        return Ok(None);
                    };
                    if cut {
                        if !kept {
                            // Read once an edge, and only where the new surface leaves some of
                            // it behind.
                            let old = old.surface();
                            if was_behind(old, out, &corners, curve, *interval, res, budget, cx)? {
                                break;
                            }
                            kept = true;
                        }
                        let Some(piece) = Extent1d::new(from, to) else {
                            return Ok(None);
                        };
                        hull.add_curve(&frame, curve, piece, zone + spread.mm());
                    }
                }
                from = to;
            }
        }
    }
    Ok((hull.is_whole() || !hull.arcs().is_empty()).then_some(hull))
}

/// Whether `p` stands behind `s` (the side `-out` of its normal) by more than `zone`; `None`
/// where its foot is not found.
///
/// # Errors
///
/// As [`turn`].
fn behind(
    s: &Surface,
    out: f64,
    p: Point3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, LocalError> {
    let Some(at) = unless_spent(s.invert(p, None, None, budget, stop))? else {
        return Ok(None);
    };
    let uv = at.foot().at;
    Ok(s.normal(uv, [Approach::Above; 2])
        .map(|n| (p - s.point(uv)).dot(n.as_vec() * out) < -zone))
}

/// [`stays_behind`] for an old surface that is a cone: whether `curve` over `interval` is
/// shown to stand behind `old` (the side `-out` of its normal) all along. So a notch's floor and
/// its mouth, inside a cone's old side, are not what the side's move cuts away. `corners` are
/// the body's box's.
///
/// A cone's nappe parts all of space in two, and the radial excess over it ([`excess`]) is
/// continuous with its zeros on the nappe alone. [`intersect_curve`] gives every zero of it on
/// the curve, one for each run of it within the zone of `res` (the body's, as the caller's), so
/// each piece between two of them has one sign past the runs, read at the piece's middle. Every
/// piece must stand behind by more than the zone, but for one at an end of the edge that is
/// within the zone of that end throughout (by its enclosing box, never by its middle).
///
/// `false`, and the edge stays in the lens, for any other surface: a net ends at its rim, a
/// curve passes round it without a meeting, and one sign says nothing of the rest. `false` too
/// where the meetings are refused, or a stretch lies on the cone.
///
/// perf: one more curve-surface intersection, for an edge whose middle was behind an old cone.
///
/// # Errors
///
/// As [`turn`].
#[expect(
    clippy::too_many_arguments,
    reason = "stays_behind's arguments and the body's box"
)]
fn was_behind(
    old: &Surface,
    out: f64,
    corners: &[Point3; 8],
    curve: &Curve,
    interval: Extent1d,
    res: Resolution,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, LocalError> {
    let Surface::Cone(cone) = old else {
        return Ok(false);
    };
    let zone = res.zone().mm();
    let behind = |from: f64, to: f64| {
        let over = excess(cone, curve.point(0.5 * (from + to)));
        over * cone.sense().sign() * out < -zone
    };
    let (start, end) = (interval.min(), interval.max());
    if !behind(start, end) {
        return Ok(false);
    }
    // The whole turn, and the nappe from its apex to past every point of the box.
    let m = corners[0].distance(corners[7]);
    let Some(over) = over_box(old, corners, m, budget, cx)? else {
        return Ok(false);
    };
    let hits = intersect_curve(curve, &interval, old, &over, res, budget, cx.stop);
    let Some(hits) = unless_spent(hits)? else {
        return Ok(false);
    };
    let mut cuts = vec![start];
    for hit in &hits {
        match hit {
            CurveSurfaceHit::Point { t, .. } if *t > start && *t < end => cuts.push(*t),
            CurveSurfaceHit::Point { .. } => {}
            CurveSurfaceHit::Overlap { .. } => return Ok(false),
        }
    }
    cuts.push(end);
    cuts.sort_by(f64::total_cmp);
    let at_an_end = |from: f64, to: f64| {
        (from == start && within(curve, from, to, curve.point(start), zone))
            || (to == end && within(curve, from, to, curve.point(end), zone))
    };
    Ok(cuts
        .iter()
        .zip(cuts.iter().skip(1))
        .filter(|(from, to)| to > from)
        .all(|(&from, &to)| behind(from, to) || at_an_end(from, to)))
}

/// How far `p` lies outside `cone`'s nappe, square to its wall: the distance from the axis less
/// the cone's radius at `p`'s height, by the cosine of the half-angle. Negative inside, and
/// positive all over past the apex, where the radius is below zero.
fn excess(cone: &Cone, p: Point3) -> f64 {
    let z = cone.frame().z().as_vec() * cone.sense().sign();
    let off = p - cone.frame().origin();
    let h = off.dot(z);
    let radius = cone.radius().mm() + cone.slope() * h;
    ((off - z * h).length() - radius) * scx_num::fmath::cos(cone.half_angle())
}

/// Whether all of `curve` from `from` to `to` is shown to lie within `zone` of `p`, by the box
/// that encloses it.
fn within(curve: &Curve, from: f64, to: f64, p: Point3, zone: f64) -> bool {
    let b = curve.enclose_over(from, to);
    let far = Vec3::new(
        (b.x - Ivl::from(p.x)).mag(),
        (b.y - Ivl::from(p.y)).mag(),
        (b.z - Ivl::from(p.z)).mag(),
    );
    far.length() <= zone
}

/// Whether `curve` over `interval` is shown to stand behind `plane` (the side `-out` of its
/// normal) all along: none of it in front by more than `zone`, some of it behind by more. It
/// may end on the plane, as a pocket's side edges do. Read over the whole edge from the
/// curve's proved extremes along the normal ([`Curve::ends_along_within`]), never from a sample
/// of it; `false` where they are not proved. An edge that reaches both sides is never taken as
/// behind. Cut in two on the plane, its part behind is an edge of its own and is.
///
/// # Errors
///
/// As [`turn`], from a spline's search.
fn stays_behind(
    plane: &Plane,
    out: f64,
    curve: &Curve,
    interval: Extent1d,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let n = plane.frame().z().as_vec() * out;
    let height = |p: Point3| (p - plane.frame().origin()).dot(n);
    let ends = curve.ends_along_within(interval.min(), interval.max(), n, budget, stop)?;
    Ok(ends.is_some_and(|[low, high]| height(low) < -zone && height(high) <= zone))
}

/// The extent of `s` over the feet of `corners` on it, grown by `m`.
///
/// # Errors
///
/// As [`room`].
fn over_box(
    s: &Surface,
    corners: &[Point3],
    m: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Extent2d>, LocalError> {
    let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
    let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
    for &c in corners {
        let Some(at) = unless_spent(s.invert(c, None, None, budget, cx.stop))? else {
            return Ok(None);
        };
        let uv = at.foot().at;
        lo = Point2::new(lo.x.min(uv.x), lo.y.min(uv.y));
        hi = Point2::new(hi.x.max(uv.x), hi.y.max(uv.y));
    }
    let d = s.domain();
    Ok(crate::replace::range(d.u, lo.x, hi.x, m)
        .zip(crate::replace::range(d.v, lo.y, hi.y, m))
        .map(|(u, v)| Extent2d::from_intervals(u, v)))
}

/// `done`, the replacement on `cleared`'s body, with the faces it kept turned back to their
/// input seams, and its changes composed with the turn's and the turn back's.
pub(crate) fn back<C>(cleared: Cleared, done: Done<C>, cx: &mut Cx<'_>) -> Done<C> {
    let Done {
        body,
        changes,
        report,
    } = done;
    let changes = cleared.changes.then(changes, &body, |o| o);
    let mut draft = body.edit();
    // A face the writer refuses on its input surface keeps the turned seam, as does one
    // whose moved loop now crosses its input seam. Owed::ScxRetry (PF1227, G10) where a
    // refusal is read so: scx's own fallback (the pin turns seams back only in shell_seams):
    // the turn back was refused and the body keeps the turned seams, which move no point.
    match turn_back(&mut draft, &cleared.turned, cx.doc) {
        Ok(b) if !b.back.is_empty() => {}
        Ok(_) => return Done::new(body, changes, report),
        Err(_) => {
            cx.scratch.owe(Owed::ScxRetry, None);
            return Done::new(body, changes, report);
        }
    }
    if let Ok((made, more)) = draft.finish(cx.doc) {
        let changes = changes.then(more, &made, |o| o);
        Done::new(made, changes, report)
    } else {
        cx.scratch.owe(Owed::ScxRetry, None);
        Done::new(body, changes, report)
    }
}

#[cfg(test)]
mod tests;
