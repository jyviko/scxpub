// Written for solidcorex. Apache-2.0.
//! Advance a planar support through a step. At contact the adjacent
//! treads become one face.
//!
//! A support that grows the solid sweeps its own footprint the whole
//! way: past the contact the tread it met, which nobody picked, stays
//! where it is (row PF7508; what ruling D108 says of growing a sheet,
//! read for direct moves of a solid). The body is united with that
//! prism once.
//!
//! A support pulled back into the stock keeps its own footprint too
//! ([`super::pull`]).
use super::{BTreeSet, Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Request, Surface};
use crate::thin::outward_plane;
use scx_brep::{Face, Origin, Use};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::{budget::Budget, units::Length};

pub(super) fn neighbours(face: Face<'_>) -> BTreeSet<FaceId> {
    face.uses()
        .flat_map(|u| u.edge().fins())
        .map(|f| f.face)
        .filter(|&id| id != face.id())
        .collect()
}

/// A curve and the stretch of it used.
pub(super) type Piece = (Curve, Extent1d);

/// The parallel ends across the walls beside a support, ahead of it.
pub(super) struct Levels {
    /// Positive distance to the next one, on either side of the material.
    /// A side can disappear as well as join another tread.
    pub(super) next: f64,
    /// The distances to those that face as the support does.
    pub(super) treads: Vec<f64>,
}

pub(super) fn level(end: Face<'_>, b: &Brep, direction: f64) -> Option<Levels> {
    let (p, out) = outward_plane(end)?;
    let eps = 64. * f64::EPSILON;
    let mut next = f64::INFINITY;
    let mut treads = Vec::new();
    for w in neighbours(end) {
        let wall = b.face(w)?;
        match wall.surface() {
            Surface::Plane(t) if t.frame().z().as_vec().dot(out).abs() <= eps => {}
            Surface::Cylinder(c) if c.frame().z().as_vec().cross(out).length() <= eps => {}
            _ => return None,
        }
        for g in neighbours(wall) {
            if g == end.id() {
                continue;
            }
            let Some((q, n)) = outward_plane(b.face(g)?) else {
                continue;
            };
            let z = (q - p).dot(out) * direction;
            if n.cross(out).length() <= eps && z > b.resolution().zone().mm() {
                next = next.min(z);
                if n.dot(out) > 0. {
                    treads.push(z);
                }
            }
        }
    }
    // On a fresh gesture a side may vanish before the next tread.
    Some(Levels { next, treads })
}

pub(super) fn advance(
    b: &Brep,
    id: FaceId,
    distance: f64,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<Moved>, OffsetError> {
    let outline = b.face(id).map_or_default(|f| pieces(f.uses()));
    advance_over(b, id, &outline, distance, cx, budget)
}

/// The curves along `uses`.
pub(super) fn pieces<'b>(uses: impl Iterator<Item = Use<'b>>) -> Vec<Piece> {
    uses.filter_map(|u| match u.edge().shape() {
        scx_brep::EdgeShape::Curve { curve, interval } => Some((curve.clone(), *interval)),
        scx_brep::EdgeShape::Collapsed => None,
    })
    .collect()
}

/// The prism over the one region `outline` bounds in `frame`'s plane.
/// `id` is the face a refusal names.
pub(super) fn prism(
    b: &Brep,
    id: FaceId,
    outline: &[Piece],
    frame: &Frame,
    span: scx_make::Span,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Brep, OffsetError> {
    let invalid = || super::topology(&[id]);
    let before = budget.used();
    let regions = scx_planar::regions_in_frame(outline, frame, b.resolution(), budget, cx.stop)
        .map_err(|_| {
            if cx.stop.is_set() {
                OffsetError::Stopped
            } else if budget.remaining() == 0 {
                OffsetError::Exhausted
            } else {
                invalid()
            }
        })?;
    cx.scratch.note_charged(budget.used() - before);
    let [profile] = regions.as_slice() else {
        return Err(invalid());
    };
    cx.metered(budget, |cx| {
        scx_make::extrude_joined(&profile.region, &profile.joins, frame, span, cx)
    })
    .map(|tool| tool.body)
    .map_err(|e| super::feature::construction(&e))
}

/// [`advance`] over `outline`, in the support's plane, for the support's
/// own.
pub(super) fn advance_over(
    b: &Brep,
    id: FaceId,
    outline: &[Piece],
    distance: f64,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<Moved>, OffsetError> {
    let invalid = || super::topology(&[id]);
    let face = b.face(id).ok_or_else(invalid)?;
    let Surface::Plane(s) = face.surface() else {
        return Err(invalid());
    };
    let frame = s.frame();
    let (_, out) = outward_plane(face).ok_or_else(invalid)?;
    let rise = distance * frame.z().as_vec().dot(out);
    let span = scx_make::Span::new(Length::from_mm(rise.min(0.)), Length::from_mm(rise.max(0.)));
    let plane = face
        .surface()
        .transformed(&Affine::translation(out * distance))
        .map_err(|_| invalid())?
        .0;
    let tool = prism(b, id, outline, frame, span, cx, budget)?;
    let op = if distance > 0. {
        scx_boolean::BooleanOp::Union
    } else {
        scx_boolean::BooleanOp::Subtract
    };
    let mut made: Done<Moved> = super::stage(
        cx,
        budget,
        |cx| crate::shell::solid_boolean(b, &tool, op, cx).map_err(OffsetError::Boolean),
        |d| Some(&d.report),
    )?
    .kind();
    if made.body.lumps().next().is_none() {
        return Err(OffsetError::NoSolid);
    }
    let bounds = b.bounding_box().ok_or_else(invalid)?;
    let same =
        |f: Face<'_>| scx_surface::same_surface(f.surface(), &plane, &bounds, b.resolution());
    let faces = &mut made.changes.faces;
    for (g, src) in &mut faces.created {
        if src.iter().any(|o| matches!(o, Origin::Operand(..)))
            && made.body.face(*g).is_some_and(same)
        {
            *src = scx_brep::Origins::new(vec![Origin::Face(id)]);
        }
    }
    for m in &mut faces.merged {
        if made.body.face(m.survivor).is_some_and(same)
            && m.taken.iter().any(|o| matches!(o, Origin::Operand(..)))
        {
            m.taken.retain(|o| !matches!(o, Origin::Operand(..)));
            faces.removed.retain(|&g| g != id);
            m.absorbed.push(id);
            m.absorbed.sort_unstable();
        }
    }
    // Pulled out through the far side the face is gone, and nothing of
    // the result bounds the stock where it would lie.
    let gone = distance < 0.
        && !made
            .body
            .faces()
            .any(|f| same(f) && outward_plane(f).is_some_and(|(_, n)| n.dot(out) > 0.));
    if (faces.kept(id).is_empty() && !gone) || made.body.face(id).is_some() {
        return Err(invalid());
    }
    Ok(super::own(made))
}

pub(super) fn move_end(
    b: &Brep,
    id: FaceId,
    request: Request<'_>,
    target: Option<&Surface>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let invalid = || super::topology(&[id]);
    let end = b.face(id).ok_or_else(invalid)?;
    let Some((p, out)) = outward_plane(end) else {
        return Ok(None);
    };
    let signed = match (request, target) {
        (Request::Motion(Motion::Offset(d)), _) => d.mm(),
        (_, Some(Surface::Plane(t)))
            if t.frame().z().as_vec().cross(out).length() <= 64. * f64::EPSILON =>
        {
            (t.frame().origin() - p).dot(out)
        }
        _ => return Ok(None),
    };
    let zone = b.resolution().zone().mm();
    let travel = signed;
    if !travel.is_finite() || travel <= zone {
        return Ok(None);
    }
    let Some(Levels {
        next: first,
        treads,
    }) = level(end, b, 1.)
    else {
        return Ok(None);
    };
    if treads.is_empty() || travel + zone < first {
        return Ok(None);
    }
    let mut budget = cx.budget();
    // A tread within the zone of the end of the travel is landed on.
    let rise = treads
        .into_iter()
        .filter(|z| (z - travel).abs() <= zone)
        .min_by(|a, b| (a - travel).abs().total_cmp(&(b - travel).abs()))
        .unwrap_or(travel);
    let made = advance(b, id, rise, cx, &mut budget)?;
    cx.metered(&mut budget, |cx| crate::join::gate(&made.body, cx))?;
    Ok(Some(made))
}
