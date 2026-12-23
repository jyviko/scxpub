// Written for solidcorex. Apache-2.0.
//! Option F on a torus, and on a rod once row `PF1992` lands (rows `PF6268`, `PF6270`; ruling
//! D95, reviews 1220zzME, 1221zzNS): the closing groove's two rims chamfered where the host
//! is not a sphere, so no cone section turned about a wall's normal is its rim's chamfer.
//!
//! The law is the sphere's ([`super`]): each rim's chamfer is its D59 section run on along the
//! whole rim its wall cuts in the host, and the two bevels trim each other where they meet.
//! Here the whole-rim chamfer is the blend's own: with `H_w` the half-space wall `w` faces (the
//! groove's air and the other wall's side), `T_w = P \ H_w` is the host cut by wall `w` alone,
//! whose rim on the wall is one closed loop, and `C_w` the equal chamfer of that loop (held at
//! every station, row `PF6269`). The groove is `H_a ∩ H_b`, so the part is `T_a ∪ T_b`, and
//! chamfered it is `C_a ∪ C_b`: material goes only where neither wall's chamfered part holds
//! it. So the part loses what each wall's chamfer takes off outside the other's part:
//!
//! `F = P \ ((T_a \ C_a) \ C_b) \ ((T_b \ C_b) \ C_a)`.
//!
//! No mirror plane is asked (row `PF7095`): where the walls' bisector takes the host onto
//! itself the bevels meet on it, and this is the sphere's trim; on a torus's slit turned off
//! its symmetry they meet beside it, and a trim on the bisector would leave a step (t2 zzQK).
//!
//! Only the loop through the groove's rim is chamfered, so where a wall's plane also cuts the
//! host elsewhere (a torus's far side) that cut is no part of the removal. Past `s*` each
//! chamfer runs on round the host and closes on itself (row `PF6109`), as the sphere's does;
//! below it the two meet. Which happened is read from the part as cut: a
//! bevel's rail on the host that closes on itself is warned there
//! ([`scx_brep::op::WarningKind::ChamferRanRound`], [`closure`]), as the sphere's is.
//!
//! Where it applies: the groove's topology ([`super::groove`]), its host face an analytic
//! torus (the dispatch in [`super::chamfer_closing_groove`]; a cylinder is read here too, for
//! when a rod's whole-rim chamfer holds its setbacks, row `PF1992`), its walls analytic
//! planes meeting in a concave root. Every other face of the part is the blend's business
//! inside `C_w` (a rod's end discs).
//!
//! Cost: a block a wall, two equal chamfers of a closed rim, eight Booleans, on one
//! allowance.

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Report, Warning, settle};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, VertexId};
use scx_make::{MakeError, block};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{
    Groove, GrooveTipError, SAME_AXIS, booled, closes_at, faces_of, least, middle, refused,
};
use crate::carry_on::own;
use crate::chain::accuracy;
use crate::insert::{Blended, InsertError, MadeFace};
use crate::{BlendAsk, BlendOptions};

/// The equal chamfer of `asks` (one distance) on the groove `g` of `body` whose host is a
/// cylinder or a torus, as option F (module docs); `None`, nothing done, where it does not
/// apply.
///
/// # Errors
///
/// Once it applies: a wall's whole-rim chamfer's refusal as the blend gives it, and
/// [`InsertError::GrooveTip`] for a Boolean, a block, or a result not sound.
pub(super) fn option_f(
    body: &Brep,
    asks: &[BlendAsk],
    g: &Groove,
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let Some(host) = body.face(g.ball).map(|f| f.surface().clone()) else {
        return Ok(None);
    };
    let zone = body.resolution().zone().mm();
    let tips = g.tips.map(|v| body.vertex(v).map(scx_brep::Vertex::point));
    let [Some(t0), Some(_)] = tips else {
        return Ok(None);
    };
    let [(w0, rim0), (w1, rim1)] = &g.walls;
    let (Some(&e0), Some(&e1)) = (rim0.first(), rim1.first()) else {
        return Ok(None);
    };
    let (Some(m0), Some(m1)) = (middle(body, e0), middle(body, e1)) else {
        return Ok(None);
    };
    // each wall a plane, its normal into its material, the other wall's rim on its outer
    // side (the root is concave)
    let mut axes = [Vec3::ZERO; 2];
    for (k, (w, other)) in [(*w0, m1), (*w1, m0)].into_iter().enumerate() {
        let Some(Surface::Plane(p)) = body.face(w).map(|f| f.surface().clone()) else {
            return Ok(None);
        };
        let Some(out) = crate::chain::outward(body, w, Vec3::from(p.frame().z())) else {
            return Ok(None);
        };
        if (other - p.frame().origin()).dot(-out) >= -zone {
            return Ok(None);
        }
        if let Some(a) = axes.get_mut(k) {
            *a = -out;
        }
    }
    let [a0, a1] = axes;
    // the bisector through the root, its normal towards wall 0's side
    let Some(n) = (a0 - a1)
        .normalized()
        .map(scx_num::vector3d::UnitVec3::as_vec)
    else {
        return Ok(None);
    };
    let Some(reach) = body.bounding_box().map(|b| b.max_distance_to_point(t0)) else {
        return Ok(None);
    };
    // from here the plan applies: where it does not build, that is the answer
    let tip = g.tips[0];
    let mark = cx.scratch.owed_mark();
    let mut budget = cx.budget();
    let mut rings = Vec::with_capacity(2);
    let mut made_by = Vec::with_capacity(2);
    for ((axis, side), (_, rim)) in [(a0, n), (a1, -n)].into_iter().zip(&g.walls) {
        let Some(&first) = rim.first() else {
            return Ok(None);
        };
        let (Some(at), Some(rim_edge)) = (middle(body, first), body.edge(first)) else {
            return Ok(None);
        };
        let within = accuracy(body, rim_edge);
        let away =
            half_space(t0, -axis, reach, &mut budget, cx).map_err(|e| refused(e, tip, cx))?;
        let alone = booled(body, &away, BooleanOp::Subtract, &mut budget, cx)
            .map_err(|e| refused(e, tip, cx))?
            .body;
        let loops = wall_loops(&alone, t0, axis, zone);
        let found = rim_loop(&alone, &loops, &host, (at, within), &mut budget, cx.stop);
        let loop_edges = found.map_err(|e| refused(e, tip, cx))?;
        let Some(ask) = asks.first() else {
            return Ok(None);
        };
        let whole = BlendAsk {
            edges: loop_edges,
            size: ask.size.clone(),
            section: ask.section,
        };
        // the blend's own chamfer of the wall's whole rim (row PF6269 holds its setbacks)
        let chamfered = cx.metered(&mut budget, |cx| {
            crate::insert::blend_step(&alone, &[whole], opts, cx)
        })?;
        let ring = booled(
            &alone,
            &chamfered.done.body,
            BooleanOp::Subtract,
            &mut budget,
            cx,
        )
        .map_err(|e| refused(e, tip, cx))?
        .body;
        let surfaces: Vec<(Surface, crate::MadeBlend)> = chamfered
            .made
            .iter()
            .filter_map(|m| {
                let f = chamfered.done.body.face(m.face)?;
                Some((f.surface().clone(), m.blend.clone()))
            })
            .collect();
        made_by.push((side, rim, surfaces));
        rings.push((ring, chamfered.done.body));
    }
    let [(ring0, whole0), (ring1, whole1)] = rings.as_slice() else {
        return Ok(None);
    };
    // each wall's ring where the other wall's chamfered part does not hold it: the two bevels
    // trim each other on their own intersection
    let mut exposed = |ring: &Brep, other: &Brep| {
        booled(ring, other, BooleanOp::Subtract, &mut budget, cx).map(|d| d.body)
    };
    let r0 = exposed(ring0, whole1);
    let r1 = exposed(ring1, whole0);
    let r0 = &r0.map_err(|e| refused(e, tip, cx))?;
    let r1 = &r1.map_err(|e| refused(e, tip, cx))?;
    let first =
        booled(body, r0, BooleanOp::Subtract, &mut budget, cx).map_err(|e| refused(e, tip, cx))?;
    let second = booled(&first.body, r1, BooleanOp::Subtract, &mut budget, cx)
        .map_err(|e| refused(e, tip, cx))?;
    let done = first.then(second);
    if done.body.faces().len() == 0 {
        return Err(refused(GrooveTipError::LeavesNone, tip, cx));
    }
    if let Some(p) = scx_check::pinched(&done.body).first() {
        let at = done.body.vertex(p.vertex).map(scx_brep::Vertex::point);
        return Err(refused(
            GrooveTipError::Broken {
                at: at.unwrap_or(t0),
            },
            tip,
            cx,
        ));
    }
    // the made faces: the result's faces on a wall's whole-rim chamfer's made surfaces, each
    // named by the wall's first asked rim edge
    let mut made = Vec::new();
    let mut closures = Vec::new();
    for (side, rim, surfaces) in &made_by {
        let Some(&edge) = rim.first() else {
            continue;
        };
        let ask = asks
            .iter()
            .position(|a| a.edges.contains(&edge))
            .unwrap_or(0);
        let before = made.len();
        for f in done.body.faces() {
            if let Some((_, blend)) = surfaces.iter().find(|(s, _)| s == f.surface()) {
                made.push(MadeFace {
                    face: f.id(),
                    edge,
                    chain: 0,
                    ask,
                    blend: blend.clone(),
                });
            }
        }
        if made.len() == before {
            return Err(refused(GrooveTipError::NoConeFace, tip, cx));
        }
        let bevel: Vec<FaceId> = made.iter().skip(before).map(|m| m.face).collect();
        closures.extend(closure(&done.body, &bevel, &host, *side, t0));
    }
    let changes = own(done.changes, &made);
    let mut out = done.body;
    let mut warnings = settle(&mut out, cx.scratch, mark);
    warnings.extend(closures);
    let report = Report::new(warnings, Vec::new(), Vec::new(), budget.used());
    Ok(Some(Blended::new(
        Done::new(out, changes, report),
        made,
        Vec::new(),
    )))
}

/// The half-space on the `n` side of the plane through `at` square to `n`, as a block
/// holding every point within `reach` of `at` on that side.
///
/// # Errors
///
/// The block's, [`GrooveTipError::Tool`].
fn half_space(
    at: Point3,
    n: Vec3,
    reach: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Brep, GrooveTipError> {
    let defect = || GrooveTipError::Tool(MakeError::Defect(scx_make::Defect::PlaneFrame));
    let hint = if n.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    let square = Frame::new(at, n, hint).ok_or_else(defect)?;
    let (x, y) = (Vec3::from(square.x()), Vec3::from(square.y()));
    // twice the reach and a margin on each side (the reach is a box's corner distance)
    let side = 2.0 * reach * (1.0 + super::MARGIN);
    let corner = at - x * (side / 2.0) - y * (side / 2.0);
    let frame = Frame::new(corner, n, x).ok_or_else(defect)?;
    let size = Length::from_mm(side);
    Ok(cx
        .metered(budget, |cx| block(&frame, [size; 3], cx))
        .map_err(GrooveTipError::Tool)?
        .body)
}

/// The loops of `body`'s faces on the plane through `at` square to `axis`, each its edges.
fn wall_loops(body: &Brep, at: Point3, axis: Vec3, zone: f64) -> Vec<Vec<EdgeId>> {
    let on_wall = |f: &scx_brep::Face<'_>| match f.surface() {
        Surface::Plane(p) => {
            Vec3::from(p.frame().z()).cross(axis).length() <= SAME_AXIS
                && (p.frame().origin() - at).dot(axis).abs() <= zone
        }
        _ => false,
    };
    body.faces()
        .filter(on_wall)
        .flat_map(|f| {
            f.loops()
                .map(|lp| lp.uses().map(|u| u.edge().id()).collect())
                .collect::<Vec<_>>()
        })
        .collect()
}

/// The one of `loops` that runs through `point`, a point of the groove's rim good to `within`:
/// the wall's whole rim on the host cut by that wall alone. A loop runs through it where an edge
/// it shares with a face on `host` passes it to within both accuracies, by the curve's
/// certified nearest point.
///
/// # Errors
///
/// [`GrooveTipError::RimLoop`] where none does or more than one, or with the search's cause.
fn rim_loop(
    body: &Brep,
    loops: &[Vec<EdgeId>],
    host: &Surface,
    (point, within): (Point3, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<EdgeId>, GrooveTipError> {
    let mut through = Vec::new();
    for edges in loops {
        for &e in edges {
            let on_host = |f: &FaceId| body.face(*f).is_some_and(|f| f.surface() == host);
            let Some(edge) = body.edge(e) else { continue };
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            if !faces_of(body, e).iter().any(on_host) {
                continue;
            }
            let near = curve
                .invert_within(point, Some(interval), budget, stop)
                .map_err(|e| GrooveTipError::RimLoop(Some(e)))?;
            if near.is_inside() && near.foot().distance <= within + accuracy(body, edge) {
                through.push(edges);
                break;
            }
        }
    }
    match through.as_slice() {
        &[one] => Ok(one.clone()),
        _ => Err(GrooveTipError::RimLoop(None)),
    }
}

/// The warning that the bevel whose faces on `body` are `bevel` ran on round the host and
/// closed on itself, or `None` where it did not: its rail on `host` (the edges between the two)
/// ends nowhere, each vertex of it joining as many of its edges as go on. A bevel that met
/// the other one has a rail that stops at the meeting. So the cut itself says which happened,
/// on the edges that are left. The closing point is the rail's nearest to the walls' bisector,
/// the plane through `at` with normal `side`, on the edge it is on.
// perf: a walk over the edges, and 257 points of each rail edge where the rail closes
fn closure(
    body: &Brep,
    bevel: &[FaceId],
    host: &Surface,
    side: Vec3,
    at: Point3,
) -> Option<Warning> {
    let on_host = |f: &FaceId| body.face(*f).is_some_and(|f| f.surface() == host);
    let mut rail = Vec::new();
    let mut ends: Vec<VertexId> = Vec::new();
    for edge in body.edges() {
        let faces = faces_of(body, edge.id());
        if faces.iter().any(|f| bevel.contains(f)) && faces.iter().any(on_host) {
            rail.push(edge.id());
            ends.extend([edge.start().id(), edge.end().id()]);
        }
    }
    let meets = |v: &VertexId| ends.iter().filter(|&x| x == v).count();
    if ends.iter().any(|v| meets(v) % 2 == 1) {
        return None;
    }
    let (edge, (_, point)) = rail
        .iter()
        .filter_map(|&e| Some((e, least(body, e, |p| (p - at).dot(side))?)))
        .min_by(|a, b| a.1.0.total_cmp(&b.1.0))?;
    Some(closes_at(Entity::Edge(edge), point))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};

    use super::*;

    /// The torus's lower half: its flat face is a ring whose two loops, the circles of radius
    /// 45 and 25, have nested boxes, so a point of the inner circle lies in the outer one's box
    /// too. Each circle's point picks its own loop whichever comes first; a point on neither
    /// (between them, in the outer's box) picks none, and a loop listed twice is ambiguous.
    #[test]
    fn the_rims_loop_is_the_one_through_it_in_any_order() {
        let doc = Document::default();
        let (settings, stop) = (Settings::new(), Stop::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mm = Length::from_mm;
        let ring = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let whole = scx_make::torus(&ring, mm(35.0), mm(10.0), &mut cx)
            .unwrap()
            .body;
        let mut budget = Budget::unlimited();
        let upper = half_space(Point3::ORIGIN, Vec3::Z, 60.0, &mut budget, &mut cx).unwrap();
        let half = booled(&whole, &upper, BooleanOp::Subtract, &mut budget, &mut cx).unwrap();
        let body = half.body;
        let host = whole.faces().next().unwrap().surface().clone();
        let mut loops = wall_loops(&body, Point3::ORIGIN, Vec3::Z, 1e-5);
        assert_eq!(loops.len(), 2);
        let on = |r: f64| Point3::new(r * 0.6, r * 0.8, 0.0);
        let boxed = |edges: &[EdgeId], p: Point3| {
            let holds = |&e: &EdgeId| {
                let b = body.edge(e).unwrap().bounding_box().unwrap();
                b.contains_point(p, 1e-5)
            };
            edges.iter().any(holds)
        };
        assert!(loops.iter().all(|l| boxed(l, on(25.0))));
        for _ in 0..2 {
            let mut pick = |loops: &[Vec<EdgeId>], r: f64| {
                rim_loop(&body, loops, &host, (on(r), 1e-5), &mut budget, &stop)
            };
            let (inner, outer) = (pick(&loops, 25.0).unwrap(), pick(&loops, 45.0).unwrap());
            assert_ne!(inner, outer);
            for (edges, r) in [(&inner, 25.0), (&outer, 45.0)] {
                for &e in edges {
                    let p = middle(&body, e).unwrap();
                    assert!(((p - Point3::ORIGIN).length() - r).abs() < 1e-5, "{p:?}");
                }
            }
            assert_eq!(pick(&loops, 30.0), Err(GrooveTipError::RimLoop(None)));
            let twice = [inner.clone(), inner];
            assert_eq!(pick(&twice, 25.0), Err(GrooveTipError::RimLoop(None)));
            loops.reverse();
        }
    }
}
