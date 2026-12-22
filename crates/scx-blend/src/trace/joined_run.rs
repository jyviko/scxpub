// Written for solidcorex. Apache-2.0.

//! One run over a group of a chain's faces on the same two supports (row `PF2489`): the pin
//! builds one fillet geometry per smooth edge sequence (`create_smooth_edge_sequence`,
//! solidcore-blend `fillet_executive/p1.rs`) and splits it into faces by the rails'
//! classification intervals (`split_fillet_geom`, `fillet_solver/p1.rs`), so the faces of
//! consecutive links that sit on the same two supports, each meeting the next at a Join, are
//! pieces of one surface. Here the first member's run is marched on, on the spine joined
//! from its link across the group's other links ([`super::join_link`], lines and conics
//! too), to the group's far end, with both rails on their supports continued as
//! [`super::past_end`] marches them: the members' rails all lie on those two faces, so over
//! the group's span the continued supports are the faces. The first member's own parameter
//! is the spine's; each later link is read through its joint's map.

use std::sync::Arc;

use super::{Run, Tracer, join_link, own_closes, placeholder, valleys_on};
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::{Blend, RailSpan, RolledOff, Spine, Support, rail_curve_closed};

use crate::TraceError;
use crate::chain::curve_of;
use crate::unroll;

/// The run over a group ([`joined_run`]) and, for each link after the first, the spine
/// parameter at that link's own parameter.
pub(crate) struct JoinedRun {
    pub(crate) run: Run,
    /// The spine joined across the group's links (the run's own once marched).
    pub(crate) spine: Spine,
    /// Per link after the first, in order: `(joint, at, scale)`, the link's own parameter
    /// `u` read at spine parameter `joint + (u - at) / scale`.
    maps: Vec<(f64, f64, f64)>,
}

impl JoinedRun {
    /// The spine parameter of the group's link `i` (0 the first) at its own parameter `u`.
    pub(crate) fn t(&self, i: usize, u: f64) -> Option<f64> {
        if i == 0 {
            return Some(u);
        }
        let &(joint, at, scale) = self.maps.get(i - 1)?;
        Some(joint + (u - at) / scale)
    }
}

/// `first`'s run marched on past its end `end` (0 its start) along the spine joined across
/// `links` in order (each across the vertex the one before ends at), to spine parameter
/// `to`'s first (the module docs). The joined run may run on past that end ([`super::past_end`])
/// as far as `to`'s second, the last link's own run's limit read on the joined spine (row
/// PF2544), as its own run may past its own end. Each link's stretch is led as the link's own
/// run is ([`led_along`]): `links` gives each one's supports, in `first`'s order. `None` where the group is not one smooth spine
/// ([`super::join_link`]), `first` is a closed form's run, closes at an end, or is on a
/// spine joined already, or the march does not reach `to`: its faces are then built each on its
/// own net, as before.
///
/// # Errors
///
/// The budget's and the stop's.
#[allow(clippy::too_many_arguments)]
pub(crate) fn joined_run(
    body: &Brep,
    first: &Run,
    end: usize,
    links: &[(EdgeId, [&Support; 2])],
    to: impl Fn(&JoinedRun) -> Option<(f64, f64)>,
    size: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<JoinedRun>, TraceError> {
    match march_joined(body, first, end, links, to, size, tol, budget, stop) {
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => Err(e),
        Err(_) => Ok(None),
        ok => ok,
    }
}

#[allow(clippy::too_many_arguments)]
fn march_joined(
    body: &Brep,
    first: &Run,
    end: usize,
    links: &[(EdgeId, [&Support; 2])],
    to: impl Fn(&JoinedRun) -> Option<(f64, f64)>,
    size: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<JoinedRun>, TraceError> {
    let e = first.edge();
    if first.closed.is_some()
        || first.closes.iter().any(Option::is_some)
        || !first.blend.spine().is_single()
    {
        return Ok(None);
    }
    let (Some(from), Some(last)) = (first.spans.first(), first.spans.last()) else {
        return Ok(None);
    };
    let (_, edge_t) = curve_of(body, e)?;
    // the spine joined across the links, each from the far end of the one before
    let mut spine = Spine::from(first.blend.spine().own().clone());
    let (mut link, mut at_end) = (e, end);
    let mut joint = if end == 0 { edge_t[0] } else { edge_t[1] };
    let mut maps = Vec::with_capacity(links.len());
    // the faces whose own seam a joint is on (row PF2703): the rails cross it there
    let mut at_seam = [false; 2];
    for &(next, _) in links {
        let shared = body
            .edge(link)
            .ok_or(TraceError::NoEdge { edge: link })?
            .ends()
            .get(at_end)
            .copied()
            .ok_or(TraceError::NoEdge { edge: link })?;
        let Some((joined, far)) =
            join_link(body, link, &spine, joint, shared, end == 1, next, size)?
        else {
            return Ok(None);
        };
        let piece = if end == 1 {
            joined.after().last()
        } else {
            joined.before().last()
        };
        let Some(p) = piece else {
            return Ok(None);
        };
        maps.push((p.joint, p.at, p.scale));
        for (slot, f) in at_seam.iter_mut().zip(first.faces) {
            *slot |= on_own_seam(body, shared, f);
        }
        // the next join is at the far end of this link, the end away from the vertex shared
        let edge = body.edge(next).ok_or(TraceError::NoEdge { edge: next })?;
        at_end = usize::from(edge.start().id() == shared);
        (spine, link, joint) = (joined, next, far);
    }
    let mut out = JoinedRun {
        run: first.clone(),
        spine: spine.clone(),
        maps,
    };
    let Some((limit, past)) = to(&out) else {
        return Ok(None);
    };
    let dir = if end == 0 { -1.0 } else { 1.0 };
    let (t0, span) = if end == 0 {
        (from.t()[0], *from)
    } else {
        (last.t()[1], *last)
    };
    if !((limit - t0) * dir > 0.0) {
        return Ok(None);
    }
    // a support whose own seam the rails cross at a joint is unrolled across it, as a
    // single link's rails crossing its face's seam (`crate::unroll`, research 80 `BL45f`): its
    // middle copy is the face's own surface, so the first link's spans read on it as they are;
    // one that does not close exactly keeps its group apart
    let mut supports = first.blend.supports().clone();
    let mut unrolled = [None, None];
    for ((s, slot), crossed) in supports.iter_mut().zip(&mut unrolled).zip(at_seam) {
        if !crossed {
            continue;
        }
        // an analytic surface reads its period itself; a procedural one has no unrolled copy
        // for its rails to cross its seam on (on a revolved spindle the rail's pcurve is not
        // placed on it across the seam), so the group keeps its seam split there, the pin's
        let n = match s.surface() {
            Surface::Nurbs(n) => n,
            Surface::Procedural(_) => return Ok(None),
            _ => continue,
        };
        let Some((axis, l)) = unroll::closed_axis(n) else {
            return Ok(None);
        };
        let Some(u) = unroll::unrolled(n, axis, l) else {
            return Ok(None);
        };
        let surface = Arc::new(Surface::Nurbs(Arc::new(u)));
        *s = match s.analytic() {
            Some(a) => {
                Support::standing_for(surface, s.side(), s.rail().clone(), Arc::new(a.clone()))
            }
            None => Support::new(surface, s.side(), s.rail().clone()),
        };
        *slot = Some((axis, l));
    }
    let at_seam = unrolled.iter().any(Option::is_some);
    let each = supports.iter_mut().zip(first.blend.supports()).enumerate();
    for (j, (s, own)) in each {
        let later: Vec<_> = (out.maps.iter().copied())
            .zip(links.iter().filter_map(|(_, x)| x.get(j)))
            .map(|(map, x)| (map, x.leads()))
            .collect();
        let Some(leads) = led_along(own.leads(), &later, end == 1) else {
            return Ok(None);
        };
        *s = s.clone().led_only_by(leads);
    }
    let blend = Blend::new(supports, spine, first.blend.size(), first.blend.section())
        .map_err(|cause| TraceError::Blend { cause })?;
    // a support unrolled across its seam is no longer the face's surface ruled past its domain
    let mut ruled = first.ruled;
    let mut continued = first.continued;
    for ((r, c), u) in ruled.iter_mut().zip(continued.iter_mut()).zip(&unrolled) {
        *r &= u.is_none();
        *c &= u.is_none();
    }
    let tracer = Tracer {
        sides: super::Sides::default(),
        body,
        edge: e,
        faces: first.faces,
        blend,
        edge_t,
        tol,
        scale: 0.0,
        entry: None,
        vanish: [None, None],
        zeros: [None, None],
        runs_out: [false; 2],
        settles: false,
        past: [true, true],
        unrolled,
        swapped: [None, None],
        ruled,
        continued,
        // across an unrolled seam the trace is the pin's sampled one, as a single link's
        // (research 80 `SE1j`)
        sampled: first
            .sampled
            .or_else(|| at_seam.then_some(Owed::TraceAtSeam)),
        exits: first.exits,
        exit_past_end: first.exit_past_end,
        proofs: first.proofs,
        grown: None,
        planned: None,
        far_edge: [None; 2],
    };
    // each rail's control at the span's end the march leaves from
    let seeds = span
        .controls()
        .map(|[a, _, _, b]| if end == 0 { a } else { b });
    budget.charge(1)?;
    let station = tracer
        .blend
        .station_from(t0, seeds)
        .map_err(|cause| TraceError::Station { edge: e, cause })?;
    budget.charge(1)?;
    let k0 = tracer
        .rail_knot(&station, Approach::Above)
        .map_err(|cause| TraceError::Rail { edge: e, cause })?;
    let leg = tracer.march(&k0, dir, limit, None, false, budget, stop)?;
    if leg.out || leg.reached != limit || leg.spans.is_empty() {
        return Ok(None);
    }
    let run = first;
    let (spans, joints): (Vec<RailSpan>, Vec<_>) = if end == 0 {
        (
            leg.spans.iter().rev().chain(&run.spans).copied().collect(),
            leg.joints
                .iter()
                .rev()
                .chain(&run.joints)
                .copied()
                .collect(),
        )
    } else {
        (
            run.spans.iter().chain(&leg.spans).copied().collect(),
            run.joints.iter().chain(&leg.joints).copied().collect(),
        )
    };
    let own = tracer.blend.supports();
    let mut curves = Vec::with_capacity(2);
    for (j, (s, ends)) in own.iter().zip(run.ends).enumerate() {
        let closes = own_closes(&run.closes, ends);
        curves.push(match rail_curve_closed(&spans, &closes, j) {
            Some(c) => c,
            None => placeholder(s.rail().point(t0))?,
        });
    }
    let [r0, r1] =
        <[Curve2; 2]>::try_from(curves).map_err(|_| TraceError::NotTwoFaces { edge: e })?;
    let [s0, s1] = own;
    let blend = Blend::new(
        [s0.with_rail(r0), s1.with_rail(r1)],
        tracer.blend.spine().clone(),
        tracer.blend.size(),
        tracer.blend.section(),
    )
    .map_err(|cause| TraceError::Blend { cause })?;
    let mut lims = run.lims;
    if let Some(l) = lims.get_mut(end) {
        *l = if (past - limit) * dir > 0.0 {
            past
        } else {
            limit
        };
    }
    out.run = Run {
        blend,
        spans,
        joints,
        lims,
        // the joined spine's parameter is not the member's: its run on keeps these limits
        room: run.room.map(|r| super::room::Room { caps: lims, ..r }),
        // the group's face is its net: no closed form is read off the joined spine
        exact: None,
        sampled: tracer.sampled,
        // row PF2811: a run's stations are on its own spine, not the joined one
        stations: Vec::new(),
        contacts: Vec::new(),
        valleys: valleys_on(run, &leg, end),
        ..run.clone()
    };
    Ok(Some(out))
}

/// A later link's map onto the joined spine ([`JoinedRun`]) and its support's leads.
type Later<'a> = ((f64, f64, f64), &'a [RolledOff]);

/// `lead` read on the joined spine, whose parameter at the link's own `u` is
/// `joint + (u - at) / scale`.
fn read_along(lead: &RolledOff, map: (f64, f64, f64)) -> RolledOff {
    let (joint, at, scale) = map;
    let t = |u: f64| joint + (u - at) / scale;
    RolledOff {
        past: lead.past.map(|(u, after)| (t(u), after == (scale > 0.0))),
        vertex: lead
            .vertex
            .map(|v| scx_surface::blend::SeamVertex { t: t(v.t), ..v }),
        before: (lead.before.as_deref()).map(|b| Arc::new(read_along(b, map))),
        ..lead.clone()
    }
}

/// The leads of one support along a joined run (row `PF1992`): `own`, the first link's, on its
/// stretch and each later link's past its joint, `later` its map ([`JoinedRun`]) and leads in
/// order, the links run up the spine where `up`. The groove block's second top is reached from
/// the groove over the second round, and from the round's link over the round alone: with the
/// first link's leads all along, the groove's stations were measured with no leg on the groove
/// (6e-4 long at 0.5). A lead has one bound ([`RolledOff::past`]), so the links led come last
/// ([`led_from`]) or first ([`led_until`]); `None` where the leads say neither (a link led
/// between two that are not).
fn led_along(own: &[RolledOff], later: &[Later<'_>], up: bool) -> Option<Vec<RolledOff>> {
    led_from(own, later, up).or_else(|| led_until(own, later, up))
}

/// [`led_along`] where the first links are led all along and the rest nowhere: each lead holds
/// short of the next link's joint, the first link's told first.
fn led_until(own: &[RolledOff], later: &[Later<'_>], up: bool) -> Option<Vec<RolledOff>> {
    let whole = |leads: &[RolledOff]| match leads {
        [lead] if lead.past.is_none() => Some(lead.clone()),
        _ => None,
    };
    let mut out = Vec::new();
    let mut lead = whole(own)?;
    for ((joint, at, scale), leads) in later {
        out.push(RolledOff {
            past: Some((*joint, !up)),
            ..lead
        });
        if leads.is_empty() {
            let rest = later.iter().skip(out.len());
            return rest.into_iter().all(|(_, l)| l.is_empty()).then_some(out);
        }
        lead = read_along(&whole(leads)?, (*joint, *at, *scale));
    }
    None
}

/// [`led_along`] where a link that is led is followed by links led all along: each lead holds
/// past its link's joint, the farthest link's told first.
fn led_from(own: &[RolledOff], later: &[Later<'_>], up: bool) -> Option<Vec<RolledOff>> {
    if own.is_empty() && later.iter().all(|(_, l)| l.is_empty()) {
        return Some(Vec::new());
    }
    let beyond = |t: f64, joint: f64| if up { t > joint } else { t < joint };
    // the farthest link's first: a station takes the first lead that holds there
    let mut out = Vec::new();
    // whether the link after the one read is led at every station of its stretch
    let mut next_whole = true;
    for ((joint, at, scale), leads) in later.iter().rev() {
        let mut whole = false;
        let mut mine = Vec::new();
        for lead in leads.iter().map(|l| read_along(l, (*joint, *at, *scale))) {
            let past = match lead.past {
                None => (*joint, up),
                Some((t, after)) if after == up => (if beyond(t, *joint) { t } else { *joint }, up),
                // one past the end the link is joined at: on no station of its stretch
                Some((t, _)) if !beyond(t, *joint) => continue,
                Some(_) => return None,
            };
            whole |= !beyond(past.0, *joint);
            mine.push(RolledOff {
                past: Some(past),
                ..lead
            });
        }
        if !next_whole && !mine.is_empty() {
            return None;
        }
        out.append(&mut mine);
        next_whole = whole;
    }
    let Some(&((joint, ..), _)) = later.first() else {
        return Some(own.to_vec());
    };
    for lead in own {
        let past = match lead.past {
            // the next link's own leads come first past the joint
            None if next_whole => None,
            None => Some((joint, !up)),
            Some((t, after)) if after == up => {
                if beyond(joint, t) {
                    return None;
                }
                continue;
            }
            kept => kept,
        };
        out.push(RolledOff {
            past,
            ..lead.clone()
        });
    }
    Some(out)
}

/// Whether an edge with `face` on both sides (its seam) ends at `v`.
fn on_own_seam(body: &Brep, v: VertexId, face: FaceId) -> bool {
    body.vertex(v).is_some_and(|x| {
        x.edges().any(|e| {
            let mut fs = e.fins().map(|f| f.face);
            matches!((fs.next(), fs.next(), fs.next()), (Some(a), Some(b), None) if a == b && a == face)
        })
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_curve::{Curve, Line};
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::Plane;

    /// A lead told by its seed, holding past `past`.
    fn lead(id: f64, past: Option<(f64, bool)>) -> RolledOff {
        RolledOff {
            surface: Arc::new(Surface::Plane(Plane::new(Frame::WORLD))),
            seam: Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap()),
            span: [0.0, 1.0],
            fin: Sense::Forward,
            seed: Point2::new(id, 0.0),
            past,
            vertex: None,
            before: None,
        }
    }

    /// The seed of the lead that holds at `t`, 0 where none does.
    fn at(leads: &[RolledOff], t: f64) -> f64 {
        leads.iter().find(|l| l.holds(t)).map_or(0.0, |l| l.seed.x)
    }

    /// Row PF1992: each stretch of a joined run is led by its own link's leads, up the spine
    /// and down it, a later link's own parameter running with the spine or against it.
    #[test]
    fn each_stretch_is_led_as_its_own_link() {
        let (one, two, three) = ([lead(1.0, None)], [lead(2.0, None)], [lead(3.0, None)]);
        for (up, dir) in [(true, 1.0), (false, -1.0)] {
            let (a, b) = ((5.0 * dir, 0.0, 1.0), (9.0 * dir, 4.0, -2.0));
            let read = |own: &[RolledOff], later: &[Later<'_>]| {
                led_along(own, later, up).map(|l| [2.0, 7.0, 11.0].map(|t| at(&l, t * dir)))
            };
            let all = read(&one, &[(a, &two), (b, &three)]);
            assert_eq!(all, Some([1.0, 2.0, 3.0]), "up {up}");
            assert_eq!(read(&one, &[(a, &[])]), Some([1.0, 0.0, 0.0]), "up {up}");
            assert_eq!(read(&[], &[(a, &two)]), Some([0.0, 2.0, 2.0]), "up {up}");
            assert_eq!(read(&[], &[(a, &[]), (b, &[])]), Some([0.0; 3]), "up {up}");
            // led first, over more than one link
            assert_eq!(
                read(&one, &[(a, &two), (b, &[])]),
                Some([1.0, 2.0, 0.0]),
                "up {up}"
            );
            // led in the middle alone: no one bound says it
            assert_eq!(read(&[], &[(a, &two), (b, &[])]), None, "up {up}");
            // the first link's lead past the joint gives way to the next link's own faces
            let past = [lead(4.0, Some((5.0 * dir, up)))];
            assert_eq!(read(&past, &[(a, &[])]), Some([0.0; 3]), "up {up}");
            // the last link's past its far end, its own parameter 1 at 10.5 against the spine
            let far = [lead(5.0, Some((1.0, false)))];
            let map = if up { b } else { (-9.0, 4.0, 2.0) };
            let got = read(&[], &[(a, &[]), (map, &far)]);
            assert_eq!(got, Some([0.0, 0.0, 5.0]), "up {up}");
        }
    }
}
