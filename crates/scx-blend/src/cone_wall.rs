// Written for solidcorex. Apache-2.0.
//! The round on a plane and a cone wall along a ruling, where the ball's rail leaves the
//! cone (row `PT17`, ruling (a) of 12-05; [`crate::RollWhy::ConeWall`] with no cause), and
//! the chamfer there (row `PF1290`): the run's face is then the chord between the rails of
//! the ball at the chamfer's offsets, and the region is written the same way.
//!
//! **The pin's method** (`fillet_executive::session::trim_at_creases`): the round's sheet,
//! traced on the supports continued past their faces, is cut at the body's faces (the
//! creases) and sewn in.
//!
//! **Here**, as [`crate::crease_trim`] does for a chamfer: one Boolean, `B \ W`, where `W` is
//! the solid between the round and the edge. The chain is traced with both supports continued
//! past their faces from the start ([`crate::plan::plan_continuing`]), and `W` is written
//! exactly, as one draft with five faces:
//!
//! - the round: the run's face ([`crate::geom::square_ended`], the certified net the insert
//!   builds for the same run), its ends cut by the edge's end faces' planes;
//! - the two strips on the supports' own surfaces (the same surfaces as the body's faces, so
//!   the Boolean meets them as coincident), each between the edge's line and its rail; every
//!   pcurve exact ([`scx_surface::pcurve_of`]: a line on the plane, a conic through the cone's chart),
//!   the rail's the trace's own on its support;
//! - the two caps on those planes, each between the edge's end point, the rib and the rails'
//!   ends, bounded by the planes' sections of the supports (a line, a conic). An end face that
//!   is no plane (a net) leaves the cap square to the edge past it ([`past_end`], row
//!   `PF6026`), and the Boolean cuts the round at the face: only where the body is proved to
//!   have nothing in `W` past the end ([`nothing_past`]).
//!
//! `W` then lies between the end faces' planes as written, and is taken from the body (row
//! SD8: the caps once stood square to the edge past its ends and `W` was cut by the slab
//! between the end faces with a second Boolean; on the planes themselves that Boolean has
//! nothing to cut). The band must reach past both ends of the edge, the rails crossing both
//! planes. Where the ball's centres fold back on the edge itself the refusal stands
//! ([`crate::WallCause::Folds`]); where they fold back past an end (in the WR-609 reach the
//! trace would run past it), the band ends at the fold, so the march past that end stops
//! `MARCH_TO` of the way to it.
//!
//! The strips and caps are exact. The round is the insert's net, certified, or sampled where
//! the caller samples: its rails then record what they owe, as the insert's do.

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, Operand, Origin};
use scx_curve::{Curve, Curve2, Line};
use scx_num::budget::{Budget, Stop, Stopped};
use scx_num::cert::{Basis, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::analytic::{self, Intersection};
use scx_surface::blend::{Blend, Section};
use scx_surface::{Closed, Plane, Surface};

use crate::carry_on::{stopped, stops};
use crate::crease_trim::{Creased, Cut, end_plane};
use crate::geom::Off;
use crate::region_writer::{RegionEdge, RegionFace, RegionUse, closed_region};
use crate::{
    Bend, BlendAsk, Chamfer, FaceEnd, FaceRail, GeomError, InsertError, MadeFace, Plan, PlanError,
    Planned, Rib, Size,
};

/// Where centres fold back past an end, how far the march runs on past that end, as a share
/// of the way to the fold (the trace ends short of the fold, where the band ends).
const MARCH_TO: f64 = 0.75;

/// The solid `W` of one edge ([`tool`]) and what is made of it.
struct Tool {
    body: Brep,
    /// The round's face on `body`.
    round: FaceId,
    /// The edge it is made along.
    edge: EdgeId,
    /// The blend of its run.
    blend: Blend,
    /// The box about `body`.
    held: Extent3d,
}

/// The body less the rounds of `plan`'s edges (the module docs), one region `W` an edge; the
/// centres of a lone edge fold back at the edge parameter `fold` where given. `None` where a
/// round is not built here (the crease's refusal then stands): a chain of more than one edge,
/// a fold on the edge or beside other edges, a region that is not made ([`tool`]), or a
/// Boolean stage that does not read one yet. Nothing is tried again: each `None` is the one
/// answer.
///
/// `held`: every chamfer must be proved to keep the distances asked ([`keeps_distances`]), an edge
/// beside no net too. Asked where a net wall brought the request here, and wherever it has more than
/// one edge (row `PF6003`). A lone edge that a cone wall or its own curve brought here keeps the
/// pin's fixed offsets, as before that row.
///
/// **More than one edge** (row `PF6003`, two rims of a slit chamfered at once): every region is
/// made on `body` as it stands, so they are taken only where no two come within the zone of
/// each other (their boxes, more than the zone apart): what one takes away then changes
/// nothing another was made from. Regions not proved apart are not built.
///
/// # Errors
///
/// A spent budget or a stop; [`InsertError::BreaksThrough`] where a region opens other air
/// ([`crate::room::opened`]).
pub(crate) fn cone_wall(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    fold: Option<(f64, Point3)>,
    held: bool,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let chains = plan.chains();
    let alone = chains.len() == 1;
    let held = held || !alone;
    // several edges: no fold (whose it is is not said), and each region taken away
    if !alone && (fold.is_some() || chains.iter().any(|c| c.bend() != Bend::Convex)) {
        return Ok(None);
    }
    let mut tools: Vec<Tool> = Vec::with_capacity(chains.len());
    let zone = cx.doc.resolution().zone().mm();
    for planned in chains {
        let Some(made) = tool(body, planned, asks, fold, held, budget, cx)? else {
            return Ok(None);
        };
        let apart = |t: &Tool| {
            scx_num::certified::above(t.held.min_distance_squared(&made.held), zone * zone)
        };
        if !tools.iter().all(apart) {
            return Ok(None);
        }
        tools.push(made);
    }
    take(body, plan, &tools, budget, cx)
}

/// The body less every one of `tools`, one Boolean each in plan order, their changes composed
/// into one edit of `body` (tool `i`'s region is its operand `i + 1`).
///
/// # Errors
///
/// As [`cone_wall`].
fn take(
    body: &Brep,
    plan: &Plan,
    tools: &[Tool],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let mut at = body.clone();
    let mut changes: Option<Changes> = None;
    for (step, (t, planned)) in tools.iter().zip(plan.chains()).enumerate() {
        budget.charge(1)?;
        cx.stop.check()?;
        // perf: the op is 1.7-2.7x the pin's on the cone-wall rounds and chamfers (5.2x at turn
        // 0.2 r 2), release op-only counts after row SD8's caps on the end faces' planes (7-8%
        // less than with the slab's Boolean); the rest is the certified net and this Boolean's
        // proofs (docs/13 "The cone-wall round's Boolean B \ W"; SD8, PF1231)
        let Ok(done) = boolean(&at, &t.body, BooleanOp::Subtract, cx) else {
            return Ok(None);
        };
        // held to the crease trim's checks of what a cut leaves: something, in no more pieces,
        // and no other air opened
        let left = crate::crease::solids(&done.body);
        if left == 0 || left > crate::crease::solids(&at) {
            return Ok(None);
        }
        if let Some(refused) = crate::room::opened(
            body,
            (&at, changes.as_ref()),
            (t.edge, planned.ask()),
            None,
            &done.body,
            &done.changes,
        ) {
            return Err(refused);
        }
        let k = u32::try_from(step + 1).unwrap_or(u32::MAX);
        let renumber = |o: Operand| {
            if o.raw() == 1 {
                Operand::from_raw(k)
            } else {
                o
            }
        };
        changes = Some(match changes {
            None => done.changes,
            Some(c) => c.then(done.changes, &done.body, renumber),
        });
        at = done.body;
    }
    let table: Vec<(FaceId, EdgeId)> = tools.iter().map(|t| (t.round, t.edge)).collect();
    let (changes, rounds) = crate::crease::own(changes.unwrap_or_default(), &table);
    let mut made = Vec::with_capacity(tools.len());
    for (chain, (t, planned)) in tools.iter().zip(plan.chains()).enumerate() {
        let before = made.len();
        made.extend(
            changes
                .faces
                .created
                .iter()
                .filter(|(f, os)| rounds.contains(f) && os.contains(Origin::Edge(t.edge)))
                .map(|(f, _)| MadeFace {
                    face: *f,
                    edge: t.edge,
                    chain,
                    ask: planned.ask(),
                    blend: crate::MadeBlend::Rolled(t.blend.clone()),
                }),
        );
        if made.len() == before {
            return Ok(None);
        }
    }
    Ok(Some((at, changes, made, Vec::new())))
}

/// The region `W` of `planned`'s one edge (the module docs), its centres folding back at the
/// edge parameter `fold` where given; `None` where it is not made: a chain of more than one
/// edge, a fold on the edge, an end past which `W` is not proved to meet nothing
/// ([`nothing_past`]), no trace across both end faces' planes, or a piece that does not build.
///
/// # Errors
///
/// A spent budget or a stop.
fn tool(
    body: &Brep,
    planned: &Planned,
    asks: &[BlendAsk],
    fold: Option<(f64, Point3)>,
    held: bool,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Tool>, InsertError> {
    let tolerance = cx.doc.resolution().approx();
    let tol = tolerance.mm();
    let [link] = planned.chain().links() else {
        return Ok(None);
    };
    let edge = link.sole();
    // the edge's own ask: the trace below continues this edge's faces, no other's
    let Some(ask) = asks.get(planned.ask()) else {
        return Ok(None);
    };
    let asks = [BlendAsk {
        edges: vec![edge],
        ..ask.clone()
    }];
    let Some(e) = body.edge(edge) else {
        return Ok(None);
    };
    let fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
    let &[fa, fb] = fins.as_slice() else {
        return Ok(None);
    };
    let [v0, v1] = e.ends();
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(None);
    };
    let (ts, te) = (interval.min(), interval.max());
    // centres that fold back on the edge itself leave part of it with no ball: refused
    if fold.is_some_and(|(t, _)| ts <= t && t <= te) {
        return Ok(None);
    }
    // centres that fold back past an end, but before their ball has left the body through
    // that end's face (the fold's centre on the edge's side of the end face's plane): the
    // body by that face has no ball, so there is no round to build; refused at once, before
    // any trace (decided from the centre in closed form, no tolerance)
    if let Some((t, centre)) = fold {
        let (v, chain_faces) = (if t < ts { v0 } else { v1 }, [fa, fb]);
        let keep = curve.point(0.5 * (ts + te));
        match end_plane(body, v, &chain_faces, keep) {
            Some(c) if (centre - c.at).dot(c.normal) < 0.0 => {}
            _ => return Ok(None),
        }
    }
    let fold = fold.map(|(t, _)| t);
    // centres that fold back past an end (in the reach the trace runs past it): the band
    // ends at the fold, so the march past that end stops short of it
    let to = [
        fold.filter(|t| *t < ts).map(|t| ts - MARCH_TO * (ts - t)),
        fold.filter(|t| *t > te).map(|t| te + MARCH_TO * (t - te)),
    ];
    let past = match crate::plan::plan_continuing(
        body,
        &asks,
        [fa, fb],
        to,
        tolerance,
        budget,
        cx.stop,
        cx.settings.proofs,
    ) {
        Ok(p) => p,
        Err(err @ (PlanError::Exhausted(_) | PlanError::Stopped)) => {
            return Err(InsertError::Plan(err));
        }
        Err(_) => return Ok(None),
    };
    let [chain] = past.chains() else {
        return Ok(None);
    };
    let Some(trace) = chain.trace() else {
        return Ok(None);
    };
    let [run] = trace.runs() else {
        return Ok(None);
    };
    let Some(spine) = run.blend().spine().single().cloned() else {
        return Ok(None);
    };
    // the band must run past both ends of the edge: where the ball's centres fold back short
    // of an end the trace ends there, and the round is not built
    let rails = run.rails();
    let [[a_lo, a_hi], [b_lo, b_hi]] = rails;
    let lo = a_lo.max(b_lo);
    let hi = a_hi.min(b_hi);
    if !(lo < ts && hi > te) {
        return Ok(None);
    }
    // the caps on the edge's end faces' planes, at its ends (row SD8), each normal along
    // the edge: the start's toward the edge, the end's away from it
    let mut chain_faces: Vec<FaceId> = fins.clone();
    chain_faces.extend(run.faces());
    let keep = curve.point(0.5 * (ts + te));
    // at an end face that is not a plane, square to the edge past it ([`past_end`])
    let mut caps = Vec::with_capacity(2);
    let mut run_on = Vec::new();
    for (v, t, way) in [(v0, ts, -1.0), (v1, te, 1.0)] {
        let cap = match end_plane(body, v, &chain_faces, keep) {
            Some(c) => Some((t, c)),
            None if planned.bend() == Bend::Convex
                && crate::crease_trim::end_face(body, v, &chain_faces).is_some() =>
            {
                let feet = run
                    .blend()
                    .supports()
                    .each_ref()
                    .map(|s| s.surface().point(s.rail().point(t)));
                run_on.push((t, way));
                past_end(
                    &spine,
                    &End {
                        t,
                        way,
                        feet,
                        within: [lo, hi],
                    },
                )
            }
            None => None,
        };
        let Some(cap) = cap else {
            return Ok(None);
        };
        caps.push(cap);
    }
    let &[(t0, p0), (t1, p1)] = caps.as_slice() else {
        return Ok(None);
    };
    let stations = [t0, t1];
    // each cap's plane and each rail's crossing of it
    let mut frames = Vec::with_capacity(2);
    // per station, each rail's crossing
    let mut crossings: Vec<f64> = Vec::with_capacity(4);
    for (t, dir) in [(t0, p0.normal), (t1, -p1.normal)] {
        let at = spine.point(t);
        // the reference axis least along the plane's normal, chosen up front
        let up = if dir.z.abs() < dir.x.abs().max(dir.y.abs()) {
            Vec3::new(0.0, 0.0, 1.0)
        } else {
            Vec3::new(1.0, 0.0, 0.0)
        };
        let Some(frame) = Frame::new(at, dir, up) else {
            return Ok(None);
        };
        frames.push(frame);
        for (s, [r_lo, r_hi]) in run.blend().supports().iter().zip(rails) {
            let rail = |t: f64| s.surface().point(s.rail().point(t));
            // settled to rounding: the rail's end there is a vertex on the cap's plane
            let Some(c) = crate::corner::crossing_settled(rail, (at, dir), t, run.spans(), tol)
            else {
                return Ok(None);
            };
            if !(r_lo <= c && c <= r_hi) {
                return Ok(None);
            }
            crossings.push(c);
        }
    }
    let (Some(&f0), Some(&f1)) = (frames.first(), frames.get(1)) else {
        return Ok(None);
    };
    let &[c00, c01, c10, c11] = crossings.as_slice() else {
        return Ok(None);
    };
    let (Some(o0), Some(o1)) = (Extent1d::new(c00, c10), Extent1d::new(c01, c11)) else {
        return Ok(None);
    };
    let Some(res) = Resolution::new(tolerance * 2.0) else {
        return Ok(None);
    };
    let [s0, _] = run.faces();
    let face = match crate::geom::square_ended(
        body,
        run,
        [(v0, s0, f0), (v1, s0, f1)],
        [o0, o1],
        tol,
        res,
        budget,
        cx.stop,
    ) {
        Ok(f) => f,
        Err(GeomError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(GeomError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };
    let (FaceEnd::Capped { rib: rib0, .. }, FaceEnd::Capped { rib: rib1, .. }) =
        (&face.ends()[0], &face.ends()[1])
    else {
        return Ok(None);
    };
    let supports: Vec<Surface> = run
        .faces()
        .iter()
        .filter_map(|f| body.face(*f).map(|x| x.surface().clone()))
        .collect();
    // a NURBS support as the same surface over a domain holding its rail (PF1302)
    let mut continued = Vec::with_capacity(supports.len());
    for (s, r) in supports.iter().zip(face.rails()) {
        let Some(c) = continued_net(s, r, tol) else {
            return Ok(None);
        };
        continued.push(c);
    }
    let supports = continued;
    // each rail's distance from its support as `W` writes it: the continuation rounds a net's
    // points anew, so the bound the trace gave is not of this surface
    let sampling = face.sampled().is_some() && !matches!(cx.settings.proofs, Proofs::Prove);
    let mut off = [None; 2];
    for ((o, s), r) in off.iter_mut().zip(&supports).zip(face.rails()) {
        *o = r.bound;
        let (Surface::Nurbs(_), Some(b)) = (s, r.bound) else {
            continue;
        };
        *o = match crate::geom::rail_gap(s, r, sampling, tol, budget, cx.stop) {
            Ok(g) => Some(b.max(g)),
            Err(Off::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(Off::Stopped) => return Err(InsertError::Stopped),
            Err(Off::Gap(_)) => return Ok(None),
        };
    }
    let Some(along) = along_edge(&spine, stations) else {
        return Ok(None);
    };
    let pieces = Pieces {
        spine: &spine,
        along: &along,
        stations,
        frames: [f0, f1],
        supports: &supports,
        round: face.surface(),
        rails: face.rails(),
        off,
        sampled: face.sampled(),
        ribs: [rib0, rib1],
        mid: 0.5 * (ts + te),
        res: cx.doc.resolution(),
        tol,
        doc: cx.doc,
    };
    let Some(sections) = sections(&pieces, budget, cx.stop)? else {
        return Ok(None);
    };
    let Some(on_nets) = net_pcurves(&pieces, &sections, budget, cx.stop)? else {
        return Ok(None);
    };
    if held && ask.section == Section::Chord {
        let edge_off = e.accuracy().map_or(0.0, |r| r.acc.length().mm());
        let kept = asked_distances(&ask.size, run.faces())
            .is_some_and(|asked| keeps_distances(&pieces, edge_off, asked));
        if !kept {
            return Ok(None);
        }
    }
    let Some(written) = write(&pieces, sections, &on_nets) else {
        return Ok(None);
    };
    let Written {
        body: w,
        round,
        caps: capped,
    } = written;
    // past an end face that is no plane `W` runs on: what it meets there is proved first
    let [r0, r1] = face.rails();
    for (t, way) in run_on {
        let (Some(out), Some(held)) = (spine.tangent_dir(t, Approach::Above), w.bounding_box())
        else {
            return Ok(None);
        };
        let cap = if way < 0.0 { t0 } else { t1 };
        // a point of `W` between the end and the cap: beside the edge, short of the round
        let m = 0.5 * (t + cap);
        let e = spine.point(m);
        let chord = r0.curve().point(m) + (r1.curve().point(m) - r0.curve().point(m)) * 0.5;
        let inside = e + (chord - e) * 0.2;
        let end = (spine.point(t), out.as_vec() * way);
        let capped = if way < 0.0 { capped[0] } else { capped[1] };
        if !cap_past(&w, capped, end, budget, cx)? {
            return Ok(None);
        }
        if !nothing_past(body, &held, end, inside, budget, cx)? {
            return Ok(None);
        }
    }
    let Some(held) = w.bounding_box() else {
        return Ok(None);
    };
    Ok(Some(Tool {
        body: w,
        round,
        edge,
        blend: run.blend().clone(),
        held,
    }))
}

/// An end of the edge whose cap [`past_end`] places.
struct End {
    /// The edge's parameter there, and which way it leaves the edge.
    t: f64,
    way: f64,
    /// The ball's feet there.
    feet: [Point3; 2],
    /// Where the band runs from and to.
    within: [f64; 2],
}

/// The cap of `W` past an end face that is no plane (row `PF6026`): square to the edge, a
/// quarter of the section past the end (a choice, checked by [`cap_past`]), so the Boolean cuts
/// the round at the end face itself, as the pin cuts its sheet by the end face's surface
/// (`bound_open_fillet_ends`). The station and the cut, its normal towards the edge; `None`
/// where the band ends short of it. The cap alone proves nothing of what `W` meets past the
/// end: [`cap_past`] and [`nothing_past`] do, once `W` is written.
fn past_end(spine: &Curve, end: &End) -> Option<(f64, Cut)> {
    let at = spine.point(end.t);
    let [a, b] = end.feet;
    let size = (a - at).length().max((b - at).length());
    let [run] = spine.jet::<1>(end.t, Approach::Above).d;
    let t = end.t + end.way * 0.25 * size / run.length();
    if !(end.within[0] < t && t < end.within[1]) {
        return None;
    }
    let normal = spine.tangent_dir(t, Approach::Above)?.as_vec() * -end.way;
    let at = spine.point(t);
    Some((t, Cut { at, normal }))
}

/// How far along `out` the space past an edge's end at `at` begins: more than the zone past it,
/// and past the rounding of products as large as `size`.
fn past(at: Point3, out: Vec3, zone: f64, size: f64) -> f64 {
    at.to_vec().dot(out) + zone + 16.0 * f64::EPSILON * (at.to_vec().length() + size)
}

/// How many pieces [`least_along`] encloses a curve in.
const CAP_PIECES: u32 = 64;

/// A lower bound on how far along `out` the curve `c` goes over `o`.
fn least_along(c: &Curve, o: Extent1d, out: Vec3) -> f64 {
    let at = |k: u32| {
        if k == CAP_PIECES {
            o.max()
        } else {
            o.min() + o.length() * f64::from(k) / f64::from(CAP_PIECES)
        }
    };
    (0..CAP_PIECES)
        .map(|k| {
            let e = c.enclose_over(at(k), at(k + 1));
            (e.x * Ivl::from(out.x) + e.y * Ivl::from(out.y) + e.z * Ivl::from(out.z)).lo
        })
        // a piece with no reading leaves the whole with none
        .fold(f64::INFINITY, |m, x| {
            if m.is_nan() || x.is_nan() {
                f64::NAN
            } else {
                m.min(x)
            }
        })
}

/// Whether the whole cap `cap` of `W` is proved more than the zone past the edge's end `at`
/// along `out`, the way the edge leaves the body there: in the part [`nothing_past`] proves
/// empty, so nothing of the cap is left on the body. An edge that turns past its end can bring
/// a cap square to it back before the end.
///
/// The cap is plane, so it goes least far along `out` on its boundary: each edge is enclosed,
/// less what the edge, its use and its vertices record.
///
/// # Errors
///
/// A spent budget or a stop.
fn cap_past(
    w: &Brep,
    cap: FaceId,
    (at, out): (Point3, Vec3),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(f) = w.face(cap) else {
        return Ok(false);
    };
    let Some(held) = w.bounding_box() else {
        return Ok(false);
    };
    let end = past(at, out, w.resolution().zone().mm(), held.size().length());
    for u in f.uses() {
        budget.charge(1)?;
        cx.stop.check()?;
        let Some(e) = w.edge(u.record().edge) else {
            return Ok(false);
        };
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Ok(false);
        };
        let ends = e
            .ends()
            .into_iter()
            .filter_map(|v| w.vertex(v)?.accuracy().map(|r| r.acc.length().mm()))
            .fold(0.0, f64::max);
        let slack = e.accuracy().map_or(0.0, |r| r.acc.length().mm())
            + u.bound().map_or(0.0, |r| r.acc.length().mm())
            + ends;
        if !scx_num::certified::above(least_along(curve, *interval, out) - slack, end) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The most parts [`nothing_past`] halves one face into.
const PARTS: usize = 1024;

/// Whether it is proved that `body` has no material in the part of the box `within` more than
/// the zone past `at` along `out` (an edge's end, and the way the edge leaves the body there):
/// no face of the body, the end face and the supports among them, comes into that part, so it
/// is all material or all empty, and `inside`, a point of it, is outside the body.
///
/// Each face's uv box is halved until each part is enclosed before the end or clear of the
/// box; a part that stays in it is no proof, also where the face's trim leaves it out.
///
/// # Errors
///
/// A spent budget or a stop.
fn nothing_past(
    body: &Brep,
    within: &Extent3d,
    (at, out): (Point3, Vec3),
    inside: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let zone = body.resolution().zone().mm();
    if !((inside - at).dot(out) > zone && within.min_distance_to_point(inside) <= 0.0) {
        return Ok(false);
    }
    // the end along `out`, less the rounding of the products
    let end = at.to_vec().dot(out) + zone;
    let end = end - 16.0 * f64::EPSILON * (at.to_vec().length() + within.size().length());
    for f in body.faces() {
        let (s, Some(whole)) = (f.surface(), f.uv_box()) else {
            return Ok(false);
        };
        let mut open = vec![whole];
        let mut seen = 0_usize;
        while let Some(b) = open.pop() {
            budget.charge(1)?;
            cx.stop.check()?;
            seen += 1;
            if seen > PARTS {
                return Ok(false);
            }
            if s.range_along(out, b).is_some_and(|r| r.hi <= end)
                || s.box_over(b)
                    .is_some_and(|x| x.min_distance_squared(within) > 0.0)
            {
                continue;
            }
            let (lo, hi) = (b.min(), b.max());
            let m = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
            let across = |a: Point2, b: Point2| s.point(a).distance(s.point(b));
            let along_u = across(Point2::new(lo.x, m.y), Point2::new(hi.x, m.y))
                >= across(Point2::new(m.x, lo.y), Point2::new(m.x, hi.y));
            let halves = if along_u {
                [[lo.x, lo.y, m.x, hi.y], [m.x, lo.y, hi.x, hi.y]]
            } else {
                [[lo.x, lo.y, hi.x, m.y], [lo.x, m.y, hi.x, hi.y]]
            };
            for [x0, y0, x1, y1] in halves {
                let Some(h) = Extent2d::from_bounds(x0, y0, x1, y1) else {
                    return Ok(false);
                };
                open.push(h);
            }
        }
    }
    match scx_bodyq::classify_point(body, inside, budget, cx.stop) {
        Ok(scx_bodyq::PointClass::In(r)) => Ok(body.region(r).is_some_and(|r| !r.is_solid())),
        Err(e) if stops(e.kind()) => Err(stopped(e.kind(), cx)),
        Ok(_) | Err(_) => Ok(false),
    }
}

/// What `W` is written from ([`write`]).
struct Pieces<'a> {
    spine: &'a Curve,
    /// The edge between the stations, and its span ([`along_edge`]).
    along: &'a (Curve, Extent1d),
    /// The cap stations on the spine, start and end: the edge's ends.
    stations: [f64; 2],
    /// The caps' planes: the end faces'.
    frames: [Frame; 2],
    /// The supports' surfaces, support `j` rail `j`'s.
    supports: &'a [Surface],
    round: &'a Surface,
    rails: &'a [FaceRail; 2],
    /// How far each rail stands off its support in `supports`, at most.
    off: [Option<f64>; 2],
    /// What the rails' bounds owe where the round's net is sampled ([`BlendFace::sampled`]).
    sampled: Option<Basis>,
    ribs: [&'a Rib; 2],
    /// A spine parameter inside the edge.
    mid: f64,
    res: Resolution,
    tol: f64,
    doc: &'a scx_brep::Document,
}

/// `W` written, and its round's face.
struct Written {
    body: Brep,
    /// The round's face.
    round: FaceId,
    /// The caps' faces, at the start and the end.
    caps: [FaceId; 2],
}

/// `W` written by the region writer ([`closed_region`], the module docs); `None` where a
/// piece does not build.
#[allow(clippy::too_many_lines)]
fn write(p: &Pieces<'_>, cuts: Vec<Placed>, on_nets: &OnNets) -> Option<Written> {
    let [r0, r1] = p.rails;
    let [rib0, rib1] = p.ribs;
    let (Some(sa), Some(sb)) = (p.supports.first(), p.supports.get(1)) else {
        return None;
    };
    // the vertices: the edge's points at the stations (0, 1), and the rails' ends (2 + 2j + k)
    let ([a0, a1], [e00, e01, e10, e11]) = spots(p);
    let caps_on = p.frames.map(|f| Surface::Plane(Plane::new(f)));
    let vertices = [a0, a1, e00, e01, e10, e11];
    let vr = |j: usize, k: usize| 2 + 2 * j + k;
    let mut edges: Vec<RegionEdge> = Vec::with_capacity(9);
    let mut add = |curve: Curve, over: Extent1d, ends: [usize; 2], accuracy| {
        edges.push(RegionEdge {
            curve,
            over,
            ends,
            accuracy,
        });
        edges.len() - 1
    };
    // the edge between the stations
    let l = add(p.along.0.clone(), p.along.1, [0, 1], None);
    // the rails
    let [er0, er1] = [
        add(r0.curve().clone(), r0.over(), [vr(0, 0), vr(0, 1)], None),
        add(r1.curve().clone(), r1.over(), [vr(1, 0), vr(1, 1)], None),
    ];
    // the ribs, each from rail 0's end to rail 1's or back: (edge, forward), start then end
    let ribs = [(rib0, e00, e10, 0), (rib1, e01, e11, 1)].map(|(rib, p0, p1, k)| {
        let o = rib.over();
        let start = rib.curve().point(o.min());
        let forward = (start - p0).length() <= (start - p1).length();
        let vs = if forward {
            [vr(0, k), vr(1, k)]
        } else {
            [vr(1, k), vr(0, k)]
        };
        (
            add(rib.curve().clone(), o, vs, rib.sampled.clone()),
            forward,
        )
    });
    // the caps' sections of each support, from the edge's point to the rail's end: (edge,
    // forward) for support 0 at the start and the end, then support 1's
    let mut sections: Vec<(usize, bool)> = Vec::with_capacity(4);
    let mut pieces = cuts.into_iter();
    for j in 0..2 {
        for k in 0..2 {
            let (curve, over, forward) = pieces.next()?;
            let vs = if forward {
                [k, vr(j, k)]
            } else {
                [vr(j, k), k]
            };
            sections.push((add(curve, over, vs, None), forward));
        }
    }
    let use_of = |edge: usize, forward: bool, pcurve: Option<Curve2>, bound| RegionUse {
        edge,
        sense: if forward {
            Sense::Forward
        } else {
            Sense::Reversed
        },
        pcurve,
        bound,
    };
    // a section's use, run out from the edge's point (`out`) or back to it; on its support
    // (`on_support`) a traced support's use carries the fitted pcurve, on the cap the writer
    // finds the exact one
    let sec = |j: usize, k: usize, out: bool, on_support: bool| {
        let &(e, forward) = sections.get(2 * j + k)?;
        let pc = on_support
            .then(|| on_nets.get(j).and_then(|n| n.as_ref()?.get(1 + k).cloned()))
            .flatten();
        Some(use_of(e, forward == out, pc, None))
    };
    // a rib's use, run from rail 0's end (`from_rail0`) or from rail 1's
    let rib_use = |k: usize, from_rail0: bool, on: Option<Curve2>| {
        let &(e, forward) = ribs.get(k)?;
        Some(use_of(e, forward == from_rail0, on, None))
    };
    let rail_bound = |off: Option<f64>| {
        match p.sampled {
            Some(b) => crate::insert::sampled_bound(off, b),
            None => crate::insert::use_bound(off),
        }
        .ok()
    };
    let mut faces = Vec::with_capacity(5);
    // the strips: along the edge, out to the rail at the end, back along the rail, in at the
    // start
    let sides = [(sa, r0, er0), (sb, r1, er1)];
    for (j, ((s, r, e), off)) in sides.into_iter().zip(p.off).enumerate() {
        faces.push(RegionFace {
            surface: s.clone(),
            uses: vec![
                use_of(
                    l,
                    true,
                    on_nets.get(j).and_then(|n| n.as_ref()?.first().cloned()),
                    None,
                ),
                sec(j, 1, true, true)?,
                use_of(e, false, Some(r.on_support().clone()), rail_bound(off)?),
                sec(j, 0, false, true)?,
            ],
        });
    }
    // the round: along rail 0, across the end's rib, back along rail 1, across the start's
    let round_at = faces.len();
    faces.push(RegionFace {
        surface: p.round.clone(),
        uses: vec![
            use_of(er0, true, Some(r0.on_blend().clone()), None),
            rib_use(1, true, Some(rib1.on_blend().clone()))?,
            use_of(er1, false, Some(r1.on_blend().clone()), None),
            rib_use(0, false, Some(rib0.on_blend().clone()))?,
        ],
    });
    // the caps: out along support 0's section, across the rib, back along support 1's
    for (k, (cap, rib)) in caps_on.into_iter().zip([rib0, rib1]).enumerate() {
        faces.push(RegionFace {
            surface: cap,
            uses: vec![
                sec(0, k, true, false)?,
                rib_use(k, true, rib.on_face.clone())?,
                sec(1, k, false, false)?,
            ],
        });
    }
    // a point inside, beside the edge at the middle station: a fifth of the way from the
    // edge to the chord between the feet, short of the round
    let m = p.spine.point(p.mid);
    let (f0, f1) = (r0.curve().point(p.mid), r1.curve().point(p.mid));
    let chord_mid = f0 + (f1 - f0) * 0.5;
    let inside = m + (chord_mid - m) * 0.2;
    let got = closed_region(&vertices, edges, faces, inside, *p.doc);
    let (body, ids) = got.ok()?;
    let id = |k: usize| ids.get(round_at + k).copied();
    Some(Written {
        body,
        round: id(0)?,
        caps: [id(1)?, id(2)?],
    })
}

/// `s` continued past its face as the trace continued it, as a surface whose own domain
/// holds the rail `r` on it: a NURBS surface is the same surface over a domain grown to the
/// box of the rail's pcurve at its ends and middle, grown again by that box's size in each direction so the
/// cap's sections and the edge run on it too ([`NurbsSurface::extended`]: every line of the
/// net continued as its end piece's polynomial, bit for bit on its own domain), the march's
/// continuation, a ruled direction continued as its own segments so an extruded wall stays an
/// extrusion (row PF1999, [`NurbsSurface::extended_ruled_bounded`]); `None` where that continuation's certified bound exceeds `tol` or does not
/// build. Any other kind continues as itself.
///
/// [`NurbsSurface::extended`]: scx_nurbs_surface::NurbsSurface::extended
/// [`NurbsSurface::extended_ruled_bounded`]: scx_nurbs_surface::NurbsSurface::extended_ruled_bounded
fn continued_net(s: &Surface, r: &FaceRail, tol: f64) -> Option<Surface> {
    let Surface::Nurbs(n) = s else {
        return Some(s.clone());
    };
    let o = r.over();
    let mut held = n.domain();
    for t in [o.min(), o.mid(), o.max()] {
        let q = r.on_support().point(t);
        held = held.union(Extent2d::from_bounds(q.x, q.y, q.x, q.y)?);
    }
    // each direction by its own size: the two parameters need not measure alike (an arc's angle
    // beside a length), and an arc run on by the other's size passes where its weights vanish
    let size = Vec2::new(held.x_interval().length(), held.y_interval().length());
    let held = held.expanded_vec(size)?;
    let (grown, bound) = n.extended_ruled_bounded(held).ok()?;
    let within = grown.moved_by(bound)?;
    (within <= tol).then(|| Surface::Nurbs(std::sync::Arc::new(grown)))
}

/// The edge between the cap stations `[s0, s1]` on the spine, and the span of it that is
/// that piece: on a line the line through the stations' points over `[0, 1]`; on a NURBS
/// edge (row PF1986) the spine itself continued past its ends to the stations, each end piece
/// as its own polynomial ([`scx_nurbs::NurbsCurve::extended`]), as the trace and the
/// supports ([`continued_net`]) continue it, so it lies on both continued supports. `None`
/// for any other kind, or where it does not build.
fn along_edge(spine: &Curve, [s0, s1]: [f64; 2]) -> Option<(Curve, Extent1d)> {
    match spine {
        Curve::Line(_) => Some((
            Curve::Line(Line::through(spine.point(s0), spine.point(s1)).ok()?),
            Extent1d::new(0.0, 1.0)?,
        )),
        Curve::Nurbs(n) => {
            let over = Extent1d::new(s0, s1)?;
            let grown = n.extended(over).ok()?;
            Some((Curve::Nurbs(std::sync::Arc::new(grown)), over))
        }
        _ => None,
    }
}

/// Per support, on a NURBS one (`None` on any other, whose pcurves are the exact writer's):
/// the pcurves of the edge's line between the stations, then of its sections by the caps at
/// the start and the end, each by its edge's parameter.
type OnNets = Vec<Option<[Curve2; 3]>>;

/// The pcurves [`OnNets`] holds: on a NURBS support, where no closed form gives them, each
/// fitted and certified within the tolerance (`scx_surface::fit_pcurve`, exact where
/// [`scx_surface::pcurve_of`] has one), so the use needs no record of its own; `None` where
/// one does not fit (PF1302).
///
/// # Errors
///
/// A spent budget or a stop.
fn net_pcurves(
    p: &Pieces<'_>,
    cuts: &[Placed],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<OnNets>, InsertError> {
    let (line, unit) = (&p.along.0, p.along.1);
    let aim = scx_surface::PcurveAim::within(p.tol);
    let mut out = Vec::with_capacity(2);
    for (j, s) in p.supports.iter().enumerate() {
        if !matches!(s, Surface::Nurbs(_)) {
            out.push(None);
            continue;
        }
        let mut three = Vec::with_capacity(3);
        let mut asks = vec![(line, unit)];
        for k in 0..2 {
            let Some((c, over, _)) = cuts.get(2 * j + k) else {
                return Ok(None);
            };
            asks.push((c, *over));
        }
        for (c, over) in asks {
            match scx_surface::fit_pcurve(c, s, over, aim, p.res, budget, stop) {
                Ok(f) => three.push(f.curve()),
                Err(scx_surface::PcurveFitError::Exhausted(x)) => {
                    return Err(InsertError::from(x));
                }
                Err(scx_surface::PcurveFitError::Stopped) => {
                    return Err(InsertError::from(Stopped));
                }
                Err(_) => return Ok(None),
            }
        }
        let Ok(three) = <[Curve2; 3]>::try_from(three) else {
            return Ok(None);
        };
        out.push(Some(three));
    }
    Ok(Some(out))
}

/// The distances the chamfer asks along the two `faces`, in their order; `None` for a size that
/// is not asked as distances (an angle, offsets).
fn asked_distances(size: &Size, faces: [FaceId; 2]) -> Option<[f64; 2]> {
    match size {
        Size::Chamfer(Chamfer::Equal(d)) => Some([d.mm(); 2]),
        Size::Chamfer(Chamfer::Distances {
            first,
            second,
            along,
        }) => {
            let k = faces.iter().position(|f| f == along)?;
            let (first, second) = (first.mm(), second.mm());
            Some(if k == 0 {
                [first, second]
            } else {
                [second, first]
            })
        }
        _ => None,
    }
}

/// Whether a chamfer traced at fixed offsets, read at the edge's middle, is proved to keep the
/// distances `asked` along both its faces within the tolerance (ruling D59). Where a wall bends
/// across the edge those offsets' feet stand off them, which only a chamfer held from the edge
/// keeps (rows `PF5465`, `PF7463`); it is not built here.
///
/// The feet built are read, not the offsets they were made from:
/// - each wall is a plane or a net whose control points lie in one plane, to the rounding of
///   their coordinates. The net is then in that plane (its weights are positive: the convex
///   hull), and its section square to a straight edge is a straight segment of `W`'s support
///   face, whose sides are the edge and the rail: the distance along the wall is the straight
///   one;
/// - the edge and the rail are enclosed along the direction in the plane square to the edge,
///   each over its whole length, so the distance between them holds at every station;
/// - the rail is enclosed along the wall's normal too, within the tolerance of its plane: the wall's
///   point nearest a rail's point stands where that point does along the wall, so how far the rail
///   is off the wall does not enter the distance. (The trace's own record of the rail is an
///   allowance, the whole tolerance, not what the rail does.)
/// - the edge's record widens the distance.
///
/// Any other wall is not proved.
fn keeps_distances(p: &Pieces<'_>, edge_off: f64, asked: [f64; 2]) -> bool {
    let (line, over) = (&p.along.0, p.along.1);
    let run = line.point(over.max()) - line.point(over.min());
    let Some(u) = run.normalized().map(scx_num::vector3d::UnitVec3::as_vec) else {
        return false;
    };
    p.supports
        .iter()
        .zip(p.rails)
        .zip(asked)
        .all(|((s, rail), d)| {
            let Some((on, n)) = flat_wall(s) else {
                return false;
            };
            let Some(m) = n
                .cross(u)
                .normalized()
                .map(scx_num::vector3d::UnitVec3::as_vec)
            else {
                return false;
            };
            // from the edge's own start, so the products round at the size of the part's reach
            let at = line.point(over.min());
            let (Some(edge), Some(foot), Some(off)) = (
                spread(line, over, at, m),
                spread(rail.curve(), rail.over(), at, m),
                spread(rail.curve(), rail.over(), on, n),
            ) else {
                return false;
            };
            let gap = foot - edge;
            // the wall's side of the edge: either way along `m`
            let (lo, hi) = if gap.lo > 0.0 {
                (gap.lo, gap.hi)
            } else {
                (-gap.hi, -gap.lo)
            };
            let (slack, d) = (Ivl::from(edge_off), Ivl::from(d));
            [
                (Ivl::from(hi) + slack - d).hi,
                (d + slack - Ivl::from(lo)).hi,
                off.hi,
                -off.lo,
            ]
            .into_iter()
            .all(|x| scx_num::certified::above(p.tol, x))
        })
}

/// A point and the unit normal of the plane `s` lies in: a plane's, or that of a net whose control
/// points all lie in one plane to the rounding of their coordinates. `None` for any other surface.
fn flat_wall(s: &Surface) -> Option<(Point3, Vec3)> {
    let net = match s {
        Surface::Plane(q) => return Some((q.frame().origin(), q.frame().z().into())),
        Surface::Nurbs(net) => net,
        _ => return None,
    };
    let d = net.domain();
    let mid = Point2::new(d.x_interval().mid(), d.y_interval().mid());
    let n: Vec3 = s.normal(mid, [Approach::Above; 2])?.into();
    let on = s.point(mid);
    let far = net
        .points()
        .points()
        .iter()
        .map(|q| Point3::from(*q).to_vec().length())
        .fold(on.to_vec().length(), f64::max);
    // the coordinates' rounding, and that of the normal and the products read with them
    let room = 64.0 * f64::EPSILON * (far + net_size(net));
    net.points()
        .points()
        .iter()
        .all(|q| (Point3::from(*q) - on).dot(n).abs() <= room)
        .then_some((on, n))
}

/// How far from `at` along `m` the curve `c` runs over `over`: a line by its ends, a NURBS curve
/// by its control points, whose hull holds it. `None` for a curve of another kind.
fn spread(c: &Curve, over: Extent1d, at: Point3, m: Vec3) -> Option<Ivl> {
    let along = |q: Point3| {
        let v = q - at;
        Ivl::from(v.x) * Ivl::from(m.x)
            + Ivl::from(v.y) * Ivl::from(m.y)
            + Ivl::from(v.z) * Ivl::from(m.z)
    };
    let ends = [over.min(), over.max()].map(|t| along(c.point(t)));
    let whole = ends[0].hull(ends[1]);
    match c {
        Curve::Line(_) => Some(whole),
        Curve::Nurbs(n) => Some(
            n.points()
                .iter()
                .fold(whole, |h, q| h.hull(along(Point3::from(*q)))),
        ),
        _ => None,
    }
}

/// The diagonal of the box about `n`'s control points: how far any section of its spans
/// can reach from a point of it.
fn net_size(n: &scx_nurbs_surface::NurbsSurface<3>) -> f64 {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in n.points().points() {
        for ((l, h), x) in lo.iter_mut().zip(hi.iter_mut()).zip(p) {
            *l = l.min(*x);
            *h = h.max(*x);
        }
    }
    Vec3::new(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]).length()
}

/// A section's curve, the span of it that is the cut, and whether it runs from the edge's point
/// to the rail's end.
type Placed = (Curve, Extent1d, bool);

/// The edge's points at the stations, and the rails' ends (rail 0's start and end, then
/// rail 1's).
fn spots(p: &Pieces<'_>) -> ([Point3; 2], [Point3; 4]) {
    let [r0, r1] = p.rails;
    let rail_end = |r: &FaceRail, k: usize| {
        let o = r.over();
        r.curve().point(if k == 0 { o.min() } else { o.max() })
    };
    (
        p.stations.map(|t| p.spine.point(t)),
        [
            rail_end(r0, 0),
            rail_end(r0, 1),
            rail_end(r1, 0),
            rail_end(r1, 1),
        ],
    )
}

/// The caps' sections of each support, from the edge's point to the rail's end, support 0's
/// at the start and the end of the edge, then support 1's ([`section`]); `None` where one is
/// not found.
///
/// # Errors
///
/// A spent budget or a stop (PF1489): the inversions that place the section's ends are metered
/// and cancelled by the caller's.
fn sections(
    p: &Pieces<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Placed>>, InsertError> {
    let (Some(sa), Some(sb)) = (p.supports.first(), p.supports.get(1)) else {
        return Ok(None);
    };
    let ([a0, a1], [e00, e01, e10, e11]) = spots(p);
    let caps_on = p.frames.map(|f| Surface::Plane(Plane::new(f)));
    let mut cuts = Vec::with_capacity(4);
    for (s, ends_j) in [(sa, [e00, e01]), (sb, [e10, e11])] {
        for (cap, (from, to)) in caps_on.iter().zip([a0, a1].into_iter().zip(ends_j)) {
            let Some(cut) = section(s, cap, (from, to), p.res, budget, stop)? else {
                return Ok(None);
            };
            cuts.push(cut);
        }
    }
    Ok(Some(cuts))
}

/// The section of the support `s` by the cap's plane `cap`, from `from` (the edge's point)
/// to `to` (the rail's end): a line on a plane, else the closed form's curve whose span holds
/// both, over the piece between them, and whether the curve runs from `from` to `to`.
fn section(
    s: &Surface,
    cap: &Surface,
    (from, to): (Point3, Point3),
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Placed>, InsertError> {
    if let Surface::Plane(_) = s {
        let plane = (|| {
            Some((
                Curve::Line(Line::through(from, to).ok()?),
                Extent1d::new(0.0, 1.0)?,
                true,
            ))
        })();
        return Ok(plane);
    }
    let tol = res.approx().mm();
    // The foot's uv; a spent budget or a set stop ends the build, an undecided foot is none
    // and any other failure is the build's refusal (row `PF1555`).
    let mut uv = |surface: &Surface, q: Point3| -> Result<Option<Point2>, InsertError> {
        let inverted = surface.invert(q, None, None, budget, stop);
        Ok(crate::foot::on_surface(inverted)?.map(|i| i.foot().at))
    };
    let mut around = |surface: &Surface| -> Result<Option<Extent2d>, InsertError> {
        let (Some(a), Some(b)) = (uv(surface, from)?, uv(surface, to)?) else {
            return Ok(None);
        };
        let pad = 0.5 * ((a.x - b.x).abs().max((a.y - b.y).abs())) + tol;
        Ok(Extent2d::from_bounds(
            a.x.min(b.x) - pad,
            a.y.min(b.y) - pad,
            a.x.max(b.x) + pad,
            a.y.max(b.y) + pad,
        ))
    };
    // a NURBS support is its net over its own domain only: the box about the two ends,
    // padded, is cut to it, as the closed form answers only inside that domain (row PF1986,
    // w 1 h 1.5 r 3: the caps stand far past the edge's ends, and the pad reached past the
    // continued wall's edge)
    let se = match s {
        Surface::Nurbs(n) => around(s)?.and_then(|e| e.intersect(n.domain())),
        _ => around(s)?,
    };
    // a NURBS support's section by the cap (an extrusion's carried generator) is answered only
    // for whole spans, so the cap's box is grown by the net's size to hold them (PF1302)
    let ce = match s {
        Surface::Nurbs(n) => around(cap)?.and_then(|e| e.expanded(net_size(n))),
        _ => around(cap)?,
    };
    let boxes = (se, ce);
    let (Some(se), Some(ce)) = boxes else {
        return Ok(None);
    };
    let got = analytic::intersect(s, &se, cap, &ce, [Accuracy::ZERO; 2], res);
    let Closed::Solved(Intersection::Pieces { curves, .. }) = got else {
        return Ok(None);
    };
    // Each end's place on a piece: certified for a NURBS piece (a carried generator), under the
    // caller's budget and stop; a spent budget or a stop ends the build.
    let mut at = |curve: &Curve, span: &Extent1d, q: Point3| -> Result<Option<f64>, InsertError> {
        match curve.invert_within(q, Some(span), budget, stop) {
            Ok(f) => {
                let f = f.foot();
                Ok((f.distance <= tol).then_some(f.at))
            }
            Err(scx_curve::CurveError::Exhausted(x)) => Err(InsertError::from(x)),
            Err(scx_curve::CurveError::Stopped) => Err(InsertError::from(Stopped)),
            Err(_) => Ok(None),
        }
    };
    for piece in curves {
        let (Some(t0), Some(t1)) = (
            at(&piece.curve, &piece.span, from)?,
            at(&piece.curve, &piece.span, to)?,
        ) else {
            continue;
        };
        let Some(over) = Extent1d::new(t0.min(t1), t0.max(t1)) else {
            continue;
        };
        return Ok(Some((piece.curve, over, t0 <= t1)));
    }
    Ok(None)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;

    /// The plane `z = 0` as one bilinear NURBS patch over `[-50, 50]^2`: a support whose foot
    /// is a certified search, charged to a budget and polled against a stop.
    fn net_plane() -> Surface {
        let knots = || KnotVector::new(1, vec![-50.0, -50.0, 50.0, 50.0]).unwrap();
        let points = vec![
            [-50.0, -50.0, 0.0],
            [-50.0, 50.0, 0.0],
            [50.0, -50.0, 0.0],
            [50.0, 50.0, 0.0],
        ];
        let net = Net::new(2, 2, points).unwrap();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(knots(), knots(), net, None).unwrap(),
        ))
    }

    /// Row `PF6026`: the space past an edge's end at `y = 10`, a box from `y = 9` to 13, holds
    /// nothing of a block that ends there, and something of one 1 longer; the point read is
    /// outside both.
    #[test]
    fn a_body_that_reaches_past_the_end_is_not_proved_clear_of_it() {
        use scx_brep::op::{NoTrace, Scratch, Settings};
        let doc = scx_brep::Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let within =
            Extent3d::from_corners(Point3::new(0.0, 9.0, 0.0), Point3::new(5.0, 13.0, 5.0))
                .unwrap();
        for (long, clear) in [(10.0, true), (11.0, false)] {
            let size = [10.0, long, 10.0].map(scx_num::units::Length::from_mm);
            let body = scx_testkit::bodies::made::block(&Frame::WORLD, size, &doc)
                .unwrap()
                .body;
            let end = (Point3::new(0.0, 10.0, 5.0), Vec3::Y);
            let inside = Point3::new(1.0, 12.0, 1.0);
            let got = nothing_past(&body, &within, end, inside, &mut Budget::unlimited(), &cx);
            assert_eq!(got.unwrap(), clear, "{long} long");
        }
    }

    /// Row `PF6026`: past an end where the edge leaves along x and then turns, `(t, t^2 / 4)`,
    /// the plane square to it at `t = 1` comes back to `x = -0.375` at `y = 3`, though its point
    /// on the edge stands 1 ahead; one square to a straight edge stays 1 ahead.
    #[test]
    fn a_cap_past_a_turning_edge_can_come_back_before_the_end() {
        let least = |to: Point3| {
            let foot = Point3::new(1.0, if to.x < 0.0 { 0.25 } else { 0.0 }, 0.0);
            let side = Curve::Line(Line::through(foot, to).unwrap());
            least_along(&side, Extent1d::new(0.0, 1.0).unwrap(), Vec3::X)
        };
        let end = past(Point3::ORIGIN, Vec3::X, 1e-8, 10.0);
        let back = least(Point3::new(-0.375, 3.0, 0.0));
        assert!((back + 0.375).abs() < 1e-9 && back < end, "{back}");
        assert!(least(Point3::new(1.0, 3.0, 0.0)) > end);
    }

    /// PF1489: the inversions that place a section's ends on a curved support are metered by
    /// the caller's budget and cancelled by its stop, not an unlimited one of their own.
    #[test]
    fn a_sections_ends_are_placed_under_the_callers_budget_and_stop() {
        let support = net_plane();
        let cap = Surface::Plane(Plane::new(Frame::WORLD));
        let ends = (Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0));
        let res = scx_brep::Document::default().resolution();
        let ok = section(
            &support,
            &cap,
            ends,
            res,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(ok.is_ok(), "{ok:?}");
        let spent = section(&support, &cap, ends, res, &mut Budget::new(0), &Stop::new());
        assert!(matches!(spent, Err(InsertError::Exhausted(_))), "{spent:?}");
        let stop = Stop::new();
        stop.set();
        let stopped = section(&support, &cap, ends, res, &mut Budget::unlimited(), &stop);
        assert!(matches!(stopped, Err(InsertError::Stopped)), "{stopped:?}");
    }
}
