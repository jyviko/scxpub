// Written for solidcorex. Apache-2.0.
//! [`edit_faces`]: faces of a body refitted in place to new degrees and spans, each kept only
//! within a certified bound of how far it moved, and the body's edges kept shut (the pin's ops
//! `surface_cvs::edit::edit_faces`, PF4576). [`super::rebuild_face`] is its one-face case.
//!
//! Each picked face is read as a net edit reads it ([`super::edit_net`]: a NURBS face's own
//! net, an analytic face's exact form, a plane's Coons spline) and refitted on its own box
//! ([`refit`]). The knots each fit will have are planned before any fit: the space's (spans of
//! one length, [`refit_knots`]), each held row's own, each inner edge's shared. Each edge of a
//! picked face is then one of five kinds ([`EdgeKind`]), decided from its uses and the
//! geometry, never from a face's type:
//! - **free** (one use): it moves with its face;
//! - **seam** (both uses on one picked face, a closed face): one boundary row is made the
//!   other's exactly;
//! - **inner** (two picked faces): the second face's row is made the first's exactly, on one
//!   knot vector (up to the affine map between the faces' domains, [`knots_onto`]), which
//!   needs one degree and one span count along it on both, or it is refused
//!   ([`NetRefusal::SpansDiffer`]);
//! - **held** (a neighbour not picked, and the face's own boundary row a curve of the refit's
//!   space along that side, [`held_row`]): the row is the old one, raised and refined exactly
//!   on the knots it comes with, and the edge does not move at all;
//! - **followed** (a neighbour not picked, the edge not held): the moved edge is taken by its
//!   neighbour: a planar one while the edge stays in its plane (as a net edit's is), any
//!   other where the edge is proved on its surface within the body's zone (its pcurve there
//!   fitted again and the fit's gap from the edge certified, [`super::splice`]); refused
//!   naming the edge and the neighbour otherwise ([`NetRefusal::HeldEdge`]): an edit never
//!   changes a face it was not given but for its pcurves.
//!
//! The rows are set held first. Then the faces an inner edge links take one knot vector along
//! it: the first held row's own where one has one, untouched; another held row must already be
//! on it bit for bit, or the edit is refused ([`NetRefusal::SpansDiffer`]): a held boundary is
//! never moved, not even its knots by an ulp. Each vertex that seams and inner edges share
//! takes one agreed corner point (a held row's corner where one has one; two held corners
//! there at different points are refused, [`NetUnsupported::CornerHeld`]). Only then is each
//! seam's and inner edge's second row made its first, so rows copied in any order meet at
//! their corners, and every held boundary keeps its points and knots bit for bit: a held
//! edge's reported movement of 0 is exact.
//!
//! Every face is certified after its rows are set ([`NurbsSurface::distance_within`] the
//! tolerance, refined towards it for a face on a rational surface, whose refit is a polynomial
//! net; past it the edit is refused, [`NetRefusal::PastTolerance`]) and spliced into the body by the net edits' splice: the faces, edges and vertices keep their ids.
//! With [`EditLimits::keep`], an edge between two face uses (a closed face's own seam among
//! them) proved G1 or G2 before ([`scx_bodyq::continuity`], up to G2) that is proved less
//! after is refused ([`NetRefusal::ContinuityLost`]).
//!
//! The pin also refuses a closed solid that is no longer one (its `stays_solid`, by
//! `check_solid_allowing_kinks`). Here an operation does not run the result contract (04 row
//! 106): `scx_check::contract` at the kernel's edge refuses it there (a crescent's outer
//! wall rebuilt as its chord, test `a_rebuild_that_turns_a_solid_inside_out_is_refused`).
//!
//! Departures from the pin, on purpose: each fit is made on its planned knots (the pin fits on spans of one length
//! and installs the planned knots after, which are those within rounding); the pin's sheet
//! constructor's knot fix-up and its certificate patch budget have no counterpart here (no
//! constructor moves knots, and the bound reads its patches one at a time).

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, ContinuityTolerances, Order, continuity, seam_stations};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_num::error::ErrorKind;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::net_edit::NetEditError;
use scx_nurbs_surface::rebuild::{
    HeldRow, at, held_row, knots_match, knots_onto, refit, refit_budget, refit_knots, row_of,
};
use scx_nurbs_surface::{Boundary, Net, NurbsSurface, ParamAxis};

use super::{
    Edit, FaceNet, Form, NetMoved, NetRefusal, NetUnsupported, REBUILD_MAX_SAMPLES, coons_ends,
    edit_net, pcurve_ends, side_axis, splice,
};
use crate::error::{LocalDefect, LocalError, LocalRefusal};

/// The most sample points one [`edit_faces`] call fits, its faces together (each face at most
/// [`REBUILD_MAX_SAMPLES`]; the pin's `EDIT_MAX_SAMPLES`).
pub const EDIT_MAX_SAMPLES: usize = 1 << 22;

/// One face of an [`edit_faces`] call: refitted to `degree` (u, v) with `spans` (u, v) spans
/// of one length each way over its own box.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FaceRebuild {
    /// The face.
    pub face: FaceId,
    /// The degrees along u and v.
    pub degree: [usize; 2],
    /// The spans along u and v.
    pub spans: [usize; 2],
}

/// What an [`edit_faces`] result must keep.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EditLimits {
    /// How far each face may move: its certified bound at most this, model units.
    pub tolerance: f64,
    /// The continuity to keep, judged by these tolerances: every edge of a picked face
    /// between two face uses (a closed face's own seam among them) keeps the order proved
    /// before ([`scx_bodyq::continuity`]), up to G2. `None`: only G0, which every edit keeps.
    pub keep: Option<ContinuityTolerances>,
}

/// A face's net: its degrees and control points along u and v.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct NetShape {
    /// The degrees along u and v.
    pub degree: [usize; 2],
    /// The control points along u and v.
    pub count: [usize; 2],
}

impl NetShape {
    fn of(s: &NurbsSurface<3>) -> Self {
        Self {
            degree: [s.degree(ParamAxis::U), s.degree(ParamAxis::V)],
            count: [s.points().nrows(), s.points().ncols()],
        }
    }
}

/// A face [`edit_faces`] refitted.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FaceEdited {
    /// The face.
    pub face: FaceId,
    /// Its net before.
    pub before: NetShape,
    /// Its net after.
    pub after: NetShape,
    /// The certified bound of how far its surface moved, at any parameter.
    pub bound: f64,
}

/// How an edge of a picked face took the edit (module docs).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum EdgeKind {
    /// One use: it moved with its face.
    Free,
    /// A closed face's own seam: its two rows made one.
    Seam,
    /// Between two picked faces: one row for both.
    Inner,
    /// Moved, and taken by its unpicked neighbour.
    Followed,
    /// Kept exactly where it was.
    Held,
}

/// An edge of a picked face and how it took the edit.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EdgeEdited {
    /// The edge.
    pub edge: EdgeId,
    /// How it took the edit.
    pub kind: EdgeKind,
    /// The most the faces' boundary along it moved: the largest bound of its picked faces; 0
    /// for a held edge.
    pub moved_at_most: f64,
    /// The largest angle between its two faces' normals after the edit, degrees: the upper
    /// end of the largest G1 drop among the stations [`scx_bodyq::seam_stations`] reads
    /// (the nine [`scx_bodyq::Continuity::measured`] takes), with or without
    /// [`EditLimits::keep`]; `None` for an edge of one face.
    pub angle_after_deg: Option<f64>,
}

/// What [`edit_faces`] did: each face's nets and bound, in the order asked, and each edge of
/// the picked faces in id order.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct EditReport {
    /// The faces.
    pub faces: Vec<FaceEdited>,
    /// The edges.
    pub edges: Vec<EdgeEdited>,
}

/// The body [`edit_faces`] made, and its report.
#[derive(Debug)]
pub struct Edited {
    /// The body with the faces on their refits.
    pub done: Done<NetMoved>,
    /// What was done.
    pub report: EditReport,
}

/// A picked face as the edit reads it.
struct Picked {
    net: FaceNet,
    form: Form,
    /// Each use of the face's one loop (collapsed edges aside): its edge, the side of the box
    /// it runs along, and whether it runs up that side (towards the larger parameter).
    uses: Vec<(EdgeId, Boundary, Option<bool>)>,
    /// The degrees asked for, u and v.
    degree: [usize; 2],
    /// The knots the refit is made on, u and v: planned before any fit.
    knots: [Vec<f64>; 2],
    /// The refit's control points, once fitted.
    points: Option<Net<[f64; 3]>>,
}

/// How an edge meets the face it is read from.
enum Meets {
    Free,
    Seam,
    Other(FaceId),
}

/// A held row: its face, its side and the row.
type Held = (FaceId, Boundary, HeldRow<3>);

/// A closed face's own seam: the edge, its face and its two sides.
type SeamRows = (EdgeId, FaceId, Boundary, Boundary);

/// An inner edge as the rows are set: the edge, each of its two faces with the side it runs
/// along there, and whether the two rows run opposite ways.
type Shared = (EdgeId, (FaceId, Boundary), (FaceId, Boundary), bool);

fn refused() -> LocalError {
    LocalRefusal::Net(NetRefusal::Rebuild).into()
}

/// The body `body` with each of `edits`' faces refitted to its degrees and spans over its own
/// box (module docs), each within `limits.tolerance` of where it was by a certified bound, and
/// every edge of those faces kept shut: freed, shared, held or followed. The faces, edges and
/// vertices keep their ids.
///
/// # Errors
///
/// [`NetRefusal::Rebuild`] for arguments (no faces, a face twice, a degree of 0 or past the
/// most, no spans, past 4096 control points, a tolerance not finite or negative);
/// [`NetRefusal::TooManySamples`] past the sample budgets, before anything is read; then each
/// face's net as [`super::face_net`] reads it (all before any fit); each edge's kind
/// ([`NetUnsupported::SideSplit`], [`NetRefusal::SpansDiffer`]) and the rows shared at held
/// corners ([`NetUnsupported::CornerHeld`]); each bound ([`NetRefusal::PastTolerance`]); the
/// causes [`super::move_face_cvs`] gives for neighbours, and a followed edge not proved on
/// its neighbour ([`NetRefusal::HeldEdge`]); the continuity kept under [`EditLimits::keep`]
/// ([`NetRefusal::ContinuityLost`]; [`NetUnsupported::Continuity`] where it cannot be read);
/// [`LocalError::Stopped`].
pub fn edit_faces(
    body: &Brep,
    edits: &[FaceRebuild],
    limits: &EditLimits,
    cx: &mut Cx<'_>,
) -> Result<Edited, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    check(edits, *limits)?;
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let mut picked: BTreeMap<FaceId, Picked> = BTreeMap::new();
    // every net read before any is fitted, so a face the edit cannot take costs no fit
    for asked in edits {
        picked.insert(asked.face, read(body, asked, cx)?);
    }
    // each edge's kind, and the rows it sets, from the nets and the knots the refits will
    // have: no fit is needed to decide them
    let mut kinds: BTreeMap<EdgeId, EdgeKind> = BTreeMap::new();
    let mut kept: BTreeMap<FaceId, Vec<Boundary>> = BTreeMap::new();
    let mut held: Vec<Held> = Vec::new();
    let mut seams: Vec<SeamRows> = Vec::new();
    let mut inner: BTreeMap<EdgeId, Vec<(FaceId, Boundary, Option<bool>)>> = BTreeMap::new();
    for (&f, p) in &picked {
        for side in Boundary::ALL {
            let on: Vec<(EdgeId, Option<bool>)> = p
                .uses
                .iter()
                .filter(|u| u.1 == side)
                .map(|u| (u.0, u.2))
                .collect();
            match on.as_slice() {
                [] => {}
                &[(e, rising)] => match meets(body, e, f)? {
                    Meets::Free => {
                        kinds.insert(e, EdgeKind::Free);
                    }
                    Meets::Seam => {
                        if kinds.insert(e, EdgeKind::Seam).is_none() {
                            let other = p
                                .uses
                                .iter()
                                .find(|u| u.0 == e && u.1 != side)
                                .map(|u| u.1)
                                .ok_or(NetUnsupported::SeamAcross { face: f, edge: e })?;
                            seams.push((e, f, side, other));
                        }
                    }
                    Meets::Other(g) if picked.contains_key(&g) => {
                        kinds.insert(e, EdgeKind::Inner);
                        inner.entry(e).or_default().push((f, side, rising));
                    }
                    Meets::Other(_) => {
                        if let Some(row) = hold(p, side)? {
                            held.push((f, side, row));
                            kept.entry(f).or_default().push(side);
                            kinds.insert(e, EdgeKind::Held);
                        } else {
                            kinds.insert(e, EdgeKind::Followed);
                        }
                    }
                },
                several => {
                    // one row cannot follow several edges: the side is held, or refused
                    for &(e, _) in several {
                        let shared = match meets(body, e, f)? {
                            Meets::Seam => true,
                            Meets::Other(g) => picked.contains_key(&g),
                            Meets::Free => false,
                        };
                        if shared {
                            return Err(NetUnsupported::SideSplit { face: f, edge: e }.into());
                        }
                    }
                    let Some(&(first, _)) = several.first() else {
                        continue;
                    };
                    let row = hold(p, side)?.ok_or(NetUnsupported::SideSplit {
                        face: f,
                        edge: first,
                    })?;
                    held.push((f, side, row));
                    kept.entry(f).or_default().push(side);
                    for &(e, _) in several {
                        kinds.insert(e, EdgeKind::Held);
                    }
                }
            }
        }
    }
    // the knots each refit will have, planned before any fit: each held row's own (exact, as
    // it comes), then every inner edge's two faces on one knot vector
    for (f, side, row) in &held {
        let p = picked.get_mut(f).ok_or_else(refused)?;
        planned_mut(p, direction(*side)).clone_from(&row.knots);
    }
    let mut shared: Vec<Shared> = Vec::new();
    for (&e, sharing) in &inner {
        let &[(f, sf, rf), (g, sg, rg)] = sharing.as_slice() else {
            return Err(refused());
        };
        let (Some(rf), Some(rg)) = (rf, rg) else {
            return Err(NetUnsupported::Trimmed { face: f, edge: e }.into());
        };
        let (pf, pg) = (
            picked.get(&f).ok_or_else(refused)?,
            picked.get(&g).ok_or_else(refused)?,
        );
        let ((df, kf), (dg, kg)) = (planned(pf, direction(sf)), planned(pg, direction(sg)));
        if df != dg || kf.len() != kg.len() {
            return Err(NetRefusal::SpansDiffer {
                edge: e,
                faces: [f, g],
            }
            .into());
        }
        shared.push((e, (f, sf), (g, sg), rf != rg));
    }
    share_knots(&mut picked, &held, &shared)?;
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    // the fits, each on its planned knots, then its held rows its own
    let mut steps = 0_u64;
    for asked in edits {
        let p = picked.get_mut(&asked.face).ok_or_else(refused)?;
        let [du, dv] = p.degree;
        let [ku, kv] = &p.knots;
        let ku = KnotVector::new(du, ku.clone()).map_err(|_| refused())?;
        let kv = KnotVector::new(dv, kv.clone()).map_err(|_| refused())?;
        let fit = refit(&p.net.surface, [&ku, &kv], REBUILD_MAX_SAMPLES)
            .map_err(|_| refused())?
            .ok_or_else(refused)?;
        let points = fit.points().clone();
        steps += (points.nrows() * points.ncols()) as u64;
        p.points = Some(points);
        cx.stop.check().map_err(|_| LocalError::Stopped)?;
    }
    for (f, side, row) in &held {
        set_row(points_mut(&mut picked, *f)?, *side, &row.points)?;
    }
    // then every corner shared across a seam or an inner edge at one agreed point, and a
    // seam's second row made its first and an inner edge's second face's row the first's
    agree_corners(&mut picked, &held, &seams, &shared)?;
    for &(e, f, s1, s2) in &seams {
        if s1.opposite() != s2 {
            return Err(NetUnsupported::SeamAcross { face: f, edge: e }.into());
        }
        let net = points_mut(&mut picked, f)?;
        let row = row_of(net, s1);
        set_row(net, s2, &row)?;
        if !held_kept(&held, f, net) {
            return Err(NetUnsupported::CornerHeld {
                edge: e,
                faces: [f, f],
            }
            .into());
        }
    }
    for &(e, (from, side_from), (to, side_to), reversed) in &shared {
        let mut row = row_of(points_mut(&mut picked, from)?, side_from);
        if reversed {
            row.reverse();
        }
        let net = points_mut(&mut picked, to)?;
        set_row(net, side_to, &row)?;
        if !held_kept(&held, to, net) {
            return Err(NetUnsupported::CornerHeld {
                edge: e,
                faces: [from, to],
            }
            .into());
        }
    }
    // each face certified as it now is
    let mut list = Vec::new();
    let mut bounds: BTreeMap<FaceId, (NetShape, NetShape, f64)> = BTreeMap::new();
    for (&f, p) in &mut picked {
        let points = p.points.take().ok_or_else(refused)?;
        let [du, dv] = p.degree;
        let [ku, kv] = &p.knots;
        let fit = NurbsSurface::new(
            KnotVector::new(du, ku.clone()).map_err(|_| refused())?,
            KnotVector::new(dv, kv.clone()).map_err(|_| refused())?,
            points,
            None,
        )
        .map_err(NetEditError::Surface)?;
        cx.stop.check().map_err(|_| LocalError::Stopped)?;
        let bound = fit
            .distance_within(&p.net.surface, limits.tolerance)
            .map_err(NetEditError::Surface)?;
        if bound.is_nan() || bound > limits.tolerance {
            return Err(NetRefusal::PastTolerance {
                face: f,
                bound,
                tol: limits.tolerance,
            }
            .into());
        }
        bounds.insert(f, (NetShape::of(&p.net.surface), NetShape::of(&fit), bound));
        list.push(Edit {
            face: f,
            net: p.net.clone(),
            moved: fit,
            points: Vec::new(),
            whole: true,
            kept: kept.remove(&f).unwrap_or_default(),
            form: p.form,
        });
    }
    // the continuity before, under `keep`, of every edge between two face uses
    let two_faced: Vec<EdgeId> = kinds
        .keys()
        .copied()
        .filter(|&e| body.edge(e).is_some_and(|x| x.uses().count() == 2))
        .collect();
    let before = match &limits.keep {
        Some(t) => Some(edge_orders(body, &two_faced, t, cx)?),
        None => None,
    };
    let done = splice(body, &list, steps, true, cx)?;
    // the continuity after: the guard's orders under `keep`, the angles reported either way
    let after = match &limits.keep {
        Some(t) => edge_orders(&done.body, &two_faced, t, cx)?,
        None => edge_angles(&done.body, &two_faced, cx)?,
    };
    if let Some(before) = before {
        for (&edge, &(order, angle_before_deg)) in &before {
            let Some(order) = order else {
                continue;
            };
            let &(now, angle_after_deg) = after.get(&edge).ok_or(LocalRefusal::NoEdge(edge))?;
            if now < Some(order) {
                return Err(NetRefusal::ContinuityLost {
                    edge,
                    before: order,
                    after: now,
                    angle_before_deg,
                    angle_after_deg,
                }
                .into());
            }
        }
    }
    // the report
    let mut report = EditReport::default();
    for asked in edits {
        let &(before, after, bound) = bounds.get(&asked.face).ok_or_else(refused)?;
        report.faces.push(FaceEdited {
            face: asked.face,
            before,
            after,
            bound,
        });
    }
    for (&edge, &kind) in &kinds {
        let moved_at_most = if kind == EdgeKind::Held {
            0.0
        } else {
            body.edge(edge).map_or(0.0, |x| {
                x.uses()
                    .filter_map(|u| bounds.get(&u.face().id()))
                    .fold(0.0, |m: f64, b| m.max(b.2))
            })
        };
        report.edges.push(EdgeEdited {
            edge,
            kind,
            moved_at_most,
            angle_after_deg: after.get(&edge).map(|a| a.1),
        });
    }
    Ok(Edited { done, report })
}

/// [`edit_faces`]' arguments and sample budgets, before anything is read (the pin's `check`).
fn check(edits: &[FaceRebuild], limits: EditLimits) -> Result<(), LocalError> {
    if edits.is_empty() || !(limits.tolerance.is_finite() && limits.tolerance >= 0.0) {
        return Err(refused());
    }
    if let Some(t) = limits.keep {
        let all = [
            t.gap.mm(),
            t.angle,
            t.curvature,
            t.curvature_rate,
            t.curvature_accel,
        ];
        if !all.iter().all(|x| x.is_finite() && *x >= 0.0) {
            return Err(refused());
        }
    }
    let mut seen = BTreeSet::new();
    let mut total: usize = 0;
    for asked in edits {
        if !seen.insert(asked.face) {
            return Err(refused());
        }
        let samples = refit_budget(asked.degree, asked.spans).ok_or_else(refused)?;
        if samples > REBUILD_MAX_SAMPLES {
            return Err(NetRefusal::TooManySamples {
                samples,
                max: REBUILD_MAX_SAMPLES,
            }
            .into());
        }
        total = total.saturating_add(samples);
    }
    if total > EDIT_MAX_SAMPLES {
        return Err(NetRefusal::TooManySamples {
            samples: total,
            max: EDIT_MAX_SAMPLES,
        }
        .into());
    }
    Ok(())
}

/// Face `asked.face` of `body` read as a net edit reads it, with its uses' sides and the
/// knots its refit is planned on (spans of one length, [`refit_knots`]). The pin's `read`.
fn read(body: &Brep, asked: &FaceRebuild, cx: &mut Cx<'_>) -> Result<Picked, LocalError> {
    let face = asked.face;
    let (net, form) = edit_net(body, face, cx)?;
    let f = body.face(face).ok_or(LocalRefusal::NoFace(face))?;
    let domain = super::domain_box(&net.surface);
    let mut uses = Vec::new();
    for (u, &(edge, side)) in f.uses().zip(&net.sides) {
        if u.record().edge != edge {
            return Err(LocalDefect::Boundary.into());
        }
        if body
            .edge(edge)
            .is_some_and(|e| matches!(e.shape(), EdgeShape::Collapsed))
        {
            continue;
        }
        let ends = match form {
            Form::Coons { .. } => Some(coons_ends(domain, side, u.record().sense).2),
            Form::Own | Form::Exact => pcurve_ends(u.geom(), side_axis(domain, side).0),
        };
        let rises = ends.and_then(|[a, b]| {
            if a < b {
                Some(true)
            } else if a > b {
                Some(false)
            } else {
                None
            }
        });
        uses.push((edge, side, rises));
    }
    let [uk, vk] = refit_knots(&net.surface, asked.degree, asked.spans).ok_or_else(refused)?;
    Ok(Picked {
        net,
        form,
        uses,
        degree: asked.degree,
        knots: [uk, vk],
        points: None,
    })
}

/// How edge `edge` of `body` meets face `face`: one use, both uses on one face, or another
/// face.
fn meets(body: &Brep, edge: EdgeId, face: FaceId) -> Result<Meets, LocalError> {
    let e = body.edge(edge).ok_or(LocalRefusal::NoEdge(edge))?;
    let faces: Vec<FaceId> = e.uses().map(|u| u.face().id()).collect();
    match faces.as_slice() {
        [_] => Ok(Meets::Free),
        [a, b] if a == b => Ok(Meets::Seam),
        &[a, b] => Ok(Meets::Other(if a == face { b } else { a })),
        _ => Err(NetUnsupported::Neighbour { face }.into()),
    }
}

/// The index of the direction a row along `side` runs in: 0 for u (the `v` sides), 1 for v.
const fn direction(side: Boundary) -> usize {
    match side.along() {
        ParamAxis::U => 0,
        ParamAxis::V => 1,
    }
}

/// The degree and planned knots of `p`'s refit in direction `d` ([`direction`]).
fn planned(p: &Picked, d: usize) -> (usize, &[f64]) {
    let [du, dv] = p.degree;
    let [uk, vk] = &p.knots;
    if d == 0 { (du, uk) } else { (dv, vk) }
}

/// The planned knots of `p`'s refit in direction `d` ([`direction`]), to change.
fn planned_mut(p: &mut Picked, d: usize) -> &mut Vec<f64> {
    let [uk, vk] = &mut p.knots;
    if d == 0 { uk } else { vk }
}

/// The fitted points of picked face `f`, to change.
fn points_mut(
    picked: &mut BTreeMap<FaceId, Picked>,
    f: FaceId,
) -> Result<&mut Net<[f64; 3]>, LocalError> {
    picked
        .get_mut(&f)
        .and_then(|p| p.points.as_mut())
        .ok_or_else(refused)
}

/// `net`'s boundary row along `side` made `row` (in the order [`row_of`] reads it).
fn set_row(net: &mut Net<[f64; 3]>, side: Boundary, row: &[[f64; 3]]) -> Result<(), LocalError> {
    let (rows, cols) = (net.nrows(), net.ncols());
    if row_of(net, side).len() != row.len() {
        return Err(LocalDefect::Boundary.into());
    }
    for (k, &p) in row.iter().enumerate() {
        let (i, j) = at(side, k, rows, cols);
        let q = net
            .row_mut(i)
            .and_then(|r| r.get_mut(j))
            .ok_or(LocalDefect::Boundary)?;
        *q = p;
    }
    Ok(())
}

/// The net index of the corner where the row of a `rows` by `cols` net along `side` starts
/// (in the order [`row_of`] reads it), or where it ends for `last`.
fn corner_at(net: &Net<[f64; 3]>, side: Boundary, last: bool) -> (usize, usize) {
    let (rows, cols) = (net.nrows(), net.ncols());
    let length = match side.along() {
        ParamAxis::U => rows,
        ParamAxis::V => cols,
    };
    at(
        side,
        if last { length.saturating_sub(1) } else { 0 },
        rows,
        cols,
    )
}

/// Whether each held row of face `face` is still its row in `net`, exactly.
fn held_kept(held: &[Held], face: FaceId, net: &Net<[f64; 3]>) -> bool {
    held.iter()
        .filter(|(f, ..)| *f == face)
        .all(|(_, side, row)| row_of(net, *side) == row.points)
}

/// The picked face's own boundary row along `side` in its refit's space there, when that
/// space holds it ([`held_row`]). The pin's `hold`.
fn hold(p: &Picked, side: Boundary) -> Result<Option<HeldRow<3>>, LocalError> {
    let (degree, knots) = planned(p, direction(side));
    Ok(held_row(&p.net.surface, side, degree, knots).map_err(NetEditError::Surface)?)
}

/// Each member's links ([`groups`]): another member, whether the two run opposite ways, and
/// the edge between them.
type Links<K> = BTreeMap<K, Vec<(K, bool, EdgeId)>>;

/// One group of linked members ([`groups`]): each member with whether it runs the other way
/// to the first, and the edge it was reached across (`None` for the first); with an edge that
/// closes a loop of links whose flips disagree, if one does.
struct Group<K> {
    members: Vec<(K, bool, Option<EdgeId>)>,
    odd: Option<EdgeId>,
}

/// The members of `links` in groups of linked members, each group's first member its least,
/// the rest in the order they are reached (the pin's `groups`).
fn groups<K: Ord + Copy>(links: &Links<K>) -> Vec<Group<K>> {
    let mut seen: BTreeMap<K, bool> = BTreeMap::new();
    let mut out = Vec::new();
    for &root in links.keys() {
        if seen.contains_key(&root) {
            continue;
        }
        seen.insert(root, false);
        let mut group = Group {
            members: vec![(root, false, None)],
            odd: None,
        };
        let mut next = 0_usize;
        while let Some(&(at, way, _)) = group.members.get(next) {
            next += 1;
            for &(to, flip, e) in links.get(&at).map_or(&[][..], Vec::as_slice) {
                let way_to = way != flip;
                if let Some(&known) = seen.get(&to) {
                    if known != way_to && group.odd.is_none() {
                        group.odd = Some(e);
                    }
                } else {
                    seen.insert(to, way_to);
                    group.members.push((to, way_to, Some(e)));
                }
            }
        }
        out.push(group);
    }
    out
}

/// Every inner edge's two rows (`shared`) planned on one knot vector, up to the affine map
/// between the two faces' domains ([`knots_onto`]), before any fit (the pin's `share_knots`).
/// The faces' directions an inner edge links are one group ([`groups`]), whose knots are its
/// first held member's own where one has a held row along it, or else its least member's.
/// Every member not held takes them. Another held member keeps its knots only where they are
/// the group's carried onto its domain exactly; otherwise the edit is refused
/// ([`NetRefusal::SpansDiffer`], naming the face whose knots the group has and that member's
/// face), as is a member whose domain cannot hold the group's spans. A group whose links run a
/// direction both ways round takes knots that read the same reversed, or is refused the same
/// way.
fn share_knots(
    picked: &mut BTreeMap<FaceId, Picked>,
    held: &[Held],
    shared: &[Shared],
) -> Result<(), LocalError> {
    let mut links: Links<(FaceId, usize)> = BTreeMap::new();
    for &(e, (f, sf), (g, sg), reversed) in shared {
        let (a, b) = ((f, direction(sf)), (g, direction(sg)));
        links.entry(a).or_default().push((b, reversed, e));
        links.entry(b).or_default().push((a, reversed, e));
    }
    let held_along = |(f, d): (FaceId, usize)| {
        held.iter()
            .any(|(hf, hs, _)| *hf == f && direction(*hs) == d)
    };
    let knots_of = |picked: &BTreeMap<FaceId, Picked>, (f, d): (FaceId, usize)| {
        picked
            .get(&f)
            .map(|p| planned(p, d).1.to_vec())
            .ok_or_else(refused)
    };
    for group in groups(&links) {
        let Some(&(lead, lead_way, _)) = group
            .members
            .iter()
            .find(|m| held_along(m.0))
            .or_else(|| group.members.first())
        else {
            continue;
        };
        let knots = knots_of(picked, lead)?;
        if let Some(edge) = group.odd
            && !knots_match(&knots, &knots, true)
        {
            return Err(NetRefusal::SpansDiffer {
                edge,
                faces: [lead.0, lead.0],
            }
            .into());
        }
        let reached = group.members.iter().find_map(|m| m.2);
        for &(member, way, via) in &group.members {
            if member == lead {
                continue;
            }
            let onto = knots_of(picked, member)?;
            let refused = || -> LocalError {
                via.or(reached).map_or_else(refused, |edge| {
                    NetRefusal::SpansDiffer {
                        edge,
                        faces: [lead.0, member.0],
                    }
                    .into()
                })
            };
            let carried = knots_onto(&knots, &onto, way != lead_way).ok_or_else(refused)?;
            if held_along(member) {
                // a held boundary keeps its knots: they must be the group's already
                if carried != onto {
                    return Err(refused());
                }
                continue;
            }
            let p = picked.get_mut(&member.0).ok_or_else(refused)?;
            *planned_mut(p, member.1) = carried;
        }
    }
    Ok(())
}

/// Every corner of a picked face's net that a seam or an inner edge shares with another set
/// to one agreed point, so the rows copied across those edges after meet there whichever order
/// they are copied in (the pin's `agree_corners`). The corners one vertex shares are one group
/// ([`groups`]); its point is the first held row's corner there where one has one, or else its
/// least corner's. A held corner elsewhere in the group is refused
/// ([`NetUnsupported::CornerHeld`], naming the edge that reached it and the two faces), as are
/// two held rows of one face that end at one corner at different points.
fn agree_corners(
    picked: &mut BTreeMap<FaceId, Picked>,
    held: &[Held],
    seams: &[SeamRows],
    shared: &[Shared],
) -> Result<(), LocalError> {
    type Corner = (FaceId, (usize, usize));
    let net = |picked: &BTreeMap<FaceId, Picked>, f: FaceId| -> Result<Net<[f64; 3]>, LocalError> {
        picked
            .get(&f)
            .and_then(|p| p.points.clone())
            .ok_or_else(refused)
    };
    // each held corner's point (a held row's first or last point), its own face's held rows
    // agreeing
    let mut fixed: BTreeMap<Corner, [f64; 3]> = BTreeMap::new();
    for (f, side, row) in held {
        let s = net(picked, *f)?;
        for (last, point) in [(false, row.points.first()), (true, row.points.last())] {
            let Some(&point) = point else {
                continue;
            };
            let corner = (*f, corner_at(&s, *side, last));
            if fixed.insert(corner, point).is_some_and(|was| was != point) {
                let edge = picked
                    .get(f)
                    .and_then(|p| p.uses.iter().find(|u| u.1 == *side))
                    .map(|u| u.0)
                    .ok_or_else(refused)?;
                return Err(NetUnsupported::CornerHeld {
                    edge,
                    faces: [*f, *f],
                }
                .into());
            }
        }
    }
    let mut links: Links<Corner> = BTreeMap::new();
    let mut link = |a: Corner, b: Corner, e: EdgeId| {
        links.entry(a).or_default().push((b, false, e));
        links.entry(b).or_default().push((a, false, e));
    };
    for &(e, f, s1, s2) in seams {
        let s = net(picked, f)?;
        for last in [false, true] {
            link(
                (f, corner_at(&s, s1, last)),
                (f, corner_at(&s, s2, last)),
                e,
            );
        }
    }
    for &(e, (f, sf), (g, sg), reversed) in shared {
        let (a, b) = (net(picked, f)?, net(picked, g)?);
        for last in [false, true] {
            link(
                (f, corner_at(&a, sf, last)),
                (g, corner_at(&b, sg, last != reversed)),
                e,
            );
        }
    }
    for group in groups(&links) {
        let Some(lead) = group
            .members
            .iter()
            .find(|m| fixed.contains_key(&m.0))
            .or_else(|| group.members.first())
            .map(|m| m.0)
        else {
            continue;
        };
        let point = if let Some(&p) = fixed.get(&lead) {
            p
        } else {
            let (f, (i, j)) = lead;
            *points_mut(picked, f)?
                .get(i, j)
                .ok_or(LocalDefect::Boundary)?
        };
        let reached = group.members.iter().find_map(|m| m.2);
        for &(corner, _, via) in &group.members {
            if fixed.get(&corner).is_some_and(|&p| p != point) {
                return Err(NetUnsupported::CornerHeld {
                    edge: via.or(reached).ok_or_else(refused)?,
                    faces: [lead.0, corner.0],
                }
                .into());
            }
        }
        for &((f, (i, j)), _, _) in &group.members {
            let q = points_mut(picked, f)?
                .row_mut(i)
                .and_then(|r| r.get_mut(j))
                .ok_or(LocalDefect::Boundary)?;
            *q = point;
        }
    }
    Ok(())
}

/// The highest order the continuity guard keeps: G2 (the pin's `GUARD_ORDER`).
const GUARD_ORDER: Order = Order::G2;

/// The stations the reported angles are read at: [`scx_bodyq::continuity`]'s own nine, so an
/// angle reads the same with or without [`EditLimits::keep`].
const ANGLE_STATIONS: usize = 9;

/// A continuity read's refusal for `edge`: a cancel is the edit's.
fn continuity_refused(edge: EdgeId, cause: BodyqError) -> LocalError {
    if cause.kind() == ErrorKind::Cancelled {
        LocalError::Stopped
    } else {
        NetUnsupported::Continuity { edge, cause }.into()
    }
}

/// The order proved across each of `edges` of `body` under `tol` (at most G2;
/// [`scx_bodyq::continuity`]) and the largest normal angle measured there, degrees: the
/// pin's `edge_orders` and `seam_orders` (a closed face's own seam is an edge of two uses
/// here, read as any other), its stations' sampled order replaced by the proved one
/// (`pin-shape`: none; the ledger's `continuity_report` is `continuity`).
fn edge_orders(
    body: &Brep,
    edges: &[EdgeId],
    tol: &ContinuityTolerances,
    cx: &mut Cx<'_>,
) -> Result<BTreeMap<EdgeId, (Option<Order>, f64)>, LocalError> {
    let mut out = BTreeMap::new();
    let mut budget = cx.budget();
    for &e in edges {
        let c = continuity(body, e, tol, &mut budget, cx.stop)
            .map_err(|cause| continuity_refused(e, cause))?;
        let angle = degrees(c.measured[1].bracket.hi);
        out.insert(e, (c.proved.map(|o| o.min(GUARD_ORDER)), angle));
    }
    Ok(out)
}

/// The largest normal angle measured across each of `edges` of `body`, degrees, at the
/// stations [`scx_bodyq::continuity`] measures ([`ANGLE_STATIONS`]), with no order: the
/// pin's report under no `keep` (its `ANGLE_ONLY` tolerances judge nothing).
fn edge_angles(
    body: &Brep,
    edges: &[EdgeId],
    cx: &mut Cx<'_>,
) -> Result<BTreeMap<EdgeId, (Option<Order>, f64)>, LocalError> {
    let mut out = BTreeMap::new();
    let mut budget = cx.budget();
    for &e in edges {
        let stations = seam_stations(body, e, ANGLE_STATIONS, &mut budget, cx.stop)
            .map_err(|cause| continuity_refused(e, cause))?;
        let angle = stations
            .iter()
            .map(|s| s.drops[1].hi)
            .fold(0.0_f64, f64::max);
        out.insert(e, (None, degrees(angle)));
    }
    Ok(out)
}

/// `rad` in degrees.
fn degrees(rad: f64) -> f64 {
    rad.to_degrees()
}
