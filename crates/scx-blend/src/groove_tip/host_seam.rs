// Written for solidcorex. Apache-2.0.
//! The host's own seams kept in a slit's united parts (row `PF7095`; the seam ruling of 12-22: a
//! support's seam stays where it is, and no other cut stands in for it).
//!
//! Each wall's cut takes a slice right through the torus's tube, so in that part the face no
//! longer closes along the ring, and the circle round the tube that opened it there goes with the
//! cut's other needless edges. The union closes the ring again. Neither part has the circle by
//! then, so the union opens the face along what it does have: pieces of a bevel's rail, or of the
//! slab's section, that now run over plain torus.
//!
//! Where the united body has such a cut, the stretches of the part's own seams that are missing
//! are imprinted on the host's faces, and the cuts that stood in for them are taken out. Where
//! it has none, the face does not close that way any more (a bevel's rail that runs round is its
//! edge), nothing stands in for the seam, and the body is left as it is.
//!
//! A wall's chamfer may also have turned the host's frame about the ring's axis, to keep its
//! seam off the band. The united faces are first written on the part's own frame again
//! ([`seated`]), so that what is the host's is told by its surface here and after.

use core::f64::consts::TAU;
use std::collections::BTreeSet;

use scx_boolean::{BooleanError, BooleanRefusal, Cut, CutRefusal, NoItems, imprint_curves};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Edge, EdgeId, EdgeShape, FaceId, FitCause, Origin, Origins, PcurveWriteError, VertexId,
};
use scx_curve::{Circle, Curve};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector3d::Point3;
use scx_surface::{Surface, Torus};

use super::GrooveTipError;

/// A seam of the part's host: its edge, and the curve over the stretch it has there.
struct Seam {
    edge: EdgeId,
    curve: Curve,
    over: Extent1d,
}

/// Whether `s` is the torus `t` with its frame turned about the ring's axis.
fn turned(s: &Surface, t: &Torus) -> bool {
    let Surface::Torus(o) = s else { return false };
    let (f, g) = (o.frame(), t.frame());
    f.origin() == g.origin()
        && f.z() == g.z()
        && f.x() != g.x()
        && (o.major(), o.minor(), o.sense(), o.pole())
            == (t.major(), t.minor(), t.sense(), t.pole())
}

/// `united` with each of its faces on the host's torus on the host's own frame; `None` where no
/// face's was turned.
///
/// # Errors
///
/// [`GrooveTipError::Seam`] where a face's curves are not written on that frame within what
/// their edges record.
fn seated(
    united: &Brep,
    host: &Surface,
    t: &Torus,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Done<NoItems>>, GrooveTipError> {
    let off: Vec<FaceId> = united
        .faces()
        .filter(|f| turned(f.surface(), t))
        .map(scx_brep::Face::id)
        .collect();
    if off.is_empty() {
        return Ok(None);
    }
    let mut draft = united.edit();
    for f in off {
        draft.edit_face(f, |r| r.surface = host.clone());
        let fitted = draft
            .write_pcurves_fitting(f, cx.doc, cx.settings.proofs, budget, cx.stop)
            .map_err(|e| match e {
                _ if cx.stop.is_set() => GrooveTipError::Boolean(BooleanError::Cancelled),
                PcurveWriteError::Fit {
                    cause: FitCause::Exhausted(_),
                    ..
                } => GrooveTipError::Boolean(BooleanError::Exhausted {
                    limit: budget.limit(),
                }),
                _ => GrooveTipError::Seam,
            })?;
        if fitted.iter().any(|u| u.raise.is_some()) {
            return Err(GrooveTipError::Seam);
        }
    }
    let (out, changes) = draft
        .finish_sides_carried(cx.doc, &[united])
        .map_err(|_| GrooveTipError::Seam)?;
    let report = Report::new(Vec::new(), Vec::new(), Vec::new(), 0);
    Ok(Some(Done::new(out, changes, report)))
}

/// Whether two curves are one circle, wherever each starts and whichever way it runs.
fn one_circle(a: &Curve, b: &Curve) -> bool {
    let (Curve::Circle(c), Curve::Circle(d)) = (a, b) else {
        return a == b;
    };
    let (r, z) = (c.radius().mm(), c.frame().z().as_vec());
    let near = 1e-14 * (r + c.frame().origin().to_vec().length());
    (r - d.radius().mm()).abs() <= near
        && c.frame().origin().distance(d.frame().origin()) <= near
        && z.cross(d.frame().z().as_vec()).length() <= 1e-14
}

/// Whether both sides of `e` are the host's.
fn within(body: &Brep, e: Edge<'_>, host: &Surface) -> bool {
    let mut fins = e.fins();
    let on = |f: FaceId| body.face(f).is_some_and(|f| f.surface() == host);
    e.fins().count() == 2 && fins.all(|x| on(x.face))
}

/// The host's edges in `body` that have its own face on both sides.
fn cuts<'a>(body: &'a Brep, host: &'a Surface) -> impl Iterator<Item = Edge<'a>> + 'a {
    body.edges().filter(move |&e| within(body, e, host))
}

/// The host's seams in the part.
fn seams(part: &Brep, host: &Surface) -> Vec<Seam> {
    cuts(part, host)
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => Some(Seam {
                edge: e.id(),
                curve: curve.clone(),
                over: *interval,
            }),
            EdgeShape::Collapsed => None,
        })
        .collect()
}

/// The edges of `body` that cut the host's face along no seam of the part's.
fn stand_ins(body: &Brep, host: &Surface, own: &[Seam]) -> Vec<EdgeId> {
    cuts(body, host)
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, .. } => !own.iter().any(|s| one_circle(&s.curve, curve)),
            EdgeShape::Collapsed => false,
        })
        .map(Edge::id)
        .collect()
}

/// The parameter of `c` nearest `p`.
fn angle(c: &Circle, p: Point3) -> f64 {
    let (f, w) = (c.frame(), p - c.frame().origin());
    let (x, y) = (w.dot(f.x().as_vec()), w.dot(f.y().as_vec()));
    let turn = fmath::atan2(y, x);
    if c.sense() == Sense::Reversed {
        -turn
    } else {
        turn
    }
}

/// The stretches of `seam`, a circle, that no edge of `body` on it covers, each longer than `least`
/// (in the circle's angle).
fn missing(body: &Brep, seam: &Seam, least: f64) -> Vec<Extent1d> {
    let mut left = vec![[seam.over.min(), seam.over.max()]];
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let (Curve::Circle(c), true) = (&seam.curve, one_circle(&seam.curve, curve)) else {
            continue;
        };
        // the arc in the seam's own angle, from the end the seam's way comes to first
        let half = interval.length() / 2.0;
        let mid = angle(c, curve.point(interval.min() + half));
        let start = mid - half;
        // and as many turns on as the seam's stretch is written
        let turn = ((start - seam.over.min()) / TAU).floor() * TAU;
        for by in [turn, turn + TAU] {
            let [a, b] = [start - by, start - by + 2.0 * half];
            left = left
                .into_iter()
                .flat_map(|[lo, hi]| [[lo, hi.min(a)], [lo.max(b), hi]])
                .filter(|[lo, hi]| hi - lo > least)
                .collect();
        }
    }
    left.into_iter()
        .filter_map(|[lo, hi]| Extent1d::new(lo, hi))
        .collect()
}

/// What putting the host's seams back did to the united body, as one edit of it; `None` where
/// the host's frame is its own and nothing stands in for a seam of the `part`'s.
///
/// # Errors
///
/// [`GrooveTipError::Boolean`] for an imprint that does not finish, and [`GrooveTipError::Seam`]
/// where the host's frame is not put back, or a cut that stands in for a seam does not come out.
pub(super) fn put_back(
    part: &Brep,
    united: &Brep,
    host: &Surface,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<NoItems>>, GrooveTipError> {
    let Surface::Torus(t) = host else {
        return Ok(None);
    };
    let own = seams(part, host);
    let mut done = seated(united, host, t, budget, cx)?;
    if stand_ins(done.as_ref().map_or(united, |d| &d.body), host, &own).is_empty() {
        return Ok(done);
    }
    let zone = united.resolution().zone();
    let least = zone.mm() / (t.major().mm() + t.minor().mm());
    // the seams partly there first: their ends are the face's own vertices
    let mut gaps: Vec<(bool, Cut)> = Vec::new();
    for s in own.iter().filter(|s| matches!(s.curve, Curve::Circle(_))) {
        for gap in missing(done.as_ref().map_or(united, |d| &d.body), s, least) {
            let whole = gap.length() >= TAU - least;
            gaps.push((
                whole,
                if whole {
                    Cut::whole(s.curve.clone())
                } else {
                    Cut::over(s.curve.clone(), gap)
                },
            ));
        }
    }
    gaps.sort_by_key(|g| g.0);
    for (_, cut) in gaps {
        let on: Vec<FaceId> = {
            let body = done.as_ref().map_or(united, |d| &d.body);
            let hosts = body.faces().filter(|f| f.surface() == host);
            hosts.map(scx_brep::Face::id).collect()
        };
        for f in on {
            let body = done.as_ref().map_or(united, |d| &d.body);
            let made = cx.metered(budget, |cx| {
                imprint_curves(body, f, core::slice::from_ref(&cut), cx)
            });
            match made {
                Ok(i) => {
                    done = Some(match done.take() {
                        Some(d) => d.then(i.done),
                        None => i.done,
                    });
                }
                // that stretch of the seam lies in what the bevels took, or on another face
                Err(BooleanError::Refused(BooleanRefusal::Cut(CutRefusal::Misses(_)))) => {}
                Err(e) => return Err(GrooveTipError::Boolean(e)),
            }
        }
    }
    let body = done.as_ref().map_or(united, |d| &d.body);
    let out = taken_out(body, host, &own, budget, cx)?;
    Ok(Some(match done.take() {
        Some(d) => d.then(out),
        None => out,
    }))
}

/// `body` without the cuts that stand in for the host's seams, the lines they ended in joined.
///
/// # Errors
///
/// [`GrooveTipError::Seam`] where one does not come out, and [`GrooveTipError::Boolean`] where the
/// budget or a stop ends it.
fn taken_out(
    body: &Brep,
    host: &Surface,
    own: &[Seam],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Done<NoItems>, GrooveTipError> {
    let stand = stand_ins(body, host, own);
    let ends: BTreeSet<VertexId> = stand
        .iter()
        .filter_map(|&e| body.edge(e))
        .flat_map(|e| [e.start().id(), e.end().id()])
        .collect();
    let mut draft = body.edit();
    let none = BTreeSet::new();
    for &e in &stand {
        let sides: Vec<FaceId> = draft
            .edge(e)
            .map_or_else(Vec::new, |e| e.fins().map(|x| x.face).collect());
        // (an edge a merge before this one took is no edge any more)
        if let &[a, b] = sides.as_slice()
            && a != b
        {
            draft
                .merge_faces_across(e, &none, cx.doc)
                .map_err(|_| GrooveTipError::Seam)?;
        }
    }
    let zone = body.resolution().zone();
    let slits: Vec<EdgeId> = stand
        .iter()
        .copied()
        .filter(|&e| draft.edge(e).is_some())
        .collect();
    draft.take_out_slits(slits, zone);
    if stand.iter().any(|&e| draft.edge(e).is_some()) {
        return Err(GrooveTipError::Seam);
    }
    for v in ends {
        let at = draft
            .edges()
            .filter(|e| e.geometry().ends.contains(&v))
            .count();
        if at == 0 {
            draft.remove_vertex(v);
        } else if at == 2 {
            // two lines that are not one curve stay two: `v` is then a corner of the body
            let join = draft.join_curves_at_fitting(v, cx.doc, cx.settings.proofs, budget, cx.stop);
            if join.is_err() {
                // one the budget or a stop cut short was not refused
                budget
                    .charge(0)
                    .map_err(|e| GrooveTipError::Boolean(e.into()))?;
                cx.stop
                    .check()
                    .map_err(|e| GrooveTipError::Boolean(e.into()))?;
            }
        }
    }
    let (out, changes) = draft
        .finish_sides_carried(cx.doc, &[body])
        .map_err(|_| GrooveTipError::Seam)?;
    let report = Report::new(Vec::new(), Vec::new(), Vec::new(), 0);
    Ok(Done::new(out, changes, report))
}

/// Names the seams put back: each new edge of `done`, against the `part`, on a seam's curve comes
/// of that seam, and each new vertex where one of the seams ended comes of that end.
pub(super) fn name(part: &Brep, host: &Surface, done: &mut Done<NoItems>) {
    let own = seams(part, host);
    let add = |from: &mut Origins, o: Origin| {
        if !from.contains(o) {
            *from = Origins::new(from.iter().copied().chain([o]).collect());
        }
    };
    for (e, from) in &mut done.changes.edges.created {
        let on = done.body.edge(*e).and_then(|e| match e.shape() {
            EdgeShape::Curve { curve, .. } => own.iter().find(|s| one_circle(&s.curve, curve)),
            EdgeShape::Collapsed => None,
        });
        if let Some(s) = on {
            add(from, Origin::Edge(s.edge));
        }
    }
    let zone = part.resolution().zone().mm();
    let ends: Vec<_> = own
        .iter()
        .filter_map(|s| part.edge(s.edge))
        .flat_map(|e| [e.start(), e.end()])
        .collect();
    for (v, from) in &mut done.changes.vertices.created {
        let Some(p) = done.body.vertex(*v).map(scx_brep::Vertex::point) else {
            continue;
        };
        if let Some(w) = ends.iter().find(|w| w.point().distance(p) <= zone) {
            add(from, Origin::Vertex(w.id()));
        }
    }
}
