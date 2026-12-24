// Written for solidcorex. Apache-2.0.
//! A flat that leaves a ball or a ring torus, and the seam of the wall it
//! crossed. The seam is joined again where it stands.
use super::support::{Round, Side};
use super::{Brep, EPS, Event, FaceId, FaceSide, outward_plane};
use scx_brep::op::{Removal, Removed, owing, spanning};
use scx_brep::{Draft, EdgeId, EdgeShape, UseGeom, VertexId};
use scx_curve::{AngleLine2, Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Basis;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_surface::{Aim, Surface, curve_surface_gap};

/// What reading the joined arc of a seam against its own wall may cost: an arc that lies on
/// the wall to rounding takes a few points.
const SEAM_WORK: u64 = 4096;

/// The flat gone from the wall of `round`, which its cut meets in one disk.
/// None unless nothing higher than the resolution is left past the plane
/// `to`, and the material cut away at `from` is known to be clear of every
/// other face, all of them planes. `patch` tells the wall's own faces.
///
/// A point behind neither of two planes reaches past their normals' sum
/// further than the wall does, so the reach in that direction parts them.
pub(super) fn leave(
    b: &Brep,
    id: FaceId,
    wall: scx_brep::Face<'_>,
    round: &Round,
    [from, to]: [Side; 2],
    patch: impl Fn(scx_brep::Face<'_>) -> bool,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Event> {
    let zone = b.resolution().zone().mm();
    let [left, _] = round.height(to);
    if !left.is_finite() || left.hi > zone {
        return None;
    }
    for f in b.faces() {
        tick()?;
        if f.id() == id || patch(f) {
            continue;
        }
        if f.loops().len() != 1 || !round.apart(from, outward_plane(f)?, zone) {
            return None;
        }
    }
    let left = removed(left, round.cap(left));
    Some(match rejoin(b, id, wall, from, tick) {
        Some(draft) => Event::Rejoined(Box::new(draft), left),
        None => Event::Gone(left),
    })
}

/// Silent only where the plane is known to touch the wall or miss it.
/// Anything else is material the result adds, or may add.
pub(super) fn removed(left: Ivl, [area, bound]: [f64; 2]) -> Option<Removed> {
    (left.hi > 0.).then_some(Removed {
        how: Removal::Closed,
        area,
        bound,
    })
}

/// Beyond the major radius, a plane parallel to the axis cuts a
/// single disk out of the outer flank. Its two halves interrupt the
/// same chart boundary. Leave all other seam layouts to replacement.
pub(super) fn restore(
    b: &Brep,
    id: FaceId,
    wall: scx_brep::Face<'_>,
    [from, to]: [Side; 2],
    d: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Event> {
    let Surface::Torus(t) = wall.surface() else {
        return None;
    };
    let (major, minor) = (t.major().mm(), t.minor().mm());
    let zone = b.resolution().zone().mm();
    let (p, n) = from;
    let outside = t.sense().sign() > 0.;
    if d <= 0.
        || major <= minor + zone
        || t.frame().z().as_vec().dot(n).abs() > EPS
        || (p - t.frame().origin()).dot(n) <= major + zone
        || wall.shell(FaceSide::Front).region().is_solid() == outside
        || wall.shell(FaceSide::Back).region().is_solid() != outside
    {
        return None;
    }
    let round = Round::ring(t.frame(), major, minor);
    let own = |f: scx_brep::Face<'_>| f.id() == wall.id();
    // The torus's local deletion has no closure for one neighbour, so a
    // seam that does not join leaves the edit to replacement.
    leave(b, id, wall, &round, [from, to], own, tick).filter(|e| matches!(e, Event::Rejoined(..)))
}

/// `b` without its flat `id`, whose whole rim lies on `wall`, where the rim
/// meets the wall's seam in two places or touches it in one: the two pieces
/// of the seam run on over the disk as one edge, on both sides of the chart.
/// None where the rim meets anything else.
fn rejoin(
    b: &Brep,
    id: FaceId,
    wall: scx_brep::Face<'_>,
    (p, n): Side,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Draft> {
    let mut rim: Vec<EdgeId> = Vec::new();
    let mut tips: Vec<VertexId> = Vec::new();
    for u in b.face(id)?.uses() {
        tick()?;
        let e = u.edge();
        if e.fins().len() != 2 || !e.fins().any(|f| f.face == wall.id()) {
            return None;
        }
        rim.push(e.id());
        for v in e.geometry().ends {
            if !tips.contains(&v) {
                tips.push(v);
            }
        }
    }
    let mut spokes = Vec::new();
    for &v in &tips {
        for e in b.vertex(v)?.edges() {
            tick()?;
            if rim.contains(&e.id()) {
                continue;
            }
            let EdgeShape::Curve {
                curve: Curve::Circle(c),
                interval,
            } = e.shape()
            else {
                return None;
            };
            if spokes.len() == 2 || e.fins().len() != 2 || e.fins().any(|f| f.face != wall.id()) {
                return None;
            }
            spokes.push((e, *c, *interval));
        }
    }
    let [a, z] = spokes.as_slice() else {
        return None;
    };
    let ((left, c, i), (right, k, j)) = if a.2.min() <= z.2.min() {
        (*a, *z)
    } else {
        (*z, *a)
    };
    let gap = j.min() - i.max();
    let span = Extent1d::new(i.min(), j.max())?;
    let ends = [left.end().id(), right.start().id()];
    // The piece put back lies past the flat. Where the rim only touches the
    // seam there is no piece, and the two meet in one vertex.
    let past = if ends[0] == ends[1] {
        gap * c.radius().mm() <= b.resolution().zone().mm()
    } else {
        gap < core::f64::consts::PI && (c.point(f64::midpoint(i.max(), j.min())) - p).dot(n) > 0.
    };
    if left.id() == right.id()
        || c != k
        || gap < 0.
        || !past
        || span.length() > core::f64::consts::TAU
        || !ends.iter().all(|v| tips.contains(v))
    {
        return None;
    }
    // Each piece's record speaks of that piece alone. Read the whole of the
    // joined arc against the wall, the part put back over the disk too.
    let (l, r) = (&left.geometry().accuracy, &right.geometry().accuracy);
    let accuracy = if l.is_some() || r.is_some() {
        let zone = b.resolution().zone().mm();
        let mut spent = Budget::new(SEAM_WORK);
        let off = curve_surface_gap(
            &Curve::Circle(c),
            &span,
            wall.surface(),
            Aim::Width(zone / 64.),
            &mut spent,
            &Stop::new(),
        )
        .ok()?;
        for _ in 0..spent.used() {
            tick()?;
        }
        Some(spanning(
            l.as_ref(),
            r.as_ref(),
            Length::from_mm(off.upper()),
        )?)
    } else {
        None
    };
    // An earlier edit writes each piece's map from its own end, so the two may
    // start a stored coordinate's roundoff apart.
    let r = c.radius().mm();
    let slack = EPS * (1. + c.frame().origin().to_vec().length() / r);
    let mut draft = b.edit();
    let doc = scx_brep::Document::with_resolution(b.resolution());
    let mut kept = draft.kept_uses(wall.id(), &doc)?;
    kept.forget(left.id());
    draft.remove_face(id)?;
    let g = draft.edge_mut(left.id())?;
    g.ends[1] = right.end().id();
    g.accuracy = accuracy;
    let EdgeShape::Curve { interval, .. } = &mut g.shape else {
        return None;
    };
    *interval = span;
    let owed = draft.edit_face(wall.id(), |rec| {
        extend(rec, &rim, [left.id(), right.id()], [i, j], slack, tick)
    })??;
    for &e in &rim {
        draft.remove_edge(e)?;
    }
    draft.merge_edge(right.id(), left.id())?;
    for v in tips {
        draft.remove_vertex(v)?;
    }
    // Its two uses are resolved again on the joined interval. Every other
    // use of the wall keeps what it has, and a debt of either piece goes on
    // with the joined one.
    draft.write_pcurves_kept(wall.id(), &doc, &mut kept).ok()?;
    if !owed.is_empty() {
        draft.edit_face(wall.id(), |rec| {
            for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
                for (_, basis) in owed
                    .iter()
                    .filter(|o| (left.id(), o.0) == (u.edge, u.sense))
                {
                    u.bound = Some(owing(*basis, u.bound.as_deref()));
                }
            }
        })?;
    }
    Some(draft)
}

/// Whether two angle maps are one, their angles read to within `slack`.
fn same_map(a: &AngleLine2, b: &AngleLine2, slack: f64) -> bool {
    let near = |x: f64, y: f64| (x - y).abs() <= slack;
    (a.arcs(), a.axis(), a.sense(), a.rate()) == (b.arcs(), b.axis(), b.sense(), b.rate())
        && a.offset() == b.offset()
        && a.other() == b.other()
        && near(a.start(), b.start())
}

fn extend(
    rec: &mut scx_brep::FaceRecord,
    rim: &[EdgeId],
    [left, right]: [EdgeId; 2],
    [i, j]: [Extent1d; 2],
    slack: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Vec<(Sense, Basis)>> {
    // Each side of the seam stands at a constant of the other parameter.
    // Require matching angle maps before asking the writer to join them, and
    // return what their records owe.
    let mut owed = Vec::new();
    for l in &mut rec.loops {
        let uses = &mut l.uses;
        for u in uses.iter() {
            tick()?;
            if u.edge != left {
                continue;
            }
            let other = uses
                .iter()
                .find(|v| v.edge == right && v.sense == u.sense)?;
            let UseGeom::Pcurve {
                curve: Curve2::AngleLine(a),
                interval: s,
            } = &u.geom
            else {
                return None;
            };
            let UseGeom::Pcurve {
                curve: Curve2::AngleLine(b),
                interval: t,
            } = &other.geom
            else {
                return None;
            };
            if !same_map(a, b, slack) || a.rate() != 0. || *s != i || *t != j {
                return None;
            }
            for r in [&u.bound, &other.bound].into_iter().flatten() {
                if r.basis.owes().is_some() {
                    owed.push((u.sense, r.basis));
                }
            }
        }
        uses.retain(|u| u.edge != right && !rim.contains(&u.edge));
    }
    // A rim that only touches the seam can bound the wall by itself.
    rec.loops.retain(|l| !l.uses.is_empty());
    Some(owed)
}
