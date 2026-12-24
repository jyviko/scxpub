// Written for solidcorex. Apache-2.0.
//! Identify complete loss of a planar patch under parallel motion.
//! Each vertex follows its incident stationary line. Two consecutive
//! vertices meet when the length along their common edge reaches zero.
//! Only a whole patch reducing to a single ridge or apex is removed.
//! A corner lost from a larger surviving polygon is a different event.

use std::{borrow::Cow, collections::BTreeMap};

use super::{Brep, Cx, FaceId, Motion, OffsetError, Request, Surface, Vec3};
use crate::thin::outward_plane;
use scx_brep::{Edge, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::expansion::Expansion;
use scx_num::vector3d::Point3;

fn straight(edge: Edge<'_>) -> bool {
    matches!(
        edge.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    )
}

/// How far `p` lies past the plane through `q`, times the length of
/// its normal `m`. The stored coordinates are subtracted and multiplied
/// exactly and rounded once. The origin of a plane can lie far out along
/// it, where a rounded difference loses the whole height of a bevel.
fn over(p: Point3, (q, m): (Point3, Vec3)) -> f64 {
    let term = |a: f64, b: f64, c: f64| Expansion::difference(a, b).mul(&Expansion::of(c));
    let d = p - q;
    if ![d, m].iter().all(|v| v.dot(*v).is_finite()) {
        return f64::NAN;
    }
    term(p.x, q.x, m.x)
        .add(&term(p.y, q.y, m.y))
        .add(&term(p.z, q.z, m.z))
        .quotient(&Expansion::of(1.))
}

/// `a . (b x c)`, exact until it is read. Over a long ridge the rounding
/// of a plain product is itself a tilt that counts.
fn triple(a: Vec3, b: Vec3, c: Vec3) -> f64 {
    let x = Expansion::of;
    let minor = |p: f64, q: f64, r: f64, s: f64| x(p).mul(&x(s)).sub(&x(q).mul(&x(r)));
    x(a.x)
        .mul(&minor(b.y, b.z, c.y, c.z))
        .add(&x(a.y).mul(&minor(b.z, b.x, c.z, c.x)))
        .add(&x(a.z).mul(&minor(b.x, b.y, c.x, c.y)))
        .quotient(&x(1.))
}

/// [`outward_plane`] with its origin moved to the foot of one of the
/// face's own corners, so that plain arithmetic on it rounds no more
/// than the coordinates of the body do.
fn local_plane(face: scx_brep::Face<'_>) -> Option<(Point3, Vec3)> {
    let (p, n) = outward_plane(face)?;
    let q = face.uses().next()?.start().point();
    let foot = q - n * over(q, (p, n));
    foot.to_vec().dot(n).is_finite().then_some((foot, n))
}

/// The point of the line through `o` along the unit `axis` beside `q`,
/// however far out along the line `o` lies.
fn beside(o: Point3, axis: Vec3, q: Point3) -> Point3 {
    let s = over(q, (o, axis));
    let at = |o: f64, a: f64| {
        Expansion::of(o)
            .add(&Expansion::of(a).mul(&Expansion::of(s)))
            .quotient(&Expansion::of(1.))
    };
    if !s.is_finite() {
        return o;
    }
    Point3::new(at(o.x, axis.x), at(o.y, axis.y), at(o.z, axis.z))
}

pub(super) fn distance(request: Request<'_>, index: usize, p: Point3, n: Vec3) -> Option<f64> {
    match request {
        Request::Motion(Motion::Offset(d)) => Some(d.mm()),
        Request::Motion(Motion::Translate(v)) => Some(v.dot(n)),
        Request::Supports(with) => {
            let (_, Surface::Plane(q)) = with.get(index)? else {
                return None;
            };
            // Intersect the source normal with the actual target. An
            // almost parallel plane can have a very distant origin.
            let m = q.frame().z().as_vec();
            (m.cross(n).length() <= 64. * f64::EPSILON)
                .then(|| -over(p, (q.frame().origin(), m)) / m.dot(n))
        }
        Request::Motion(_) => None,
    }
}

#[derive(Default)]
struct Contacts {
    // Junction target and number of its incident moving faces still to see.
    tips: BTreeMap<FaceId, (Point3, usize)>,
    // Projected loss of length at each end of a shared spoke.
    lengths: BTreeMap<scx_brep::EdgeId, [Option<f64>; 2]>,
}

impl Contacts {
    // Separate patches can share a spoke even if none of their
    // selected faces meet. Both kinds of patch report each end.
    fn spoke(
        &mut self,
        e: Edge<'_>,
        vertex: scx_brep::Vertex<'_>,
        q: Point3,
        ids: &BTreeMap<FaceId, usize>,
        zone: f64,
        tick: &mut impl FnMut() -> Option<()>,
    ) -> Option<()> {
        let from = vertex.point();
        let far = if e.start().id() == vertex.id() {
            e.end()
        } else {
            e.start()
        };
        let delta = far.point() - from;
        let len = delta.length();
        let projected = (q - from).dot(delta) / len;
        if !projected.is_finite() || len - projected <= zone {
            return None;
        }
        if ids.len() < 2 {
            return Some(());
        }
        let mut moves = false;
        for next in far.edges() {
            tick()?;
            if next.fins().len() != 2 {
                return None;
            }
            if next.fins().any(|f| ids.contains_key(&f.face)) {
                moves = true;
                break;
            }
        }
        if moves {
            // Each endpoint may move. Charge only the part of
            // each journey that shortens the original span.
            let lost = projected.max(0.);
            let [a, b] = self.lengths.entry(e.id()).or_default();
            let (this, other) = if vertex.id() == e.start().id() {
                (a, b)
            } else {
                (b, a)
            };
            if this.is_some_and(|prior| (prior - lost).abs() > zone)
                || other.is_some_and(|prior| prior + lost >= len - zone)
            {
                return None;
            }
            *this = Some(lost);
        }

        Some(())
    }
}

fn closes(
    b: &Brep,
    id: FaceId,
    ids: &BTreeMap<FaceId, usize>,
    request: Request<'_>,
    index: usize,
    contacts: &mut Contacts,
    tick: &mut impl FnMut() -> Option<()>,
) -> Option<bool> {
    let f = b.face(id)?;
    let (p, n) = local_plane(f)?;
    let d = distance(request, index, p, n)?;
    let zone = b.resolution().zone().mm();
    if !d.is_finite() || d.abs() <= zone || f.loops().len() != 1 {
        return None;
    }
    let target = match request {
        Request::Supports(with) => {
            let (_, Surface::Plane(plane)) = with.get(index)? else {
                return None;
            };
            Some(plane)
        }
        Request::Motion(_) => None,
    };
    // A circular end can run arbitrarily fast near a tangency.
    // Allow only rounding in the contact calculation, capped at
    // a millionth of the zone, not a zone of normal travel.
    if let Some(meeting) = rail_meeting(b, id, ids, p, n) {
        let RailMeeting { at, ends, open, .. } = &meeting;
        let at = *at;
        // After translation the coordinates of the two supports
        // have already been rounded. Count only the components
        // seen along the motion normal. A long cylinder by itself
        // must not relax the test for a tilted plane at either end.
        let projected = |q: Point3| q.to_vec().map(f64::abs).dot(n.map(f64::abs));
        let scale = ends
            .iter()
            .map(|&(q, _)| projected(q))
            .fold(projected(p), f64::max);
        let rounding = (f64::EPSILON * (128. * at.abs() + 2. * scale)).min(zone * 1e-6);
        // Without both ends of the restored ridge, the plane must stand
        // equally far off everywhere along it.
        let m = target.map_or(n, |t| t.frame().z().as_vec());
        if open.is_some_and(|[u, v]| triple(m, u, v) != 0.) {
            return Some(false);
        }
        // The travel is known at a single station. Along a long ridge the
        // bevel itself, or its target, can still miss either end.
        let plane = target.map(|t| (t.frame().origin(), m));
        if !meeting.reached(n, d, plane, rounding) {
            return Some(false);
        }
        return Some(
            at.is_finite() && at * d > 0. && at.abs() > zone && at.abs() - d.abs() <= rounding,
        );
    }
    // A shared end can have four incident planes. Recognize it
    // before following the spokes of individual vertices.
    if f.loops().next()?.uses().len() == 4 {
        let mut edges = f.loops().next()?.uses();
        let mut uses = [edges.next()?, edges.next()?, edges.next()?, edges.next()?];
        let mut joint = None;
        let mut tip = None;
        for (i, u) in uses.iter().enumerate() {
            tick()?;
            if u.edge().fins().len() != 2 {
                return None;
            }
            let neighbor = u.edge().fins().find(|fin| fin.face != id)?.face;
            if ids.contains_key(&neighbor) {
                joint = Some(i);
                break;
            }
            let side = b.face(neighbor)?;
            if side.loops().len() == 1 && side.loops().next()?.uses().len() == 3 {
                // A short end patch can separate two selected bevels,
                // or terminate the chain against the old corner.
                let mut adjacent = false;
                for u in side.uses() {
                    tick()?;
                    if u.edge().fins().len() != 2 {
                        return None;
                    }
                    adjacent |= u
                        .edge()
                        .fins()
                        .any(|fin| fin.face != id && ids.contains_key(&fin.face));
                }
                if adjacent {
                    joint = Some(i);
                    continue;
                }
                let apex = side
                    .uses()
                    .map(scx_brep::Use::start)
                    .find(|v| v.id() != u.start().id() && v.id() != u.end().id())?;
                let travel = (apex.point() - p).dot(n);
                if travel * d > 0. && travel.abs() <= d.abs() + zone {
                    tip = Some(i);
                }
            }
        }
        if let Some(i) = joint.or(tip) {
            // An unrelated triangle may lie along an ordinary moving
            // polygon. Preserve that event if no spoke hits its far
            // endpoint before the polygon closes.
            if joint.is_none()
                && let Some(closed) = isolated(b, f, ids, n, d, target, contacts, tick)
            {
                return Some(closed);
            }
            uses.rotate_left(i);
            let one;
            let ids = if ids.is_empty() {
                one = BTreeMap::from([(id, index)]);
                &one
            } else {
                ids
            };
            return joined(b, id, ids, request, uses, contacts, tick);
        }
    }
    isolated(b, f, ids, n, d, target, contacts, tick)
}

fn isolated(
    b: &Brep,
    f: scx_brep::Face<'_>,
    ids: &BTreeMap<FaceId, usize>,
    n: Vec3,
    d: f64,
    target: Option<&scx_surface::Plane>,
    contacts: &mut Contacts,
    tick: &mut impl FnMut() -> Option<()>,
) -> Option<bool> {
    let id = f.id();
    let zone = b.resolution().zone().mm();
    let moves = n * d.signum();
    let mut ring = Vec::with_capacity(f.loops().next()?.uses().len());
    let mut next_vertex = f64::INFINITY;
    for u in f.uses() {
        tick()?;
        let edge = u.edge();
        let other = edge.fins().find(|a| a.face != id)?.face;
        if !straight(edge)
            || edge.fins().len() != 2
            || ids.contains_key(&other)
            || !matches!(b.face(other)?.surface(), Surface::Plane(_))
        {
            return None;
        }
        let v = u.start();
        let mut found = None;
        for e in v.edges() {
            tick()?;
            if e.fins().len() != 2 {
                return None;
            }
            if e.fins().all(|fin| fin.face != id) && (!straight(e) || found.replace(e).is_some()) {
                return None;
            }
        }
        let spoke = found?;
        let far = if spoke.start().id() == v.id() {
            spoke.end()
        } else {
            spoke.start()
        };
        let r = far.point() - v.point();
        let speed = r.dot(moves);
        // A re-entrant end can shorten a spoke even while both
        // supporting faces extend. Stop before any far endpoint.
        if speed.abs() <= zone {
            return None;
        }
        if speed > 0. {
            next_vertex = next_vertex.min(speed);
        }
        ring.push((v.point(), r / speed, v, spoke));
    }
    let mut first = f64::INFINITY;
    for (&(a, x, ..), &(b, y, ..)) in ring.iter().zip(ring.iter().cycle().skip(1)) {
        tick()?;
        let along = b - a;
        let rate = along.dot(x - y);
        if rate > 0. {
            first = first.min(along.dot(along) / rate);
        }
    }
    if !first.is_finite() || first <= zone || first + zone >= next_vertex {
        return None;
    }
    // A small gap along the normal need not be small along the
    // spokes of an oblique cap. Before contact, bound the whole
    // straight rim by its endpoints, including both ridge ends.
    let mut ends = [None, None];
    for &(q, v, ..) in &ring {
        tick()?;
        let at = q + v * first;
        // Intersect each spoke with the requested support. Even an
        // almost parallel target can stop short at the far end of
        // a long ridge. A reversed plane frame gives the same gap.
        let short = if let Some(plane) = target {
            let m = plane.frame().z().as_vec();
            let rate = v.dot(m);
            if rate * moves.dot(m) <= 0. {
                return Some(false);
            }
            over(at, (plane.frame().origin(), m)) / rate
        } else {
            first - d.abs()
        };
        if !short.is_finite() || (short > 0. && v.length() * short > zone) {
            return Some(false);
        }
        if ends
            .iter()
            .flatten()
            .all(|&end: &Point3| (at - end).length() > zone)
        {
            *ends.iter_mut().find(|x| x.is_none())? = Some(at);
        }
    }
    if !ids.is_empty() {
        for (p, velocity, vertex, edge) in ring {
            if contacts
                .spoke(edge, vertex, p + velocity * first, ids, zone, tick)
                .is_none()
            {
                return Some(false);
            }
        }
    }
    Some(true)
}

/// Face IDs and replacement supports are in the same order. Index
/// neighbours once, even when the selection contains many separate
/// patches. A resource limit must propagate through a geometric miss.
pub(super) fn all<'a>(
    body: &Brep,
    faces: &'a [FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Cow<'a, [FaceId]>>, OffsetError> {
    if !matches!(
        request,
        Request::Motion(Motion::Translate(_) | Motion::Offset(_)) | Request::Supports(_)
    ) {
        return Ok(None);
    }
    let mut ids = BTreeMap::new();
    let mut tick = || {
        cx.stop.check().map_err(|_| OffsetError::Stopped)?;
        cx.scratch.note_charged(1);
        budget.charge(1).map_err(|_| OffsetError::Exhausted)
    };
    if faces.len() > 1 {
        for (i, &id) in faces.iter().enumerate() {
            tick()?;
            ids.insert(id, i);
        }
    }
    let mut contacts = Contacts::default();
    for (index, &id) in faces.iter().enumerate() {
        tick()?;
        let mut status = Ok(());
        let mut charge = || {
            if status.is_ok() {
                status = tick();
            }
            status.as_ref().ok().copied()
        };
        if closes(body, id, &ids, request, index, &mut contacts, &mut charge) != Some(true) {
            let extra = if ids.len() >= 2 {
                prism_rim(body, &ids, request, &mut charge)
            } else {
                None
            };
            status?;
            return Ok(extra.map(|ends| {
                let mut all = Cow::Borrowed(faces);
                if !ends.is_empty() {
                    all.to_mut().extend(ends);
                }
                all
            }));
        }
        status?;
    }
    if faces.is_empty()
        || contacts.lengths.values().flatten().any(Option::is_none)
        || contacts.tips.values().any(|&(_, left)| left != 0)
    {
        return Ok(None);
    }
    // Only the deletion consumes the additional faces. The motion
    // and the replacement list still refer to the selection.
    let mut remove = Cow::Borrowed(faces);
    if !contacts.tips.is_empty() {
        remove.to_mut().extend(contacts.tips.into_keys());
    }
    Ok(Some(remove))
}

struct RailMeeting {
    at: f64,
    /// Points of the restored ridge that the bevel must reach, and how
    /// far each lies from the bevel's own plane.
    ends: Vec<(Point3, f64)>,
    /// The normals of the two rails, where the ridge may run on past
    /// those points.
    open: Option<[Vec3; 2]>,
    /// The direction in which the caps bound the ridge, and the furthest
    /// that rounding put one of `ends` off its cap along it.
    slide: Option<(Vec3, f64)>,
}

impl RailMeeting {
    /// Whether the bevel, moved by `d` along its normal `n` or onto the
    /// plane `target`, comes to every end of the ridge within `rounding`.
    fn reached(&self, n: Vec3, d: f64, target: Option<(Point3, Vec3)>, rounding: f64) -> bool {
        // Only a target tilted along the ridge sees an end off its cap.
        let unsure = target.zip(self.slide).map_or(0., |((_, m), (axis, miss))| {
            (over(Point3::ORIGIN + m, (Point3::ORIGIN, axis)) * miss / m.dot(n)).abs()
        });
        self.ends.iter().all(|&(end, travel)| {
            let gap = target.map_or(travel - d, |(o, m)| over(end, (o, m)) / m.dot(n));
            let short = gap * self.at.signum() + unsure;
            short.is_finite() && short <= rounding
        })
    }
}

/// How far along the unit `e` the ridge through `c` leaves the face at one
/// end of the bevel, whose edge with the bevel has the corners `rim`.
/// A line along `e` meets a round face twice. The distance of such lines
/// from the axis is convex, so between the rails and the ridge none turns
/// tangent, and the corners tell which meeting is kept. Where they do
/// not, both count.
fn leaves(face: scx_brep::Face<'_>, c: Point3, e: Vec3, rim: [Point3; 2]) -> Option<[f64; 2]> {
    let eps = 128. * f64::EPSILON;
    // The offset of `c` from the centre `o` and the ridge's direction,
    // both across the axis.
    let round = |o: Point3, w: Vec3, d: Vec3, r: f64| {
        let dd = d.dot(d);
        let mid = -w.dot(d) / dd;
        let near = w + d * mid;
        let half = ((r - near.length()) * (r + near.length()) / dd).sqrt();
        let [a, b] = rim.map(|q| (q - o).dot(d));
        let clear = eps * r;
        (dd > eps && half.is_finite()).then(|| {
            if a > clear && b > clear {
                [mid + half; 2]
            } else if a < -clear && b < -clear {
                [mid - half; 2]
            } else {
                [mid - half, mid + half]
            }
        })
    };
    let at = match face.surface() {
        Surface::Plane(_) => {
            let (z, w) = outward_plane(face)?;
            let rate = e.dot(w);
            if rate.abs() <= eps {
                return None;
            }
            [-over(c, (z, w)) / rate; 2]
        }
        Surface::Sphere(s) => {
            let o = s.frame().origin();
            round(o, c - o, e, s.radius().mm())?
        }
        Surface::Cylinder(s) => {
            let axis = s.frame().z().as_vec();
            let across = |v: Vec3| v - axis * v.dot(axis);
            let o = beside(s.frame().origin(), axis, c);
            round(o, across(c - o), across(e), s.radius().mm())?
        }
        _ => return None,
    };
    at.iter().all(|t| t.is_finite()).then_some(at)
}

/// A cylindrical or spherical end can give the bevel a curved boundary and curved
/// spokes. Its two planar rails still meet on a straight line. Intersect
/// the supports in a section normal to that line. The ordinary deletion
/// must then certify the finite ends on the trimmed neighbouring faces.
fn rail_meeting(
    b: &Brep,
    id: FaceId,
    ids: &BTreeMap<FaceId, usize>,
    p: Point3,
    n: Vec3,
) -> Option<RailMeeting> {
    let f = b.face(id)?;
    let edges = f.loops().next()?.uses();
    let from = f.uses().next()?.start().point();
    let mut sides = Vec::with_capacity(4);
    if edges.len() != 4 {
        return None;
    }
    let mut rails = [None; 4];
    let mut curved = false;
    let mut generator = None;
    let zone = b.resolution().zone().mm();
    for (i, (rail, u)) in rails.iter_mut().zip(edges).enumerate() {
        let edge = u.edge();
        let other = edge.fins().find(|a| a.face != id)?.face;
        if edge.fins().len() != 2 || ids.contains_key(&other) {
            return None;
        }
        let face = b.face(other)?;
        sides.push((face, [u.start().point(), u.end().point()]));
        match face.surface() {
            Surface::Plane(_) if straight(edge) => *rail = outward_plane(face),
            Surface::Sphere(_) => curved = true,
            Surface::Cylinder(c) => {
                let axis = c.frame().z().as_vec();
                if straight(edge) && axis.dot(n).abs() <= 128. * f64::EPSILON {
                    generator = Some((face, edge.start().point(), i));
                }
                curved = true;
            }
            _ => return None,
        }
    }
    if !curved {
        return None;
    }
    if let Some((wall, q, i)) = generator {
        rails.rotate_left(i);
        let [None, Some(a), Some(opposite), Some(b)] = rails else {
            return None;
        };
        let slack = zone * 1e-6;
        return axial_meeting(wall, q, n, opposite, [a, b], slack);
    }
    let [a, b, c, d] = rails;
    let ((x, u), (y, v), first) = match (a, b, c, d) {
        (Some(a), _, Some(c), _) => (a, c, 1),
        (_, Some(b), _, Some(d)) => (b, d, 0),
        _ => return None,
    };
    let at = planar_meeting(p, n, (x, u), (y, v))?;
    // The ridge beside the bevel, and where it meets the two end faces.
    let along = u.cross(v);
    let onto = |q: Point3| {
        q - (v.cross(along) * over(q, (x, u)) + along.cross(u) * over(q, (y, v))) / along.dot(along)
    };
    let ridge = onto(from);
    let e = along / along.length();
    let tilt = triple(n, u, v) / along.length();
    let mut ends = vec![(ridge, at)];
    let mut open = None;
    for (side, rim) in sides.into_iter().skip(first).step_by(2) {
        match leaves(side, ridge, e, rim) {
            Some(stops) => ends.extend(stops.map(|t| (onto(ridge + e * t), at + tilt * t))),
            None => open = Some([u, v]),
        }
    }
    Some(RailMeeting {
        at,
        ends,
        open,
        slide: None,
    })
}

fn planar_meeting(
    p: Point3,
    n: Vec3,
    (x, u): (Point3, Vec3),
    (y, v): (Point3, Vec3),
) -> Option<f64> {
    let along = u.cross(v);
    let vv = along.dot(along);
    let eps = 128. * f64::EPSILON;
    if vv <= eps || along.dot(n).abs() > eps * vv.sqrt() {
        return None;
    }
    // The moving plane must separate the two supports as a bevel.
    let alpha = n.cross(v).dot(along) / vv;
    let beta = u.cross(n).dot(along) / vv;
    if alpha <= eps || beta <= eps {
        return None;
    }
    Some(-(alpha * over(p, (x, u)) + beta * over(p, (y, v))))
}

/// For a chain of planar bevels the two rails of each face stay on
/// fixed supports. A transverse end can itself be moving. At contact
/// its two vertices must reach one point on every stationary plane
/// incident at either vertex, including the next bevel's far wall.
fn joined(
    body: &Brep,
    id: FaceId,
    ids: &BTreeMap<FaceId, usize>,
    request: Request<'_>,
    [a, r, b, s]: [scx_brep::Use<'_>; 4],
    contacts: &mut Contacts,
    tick: &mut impl FnMut() -> Option<()>,
) -> Option<bool> {
    let f = body.face(id)?;
    let (p, n) = local_plane(f)?;
    let d = distance(request, *ids.get(&id)?, p, n)?;
    let zone = body.resolution().zone().mm();
    let other = |u: scx_brep::Use<'_>| {
        let e = u.edge();
        if e.fins().len() != 2 || !straight(e) {
            return None;
        }
        e.fins().find(|fin| fin.face != id).map(|fin| fin.face)
    };
    let fixed = |u| {
        let k = other(u)?;
        if ids.contains_key(&k) {
            return None;
        }
        local_plane(body.face(k)?)
    };
    let (x, u) = fixed(r)?;
    let (y, v) = fixed(s)?;
    let at = planar_meeting(p, n, (x, u), (y, v))?;
    if !at.is_finite() || at * d <= 0. || at.abs() <= zone {
        return None;
    }
    let time = at / d;
    if !time.is_finite() || time <= 0. {
        return None;
    }
    let along = u.cross(v);
    let mut meet = |end: scx_brep::Use<'_>| {
        let fid = other(end)?;
        let (z, w) = local_plane(body.face(fid)?)?;
        let shift = if let Some(&j) = ids.get(&fid) {
            distance(request, j, z, w)? * time
        } else {
            0.
        };
        let base = end.start().point();
        let det = along.dot(w);
        if det.abs() <= 128. * f64::EPSILON {
            return None;
        }
        // Intersect both stationary rails with the transverse
        // plane at the instant they meet the moving bevel.
        let q = base
            + (v.cross(w) * (x - base).dot(u)
                + w.cross(u) * (y - base).dot(v)
                + along * ((z - base).dot(w) + shift))
                / det;
        let gap = (q - p).dot(n) - at;
        if !gap.is_finite() || gap.abs() > zone {
            return None;
        }
        // Both finite ends must reach their requested plane at the
        // predicted meeting time. A residual tilt can matter on a
        // long ridge even when the travel at the origin is exact.
        if let Request::Supports(with) = request {
            let (_, Surface::Plane(target)) = with.get(*ids.get(&id)?)? else {
                return None;
            };
            let m = target.frame().z().as_vec();
            let left = over(q, (target.frame().origin(), m)) / m.dot(n);
            let gap = (1. - time) * (q - p).dot(n) + time * left;
            if !gap.is_finite() || gap.abs() > zone {
                return None;
            }
        }
        // A triangular end vanishes only if its third vertex
        // is the stationary apex, or both moving sides reach the
        // same point at the same time. Account for each side once.
        let mut across = None;
        let mut tip = false;
        if !ids.contains_key(&fid) {
            let face = body.face(fid)?;
            if face.loops().len() == 1 && face.loops().next()?.uses().len() == 3 {
                let mut remaining = 0usize;
                let mut collapse = true;
                for u in face.uses() {
                    tick()?;
                    let edge = u.edge();
                    if !straight(edge) || edge.fins().len() != 2 {
                        return None;
                    }
                    let neighbor = edge.fins().find(|f| f.face != fid)?.face;
                    if ids.contains_key(&neighbor) {
                        remaining += 1;
                        if neighbor != id {
                            let (o, m) = local_plane(body.face(neighbor)?)?;
                            let travel = distance(request, *ids.get(&neighbor)?, o, m)?;
                            let gap = (q - o).dot(m) - travel * time;
                            if !gap.is_finite() || gap.abs() > zone {
                                return None;
                            }
                            across = Some(neighbor);
                        }
                    }
                }
                if remaining == 1 {
                    let apex = face
                        .uses()
                        .map(scx_brep::Use::start)
                        .find(|v| v.id() != end.start().id() && v.id() != end.end().id())?;
                    collapse = (apex.point() - q).length() <= zone;
                }
                if collapse {
                    let (prior, left) = contacts.tips.entry(fid).or_insert((q, remaining));
                    if remaining == 0 || remaining > 2 || *left == 0 || (*prior - q).length() > zone
                    {
                        return None;
                    }
                    *left -= 1;
                    tip = true;
                }
            }
        }
        // Fixed supports must specify one corner even when the
        // neighbouring bevel is removed at the same time.
        let mut pinned = false;
        for vertex in [end.start(), end.end()] {
            let from = vertex.point();
            let mut independent = false;
            if time > 1. && (q - from).length() * (1. - 1. / time) > zone {
                return None;
            }
            for e in vertex.edges() {
                tick()?;
                if e.fins().len() != 2 || !straight(e) {
                    return None;
                }
                let mut fixed = true;
                for fin in e.fins() {
                    if ids.contains_key(&fin.face) {
                        if fin.face != id && fin.face != fid && Some(fin.face) != across {
                            return None;
                        }
                        fixed = false;
                    } else {
                        let (o, m) = local_plane(body.face(fin.face)?)?;
                        let gap = (q - o).dot(m);
                        if !gap.is_finite() || gap.abs() > zone {
                            return None;
                        }
                        pinned |= along.dot(m).abs() > 128. * f64::EPSILON;
                        independent |= n.cross(w).dot(m).abs() > 128. * f64::EPSILON;
                    }
                }
                if fixed && (!tip || !e.fins().any(|f| f.face == fid)) {
                    contacts.spoke(e, vertex, q, ids, zone, tick)?;
                }
            }
            if !independent {
                return None;
            }
        }
        pinned.then_some(q)
    };
    let ridge = meet(b)? - meet(a)?;
    Some([r, s].into_iter().zip([ridge, -ridge]).all(|(edge, dir)| {
        let rail = edge.end().point() - edge.start().point();
        rail.dot(dir) > zone * rail.length()
    }))
}

/// A bevel running along the generator of a cylinder meets a plane
/// parallel to its axis. In a normal section the sharp corner is one
/// of two line-circle intersections. Keep the branch of the original
/// rail and require the moving normal between both support normals
/// throughout the sweep. The transverse caps stay fixed.
///
/// The flat rail may lean from the axis by a few rounding units. The
/// ridge then moves round the circle along the run, in a curve. It is
/// followed along the circle's tangent, and given up where the curve
/// can leave that tangent by more than `slack` anywhere on the run.
/// The rounding of far coordinates across the axis counts against the
/// same `slack`, as the circle magnifies it.
fn axial_meeting(
    wall: scx_brep::Face<'_>,
    q: Point3,
    n: Vec3,
    (x, u): (Point3, Vec3),
    ends: [(Point3, Vec3); 2],
    slack: f64,
) -> Option<RailMeeting> {
    use scx_brep::FaceSide;
    let Surface::Cylinder(c) = wall.surface() else {
        return None;
    };
    let axis = c.frame().z().as_vec();
    let origin = beside(c.frame().origin(), axis, q);
    let eps = 128. * f64::EPSILON;
    if u.dot(axis).abs() > eps || ends.iter().any(|&(_, e)| e.cross(axis).length() > eps) {
        return None;
    }
    let solid = |side| wall.shell(side).region().is_solid();
    let sign = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => 1.,
        (true, false) => -1.,
        _ => return None,
    };
    let t = axis.cross(u);
    let at = -over(origin, (x, u));
    let r = c.radius().mm();
    let d = (r - at.abs()) * (r + at.abs());
    if d <= eps * r * r {
        return None;
    }
    let from = q - origin;
    let y = from.dot(t);
    if y.abs() <= eps * r {
        return None;
    }
    let to = u * at + t * d.sqrt().copysign(y);
    let between = |v: Vec3| {
        let v = v * (sign * c.sense().sign() / r);
        let direction = u.cross(v);
        u.cross(n).dot(direction) > eps && n.cross(v).dot(direction) > eps
    };
    if !between(from - axis * from.dot(axis)) || !between(to) {
        return None;
    }
    let foot = origin + to;
    let rail = at;
    let at = (to - from).dot(n);
    let tilt = over(Point3::ORIGIN + n, (Point3::ORIGIN, axis));
    let across = t * (rail / to.dot(t));
    let slope = over(Point3::ORIGIN + axis, (Point3::ORIGIN, u));
    // What a rounded coordinate of this size can move a point by, in the
    // plane of the section.
    let size = |p: Point3| {
        let across = |v: Vec3| (p.x * v.x).abs() + (p.y * v.y).abs() + (p.z * v.z).abs();
        across(u) + across(t)
    };
    let mut reached = Vec::with_capacity(2);
    let mut miss = 0f64;
    for (p, w) in ends {
        let t = -over(foot, (p, w)) / axis.dot(w);
        let end = foot + axis * t;
        // Not read back from `end`, whose rounding can be larger.
        let shift = slope * t;
        // At `a` from the axis the circle stands sqrt(r^2 - a^2) out, with
        // the second derivative r^2 / (r^2 - a^2)^(3/2), largest furthest out.
        let far = rail.abs() + shift.abs();
        let least = (r - far) * (r + far);
        let bend = shift * shift * r * r / (2. * least * least.sqrt());
        let placed = 2. * f64::EPSILON * (size(origin) + size(foot) + size(end) + 2. * r);
        let error = bend + placed * r / least.sqrt();
        let lean = (across - u) * shift;
        if least <= eps * r * r || error.is_nan() || error > slack || !between(to + lean) {
            return None;
        }
        let end = end + lean;
        // A far start can round the coordinate of a near cap away.
        let off = (over(end, (p, w)) / axis.dot(w)).abs();
        if !off.is_finite() {
            return None;
        }
        miss = miss.max(off);
        reached.push((end, at + tilt * t + lean.dot(n)));
    }
    Some(RailMeeting {
        at,
        ends: reached,
        open: None,
        slide: Some((axis, miss)),
    })
}

/// A clipped cut has more than two rails and two ends. Look for
/// a unique cap shared by all cuts before scanning the stock.
fn common_cap(
    body: &Brep,
    ids: &BTreeMap<FaceId, usize>,
    request: Request<'_>,
    tick: &mut impl FnMut() -> Option<()>,
) -> Option<FaceId> {
    let zone = body.resolution().zone().mm();
    let mut clipped = false;
    let mut counts = BTreeMap::new();
    for (&id, &index) in ids {
        tick()?;
        let f = body.face(id)?;
        let (p, n) = local_plane(f)?;
        let d = distance(request, index, p, n)?;
        if !d.is_finite() || d <= zone || f.loops().len() != 1 {
            return None;
        }
        clipped |= f.loops().next()?.uses().len() > 4;
        for u in f.uses() {
            tick()?;
            let k = u.edge().fins().find(|fin| fin.face != id)?.face;
            if !ids.contains_key(&k) {
                *counts.entry(k).or_insert(0usize) += 1;
            }
        }
    }
    if !clipped {
        return None;
    }
    // Find a single shared support before pairing each sloping face
    // with an upright. A long clipped outline need not try every pair.
    let mut caps = counts
        .into_iter()
        .filter(|&(_, count)| count == ids.len())
        .map(|(id, _)| id);
    let first = caps.next()?;
    let Some(second) = caps.next() else {
        return Some(first);
    };
    // Two cuts may also share the unpicked wall between them.
    // A cap must have an opposite base and every cut must rise
    // towards it. Decline if more than one direction is possible.
    let eps = 128. * f64::EPSILON;
    let mut lid = None;
    'candidate: for id in [first, second].into_iter().chain(caps) {
        let Some((top, up)) = outward_plane(body.face(id)?) else {
            continue;
        };
        for &cut in ids.keys() {
            tick()?;
            if outward_plane(body.face(cut)?)?.1.dot(up) <= eps {
                continue 'candidate;
            }
        }
        for f in body.faces() {
            tick()?;
            if let Some((p, n)) = outward_plane(f)
                && (n + up).length() <= eps
                && (top - p).dot(up) > zone
            {
                if lid.replace(id).is_some() {
                    return None;
                }
                break;
            }
        }
    }
    lid
}

/// Where three planes meet, reckoned from the first one's point.
/// Planes without one well-placed common point give none.
fn corner(
    (o, z): (Point3, Vec3),
    (x, m): (Point3, Vec3),
    (y, u): (Point3, Vec3),
) -> Option<Point3> {
    let along = m.cross(z);
    let det = along.dot(u);
    if det.abs() < 1e-6 {
        return None;
    }
    Some(o + (z.cross(u) * (x - o).dot(m) + along * (y - o).dot(u)) / det)
}

/// The lid of the convex prism the bevels were cut from. Its corners
/// are where the lid's plane meets each two actual walls.
/// An upright may lean by a few rounding units. On a tall prism that
/// moves its top by more than the zone, so no base corner is carried
/// up along the lid's normal.
struct Prism {
    /// Each wall's two corners, over its ends in the base.
    tops: BTreeMap<FaceId, [Point3; 2]>,
    /// Every two of the lid's corners lie within this distance. The
    /// base is as wide, up to the lean of the walls.
    span: f64,
}

impl Prism {
    /// From the walls in order round the base.
    fn new(
        body: &Brep,
        lid: (Point3, Vec3),
        walls: &[FaceId],
        tick: &mut impl FnMut() -> Option<()>,
    ) -> Option<Self> {
        let mut before = local_plane(body.face(*walls.last()?)?)?;
        let mut corners = Vec::with_capacity(walls.len());
        for &id in walls {
            tick()?;
            let wall = local_plane(body.face(id)?)?;
            corners.push(corner(before, wall, lid)?);
            before = wall;
        }
        let first = *corners.first()?;
        let reach = corners
            .iter()
            .map(|&q| (q - first).length())
            .fold(0., f64::max);
        let next = corners.iter().cycle().skip(1);
        let tops = walls
            .iter()
            .zip(corners.iter().zip(next))
            .map(|(&id, (&a, &b))| (id, [a, b]))
            .collect();
        Some(Self {
            tops,
            span: 2. * reach,
        })
    }
}

/// The bevel's destination must hold every corner of the restored
/// prism, up to the roundoff of the contact and a small part of the
/// zone for a tilt over the lid's whole length. For a replacement,
/// evaluate its actual plane, including any residual tilt.
fn reached_ridge(
    request: Request<'_>,
    index: usize,
    (p, n): (Point3, Vec3),
    d: f64,
    at: f64,
    (top, up): (Point3, Vec3),
    (side, wall): (Point3, Vec3),
    prism: &Prism,
    ends: &[Point3; 2],
    zone: f64,
    time: &mut Option<f64>,
) -> Option<()> {
    let eps = 128. * f64::EPSILON;
    // Compare both ends of the full restored ridge, including
    // the part beyond the short edge left after trimming.
    let (q, m, shift) = match request {
        Request::Supports(with) => {
            let (_, Surface::Plane(plane)) = with.get(index)? else {
                return None;
            };
            let z = plane.frame().z().as_vec();
            (plane.frame().origin(), z * z.dot(n).signum(), 0.)
        }
        Request::Motion(_) => (p, n, d),
    };
    let rate = m.dot(up).min(m.dot(wall));
    if rate <= eps {
        return None;
    }
    // The prism lies under the lid and inside the wall, so only a
    // tilt along their ridge can bring another corner further out.
    let along = up.cross(wall);
    let vv = along.dot(along);
    let (rise, run) = (m.cross(wall).dot(along), up.cross(m).dot(along));
    if rise <= eps * vv
        || run <= eps * vv
        || m.dot(along).abs() * prism.span > zone * rate / 128. * vv.sqrt()
    {
        return None;
    }
    let scale = top.max_dimension() + p.max_dimension() + at;
    let noise = (eps * scale).min(zone * rate / 128.);
    for &end in ends {
        // The corner is rounded. Take off what it lies past the lid
        // and the wall itself, so that the gap is the ridge's own.
        let off = (over(end, (top, up)) * rise + over(end, (side, wall)) * run) / vv;
        let gap = over(end, (q, m)) - shift - off;
        if !gap.is_finite() || gap > noise {
            return None;
        }
    }
    // The end panels can vanish as a group only at a
    // common time on the requested path.
    let t = at / d;
    if !t.is_finite() || t <= 0. || time.is_some_and(|first| (t - first).abs() * d > noise) {
        return None;
    }
    time.get_or_insert(t);
    Some(())
}

/// A broad bevel can cross a gap before reaching contact. Its five
/// or more sides need not meet pairwise. Check for a single convex
/// prism under the cut. Its opposite cap and all its original walls
/// must still be present. Each destination half-space must contain
/// that entire prism by a positive combination of two fixed supports.
fn prism_rim(
    body: &Brep,
    ids: &BTreeMap<FaceId, usize>,
    request: Request<'_>,
    tick: &mut impl FnMut() -> Option<()>,
) -> Option<Vec<FaceId>> {
    use std::collections::BTreeSet;
    if body.shells().len() != 2
        || body.regions().len() != 2
        || body.regions().filter(|r| r.is_solid()).count() != 1
    {
        return None;
    }
    let zone = body.resolution().zone().mm();
    let eps = 128. * f64::EPSILON;
    let lid = common_cap(body, ids, request, tick)?;
    let (top, up) = local_plane(body.face(lid)?)?;
    let mut base = None;
    for f in body.faces() {
        tick()?;
        let Some((p, n)) = outward_plane(f) else {
            continue;
        };
        if f.id() != lid
            && (n + up).length() <= eps
            && over(top, (p, up)) > zone
            && base.replace(f).is_some()
        {
            return None;
        }
    }
    let base = base?;
    // Only the outside loops of the two caps bound the prism.
    // Isolate interior features at complete inner loops. No face
    // of one of those features may also touch the edited rim.
    let mut rims = BTreeSet::new();
    let mut exterior = BTreeSet::from([lid, base.id()]);
    for f in [body.face(lid)?, base] {
        let mut outside = false;
        for lp in f.loops() {
            tick()?;
            let outer = f.loops().len() == 1 || lp.record().is_outer(f.surface())?;
            if outer && outside {
                return None;
            }
            outside |= outer;
            for u in lp.uses() {
                tick()?;
                if outer {
                    exterior.insert(u.edge().fins().find(|fin| fin.face != f.id())?.face);
                } else {
                    rims.insert(u.edge().id());
                }
            }
        }
        if !outside {
            return None;
        }
    }

    let mut boundary = BTreeMap::new();
    let mut walls_round = Vec::new();
    for u in base.uses() {
        tick()?;
        if rims.contains(&u.edge().id()) {
            continue;
        }
        let k = u.edge().fins().find(|fin| fin.face != base.id())?.face;
        if ids.contains_key(&k)
            || body.face(k)?.loops().len() != 1
            || boundary
                .insert(k, [u.start().point(), u.end().point()])
                .is_some()
            || outward_plane(body.face(k)?)?.1.dot(up).abs() > eps
        {
            return None;
        }
        walls_round.push(k);
    }
    let prism = Prism::new(body, (top, up), &walls_round, tick)?;
    let mut crosses_corner = false;
    let mut bridges = BTreeSet::new();
    let mut walls = BTreeSet::new();
    let mut spans = BTreeMap::new();
    let mut time: Option<f64> = None;
    for (&id, &index) in ids {
        tick()?;
        if !exterior.contains(&id) {
            return None;
        }
        let f = body.face(id)?;
        let (p, n) = local_plane(f)?;
        let d = distance(request, index, p, n)?;
        let mut at_lid = None;
        let mut side = None;
        let mut neighbours = Vec::new();
        for u in f.uses() {
            tick()?;
            let k = u.edge().fins().find(|fin| fin.face != id)?.face;
            neighbours.push(k);
            if k == lid {
                if at_lid.replace(neighbours.len() - 1).is_some() {
                    return None;
                }
            } else if boundary.contains_key(&k) {
                let wall = local_plane(body.face(k)?)?;
                let Some(at) = planar_meeting(p, n, (top, up), wall) else {
                    continue;
                };
                if side.replace(k).is_some() || !walls.insert(k) || !at.is_finite() || at <= zone {
                    return None;
                }
                reached_ridge(
                    request,
                    index,
                    (p, n),
                    d,
                    at,
                    (top, up),
                    wall,
                    &prism,
                    prism.tops.get(&k)?,
                    zone,
                    &mut time,
                )?;
            }
        }
        let side = side?;
        neighbours.rotate_left(at_lid?);
        let [_, left, interior @ .., right] = neighbours.as_slice() else {
            return None;
        };
        if !interior.contains(&side) || !interior.iter().all(|k| boundary.contains_key(k)) {
            return None;
        }
        // A wide cut may reach a more distant wall. That case
        // requires the full convexity proof below, with no end panels.
        for &k in [left, right] {
            if let Some(ends) = boundary.get(&k) {
                if k == side {
                    return None;
                }
                crosses_corner |= !boundary.get(&side)?.iter().any(|e| ends.contains(e));
            }
        }
        spans.insert(id, side);
    }
    for f in body.faces() {
        tick()?;
        let id = f.id();
        if !exterior.contains(&id)
            || id == lid
            || id == base.id()
            || ids.contains_key(&id)
            || boundary.contains_key(&id)
        {
            continue;
        }
        if crosses_corner {
            return None;
        }
        // A short end panel can separate two cuts. The cap and one
        // stationary upright bound its opposite edges. Both cuts
        // must pass the corner at their common transverse plane.
        let (o, z) = local_plane(f)?;
        if z.dot(up).abs() > eps
            || f.loops().len() != 1
            || !matches!(f.loops().next()?.uses().len(), 3 | 4)
        {
            return None;
        }
        let mut sides = Vec::with_capacity(4);
        for u in f.uses() {
            tick()?;
            sides.push(u.edge().fins().find(|fin| fin.face != id)?.face);
        }
        let i = sides.iter().position(|&s| s == lid)?;
        sides.rotate_left(i);
        // A triangle terminates one bevel at the stationary
        // corner. A quadrilateral separates two bevels.
        let (w, cuts) = match *sides.as_slice() {
            [_, a, w, b] if a != b => (w, [Some(a), Some(b)]),
            [_, a, w] if ids.contains_key(&a) => (w, [Some(a), None]),
            [_, w, a] => (w, [Some(a), None]),
            _ => return None,
        };
        let wall_ends = boundary.get(&w)?;
        let wall_tops = prism.tops.get(&w)?;
        let (x, m) = local_plane(body.face(w)?)?;
        let q = corner((o, z), (x, m), (top, up))?;
        let mut shared = false;
        if cuts[1].is_none() && !f.uses().any(|u| (u.start().point() - q).length() <= zone) {
            return None;
        }
        for k in cuts.into_iter().flatten() {
            let (p, n) = local_plane(body.face(k)?)?;
            let d = distance(request, *ids.get(&k)?, p, n)?;
            let h = (q - p).dot(n);
            if !h.is_finite()
                || h <= zone
                || h - d > (eps * ((q - Point3::ORIGIN).length() + h)).min(zone / 128.)
            {
                return None;
            }
            let side = spans.get(&k)?;
            let (v, t) = local_plane(body.face(*side)?)?;
            // The intersection on the transverse plane must be
            // the actual shared corner, not an extension of either
            // wall beyond the finite prism.
            if *side != w && t.cross(m).length() > 1e-6 && (q - v).dot(t).abs() <= zone {
                let ends = boundary.get(side)?;
                shared |= wall_ends
                    .iter()
                    .zip(wall_tops)
                    .any(|(end, &top)| ends.contains(end) && (q - top).length() <= zone);
            }
        }
        if !shared {
            return None;
        }
        bridges.insert(id);
    }
    // Every re-entrant turn must belong to a proven end panel.
    // In particular, the base contour and the stationary uprights
    // must all turn outwards.
    for e in body.edges() {
        tick()?;
        if e.fins().len() != 2 {
            return None;
        }
        let count = e.fins().filter(|fin| exterior.contains(&fin.face)).count();
        if rims.contains(&e.id()) {
            if count != 1 {
                return None;
            }
            continue;
        }
        if count == 0 {
            continue;
        }
        if count != 2 || !straight(e) {
            return None;
        }
        if !e.fins().any(|fin| bridges.contains(&fin.face))
            && !matches!(
                scx_bodyq::convex_mid(body, e.id(), scx_num::math::EFF_ZERO_RAD),
                Ok(scx_bodyq::Convexity::Convex)
            )
        {
            return None;
        }
    }
    Some(bridges.into_iter().collect())
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
fn beveled_post(h: f64, cx: &mut Cx<'_>) -> (Brep, FaceId, Point3, Vec3, Point3) {
    use scx_num::{frame::Frame, units::Length};
    let frame = |x, y, z| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    let slab = scx_make::block(
        &frame(-11., -11.5, -h - 2.),
        [mm(22.), mm(23.), mm(2. * h + 4.)],
        cx,
    )
    .unwrap()
    .body;
    let post = scx_make::cylinder(&frame(-1., 1., -h), mm(11.), mm(2. * h), cx)
        .unwrap()
        .body;
    let stock = scx_boolean::boolean(&slab, &post, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let edge = stock
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let q = v.point();
                (q.y - 11.5).abs() < 1e-8 && q.x < -1.
            })
        })
        .unwrap();
    let corner = edge.start().point();
    let ask = scx_blend::BlendAsk {
        edges: vec![edge.id()],
        size: scx_blend::Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
        section: scx_surface::blend::Section::Chord,
    };
    let b = scx_blend::blend(&stock, &[ask], cx).unwrap().done.body;
    let (id, p, n) = b
        .faces()
        .find_map(|f| {
            let (p, n) = outward_plane(f)?;
            (n.x.abs() > 0.1 && n.y.abs() > 0.1).then_some((f.id(), p, n))
        })
        .unwrap();
    let q = Point3::new(corner.x, corner.y, p.z);
    (b, id, p, n, q)
}

#[test]
#[allow(clippy::unwrap_used)]
fn translated_bevel_closes_at_the_same_station() {
    use scx_brep::{Document, op::PlainCx};
    use scx_num::{frame::Frame, math::Affine, units::Length};
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, id, p, n, q) = beveled_post(8.5, cx);
    let travel = (q - p).dot(n);
    for shift in [Vec3::Y * 100., Vec3::X * 1000., Vec3::Y * 1000.] {
        let mut draft = b.edit();
        draft.transform(&Affine::translation(shift), &doc).unwrap();
        let moved = draft.finish(&doc).unwrap().0;
        for (past, expected) in [(-1e-8, false), (0., true), (1e-8, true)] {
            let frame = Frame::new(q + shift + n * past, n, Vec3::Z).unwrap();
            let with = [(id, Surface::Plane(scx_surface::Plane::new(frame)))];
            for ask in [
                Request::Supports(&with),
                Request::Motion(Motion::Offset(Length::from_mm(travel + past))),
            ] {
                let remove = all(&moved, &[id], ask, cx, &mut Budget::unlimited())
                    .unwrap()
                    .is_some();
                assert_eq!(remove, expected, "{shift:?} {past}");
            }
        }
    }
}

#[test]
#[allow(clippy::unwrap_used)]
fn a_tilted_target_must_clear_both_caps_of_a_cylinder() {
    use scx_brep::{Document, op::PlainCx};
    use scx_num::frame::Frame;
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, id, _, n, q) = beveled_post(1e9, cx);
    for sign in [-1., 1.] {
        for (tilt, past, expected) in [
            (0., 0., true),
            // The endpoint miss fits within the normal zone. Near
            // tangency that is not a bound on remaining rail length.
            (-9e-16, 0., false),
            (9e-16, 0., false),
            (9e-16, 2e-6, true),
            (-1.3e-14, 0., false),
            (1.3e-14, 0., false),
            (1.3e-14, 2e-5, true),
        ] {
            let frame = Frame::new(q + n * past, (n + Vec3::Z * tilt) * sign, Vec3::Z).unwrap();
            let with = [(id, Surface::Plane(scx_surface::Plane::new(frame)))];
            let remove = all(
                &b,
                &[id],
                Request::Supports(&with),
                cx,
                &mut Budget::unlimited(),
            )
            .unwrap()
            .is_some();
            assert_eq!(remove, expected, "{sign} {tilt} {past}");
        }
    }
}

/// A bevel 2e9 long from a round post to a flat end. Its own plane is turned by 1.3e-14, inside
/// what counts as parallel to the ridge: moved out by a little over sqrt 2 it passes the ridge at
/// the post and is 2.3e-5 short of it at the far end. An offset, a translation and the same plane
/// as a replacement must all see that, whichever corner the bevel's loop starts at.
///
/// This asks the decision alone. The whole move is refused at the real ridge too, by the gate on
/// the finished body: it does not take a flat face with an arc in a loop of this length.
#[test]
#[allow(clippy::unwrap_used)]
fn a_long_bevel_is_measured_at_both_ends_of_its_ridge() {
    use scx_brep::{Document, op::PlainCx};
    use scx_num::{frame::Frame, math::Affine, units::Length};
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let l = 2e9;
    let drop = 2f64.sqrt() * 1.3e-14 * l;
    let points = [
        (0., 0., 0.),
        (0., -10., 0.),
        (0., -10., 8.),
        (0., -8., 10.),
        (0., 0., 10.),
        (l, 0., 0.),
        (l, -10., 0.),
        (l, -10., 8. - drop),
        (l, -8. + drop, 10.),
        (l, 0., 10.),
    ]
    .map(|(x, y, z)| Point3::new(x, y, z));
    let mut loops = vec![vec![0, 1, 2, 3, 4], vec![9, 8, 7, 6, 5]];
    for i in 0..5 {
        let j = (i + 1) % 5;
        loops.push(vec![i, i + 5, j + 5, j]);
    }
    let bar = scx_make::polyhedron(&points, &loops, cx).unwrap().body;
    // It meets both walls at x = 12.
    let foot = Frame::new(Point3::new(0., -5., -5.), Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    let post = scx_make::cylinder(&foot, mm(13.), mm(20.), cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&bar, &post, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let (id, n) = b
        .faces()
        .find_map(|f| {
            let (_, n) = outward_plane(f)?;
            (n.y < -0.1 && n.z > 0.1).then_some((f.id(), n))
        })
        .unwrap();
    assert_eq!(b.face(id).unwrap().uses().count(), 4);
    assert!(n.x > 1.2e-14 && n.x < 1.4e-14, "{n:?}");
    let reach = 2f64.sqrt() + 1.3e-14 * l;
    for turn in 0..4 {
        let mut draft = b.edit();
        draft
            .edit_face(id, |r| r.loops[0].uses.rotate_left(turn))
            .unwrap();
        let b = draft.finish(&doc).unwrap().0;
        for (d, expected) in [(2f64.sqrt() + 3e-6, false), (reach + 1e-6, true)] {
            let shift = Affine::translation(n * d);
            let plane = b.face(id).unwrap().surface().transformed(&shift).unwrap().0;
            let with = [(id, plane)];
            for (route, ask) in [
                Request::Motion(Motion::Offset(mm(d))),
                Request::Motion(Motion::Translate(n * d)),
                Request::Supports(&with),
            ]
            .into_iter()
            .enumerate()
            {
                let remove = all(&b, &[id], ask, cx, &mut Budget::unlimited())
                    .unwrap()
                    .is_some();
                assert_eq!(remove, expected, "start {turn}, route {route}, {d}");
            }
        }
    }
}

/// A bevel along a cylinder's generator, against a flat rail that leans from the axis by 2e-14.
/// Near tangency over 2e9 the ridge moves round the circle by 0.008, far from its tangent, and
/// the tangent's answer depends on the end the walk starts at. That is given up from both ends.
/// With no lean, or away from tangency on a shorter run, the ridge is known at both caps.
#[test]
#[allow(clippy::unwrap_used)]
fn a_leaning_rail_is_followed_round_a_cylinder_only_where_its_tangent_holds() {
    use scx_brep::{Document, op::PlainCx};
    use scx_num::{frame::Frame, units::Length};
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    for (h, lean, plane, known) in [
        (2e9, 2e-14, 9.9999, false),
        (2e9, 0., 9.9999, true),
        (1e8, 2e-14, 6., true),
    ] {
        let mm = Length::from_mm;
        let b = scx_make::cylinder(&frame, mm(10.), mm(h), cx).unwrap().body;
        let wall = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let slack = b.resolution().zone().mm() * 1e-6;
        let caps = [
            (Point3::ORIGIN, -Vec3::Z),
            (Point3::new(0., 0., h), Vec3::Z),
        ];
        let rail = (Point3::new(-plane, 0., 0.), Vec3::new(1., 0., -lean));
        // The bevel y = 0.01, its generator stored from either cap.
        for start in [0., h] {
            let q = Point3::new(-(100f64 - 1e-4).sqrt(), 0.01, start);
            let met = axial_meeting(wall, q, Vec3::Y, rail, caps, slack);
            assert_eq!(met.is_some(), known, "{h} {lean} from {start}");
            for ((_, travel), z) in met.into_iter().flat_map(|m| m.ends).zip([0., h]) {
                let a = plane - lean * z;
                let want = ((10. - a) * (10. + a)).sqrt() - 0.01;
                assert!((travel - want).abs() < 2. * slack, "{travel} {want} at {z}");
            }
        }
    }
}

/// The same on an axis turned to (0.6, 0, 0.8), 2^31 long. A coordinate there is rounded by up to
/// 2^-23, which the circle magnifies 200 times. Read from the rounded cap point the ridge was
/// 1.2e-5 off, to either side by the sign of the quarter step. Both are given up from both ends.
/// The same rail on a run of 64 is known.
#[test]
#[allow(clippy::unwrap_used)]
fn a_rail_on_a_turned_cylinder_is_given_up_where_far_coordinates_round() {
    use scx_brep::{Document, op::PlainCx};
    use scx_num::{frame::Frame, units::Length};
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (axis, x) = (Vec3::new(0.6, 0., 0.8), Vec3::new(0.8, 0., -0.6));
    let frame = Frame::new(Point3::ORIGIN, axis, x).unwrap();
    let mm = Length::from_mm;
    let half = f64::EPSILON / 2.;
    let quarter = 1. / 16_777_216.;
    let far = 2_147_483_648.;
    let turned = Vec3::new(0.8 - half, 0., -0.6 - half);
    for (h, r, a, u, known) in [
        (far, 100_001.25, 1e5 - quarter, turned, false),
        (far, 100_001.25, 1e5 + quarter, turned, false),
        (64., 10., 6., turned, true),
    ] {
        let b = scx_make::cylinder(&frame, mm(r), mm(h), cx).unwrap().body;
        let wall = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let slack = b.resolution().zone().mm() * 1e-6;
        let caps = [(Point3::ORIGIN, -axis), (Point3::ORIGIN + axis * h, axis)];
        let rail = (Point3::ORIGIN - x * a, u);
        for start in [0., h] {
            let q = Point3::ORIGIN - x * (r * r - 1e-4).sqrt() + Vec3::Y * 0.01 + axis * start;
            let met = axial_meeting(wall, q, Vec3::Y, rail, caps, slack);
            assert_eq!(met.is_some(), known, "{h} {a} from {start}");
        }
    }
}

/// Caps at -2^32 and 2^88: from the far cap the near one is rounded to 0, and a target tilted by
/// 2^-47 along the ridge looked reached there while 2^-15 short. It is declined from both ends.
/// A target parallel to the ridge does not see the rounding, and one 2^-14 further out clears it.
#[test]
#[allow(clippy::unwrap_used)]
fn a_tilted_target_is_held_to_a_cap_that_a_far_start_rounds_away() {
    use scx_brep::{Document, op::PlainCx};
    use scx_num::{frame::Frame, units::Length};
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    // Only its side is asked for. The caps are given apart.
    let b = scx_make::cylinder(&frame, mm(10.), mm(64.), cx)
        .unwrap()
        .body;
    let wall = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap();
    let slack = b.resolution().zone().mm() * 1e-6;
    let near = 4_294_967_296.;
    let far = near * near * 16_777_216.;
    let tilt = 1. / (near * 32_768.);
    let point = |y, z| Point3::new(0., y, z);
    let caps = [(point(0., -near), -Vec3::Z), (point(0., far), Vec3::Z)];
    let rail = (Point3::new(-6., 0., 0.), Vec3::X);
    for start in [-near, far] {
        let q = Point3::new(-(100f64 - 1e-4).sqrt(), 0.01, start);
        let met = axial_meeting(wall, q, Vec3::Y, rail, caps, slack).unwrap();
        for (y, lean, known) in [
            (8., -tilt, false),
            (8., 0., true),
            (8. + 2. * near * tilt, -tilt, true),
        ] {
            let target = Some((point(y, 0.), Vec3::new(0., 1., lean)));
            let reached = met.reached(Vec3::Y, 8., target, slack);
            assert_eq!(reached, known, "{y} {lean} from {start}");
        }
    }
}
