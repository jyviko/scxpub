// Written for solidcorex. Apache-2.0.
//! Identify complete loss of a planar patch under parallel motion.
//! Each vertex follows its incident stationary line. Two consecutive
//! vertices meet when the length along their common edge reaches zero.
//! Only a whole patch reducing to a single ridge or apex is removed.
//! A corner lost from a larger surviving polygon is a different event.

use std::collections::BTreeSet;

use super::{Brep, Cx, FaceId, Motion, OffsetError, Request, Surface, Vec3};
use crate::thin::outward_plane;
use scx_brep::{Edge, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::interval::Ivl;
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

fn closes(
    b: &Brep,
    id: FaceId,
    ids: &BTreeSet<FaceId>,
    request: Request<'_>,
    index: usize,
    tick: &mut impl FnMut() -> Option<()>,
) -> Option<bool> {
    let f = b.face(id)?;
    let (p, n) = outward_plane(f)?;
    let target = super::rim::target(request, index, id, p, n)?;
    let travel = target.travel(f, p, n, tick)?;
    // The least the plane surely travels, and which way.
    let (d, way) = if travel.lo > 0. {
        (travel.lo, 1.)
    } else {
        (-travel.hi, -1.)
    };
    let zone = b.resolution().zone().mm();
    if !d.is_finite() || d <= zone || f.loops().len() != 1 {
        return None;
    }
    if let Some(m) = rail_meeting(b, id, ids, p, n) {
        return Some(m.reached(&target, p, n, way, zone));
    }
    let moves = n * way;
    let mut ring = Vec::new();
    let mut next_vertex = f64::INFINITY;
    for u in f.uses() {
        tick()?;
        let edge = u.edge();
        let other = edge.fins().find(|a| a.face != id)?.face;
        if !straight(edge)
            || edge.fins().len() != 2
            || ids.contains(&other)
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
        ring.push((v.point(), r / speed));
    }
    let mut first = f64::INFINITY;
    for (&(a, x), &(b, y)) in ring.iter().zip(ring.iter().cycle().skip(1)) {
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
    for (q, v) in ring {
        tick()?;
        if d < first && v.length() * (first - d) > zone {
            return None;
        }
        let at = q + v * first;
        if ends
            .iter()
            .flatten()
            .all(|&end: &Point3| (at - end).length() > zone)
        {
            *ends.iter_mut().find(|x| x.is_none())? = Some(at);
        }
    }
    Some(true)
}

/// Face IDs and replacement supports are in the same order. Index
/// neighbours once, even when the selection contains many separate
/// patches. A resource limit must propagate through a geometric miss.
pub(super) fn all(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<bool, OffsetError> {
    if !matches!(
        request,
        Request::Motion(Motion::Translate(_) | Motion::Offset(_)) | Request::Supports(_)
    ) {
        return Ok(false);
    }
    let mut ids = BTreeSet::new();
    let mut tick = || {
        cx.stop.check().map_err(|_| OffsetError::Stopped)?;
        cx.scratch.note_charged(1);
        budget.charge(1).map_err(|_| OffsetError::Exhausted)
    };
    if faces.len() > 1 {
        for &id in faces {
            tick()?;
            ids.insert(id);
        }
    }
    for (index, &id) in faces.iter().enumerate() {
        tick()?;
        let mut status = Ok(());
        let closed = closes(body, id, &ids, request, index, &mut || {
            status = tick();
            status.as_ref().ok().copied()
        });
        status?;
        if closed != Some(true) {
            return Ok(false);
        }
    }
    Ok(!faces.is_empty())
}

/// A face a rail of the bevel lies on, as it is stored.
#[derive(Clone, Copy)]
enum Support {
    Plane(Point3, Vec3),
    /// About the axis through the point, of this radius.
    Round(Point3, Vec3, f64),
}

fn stored(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

impl Support {
    /// `(g, c)`: the step `v` from the point `off` from `p` that leads onto the support has
    /// `g . v = c`, and `g . v = c - |v|^2 / 2` on a round one, where it is square to the axis.
    fn step(self, p: Point3, off: Vec3) -> (Vec3<Ivl>, Ivl) {
        match self {
            Self::Plane(x, u) => {
                let h = super::rim::height((x, u), p, off);
                (stored(u), Ivl::new(-h.hi, -h.lo))
            }
            Self::Round(o, axis, r) => {
                let from = |e| super::rim::height((o, e), p, off);
                let from = Vec3::new(from(Vec3::X), from(Vec3::Y), from(Vec3::Z));
                let axis = stored(axis);
                let along = from.dot(axis) / axis.norm_squared();
                let out = from - axis.map(|a| a * along);
                let c = (Ivl::from(r).square() - out.norm_squared()) * Ivl::from(0.5);
                (out, c)
            }
        }
    }
}

/// The line two rails of a bevel meet on.
struct Meeting<'a> {
    /// A point of it from the bevel's own origin, and its direction, both rounded.
    on: Vec3,
    along: Vec3,
    /// What the line is: where these two meet. A section is square to `across`.
    supports: [Support; 2],
    across: Vec3,
    /// How far the bevel travels for each unit its slower rail does.
    rate: f64,
    /// The faces the bevel ends on.
    ends: [scx_brep::Face<'a>; 2],
}

impl Meeting<'_> {
    /// How far the line stands proud of the asked plane in the section through the point `off`
    /// from `p`, a rounded point of it. The step from there onto the two stored supports is
    /// enclosed with it, so what rounding lost in finding the point is not lost here.
    fn over(&self, target: &super::rim::Target, p: Point3, off: Vec3) -> Option<Ivl> {
        if !off.length().is_finite() {
            return None;
        }
        let [(g, a), (h, b)] = self.supports.map(|s| s.step(p, off));
        let across = stored(self.across);
        // The step is `(a h x across + b across x g) / det`.
        let (e, f) = (h.cross(across), across.cross(g));
        let det = g.dot(e);
        let (one, two) = (a / det, b / det);
        let reach = Ivl::from(one.mag()) * e.norm() + Ivl::from(two.mag()) * f.norm();
        let reach = reach.hi.max(1e-150);
        // A round support bends away by the step's own square. Where that adds less than the
        // step again, there is one within twice the length.
        let round = |s: &Support| matches!(s, Support::Round(..));
        let bend = if self.supports.iter().any(round) {
            let most = (Ivl::from(reach).square() * Ivl::from(2.) / det).mag();
            if (Ivl::from(most) * f.norm()).hi > reach {
                return None;
            }
            Ivl::new(-most, most)
        } else {
            Ivl::from(0.)
        };
        let out = target.out();
        let step = one * e.dot(out) + (two + bend) * f.dot(out);
        let over = target.under(p, off) + step;
        over.is_finite().then_some(over)
    }

    /// Whether the asked plane reaches the line everywhere between the bevel's two ends. The
    /// bevel and the plane may each lean along it within rounding, so nothing is read once for
    /// the whole line: the plane is held against the line itself at both ends.
    ///
    /// What rounding leaves open counts against the bevel's going, all of it. What may be left
    /// of the bevel is a length: half the zone along either rail, where it is too narrow to
    /// stay. A circular end can run arbitrarily fast near a tangency, so a millionth of the
    /// zone in travel bounds it as well.
    fn reached(
        &self,
        target: &super::rim::Target,
        p: Point3,
        n: Vec3,
        way: f64,
        zone: f64,
    ) -> bool {
        let past = |t: f64| {
            let q = self.on + self.along * t;
            // How far the bevel had to go here, and the most the plane can leave of it.
            let far = q.dot(n) * way;
            self.over(target, p, q).is_some_and(|over| {
                let left = if way > 0. { over.hi } else { -over.lo };
                far > zone && left <= (zone * 1e-6).min(zone * 0.5 * self.rate)
            })
        };
        self.ends.iter().all(|&end| {
            crossings(p + self.on, self.along, end).is_some_and(|ts| ts.into_iter().all(past))
        })
    }
}

/// Where the line through `o` along the unit vector `d` crosses the surface of `face`, on
/// either branch: the end of a rail is one of them.
fn crossings(o: Point3, d: Vec3, face: scx_brep::Face<'_>) -> Option<[f64; 2]> {
    let round = |to: Vec3, d: Vec3, r: f64| {
        let dd = d.dot(d);
        let mid = -to.dot(d) / dd;
        let off = to + d * mid;
        let half = ((r - off.length()) * (r + off.length()) / dd).sqrt();
        [mid - half, mid + half]
    };
    let ts = match face.surface() {
        Surface::Plane(q) => {
            let m = q.frame().z().as_vec();
            [(q.frame().origin() - o).dot(m) / d.dot(m); 2]
        }
        Surface::Sphere(s) => round(o - s.frame().origin(), d, s.radius().mm()),
        Surface::Cylinder(c) => {
            let axis = c.frame().z().as_vec();
            let flat = |v: Vec3| v - axis * v.dot(axis);
            round(flat(o - c.frame().origin()), flat(d), c.radius().mm())
        }
        _ => return None,
    };
    ts.iter().all(|t| t.is_finite()).then_some(ts)
}

/// A cylindrical or spherical end can give the bevel a curved boundary and curved
/// spokes. Its two planar rails still meet on a straight line. Intersect
/// the supports in a section normal to that line. The ordinary deletion
/// must then certify the finite ends on the trimmed neighbouring faces.
fn rail_meeting<'a>(
    b: &'a Brep,
    id: FaceId,
    ids: &BTreeSet<FaceId>,
    p: Point3,
    n: Vec3,
) -> Option<Meeting<'a>> {
    let f = b.face(id)?;
    let edges = f.loops().next()?.uses();
    if edges.len() != 4 {
        return None;
    }
    let mut rails = [None; 4];
    let mut sides = [None; 4];
    let mut curved = false;
    let mut generator = None;
    for (i, ((rail, side), u)) in rails.iter_mut().zip(&mut sides).zip(edges).enumerate() {
        let edge = u.edge();
        let other = edge.fins().find(|a| a.face != id)?.face;
        if edge.fins().len() != 2 || ids.contains(&other) {
            return None;
        }
        let face = b.face(other)?;
        *side = Some(face);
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
        sides.rotate_left(i);
        let [None, Some((_, a)), Some(opposite), Some((_, b))] = rails else {
            return None;
        };
        let ends = [sides[1]?, sides[3]?];
        return axial_meeting(wall, q, p, n, opposite, [a, b], ends);
    }
    let [a, b, c, d] = rails;
    let ((x, u), (y, v), ends) = match (a, b, c, d) {
        (Some(a), _, Some(c), _) => (a, c, [sides[1]?, sides[3]?]),
        (_, Some(b), _, Some(d)) => (b, d, [sides[0]?, sides[2]?]),
        _ => return None,
    };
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
    let (s, t) = ((x - p).dot(u), (y - p).dot(v));
    let on = (v.cross(along) * s + along.cross(u) * t) / vv;
    let along = along / vv.sqrt();
    Some(Meeting {
        on,
        along,
        supports: [Support::Plane(x, u), Support::Plane(y, v)],
        across: along,
        rate: n.cross(u).length().min(n.cross(v).length()),
        ends,
    })
}

/// A bevel running along the generator of a cylinder meets a plane
/// parallel to its axis. In a normal section the sharp corner is one
/// of two line-circle intersections. Keep the branch of the original
/// rail and require the moving normal between both support normals
/// throughout the sweep. The transverse caps stay fixed.
fn axial_meeting<'a>(
    wall: scx_brep::Face<'_>,
    q: Point3,
    p: Point3,
    n: Vec3,
    (x, u): (Point3, Vec3),
    square: [Vec3; 2],
    ends: [scx_brep::Face<'a>; 2],
) -> Option<Meeting<'a>> {
    use scx_brep::FaceSide;
    let Surface::Cylinder(c) = wall.surface() else {
        return None;
    };
    let axis = c.frame().z().as_vec();
    let origin = c.frame().origin();
    let eps = 128. * f64::EPSILON;
    if u.dot(axis).abs() > eps || square.iter().any(|e| e.cross(axis).length() > eps) {
        return None;
    }
    let solid = |side| wall.shell(side).region().is_solid();
    let sign = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => 1.,
        (true, false) => -1.,
        _ => return None,
    };
    let t = axis.cross(u);
    let at = (x - origin).dot(u);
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
    // The rail lies on both supports. The plane is parallel to the axis within rounding only,
    // and the line follows it.
    let along = u.cross(to);
    let along = along / along.length();
    let on = to - from + (q - p);
    Some(Meeting {
        on: on - along * on.dot(along),
        along,
        supports: [Support::Plane(x, u), Support::Round(origin, axis, r)],
        across: axis,
        rate: n.cross(u).length().min(n.cross(to).length() / r),
        ends,
    })
}
