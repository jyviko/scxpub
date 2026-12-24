// Written for solidcorex. Apache-2.0.
//! Identify complete loss of a planar patch under parallel motion.
//! Each vertex follows its incident stationary line. Two consecutive
//! vertices meet when the length along their common edge reaches zero.
//! Only a whole patch reducing to a single ridge or apex is removed.
//! A corner lost from a larger surviving polygon is a different event.

use std::collections::BTreeSet;

use super::{Brep, Cx, FaceId, Motion, OffsetError, Request, Surface, Vec3};
use crate::thin::outward_plane;
use scx_brep::op::{Closure, Mm, UsedUp};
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
) -> Option<(UsedUp, f64)> {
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
    let used = |at: Point3, met: Vec<FaceId>, after: f64| {
        let used = UsedUp {
            face: id,
            at: [at.x, at.y, at.z].map(Mm::new),
            met,
            asked: Some(Mm::new(d * way)),
        };
        (used, after.min(d))
    };
    if let Some((m, met)) = rail_meeting(b, id, ids, p, n) {
        let at = m.on.dot(n);
        // The middle of its corners, carried to where the rails meet: the edge between the
        // two is found from there.
        let mut middle = Vec3::ZERO;
        for u in f.uses() {
            middle += u.start().point().to_vec();
        }
        #[allow(clippy::cast_precision_loss)]
        let middle = middle / f.uses().count() as f64 + n * at;
        return m
            .reached(&target, p, n, way, zone)
            .then(|| used(middle.to_point(), met.to_vec(), at.abs()));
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
        ring.push((v.point(), r / speed, other));
    }
    let mut first = f64::INFINITY;
    for (&(a, x, _), &(b, y, _)) in ring.iter().zip(ring.iter().cycle().skip(1)) {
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
    for &(q, v, _) in &ring {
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
    let [Some(one), two] = ends else { return None };
    let Some(two) = two else {
        return Some(used(one, ring.iter().map(|r| r.2).collect(), first));
    };
    // Along a ridge the two faces meet whose edges run from one end of it to the other.
    let end = |(q, v, _): &(Point3, Vec3, FaceId)| (*q + *v * first - one).length() <= zone;
    let met = ring
        .iter()
        .zip(ring.iter().cycle().skip(1))
        .filter(|(a, b)| end(a) != end(b))
        .map(|(a, _)| a.2)
        .collect();
    Some(used(one + (two - one) * 0.5, met, first))
}

/// Face IDs and replacement supports are in the same order. Index
/// neighbours once, even when the selection contains many separate
/// patches. A resource limit must propagate through a geometric miss.
/// The events the patches close in, `None` where one of them does not.
pub(super) fn all(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Vec<Closure>>, OffsetError> {
    if !matches!(
        request,
        Request::Motion(Motion::Translate(_) | Motion::Offset(_)) | Request::Supports(_)
    ) {
        return Ok(None);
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
    let mut gone = Vec::with_capacity(faces.len());
    for (index, &id) in faces.iter().enumerate() {
        tick()?;
        let mut status = Ok(());
        let closed = closes(body, id, &ids, request, index, &mut || {
            status = tick();
            status.as_ref().ok().copied()
        });
        status?;
        let Some(closed) = closed else {
            return Ok(None);
        };
        gone.push(closed);
    }
    let zone = body.resolution().zone().mm();
    Ok((!gone.is_empty()).then(|| Closure::events(body, gone, zone)))
}

/// A face a rail of the bevel lies on, as it is stored.
#[derive(Clone, Copy, Debug)]
enum Support {
    Plane(Point3, Vec3),
    /// About the axis through the point, of this radius: below 0 for the wall of a hole, whose
    /// outward normal points to the axis.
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
    /// The faces the bevel ends on.
    ends: [scx_brep::Face<'a>; 2],
}

impl Meeting<'_> {
    /// How far the line stands proud of the asked plane in the section through the point `off`
    /// from `p`, a rounded point of it. The step from there onto the two stored supports is
    /// enclosed with it, so what rounding lost in finding the point is not lost here.
    ///
    /// With it, the most the line may stand proud while no more than `length` is left of either
    /// rail. The asked plane's own slope on each support gives that: its normal may differ from
    /// the old one by rounding, which on a shallow bevel can be most of the slope. `None` where
    /// it does not surely lie between the two supports as a bevel. The rails left run into the
    /// old bevel's side of the plane, `way` along the plane's normal.
    fn over(
        &self,
        target: &super::rim::Target,
        p: Point3,
        off: Vec3,
        length: f64,
        way: f64,
    ) -> Option<(Ivl, f64)> {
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
        let radius = match self.supports[1] {
            Support::Round(_, _, r) => Some(r),
            Support::Plane(..) => None,
        };
        let bend = if radius.is_some() {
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
        // The rails run along `f` and `e`. On a round support `e` turns with the step.
        let (e, outward, bent) = match radius {
            Some(r) => {
                let near = Ivl::new(-2. * reach, 2. * reach);
                let h = h.map(|x| x + near);
                // Over `length` the tangent turns by this much at most, always towards the axis,
                // so the slope loses no more. It loses nothing where that turn is surely steeper
                // against the plane: `s cos + w sin >= s` for a turn up to 1 and `w` no less.
                let size = Ivl::from(out.norm().hi);
                let turn = Ivl::from(length) / Ivl::from(r.abs());
                let loss = (turn * size).hi;
                let steeper = h.dot(out) / h.norm() * Ivl::from(way);
                let bent = if turn.hi <= 1. && steeper.lo >= loss {
                    0.
                } else {
                    loss
                };
                (h.cross(across), r.signum(), bent)
            }
            None => (e, 1., 0.),
        };
        let det = g.dot(e);
        let (on_two, on_one) = (e.dot(out), f.dot(out));
        if (on_two / det).lo <= 0. || (on_one / det * Ivl::from(outward)).lo <= 0. {
            return None;
        }
        let one = Ivl::from(on_one.mig()) / f.norm();
        let two = Ivl::from(on_two.mig()) / e.norm() - Ivl::from(bent);
        let most = (Ivl::from(one.lo.min(two.lo)) * Ivl::from(length)).lo;
        over.is_finite().then_some((over, most))
    }

    /// Whether the asked plane reaches the line everywhere between the bevel's two ends. The
    /// bevel and the plane may each lean along it within rounding, so nothing is read once for
    /// the whole line: the plane is held against the line itself at both ends.
    ///
    /// What rounding leaves open counts against the bevel's going, all of it. What may be left
    /// of the bevel is a length: half the zone along either rail, so no more than a zone from
    /// rail to rail. A circular end can run arbitrarily fast near a tangency, so a millionth of the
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
            self.over(target, p, q, zone * 0.5, way)
                .is_some_and(|(over, most)| {
                    let left = if way > 0. { over.hi } else { -over.lo };
                    far > zone && left <= most.min(zone * 1e-6)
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
/// With the line, the two faces that meet.
fn rail_meeting<'a>(
    b: &'a Brep,
    id: FaceId,
    ids: &BTreeSet<FaceId>,
    p: Point3,
    n: Vec3,
) -> Option<(Meeting<'a>, [FaceId; 2])> {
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
        let [round, one, across, two] = sides;
        let met = [round?.id(), across?.id()];
        let ends = [one?, two?];
        return Some((
            axial_meeting(wall, q, p, n, opposite, [a, b], ends)?,
            met,
        ));
    }
    let [a, b, c, d] = rails;
    let [fa, fb, fc, fd] = sides;
    let ((x, u), (y, v), met, ends) = match (a, b, c, d) {
        (Some(a), _, Some(c), _) => (a, c, [fa?, fc?], [fb?, fd?]),
        (_, Some(b), _, Some(d)) => (b, d, [fb?, fd?], [fa?, fc?]),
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
    let line = Meeting {
        on,
        along,
        supports: [Support::Plane(x, u), Support::Plane(y, v)],
        across: along,
        ends,
    };
    Some((line, met.map(|f| f.id())))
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
        supports: [
            Support::Plane(x, u),
            Support::Round(origin, axis, r * sign * c.sense().sign()),
        ],
        across: axis,
        ends,
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_brep::{Brep, Document, FaceId, op::PlainCx};
    use scx_num::{
        frame::Frame,
        units::Length,
        vector3d::{Point3, Vec3},
    };
    use scx_surface::{Plane, Surface};

    use super::super::{Request, rim};
    use super::{Meeting, Support};

    /// A pin about the z axis through y = 1000: its wall is a round end across the y axis, and a
    /// plane face of the block beside it a flat one.
    fn ends() -> [(Brep, FaceId); 2] {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let mm = Length::from_mm;
        let at = Frame::new(Point3::new(0., 1000., -5.), Vec3::Z, Vec3::X).unwrap();
        let pin = scx_make::cylinder(&at, mm(100.), mm(10.), cx).unwrap().body;
        let block = scx_make::block(&Frame::WORLD, [mm(20.); 3], cx)
            .unwrap()
            .body;
        let wall = pin
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        let flat = block
            .faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().y.abs() > 0.5)
            })
            .unwrap()
            .id();
        [(pin, wall), (block, flat)]
    }

    /// Whether the plane with normal `(-slope, 0, up)` that the y axis stands `short` proud of
    /// reaches that axis, for a bevel of slope `old` it stood `deep` proud of. Both lengths below
    /// 0: the bevel comes from the other side.
    fn reached(
        supports: [Support; 2],
        up: f64,
        [old, deep]: [f64; 2],
        [slope, short]: [f64; 2],
    ) -> bool {
        let ends = ends();
        let id = ends[0].1;
        let p = Point3::new(0., 0., -up * deep);
        let n = Vec3::new(-old, 0., up);
        let at = Point3::new(0., 0., -up * short);
        let asked = Frame::new(at, Vec3::new(-slope, 0., up), Vec3::Y).unwrap();
        let asked = [(id, Surface::Plane(Plane::new(asked)))];
        let target = rim::target(Request::Supports(&asked), 0, id, p, n).unwrap();
        let meeting = Meeting {
            on: Vec3::Z * (up * deep),
            along: Vec3::Y,
            supports,
            across: Vec3::Y,
            ends: ends.each_ref().map(|(b, id)| b.face(*id).unwrap()),
        };
        let zone = Document::default().resolution().zone().mm();
        meeting.reached(&target, p, n, deep.signum(), zone)
    }

    /// What is left of a bevel 2e9 wide is read by the slope of the plane asked for. The old
    /// one is over three times as steep, and by it one and a half zones of the top would count
    /// as half of one.
    #[test]
    fn what_is_left_of_a_rail_is_read_by_the_asked_slope() {
        let top = Support::Plane(Point3::ORIGIN, Vec3::Z);
        let side = Support::Plane(Point3::ORIGIN, Vec3::new(-0.6, 0., 0.8));
        for (old, asked, gone) in [
            (2e-14, [6e-15, 9e-20], false),
            (2e-14, [6e-15, 2e-20], true),
            (2e-14, [2e-14, 9e-20], true),
            (2e-14, [2e-14, 1.1e-19], false),
            // Turned past the top it is no bevel, however far it stands out.
            (1e-14, [-1e-15, 0.], false),
            (1e-14, [-1e-15, -1e-6], false),
        ] {
            let got = reached([side, top], 1., [old, 4e-5], asked);
            assert_eq!(got, gone, "{old:e} {asked:?}");
        }
    }

    /// The same on a round support of radius 10 whose tangent at the line is that top. Over half
    /// a zone it bends by up to half of the slope 1e-6. On a bar that shortens the rail for a
    /// bevel moving out and lengthens it for one moving in, in a hole the other way round.
    #[test]
    fn what_is_left_of_a_round_rail_is_read_by_the_way_it_bends() {
        let side = Support::Plane(Point3::ORIGIN, Vec3::new(-0.6, 0., 0.8));
        let bar = Support::Round(Point3::new(0., 0., -10.), Vec3::Y, 10.);
        let hole = Support::Round(Point3::new(0., 0., 10.), Vec3::Y, -10.);
        for (support, way, bends_on) in [
            (bar, 1., true),
            (bar, -1., false),
            (hole, 1., false),
            (hole, -1., true),
        ] {
            for (slope, short, gone) in [
                (1e-6, 2e-12, true),
                (1e-6, 4e-12, bends_on),
                (1e-6, 6e-12, false),
                (1e-6, 0., true),
                // Within half a zone the wall can bend past a plane this shallow.
                (1e-7, 0., bends_on),
            ] {
                let old = [slope, way * 4e-5];
                let got = reached([side, support], 1., old, [slope, way * short]);
                assert_eq!(got, gone, "{support:?} {way} {slope:e} {short:e}");
            }
        }
    }

    /// In a sharp wedge the asked plane can face against the round support, and then the same bar
    /// bends the other way against it.
    #[test]
    fn a_plane_facing_a_bar_turns_its_bend_round() {
        let side = Support::Plane(Point3::ORIGIN, Vec3::new(-1e-7, 0., -1.));
        let bar = Support::Round(Point3::new(0., 0., -10.), Vec3::Y, 10.);
        for (way, short, gone) in [
            (1., 2e-12, true),
            (1., 4e-12, false),
            (-1., 4e-12, true),
            (-1., 6e-12, false),
        ] {
            let old = [1e-6, way * 4e-5];
            let got = reached([side, bar], -1., old, [1e-6, way * short]);
            assert_eq!(got, gone, "{way} {short:e}");
        }
    }
}
