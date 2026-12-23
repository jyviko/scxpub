// Written for solidcorex. Apache-2.0.
//! Which cuts of a trim or a sheet split are touches (PF6582): a tool that rests on the
//! target along a line, or dips past it and back by no more than their coincidence, does not
//! pass through it there, so the line parts nothing. Beyond the pin, whose `trim_sheet` and
//! `split_sheet` cut there (docs/12 `trim-cuts-at-a-touch`). [`split_faces`](crate::split_faces)
//! is an imprint and keeps every line.
//!
//! Each cut is judged against its own tool face alone, not the tool's nearest: another part
//! of the tool, however near, says nothing of it. The tool goes on past that face only over a
//! join the reading itself walks over, or one within the coincidence of the cut ([`Patch`]),
//! the faces turned to agree over it.
//!
//! 1. **Two walks.** From the cut, on either side, the target is walked straight away from it
//!    ([`walk`]), over the cuts of other parts of the tool, until a point stands farther from
//!    the patch than the coincidence. Its side of the tool is the side the target leaves on. A
//!    walk that comes to another cut of the same patch first has gone through a shallow piece
//!    and goes on: it came back. It passes from face to face only over the edge it comes to
//!    ([`come_to`]), bending with the target there, and ends at the target's rim: another part
//!    of the target past the rim, however near, is not where the target goes on.
//! 2. **Opposite sides**: the tool passes through, a cut. Where a walk went through shallow
//!    pieces, or ended at the rim, the cut the target changes side at is told by the side of
//!    the shallow piece beside it, read past rounding and accuracy: a crossing that ends
//!    within the coincidence is still a crossing.
//! 3. **One side**: a touch or a dip, dropped only where it is proved that nothing beside it
//!    goes past the coincidence on the other side ([`no_deeper`]): the target past the
//!    patch's surfaces, or the patch past the target's, boxes halved until each one's
//!    enclosed distance shows. The proof covers the pieces, not samples of them. Past a net
//!    the distance is read from the net itself ([`Beside`], row PF6666): the feet of a whole
//!    box are enclosed on it and their distance taken along its normals there. A point seen
//!    deeper makes it a crossing.
//!
//! A tool's open edge lying in the target has no other side and stays a cut (PF5167). What is
//! none of these is [`BooleanUnsupported::TouchDepth`], at the cut.
//!
//! The coincidence is [`coincident`](scx_num::units::coincident) of the document's resolution
//! and the two faces' accuracies, with the rounding of coordinates (docs/09 §3.1).

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::seam::plane_crossings_at;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, UvSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::tol::{coincidence_reach_3d, rounding_of_copies};
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported, NurbsSite};
use crate::geom::{Side, edge_foot, face_foot, surface_foot};
use crate::split_faces::{Cut, Sectioned};
use crate::trim::Joined;
use crate::trim_dropped::curve_box;

/// The most uv boxes one proof halves its faces into before the depth is left unproved.
const BOXES: usize = 4096;

/// The most doublings of a step across a cut: from the coincidence past any body's size.
const STEPS: usize = 40;

/// The even steps a walk is read again at, where its doubled ones passed over a cut.
const ACROSS: u32 = 24;

/// Where along a cut it is walked from: the first, and the others where that one shows no
/// side. Not the middle, which two crossing cuts of one tool may share.
const FROM: [f64; 3] = [0.45, 0.2, 0.7];

const fn defect() -> BooleanError {
    BooleanError::Defect(BooleanDefect::Build)
}

/// A sheet as distances from it are read: its faces turned to agree, and its joins.
struct Sheet<'a> {
    body: &'a Brep,
    side: Side,
    /// The sign each face's normal takes so that the normals agree across shared edges: two
    /// uses of one edge in one sense are of faces turned opposite ways.
    turned: BTreeMap<FaceId, f64>,
    /// Each face's joins: the edge and the face past it.
    joins: BTreeMap<FaceId, Vec<(EdgeId, FaceId)>>,
}

impl<'a> Sheet<'a> {
    fn new(body: &'a Brep, side: Side) -> Self {
        let mut joins: BTreeMap<FaceId, Vec<(EdgeId, FaceId)>> = BTreeMap::new();
        let mut agree: BTreeMap<(FaceId, FaceId), f64> = BTreeMap::new();
        for e in body.edges() {
            let mut fins = e.fins();
            let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
                continue;
            };
            if a.face == b.face {
                continue;
            }
            let way = if a.sense == b.sense { -1.0 } else { 1.0 };
            for (f, g) in [(a.face, b.face), (b.face, a.face)] {
                joins.entry(f).or_default().push((e.id(), g));
                agree.insert((f, g), way);
            }
        }
        let mut turned = BTreeMap::new();
        for f in body.faces() {
            if turned.contains_key(&f.id()) {
                continue;
            }
            turned.insert(f.id(), 1.0);
            let mut open = vec![f.id()];
            while let Some(g) = open.pop() {
                let own = turned.get(&g).copied().unwrap_or(1.0);
                for &(_, next) in joins.get(&g).into_iter().flatten() {
                    if let Entry::Vacant(free) = turned.entry(next) {
                        free.insert(own * agree.get(&(g, next)).copied().unwrap_or(1.0));
                        open.push(next);
                    }
                }
            }
        }
        Self {
            body,
            side,
            turned,
            joins,
        }
    }

    fn face(&self, f: FaceId) -> Result<Face<'a>, BooleanError> {
        self.body.face(f).ok_or_else(defect)
    }

    fn turn(&self, f: FaceId) -> f64 {
        self.turned.get(&f).copied().unwrap_or(1.0)
    }

    /// The signed distance of `p` from the face of `patch` nearest it among those its foot
    /// lies inside, and that foot; `None` where it lies inside none.
    fn height(
        &self,
        patch: &Patch,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(f64, Point3)>, BooleanError> {
        let mut best: Option<(f64, Point3)> = None;
        for &f in &patch.0 {
            stop.check()?;
            let face = self.face(f)?;
            let foot = face_foot(face, self.side, p, budget, stop)?;
            if foot.side != Some(UvSide::Inside)
                || best.is_some_and(|(h, _)| h.abs() <= foot.distance)
            {
                continue;
            }
            // No normal at the foot (a pole): it says no side.
            let Some(n) = face.surface().normal(foot.uv, [Approach::Above; 2]) else {
                continue;
            };
            let up = self.turn(f) * n.as_vec().dot(p - foot.point);
            best = Some((foot.distance.copysign(up), foot.point));
        }
        Ok(best)
    }

    /// Adds to `patch` the faces over its joins that come within `near` of `p`; whether any.
    fn widen(
        &self,
        patch: &mut Patch,
        p: Point3,
        near: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let mut more = Vec::new();
        for f in &patch.0 {
            for &(e, g) in self.joins.get(f).into_iter().flatten() {
                if patch.0.contains(&g) || more.contains(&g) {
                    continue;
                }
                let edge = self.body.edge(e).ok_or_else(defect)?;
                if near_edge(edge, self.side, p, near, budget, stop)? {
                    more.push(g);
                }
            }
        }
        let grew = !more.is_empty();
        patch.0.extend(more);
        Ok(grew)
    }
}

/// Whether `edge` comes within `near` of `p`.
fn near_edge(
    edge: Edge<'_>,
    side: Side,
    p: Point3,
    near: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    if edge
        .bounding_box()
        .is_some_and(|b| b.min_distance_to_point(p) > near)
    {
        return Ok(false);
    }
    Ok([edge.start().point(), edge.end().point()]
        .into_iter()
        .any(|v| v.distance(p) <= near)
        || edge_foot(edge, side, p, near, budget, stop)?.is_some_and(|f| f.distance <= near))
}

/// The faces of a sheet a cut is read against: the one it lies on, and those past the joins
/// its reading went over.
#[derive(Clone)]
struct Patch(BTreeSet<FaceId>);

/// A dot product of a direction with a point, enclosed.
fn dot(d: Vec3, p: Point3) -> Ivl {
    Ivl::from(d.x) * Ivl::from(p.x)
        + Ivl::from(d.y) * Ivl::from(p.y)
        + Ivl::from(d.z) * Ivl::from(p.z)
}

/// `v` at unit length, `None` without a length.
fn unit(v: Vec3) -> Option<Vec3> {
    let l = v.length();
    (l.is_finite() && l > 0.0).then(|| v * (1.0 / l))
}

/// How much `(a^2 + b^2 + c^2)^(1/2)` is past `a` for `a > 0`: at least 0 and at most
/// `(b^2 + c^2) / 2a`, second order in `b` and `c`.
fn past(a: Ivl, b: Ivl, c: Ivl) -> Option<Ivl> {
    if a.lo <= 0.0 {
        return None;
    }
    let over = (b.square() + c.square()) / (Ivl::from(2.0) * a);
    let out = Ivl::new(0.0, over.hi.max(0.0));
    out.is_finite().then_some(out)
}

/// `(a^2 + b^2 + c^2)^(1/2)` for `a > 0`, by [`past`].
fn norm(a: Ivl, b: Ivl, c: Ivl) -> Option<Ivl> {
    Some(a + past(a, b, c)?)
}

/// The frame about whose z axis a kind is turned, its `u` the angle.
fn turned_about(s: &Surface) -> Option<&Frame> {
    match s {
        Surface::Cylinder(c) => Some(c.frame()),
        Surface::Sphere(b) => Some(b.frame()),
        Surface::Cone(k) => Some(k.frame()),
        Surface::Torus(g) => Some(g.frame()),
        _ => None,
    }
}

/// How far the distance of a point of `s` over `uv` from `t` can change as the point is turned
/// about `s`'s axis, where both are turned about nearly one axis; `None` for other kinds.
///
/// A turn about `t`'s axis changes no distance from `t`. With `s`'s origin `e` off that axis,
/// the two directions `k` apart and the point `q` from `s`'s origin, the turns by one angle
/// about the two axes part the point by at most `2 e + 2 k q`: `e` is turned at most `2 e`
/// away, and the turns are conjugate by one that moves no unit vector farther than `k`.
fn off_axis(t: &Surface, s: &Surface, uv: Extent2d) -> Option<f64> {
    let (f, g) = (turned_about(t)?, turned_about(s)?);
    let (z, own) = (f.z().as_vec(), g.z().as_vec());
    let w = g.origin() - f.origin();
    let e = z.cross(w).length();
    let k = (z - own).length().min((z + own).length());
    let q = s.box_over(uv)?.max_distance_to_point(g.origin());
    // The cross product's and the difference's own rounding.
    let slack = 8.0 * f64::EPSILON * (w.length() + q);
    Some(2.0 * (e + k * q) + slack)
}

/// The signed distance from the analytic surface `t` of every point of `s` over `uv`, enclosed
/// (positive on the side [`outward`] points to). Each kind's distance is read along its own
/// direction at the box's middle, so the enclosure's width is second order in the box's size
/// across it, and nothing along a shared ruling. `None` for other kinds, and where the box
/// reaches `t`'s axis or centre, or a cone's far half.
///
/// The directions are rounded: how far they are from square to each other and from unit length
/// is enclosed and widens every reading, times the box's distance from `t`'s origin.
fn heights(t: &Surface, s: &Surface, uv: Extent2d) -> Option<Ivl> {
    let whole = || heights_over(t, s, uv);
    let Some(off) = off_axis(t, s, uv) else {
        return whole();
    };
    // About one axis every meridian of the box is alike: one stands for all.
    let m = 0.5 * (uv.min().x + uv.max().x);
    let one = Extent2d::from_bounds(m, uv.min().y, m, uv.max().y)?;
    let one = heights_over(t, s, one).map(|h| Ivl::new(h.lo - off, h.hi + off));
    match (one, whole()) {
        (Some(a), Some(b)) if a.hi - a.lo > b.hi - b.lo => Some(b),
        (Some(a), _) => Some(a),
        (None, b) => b,
    }
}

/// [`heights`] with each point of the box read for itself.
fn heights_over(t: &Surface, s: &Surface, uv: Extent2d) -> Option<Ivl> {
    let o = match t {
        Surface::Plane(p) => p.frame().origin(),
        Surface::Cylinder(c) => c.frame().origin(),
        Surface::Sphere(b) => b.frame().origin(),
        Surface::Cone(k) => k.frame().origin(),
        Surface::Torus(g) => g.frame().origin(),
        _ => return None,
    };
    let far = Ivl::from(s.box_over(uv)?.max_distance_to_point(o)).hi;
    // What the directions `d` are from orthonormal, times the farthest point: with `D` their
    // rows, `|D w|^2 - |w|^2 = w (D^T D - 1) w`, and that matrix's norm is at most the sum of
    // the products' errors, so a length read off them is off by no more than this.
    let skew = |d: &[Vec3]| {
        let mut off = 0.0;
        for (i, a) in d.iter().enumerate() {
            let own = dot(*a, Point3::ORIGIN + *a) - Ivl::from(1.0);
            off += own.mag();
            for b in d.iter().skip(i + 1) {
                off += dot(*a, Point3::ORIGIN + *b).mag();
            }
        }
        off * far
    };
    let at = |d: Vec3, o: Point3, w: f64| {
        let r = s.range_along(d, uv)? - dot(d, o);
        Some(Ivl::new(r.lo - w, r.hi + w))
    };
    let mid = s.point(Point2::new(
        0.5 * (uv.min().x + uv.max().x),
        0.5 * (uv.min().y + uv.max().y),
    ));
    let zero = Ivl::from(0.0);
    // About an axis: the unit radial at the middle, the one square to it, and their skew.
    let radial = |f: &Frame| {
        let z = f.z().as_vec();
        let w = mid - o;
        let e = unit(w - z * w.dot(z))?;
        let side = z.cross(e);
        Some((z, e, side, skew(&[z, e, side])))
    };
    match t {
        Surface::Plane(p) => {
            let n = p.frame().z().as_vec();
            at(n, o, skew(&[n]))
        }
        Surface::Cylinder(c) => {
            let (_, e, side, w) = radial(c.frame())?;
            Some(norm(at(e, o, w)?, at(side, o, w)?, zero)? - Ivl::from(c.radius().mm()))
        }
        Surface::Sphere(b) => {
            let e = unit(mid - o)?;
            let x = if e.x.abs() < 0.6 { Vec3::X } else { Vec3::Y };
            let p = unit(x - e * x.dot(e))?;
            let q = e.cross(p);
            let w = skew(&[e, p, q]);
            Some(norm(at(e, o, w)?, at(p, o, w)?, at(q, o, w)?)? - Ivl::from(b.radius().mm()))
        }
        Surface::Cone(k) => {
            // `cos a (rho - r - z tan a)`, `rho` the distance from the axis: a cone's
            // distance on either side of its near half, while that half has a radius there.
            let (z, e, side, w) = radial(k.frame())?;
            let slope = k.slope();
            let r = Ivl::from(k.radius().mm());
            if (r + Ivl::from(slope) * at(z, o, w)?).lo <= 0.0 {
                return None;
            }
            let cos = 1.0 / scx_num::fmath::hypot(slope, 1.0);
            let out = at(e, o, w)?;
            // The direction's own error is within the skew's: two products of rounded
            // factors no larger than one.
            let along = at(e * cos - z * (cos * slope), o, w)?;
            let more = past(out, at(side, o, w)?, zero)? * Ivl::from(cos);
            Some(along + more - Ivl::from(cos) * r)
        }
        Surface::Torus(g) => {
            let (z, e, side, w) = radial(g.frame())?;
            let (big, r) = (g.major().mm(), g.minor().mm());
            if r >= big {
                return None;
            }
            let c = o + e * big;
            let d = unit(mid - c)?;
            let (cs, sn) = (d.dot(e), d.dot(z));
            let across = z * cs - e * sn;
            let w = w + skew(&[d, across, side]);
            let out = at(e, o, w)?;
            let more = past(out, at(side, o, w)?, zero)?;
            let a = at(d, c, w)? + Ivl::from(cs) * more;
            let b = at(across, c, w)? - Ivl::from(sn) * more;
            Some(norm(a, b, zero)? - Ivl::from(r))
        }
        _ => None,
    }
}

/// Where a surface no closed form gives distances from (a NURBS or procedural one) is read
/// beside a box: the foot of the box's middle on it, and the frame there.
struct Beside<'a> {
    on: &'a Surface,
    foot: Point2,
    at: Point3,
    /// Two vectors whose products with the partials at the foot are 1 and 0: a step from the
    /// foot has the uv parts its products with them are, to first order.
    dual: [Vec3; 2],
    /// The unit normal, and the partials.
    normal: Vec3,
    along: [Vec3; 2],
    /// The signed distance of the box's middle, where its foot is square to the surface;
    /// `None` where the surface ends short of it.
    height: Option<f64>,
    /// The box's middle from the foot, along the normal there and square to it.
    up: f64,
    aside: f64,
}

impl<'a> Beside<'a> {
    /// The frame at the foot of `p` on the surface of `of`; `None` where the surface has no tangent plane.
    fn new(
        (of, side): (Face<'a>, Side),
        p: Point3,
        near: Option<Point2>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, BooleanError> {
        budget.charge(1)?;
        let on = of.surface();
        let foot = on
            .invert(p, near, None, budget, stop)
            .map_err(|e| {
                BooleanError::of_surface(e, side.operand(), of.id(), NurbsSite::SurfaceFoot)
            })?
            .into_foot();
        let jet = on.jet::<1>(foot.at, [Approach::Above; 2]);
        let (Some(su), Some(sv)) = (jet.get(1, 0), jet.get(0, 1)) else {
            return Ok(None);
        };
        let Some(n) = on.normal(foot.at, [Approach::Above; 2]) else {
            return Ok(None);
        };
        let normal = n.as_vec();
        let c = su.cross(sv);
        let area = c.length_squared();
        if !(area.is_finite() && area > 0.0) {
            return Ok(None);
        }
        let dual = [sv.cross(c) * (1.0 / area), c.cross(su) * (1.0 / area)];
        let w = p - foot.point;
        let up = normal.dot(w);
        let aside = (w - normal * up).length();
        // The foot's own rounding, and its search's gap.
        let square = aside <= 1e-6 * w.length() + 1e-9;
        Ok(Some(Self {
            on,
            foot: foot.at,
            at: foot.point,
            dual,
            normal,
            along: [su, sv],
            height: square.then_some(foot.distance.copysign(up)),
            up,
            aside,
        }))
    }

    /// The signed distance from the surface of every point of `s` over `uv`, enclosed
    /// (positive on its normal's side), `uv` holding the box's middle; `None` where it is not
    /// proved.
    ///
    /// Read along one direction `c`, the cross product of the two `dual`: a box `W` of the
    /// surface's uv is found such that for every point `p` of the box some `w` in `W` has
    /// `S(w) - p` square to both, so `p` stands off `S(w)` along `c` alone. That is Miranda's
    /// theorem: over `W`'s side at its least `u` the product of `S` with `dual[0]` is no more
    /// than the box's least, over the side at its greatest no less than its greatest, and the
    /// same for `v`. The distance is then at most the difference of the two along `c`, and its
    /// side is told while the surface's normal over `W` stays within a quarter turn of `c`.
    ///
    /// Where `W` is cut short by the surface's own end, what the products lack there is a step
    /// square to `c`, and widens the reading by its length.
    fn heights(&self, s: &Surface, uv: Extent2d) -> Option<Ivl> {
        let from = |d: Vec3, r: Ivl| r - dot(d, self.at);
        let [d0, d1] = self.dual;
        let want = [
            from(d0, s.range_along(d0, uv)?),
            from(d1, s.range_along(d1, uv)?),
        ];
        let domain = self.on.domain();
        // The box's image to first order, grown for the surface's bend: an eighth on each
        // side, and in a direction it has no size in, by its size in the other.
        let sizes = want.map(|w| w.hi - w.lo);
        let span = |k: usize| -> Option<(f64, f64)> {
            let (w, at, dom) = match k {
                0 => (want[0], self.foot.x, domain.u),
                _ => (want[1], self.foot.y, domain.v),
            };
            let length = [self.along[0].length(), self.along[1].length()];
            let other = sizes[1 - k] * length[1 - k] / length[k];
            let pad = 0.125 * sizes[k].max(0.25 * other) + 1e-9 * (1.0 + at.abs());
            let (lo, hi) = (at + w.lo - pad, at + w.hi + pad);
            Some(match dom {
                ParamDomain::Bounded(e) => (lo.max(e.min()), hi.min(e.max())),
                ParamDomain::AtLeast { from, .. } => (lo.max(from), hi),
                ParamDomain::AtMost { to, .. } => (lo, hi.min(to)),
                _ => (lo, hi),
            })
            .filter(|(lo, hi)| lo < hi)
        };
        let ((u0, u1), (v0, v1)) = (span(0)?, span(1)?);
        let whole = Extent2d::from_bounds(u0, v0, u1, v1)?;
        // How far short of the box's products the surface's stay at the sides.
        let short = |d: Vec3, w: Ivl, low: Extent2d, high: Extent2d| {
            let low = from(d, self.on.range_along(d, low)?).hi;
            let high = from(d, self.on.range_along(d, high)?).lo;
            let e = (low - w.lo).max(w.hi - high).max(0.0);
            (low <= high && e.is_finite()).then_some(e)
        };
        let e0 = short(
            d0,
            want[0],
            Extent2d::from_bounds(u0, v0, u0, v1)?,
            Extent2d::from_bounds(u1, v0, u1, v1)?,
        )?;
        let e1 = short(
            d1,
            want[1],
            Extent2d::from_bounds(u0, v0, u1, v0)?,
            Extent2d::from_bounds(u0, v1, u1, v1)?,
        )?;
        let (axis, half) = self.on.normal_cone_over(whole)?;
        let c = d0.cross(d1);
        let c = if c.dot(self.normal) < 0.0 {
            c * -1.0
        } else {
            c
        };
        let c = unit(c)?;
        if unit(axis)?.dot(c) <= scx_num::fmath::sin(half) + 1e-12 {
            return None;
        }
        let k = s.range_along(c, uv)? - self.on.range_along(c, whole)?;
        // A step `e0`, `e1` in the products is one of `e0 along[0] + e1 along[1]`, the pair
        // dual to `dual`; `c` is square to `dual` and to unit length to rounding.
        let aside = e0 * self.along[0].length() + e1 * self.along[1].length();
        let slack =
            (aside + 32.0 * f64::EPSILON * (k.mag() + self.at.to_vec().length())) * (1.0 + 1e-12);
        let out = Ivl::new(k.lo - slack, k.hi + slack);
        out.is_finite().then_some(out)
    }
}

/// The sign of the normal of the face `f` along the direction its [`heights`] grow in, read
/// at the middle of its uv box: a kind's normal keeps one side. [`Beside::heights`] grow along
/// the surface's own normal.
fn outward(f: Face<'_>) -> Option<f64> {
    let b = f.uv_box()?;
    let uv = Point2::new(0.5 * (b.min().x + b.max().x), 0.5 * (b.min().y + b.max().y));
    let n = f.surface().normal(uv, [Approach::Above; 2])?.as_vec();
    let p = f.surface().point(uv);
    let radial = |f: &Frame| {
        let (z, w) = (f.z().as_vec(), p - f.origin());
        w - z * w.dot(z)
    };
    let d = match f.surface() {
        Surface::Plane(p) => p.frame().z().as_vec(),
        Surface::Cylinder(c) => radial(c.frame()),
        Surface::Sphere(b) => p - b.frame().origin(),
        Surface::Cone(k) => radial(k.frame()),
        Surface::Torus(g) => p - (g.frame().origin() + unit(radial(g.frame()))? * g.major().mm()),
        Surface::Nurbs(_) | Surface::Procedural(_) => return Some(1.0),
        _ => return None,
    };
    let up = d.dot(n);
    (up != 0.0).then(|| up.signum())
}

/// `b` halved across `u`, or across `v`; `None` where floating point cannot.
fn halves(b: Extent2d, along_u: bool) -> Option<[Extent2d; 2]> {
    let (lo, hi) = (b.min(), b.max());
    if along_u {
        let m = 0.5 * (lo.x + hi.x);
        (m > lo.x && m < hi.x).then_some(())?;
        Some([
            Extent2d::from_bounds(lo.x, lo.y, m, hi.y)?,
            Extent2d::from_bounds(m, lo.y, hi.x, hi.y)?,
        ])
    } else {
        let m = 0.5 * (lo.y + hi.y);
        (m > lo.y && m < hi.y).then_some(())?;
        Some([
            Extent2d::from_bounds(lo.x, lo.y, hi.x, m)?,
            Extent2d::from_bounds(lo.x, m, hi.x, hi.y)?,
        ])
    }
}

/// What is proved of how far faces go past a surface.
#[derive(Clone, Copy, PartialEq)]
enum Bound {
    /// Nowhere past the reach.
    Holds,
    /// This point is past it.
    Past(Point3),
    /// Neither.
    Unproved,
}

/// Whether the box `b` of `face`'s surface holds no point of the face: its middle is outside,
/// and the face's boundary stays farther from the middle than the box does.
fn off_face(
    face: Face<'_>,
    b: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let mid = Point2::new(0.5 * (b.min().x + b.max().x), 0.5 * (b.min().y + b.max().y));
    if face.contains_uv(mid) != Some(UvSide::Outside) {
        return Ok(false);
    }
    let p = face.surface().point(mid);
    let Some(bx) = face.surface().box_over(b) else {
        return Ok(false);
    };
    let far = bx.max_distance_to_point(p);
    for u in face.uses() {
        let e: Edge<'_> = u.edge();
        if [e.start().point(), e.end().point()]
            .into_iter()
            .any(|v| v.distance(p) <= far)
            || edge_foot(e, Side::A, p, far, budget, stop)?.is_some_and(|f| f.distance <= far)
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether no point of `face` within `band` stands past `reach` from the surface of `from`'s
/// face on the side its
/// [`heights`] ([`Beside::heights`] for a net) have the sign `past`: its uv box halved until each part's do, a part past the
/// reach is seen at a point of the face, or the part is off the face or the band. A part is
/// halved the way its heights vary more.
fn bound(
    face: Face<'_>,
    from: (Face<'_>, Side),
    past: f64,
    reach: f64,
    band: &Extent3d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bound, BooleanError> {
    let Some(whole) = face.uv_box() else {
        return Ok(Bound::Unproved);
    };
    let s = face.surface();
    let t = from.0.surface();
    let closed = !matches!(t, Surface::Nurbs(_) | Surface::Procedural(_));
    // perf: past a net, one certified foot on it for each box (row PF6666: a flat net resting on
    // a tube's, refused in 2.1 G where the refusal unproved took 0.4 G)
    let mut near = None;
    let mut open = vec![whole];
    let mut seen = 0_usize;
    while let Some(b) = open.pop() {
        budget.charge(1)?;
        stop.check()?;
        seen += 1;
        if seen > BOXES {
            return Ok(Bound::Unproved);
        }
        let (lo, hi) = (b.min(), b.max());
        let mid = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
        let (mx, my) = (mid.x, mid.y);
        if s.box_over(b)
            .is_some_and(|x| x.min_distance_squared(band) > 0.0)
        {
            continue;
        }
        let beside = if closed {
            None
        } else {
            let Some(x) = Beside::new(from, s.point(mid), near, budget, stop)? else {
                return Ok(Bound::Unproved);
            };
            near = Some(x.foot);
            Some(x)
        };
        let read = |e: Extent2d| match &beside {
            None => heights(t, s, e),
            Some(x) => x.heights(s, e),
        };
        if read(b).is_some_and(|h| {
            if past > 0.0 {
                h.hi <= reach
            } else {
                h.lo >= -reach
            }
        }) {
            continue;
        }
        let over =
            |x0, y0, x1, y1| Extent2d::from_bounds(x0, y0, x1, y1).and_then(|e| heights(t, s, e));
        let at_mid = match &beside {
            None => over(mx, my, mx, my),
            Some(x) => x.height.map(Ivl::from),
        };
        let beyond = at_mid.is_some_and(|h| {
            if past > 0.0 {
                h.lo > reach
            } else {
                h.hi < -reach
            }
        });
        // Past `t`'s own end, where a step square to the normal widens the reading
        // ([`Beside::heights`]) past the reach: no part holding this point is ever proved, so
        // the search stops here and not at [`BOXES`].
        let ended = beside
            .as_ref()
            .is_some_and(|x| x.height.is_none() && past.signum() * x.up + x.aside > reach);
        if (beyond || ended) && face.contains_uv(mid) == Some(UvSide::Inside) {
            let p = s.point(mid);
            if band.min_distance_to_point(p) <= 0.0 {
                return Ok(if beyond {
                    Bound::Past(p)
                } else {
                    Bound::Unproved
                });
            }
        }
        if off_face(face, b, budget, stop)? {
            continue;
        }
        let width = |h: Option<Ivl>| h.map_or(f64::INFINITY, |h| h.hi - h.lo);
        let line = |x0, y0, x1, y1| Extent2d::from_bounds(x0, y0, x1, y1).and_then(&read);
        let (wu, wv) = (
            width(line(lo.x, my, hi.x, my)),
            width(line(mx, lo.y, mx, hi.y)),
        );
        // Neither read: the longer way in uv, of a net's own the longer across it.
        let along_u = if wu.is_finite() || wv.is_finite() {
            wu >= wv
        } else if closed {
            hi.x - lo.x >= hi.y - lo.y
        } else {
            let across = |a: Point2, b: Point2| s.point(a).distance(s.point(b));
            across(Point2::new(lo.x, my), Point2::new(hi.x, my))
                >= across(Point2::new(mx, lo.y), Point2::new(mx, hi.y))
        };
        let Some(parts) = halves(b, along_u).or_else(|| halves(b, !along_u)) else {
            return Ok(Bound::Unproved);
        };
        open.extend(parts);
    }
    Ok(Bound::Holds)
}

/// A cut in the target it is imprinted on.
struct Line<'a> {
    cut: &'a Cut,
    edge: Edge<'a>,
    /// The faces on its left and right; `None` where it has not one on each side.
    sides: Option<[FaceId; 2]>,
    /// The regions beside it.
    beside: Vec<usize>,
}

/// The target as its cuts part it.
struct Parted<'a> {
    sheet: Sheet<'a>,
    lines: Vec<Line<'a>>,
    /// Each face's region: faces joined over edges that are no cut.
    region: BTreeMap<FaceId, usize>,
    regions: usize,
}

impl Parted<'_> {
    /// Whether `l` lies on a face of `patch`.
    fn is_of(l: &Line<'_>, patch: &Patch) -> bool {
        patch.0.contains(&l.cut.tool_face) || l.cut.also.iter().any(|a| patch.0.contains(&a.1))
    }

    /// The regions as the cuts of `patch` alone part the target.
    fn by(&self, patch: &Patch) -> Joined {
        let mut out = Joined::new(self.regions);
        for l in &self.lines {
            if !Self::is_of(l, patch) {
                for w in l.beside.windows(2) {
                    if let [a, b] = *w {
                        out.join(a, b);
                    }
                }
            }
        }
        out
    }

    fn region(&self, f: FaceId) -> Result<usize, BooleanError> {
        self.region.get(&f).copied().ok_or_else(defect)
    }
}

/// Where a walk across a sheet stands after a step.
enum At {
    /// On the sheet, at this point of this face.
    On(FaceId, Point3),
    /// Too near an edge to say.
    Edge,
    /// Past the sheet's rim.
    Off,
    /// Past a place where the way on is not told.
    Lost,
}

/// A straight walk over a sheet: from `p` on the face `start`, on its edge with `behind`,
/// along `way`, in the plane through `p` square to `run`.
#[derive(Clone, Copy)]
struct Path {
    start: FaceId,
    behind: FaceId,
    p: Point3,
    way: Vec3,
    run: Vec3,
}

/// Where a walk leaves a face.
#[derive(Clone, Copy, PartialEq)]
enum Exit {
    /// Into this face, whose normal is turned by this sign against the last's.
    Join(FaceId, f64),
    /// Over a free edge.
    Rim,
    /// Over an edge of more than two faces.
    Many,
}

/// Where a walk leaves a face within a step.
enum Leaves {
    /// Nowhere.
    No,
    /// This far along, at this point, over this.
    At(f64, Point3, Exit),
    /// Not told: an edge's crossings are unproved, or two edges are left over at one place (a
    /// corner) that lead to different faces.
    Untold,
}

/// One face's part of a walk: from `p` along `way`, having come in from `behind`.
#[derive(Clone, Copy)]
struct Leg {
    face: FaceId,
    p: Point3,
    way: Vec3,
    behind: FaceId,
    /// The sign that makes `run x normal` point the way walked.
    turn: f64,
}

/// The unit direction a walk square to `run` has on `f` at `q`; `None` where `f` has no
/// normal there, or its tangent plane is square to `run`.
fn heading(
    f: Face<'_>,
    side: Side,
    q: Point3,
    run: Vec3,
    turn: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, BooleanError> {
    let (uv, _, _) = surface_foot(f, side, q, budget, stop)?;
    Ok(f.surface()
        .normal(uv, [Approach::Above; 2])
        .and_then(|n| unit(run.cross(n.as_vec()) * turn)))
}

/// Where the walk `leg` first leaves its face within `left`.
///
/// The step whose foot is a point `q` of an edge is the one square to the face's own heading
/// at `q`; a point the walk would come to only after turning past square to `way` is not
/// reached.
fn leaves(
    sheet: &Sheet<'_>,
    leg: &Leg,
    run: Vec3,
    left: f64,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Leaves, BooleanError> {
    let face = sheet.face(leg.face)?;
    let mut found: Vec<(f64, Point3, Exit)> = Vec::new();
    let mut unproved = f64::INFINITY;
    for u in face.uses() {
        stop.check()?;
        let e = u.edge();
        let mut fins = e.fins();
        let exit = match (fins.next(), fins.next(), fins.next()) {
            (Some(_), None, _) => Exit::Rim,
            // Both its sides are this face: a seam or a slit, walked over.
            (Some(a), Some(b), None) if a.face == b.face => continue,
            (Some(a), Some(b), None) => {
                let to = if a.face == leg.face { b.face } else { a.face };
                Exit::Join(to, if a.sense == b.sense { -1.0 } else { 1.0 })
            }
            _ => Exit::Many,
        };
        // A foot of a step is no farther from the start than twice the step.
        let far = e
            .bounding_box()
            .map_or(0.0, |b| b.min_distance_to_point(leg.p));
        if far > 2.0 * left {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        // perf: a curved edge is read by quarters, and only those the step can come to: a whole
        // circle's crossings cost more than the rest of a plain trim. Not halved evenly, where a
        // symmetric edge would meet the plane.
        let (lo, run_of) = (interval.min(), interval.max() - interval.min());
        let cuts: &[f64] = if matches!(curve, Curve::Line(_)) {
            &[0.0, 1.0]
        } else {
            &[0.0, 0.23, 0.51, 0.77, 1.0]
        };
        let mut at = Vec::new();
        for w in cuts.windows(2) {
            let &[a, b] = w else { continue };
            let end = if b < 1.0 {
                lo + b * run_of
            } else {
                interval.max()
            };
            let Some(part) = Extent1d::new(lo + a * run_of, end) else {
                continue;
            };
            if curve_box(curve, part, 0.0)
                .is_some_and(|x| x.min_distance_to_point(leg.p) > 2.0 * left)
            {
                continue;
            }
            budget.charge(1)?;
            match plane_crossings_at(curve, part, leg.p, run, |_| false) {
                Some(more) => at.extend(more),
                None => unproved = unproved.min(far),
            }
        }
        for (t, _) in at {
            let q = curve.point(t);
            // Where it came in.
            if matches!(exit, Exit::Join(f, _) if f == leg.behind) && q.distance(leg.p) <= reach {
                continue;
            }
            let Some(on) = heading(face, sheet.side, q, run, leg.turn, budget, stop)? else {
                unproved = unproved.min(far);
                continue;
            };
            let along = on.dot(leg.way);
            let step = (q - leg.p).dot(on) / along;
            if along > 0.0 && step >= 0.0 && step <= left {
                found.push((step, q, exit));
            }
        }
    }
    found.sort_by(|a, b| a.0.total_cmp(&b.0));
    let Some(&(step, q, exit)) = found.first() else {
        return Ok(if unproved <= 2.0 * left {
            Leaves::Untold
        } else {
            Leaves::No
        });
    };
    let told = unproved > 2.0 * step
        && found
            .iter()
            .take_while(|x| x.0 <= step + reach)
            .all(|x| x.2 == exit);
    Ok(if told {
        Leaves::At(step, q, exit)
    } else {
        Leaves::Untold
    })
}

/// The point of `sheet` the walk `path` comes to after `step`, by the faces it passes over:
/// from each face only over the edge the walk leaves it by, into the face past that edge,
/// where it goes on along that face. `over` takes the points it went over edges at.
fn come_to(
    sheet: &Sheet<'_>,
    path: &Path,
    step: f64,
    reach: f64,
    over: &mut Vec<Point3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<At, BooleanError> {
    over.clear();
    let Some(ahead) = heading(
        sheet.face(path.start)?,
        sheet.side,
        path.p,
        path.run,
        1.0,
        budget,
        stop,
    )?
    else {
        return Ok(At::Lost);
    };
    let mut leg = Leg {
        face: path.start,
        p: path.p,
        way: path.way,
        behind: path.behind,
        turn: ahead.dot(path.way).signum(),
    };
    let mut left = step;
    // More legs than the sheet has edges go round and round.
    for _ in 0..=sheet.body.edges().len() {
        let (gone, q, exit) = match leaves(sheet, &leg, path.run, left, reach, budget, stop)? {
            Leaves::Untold => return Ok(At::Lost),
            Leaves::No => {
                let q = leg.p + leg.way * left;
                let foot = face_foot(sheet.face(leg.face)?, sheet.side, q, budget, stop)?;
                return Ok(if foot.side == Some(UvSide::Inside) {
                    At::On(leg.face, foot.point)
                } else {
                    At::Edge
                });
            }
            Leaves::At(gone, q, exit) => (gone, q, exit),
        };
        let (face, turned) = match exit {
            Exit::Join(f, turned) => (f, turned),
            Exit::Rim => return Ok(At::Off),
            Exit::Many => return Ok(At::Lost),
        };
        let turn = leg.turn * turned;
        let next = sheet.face(face)?;
        let Some(way) = heading(next, sheet.side, q, path.run, turn, budget, stop)? else {
            return Ok(At::Lost);
        };
        over.push(q);
        left -= gone;
        leg = Leg {
            behind: leg.face,
            face,
            p: q,
            way,
            turn,
        };
    }
    Ok(At::Lost)
}

/// What one side of a cut shows.
struct Walked {
    /// The side of the tool the target leaves on, `None` where the walk ended at the rim, or
    /// past the tool's.
    side: Option<f64>,
    /// Whether no side was seen because the way on was not told.
    lost: bool,
    /// Where that was seen on the target, and the foot on the tool.
    at: Option<[Point3; 2]>,
    /// The shallow regions walked through, in order; empty where the side was seen in the
    /// piece beside the cut.
    shallow: Vec<usize>,
    /// The signed distance seen farthest from the tool in the piece beside the cut.
    beside: f64,
    /// How far the walk went, and by which points from where: those it went over joins at,
    /// and its end.
    step: f64,
    by: Vec<Vec3>,
    patch: Patch,
}

/// The target and the tool of a trim, and how near is one place.
struct Met<'a, 'b> {
    on: &'b Parted<'a>,
    tool: &'b Sheet<'a>,
    reach: f64,
}

/// The point `t` of the way along `edge`, its direction there, and that to its left on `f`.
fn across(
    edge: Edge<'_>,
    t: f64,
    f: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, [Vec3; 2])>, BooleanError> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let t = interval.min() + t * (interval.max() - interval.min());
    let p = curve.point(t);
    let Some(run) = curve.tangent_dir(t, Approach::Above) else {
        return Ok(None);
    };
    let (uv, _, _) = surface_foot(f, Side::A, p, budget, stop)?;
    Ok(f.surface()
        .normal(uv, [Approach::Above; 2])
        .map(|n| (p, [run.as_vec(), n.as_vec().cross(run.as_vec())])))
}

/// The target walked along `path` from a cut by the tool's face `by`.
fn walk(
    met: &Met<'_, '_>,
    by: FaceId,
    path: &Path,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Walked, BooleanError> {
    let mut patch = Patch(BTreeSet::from([by]));
    met.tool
        .widen(&mut patch, path.p, 2.0 * met.reach, budget, stop)?;
    let sheet = &met.on.sheet;
    let home = met.on.region(path.start)?;
    let mut out = Walked {
        side: None,
        lost: false,
        at: None,
        shallow: vec![home],
        beside: 0.0,
        step: met.reach,
        by: Vec::new(),
        patch: patch.clone(),
    };
    // The region a step comes to, and the signed distance there; the patch widened over the
    // tool's joins the step passed where it has no foot on it.
    let mut over: Vec<Point3> = Vec::new();
    let mut read = |patch: &mut Patch, by: &mut Vec<Vec3>, step: f64, budget: &mut Budget| {
        let at = come_to(sheet, path, step, met.reach, &mut over, budget, stop)?;
        let At::On(f, q) = at else {
            return Ok::<_, BooleanError>(Err(at));
        };
        // Straight on its first face, the walk's end is the step's; after that its foot.
        by.clear();
        by.extend(over.iter().map(|&x| x - path.p));
        by.push(if over.is_empty() {
            path.way * step
        } else {
            q - path.p
        });
        let mut h = met.tool.height(patch, q, budget, stop)?;
        while h.is_none() && met.tool.widen(patch, q, 2.0 * step, budget, stop)? {
            h = met.tool.height(patch, q, budget, stop)?;
        }
        Ok(Ok((met.on.region(f)?, q, h)))
    };
    let mut lost = false;
    let mut last = None;
    for _ in 0..STEPS {
        out.step *= 2.0;
        match read(&mut patch, &mut out.by, out.step, budget)? {
            Ok((r, q, h)) => {
                lost = false;
                let Some((h, foot)) = h else { continue };
                if h.abs() <= met.reach {
                    continue;
                }
                out.side = Some(h.signum());
                out.at = Some([q, foot]);
                last = Some(r);
                if r == home {
                    out.beside = h;
                }
                break;
            }
            // Too near an edge: a longer step tells.
            Err(At::Edge | At::On(..)) => lost = true,
            Err(At::Off) => {
                lost = false;
                break;
            }
            Err(At::Lost) => {
                lost = true;
                break;
            }
        }
    }
    let mut by = met.on.by(&patch);
    out.patch = patch.clone();
    if out.side.is_some() && out.beside != 0.0 {
        out.shallow.clear();
        return Ok(out);
    }
    // The doubled steps may have passed over cuts, and over the deepest of a dip: again, even.
    let far = out.step;
    let mut order: Vec<usize> = Vec::new();
    let mut came = Vec::new();
    for k in 1..ACROSS {
        let step = far * f64::from(k) / f64::from(ACROSS);
        let Ok((r, q, h)) = read(&mut patch, &mut came, step, budget)? else {
            continue;
        };
        let seen = r;
        let r = by.of(r);
        if order.last() != Some(&r) {
            order.push(r);
        }
        let Some((h, foot)) = h else { continue };
        if r == by.of(home) && h.abs() > out.beside.abs() {
            out.beside = h;
        }
        if h.abs() > met.reach {
            out.side = Some(h.signum());
            out.at = Some([q, foot]);
            last = Some(seen);
            out.by = came;
            out.step = step;
            break;
        }
    }
    out.lost = lost && out.side.is_none();
    let home = by.of(home);
    // The region the side was seen in is not one walked through.
    if let Some(last) = last {
        let last = by.of(last);
        if last == home {
            out.shallow.clear();
            return Ok(out);
        }
        if order.last() == Some(&last) {
            order.pop();
        }
    }
    if order.first() != Some(&home) {
        order.insert(0, home);
    }
    out.shallow = order;
    Ok(out)
}

/// For each of `made`'s cuts, the tool's faces that pass through the target there, none where
/// it is a touch (module docs);
/// `body` is the target with them imprinted and `edges` their edges in it.
///
/// perf: a few feet a cut on every trim and split, on the tool's own face alone; the proof's
/// boxes only beside a touch (PF6582).
///
/// # Errors
///
/// [`BooleanUnsupported::TouchDepth`]; the feet's errors, the budget's and the stop's.
pub(crate) fn crossing(
    body: &Brep,
    edges: &[EdgeId],
    made: &Sectioned<'_>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Vec<FaceId>>, BooleanError> {
    let all = |c: &Cut| -> Vec<FaceId> {
        core::iter::once(c.tool_face)
            .chain(c.also.iter().map(|a| a.1))
            .collect()
    };
    let Some(tool) = made.held.first().and_then(Option::as_ref) else {
        return Ok(made.cuts.iter().map(all).collect());
    };
    let tool = Sheet::new(tool.get(), Side::B);
    let stop = cx.stop;
    let size = [body, tool.body]
        .into_iter()
        .filter_map(Brep::bounding_box)
        .map(|b| b.max_distance_to_point(Point3::ORIGIN))
        .fold(0.0_f64, f64::max);
    let cut_edges: BTreeSet<EdgeId> = edges.iter().copied().collect();
    let region = crate::trim::regions(body, &cut_edges);
    let mut lines = Vec::with_capacity(made.cuts.len());
    for (cut, &e) in made.cuts.iter().zip(edges) {
        let edge = body.edge(e).ok_or_else(defect)?;
        let fins: Vec<(Sense, FaceId)> = edge.fins().map(|f| (f.sense, f.face)).collect();
        // A forward use has its face on the left.
        let sides = match *fins.as_slice() {
            [(Sense::Forward, a), (Sense::Reversed, b)]
            | [(Sense::Reversed, b), (Sense::Forward, a)] => Some([a, b]),
            _ => None,
        };
        lines.push(Line {
            cut,
            edge,
            sides,
            beside: fins
                .iter()
                .filter_map(|f| region.get(&f.1).copied())
                .collect(),
        });
    }
    let on = Parted {
        sheet: Sheet::new(body, Side::A),
        lines,
        regions: region.values().copied().max().map_or(0, |m| m + 1),
        region,
    };
    let mut keep = Vec::with_capacity(on.lines.len());
    // The shallow regions of the dips dropped, each with the patch that dipped.
    let mut gone: Vec<(BTreeSet<usize>, Patch)> = Vec::new();
    for l in &on.lines {
        let Some(sides) = l
            .sides
            .filter(|_| !l.cut.open && matches!(l.edge.shape(), EdgeShape::Curve { .. }))
        else {
            keep.push(all(l.cut));
            continue;
        };
        let mut through = Vec::new();
        // The faces already read as one patch with another's.
        let mut read: BTreeSet<FaceId> = BTreeSet::new();
        for by in all(l.cut) {
            if read.contains(&by) {
                continue;
            }
            let acc = |f: Face<'_>| f.accuracy().unwrap_or(Accuracy::ZERO);
            let (a, b) = (acc(on.sheet.face(sides[0])?), acc(tool.face(by)?));
            let met = Met {
                on: &on,
                tool: &tool,
                reach: coincidence_reach_3d(cx.doc.resolution(), a, b, size).mm(),
            };
            let noise = a.sum(b).mm() + rounding_of_copies(size).mm();
            match passes(&met, l, by, sides, noise, budget, stop)? {
                Passes::Through(patch) => {
                    through.extend(all(l.cut).into_iter().filter(|f| patch.0.contains(f)));
                    read.extend(patch.0);
                }
                Passes::Not(shallow, patch) => {
                    read.extend(patch.0.iter().copied());
                    if !shallow.is_empty() {
                        gone.push((shallow, patch));
                    }
                }
                Passes::Unproved => return Err(unproved(l)),
            }
        }
        keep.push(through);
    }
    // A dip is whole: none of its patch's cuts around it is a crossing.
    for (l, kept) in on.lines.iter().zip(&keep) {
        for (shallow, patch) in &gone {
            if !l.cut.open && kept.iter().any(|f| patch.0.contains(f)) {
                let mut by = on.by(patch);
                if l.beside.iter().any(|&r| shallow.contains(&by.of(r))) {
                    return Err(unproved(l));
                }
            }
        }
    }
    Ok(keep)
}

fn unproved(l: &Line<'_>) -> BooleanError {
    let t = l.cut.t.min() + 0.5 * (l.cut.t.max() - l.cut.t.min());
    BooleanError::Unsupported(BooleanUnsupported::TouchDepth {
        faces: [l.cut.face, l.cut.tool_face],
        at: l.cut.curve.point(t),
    })
}

/// Whether the tool passes through the target at a cut.
enum Passes {
    /// It does, by this patch.
    Through(Patch),
    /// It touches it, or dips past it over these regions and back.
    Not(BTreeSet<usize>, Patch),
    Unproved,
}

/// The module docs' three steps at the cut `l` by the tool's face `by`, `sides` the faces on
/// its left and right. `noise` is how far a distance is off by the faces' accuracies and
/// rounding.
fn passes(
    met: &Met<'_, '_>,
    l: &Line<'_>,
    by: FaceId,
    sides: [FaceId; 2],
    noise: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Passes, BooleanError> {
    let mut last = None;
    for t in FROM {
        let mut two = Vec::with_capacity(2);
        for (f, behind, way) in [(sides[0], sides[1], 1.0), (sides[1], sides[0], -1.0)] {
            let face = met.on.sheet.face(f)?;
            let Some((p, [run, left])) = across(l.edge, t, face, budget, stop)? else {
                return Ok(Passes::Unproved);
            };
            let path = Path {
                start: f,
                behind,
                p,
                way: left * way,
                run,
            };
            two.push(walk(met, by, &path, budget, stop)?);
        }
        let [a, b] = <[Walked; 2]>::try_from(two).map_err(|_| defect())?;
        let mut patch = a.patch.clone();
        patch.0.extend(b.patch.0.iter().copied());
        match (a.side, b.side) {
            (Some(x), Some(y)) if x == y => {
                match no_deeper(met, l, x, &patch, [&a, &b], budget, stop)? {
                    Depth::Within => {
                        let shallow = a.shallow.iter().chain(&b.shallow).copied().collect();
                        return Ok(Passes::Not(shallow, patch));
                    }
                    Depth::Deeper => return Ok(Passes::Through(patch)),
                    Depth::Unproved => {}
                }
            }
            (Some(_), Some(_)) if a.shallow.is_empty() && b.shallow.is_empty() => {
                return Ok(Passes::Through(patch));
            }
            _ => {}
        }
        // A walk that lost its way tells nothing of where the target ends.
        if !a.lost && !b.lost {
            last = Some((a, b, patch));
        }
    }
    let Some((a, b, patch)) = last else {
        return Ok(Passes::Unproved);
    };
    if a.side.is_some() && a.side == b.side {
        return Ok(Passes::Unproved);
    }
    // The target changes side somewhere over the shallow pieces, or they end at the rim: here
    // where the pieces beside the cut are on opposite sides.
    if a.shallow.len() > 1 || b.shallow.len() > 1 || a.beside.abs().min(b.beside.abs()) <= noise {
        return Ok(Passes::Unproved);
    }
    if a.beside.signum() != b.beside.signum() {
        return Ok(Passes::Through(patch));
    }
    let side = a.beside.signum();
    Ok(
        match no_deeper(met, l, side, &patch, [&a, &b], budget, stop)? {
            Depth::Within => Passes::Not(BTreeSet::new(), patch),
            Depth::Deeper | Depth::Unproved => Passes::Unproved,
        },
    )
}

/// How far the tool goes past the target beside a cut both of whose sides are on one side.
enum Depth {
    Within,
    Deeper,
    Unproved,
}

/// Whether no point of `faces` of `of` within `band` is past the reach from any of the
/// surfaces of `from`'s `by`, on the side away from `side`: each face against each surface, so
/// a fold is within only where nothing is past either of its faces' surfaces.
fn within(
    (of, faces): (&Sheet<'_>, &BTreeSet<FaceId>),
    (from, by): (&Sheet<'_>, &BTreeSet<FaceId>),
    side: f64,
    (reach, band): (f64, &Extent3d),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bound, BooleanError> {
    for &g in by {
        let t = from.face(g)?;
        let Some(out) = outward(t) else {
            return Ok(Bound::Unproved);
        };
        let past = -side * out * from.turn(g);
        for &f in faces {
            let got = bound(of.face(f)?, (t, from.side), past, reach, band, budget, stop)?;
            if got != Bound::Holds {
                return Ok(got);
            }
        }
    }
    Ok(Bound::Holds)
}

/// Whether the tool is proved to go no deeper than the reach past the target beside `l`, the
/// target on `side` of it: `patch` against the surfaces of the pieces the walks crossed, or
/// the pieces against the patch's, as far around as the walks went.
fn no_deeper(
    met: &Met<'_, '_>,
    l: &Line<'_>,
    side: f64,
    patch: &Patch,
    walks: [&Walked; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Depth, BooleanError> {
    let (sheet, tool) = (&met.on.sheet, met.tool);
    let mut by = met.on.by(patch);
    let shallow: BTreeSet<usize> = walks
        .iter()
        .flat_map(|w| &w.shallow)
        .map(|&r| by.of(r))
        .collect();
    let mut pieces: BTreeSet<FaceId> = l.sides.into_iter().flatten().collect();
    let own = l.edge.bounding_box().ok_or_else(defect)?;
    // A straight cut's strip is to the side walked, not both: the other side's crossings are
    // not its. A walk through shallow pieces is covered by their boxes.
    // (The box of a straight edge is grown by the zone and its record on each side.)
    let chord = l.edge.start().point().distance(l.edge.end().point());
    let straight = own.size().length() - chord <= 8.0 * met.reach;
    let mut band = own;
    for w in walks.iter().filter(|w| w.shallow.is_empty()) {
        if straight {
            for &by in &w.by {
                let there = Extent3d::from_corners(own.min() + by, own.max() + by);
                band = band.union(there.ok_or_else(defect)?);
            }
        } else {
            band = band.union(own.expanded(w.step).ok_or_else(defect)?);
        }
    }
    for (&f, &r) in &met.on.region {
        if shallow.contains(&by.of(r)) {
            pieces.insert(f);
            band = band.union(sheet.face(f)?.bounding_box().ok_or_else(defect)?);
        }
    }
    let band = band.expanded(2.0 * met.reach).ok_or_else(defect)?;
    // The side of the target the tool is on, where the target was seen past the reach from it.
    let all = Patch(pieces);
    let mut seen = Vec::with_capacity(2);
    for w in walks.iter().filter(|w| w.side == Some(side)) {
        if let Some([_, foot]) = w.at
            && let Some((h, _)) = sheet.height(&all, foot, budget, stop)?
        {
            seen.push(h.signum());
        }
    }
    let tool_side = seen
        .first()
        .copied()
        .filter(|s| seen.iter().all(|x| x == s));
    let near = (met.reach, &band);
    if let Some(s) = tool_side
        && within((tool, &patch.0), (sheet, &all.0), s, near, budget, stop)? == Bound::Holds
    {
        return Ok(Depth::Within);
    }
    match within((sheet, &all.0), (tool, &patch.0), side, near, budget, stop)? {
        // The two depths are one where the tool is one surface; a fold's tip stands deeper in
        // the target than the target is past either face.
        Bound::Holds => {
            let mut of = patch.0.iter().filter_map(|&f| tool.body.face(f));
            let first = of.next().map(Face::surface);
            Ok(if of.all(|f| Some(f.surface()) == first) {
                Depth::Within
            } else {
                Depth::Unproved
            })
        }
        // A point of a piece beside the cut, past the patch itself on the other side.
        Bound::Past(p) => {
            let past = tool
                .height(patch, p, budget, stop)?
                .is_some_and(|(h, _)| h.abs() > met.reach && h.signum() != side);
            let mut beside = false;
            for &f in &all.0 {
                let r = by.of(met.on.region(f)?);
                if !past || !l.beside.iter().any(|&b| by.of(b) == r) {
                    continue;
                }
                let foot = face_foot(sheet.face(f)?, Side::A, p, budget, stop)?;
                beside |= foot.side == Some(UvSide::Inside) && foot.distance <= met.reach;
            }
            Ok(if beside {
                Depth::Deeper
            } else {
                Depth::Unproved
            })
        }
        Bound::Unproved => Ok(Depth::Unproved),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]
    use super::*;
    use scx_num::fmath::{cos, sin};
    use scx_num::units::Length;
    use scx_surface::{Cone, Cylinder, Plane, Sphere, Torus};

    fn tools(f: Frame) -> [(&'static str, Surface, [f64; 2]); 5] {
        let (r, s) = (Length::from_mm(10.0), Sense::Forward);
        let small = Length::from_mm(3.0);
        // Each with the uv of a place on it.
        [
            ("plane", Surface::Plane(Plane::new(f)), [2.0, 3.0]),
            (
                "cylinder",
                Surface::Cylinder(Cylinder::new(f, r, s).unwrap()),
                [0.7, 3.0],
            ),
            (
                "sphere",
                Surface::Sphere(Sphere::new(f, r, s).unwrap()),
                [0.7, 0.4],
            ),
            (
                "cone",
                Surface::Cone(Cone::new(f, r, 0.4, s).unwrap()),
                [0.7, 3.0],
            ),
            (
                "torus",
                Surface::Torus(Torus::new(f, r, small, s).unwrap()),
                [0.7, 0.4],
            ),
        ]
    }

    /// The tangent plane of each kind of tool at a place, set `d` off it: the enclosed
    /// distances over a box about the place hold `d`, tight enough to tell a threshold a
    /// tenth to either side, and hold the closed-form distance of every point read, on an
    /// oblique axis and with the axis's origin far along it.
    #[test]
    fn heights_hold_each_kinds_distances() {
        let up = Vec3::new(0.3, -0.5, 0.8);
        let oblique = Frame::new(Point3::new(4.0, -7.0, 2.0), up, Vec3::X).unwrap();
        let far = Frame::new(
            Point3::ORIGIN + oblique.z().as_vec() * -1e5,
            oblique.z().as_vec(),
            Vec3::Y,
        )
        .unwrap();
        for (whence, f, along) in [("oblique", oblique, 0.0), ("far", far, 1e5)] {
            for (name, t, [u, mut v]) in tools(f) {
                if matches!(t, Surface::Cylinder(_)) {
                    v += along;
                } else if along > 0.0 {
                    continue;
                }
                let at = Point2::new(u, v);
                let n = t.normal(at, [Approach::Above; 2]).unwrap().as_vec();
                let p = t.point(at);
                for d in [0.0, 9e-6, 1.1e-5, -9e-6, -1.1e-5] {
                    let x = unit(n.cross(up)).unwrap();
                    let s = Surface::Plane(Plane::new(Frame::new(p + n * d, n, x).unwrap()));
                    let h = 1e-4;
                    let b = Extent2d::from_bounds(-h, -h, h, h).unwrap();
                    let got = heights(&t, &s, b).unwrap();
                    // The place itself is rounded.
                    assert!(
                        got.lo - 1e-10 <= d && d <= got.hi + 1e-10,
                        "{whence} {name} {d:e}: {got:?}"
                    );
                    assert!(got.hi - got.lo < 1e-6, "{whence} {name} {d:e}: {got:?}");
                    // A wide box: every point's own distance, read by the foot on the kind.
                    let wide = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
                    let got = heights(&t, &s, wide).unwrap();
                    for k in 0..64 {
                        let a = 0.1 * f64::from(k);
                        let q = s.point(Point2::new(cos(a), sin(3.0 * a)));
                        let foot = t
                            .invert(q, Some(at), None, &mut Budget::unlimited(), &Stop::new())
                            .unwrap()
                            .into_foot();
                        let m = t.normal(foot.at, [Approach::Above; 2]).unwrap().as_vec();
                        let own = foot.distance.copysign(m.dot(q - foot.point));
                        assert!(
                            own >= got.lo - 1e-9 && own <= got.hi + 1e-9,
                            "{whence} {name} {d:e}: {own} in {got:?}"
                        );
                    }
                }
            }
        }
    }

    /// No answer past what a kind's formula holds for: a box about the axis, the centre, or a
    /// cone's far half.
    #[test]
    fn heights_are_none_about_an_axis_or_past_an_apex() {
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let flat = |z: f64| {
            Surface::Plane(Plane::new(
                Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap(),
            ))
        };
        let about = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
        for (name, t, _) in tools(f) {
            assert_eq!(
                heights(&t, &flat(0.0), about).is_some(),
                name == "plane",
                "{name}"
            );
        }
        let [_, _, _, (_, cone, _), _] = tools(f);
        let beside = Extent2d::from_bounds(5.0, -0.1, 5.2, 0.1).unwrap();
        assert!(heights(&cone, &flat(0.0), beside).is_some());
        assert!(heights(&cone, &flat(-30.0), beside).is_none());
    }
}
