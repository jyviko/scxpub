// Written for solidcorex. Apache-2.0.
//! The one circle two balls cross in, and what of either ball is near the other without meeting it
//! (PF6889).
//!
//! Two balls of radius 5 sunk 1e-5 into each other cross in a circle of radius 7.1e-3, and inside it
//! neither stands past 1e-5 from the other. A seam or a pole there is no place of the shape: the
//! ball is smooth across it, and it is on the other ball only where the two balls meet, on that
//! circle. A seam within the reach of the other ball from one side of the circle to the other was read
//! as touching it in the middle and lying on it to both sides, which gave the lens an edge of four
//! fins, and a pole in the middle as a corner on it, which was refused.
//!
//! A plane cuts a ball in one circle as well, and a seam the circle passes by a little more than
//! the reach was read as touching the plane once, wherever it dips no deeper than the reach
//! (PF8530): the vertex then stood off the circle by more than the reach. The same goes for the
//! seams of a ring (PF8672), whose section with the plane is no circle. [`seam_at_plane`] asks
//! instead whether the circles `reach` to either side of the seam on the surface meet the plane.

use core::f64::consts::{PI, TAU};

use scx_bodyq::{Along, Sides};
use scx_brep::{Brep, Edge, Face, FaceSide};
use scx_curve::Circle;
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Plane, Sphere, Surface};

use crate::contact::bend_bound;

/// The scalar product, enclosed.
fn dot(p: Vec3<Ivl>, q: Vec3<Ivl>) -> Ivl {
    p.x * q.x + p.y * q.y + p.z * q.z
}

/// The length, enclosed.
fn length(p: Vec3<Ivl>) -> Ivl {
    (p.x.square() + p.y.square() + p.z.square()).sqrt()
}

/// The vector product, enclosed.
fn cross(p: Vec3<Ivl>, q: Vec3<Ivl>) -> Vec3<Ivl> {
    Vec3::new(
        p.y * q.z - p.z * q.y,
        p.z * q.x - p.x * q.z,
        p.x * q.y - p.y * q.x,
    )
}

/// From `p` to `q`, both as stored, enclosed.
fn between(p: Point3, q: Point3) -> Vec3<Ivl> {
    q.map(Ivl::from) - p.map(Ivl::from)
}

/// The circle two balls cross in, enclosed: every length is read from the differences of the
/// stored centres, so where the pair stands adds nothing to its bounds.
pub(crate) struct Ring {
    /// The one ball's centre.
    from: Point3,
    /// From it to the other's, square to the circle.
    to: Vec3<Ivl>,
    /// How far apart the two centres are.
    apart: Ivl,
    /// How far along `to` the circle's centre is.
    along: Ivl,
    radius: Ivl,
}

impl Ring {
    /// The circle `k` and `s` cross in, where the pair's own section is that circle
    /// ([`scx_ssi::analytic::spheres_cross`], the one decision of what is a touch) and its radius
    /// is proved positive. `None` for a touch, which has no circle, for one ball, and for two
    /// that are apart.
    pub(crate) fn of(k: &Sphere, s: &Sphere, reach: f64, zone: f64) -> Option<Self> {
        if !scx_ssi::analytic::spheres_cross(k, s, reach, zone) {
            return None;
        }
        let from = k.frame().origin();
        let to = between(from, s.frame().origin());
        let (r, q, d) = (
            Ivl::from(k.radius().mm()),
            Ivl::from(s.radius().mm()),
            length(to),
        );
        // the lens and the two crescents: a circle only where each is proved wider than nothing
        let gaps = [r + q - d, d + q - r, d + r - q];
        if !(d.is_positive() && gaps.iter().all(|g| g.is_positive())) {
            return None;
        }
        let [lens, x, y] = gaps;
        let two = d * Ivl::from(2.0);
        Some(Self {
            from,
            to,
            apart: d,
            along: (d * d + (r - q) * (r + q)) / two,
            radius: (lens * x * y * (d + r + q)).sqrt() / two,
        })
    }

    /// Whether the first ball's surface runs into the other ball on the left of the circle at its
    /// point `p`, the circle run along `dir` and the surface seen from outside; `None` where the
    /// rounding of `p` leaves that open. Past the circle's plane towards the other's centre every
    /// point of the one is in the other, however shallow the lens, so no depth is asked.
    fn left_is_in(&self, p: Point3, dir: Vec3) -> Option<bool> {
        let (n, d) = (between(self.from, p), dir.map(Ivl::from));
        let left = Vec3::new(
            n.y * d.z - n.z * d.y,
            n.z * d.x - n.x * d.z,
            n.x * d.y - n.y * d.x,
        );
        let on = dot(left, self.to);
        (on.is_positive() || on.hi < 0.0).then(|| on.is_positive())
    }

    /// Whether `p` is proved farther than `reach` from the circle.
    pub(crate) fn clear_of(&self, p: Point3, reach: f64) -> bool {
        let w = between(self.from, p);
        let unit = self.to.map(|x| x / self.apart);
        let up = dot(w, unit);
        let square = length(w - unit.map(|x| x * up));
        let away = (up - self.along).square() + (square - self.radius).square();
        away.sqrt().lo > reach
    }

    /// Whether the circle is proved to run farther than `reach` past the plane of `c` on both
    /// sides, in its own plane.
    fn passes(&self, c: &Circle, reach: f64) -> bool {
        let n = c.frame().z().as_vec().map(Ivl::from);
        let t = self.to.map(|x| x / self.apart);
        let sin = length(cross(n, t));
        let centre = between(c.frame().origin(), self.from) + t.map(|x| x * self.along);
        (self.radius * sin).lo - dot(n, centre).mag() > reach
    }
}

/// The two parameters, in the turn about `near`, at which the circle `e` crosses the sphere `s`, the
/// shorter arc of `e` between them: the circle's plane cuts the ball in a disk, and the two circles
/// cross at two places farther apart than `reach`. The shorter arc is the one nearest the disk's
/// centre, inside the ball (a lens, or the larger ball's seam in a crescent), or the one farthest
/// from it, outside (the smaller ball's seam in a crescent). `None` where no such pair is proved.
fn short_arc(e: &Circle, s: &Sphere, near: f64, reach: f64) -> Option<[f64; 2]> {
    let (f, r, k) = (e.frame(), e.radius().mm(), s.radius().mm());
    let w = between(f.origin(), s.frame().origin());
    let n = f.z().as_vec().map(Ivl::from);
    let up = dot(n, w) / dot(n, n);
    let d = length(w - n.map(|x| x * up));
    if !d.is_positive() {
        return None;
    }
    let (ri, ki) = (Ivl::from(r), Ivl::from(k));
    // how far the chord is from the circle's centre, towards the disk's
    let chord = (dot(w, w) + ri * ri - ki * ki) / (d * Ivl::from(2.0));
    let half = ri * ri - chord * chord;
    let within = chord.is_positive();
    if !((within || chord.hi < 0.0) && half.is_positive()) || half.sqrt().lo * 2.0 <= reach {
        return None;
    }
    let to = s.frame().origin() - f.origin();
    let to = if within { to } else { to * -1.0 };
    let mid = fmath::atan2(
        to.dot(f.y().as_vec()) * e.sense().sign(),
        to.dot(f.x().as_vec()),
    );
    let span = fmath::atan2(half.sqrt().mid(), chord.mid().abs());
    lifted(mid, span, near, r, reach)
}

/// Where the seam `ed` of a ball of `body`, on the circle `c`, crosses the ball `s` about the
/// parameter `near` ([`short_arc`]). A seam has its ball on both sides, so it meets `s` where
/// the two balls' circle does ([`Ring`]). `None` for any other edge, and where that circle turns
/// back within `reach` of the seam's plane: the two run along each other there.
pub(crate) fn seam_dip(
    body: &Brep,
    ed: Edge<'_>,
    c: &Circle,
    s: &Sphere,
    near: f64,
    (reach, zone): (f64, f64),
) -> Option<[f64; 2]> {
    let Surface::Sphere(k) = seam_surface(body, ed)? else {
        return None;
    };
    if !Ring::of(k, s, reach, zone)?.passes(c, reach) {
        return None;
    }
    short_arc(c, s, near, reach)
}

/// How a seam of a ball or of a ring that comes near a plane stands to the plane's section of it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum SeamAtPlane {
    /// The section passes the seam by more than the reach: the seam's two crossings with the plane.
    Crosses([f64; 2]),
    /// The section stays farther than the reach from the seam, which meets the plane nowhere.
    Apart,
}

/// A circle over a plane: how high its centre stands, and how far it runs up and down from there.
type Heights = [Ivl; 2];

/// The two circles of the ball or the ring `k` beside its seam `c`, `reach` from it along the
/// surface on either side where the seam comes nearest the plane `p`: their heights over `p`.
/// A ball's are in planes along the seam's own; a ring's are those of its tube, turned about the
/// axis, or round the axis, turned on the tube, as the seam is. `None` where `c` is not proved to be such
/// a circle of `k` within `reach`, and for any other surface.
fn beside(k: &Surface, c: &Circle, p: &Plane, reach: f64) -> Option<[Heights; 2]> {
    let unit = |v: Vec3| {
        let v = v.map(Ivl::from);
        let long = length(v);
        long.is_positive().then(|| v.map(|x| x / long))
    };
    let n = unit(p.frame().z().as_vec())?;
    let (own, r) = (unit(c.frame().z().as_vec())?, Ivl::from(c.radius().mm()));
    let over = |q| dot(between(p.frame().origin(), q), n);
    let both = |at: &dyn Fn(Ivl) -> Option<Heights>, x: Ivl| Some([at(-x)?, at(x)?]);
    // the cosine of a small turn, by its sine
    let cos = |sin: Ivl| {
        let left = Ivl::from(1.0) - sin.square();
        left.is_positive().then(|| left.sqrt())
    };
    let reach_of = Ivl::from(reach);
    match k {
        Surface::Sphere(k) => {
            let o = k.frame().origin();
            let level = dot(between(o, c.frame().origin()), own);
            let (up, along, out) = (over(o), dot(n, own), length(cross(n, own)));
            let whole = Ivl::from(k.radius().mm()).square();
            let at = |x: Ivl| {
                let level = level + x;
                let left = whole - level.square();
                left.is_positive()
                    .then(|| [up + level * along, left.sqrt() * out])
            };
            both(&at, reach_of)
        }
        Surface::Torus(k) => {
            let near = |x: Ivl| x.mag() <= reach;
            let (o, z) = (k.frame().origin(), unit(k.frame().z().as_vec())?);
            let (major, minor) = (Ivl::from(k.major().mm()), Ivl::from(k.minor().mm()));
            let from = between(o, c.frame().origin());
            let level = dot(from, z);
            let out = from - z.map(|x| x * level);
            let far = length(out);
            let (up, rise) = (over(o), dot(n, z));
            if near(far) && near(r * length(cross(own, z))) {
                // round the axis: the place on the tube, by the tube's own radius
                let wide = r - major;
                if !near((wide.square() + level.square()).sqrt() - minor) {
                    return None;
                }
                let (cv, sv, across) = (wide / minor, level / minor, length(cross(n, z)));
                let at = |sin: Ivl| {
                    let cos = cos(sin)?;
                    let (cv, sv) = (cv * cos - sv * sin, sv * cos + cv * sin);
                    Some([up + minor * sv * rise, (major + minor * cv) * across])
                };
                return both(&at, reach_of / minor);
            }
            if !far.is_positive() {
                return None;
            }
            // round the tube, about the direction `d` from the axis
            let d = out.map(|x| x / far);
            let square = [dot(own, z), dot(own, d)];
            if !(near(far - major)
                && near(level)
                && near(r - minor)
                && square.into_iter().all(|x| near(r * x)))
            {
                return None;
            }
            let (to, side) = (dot(n, d), dot(n, cross(z, d)));
            let steep = (to.square() + rise.square()).sqrt();
            let centre = up + major * to;
            if !steep.is_positive() || centre.mig() <= 0.0 {
                return None;
            }
            // how far from the axis the tube's circle comes nearest the plane
            let toward = if centre.is_positive() { -to } else { to };
            let arm = major + minor * toward / steep;
            if !arm.is_positive() {
                return None;
            }
            let at = |sin: Ivl| {
                let to = to * cos(sin)? + side * sin;
                Some([
                    up + major * to,
                    minor * (to.square() + rise.square()).sqrt(),
                ])
            };
            both(&at, reach_of / arm)
        }
        _ => None,
    }
}

/// Where a seam of the ball or the ring `k` ([`seam_surface`]), on the circle `c`, meets the plane
/// `p` about the parameter `near`. The surface goes on across its seam, so what lies between the
/// seam and the plane's section is a piece of it as wide as the section runs past the seam, not as
/// deep as the seam dips through the plane: only a piece no wider than `reach` is a touch. The
/// section passes the seam by more where both circles that far beside the seam ([`beside`]) still
/// meet the plane, and stops short of it by more where neither does.
///
/// The seam's curve is stored apart from the surface, off it by its accuracy, so where it meets the
/// plane is asked of `c` itself too ([`met_by`]) and the two have to agree: a circle a hair
/// inside the ball may miss a plane the ball's section passes the seam at. The faces may stand
/// off `k` and `p` by the distance beside each. `None` for a touch, and where either is not
/// proved.
pub(crate) fn seam_at_plane(
    (k, off): (&Surface, f64),
    c: &Circle,
    (p, gap): (&Plane, f64),
    near: f64,
    reach: f64,
) -> Option<SeamAtPlane> {
    // how far each of the two runs past the plane at its nearest, below 0 where it stops short
    let [x, y] = beside(k, c, p, reach)?.map(|[h, a]| a - h.square().sqrt());
    // The surface leaves the plane at a slope of `steep` across the seam. It bends by `bend` at
    // most, so it goes on to both sides for `steep^2 / 2 bend` at least, square to the plane: where
    // that is not over the reach the plane may only touch it here, and there is no section.
    let bend = bend_bound(k, c.frame().origin(), 0.0)?;
    let steep = Ivl::from((x - y).mig()) / (Ivl::from(reach) * Ivl::from(2.0));
    let room = steep.square()
        - Ivl::from(2.0 * bend) * (Ivl::from(reach) + Ivl::from(x.mag().max(y.mag())));
    let loose = off + gap;
    let (least, most) = (x.lo.min(y.lo), x.hi.max(y.hi));
    let meets = met_by(c, (p, gap), reach)?;
    if !room.is_positive() {
        return None;
    }
    if most < -loose && !meets {
        return Some(SeamAtPlane::Apart);
    }
    if least <= loose || !meets {
        return None;
    }
    // The heights of the seam's circle over the plane: `a + x cos t + y sin t`.
    let (f, n) = (c.frame(), p.frame().z().as_vec());
    let a = (f.origin() - p.frame().origin()).dot(n);
    let r = c.radius().mm();
    let (x, y) = (
        r * f.x().as_vec().dot(n),
        r * f.y().as_vec().dot(n) * c.sense().sign(),
    );
    let half = fmath::acos(a.abs() / fmath::hypot(x, y));
    // the shorter arc's middle: the circle's point farthest past the plane from its centre
    let to = if a > 0.0 { -1.0 } else { 1.0 };
    let mid = fmath::atan2(to * y, to * x);
    lifted(mid, half, near, r, reach).map(SeamAtPlane::Crosses)
}

/// The two places `half` either side of the angle `mid` on a circle of radius `r`, in the turn
/// about `near`. `None` where the parameters there are too coarse to put each place within `reach`
/// of where it is, or to tell the two apart (review 1275G): from about 1e9 on for `r` 11.
fn lifted(mid: f64, half: f64, near: f64, r: f64, reach: f64) -> Option<[f64; 2]> {
    let mid = near + (mid - near + PI).rem_euclid(TAU) - PI;
    let at = [mid - half, mid + half];
    // the sums' rounding, and a turn's own over the turns up to `near`
    let off = gamma(8) * (near.abs() + mid.abs() + TAU);
    (r * off <= reach && at[1] - at[0] > 2.0 * off).then_some(at)
}

/// Whether the circle `c`, as stored, meets the plane `p`, which may stand `gap` off: `true` at
/// two places proved farther apart than `reach`, `false` nowhere, `None` where neither is proved.
fn met_by(c: &Circle, (p, gap): (&Plane, f64), reach: f64) -> Option<bool> {
    let n = p.frame().z().as_vec().map(Ivl::from);
    let unit = length(n);
    if !unit.is_positive() {
        return None;
    }
    let (f, r) = (c.frame(), Ivl::from(c.radius().mm()));
    let along = |v: Vec3| dot(v.map(Ivl::from), n) / unit;
    // the centre's height, and how far the circle runs up and down from it
    let centre = dot(between(p.frame().origin(), f.origin()), n) / unit + Ivl::new(-gap, gap);
    let (x, y) = (r * along(f.x().as_vec()), r * along(f.y().as_vec()));
    let reached = (x.square() + y.square()).sqrt();
    if centre.mig() > reached.hi {
        return Some(false);
    }
    let left = reached.square() - centre.square();
    if !(left.is_positive() && reached.is_positive()) {
        return None;
    }
    // half the chord between the two places
    let half = r * left.sqrt() / reached;
    (half.lo * 2.0 > reach).then_some(true)
}

/// The surface `ed` is a seam of: the same one on both sides.
pub(crate) fn seam_surface<'b>(body: &'b Brep, ed: Edge<'b>) -> Option<&'b Surface> {
    let mut own = ed.fins().map(|fin| body.face(fin.face).map(Face::surface));
    match (own.next(), own.next(), own.next()) {
        (Some(Some(s)), Some(Some(t)), None) if s == t => Some(s),
        _ => None,
    }
}

/// The other body's region on each side of the ball's face `mine` along its section `along` with
/// the ball's face `theirs`, where the two balls cross in a circle ([`Ring`]); `None` for any other
/// pair. The crossing is the pair's own decision, so its depth is not asked again here:
/// [`scx_bodyq::sides_along`] asks it of the reach, which grows with the coordinates, and finds
/// no side on a lens the zone deep 10 m from the origin.
pub(crate) fn sides(
    mine: Face<'_>,
    theirs: Face<'_>,
    along: &Along<'_>,
    zone: f64,
) -> Option<Sides> {
    let (Surface::Sphere(k), Surface::Sphere(s)) = (mine.surface(), theirs.surface()) else {
        return None;
    };
    let ring = Ring::of(k, s, along.coincidence.mm(), zone)?;
    let t = along.span.mid();
    let dir = along.curve.tangent_dir(t, Approach::Above)?.as_vec();
    let out = ring.left_is_in(along.curve.point(t), dir)?;
    // seen from the face's front, which is the ball's inside where the surface is reversed
    let left_in = out == (k.sense() == Sense::Forward);
    let (within, beyond) = match s.sense() {
        Sense::Forward => (FaceSide::Back, FaceSide::Front),
        Sense::Reversed => (FaceSide::Front, FaceSide::Back),
    };
    let region = |side| theirs.shell(side).region().id();
    let (left, right) = if left_in {
        (within, beyond)
    } else {
        (beyond, within)
    };
    Some(Sides {
        left: region(left),
        right: region(right),
        clear: [true; 2],
    })
}

/// The parameter on `edge`, an edge along a circle, of the circle's own `t`; `None` where it is
/// off the edge. One no more than `slack` past an end is that end: a crossing at the edge's
/// vertex stays the edge's where its parameter comes out a rounding past it.
pub(crate) fn on_edge(t: f64, edge: Extent1d, slack: f64) -> Option<f64> {
    let turned = [t, t - TAU, t + TAU];
    let on = |slack| turned.into_iter().find(|&x| edge.contains_value(x, slack));
    on(0.0).or_else(|| on(slack).map(|x| x.clamp(edge.min(), edge.max())))
}

#[cfg(test)]
mod tests;
