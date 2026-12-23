// Written for solidcorex. Apache-2.0.
//! A lower bound on the gap between two parts of surfaces of revolution about one axis,
//! from their profiles (research 74, §48f).
//!
//! The map `p -> (rho, z)` that sends a point to its distance from a line and its height
//! along it is 1-Lipschitz (`|d rho|` is at most the move across the line, `|d z|` the move
//! along it), so two points are at least as far apart as their images in the half-plane.
//! A cone or cylinder cell, a circle's piece, and a plane cell square to the axis each map
//! into a segment of that half-plane (a sphere into a circle about a point of the axis, a
//! torus cell into an arc of its tube's circle, a sphere cell about its own axis into the arc
//! between its circles), so the gap between two parts sharing an axis is at least the gap
//! between their profiles: exactly the gap when the nearest points form a whole circle, as for
//! a frustum standing off its countersink, where the parts' boxes and ranges close only as the
//! cells shrink. Parts on two axes that nearly agree are mapped onto one of them, less how far
//! the two maps differ over the part's box. A line's piece maps about any axis to within its
//! distance from the plane through the axis parallel to it of a segment (exactly onto it for a
//! seam generator), and a circle's piece also lies on the sphere about its centre through it,
//! which pairs it with parts on other axes.
//!
//! A plane cell that may reach past its face's boundary maps no farther in or out than the
//! face itself does: the reach of the face's boundary from the axis's foot bounds it (the
//! nearest only when the foot is off the face). Without this a cell straddling a round edge
//! the nearest points run along, the rim of a countersink's seat, would close only as cells
//! shrink along the edge.

use scx_brep::{Face, UseGeom, UvSide};
use scx_curve::arcs::Arcs;
use scx_curve::{Circle, Curve, Curve2};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::trig::Trig as _;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{
    Bound, Part, Piece, ROUND, axis_spread, exact, from_to, off_line, peaks, plane_lean, radii,
};

/// A torus's `v` round its tube, from the outer equator, and a sphere's from pole to pole.
const TUBE: Arcs = Arcs::turn(1.0);
const LATITUDE: Arcs = Arcs::half();

/// A point of the half-plane: distance from the axis, height along it.
type Rz = (f64, f64);

/// The profile of a part turned about an axis.
#[derive(Clone, Copy)]
enum Prof {
    /// A straight one, a point where its ends agree.
    Seg([Rz; 2]),
    /// A torus or sphere cell's: on the circle about `c` of radius `r`, the whole of it where
    /// `arc` is `None`.
    Arc { c: Rz, r: f64, arc: Option<Arc> },
}

/// A stretch of a circle: its ends and its middle, which every point of it is no farther from
/// than the ends are.
#[derive(Clone, Copy)]
struct Arc {
    ends: [Rz; 2],
    mid: Rz,
}

impl Arc {
    /// The stretch over the angles `a0..a1` of the circle about `c` of radius `r`, grown by the
    /// angles' rounding; `None`, the whole circle, where that goes all round it.
    ///
    /// Its middle is half way by the angle. A torus's and a sphere's `v` is not in step with the
    /// angle, so the surface's point at the middle of a cell's `v` is nearer one end, and points
    /// beside the other would be left out. Nor is it read from the surface's points: far from the
    /// origin they lie off the circle by the rounding of their coordinates, which near the point
    /// opposite the middle moves an end along the circle by its root.
    fn over(c: Rz, r: f64, [a0, a1]: [f64; 2]) -> Option<Self> {
        let half = 0.5 * (a1 - a0) + 16.0 * ROUND * (1.0 + a0.abs().max(a1.abs()));
        let mid = 0.5 * (a0 + a1);
        let at = |t: f64| (c.0 + r * fmath::cos(t), c.1 + r * fmath::sin(t));
        // (a NaN is no stretch)
        (half < core::f64::consts::PI && mid.is_finite()).then(|| Self {
            ends: [at(mid - half), at(mid + half)],
            mid: at(mid),
        })
    }

    /// Whether the circle's point `p` lies on the stretch, taken in when within `slack` of it.
    fn holds(&self, p: Rz, slack: f64) -> bool {
        let [a, _] = self.ends;
        point_gap(p, self.mid) <= point_gap(a, self.mid) + slack
    }
}

impl Prof {
    /// The profile about the same axis read the other way (`sigma` `-1`) from a point `off`
    /// along it.
    fn moved(self, sigma: f64, off: f64) -> Self {
        let to = |(r, z): Rz| (r, sigma * z + off);
        match self {
            Self::Seg(s) => Self::Seg(s.map(to)),
            Self::Arc { c, r, arc } => Self::Arc {
                c: to(c),
                r,
                arc: arc.map(|a| Arc {
                    ends: a.ends.map(to),
                    mid: to(a.mid),
                }),
            },
        }
    }

    /// A lower bound on its distance from the segment `s`.
    fn seg_gap(self, s: [Rz; 2]) -> f64 {
        match self {
            Self::Seg(p) => seg_gap(p, s),
            Self::Arc { c, r, arc } => arc_seg_gap(c, r, arc, s),
        }
    }

    /// A lower bound on its distance from the profile `other`.
    fn gap(self, other: Self) -> f64 {
        match (self, other) {
            (p, Self::Seg(s)) | (Self::Seg(s), p) => p.seg_gap(s),
            (
                Self::Arc { c, r, arc },
                Self::Arc {
                    c: o,
                    r: t,
                    arc: on,
                },
            ) => arcs_gap((c, r, arc), (o, t, on)),
        }
    }

    /// The largest coordinate magnitude it reaches.
    fn mag(self) -> f64 {
        match self {
            Self::Seg(s) => seg_mag(s),
            Self::Arc { c, r, .. } => c.0.abs().max(c.1.abs()) + r,
        }
    }
}

/// The distance between two circles of one plane: apart, or one inside the other, else 0.
fn circles_gap(a: Rz, ra: f64, b: Rz, rb: f64) -> f64 {
    let d = point_gap(a, b);
    (d - ra - rb).max((ra - rb).abs() - d).max(0.0)
}

/// The distance between two points of the half-plane.
fn point_gap(p: Rz, q: Rz) -> f64 {
    norm(p.0 - q.0, p.1 - q.1)
}

/// The point of the circle about `c` of radius `r` on the ray from `c` toward `p`; `None` for
/// `p` at `c`.
fn onto_circle(p: Rz, c: Rz, r: f64) -> Option<Rz> {
    let d = point_gap(p, c);
    let k = r / d;
    (d > 0.0 && k.is_finite()).then_some((c.0 + (p.0 - c.0) * k, c.1 + (p.1 - c.1) * k))
}

/// The rounding of a point put on a circle whose coordinates reach `mag`.
fn slack(mag: f64) -> f64 {
    16.0 * ROUND * mag
}

/// The distance from `p` to the stretch `arc` of the circle about `c` of radius `r`: to the
/// circle where the nearest point of it is on the stretch, else to the nearer end.
fn arc_point_gap(p: Rz, c: Rz, r: f64, arc: Option<Arc>) -> f64 {
    let whole = (point_gap(p, c) - r).abs();
    let Some(a) = arc else { return whole };
    let near = slack(c.0.abs().max(c.1.abs()) + r + point_gap(p, c));
    if onto_circle(p, c, r).is_none_or(|q| a.holds(q, near)) {
        whole
    } else {
        point_gap(p, a.ends[0]).min(point_gap(p, a.ends[1]))
    }
}

/// The distance between the segment `s` and the stretch `arc` of the circle about `c` of radius
/// `r`. Where they do not meet the nearest points are an end of either and its nearest on the
/// other, or the foot of `c` on the segment and the circle's point past it. Every number taken
/// into the least but an end's is a distance between points of the two, so one taken in for a
/// point just past an end only lowers it.
fn arc_seg_gap(c: Rz, r: f64, arc: Option<Arc>, s: [Rz; 2]) -> f64 {
    let whole = circle_gap(s, c, r);
    let Some(a) = arc else { return whole };
    let near = slack(c.0.abs().max(c.1.abs()) + r + seg_mag(s));
    let mut least = s
        .iter()
        .map(|&p| arc_point_gap(p, c, r, arc))
        .chain(a.ends.iter().map(|&e| point_seg(e, s)))
        .fold(f64::INFINITY, f64::min);
    let [p, q] = s;
    let len = point_gap(p, q);
    if len > 0.0 {
        let u = ((q.0 - p.0) / len, (q.1 - p.1) / len);
        let at = (c.0 - p.0) * u.0 + (c.1 - p.1) * u.1;
        let on = |t: f64| (p.0 + u.0 * t, p.1 + u.1 * t);
        let inside = |t: f64| t >= -near && t <= len + near;
        let foot = on(at);
        if inside(at) && onto_circle(foot, c, r).is_none_or(|x| a.holds(x, near)) {
            least = least.min((point_gap(foot, c) - r).abs());
        }
        let h = point_gap(foot, c);
        if h < r {
            let half = ((r - h) * (r + h)).sqrt();
            for t in [at - half, at + half] {
                if inside(t) && a.holds(on(t), near) {
                    return 0.0;
                }
            }
        }
    }
    least.max(whole)
}

/// The distance between stretches of two circles, each its centre, radius and stretch, as
/// [`arc_seg_gap`]: 0 where they cross on both, else from an end, or between the points on the
/// line of the centres.
fn arcs_gap((c, r, arc): (Rz, f64, Option<Arc>), (o, t, on): (Rz, f64, Option<Arc>)) -> f64 {
    let whole = circles_gap(c, r, o, t);
    if arc.is_none() && on.is_none() {
        return whole;
    }
    let mag = c.0.abs().max(c.1.abs()) + o.0.abs().max(o.1.abs()) + r + t;
    let near = slack(mag);
    let ends = |a: Option<Arc>| a.into_iter().flat_map(|a| a.ends);
    let holds = |a: Option<Arc>, p: Rz| a.is_none_or(|a| a.holds(p, near));
    let mut least = ends(arc)
        .map(|e| arc_point_gap(e, o, t, on))
        .chain(ends(on).map(|e| arc_point_gap(e, c, r, arc)))
        .fold(f64::INFINITY, f64::min);
    let d = point_gap(c, o);
    // (about one centre, to rounding, the nearest points are an end's: two stretches that face
    // each other anywhere do so at an end of one)
    if d > near {
        let u = ((o.0 - c.0) / d, (o.1 - c.1) / d);
        let on_c = |k: f64| (c.0 + u.0 * r * k, c.1 + u.1 * r * k);
        let on_o = |k: f64| (o.0 + u.0 * t * k, o.1 + u.1 * t * k);
        for p in [on_c(1.0), on_c(-1.0)] {
            for q in [on_o(1.0), on_o(-1.0)] {
                if holds(arc, p) && holds(on, q) {
                    least = least.min(point_gap(p, q));
                }
            }
        }
        // where the circles cross: `at` along the line of the centres, `half` off it
        let at = 0.5 * (d + (r - t) * (r + t) / d);
        let half = ((r - at) * (r + at)).max(0.0).sqrt();
        if whole <= 0.0 {
            for k in [half, -half] {
                let p = (c.0 + u.0 * at - u.1 * k, c.1 + u.1 * at + u.0 * k);
                if holds(arc, p) && holds(on, p) {
                    return 0.0;
                }
            }
        }
    }
    // (no end and no point on the centres' line taken in: the whole circles' alone)
    if least.is_finite() {
        least.max(whole)
    } else {
        whole
    }
}

/// What a part maps to about an axis.
#[derive(Clone, Copy)]
enum Turn<'a> {
    /// A profile about the line through `o` along the unit `d`: a cone or cylinder cell's (along
    /// a generator), a torus cell's (an arc of its tube) or a circle's piece's (a point). `err`
    /// is how far the profile may lie from the stored numbers' own by the rounding of the sums
    /// it is computed from.
    Axial {
        o: Point3,
        d: Vec3,
        prof: Prof,
        err: f64,
    },
    /// A sphere cell or a circle's piece about centre `c` of radius `r`: about any axis, on the
    /// circle of radius `r` about the foot of `c`. A piece gives its circle's stretch `arc`,
    /// whose heights along the axis are the ends of an arc of that circle.
    Ball {
        c: Point3,
        r: f64,
        arc: Option<(&'a Circle, [f64; 2])>,
    },
    /// A plane cell: the plane's origin `o`, its unit axes `x`, `y` and normal `n`, and the
    /// cell's uv box (the plane is `o + u x + v y`); `rim` its face when the cell may reach
    /// past the face's boundary.
    Flat {
        o: Point3,
        x: Vec3,
        y: Vec3,
        n: Vec3,
        uv: Extent2d,
        rim: Option<Face<'a>>,
    },
    /// A line's piece between two points, each enclosed.
    Line([Point3<Ivl>; 2]),
}

/// The profiles of `part`: none for a node, a piece of a curve other than a line or a
/// circle, and a cell of another surface; two for a circle's piece (about its axis, and on
/// the sphere about its centre).
fn turns<'a>(part: &Part<'a>) -> [Option<Turn<'a>>; 2] {
    match part {
        Part::Piece(Piece {
            span: Some((Curve::Circle(k), t0, t1)),
            ..
        }) => {
            let (c, r) = (k.frame().origin(), k.radius().mm());
            [
                Some(Turn::Axial {
                    o: c,
                    d: k.frame().z().as_vec(),
                    prof: Prof::Seg([(r, 0.0); 2]),
                    err: 0.0,
                }),
                Some(Turn::Ball {
                    c,
                    r,
                    arc: Some((k, [*t0, *t1])),
                }),
            ]
        }
        Part::Piece(Piece {
            span: Some((curve @ Curve::Line(_), t0, t1)),
            ..
        }) => [
            Some(Turn::Line(
                [*t0, *t1].map(|t| curve.point_over(Ivl::from(t))),
            )),
            None,
        ],
        _ => cell_turns(part),
    }
}

/// The profiles of a cell, none for a node, a piece and a cell of a surface other than a
/// plane, sphere, cylinder, cone (away from its apex) or torus: two for a sphere's, about its
/// centre whole and about its own axis the band between its circles.
fn cell_turns<'a>(part: &Part<'a>) -> [Option<Turn<'a>>; 2] {
    match part {
        Part::Node(_) | Part::Piece(_) => [None, None],
        Part::Cell(c) => {
            let s = c.face.surface();
            let (lo, hi) = (c.uv.min(), c.uv.max());
            // `v` runs along the axis, and against it on a face of reversed sense (a mirrored
            // ball's)
            let up = |f: &Frame, sense: Sense| f.z().as_vec() * sense.sign();
            let one = match s {
                // a point's `v` is its height along the axis, and its distance from the axis is
                // `r + slope v`
                Surface::Cylinder(k) => Some(Turn::Axial {
                    o: k.frame().origin(),
                    d: up(k.frame(), k.sense()),
                    prof: Prof::Seg([lo.y, hi.y].map(|v| (k.radius().mm(), v))),
                    err: 0.0,
                }),
                Surface::Cone(k) => {
                    // the generator is straight in the half-plane while it keeps to one side
                    // of the apex
                    let (r, slope) = (k.radius().mm(), k.slope());
                    let seg = [lo.y, hi.y].map(|v| (r + slope * v, v));
                    if seg.iter().any(|&(rho, _)| rho < 0.0) {
                        return [None, None];
                    }
                    // near the apex the sum cancels: its rounding goes by `r`, not by itself
                    let err = [lo.y, hi.y]
                        .map(|v| Ivl::from(r) + Ivl::from(slope) * Ivl::from(v))
                        .map(|rho| rho.hi - rho.lo);
                    Some(Turn::Axial {
                        o: k.frame().origin(),
                        d: up(k.frame(), k.sense()),
                        prof: Prof::Seg(seg),
                        err: err[0].max(err[1]),
                    })
                }
                Surface::Torus(k) => {
                    let (o, d) = (k.frame().origin(), up(k.frame(), k.sense()));
                    let (c, r) = ((k.major().mm(), 0.0), k.minor().mm());
                    let arc = Arc::over(c, r, [lo.y, hi.y].map(|v| TUBE.angle(v)));
                    Some(Turn::Axial {
                        o,
                        d,
                        prof: Prof::Arc { c, r, arc },
                        err: 0.0,
                    })
                }
                Surface::Sphere(k) => {
                    let (o, d) = (k.frame().origin(), up(k.frame(), k.sense()));
                    let r = k.radius().mm();
                    // (past a pole the sphere runs back over itself: the whole circle)
                    let over = [lo.y, hi.y].map(|v| LATITUDE.angle(v));
                    let top = core::f64::consts::FRAC_PI_2 + 16.0 * ROUND;
                    let arc = over
                        .iter()
                        .all(|a| a.abs() <= top)
                        .then(|| Arc::over((0.0, 0.0), r, over))
                        .flatten();
                    let c = (0.0, 0.0);
                    let prof = Prof::Arc { c, r, arc };
                    return [
                        Some(Turn::Ball { c: o, r, arc: None }),
                        Some(Turn::Axial {
                            o,
                            d,
                            prof,
                            err: 0.0,
                        }),
                    ];
                }
                Surface::Plane(k) => {
                    let f = k.frame();
                    Some(Turn::Flat {
                        o: f.origin(),
                        x: f.x().as_vec(),
                        y: f.y().as_vec(),
                        n: f.z().as_vec(),
                        uv: c.uv,
                        rim: (c.side != UvSide::Inside).then_some(c.face),
                    })
                }
                _ => None,
            };
            [one, None]
        }
    }
}

/// A lower bound on the gap between a point of `a` and one of `b` from their profiles
/// about a shared axis (see the module note), `ba` and `bb` their boxes;
/// `None` when the parts have no profiles that pair.
pub(super) fn profile_gap(
    a: &Part<'_>,
    ba: &Extent3d,
    b: &Part<'_>,
    bb: &Extent3d,
) -> Option<Bound> {
    let ta = turns(a);
    ta[0]?;
    let tb = turns(b);
    let mut best: Option<Bound> = None;
    for x in ta.into_iter().flatten() {
        for y in tb.into_iter().flatten() {
            if let Some(g) = pair_gap(x, ba, y, bb) {
                best = Some(best.map_or(g, |m| m.max(g)));
            }
        }
    }
    best
}

/// The gap between profile `x` of a part in box `bx` and `y` of one in `by`.
fn pair_gap(x: Turn<'_>, bx: &Extent3d, y: Turn<'_>, by: &Extent3d) -> Option<Bound> {
    // a plane read by its normal alone leaves out how far its own points lie off it
    let lean = lean(x) + lean(y);
    let by_normal = |g: Option<Bound>| g.map(|g| g.less(lean));
    match (x, y) {
        (Turn::Axial { .. }, Turn::Axial { .. }) => {
            let one = axial_gap(x, y, by);
            let other = axial_gap(y, x, bx);
            let shared = match (one, other) {
                (Some(p), Some(q)) => Some(p.max(q)),
                (p, q) => p.or(q),
            };
            max_of(shared, tube_gap(x, y))
        }
        (Turn::Axial { .. }, Turn::Ball { c, r, .. }) => max_of(
            axial_gap(x, y, by),
            max_of(tube_gap(x, y), arc_ball_gap(x, c, r)),
        ),
        (Turn::Ball { c, r, .. }, Turn::Axial { .. }) => max_of(
            axial_gap(y, x, bx),
            max_of(tube_gap(x, y), arc_ball_gap(y, c, r)),
        ),
        (Turn::Axial { .. }, Turn::Line(_)) => max_of(axial_gap(x, y, by), tube_gap(x, y)),
        (Turn::Line(_), Turn::Axial { .. }) => max_of(axial_gap(y, x, bx), tube_gap(x, y)),
        (Turn::Axial { .. }, Turn::Flat { o, n, .. }) => {
            max_of(axial_gap(x, y, by), by_normal(flat_tube_gap(x, o, n)))
        }
        (Turn::Flat { o, n, .. }, Turn::Axial { .. }) => {
            max_of(axial_gap(y, x, bx), by_normal(flat_tube_gap(y, o, n)))
        }
        (Turn::Flat { n: na, o: oa, .. }, Turn::Flat { n: nb, o: ob, .. }) => {
            by_normal(flat_gap(na, oa, nb, ob, by))
        }
        (Turn::Ball { c: ca, r: ra, .. }, Turn::Ball { c: cb, r: rb, .. }) => {
            // two points on spheres are at least the centres' distance less both radii
            // apart, and at least the radii's difference less it
            let (d, ra, rb) = (from_to(ca, cb).norm(), radii(ra), radii(rb));
            Some(
                Bound::of(d - ra - rb)
                    .max(Bound::of(ra - rb - d))
                    .max(Bound::of(rb - ra - d)),
            )
        }
        (Turn::Ball { c, r, .. }, Turn::Line(p)) | (Turn::Line(p), Turn::Ball { c, r, .. }) => {
            // outside the sphere, or inside it no nearer than the end farthest from its centre
            let [d0, d1] = p.map(|p| (p.to_vec() - exact(c.to_vec())).norm());
            let far = Ivl::new(d0.lo.max(d1.lo), d0.hi.max(d1.hi));
            max_of(tube_gap(x, y), Some(Bound::of(radii(r) - far)))
        }
        (
            Turn::Ball { c, r, .. },
            Turn::Flat {
                o,
                x,
                y,
                n,
                uv,
                rim,
            },
        )
        | (
            Turn::Flat {
                o,
                x,
                y,
                n,
                uv,
                rim,
            },
            Turn::Ball { c, r, .. },
        ) => {
            // a point of the plane `w` across from the centre's foot is `sqrt(w^2 + h^2)`
            // from the centre, `h` the centre's height over the plane
            let w = c - o;
            let (h, fu, fv) = (n.dot(w), x.dot(w), y.dot(w));
            let (near, far) = flat_span(uv, rim, Point2::new(fu, fv));
            let g = (norm(near, h) - r).max(r - norm(far, h));
            // over the face itself the ball's height is all of it, and known closer
            max_of(
                by_normal(flat_tube_gap(Turn::Ball { c, r, arc: None }, o, n)),
                Some(Bound::new(g, 16.0 * ROUND * (w.length() + r + far))),
            )
        }
        (Turn::Flat { o, n, .. }, Turn::Line(_)) => by_normal(flat_tube_gap(y, o, n)),
        (Turn::Line(_), Turn::Flat { o, n, .. }) => by_normal(flat_tube_gap(x, o, n)),
        (Turn::Line(_), Turn::Line(_)) => tube_gap(x, y),
    }
}

/// How far a plane cell's points may lie off the plane of its origin and normal
/// ([`plane_lean`]); nought for any other profile.
fn lean(t: Turn<'_>) -> f64 {
    match t {
        Turn::Flat { x, y, n, uv, .. } => plane_lean([x, y, n], &uv),
        _ => 0.0,
    }
}

/// The larger of two optional bounds.
fn max_of(p: Option<Bound>, q: Option<Bound>) -> Option<Bound> {
    match (p, q) {
        (Some(p), Some(q)) => Some(p.max(q)),
        (p, q) => p.or(q),
    }
}

/// A segment and a radius no point of a part is farther from it.
struct Tube {
    /// The segment's ends seen from a point, enclosed.
    ends: [Vec3<Ivl>; 2],
    r: Ivl,
}

/// The tube of a profile, its ends seen from `from`. An axial profile `(rho, z)` from
/// `(rho0, z0)` to `(rho1, z1)` is linear, so each of its points is over the axis between
/// heights `z0` and `z1` and at most the larger `rho` from it; a ball is its centre and radius,
/// a line's piece itself with none. `None` for a plane.
fn tube(t: Turn<'_>, from: Point3) -> Option<Tube> {
    match t {
        Turn::Axial {
            o,
            d,
            prof: Prof::Seg([(r0, z0), (r1, z1)]),
            err,
        } => Some(Tube {
            ends: [z0, z1].map(|z| from_to(from, o) + exact(d) * Ivl::from(z)),
            r: radii(r0.max(r1)) + Ivl::new(-err, err),
        }),
        Turn::Ball { c, r, .. } => Some(Tube {
            ends: [from_to(from, c); 2],
            r: radii(r),
        }),
        Turn::Line(p) => Some(Tube {
            ends: p.map(|p| p.to_vec() - exact(from.to_vec())),
            r: Ivl::from(0.0),
        }),
        Turn::Axial { .. } | Turn::Flat { .. } => None,
    }
}

/// A lower bound on the gap between a torus cell and a ball's part, about centre `c` of radius
/// `r`, wherever `c` stands: the map onto the half-plane takes a point `r` from `c` to one at most
/// `r` from `c`'s own image, and the cell onto its tube's circle, so where that disc is all
/// outside the circle, or all inside it, they are as far apart as the two. Exact for a ball of
/// another radius about a point of the tube's middle circle: the end of a hollow elbow. `None` for
/// other profiles.
fn arc_ball_gap(t: Turn<'_>, c: Point3, r: f64) -> Option<Bound> {
    let Turn::Axial {
        o,
        d,
        prof: Prof::Arc { c: q, r: tube, .. },
        ..
    } = t
    else {
        return None;
    };
    let at = norm(off_line(c, o, d) - q.0, d.dot(c - o) - q.1);
    let mag = (c - o).length() + q.0 + tube + r;
    let g = (at - tube - r).max(tube - at - r);
    Some(Bound::new(g, 16.0 * ROUND * mag))
}

/// A lower bound on the gap between two parts that each lie within a radius of a segment
/// ([`tube`]; PF2393, PF2425): the segments' distance less both radii. Along any direction two
/// segments are at least as far apart as their ends are, and along the line joining their
/// nearest points exactly so, so that line only has to be nearly right. Exact, to rounding, for
/// two parallel cylinders whose nearest points lie across both axes, and for a cylinder and a
/// straight edge beside it, where a part's box and range close only as the square of a cell's
/// size and the nearest points form a whole line.
fn tube_gap(x: Turn<'_>, y: Turn<'_>) -> Option<Bound> {
    let from = match x {
        Turn::Axial {
            o,
            d,
            prof: Prof::Seg([(_, z0), (_, z1)]),
            ..
        } => o + d * (0.5 * (z0 + z1)),
        Turn::Ball { c, .. } => c,
        Turn::Line([p, _]) => p.map(Ivl::mid),
        Turn::Axial { .. } | Turn::Flat { .. } => return None,
    };
    let (a, b) = (tube(x, from)?, tube(y, from)?);
    let mid = |e: [Vec3<Ivl>; 2]| e.map(|v| v.map(Ivl::mid).to_point());
    let (p, q) = nearest(mid(a.ends), mid(b.ends));
    let n = q - p;
    if !(n.length() > 0.0 && n.length().is_finite()) {
        return None;
    }
    let n = exact(n);
    let ([a0, a1], [b0, b1]) = (a.ends.map(|e| n.dot(e)), b.ends.map(|e| n.dot(e)));
    let most = Ivl::new(a0.lo.max(a1.lo), a0.hi.max(a1.hi));
    let least = Ivl::new(b0.lo.min(b1.lo), b0.hi.min(b1.hi));
    Some(Bound::of((least - most) / n.norm() - a.r - b.r))
}

/// A lower bound on the gap between a part and the points of the plane through `o` with unit
/// normal `n` (PF2425): a point of the part lies within its tube's radius of a segment
/// ([`tube`]), whose height over the plane is linear along it, so where both ends are on one
/// side the part is at least the nearer end's height less the radius from the plane. Exact, to
/// rounding, for a cylinder whose axis is parallel to the plane, the nearest points a whole
/// line: a hole beside a plate's side.
fn flat_tube_gap(t: Turn<'_>, o: Point3, n: Vec3) -> Option<Bound> {
    let t = tube(t, o)?;
    let n = exact(n);
    let [h0, h1] = t.ends.map(|e| n.dot(e));
    let near = if h0.lo > 0.0 && h1.lo > 0.0 {
        Ivl::new(h0.lo.min(h1.lo), h0.hi.min(h1.hi))
    } else if h0.hi < 0.0 && h1.hi < 0.0 {
        Ivl::new(-h0.hi.max(h1.hi), -h0.lo.max(h1.lo))
    } else {
        return None;
    };
    Some(Bound::of(near / n.norm() - t.r))
}

/// The gap from the profile `axial` (a [`Turn::Axial`]) to the part `other` in box `bx`,
/// seen about `axial`'s axis.
fn axial_gap(axial: Turn<'_>, other: Turn<'_>, bx: &Extent3d) -> Option<Bound> {
    let Turn::Axial { o, d, prof, err } = axial else {
        return None;
    };
    // the bound, and the lengths about the axis's origin it is worked out from
    let (g, mag) = match other {
        Turn::Axial {
            o: o2,
            d: d2,
            prof: other,
            ..
        } => {
            let sigma = sign(d.dot(d2))?;
            let tilt = (d - d2 * sigma).length();
            let w = o2 - o;
            let off = d.dot(w);
            let across = axis_spread(bx, o, d, o2, d2).hi;
            // along: `d . (q - o)` less `sigma d2 . (q - o2) + off` is `(d - sigma d2) . (q - o2)`
            let far = bx.max_distance_to_point(o2);
            (
                prof.gap(other.moved(sigma, off)) - across - tilt * far,
                w.length() + far + other.mag(),
            )
        }
        Turn::Ball { c, r, arc } => {
            // the sphere moved onto the axis by the distance from its centre to the axis
            let zc = d.dot(c - o);
            let ball = Prof::Arc {
                c: (0.0, zc),
                r,
                arc: arc.and_then(|(k, over)| band_of(k, over, d, zc)),
            };
            (prof.gap(ball) - off_line(c, o, d), (c - o).length() + r)
        }
        Turn::Flat {
            o: p,
            x,
            y,
            n,
            uv,
            rim,
        } => {
            let nd = n.dot(d);
            let sigma = sign(nd)?;
            if nd.abs() < 0.5 {
                return None;
            }
            let tilt = (d - n * sigma).length();
            // where the axis meets the plane, in its uv and along the axis
            let t = n.dot(p - o) / nd;
            let foot = (o - p) + d * t;
            let (fu, fv) = (foot.dot(x), foot.dot(y));
            let (near, far) = flat_span(uv, rim, Point2::new(fu, fv));
            // a point of the plane `w` from the foot is `w` across the plane's normal, which
            // is within `tilt` of the axis: from the axis `w` times at least `1 - tilt`, and
            // along the axis within `tilt w` of the foot's height
            let s2 = [((near * (1.0 - tilt)).max(0.0), t), (far, t)];
            (prof.seg_gap(s2) - tilt * far, (p - o).length() + far)
        }
        Turn::Line(ends) => {
            // the ends' middles, and how far the ends may be from them
            let [q0, q1] = ends.map(|p| p.map(Ivl::mid) - o);
            let off = ends
                .iter()
                .flat_map(|p| p.to_array())
                .map(|x| x.hi - x.lo)
                .fold(0.0, f64::max);
            let mag = q0.length().max(q1.length());
            let (z0, z1) = (d.dot(q0), d.dot(q1));
            let w = (q1 - q0).cross(d);
            let wl = w.length();
            let g = if wl <= 1e-9 * (q1 - q0).length() || !wl.is_finite() {
                // along the axis: its distance from the axis moves by at most how far it
                // moves across the axis, `wl`, from either end's
                let (r0, r1) = (q0.cross(d).length(), q1.cross(d).length());
                prof.seg_gap([(r0, z0), (r1, z1)]) - (r0 - r1).abs() - wl
            } else {
                // in the plane through the line along the axis's direction, `h` from the axis, a
                // point `s` across is within `h` of `|s|` from it, and `s` is linear on the
                // line: the profile is within `h` of the chord while `s` keeps its sign
                let nv = w * (1.0 / wl);
                // off a line nearly along the axis `w` is mostly rounding: square it again, and
                // take the farther end's `h`
                let nv = (nv - d * nv.dot(d)).normalized()?.as_vec();
                let h = nv.dot(q0).abs().max(nv.dot(q1).abs());
                let e = d.cross(nv);
                let (s0, s1) = (e.dot(q0), e.dot(q1));
                if s0 * s1 < 0.0 {
                    return None;
                }
                prof.seg_gap([(s0.abs(), z0), (s1.abs(), z1)]) - h
            };
            (g - 2.0 * off, mag)
        }
    };
    let err = match other {
        Turn::Axial { err: e, .. } => err + e,
        _ => err,
    };
    Some(Bound::new(g, err + 16.0 * ROUND * (mag + prof.mag())))
}

/// The arc of the circle about `(0, zc)` that the piece of circle `k` over the angles `over` maps
/// into about the axis along the unit `d` through its centre: the sphere's points between the
/// piece's least and greatest height over its centre, both rounded outward. `None`, the whole
/// circle, where they have no finite bound.
///
/// The heights are `a cos t + b sin t`, not those of the circle's points less its centre: a point
/// loses the last digits of its height to its coordinates, and near a pole of the sphere the
/// radius goes as the root of the height left (row PF6524: 3e-5 of radius at a height of 2^25).
fn band_of(k: &Circle, [t0, t1]: [f64; 2], d: Vec3, zc: f64) -> Option<Arc> {
    let (f, r) = (k.frame(), k.radius().mm());
    let part = |v: Vec3, by: f64| {
        let dot = Ivl::from(v.x) * Ivl::from(d.x)
            + Ivl::from(v.y) * Ivl::from(d.y)
            + Ivl::from(v.z) * Ivl::from(d.z);
        dot * Ivl::from(by)
    };
    let a = part(f.x().as_vec(), r);
    let b = part(f.y().as_vec(), r * k.sense().sign());
    let height = |t: f64| {
        let (s, c) = Ivl::from(t).sin_cos();
        a * c + b * s
    };
    let ends = height(t0).hull(height(t1));
    let amp = (a * a + b * b).sqrt().hi;
    if !(ends.is_finite() && amp.is_finite()) {
        return None;
    }
    let [top, bottom] = peaks([a.mid(), b.mid()], [t0, t1]);
    // (the frame's axes and `d` are unit to rounding)
    let pad = 4.0 * ROUND * r;
    let hi = (if top { amp } else { ends.hi } + pad).min(r);
    let lo = (if bottom { -amp } else { ends.lo } - pad).max(-r);
    let at = |z: f64| (((r - z) * (r + z)).max(0.0).sqrt(), zc + z);
    // the middle of the arc by its angle, which the two ends are as far from
    let turn = |z: f64| fmath::atan2(z, ((r - z) * (r + z)).max(0.0).sqrt());
    let mid = 0.5 * (turn(lo) + turn(hi));
    Some(Arc {
        ends: [at(lo), at(hi)],
        mid: (r * fmath::cos(mid), zc + r * fmath::sin(mid)),
    })
}

/// The least and greatest distance from the point `w` of a plane's uv to the points of the
/// plane cell over `uv` (the uv being the plane's own lengths), narrowed for a cell that
/// may reach past its face's boundary (`rim`) to the face's own reach from `w`.
fn flat_span(uv: Extent2d, rim: Option<Face<'_>>, w: Point2) -> (f64, f64) {
    let (lo, hi) = (uv.min(), uv.max());
    let near = norm(w.x - w.x.clamp(lo.x, hi.x), w.y - w.y.clamp(lo.y, hi.y));
    let far = norm(
        (w.x - lo.x).abs().max((w.x - hi.x).abs()),
        (w.y - lo.y).abs().max((w.y - hi.y).abs()),
    );
    let Some(face) = rim else {
        return (near, far);
    };
    let (floor, ceil) = face_reach(face, w);
    // a cell and its face that the bounds leave apart: keep the cell's own
    if floor > ceil {
        return (near, far);
    }
    (near.max(floor), far.min(ceil).max(near.max(floor)))
}

/// How near and how far the point `w` of a plane face's uv comes to the face, the uv being
/// the plane's own lengths. The farthest point of a bounded region is on its boundary; the
/// nearest is too when the face's boundary proves `w` outside it, else the least is 0. The
/// boundary is each use's pcurve within its recorded bound: a circle's exactly, a line's
/// segment exactly, another curve's by its box over its interval. `(0, inf)` when a use
/// gives no finite answer.
fn face_reach(face: Face<'_>, w: Point2) -> (f64, f64) {
    let off = face.contains_uv(w) == Some(UvSide::Outside);
    let (mut least, mut most) = (f64::INFINITY, 0.0_f64);
    for u in face.uses() {
        let (near, far) = match u.geom() {
            UseGeom::Point(p) => {
                let d = norm(w.x - p.x, w.y - p.y);
                (d, d)
            }
            UseGeom::Pcurve { curve, interval } => {
                let (t0, t1) = (interval.min(), interval.max());
                match curve {
                    Curve2::Circle(k) => {
                        let c = k.frame().origin();
                        let (d, r) = (norm(w.x - c.x, w.y - c.y), k.radius().mm());
                        ((d - r).abs(), d + r)
                    }
                    Curve2::Line(_) => {
                        let (a, b) = (curve.point(t0), curve.point(t1));
                        let near = point_seg((w.x, w.y), [(a.x, a.y), (b.x, b.y)]);
                        let far = norm(w.x - a.x, w.y - a.y).max(norm(w.x - b.x, w.y - b.y));
                        (near, far)
                    }
                    _ => {
                        let p = curve.point_over(Ivl::new(t0, t1));
                        let near = norm(
                            (p.x.lo - w.x).max(w.x - p.x.hi).max(0.0),
                            (p.y.lo - w.y).max(w.y - p.y.hi).max(0.0),
                        );
                        let far = norm(
                            (w.x - p.x.lo).abs().max((w.x - p.x.hi).abs()),
                            (w.y - p.y.lo).abs().max((w.y - p.y.hi).abs()),
                        );
                        (near, far)
                    }
                }
            }
        };
        let slack = u.bound().map_or(0.0, |r| r.acc.length().mm());
        if !(near.is_finite() && far.is_finite() && slack.is_finite()) {
            return (0.0, f64::INFINITY);
        }
        least = least.min(near - slack);
        most = most.max(far + slack);
    }
    if !(least.is_finite() && most > 0.0) {
        return (0.0, f64::INFINITY);
    }
    // the rounding of the distances above, in the uv's own lengths
    let round = 16.0 * ROUND * (w.x.abs() + w.y.abs() + most);
    let floor = if off { (least - round).max(0.0) } else { 0.0 };
    (floor, most + round)
}

/// The gap between the plane through `oa` with unit normal `na` and the points of the
/// plane through `ob` with unit normal `nb` in box `bx`: `|na . (q - oa)|` for such a
/// point `q`, which is `na . (ob - oa)` plus `(na - sigma nb) . (q - ob)`, since
/// `nb . (q - ob)` is zero: read at the box's middle, less the most the second term changes
/// from there over the box.
fn flat_gap(na: Vec3, oa: Point3, nb: Vec3, ob: Point3, bx: &Extent3d) -> Option<Bound> {
    let sigma = sign(na.dot(nb))?;
    let (na, m) = (exact(na), bx.mid());
    let turn = na - exact(nb * sigma);
    let at = na.dot(from_to(oa, ob)) + turn.dot(from_to(ob, m));
    let half = Ivl::from(bx.max_distance_to_point(m)) * radii(1.0);
    let g = Ivl::new(at.mig(), at.mag()) - turn.norm() * half;
    Some(Bound::of(g / na.norm()))
}

/// The sign of `x` as `1` or `-1`; `None` for zero or a number that is not finite.
fn sign(x: f64) -> Option<f64> {
    if !x.is_finite() || x == 0.0 {
        None
    } else {
        Some(x.signum())
    }
}

/// The largest coordinate magnitude of a segment's ends.
fn seg_mag(s: [Rz; 2]) -> f64 {
    s.iter().fold(0.0, |m, &(r, z)| m.max(r.abs()).max(z.abs()))
}

/// The point of the segment from `p0` to `p1` nearest `q`.
fn closest_on(p0: Point3, p1: Point3, q: Point3) -> Point3 {
    let v = p1 - p0;
    let len2 = v.dot(v);
    let t = if len2 > 0.0 {
        (v.dot(q - p0) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    p0 + v * t
}

/// A point of each of two segments, the nearest to rounding: where the lines come nearest when
/// that falls inside both, else an end and the point of the other segment nearest it.
fn nearest([a0, a1]: [Point3; 2], [b0, b1]: [Point3; 2]) -> (Point3, Point3) {
    let (u, v, w) = (a1 - a0, b1 - b0, a0 - b0);
    let (aa, bb, ab) = (u.dot(u), v.dot(v), u.dot(v));
    let den = aa * bb - ab * ab;
    let s = (ab * v.dot(w) - bb * u.dot(w)) / den;
    let t = (aa * v.dot(w) - ab * u.dot(w)) / den;
    let inside = (0.0..=1.0).contains(&s) && (0.0..=1.0).contains(&t);
    let (s, t) = if inside { (s, t) } else { (0.0, 0.0) };
    [
        (a0 + u * s, b0 + v * t),
        (a0, closest_on(b0, b1, a0)),
        (a1, closest_on(b0, b1, a1)),
        (closest_on(a0, a1, b0), b0),
        (closest_on(a0, a1, b1), b1),
    ]
    .into_iter()
    .min_by(|x, y| x.0.distance(x.1).total_cmp(&y.0.distance(y.1)))
    .unwrap_or((a0, b0))
}

/// `sqrt(a^2 + b^2)`.
fn norm(a: f64, b: f64) -> f64 {
    (a * a + b * b).sqrt()
}

/// The distance from `p` to the segment `s`.
fn point_seg(p: Rz, s: [Rz; 2]) -> f64 {
    let [(ax, ay), (bx, by)] = s;
    let (dx, dy) = (bx - ax, by - ay);
    let len2 = dx * dx + dy * dy;
    let t = if len2 > 0.0 {
        (((p.0 - ax) * dx + (p.1 - ay) * dy) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    norm(p.0 - (ax + t * dx), p.1 - (ay + t * dy))
}

/// `(b - a) x (c - a)`.
fn orient(a: Rz, b: Rz, c: Rz) -> f64 {
    (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)
}

/// The distance between segments `p` and `q`: zero when they cross, else the least of
/// their ends' distances to the other (a near-crossing the signs miss has an end near the
/// other segment).
fn seg_gap(p: [Rz; 2], q: [Rz; 2]) -> f64 {
    let crosses = orient(p[0], p[1], q[0]) * orient(p[0], p[1], q[1]) < 0.0
        && orient(q[0], q[1], p[0]) * orient(q[0], q[1], p[1]) < 0.0;
    if crosses {
        return 0.0;
    }
    point_seg(p[0], q)
        .min(point_seg(p[1], q))
        .min(point_seg(q[0], p))
        .min(point_seg(q[1], p))
}

/// The distance between segment `s` and the circle about `c` of radius `r`: from outside
/// it, the segment's least distance to `c` less `r`; from inside, `r` less its greatest;
/// zero when it crosses.
fn circle_gap(s: [Rz; 2], c: Rz, r: f64) -> f64 {
    let near = point_seg(c, s);
    let far = s
        .iter()
        .map(|&(x, y)| norm(x - c.0, y - c.1))
        .fold(0.0, f64::max);
    if near > r {
        near - r
    } else if far < r {
        r - far
    } else {
        0.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::expansion::Expansion;
    use scx_num::fmath;

    #[test]
    fn segments_apart_crossing_and_touching() {
        let a = [(0.0, 0.0), (1.0, 0.0)];
        assert!((seg_gap(a, [(0.0, 1.0), (1.0, 1.0)]) - 1.0).abs() < 1e-15);
        assert_eq!(seg_gap(a, [(0.5, -1.0), (0.5, 1.0)]), 0.0);
        assert!((seg_gap(a, [(2.0, 0.0), (3.0, 0.0)]) - 1.0).abs() < 1e-15);
        assert!((seg_gap(a, [(2.0, 1.0); 2]) - 2.0_f64.sqrt()).abs() < 1e-15);
        assert!(seg_gap(a, [(1.0, 0.0), (1.0, 2.0)]).abs() < 1e-15);
    }

    /// Points of a tilted plane in a box are nowhere nearer the level plane than the bound
    /// says, at every tilt, with its origin at the face's far corner.
    #[test]
    fn a_tilted_planes_bound_is_under_every_point() {
        let up = Vec3::new(0.0, 0.0, 1.0);
        for step in 0..90_u32 {
            let t = f64::from(step).to_radians();
            let (s, c) = (fmath::sin(t), fmath::cos(t));
            // a unit square from the line z = lift over the x axis, up its slope
            for lift in [0.0, 0.25] {
                let at = |u: f64, v: f64| Point3::new(u, v * c, lift + v * s);
                let bx = Extent3d::from_corners(at(0.0, 0.0), at(1.0, 1.0)).unwrap();
                for n in [Vec3::new(0.0, -s, c), Vec3::new(0.0, s, -c)] {
                    let o = Point3::new(0.0, 0.0, 0.0);
                    let g = flat_gap(up, o, n, at(1.0, 1.0), &bx).unwrap().least;
                    assert!(g <= lift, "tilt {step} lift {lift}: {g}");
                    if step == 0 {
                        assert!((g - lift).abs() < 1e-12, "lift {lift}: {g}");
                    }
                }
            }
        }
    }

    fn line(p0: Point3, p1: Point3) -> Turn<'static> {
        Turn::Line([p0, p1].map(|p| p.map(Ivl::from)))
    }

    #[test]
    fn skew_and_parallel_segments() {
        let p = |x, y, z| Point3::new(x, y, z);
        let gap = |a0, a1, b0, b1| tube_gap(line(a0, a1), line(b0, b1)).unwrap().least;
        let near = |g: f64, exact: f64| assert!(g <= exact && exact - g < 1e-14, "{g} {exact}");
        // crossing 1 apart, side by side, and past each other's ends
        let a = [p(0.0, 0.0, 0.0), p(2.0, 0.0, 0.0)];
        near(gap(a[0], a[1], p(1.0, -1.0, 1.0), p(1.0, 1.0, 1.0)), 1.0);
        near(gap(a[0], a[1], p(1.0, 1.0, 0.0), p(3.0, 1.0, 0.0)), 1.0);
        near(
            gap(a[0], a[1], p(3.0, 0.0, 1.0), p(3.0, 0.0, 3.0)),
            2.0_f64.sqrt().next_up(),
        );
        // crossing at 1e-7 rad, 1e-3 apart: no more than that, however the crossing is placed
        let b = [p(0.0, -1e-7, 1e-3), p(2.0, 1e-7, 1e-3)];
        assert!(gap(a[0], a[1], b[0], b[1]) <= 1e-3);
    }

    /// A line a hair off the axis's direction is no farther from a part about the axis than its
    /// own points, at every lean about the one below which it is taken as parallel.
    #[test]
    fn a_line_nearly_along_the_axis_is_no_farther_than_its_ends() {
        // the line runs inside the tube, 0.1 off its axis: the end farther out is the nearer.
        // Its heights are on both sides of the axis's origin, then on one
        for k in 0..200_u32 {
            let t = 0.1 + 0.15 * f64::from(k);
            let d = Vec3::new(fmath::cos(t), fmath::sin(t), 0.3 * t);
            let d = d * (1.0 / d.length());
            let x = Vec3::Z.cross(d);
            let x = x * (1.0 / x.length());
            let axial = Turn::Axial {
                o: Point3::new(0.0, 0.0, 0.0),
                d,
                prof: Prof::Seg([(10.0, -50.0), (10.0, 130.0)]),
                err: 0.0,
            };
            for (lean, z) in [1.2e-9, 2e-9, 1e-8, 1e-7]
                .iter()
                .flat_map(|&l| [(l, -40.0), (l, 40.0)])
            {
                let p0 = (x * 0.1 + d * z).to_point();
                let p1 = p0 + d * 80.0 + d.cross(x) * (80.0 * lean);
                let least = [p0, p1].map(|p| 10.0 - p.to_vec().cross(d).length() / d.length());
                let bx = Extent3d::spanning(p0, p1).unwrap();
                if let Some(g) = axial_gap(axial, line(p0, p1), &bx) {
                    let least = least[0].min(least[1]);
                    assert!(
                        g.least <= least + 1e-12,
                        "{k} {lean} {z}: {} {least}",
                        g.least
                    );
                }
            }
        }
    }

    #[test]
    fn tubes_about_parallel_and_skew_axes() {
        let o = Point3::new(0.0, 0.0, 0.0);
        let c = Point3::new(30.0, 0.0, 0.0);
        let hole = |o, r| Turn::Axial {
            o,
            d: Vec3::new(0.0, 0.0, 1.0),
            prof: Prof::Seg([(r, 0.0), (r, 10.0)]),
            err: 0.0,
        };
        let gap = |x, y| tube_gap(x, y).unwrap().least;
        // two parallel holes, radii 3 and 4, axes 30 apart: 23, to rounding
        let g = gap(hole(o, 3.0), hole(c, 4.0));
        assert!(g <= 23.0 && 23.0 - g < 1e-12, "{g}");
        // a ball of radius 2 about a point 10 over the hole's top: 10 - 3 - 2 at most
        let ball = Turn::Ball {
            c: Point3::new(0.0, 0.0, 20.0),
            r: 2.0,
            arc: None,
        };
        let g = gap(hole(o, 3.0), ball);
        assert!(g <= 10.0 - 3.0 - 2.0 && 5.0 - g < 1e-12, "{g}");
        // skew axes 5 apart (x along z at the origin, y along x at height 5 off y)
        let across = Turn::Axial {
            o: Point3::new(-10.0, 5.0, 4.0),
            d: Vec3::new(1.0, 0.0, 0.0),
            prof: Prof::Seg([(1.0, 0.0), (1.0, 20.0)]),
            err: 0.0,
        };
        let g = gap(hole(o, 3.0), across);
        assert!(g <= 5.0 - 3.0 - 1.0 && 1.0 - g < 1e-12, "{g}");
        // a straight edge square to the axis, 17 from it: 14
        let edge = line(Point3::new(-20.0, 17.0, 4.0), Point3::new(20.0, 17.0, 4.0));
        let g = gap(hole(o, 3.0), edge);
        assert!(g <= 14.0 && 14.0 - g < 1e-12, "{g}");
    }

    /// A cone from radius 10 to its apex, in cells close under it: each cell's tube holds the
    /// stored `r + slope v`, to its last digit, where the sum cancels.
    #[test]
    fn a_cones_tube_holds_its_stored_radius_by_the_apex() {
        use scx_num::units::Length;
        use scx_testkit::bodies::made::cone;
        let (doc, mm) = (scx_brep::Document::default(), Length::from_mm);
        let made = cone(&Frame::WORLD, [mm(10.0), mm(0.0)], mm(7.0), &doc).unwrap();
        let face = made.body.face(made.faces.wall).unwrap();
        let s = face.surface();
        let Surface::Cone(k) = s else {
            panic!("a cone's wall")
        };
        let whole = face.uv_box().unwrap();
        let (lo, hi) = (whole.min(), whole.max());
        let cut = |i: u32| hi.y - (hi.y - lo.y) * 1e-4 * f64::from(i);
        for i in 1..64 {
            let (v0, v1) = (cut(i + 1), cut(i));
            let uv = Extent2d::from_bounds(lo.x, v0, hi.x, v1).unwrap();
            let (bx, side) = (s.box_over(uv).unwrap(), UvSide::Inside);
            let cell = Part::Cell(super::super::Cell { face, uv, bx, side });
            let [Some(turn), None] = cell_turns(&cell) else {
                panic!("a cone's cell has one profile")
            };
            let r = tube(turn, Point3::ORIGIN).unwrap().r;
            for v in [v0, v1] {
                let stored = Expansion::of(k.slope())
                    .mul(&Expansion::of(v))
                    .add(&Expansion::of(k.radius().mm()));
                let over = Expansion::of(r.hi).sub(&stored);
                assert!(over.sign() >= 0, "{i} {v}: {r:?}");
            }
        }
    }

    #[test]
    fn a_tube_beside_a_plane_is_its_nearer_reach_less_its_radius() {
        let o = Point3::new(1.5, -2.0, 0.0);
        let hole = Turn::Axial {
            o,
            d: Vec3::new(0.0, 0.0, 1.0),
            prof: Prof::Seg([(3.0, 0.0), (3.0, 10.0)]),
            err: 0.0,
        };
        // a side parallel to the axis, 12 from it: 9, to rounding
        let side = Point3::new(1.5, 10.0, 4.0);
        let g = flat_tube_gap(hole, side, Vec3::new(0.0, -1.0, 0.0))
            .unwrap()
            .least;
        assert!(g <= 9.0 && 9.0 - g < 1e-12, "{g}");
        // a plane leaning over the axis: the nearer end is 4 under it, so 4 - 3 (the wall is
        // truly 2.2 from it), for the plane as stored, its origin rounded
        let n = Vec3::new(0.0, 0.6, 0.8);
        let on = o + n * 12.0;
        let g = flat_tube_gap(hole, on, n).unwrap().least;
        let term = |n: f64, a: f64, b: f64| Expansion::of(n).mul(&Expansion::difference(a, b));
        let height = term(n.y, on.y, o.y).add(&term(n.z, on.z, 10.0));
        let stored = height.enclosure().mid() / n.length() - 3.0;
        assert!(g <= stored && stored - g < 1e-12, "{g} {stored}");
        // a plane the axis crosses gives nothing
        assert!(
            flat_tube_gap(hole, o + Vec3::new(0.0, 0.0, 5.0), Vec3::new(0.0, 0.0, 1.0)).is_none()
        );
    }

    /// An arc against segments, circles and other arcs is its distance to them: never more than
    /// the least over dense samples of it, and within the samples' spacing of it.
    #[test]
    fn an_arc_s_bounds_are_its_distances() {
        let c = (5.0, 1.0);
        let at = |t: f64, r: f64| (c.0 + r * fmath::cos(t), c.1 + r * fmath::sin(t));
        let arc = |t0: f64, t1: f64, r: f64| {
            let q = [at(t0, r), at(t1, r)];
            let mid = at(0.5 * (t0 + t1), r);
            Prof::Arc {
                c,
                r,
                arc: (t1 - t0 < core::f64::consts::TAU).then_some(Arc { ends: q, mid }),
            }
        };
        let steps =
            |t0: f64, t1: f64| (0..=400).map(move |i| t0 + (t1 - t0) * f64::from(i) / 400.0);
        // a slab under the tube, and a tube within it: the gap is one number all round
        let turn = core::f64::consts::TAU;
        let slab = [(0.0, -2.0), (9.0, -2.0)];
        assert!((arc(0.0, turn, 2.0).seg_gap(slab) - 1.0).abs() < 1e-14);
        assert!((arc(0.0, 1.0, 2.0).gap(arc(0.0, turn, 1.5)) - 0.5).abs() < 1e-14);
        for i in 0..24 {
            let t0 = f64::from(i) * turn / 24.0;
            for span in [0.05, 0.7, 2.5, 5.0] {
                let p = arc(t0, t0 + span, 2.0);
                let s = [(7.5, 2.0), (3.0, 4.5)];
                let near = |f: &dyn Fn(Rz) -> f64| {
                    steps(t0, t0 + span)
                        .map(|t| f(at(t, 2.0)))
                        .fold(f64::INFINITY, f64::min)
                };
                let true_seg = near(&|q| point_seg(q, s));
                assert!(p.seg_gap(s) <= true_seg + 1e-12, "{i} {span}");
                // (a sample is half a step, and the arc's least is no farther from one)
                let step = 2.0 * span / 400.0;
                assert!(p.seg_gap(s) > true_seg - step, "{i} {span}");
                let (o, r) = ((0.0, 2.0), 3.5);
                let true_ball = near(&|q| (norm(q.0 - o.0, q.1 - o.1) - r).abs());
                let ball = p.gap(Prof::Arc { c: o, r, arc: None });
                assert!(ball <= true_ball + 1e-12, "{i} {span}");
                assert!(ball > true_ball - step, "{i} {span}");
                // another arc, its own samples too
                let q = arc(2.0, 3.0, 1.2).moved(1.0, 0.7);
                let on_q = |t: f64| (c.0 + 1.2 * fmath::cos(t), c.1 + 0.7 + 1.2 * fmath::sin(t));
                let true_arc = near(&|x| {
                    steps(2.0, 3.0)
                        .map(|t| point_gap(x, on_q(t)))
                        .fold(f64::INFINITY, f64::min)
                });
                assert!(p.gap(q) <= true_arc + 1e-12, "{i} {span}");
                assert!(p.gap(q) > true_arc - step - 0.003, "{i} {span}");
                // and one of the same circle: the chord between the nearer ends
                let beyond = arc(t0 + span + 0.1, t0 + span + 0.3, 2.0);
                let chord = |x: f64| 4.0 * fmath::sin(0.5 * x);
                let want = chord(0.1).min(chord((turn - span - 0.3).min(core::f64::consts::PI)));
                assert!((p.gap(beyond) - want).abs() < 1e-12, "{i} {span}");
                let moved = p.moved(-1.0, 3.0);
                let turned = [(7.5, 1.0), (3.0, -1.5)];
                assert!((moved.seg_gap(turned) - p.seg_gap(s)).abs() < 1e-12);
            }
        }
    }

    /// A meridian's stretch maps into the arc between its heights, a slanted circle's between
    /// its own, the top taken in where the stretch runs over it.
    #[test]
    fn a_circle_s_stretch_maps_between_its_heights() {
        let z = Vec3::Z;
        let frame = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
        let k = Circle::new(frame, scx_num::units::Length::from_mm(2.0), Sense::Forward).unwrap();
        for (t0, t1) in [(0.1, 0.6), (0.3, 2.0), (-1.0, 0.4), (2.0, 5.0)] {
            let a = band_of(&k, [t0, t1], z, 1.0).unwrap();
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for i in 0..=2000 {
                let q = k.point(t0 + (t1 - t0) * f64::from(i) / 2000.0);
                (lo, hi) = (lo.min(q.z), hi.max(q.z));
                let p = (off_line(q, Point3::ORIGIN, z), 1.0 + q.z);
                assert!(a.holds(p, 1e-12), "{t0} {t1} {i}");
            }
            assert!((a.ends[0].1 - 1.0 - lo).abs() < 2e-6 && a.ends[0].1 - 1.0 <= lo);
            assert!((a.ends[1].1 - 1.0 - hi).abs() < 2e-6 && a.ends[1].1 - 1.0 >= hi);
        }
    }

    /// The piece of `c` over `t0..t1`, of no body.
    fn part(c: &Curve, t0: f64, t1: f64) -> Part<'_> {
        let over = scx_num::extent1d::Extent1d::new(t0, t1).unwrap();
        Part::Piece(
            super::super::piece(super::super::Of::Probe(c, over), Some((c, t0, t1))).unwrap(),
        )
    }

    fn circle(o: Point3, z: Vec3, x: Vec3, r: f64) -> Curve {
        let frame = Frame::new(o, z, x).unwrap();
        let r = scx_num::units::Length::from_mm(r);
        Curve::Circle(Circle::new(frame, r, Sense::Forward).unwrap())
    }

    /// Both orders' bounds on the distance between `a` and `b`.
    fn both(a: &Part<'_>, b: &Part<'_>) -> [f64; 2] {
        [(a, b), (b, a)].map(|(p, q)| super::super::lower(p, q).least)
    }

    /// A bound on parts that touch but for the rounding of a height `up`, `stored` apart as
    /// stored: no more than that, nor than one step of the height; nought at the origin.
    fn held(gaps: [f64; 2], stored: f64, up: f64) {
        for g in gaps {
            assert!(
                g <= stored && g <= f64::EPSILON * up,
                "{up}: {g:e}, {stored:e}"
            );
        }
    }

    /// A meridian's stretch that ends just short of the pole meets the level circle through that
    /// end, at the origin and 2^25 up, where the end's height is rounded by more than it is under
    /// the pole's: no bound may part them by more than that rounding (3.2e-5 was proved up
    /// there). The circle a tenth higher is parted.
    #[test]
    fn a_stretch_ending_by_the_pole_meets_its_end_s_circle_far_up() {
        for up in [0.0, 33_554_432.0] {
            let o = Point3::new(0.0, 0.0, up);
            let t0 = 0.000_09;
            // the point at `t` is (sin t, 0, up + cos t)
            let ball = circle(o, Vec3::Y, Vec3::Z, 1.0);
            let end = ball.point(t0);
            assert!(
                (end.x - fmath::sin(t0)).abs() < 1e-15 && end.y == 0.0,
                "{end:?}"
            );
            let meridian = part(&ball, t0, 0.1);
            let level = |z: f64| circle(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X, fmath::sin(t0));
            let (at, over) = (level(end.z), level(end.z + 0.1));
            let turn = core::f64::consts::TAU;
            // the circle as stored lies off the stretch's end by its height's rounding alone:
            // the height less `up` is exact, and 40 digits give 3.4005806e-9 at 2^25
            let stored = ((end.z - up) - fmath::cos(t0)).abs();
            assert!(
                up == 0.0 || (stored - 3.400_580_6e-9).abs() < 1e-15,
                "{stored:e}"
            );
            held(both(&meridian, &part(&at, 0.0, turn)), stored, up);
            for g in both(&meridian, &part(&over, 0.0, turn)) {
                assert!(g > 0.099 && g <= 0.100_01, "{up}: {g}");
            }
        }
    }

    /// Every level circle on a cell of a ball, torus, rod or cone meets it, as made and
    /// mirrored, where `v` runs against the frame's axis: no bound parts them. A ball's and
    /// a torus's profile read along the axis alone put the mirrored cell at the other end, and
    /// proved a gap to what it touches (row PF7298).
    #[test]
    fn a_mirrored_cell_meets_every_circle_on_it() {
        use scx_num::math::Affine;
        use scx_num::units::Length;
        use scx_testkit::bodies::made::{cone, cylinder, sphere, torus};
        let (doc, mm) = (scx_brep::Document::default(), Length::from_mm);
        let o = Point3::new(0.0, 0.0, 3.0);
        let f = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
        let mirror = Affine::reflection(o, Vec3::Z).unwrap();
        for (name, made) in [
            ("ball", sphere(&f, mm(10.0), &doc).unwrap().body),
            ("ring", torus(&f, mm(20.0), mm(10.0), &doc).unwrap().body),
            ("rod", cylinder(&f, mm(5.0), mm(8.0), &doc).unwrap().body),
            (
                "cone",
                cone(&f, [mm(5.0), mm(2.0)], mm(8.0), &doc).unwrap().body,
            ),
        ] {
            let mut draft = made.edit();
            draft.transform(&mirror, &doc).unwrap();
            let mirrored = draft.finish(&doc).unwrap().0;
            let mut senses = Vec::new();
            for body in [&made, &mirrored] {
                let round = |f: &Face<'_>| !matches!(f.surface(), Surface::Plane(_));
                let face = body.faces().find(round).unwrap();
                let s = face.surface();
                senses.push(match s {
                    Surface::Sphere(k) => k.sense(),
                    Surface::Torus(k) => k.sense(),
                    Surface::Cylinder(k) => k.sense(),
                    Surface::Cone(k) => k.sense(),
                    _ => panic!("{name}"),
                });
                let whole = face.uv_box().unwrap();
                let (lo, size) = (whole.min(), whole.size());
                for (a, b) in [(0.0, 0.25), (0.5, 0.625), (0.75, 1.0), (0.1, 0.3)] {
                    let (v0, v1) = (lo.y + size.y * a, lo.y + size.y * b);
                    let uv = Extent2d::from_bounds(lo.x, v0, lo.x + 0.25 * size.x, v1).unwrap();
                    let bx = s.box_over(uv).unwrap();
                    let side = UvSide::Inside;
                    let cell = Part::Cell(super::super::Cell { face, uv, bx, side });
                    for i in 1..16 {
                        let v = v0 + (v1 - v0) * f64::from(i) / 16.0;
                        let p = s.point(Point2::new(lo.x + 0.1 * size.x, v));
                        let r = off_line(p, o, Vec3::Z);
                        let k = circle(Point3::new(0.0, 0.0, p.z), Vec3::Z, Vec3::X, r);
                        let level = part(&k, 0.0, core::f64::consts::TAU);
                        let what = format!("{name} {:?} {a}..{b} at {v}", senses.last());
                        assert_eq!(both(&cell, &level), [0.0; 2], "{what}");
                    }
                }
            }
            assert_ne!(senses[0], senses[1], "{name}");
        }
    }

    /// Every level circle on a ball's cell or a torus's meets it, wherever the cell's `v` starts
    /// and ends and however far off the origin: no bound parts them by more than the rounding of
    /// the circle's height. `v` is not in step with the angle, so a stretch read from the point
    /// at the cell's middle `v` left out up to 0.3 at one end of a ball of radius 10.
    #[test]
    fn a_cell_meets_every_circle_on_it() {
        use scx_num::units::Length;
        use scx_testkit::bodies::made::{sphere, torus};
        let doc = scx_brep::Document::default();
        for up in [0.0, 1e6] {
            let o = Point3::new(0.0, 0.0, up);
            let frame = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
            let mm = Length::from_mm;
            let ball = sphere(&frame, mm(10.0), &doc).unwrap().body;
            let ring = torus(&frame, mm(20.0), mm(10.0), &doc).unwrap().body;
            for (name, body) in [("ball", &ball), ("ring", &ring)] {
                let face = body.faces().next().unwrap();
                let s = face.surface();
                for (v0, v1) in [
                    (0.0, 0.25),
                    (0.25, 0.5),
                    (0.5, 0.625),
                    (0.1, 0.9),
                    (0.75, 1.0),
                    (0.0, 0.999),
                ] {
                    let uv = Extent2d::from_bounds(0.0, v0, 0.25, v1).unwrap();
                    let bx = s.box_over(uv).unwrap();
                    let side = UvSide::Inside;
                    let cell = Part::Cell(super::super::Cell { face, uv, bx, side });
                    for i in 1..64 {
                        let v = v0 + (v1 - v0) * f64::from(i) / 64.0;
                        let p = s.point(Point2::new(0.1, v));
                        let r = off_line(p, o, Vec3::Z);
                        let k = circle(Point3::new(0.0, 0.0, p.z), Vec3::Z, Vec3::X, r);
                        let level = part(&k, 0.0, core::f64::consts::TAU);
                        // the circle as stored is off the ball or tube by its height's
                        // rounding: the height less `up` is exact
                        let tube = if name == "ring" { 20.0 } else { 0.0 };
                        let stored = (fmath::hypot(r - tube, p.z - up) - 10.0).abs();
                        held(both(&cell, &level), stored, up);
                    }
                }
            }
        }
    }

    #[test]
    fn segments_against_circles() {
        let s = [(3.0, -1.0), (3.0, 1.0)];
        assert!((circle_gap(s, (0.0, 0.0), 1.0) - 2.0).abs() < 1e-15);
        assert!((circle_gap([(0.1, 0.0), (0.2, 0.0)], (0.0, 0.0), 1.0) - 0.8).abs() < 1e-15);
        assert_eq!(circle_gap([(0.0, 0.0), (3.0, 0.0)], (0.0, 0.0), 1.0), 0.0);
    }
}
