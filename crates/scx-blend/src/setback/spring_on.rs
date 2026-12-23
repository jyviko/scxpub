// Written for solidcorex. Apache-2.0.
//! The spring curve on a curved face at a setback corner (the pin's `blend_setback/spring.rs`
//! `spring_curve` and `face_plane.rs` `FacePlane`, #2343): from one round's rail end to the
//! next one's, exactly on the face and tangent to both rails, built in the face's rational
//! parameter plane.
//!
//! The parameter plane: a cylinder's or cone's `(t, h)`, `t = tan(theta / 2)` about the axis
//! from the radial direction `e1` halfway between P's and Q's, `h` along the axis; a sphere's
//! stereographic plane `(a, b)` from the point opposite the middle of P's and Q's directions.
//! A tangent `T` at a point maps by the parametrization's differential:
//! `dtheta = T . e_theta / rho`, `dt = (1 + t^2) dtheta / 2`, `dh = T . axis`; on the sphere
//! `(a, b) = (u1, u2) / (R + u3)`, `u` the point's coordinates from the centre along
//! `(e1, e2, m)`. The parabola `(P^, X^, Q^)`, `X^` where `P^ + a dP^` meets `Q^ - b dQ^`
//! (`a, b > 0`), is mapped up (Hoschek 1992: a quadric's quadratic rational parametrization
//! maps a parameter-plane curve of degree n to a rational curve of degree 2n on it):
//! - cylinder: `W = 1 + t^2`, `(X, Y) = R (1 - t^2, 2 t)`, the axial `h W` of degree 6
//!   replaced by the quartic with its end values and derivatives (its middle coefficient its
//!   neighbours' mean): the curve stays on the cylinder (`X^2 + Y^2 = R^2 W^2` whatever the
//!   axial coordinate) and keeps its end tangents, degree 4. The quartic is not linear in the
//!   heights' origin (`W`'s own middle coefficient is not its neighbours' mean), so `h` is
//!   measured from the middle `m` of P's and Q's: the height is `m + Q((h - m) W) / W`, the same
//!   curve wherever the cylinder's origin lies along its axis, whichever way the axis points and
//!   from either end. The pin measures from the cylinder's origin, and its spring moves with it
//!   (docs/12 `cylinder-spring-follows-its-origin`, row `PF6565`);
//! - cone: `W = 1 + t^2`, `(X, Y) = rho(h) (1 - t^2, 2 t)`, the axial `h W`, all of degree 6;
//! - sphere: `W = 1 + a^2 + b^2`, `R (2 a, 2 b, 1 - a^2 - b^2)` about the centre, degree 4.
//!
//! A plane's spring is [`super::spring`]'s parabola, exact in closed form; it is not taken here.
//!
//! [`spring_halves`] splits a spring (a plane's the parabola itself) at its middle into the
//! pin's `SpringHalf`s, each with the face's parametric partials along it: the Hahn
//! connecting functions of the graph fill beside curved faces. The n-sided fill builds the
//! derivative across a spring tangent to the face itself instead
//! ([`scx_make::Neighbour::Cone`], [`scx_make::Neighbour::Sphere`]).

// `!(x > bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::bezier::{elevate, product_matrix};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

/// A curved face's surface, in the terms its spring is built in.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CurvedFace {
    /// The cylinder (`slope` zero) or cone of the unit `axis` through `origin`, of radius
    /// `radius + slope h` at `h` along the axis.
    Round {
        /// A point of the axis.
        origin: Point3,
        /// The unit axis.
        axis: Vec3,
        /// The radius at `origin`.
        radius: f64,
        /// The change of radius per unit along the axis.
        slope: f64,
    },
    /// The sphere of `radius` about `centre`.
    Sphere {
        /// The centre.
        centre: Point3,
        /// The radius.
        radius: f64,
    },
}

/// Why no spring curve is made on a curved face (the pin's refusals of `spring_curve` and
/// `FacePlane`, each a `CornerStep` or an invalid input there).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SpringWhy {
    /// A direction of the parameter plane's frame is zero (the ends on the axis' line, or
    /// opposite about a sphere's centre).
    Frame,
    /// An end lies on a cylinder's or cone's axis (`SetbackSpringPointOnAxis`).
    OnAxis,
    /// An end lies at the sphere's pole opposite the ends' middle
    /// (`SetbackSpringPointAtPole`).
    AtPole,
    /// The ends are a half turn or more apart about the axis
    /// (`SetbackSpringEndsHalfTurnApart`).
    HalfTurn,
    /// The rails' images run parallel in the parameter plane: no corner region between them.
    Parallel,
    /// The rails' images cross behind an end: no corner region between them.
    Behind,
    /// A weight would not stay positive.
    Weight,
    /// The face is neither a plane, a quadric nor a NURBS surface (or it is a quadric beside
    /// an edge left sharp or a NURBS face): springs on it are not built (row `PF6266`).
    General,
    /// The face is a NURBS surface that does not hold the flat edge its rails prescribe over
    /// its whole length, within the resolution (row `PF6266`): springs on such a face are not
    /// built, its shape law open.
    FlatOffFace,
    /// The face is a NURBS surface that holds the flat edge, but its normal leaves the edge's
    /// plane's along it.
    FlatTurns,
    /// The face is a NURBS surface not proved, nor refuted, to hold the flat edge with its
    /// plane's normal along it.
    FlatUnproved,
}

impl core::fmt::Display for SpringWhy {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::Frame => "the ends give the face's parameter plane no frame",
            Self::OnAxis => "an end lies on the face's axis",
            Self::AtPole => "an end lies at the sphere's pole opposite the ends' middle",
            Self::HalfTurn => "the ends are a half turn or more apart about the axis",
            Self::Parallel => "the rails run parallel in the face's parameter plane",
            Self::Behind => "the rails cross behind an end in the face's parameter plane",
            Self::Weight => "a weight of the spring would not stay positive",
            Self::General => "springs are not built on a face of its kind at such a corner",
            Self::FlatOffFace => "the NURBS face bends away from the flat edge between the rails",
            Self::FlatTurns => {
                "the NURBS face's normal turns along the flat edge between the rails"
            }
            Self::FlatUnproved => {
                "the NURBS face is not proved flat along the edge between the rails"
            }
        })
    }
}

impl core::error::Error for SpringWhy {}

/// The parameter plane of a curved face for a spring from `p` to `q` (the pin's
/// `FacePlane`): the frame `(o, e1, e2, e3)`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct FacePlane {
    pub(crate) face: CurvedFace,
    pub(crate) o: Vec3,
    pub(crate) e1: Vec3,
    pub(crate) e2: Vec3,
    pub(crate) e3: Vec3,
}

/// `v` scaled to unit length, `None` where it is zero or not finite.
fn unit(v: Vec3) -> Option<Vec3> {
    v.normalized().map(scx_num::math::UnitVec3::as_vec)
}

impl FacePlane {
    /// The pin's `FacePlane::new`: `e3` the axis (a sphere's middle of P's and Q's
    /// directions), `e1` radial halfway between P and Q (a sphere's along Q's direction
    /// less P's), `e2 = e3 x e1`. A cylinder's origin is the point of its axis at the middle of
    /// P's and Q's heights, where the pin keeps the face's own (module docs, row `PF6565`); a
    /// cone's is where its radius is given.
    pub(crate) fn new(face: CurvedFace, p: Point3, q: Point3) -> Result<Self, SpringWhy> {
        let (o, mut e3, mut e1) = match face {
            CurvedFace::Round {
                origin,
                axis,
                slope,
                ..
            } => {
                let e3 = unit(axis).ok_or(SpringWhy::Frame)?;
                let mut rp = p - origin;
                let mut rq = q - origin;
                let mut o = Vec3::new(origin.x, origin.y, origin.z);
                if slope == 0.0 {
                    let up = e3 * (0.5 * (rp.dot(e3) + rq.dot(e3)));
                    (o, rp, rq) = (o + up, rp - up, rq - up);
                }
                rp = rp - e3 * rp.dot(e3);
                rq = rq - e3 * rq.dot(e3);
                let e1 = unit(rp).ok_or(SpringWhy::Frame)? + unit(rq).ok_or(SpringWhy::Frame)?;
                (o, e3, e1)
            }
            CurvedFace::Sphere { centre, .. } => {
                let up = unit(p - centre).ok_or(SpringWhy::Frame)?;
                let uq = unit(q - centre).ok_or(SpringWhy::Frame)?;
                let e3 = unit(up + uq).ok_or(SpringWhy::Frame)?;
                (Vec3::new(centre.x, centre.y, centre.z), e3, uq - up)
            }
        };
        e3 = unit(e3).ok_or(SpringWhy::Frame)?;
        e1 = unit(e1 - e3 * e1.dot(e3)).ok_or(SpringWhy::Frame)?;
        let e2 = e3.cross(e1);
        Ok(Self {
            face,
            o,
            e1,
            e2,
            e3,
        })
    }

    /// The parameter-plane point and tangent of the point `x` with the tangent `t` on the
    /// face (the pin's `toPlane`).
    fn to_plane(self, x: Point3, t: Vec3) -> Result<([f64; 2], [f64; 2]), SpringWhy> {
        let u = Vec3::new(x.x, x.y, x.z) - self.o;
        let (u1, u2, u3) = (u.dot(self.e1), u.dot(self.e2), u.dot(self.e3));
        let (d1, d2, d3) = (t.dot(self.e1), t.dot(self.e2), t.dot(self.e3));
        match self.face {
            CurvedFace::Sphere { radius, .. } => {
                let den = radius + u3;
                // the pin's `EFF_ZERO * r`
                if !(den > 1e-12 * radius) {
                    return Err(SpringWhy::AtPole);
                }
                Ok((
                    [u1 / den, u2 / den],
                    [
                        (d1 * den - u1 * d3) / (den * den),
                        (d2 * den - u2 * d3) / (den * den),
                    ],
                ))
            }
            CurvedFace::Round { .. } => {
                let rho = fmath::hypot(u1, u2);
                // the pin's `EFF_ZERO`
                if !(rho > 1e-12) {
                    return Err(SpringWhy::OnAxis);
                }
                let theta = fmath::atan2(u2, u1);
                if !(theta.abs() < 0.5 * core::f64::consts::PI) {
                    return Err(SpringWhy::HalfTurn);
                }
                let tt = fmath::tan(0.5 * theta);
                let dtheta = (-fmath::sin(theta) * d1 + fmath::cos(theta) * d2) / rho;
                Ok(([tt, u3], [0.5 * (1.0 + tt * tt) * dtheta, d3]))
            }
        }
    }
}

/// The Bernstein product of two polynomials.
pub(crate) fn mul(a: &[f64], b: &[f64]) -> Result<Vec<f64>, SpringWhy> {
    let (Some(p), Some(q)) = (a.len().checked_sub(1), b.len().checked_sub(1)) else {
        return Err(SpringWhy::Weight);
    };
    let m = product_matrix(p, q).map_err(|_| SpringWhy::Weight)?;
    Ok(m.iter()
        .enumerate()
        .map(|(k, row)| {
            row.iter()
                .zip(a)
                .enumerate()
                .filter_map(|(i, (&c, &x))| Some(c * x * b.get(k.checked_sub(i)?)?))
                .sum()
        })
        .collect())
}

/// `a` raised to degree `d`.
fn raise(a: &[f64], d: usize) -> Result<Vec<f64>, SpringWhy> {
    let pts: Vec<[f64; 1]> = a.iter().map(|&x| [x]).collect();
    let up = elevate(&pts, d + 1 - a.len()).map_err(|_| SpringWhy::Weight)?;
    Ok(up.into_iter().map(|[x]| x).collect())
}

/// A spring on a curved face: the rational Bezier over `[0, 1]` and its middle (the base
/// point, at `1/2`).
#[derive(Debug, Clone)]
pub(crate) struct CurvedSpring {
    /// The curve, from `p` to `q`.
    pub curve: Curve,
    /// The base point, its middle.
    pub base: Point3,
}

/// The spring on `face` from `p` to `q`, leaving `p` along the unit `tp` and reaching `q`
/// along the unit `tq` (the pin's `spring_curve`; module docs), as one rational Bezier
/// over `[0, 1]`: degree 4 on a cylinder or a sphere, 6 on a cone.
pub(crate) fn spring_on(
    face: CurvedFace,
    p: Point3,
    tp: Vec3,
    q: Point3,
    tq: Vec3,
) -> Result<CurvedSpring, SpringWhy> {
    let SpringNet { points: hom, .. } = spring_net(face, p, tp, q, tq)?;
    let mut points = Vec::with_capacity(hom.len());
    let mut w = Vec::with_capacity(hom.len());
    for &[x, y, z, wi] in &hom {
        points.push([x / wi, y / wi, z / wi]);
        w.push(wi);
    }
    let degree = w.len().saturating_sub(1);
    let mut knots = vec![0.0; degree + 1];
    knots.resize(2 * (degree + 1), 1.0);
    let knots = KnotVector::new(degree, knots).map_err(|_| SpringWhy::Weight)?;
    let curve = NurbsCurve::new(knots, points, Some(w)).map_err(|_| SpringWhy::Weight)?;
    let base = curve
        .point(0.5, Approach::Above)
        .map_err(|_| SpringWhy::Weight)?;
    Ok(CurvedSpring {
        curve: Curve::Nurbs(Arc::new(curve)),
        base: Point3::from_array(base),
    })
}

/// A spring's homogeneous Bernstein coefficients `(w X, w)` and the parameter-plane parabola
/// `(su, sv)` it is mapped from, in `plane`'s frame.
struct SpringNet {
    plane: FacePlane,
    su: [f64; 3],
    sv: [f64; 3],
    points: Vec<[f64; 4]>,
}

/// [`spring_on`]'s curve as homogeneous coefficients (module docs), every weight positive.
fn spring_net(
    face: CurvedFace,
    p: Point3,
    tp: Vec3,
    q: Point3,
    tq: Vec3,
) -> Result<SpringNet, SpringWhy> {
    let plane = FacePlane::new(face, p, q)?;
    let (pp, dp) = plane.to_plane(p, tp)?;
    let (qq, dq) = plane.to_plane(q, tq)?;
    let (su, sv) = parabola(pp, dp, qq, dq)?;
    // the homogeneous curve's components along e1, e2, e3, then w
    let (c1, c2, c3, w) = match face {
        CurvedFace::Sphere { radius: r, .. } => {
            let uu = mul(&su, &su)?;
            let vv = mul(&sv, &sv)?;
            let (u4, v4) = (raise(&su, 4)?, raise(&sv, 4)?);
            let w: Vec<f64> = uu.iter().zip(&vv).map(|(x, y)| 1.0 + x + y).collect();
            let c1 = u4.iter().map(|x| r * 2.0 * x).collect();
            let c2 = v4.iter().map(|x| r * 2.0 * x).collect();
            let c3 = uu.iter().zip(&vv).map(|(x, y)| r * (1.0 - x - y)).collect();
            (c1, c2, c3, w)
        }
        CurvedFace::Round {
            radius: r, slope, ..
        } => {
            let tt = mul(&su, &su)?;
            let sw: Vec<f64> = tt.iter().map(|x| 1.0 + x).collect();
            let one_minus: Vec<f64> = tt.iter().map(|x| 1.0 - x).collect();
            let two_t = raise(&[2.0 * su[0], 2.0 * su[1], 2.0 * su[2]], 4)?;
            let hw = mul(&sv, &sw)?;
            if slope == 0.0 {
                // the axial coordinate: the quartic with h W's end values and derivatives
                // (h W is of degree 6), its middle coefficient its neighbours' mean
                let &[h0, h1, .., h5, h6] = hw.as_slice() else {
                    return Err(SpringWhy::Weight);
                };
                let c31 = h0 + (h1 - h0) * 6.0 / 4.0;
                let c33 = h6 - (h6 - h5) * 6.0 / 4.0;
                let c3 = vec![h0, c31, 0.5 * (c31 + c33), c33, h6];
                (
                    one_minus.iter().map(|x| x * r).collect(),
                    two_t.iter().map(|x| x * r).collect(),
                    c3,
                    sw,
                )
            } else {
                let rho = [r + slope * sv[0], r + slope * sv[1], r + slope * sv[2]];
                (
                    mul(&rho, &one_minus)?,
                    mul(&rho, &two_t)?,
                    hw,
                    raise(&sw, 6)?,
                )
            }
        }
    };
    let (c1, c2, c3): (Vec<f64>, Vec<f64>, Vec<f64>) = (c1, c2, c3);
    if [c1.len(), c2.len(), c3.len()] != [w.len(); 3] {
        return Err(SpringWhy::Weight);
    }
    let mut points = Vec::with_capacity(w.len());
    for (((&wi, &x1), &x2), &x3) in w.iter().zip(&c1).zip(&c2).zip(&c3) {
        if !(wi > 0.0) {
            return Err(SpringWhy::Weight);
        }
        let x = plane.o * wi + plane.e1 * x1 + plane.e2 * x2 + plane.e3 * x3;
        points.push([x.x, x.y, x.z, wi]);
    }
    Ok(SpringNet {
        plane,
        su,
        sv,
        points,
    })
}

/// A face at a setback corner, as its spring and its partials are made on it: a plane, or a
/// curved face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum SpringFace {
    /// The plane through `point` of the unit `normal`.
    Plane {
        /// A point of it.
        point: Point3,
        /// Its unit normal.
        normal: Vec3,
    },
    /// A cylinder, cone or sphere.
    Curved(CurvedFace),
}

/// One half of a spring, from its rail end (`curve[0]`) to the base point, its last
/// coefficient (the pin's `SpringHalf`).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct SpringHalf {
    /// Its homogeneous Bernstein coefficients `(w X, w)`: degree 2 on a plane, 4 on a
    /// cylinder or a sphere, 6 on a cone.
    pub curve: Vec<[f64; 4]>,
    /// Two homogeneous polynomials along it that with the half span the face's tangent plane
    /// there projectively: the face's parametric partials along the parameter-plane parabola
    /// (a plane's two directions, degree 0; a cylinder's circumferential direction, 4, and
    /// its axis, 0; a cone's circumferential direction and generator, 4 and 4; a sphere's
    /// stereographic partials, 2 and 2). A column next to the half is G1 to the face exactly
    /// where it differs from the half by `alpha T1 + beta T2 + gamma H` (Hahn's connecting
    /// functions).
    pub partials: [Vec<[f64; 4]>; 2],
}

/// The spring on `face` from `p` to `q` (a plane's the parameter-plane parabola itself,
/// degree 2; a curved face's [`spring_on`]'s), split at its middle into its halves from `p`
/// and from `q`, each with the face's partials along it (the pin's `spring_curve`'s
/// `from_p` and `from_q`).
pub(crate) fn spring_halves(
    face: SpringFace,
    p: Point3,
    tp: Vec3,
    q: Point3,
    tq: Vec3,
) -> Result<[SpringHalf; 2], SpringWhy> {
    let (curve, su, sv, partials): (Vec<[f64; 4]>, [f64; 3], [f64; 3], Partials) = match face {
        SpringFace::Plane { point, normal } => {
            let e3 = unit(normal).ok_or(SpringWhy::Frame)?;
            let d = q - p;
            let e1 = unit(d - e3 * d.dot(e3)).ok_or(SpringWhy::Frame)?;
            let e2 = e3.cross(e1);
            let to = |x: Point3, t: Vec3| {
                let u = x - point;
                ([u.dot(e1), u.dot(e2)], [t.dot(e1), t.dot(e2)])
            };
            let ((pp, dp), (qq, dq)) = (to(p, tp), to(q, tq));
            let (su, sv) = parabola(pp, dp, qq, dq)?;
            let curve = su
                .iter()
                .zip(&sv)
                .map(|(&a, &b)| {
                    let x = point + e1 * a + e2 * b;
                    [x.x, x.y, x.z, 1.0]
                })
                .collect();
            (curve, su, sv, Partials::Plane(e1, e2))
        }
        SpringFace::Curved(face) => {
            let net = spring_net(face, p, tp, q, tq)?;
            (net.points, net.su, net.sv, Partials::Curved(net.plane))
        }
    };
    let d = curve.len().checked_sub(1).ok_or(SpringWhy::Weight)?;
    // the halves at 1/2 (de Casteljau), the second from q
    let mut left = Vec::with_capacity(d + 1);
    let mut right = Vec::with_capacity(d + 1);
    let mut work = curve;
    for k in 0..=d {
        let (Some(&first), Some(&last)) = (work.first(), work.get(d - k)) else {
            return Err(SpringWhy::Weight);
        };
        left.push(first);
        right.push(last);
        for i in 0..d - k {
            let (Some(&a), Some(&b)) = (work.get(i), work.get(i + 1)) else {
                return Err(SpringWhy::Weight);
            };
            if let Some(slot) = work.get_mut(i) {
                for ((sc, ac), bc) in slot.iter_mut().zip(a).zip(b) {
                    *sc = 0.5 * ac + 0.5 * bc;
                }
            }
        }
    }
    // the parameter-plane parabola split likewise, the face's partials along each half
    let [u0, u1, u2] = su;
    let [v0, v1, v2] = sv;
    let ul = [u0, 0.5 * (u0 + u1), 0.25 * (u0 + 2.0 * u1 + u2)];
    let vl = [v0, 0.5 * (v0 + v1), 0.25 * (v0 + 2.0 * v1 + v2)];
    let ur = [u2, 0.5 * (u1 + u2), ul[2]];
    let vr = [v2, 0.5 * (v1 + v2), vl[2]];
    Ok([
        SpringHalf {
            curve: left,
            partials: partials.along(ul, vl)?,
        },
        SpringHalf {
            curve: right,
            partials: partials.along(ur, vr)?,
        },
    ])
}

/// The parameter-plane parabola `(P^, X^, Q^)` from `pp` along `dp` to `qq` along `dq`, `X^`
/// where `P^ + a dP^` meets `Q^ - b dQ^` (`a, b > 0`): its `u` and `v` coefficients.
fn parabola(
    pp: [f64; 2],
    dp: [f64; 2],
    qq: [f64; 2],
    dq: [f64; 2],
) -> Result<([f64; 3], [f64; 3]), SpringWhy> {
    let det = dp[0] * dq[1] - dp[1] * dq[0];
    // the pin's `EFF_ZERO`
    if !(det.abs() > 1e-12) {
        return Err(SpringWhy::Parallel);
    }
    let r0 = qq[0] - pp[0];
    let r1 = qq[1] - pp[1];
    let a = (r0 * dq[1] - r1 * dq[0]) / det;
    let b = (dp[0] * r1 - dp[1] * r0) / det;
    if !(a > 0.0) || !(b > 0.0) {
        return Err(SpringWhy::Behind);
    }
    Ok((
        [pp[0], pp[0] + a * dp[0], qq[0]],
        [pp[1], pp[1] + a * dp[1], qq[1]],
    ))
}

/// How a face's partials along a parameter-plane parabola are made (the pin's
/// `FacePlane::partials`).
#[derive(Debug, Clone, Copy)]
enum Partials {
    /// A plane's two directions.
    Plane(Vec3, Vec3),
    /// A curved face's, in its parameter plane's frame.
    Curved(FacePlane),
}

impl Partials {
    /// The partials along the parabola `(cu, cv)`.
    fn along(self, cu: [f64; 3], cv: [f64; 3]) -> Result<[Vec<[f64; 4]>; 2], SpringWhy> {
        let dir = |v: Vec3| [v.x, v.y, v.z, 0.0];
        let plane = match self {
            Self::Plane(e1, e2) => return Ok([vec![dir(e1)], vec![dir(e2)]]),
            Self::Curved(plane) => plane,
        };
        let (o, e1, e2, e3) = (plane.o, plane.e1, plane.e2, plane.e3);
        match plane.face {
            CurvedFace::Sphere { radius: r, .. } => {
                // S(a, b) = O (1 + a^2 + b^2) + R (2 a e1 + 2 b e2 + (1 - a^2 - b^2) m),
                // w = 1 + a^2 + b^2: S_a = (2 a O + R (2 e1 - 2 a m), 2 a), S_b likewise
                let partial = |c: [f64; 3], e: Vec3| {
                    c.iter()
                        .map(|&da| {
                            let x = o * (2.0 * da) + (e * 2.0 - e3 * (2.0 * da)) * r;
                            [x.x, x.y, x.z, 2.0 * da]
                        })
                        .collect()
                };
                Ok([partial(cu, e1), partial(cv, e2)])
            }
            CurvedFace::Round { slope, .. } => {
                // the circumferential direction -2 t e1 + (1 - t^2) e2 (degree 4), and the
                // cylinder's axis or the cone's generator
                // kappa (1 - t^2) e1 + 2 kappa t e2 + (1 + t^2) e3 (degree 4)
                let tt = mul(&cu, &cu)?;
                let t4 = raise(&cu, 4)?;
                let around = t4
                    .iter()
                    .zip(&tt)
                    .map(|(&t, &t2)| dir(e1 * (-2.0 * t) + e2 * (1.0 - t2)))
                    .collect();
                let along = if slope == 0.0 {
                    vec![dir(e3)]
                } else {
                    t4.iter()
                        .zip(&tt)
                        .map(|(&t, &t2)| {
                            dir(e1 * (slope * (1.0 - t2))
                                + e2 * (2.0 * slope * t)
                                + e3 * (1.0 + t2))
                        })
                        .collect()
                };
                Ok([around, along])
            }
        }
    }
}

#[cfg(test)]
mod tests;
