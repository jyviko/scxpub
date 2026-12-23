// Written for solidcorex. Apache-2.0.
//! Gap closure for a use with a recorded accuracy (research 72 §14.17; the pin's #16735).
//!
//! A pcurve recorded with an accuracy runs within that bound of its edge's curve, not on
//! it, so two faces of an edge leave a gap between them and the divergence theorem's fields
//! leak through it, to first order in the bound and differently for each origin. The face is
//! closed onto the edges instead, so the faces share the edges' curves and the vertices
//! exactly and bound one closed surface:
//!
//! - along each such use, a **strip**: the ruled surface from the pcurve's image `P(t)` to
//!   the edge's curve `E(t)` at the same `t`. A use's pcurve runs over the edge's own
//!   interval, so `t` is the correspondence the record states and no nearest-point search
//!   is made (the pin marches a grid of nearest points because its trims have no such
//!   promise);
//! - at each corner of the loop next to such a use, a **fan** over the polygon `P_end`,
//!   `E_end`, the vertex, `E_start`, `P_start`, from its centroid.
//!
//! Both are the flux of the volume integrands through a surface the face's boundary does not
//! reach, so only the volume terms ([`Set::volume_start`]) take them; the area is the face's
//! own. An edge with a recorded accuracy on any of its uses, or on itself, is closed on all of them
//! ([`crate::face::closing`]), an exact one by a strip of no width; an edge with none gets
//! nothing.
//!
//! The strip is integrated along `t` by the face's own step control (a tenth of the
//! accuracy, its estimate in the face's error); both are polynomial of degree 4 across the
//! ruling and so taken there by the 3-point Gauss rule, exactly. What the closure cannot
//! count is the tube between the recorded surface and the closed one, `pi tol^2 L` for a
//! use of length `L` and bound `tol`, and a ball `4/3 pi tol^3` at a corner: each is added
//! to the error by the divergence of each integrand over that volume ([`model_error`]).
//! Where the strip or the corner is found wider than the records say (a use off by more than
//! any of its edge's bounds), that width is taken for `tol`, so the gap shows in the error.

use scx_curve::{Curve, ParamShift};
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::face::{EVAL_ROUNDINGS, POINT_ROUNDINGS, Terms};
use crate::integrand::{FIRST_MONOMIAL, MONOMIALS, Set};
use crate::kronrod::{Fail, MAX_COMPONENTS};
use crate::rounding::gamma;

/// A use's edge, for the strip along it.
#[derive(Clone, Copy)]
pub(crate) struct Strip<'a> {
    /// The edge's curve.
    pub(crate) edge: &'a Curve,
    /// The largest bound recorded on the edge and its uses, in millimetres.
    pub(crate) tol: f64,
    /// The vertex the use starts at, and the one it ends at, in the loop's direction.
    pub(crate) start: Point3,
    pub(crate) end: Point3,
    /// What the edge's point is summed from, per axis ([`EdgeTerms`]).
    pub(crate) terms: EdgeTerms,
}

/// What a 3-D edge curve's point is summed from: per axis the terms' size and `gamma` of
/// their roundings. Its point rounds at that size however close it runs to the face's
/// image, so the strip between them, a few roundings wide where the two are close, is
/// noise at that size and halving cannot resolve it (88 `PF99`).
#[derive(Clone, Copy)]
pub(crate) struct EdgeTerms {
    size: Vec3,
    rounds: f64,
}

impl EdgeTerms {
    /// A NURBS curve: a convex combination of its control points, the largest per axis,
    /// with its de Boor steps' roundings (two products and a sum each) and a rational
    /// one's division, as a net's ([`Terms`]). A conic: its centre plus its largest
    /// semi-axis, with a curved analytic surface's point roundings. A line or an open
    /// conic: the point's own size.
    pub(crate) fn of(curve: &Curve) -> Self {
        let curved = |o: Point3, r: f64| Self {
            size: Vec3::new(o.x.abs() + r, o.y.abs() + r, o.z.abs() + r),
            rounds: gamma(POINT_ROUNDINGS),
        };
        match curve {
            Curve::Nurbs(c) => {
                let size = c
                    .points()
                    .iter()
                    .fold(Vec3::new(0.0, 0.0, 0.0), |m: Vec3, p| {
                        let [x, y, z]: [f64; 3] = *p;
                        Vec3::new(m.x.max(x.abs()), m.y.max(y.abs()), m.z.max(z.abs()))
                    });
                let rounds = u32::try_from(3 * c.degree() + 4).unwrap_or(u32::MAX);
                Self {
                    size,
                    rounds: gamma(rounds),
                }
            }
            Curve::Circle(c) => curved(c.frame().origin(), c.radius().mm()),
            Curve::Ellipse(e) => curved(e.frame().origin(), e.semi_x().mm().max(e.semi_y().mm())),
            _ => Self {
                size: Vec3::new(0.0, 0.0, 0.0),
                rounds: gamma(POINT_ROUNDINGS),
            },
        }
    }

    /// Per axis, the rounding of the point `e`.
    fn rounding(self, e: Point3) -> Vec3 {
        let s = self.size;
        Vec3::new(s.x.max(e.x.abs()), s.y.max(e.y.abs()), s.z.max(e.z.abs())) * self.rounds
    }
}

/// `surface` moved by `-reference`, for the strips of a face far from the origin; `None` for
/// a kind that is not moved here (a net is by [`crate::face`]'s own local frame).
///
/// A strip is as wide as the pcurve stands off its edge, often a few roundings. In the world
/// both rails round at the body's distance from the origin, 2e-9 at 1e7, so the strip is that
/// rounding and not the gap: along a rod's rims, 63 mm at a lever of 10, 5e-7 mm3 (PF7347).
/// The two frames' origins are less the reference first, once each and with no rounding for
/// frames near the body, and the rails then round at the body's size, as at the origin.
pub(crate) fn surface_about(surface: &Surface, reference: Vec3) -> Option<Surface> {
    match surface {
        Surface::Plane(_)
        | Surface::Cylinder(_)
        | Surface::Cone(_)
        | Surface::Sphere(_)
        | Surface::Torus(_) => {
            let moved = surface.transformed(&Affine::translation(-reference));
            moved.ok().map(|(s, _)| s)
        }
        _ => None,
    }
}

/// An edge's curve moved by `-reference` on the same parameter, as [`surface_about`].
pub(crate) fn edge_about(edge: &Curve, reference: Vec3) -> Option<Curve> {
    let (moved, shift) = edge.transformed(&Affine::translation(-reference)).ok()?;
    (shift == ParamShift::NONE).then_some(moved)
}

/// The 3-point Gauss rule's nodes and weights on `[-1, 1]`.
const GAUSS3: [(f64, f64); 3] = [
    (-0.774_596_669_241_483_377_035_853_079_956_480, 5.0 / 9.0),
    (0.0, 8.0 / 9.0),
    (0.774_596_669_241_483_377_035_853_079_956_480, 5.0 / 9.0),
];

/// `weight` times the volume terms of `set` at `x` (about the reference) with area vector
/// `n`, added to `out`.
fn add(set: Set, x: Vec3, n: Vec3, weight: f64, out: &mut [f64]) {
    let len = set.len();
    let mut at = [0.0; MAX_COMPONENTS];
    set.eval(x, n, at.get_mut(..len).unwrap_or_default());
    for (o, a) in out.iter_mut().zip(&at).take(len).skip(set.volume_start()) {
        *o += weight * a;
    }
}

/// The ruled patch `X = (1 - w) a + w c` of rails `a(t)`, `c(t)` with derivatives `da`, `dc`,
/// at one `t`, its area vector `X_t x X_w`, over `w` in `[0, 1]`, times `weight`.
fn ruled(set: Set, a: Vec3, da: Vec3, c: Vec3, dc: Vec3, weight: f64, out: &mut [f64]) {
    let xw = c - a;
    for (node, wg) in GAUSS3 {
        let w = 0.5 + 0.5 * node;
        let x = a * (1.0 - w) + c * w;
        let xt = da * (1.0 - w) + dc * w;
        add(set, x, xt.cross(xw), 0.5 * wg * weight, out);
    }
}

/// The rounding of [`ruled`]'s value, into `out`, its rails' points each off by up to `d`
/// per axis (both together): each node's point by up to `d`, and the ruling `c - a` by up
/// to `d`, carried through the area vector `X_t x X_w` with the cross product's own, moved
/// through each component ([`Set::rounding`]). Where the rails run a few roundings apart
/// the ruling is mostly rounding, and so is the value.
fn ruled_rounding(
    set: Set,
    (a, da): (Vec3, Vec3),
    (c, dc): (Vec3, Vec3),
    d: Vec3,
    out: &mut [f64],
) {
    let len = set.len();
    let ab = |v: Vec3| Vec3::new(v.x.abs(), v.y.abs(), v.z.abs());
    let xw = c - a;
    let b = ab(xw);
    let g2 = gamma(2);
    for (node, wg) in GAUSS3 {
        let w = 0.5 + 0.5 * node;
        let x = a * (1.0 - w) + c * w;
        let xt = da * (1.0 - w) + dc * w;
        let t = ab(xt);
        let dn = Vec3::new(
            t.y * d.z + t.z * d.y + g2 * (t.y * b.z + t.z * b.y),
            t.z * d.x + t.x * d.z + g2 * (t.z * b.x + t.x * b.z),
            t.x * d.y + t.y * d.x + g2 * (t.x * b.y + t.y * b.x),
        );
        let mut at = [0.0; MAX_COMPONENTS];
        let mut along = [0.0; MAX_COMPONENTS];
        set.rounding(
            (x, xt.cross(xw)),
            (d, dn),
            Vec3::new(0.0, 0.0, 0.0),
            gamma(EVAL_ROUNDINGS),
            at.get_mut(..len).unwrap_or_default(),
            along.get_mut(..len).unwrap_or_default(),
        );
        for (o, r) in out.iter_mut().zip(&at).take(len).skip(set.volume_start()) {
            *o += 0.5 * wg * r;
        }
    }
}

/// The strip's integrand at `t`, into `out`: minus the flux through the ruled patch from the
/// face's image at `uv` to the edge at `t`, taken along the loop (`duv` the pcurve's
/// derivative and `sign` the use's, in the loop's direction). Minus, because the patch lies
/// beyond the face's boundary, on the side its normal does not point to.
///
/// With `rounding` (the surface's [`Terms`] and the bounds' slice), also the value's
/// rounding from the two points' ([`ruled_rounding`]) and the reference's subtraction.
/// `references` are the reference as the surface's points and as the edge's are read: zero for
/// a rail already moved to it ([`surface_about`], [`edge_about`]). The rounding is stated for
/// the rails in the world whichever way they are read, `reference` being theirs there and the
/// terms the unmoved forms': the corner fans beside the strip are read there and state none.
///
/// Returns the strip's width there, which the records promise is within its `tol`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn strip_at(
    set: Set,
    surface: &Surface,
    strip: &Strip<'_>,
    sign: f64,
    reference: Vec3,
    references: [Vec3; 2],
    (uv, duv): (Point2, Vec2),
    t: f64,
    out: &mut [f64],
    rounding: Option<(Terms, &mut [f64])>,
) -> Result<f64, Fail> {
    let j = surface.jet::<1>(uv, [Approach::Above; 2]);
    let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
        return Err(Fail::NotFinite);
    };
    let e = strip.edge.jet::<1>(t, Approach::Above);
    let [de] = e.d;
    let [face, edge] = references;
    let (p, dp) = (j.point() - face, su * duv.x + sv * duv.y);
    let origin = Point3::new(0.0, 0.0, 0.0);
    let c = (e.point - origin) - edge;
    ruled(set, p, dp, c, de * sign, -1.0, out);
    if let Some((terms, r)) = rounding {
        let ab = |v: Vec3| Vec3::new(v.x.abs(), v.y.abs(), v.z.abs());
        let (at, _) = terms.rounding(j.point() + (reference - face), su, sv);
        let d =
            at + strip.terms.rounding(e.point + (reference - edge)) + (ab(p) + ab(c)) * gamma(1);
        ruled_rounding(set, (p, dp), (c, de * sign), d, r);
    }
    Ok((c - p).length())
}

/// The corner fan over `points` (about the reference): the polygon's triangles from its
/// centroid, each a ruled patch, closing the surface between two uses' strips. Added into
/// `out`.
pub(crate) fn fan(set: Set, points: &[Vec3], out: &mut [f64]) {
    if points.is_empty() {
        return;
    }
    let sum = points.iter().fold(Vec3::new(0.0, 0.0, 0.0), |a, &p| a + p);
    let centre = sum * (1.0 / points.len() as f64);
    let zero = Vec3::new(0.0, 0.0, 0.0);
    for (i, &p) in points.iter().enumerate() {
        let q = points
            .get(i + 1)
            .or_else(|| points.first())
            .copied()
            .unwrap_or(p);
        let side = q - p;
        for (node, wg) in GAUSS3 {
            let t = 0.5 + 0.5 * node;
            // The ruled patch's area vector is minus the polygon's right-hand one.
            ruled(set, centre, zero, p + side * t, side, -0.5 * wg, out);
        }
    }
}

/// The error the closure adds for a volume `volume` at distance at most `reach` from the
/// reference: the divergence theorem over that volume, per component, of `x^a y^b z^c n_z`'s
/// field `(0, 0, x^a y^b z^c)`, whose divergence is `c x^a y^b z^(c-1)`.
pub(crate) fn model_error(set: Set, volume: f64, reach: f64, error: &mut [f64]) {
    let len = set.len();
    for (i, e) in error
        .iter_mut()
        .enumerate()
        .take(len)
        .skip(set.volume_start())
    {
        let m = match set {
            Set::Volume => [0, 0, i as u8],
            _ => MONOMIALS
                .get(i.saturating_sub(FIRST_MONOMIAL))
                .copied()
                .unwrap_or([0, 0, 0]),
        };
        let c = f64::from(m[2]);
        if c > 0.0 {
            let degree = i32::from(m[0] + m[1] + m[2]) - 1;
            *e += c * fmath::powi(reach, degree) * volume;
        }
    }
}
