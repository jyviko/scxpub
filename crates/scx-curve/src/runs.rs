// Written for solidcorex. Apache-2.0.
//! Whether a curve comes near another in one run at most (research 88, curve port slice
//! 19): the pin's WR-647 certificates that a contact of two curves is their only one, for
//! the places [`Curve::proved_places`] cannot settle (a touch, a crossing at a small angle).
//!
//! A function of the other curve's parameter that every point near this curve keeps small
//! proves it: where the function is strictly monotone over the range, the parameters at which
//! it is within any bound form one interval, so the points within any distance of this curve
//! do too; where it is strictly convex, they do for a bound it does not dip below.
//!
//! - **A conic.** A point within `d` of an ellipse with semi-axes `a`, `b` about `c` (axes
//!   `X`, `Y`) has `|G| ≤ 2ρ + ρ²`, `ρ = d / min(a, b)`, where `G(x) = ((x − c)·X / a)² +
//!   ((x − c)·Y / b)² − 1` (the cylinder through the ellipse). The other curve meets it in one
//!   run where `G` along it is strictly monotone.
//! - **A line.** A point within `d` of the line through `q` has `|g| ≤ d`,
//!   where `g(u) = n·(x(u) − q)` for a unit `n` square to the line, taken along the part of the
//!   other curve's second derivative across the line at the middle of the range, where a touch
//!   bends away. Where `g` is strictly convex the points with `g ≤ d` are one run. Those with
//!   `|g| ≤ d` are the same run where `g` is never below `−d`, and one run too where `g` is
//!   already below `−d` at an end of the range (a crossing at a small angle). Elsewhere `g` dips
//!   through the line and comes back: two meetings.
//! - **A touch of a conic.** Where the other curve touches the conic, `G`
//!   along it is not monotone, but it is strictly convex (or concave) with a least (greatest)
//!   value: one run in the same way where `G` is never below `−ε` (never above `ε`), `ε = 2ρ −
//!   ρ²`, `ρ = d / max(a, b)`: a point of the plane with `|G| ≤ ε` is within `d` of the conic.
//!
//! **The other directions.** `G` and `g` read the curve in one plane, or across the line in one
//! direction. A cubic whose `g` stays within the reach can leave the line square to it and come
//! back twice. So the curve must also keep within an eighth of the reach of the conic's plane
//! (of the plane through the line along `n`), or move one way through it ([`flat`]). And the
//! conic and the line are read whole, where the curve asked may end: the other must keep to one
//! side of such an end, keep by it as closely, or move one way past it ([`turns_back`]), or it may round the end and
//! come near again. Between two points of the run proved so the curve strays from this one by
//! no more than `√2` reaches (moving one way in two directions at once), and in one plane by no
//! more than the reach.
//!
//! **Corners.** The sign of a second derivative says nothing at a knot repeated as often as the
//! degree, where the slope may jump: a function convex on both sides of it is not convex across
//! it where the slope goes from rising to falling, and two bowls with a peak between them are
//! two touches (row PF8438). A largest value between two points of one run would be at such a
//! peak, so the runs either side are one where the function there is still within the bound, as
//! at a joint of a circle held as a NURBS curve that a line touches: its slopes there are nought
//! to the rounding, and so is the function. Elsewhere such a peak is refused. A monotone
//! function needs no such care: it is continuous, and its slope keeps its sign on both sides.
//!
//! The slope or the second derivative is enclosed over the range, cut into 1, 2, 4, … equal
//! pieces up to [`MAX_SLOPE_PIECES`], and must keep one strict sign over all of them.
//!
//! | pin (`curve/curve/p8.rs`) | here |
//! |---|---|
//! | `curves_meet_at_most_once`'s cone test and `subdivision_parts` | [`Curve::proved_places`]: the tangent cones of the pieces left part |
//! | `conic_parts` (an ellipse, or its parallel projection, against a B-spline): the Bezier coefficients of `w² G` along the other strictly increase or decrease in turn | a circle or ellipse against any curve: `G`'s slope along it enclosed |
//! | `touch_is_alone` (a line or degree 1 span against a B-spline or Hermite cubic): `g`'s second derivative coefficients at least `κ > 0` | a line (or a curve that is one) against any curve: `g''` enclosed, and `g` bounded below by its tangent where it is least |
//! | `touch_is_alone`'s run within the meeting zero no longer than the tolerance | not needed: [`Curve::meetings`] gives a place's contact as one point, and an overlap shorter than a place is one point |
//! | none: the pin's search finds a touch of two conics (its `global_curve_intersect`), unproved | [`Curve::one_run`]: `G`'s second derivative and its value along the other enclosed |
//! | `touch_is_alone` refuses a curve not C1 inside its stretch | a corner is refused only where the function peaks there past the bound |
//! | `StretchSpline`, the rounding sums | interval enclosures of the derivatives (`Curve::enclose_derivs_over`) |

use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::jet::CurveJet;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use crate::{Curve, Line};

/// The most pieces a range is cut into (the pin's `MAX_SLOPE_PIECES`, bounded work).
const MAX_SLOPE_PIECES: u32 = 64;

impl Curve {
    /// Whether the points of `other` over `other_over` within `reach` of this curve over
    /// `over`, a line, a circle or an ellipse, are proved to lie in one run of `other`'s
    /// parameter (module docs): `other` moves monotonically along the conic's quadratic, or
    /// touches the conic or the line, it does not leave to the side and come back, and it does
    /// not turn back past an end of `over`. `false` proves nothing, as for a curve of another
    /// kind or a `reach` not above zero.
    #[must_use]
    pub fn one_run(&self, over: Extent1d, other: &Self, other_over: Extent1d, reach: f64) -> bool {
        let (a, b) = (other_over.min(), other_over.max());
        if !(a.is_finite() && b.is_finite() && a < b && reach > 0.0 && reach.is_finite()) {
            return false;
        }
        if let Some(line) = self.as_line() {
            return bends_off(&line, other, [a, b], reach)
                && !turns_back(self, over, other, [a, b], reach);
        }
        let Some((centre, x, y, sx, sy)) = self.conic_axes() else {
            return false;
        };
        let conic = (centre, x, y, sx, sy);
        (along_conic(conic, other, [a, b]) || touches_conic(conic, other, [a, b], reach))
            && flat(other, [a, b], centre, x.cross(y), reach)
            && !turns_back(self, over, other, [a, b], reach)
    }

    /// A circle's or an ellipse's centre, unit axes and semi-axes.
    fn conic_axes(&self) -> Option<(Point3, Vec3, Vec3, f64, f64)> {
        let (centre, x, y, sx, sy) = match self {
            Self::Circle(c) => {
                let r = c.radius().mm();
                (c.frame().origin(), *c.frame().x(), *c.frame().y(), r, r)
            }
            Self::Ellipse(e) => (
                e.frame().origin(),
                *e.frame().x(),
                *e.frame().y(),
                e.semi_x().mm(),
                e.semi_y().mm(),
            ),
            _ => return None,
        };
        (sx > 0.0 && sy > 0.0).then_some((centre, x, y, sx, sy))
    }
}

/// A conic's centre, unit axes and semi-axes.
type Conic = (Point3, Vec3, Vec3, f64, f64);

/// Whether `other` over `[a, b]` moves monotonically along the conic's quadratic.
fn along_conic((centre, x, y, sx, sy): Conic, other: &Curve, [a, b]: [f64; 2]) -> bool {
    // G' = 2 ((x − c)·X (x′·X) / a² + (x − c)·Y (x′·Y) / b²), the 2 left out
    one_sign(a, b, &|t| {
        let j = other.enclose_derivs_over::<1>(t);
        let r = less(j.point, centre);
        let [v] = j.d;
        let part = |axis: Vec3, s: f64| {
            let s2 = Ivl::from(s).mul_ulp(Ivl::from(s));
            dot(r, axis).mul_ulp(dot(v, axis)).div_ulp(s2)
        };
        Some(part(x, sx).add_ulp(part(y, sy)))
    })
}

/// Whether the conic's quadratic along `other` over `[a, b]` bends one way, does not pass the
/// bound on the side it bends from, and has no peak at a corner past it.
fn touches_conic(
    (centre, x, y, sx, sy): Conic,
    other: &Curve,
    [a, b]: [f64; 2],
    reach: f64,
) -> bool {
    // within the reach: 2ρ − ρ², ρ over the greater axis, at most the whole way to the
    // centre; past it: 2ρ + ρ², ρ over the lesser
    let two = Ivl::from(2.0);
    let rho = Ivl::from((reach / sx.max(sy)).min(1.0));
    let within = two.mul_ulp(rho).sub_ulp(rho.mul_ulp(rho)).lo;
    let rho = Ivl::from(reach).div_ulp(Ivl::from(sx.min(sy)));
    let past = two.mul_ulp(rho).add_ulp(rho.mul_ulp(rho)).hi;
    if !(within > 0.0 && past.is_finite()) {
        return false;
    }
    let (s2x, s2y) = (
        Ivl::from(sx).mul_ulp(Ivl::from(sx)),
        Ivl::from(sy).mul_ulp(Ivl::from(sy)),
    );
    // G'' / 2 over a piece, r = x − c:
    // ((x′·X)² + (r·X)(x″·X)) / a² + ((x′·Y)² + (r·Y)(x″·Y)) / b²
    let bend = |t: Ivl| {
        let j = other.enclose_derivs_over::<2>(t);
        let r = less(j.point, centre);
        let [v, w] = j.d;
        let part = |axis: Vec3, s2: Ivl| {
            let va = dot(v, axis);
            va.mul_ulp(va)
                .add_ulp(dot(r, axis).mul_ulp(dot(w, axis)))
                .div_ulp(s2)
        };
        part(x, s2x).add_ulp(part(y, s2y))
    };
    let concave = if all_pieces(a, b, &|t| bend(t).lo > 0.0) {
        false
    } else if all_pieces(a, b, &|t| bend(t).hi < 0.0) {
        true
    } else {
        return false;
    };
    // G = (r·X)² / a² + (r·Y)² / b² − 1 and G', upside down where G is concave
    let read = |j: &CurveJet<1, Ivl>| {
        let r = less(j.point, centre);
        let [v] = j.d;
        let part = |axis: Vec3, s2: Ivl| {
            let ra = dot(r, axis);
            (
                ra.mul_ulp(ra).div_ulp(s2),
                two.mul_ulp(ra.mul_ulp(dot(v, axis))).div_ulp(s2),
            )
        };
        let ((gx, dx), (gy, dy)) = (part(x, s2x), part(y, s2y));
        let (g, slope) = (gx.add_ulp(gy).sub_ulp(Ivl::from(1.0)), dx.add_ulp(dy));
        if concave { (-g, -slope) } else { (g, slope) }
    };
    one_dip(other, [a, b], within, past, &read)
}

/// How far to the side a curve may lie along one run, as a part of the reach: a point within
/// the reach in the plane is then within 1.008 reaches.
const ASIDE: f64 = 0.125;

/// Whether `other` over `[a, b]` is proved not to leave the plane through `q` square to the
/// unit `m` and come back: it keeps within [`ASIDE`] of the reach of it, or moves one way
/// through it.
fn flat(other: &Curve, [a, b]: [f64; 2], q: Point3, m: Vec3, reach: f64) -> bool {
    all_pieces(a, b, &|t| {
        let mid = t.lo + (t.hi - t.lo) / 2.0;
        let half = (Ivl::from(t.hi) - Ivl::from(mid)).hull(Ivl::from(t.lo) - Ivl::from(mid));
        let [v] = other.enclose_derivs_over::<1>(t).d;
        let at = other
            .jet_over::<Ivl, 0>(Ivl::from(mid), Approach::Above)
            .point;
        let off = dot(less(at, q), m).add_ulp(dot(v, m).mul_ulp(half));
        off.mag() <= ASIDE * reach
    }) || one_sign(a, b, &|t| {
        let [v] = other.enclose_derivs_over::<1>(t).d;
        Some(dot(v, m))
    })
}

/// Whether `other` over `[a, b]` may pass an end of `curve` over `over` and turn back to it:
/// at an end, it is neither proved to keep to one side of the plane square to `curve` there
/// nor to be [`flat`] about it, as one that crosses there squarely is. A closed curve has no ends.
fn turns_back(curve: &Curve, over: Extent1d, other: &Curve, [a, b]: [f64; 2], reach: f64) -> bool {
    let ends = [over.min(), over.max()].map(|t| curve.jet::<1>(t, Approach::Above));
    let [first, last] = &ends;
    if first.point.distance(last.point) <= reach {
        return false;
    }
    !ends.iter().all(|end| {
        let [d] = end.d;
        let t = d * (1.0 / d.length());
        flat(other, [a, b], end.point, t, reach)
            || one_sign(a, b, &|x| {
                Some(dot(
                    less(other.enclose_derivs_over::<1>(x).point, end.point),
                    t,
                ))
            })
    })
}

/// [`Curve::one_run`] of a line without its ends: `other` over `[a, b]` bends away from `line`
/// all along
/// (module docs).
fn bends_off(line: &Line, other: &Curve, [a, b]: [f64; 2], reach: f64) -> bool {
    let mid = other.jet::<2>(a + (b - a) / 2.0, Approach::Above);
    let d = line.direction();
    let [_, bend] = mid.d;
    let across = bend - d * (bend.dot(d) / d.dot(d));
    let n = across * (1.0 / across.length());
    if !(n.is_finite() && n.length() > 0.0) {
        return false;
    }
    let side = n.cross(d * (1.0 / d.length()));
    let convex = one_sign(a, b, &|t| {
        let [_, x2] = other.enclose_derivs_over::<2>(t).d;
        Some(dot(x2, n))
    });
    if !convex {
        return false;
    }
    // from the line's point beside the range, so that `n`, square to the line to its rounding,
    // reads a point on it as nought to the rounding of the coordinates
    let start = line.origin();
    let q = start + d * ((mid.point - start).dot(d) / d.dot(d));
    let read = |j: &CurveJet<1, Ivl>| {
        let [v] = j.d;
        (dot(less(j.point, q), n), dot(v, n))
    };
    let slack = gamma(16) * (start.to_vec().length() + q.to_vec().length() + reach)
        + gamma(16) * mid.point.to_vec().length();
    let (within, past) = (reach - slack, reach + slack);
    if within.is_nan() || within <= 0.0 {
        return false;
    }
    one_dip(other, [a, b], within, past, &read) && flat(other, [a, b], q, side, reach)
}

/// Whether the points of `curve` over `[a, b]` at which a function is within its bound lie in
/// one run (module docs). `read` gives its value and slope, convex between the corners of
/// `curve`; at most `within` in size is within the bound, more than `past` is past it.
fn one_dip(
    curve: &Curve,
    [a, b]: [f64; 2],
    within: f64,
    past: f64,
    read: &dyn Fn(&CurveJet<1, Ivl>) -> (Ivl, Ivl),
) -> bool {
    let cuts = corners(curve, a, b);
    let peaks = peaks(curve, &cuts, within, read);
    if peaks == Peaks::Past {
        return false;
    }
    let at = |t: f64| read(&curve.jet_over::<Ivl, 1>(Ivl::from(t), Approach::Above));
    if peaks == Peaks::None && (at(a).0.hi < -past || at(b).0.hi < -past) {
        return true;
    }
    let mut from = a;
    for to in cuts.into_iter().chain([b]) {
        // the slope grows from `from` to `to`: close in on where it is nought, and bound the
        // function below by its tangent there (`lo` is never `to`, whose slope from above is
        // the next stretch's)
        let (mut lo, mut hi) = (from, to);
        loop {
            let mid = lo + (hi - lo) / 2.0;
            if !(lo < mid && mid < hi) {
                break;
            }
            if at(mid).1.mid() < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let (value, slope) = at(lo);
        let along = (Ivl::from(to) - Ivl::from(lo)).hull(Ivl::from(from) - Ivl::from(lo));
        let least = value.add_ulp(slope.mul_ulp(along)).lo;
        if least.is_nan() || least < -within {
            return false;
        }
        from = to;
    }
    true
}

/// The knots inside `(a, b)` where a NURBS curve's slope may jump: those repeated as often as
/// its degree. It is continuous there ([`scx_nurbs::KnotVector::check_continuous`]).
fn corners(curve: &Curve, a: f64, b: f64) -> Vec<f64> {
    let Curve::Nurbs(n) = curve else {
        return Vec::new();
    };
    let (kv, domain) = (n.knot_vector(), n.knot_vector().domain());
    kv.breakpoints_from(a)
        .take_while(|&(k, _)| k < b)
        .filter(|&(k, times)| a < k && domain.min() < k && k < domain.max() && times >= kv.degree())
        .map(|(k, _)| k)
        .collect()
}

/// What a function convex between a curve's corners does at them ([`peaks`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Peaks {
    /// At none does it go from rising to falling: once it rises it goes on rising.
    None,
    /// It may, but only where it is proved at most the bound.
    Within,
    /// It may where it is not proved within the bound.
    Past,
}

/// Whether a function of `curve`, its value and slope given by `read`, peaks at one of the
/// `corners` past `top` (module docs).
fn peaks(
    curve: &Curve,
    corners: &[f64],
    top: f64,
    read: &dyn Fn(&CurveJet<1, Ivl>) -> (Ivl, Ivl),
) -> Peaks {
    let mut found = Peaks::None;
    for &k in corners {
        let side = |s: Approach| read(&curve.jet_over::<Ivl, 1>(Ivl::from(k), s));
        let ((value, before), (_, after)) = (side(Approach::Below), side(Approach::Above));
        if before.hi <= 0.0 || after.lo >= 0.0 {
            continue;
        }
        if value.hi.is_nan() || value.hi > top {
            return Peaks::Past;
        }
        found = Peaks::Within;
    }
    found
}

/// Whether `f` holds over every piece of `[a, b]` cut into 1, 2, 4, … equal pieces, for some
/// cut up to [`MAX_SLOPE_PIECES`].
fn all_pieces(a: f64, b: f64, f: &dyn Fn(Ivl) -> bool) -> bool {
    let mut m = 1;
    while m <= MAX_SLOPE_PIECES {
        let at = |k: u32| {
            if k == m {
                b
            } else {
                a + (b - a) * f64::from(k) / f64::from(m)
            }
        };
        if (0..m).all(|i| f(Ivl::new(at(i), at(i + 1)))) {
            return true;
        }
        m *= 2;
    }
    false
}

/// Whether `f` over `[a, b]`, cut into 1, 2, 4, … equal pieces, is enclosed away from 0 with
/// one sign over every piece.
fn one_sign(a: f64, b: f64, f: &dyn Fn(Ivl) -> Option<Ivl>) -> bool {
    let mut m = 1;
    while m <= MAX_SLOPE_PIECES {
        let mut side = 0.0_f64;
        let mut held = true;
        for i in 0..m {
            let at = |k: u32| {
                if k == m {
                    b
                } else {
                    a + (b - a) * f64::from(k) / f64::from(m)
                }
            };
            let Some(v) = f(Ivl::new(at(i), at(i + 1))) else {
                return false;
            };
            let s = if v.lo > 0.0 {
                1.0
            } else if v.hi < 0.0 {
                -1.0
            } else {
                held = false;
                break;
            };
            if side != 0.0 && s != side {
                // a strict sign change: no finer cut joins the two
                return false;
            }
            side = s;
        }
        if held {
            return true;
        }
        m *= 2;
    }
    false
}

/// `v·n`, enclosed.
fn dot(v: Vec3<Ivl>, n: Vec3) -> Ivl {
    v.x.mul_ulp(Ivl::from(n.x))
        .add_ulp(v.y.mul_ulp(Ivl::from(n.y)))
        .add_ulp(v.z.mul_ulp(Ivl::from(n.z)))
}

/// `p − c`, enclosed.
fn less(p: Point3<Ivl>, c: Point3) -> Vec3<Ivl> {
    Vec3::new(
        p.x.sub_ulp(Ivl::from(c.x)),
        p.y.sub_ulp(Ivl::from(c.y)),
        p.z.sub_ulp(Ivl::from(c.z)),
    )
}
