// Written for solidcorex. Apache-2.0.
//! The four arcs' contacts fitted together over one parameter, and the bound of the fit
//! (module docs of [`super`]).

use scx_brep::op::Cx;
use scx_num::interval::{Ivl, round_up};
use scx_num::jet::Jet2;
use scx_num::taylor_model::TmN;
use scx_num::vector3d::{Point3, Vec3};

use super::error::CircleHullRefusal;
use super::support::{Arc, Tip};
use crate::error::{Defect, MakeError, Refusal};

/// The coefficients of a span's Taylor models: past the cubic's four, enough that the
/// remainder is below the cubic's own deviation.
const TERMS: usize = 8;
/// The most times the sweep is halved. A cubic's deviation falls 16-fold at each halving, so
/// a fit still short of its tolerance here is held by the arithmetic, not by the spans.
const MOST_HALVINGS: u32 = 12;
/// One arc over one span: the cubic's Bernstein coefficients in `q`.
pub(super) type Cubic = [f64; 4];

/// Where an arc's contact stands still, as its rim's first control points inward from there
/// are stored: the end twice, the third and the fourth, all four of weight 1.
///
/// `third - end` and `fourth - end` are whole multiples of one step, and every coordinate is
/// a whole multiple of one power of two that holds it exactly. So the rim's second and third
/// derivatives there are parallel in the stored numbers themselves, not to within rounding: it
/// is a regular curve slowed to a stop. Rounded control points would be a cusp, whose radius
/// falls to zero at the end whatever the size of the rounding.
#[derive(Debug, Clone, Copy)]
pub(super) struct Rest {
    pub(super) end: Point3,
    pub(super) third: Point3,
    pub(super) fourth: Point3,
}

/// One arc over one span.
struct Piece {
    /// `None` where it does not run one way, or its [`Rest`] has no direction left.
    cubic: Option<Cubic>,
    /// Where the span is at the end the contact stands still.
    rest: Option<Rest>,
    /// How far its points are from the contacts at the same parameter.
    within: f64,
}

/// The fit of the four arcs.
#[derive(Debug)]
pub(super) struct Fit {
    /// The ends of the spans, `0` to `1`.
    pub(super) knots: Vec<f64>,
    /// Each arc's cubics, a span each.
    pub(super) rows: [Vec<Cubic>; 4],
    /// Each arc's end where its contact stands still.
    pub(super) rests: [Rest; 4],
    /// The bound of every wall point's distance from the hull's own ruling point (mm).
    pub(super) within: f64,
}

/// What an arc's points may be off by where `q` is exact: its frame's own error and the
/// rounding of the control points written from it. Each is `centre + r (..)` over a weight
/// of at least `1 / (1 + reach^2)`, in under 32 roundings.
fn written(arc: &Arc) -> f64 {
    let c = arc.centre;
    let size = c.x.abs().max(c.y.abs()).max(c.z.abs()) + arc.radius;
    arc.skew + 32.0 * f64::EPSILON * size * (1.0 + arc.reach * arc.reach)
}

/// The [`Rest`] of `arc` whose `q` leaves `q0` as the cubic of Bernstein coefficients `q0`,
/// `q0`, `q0 + e2`, `q0 + e3`, and the bound of how far the curve of its four control points
/// is from the arc's own at the same parameter. `None` where the step rounds to nothing.
///
/// With `W0 = 1 + q0^2` and weights 1 at the end, the arc's homogeneous points from its end
/// are `(2 r e / W0^2) ((1 - q0^2) y - 2 q0 x)` and its weights `1 + 2 q0 e / W0`, each and a
/// term in `e^2`, which begins only at the fifth control point. So the third and fourth are
/// both along the tangent, at `e2 / 5` and `(9 e2 + e3) / 20`. Their ratio is rounded to a
/// fraction, their step to the grid and their weights to 1; what that moves is the bound.
fn rest(arc: &Arc, q0: f64, e2: f64, e3: f64, tol: f64) -> Option<(Rest, f64)> {
    let (r, w0) = (arc.radius, 1.0 + q0 * q0);
    let along = (arc.y * (1.0 - q0 * q0) - arc.x * (2.0 * q0)) * (2.0 * r / (w0 * w0));
    let (l2, l3) = (e2 / 5.0, (9.0 * e2 + e3) / 20.0);
    let (d2, d3) = (along * l2, along * l3);
    let end = arc.point(q0);
    let largest = |v: Vec3| v.x.abs().max(v.y.abs()).max(v.z.abs());
    // The grid: twice the spacing of the numbers of the largest coordinate's size.
    let grid = 2.0 * f64::EPSILON * power_of_two(largest(end.to_vec()) + largest(d3))?;
    let snap = |v: Vec3, step: f64| v.map(|x| (x / step).round() * step);
    // Steps in the third point's reach: the fourth is then within `tol / 16` along the tangent.
    let steps = 2.0 * power_of_two((8.0 * d2.length() / tol).max(1.0))?;
    let step = snap(d2 / steps, grid);
    let (s2, s3) = (step * steps, step * (steps * l3 / l2).round());
    if step == Vec3::ZERO || !s3.is_finite() {
        return None;
    }
    let end = snap(end.to_vec(), grid).to_point();
    // The third and fourth Bernstein polynomials of degree 6 add up to less than this.
    let share = 0.6;
    let moved = (s2 - d2).length().max((s3 - d3).length());
    let weights = (2.0 * q0 / w0 * l2).abs().max((2.0 * q0 / w0 * l3).abs());
    // A point of the span is within `2 r |e3|` of the end, and the least weight along it is
    // the arc's own there less what the two were changed by.
    let q = Ivl::new(q0.min(q0 + e3), q0.max(q0 + e3)).mig();
    let least = (1.0 + q * q) / w0 - share * weights;
    let off = share * (moved + 2.0 * r * e3.abs() * weights) / least + 2.0 * grid;
    let rest = Rest {
        end,
        third: end + s2,
        fourth: end + s3,
    };
    (least > 0.0).then_some((rest, round_up(off)))
}

/// The greatest power of two not above `x`; `None` where `x` is not a normal positive number.
fn power_of_two(x: f64) -> Option<f64> {
    const EXPONENT: u64 = 0x7ff0_0000_0000_0000;
    (x.is_normal() && x > 0.0).then(|| f64::from_bits(x.to_bits() & EXPONENT))
}

/// `arc` over `[z0, z1]`.
fn span(arc: &Arc, z0: f64, z1: f64, tol: f64) -> Piece {
    let h = z1 - z0;
    // At the arc's far end the ruling is tangent to its circle and the contact stands still:
    // the slope there is zero, not its rounded value.
    let end = |z: f64| -> (f64, f64) {
        let jet = arc.contact(Jet2::variable(Ivl::from(z)));
        let (q, slope) = (jet.f.mid(), jet.d1.mid());
        match arc.tip {
            Tip::Start if z == 0.0 => (-arc.reach, slope),
            Tip::Start if z == 1.0 => (arc.reach, 0.0),
            Tip::End if z == 0.0 => (-arc.reach, 0.0),
            Tip::End if z == 1.0 => (arc.reach, slope),
            _ => (q, slope),
        }
    };
    let ((q0, d0), (q1, d1)) = (end(z0), end(z1));
    let cubic = [q0, q0 + d0 * h / 3.0, q1 - d1 * h / 3.0, q1];
    let [a, b, c, d] = cubic;
    let way = arc.reach.signum();
    let onward = (d - a) * way > 0.0 && [b - a, c - b, d - c].iter().all(|&s| s * way >= 0.0);
    // The span's variable `t` in `[-1, 1]`; the ends are dyadic, so this is exact.
    let z = TmN::<TERMS>::from_points(&[f64::midpoint(z0, z1), 0.5 * h]);
    let t = TmN::<TERMS>::from_points(&[0.5, 0.5]);
    let s = TmN::<TERMS>::from_points(&[0.5, -0.5]);
    let three = Ivl::from(3.0);
    let own = (s * s * s).scale(Ivl::from(a))
        + (s * s * t).scale(three * Ivl::from(b))
        + (s * t * t).scale(three * Ivl::from(c))
        + (t * t * t).scale(Ivl::from(d));
    let off = (arc.contact(z) - own).range().mag();
    // A change of `q` moves the point by at most twice the radius times it.
    let within = round_up(2.0 * arc.radius * off) + written(arc);
    let within = if within.is_nan() {
        f64::INFINITY
    } else {
        within
    };
    let mut piece = Piece {
        cubic: onward.then_some(cubic),
        rest: None,
        within,
    };
    let stop = match arc.tip {
        Tip::Start if z1 == 1.0 => rest(arc, d, b - d, a - d, tol),
        Tip::End if z0 == 0.0 => rest(arc, a, c - a, d - a, tol),
        _ => return piece,
    };
    match stop {
        Some((rest, off)) => {
            piece.rest = Some(rest);
            piece.within = round_up(piece.within + off);
        }
        None => piece.cubic = None,
    }
    piece
}

/// The four arcs' cubics over spans they share, halved until every arc is proved within `tol`.
/// The halving refines one fit by its own proved bound; nothing is tried another way.
pub(super) fn fit(arcs: &[Arc; 4], tol: f64, cx: &Cx<'_>) -> Result<Fit, MakeError> {
    let refuse = |proved: f64, at: Point3| {
        MakeError::Refused(Refusal::CircleHull(CircleHullRefusal::Tolerance {
            asked: tol,
            proved,
            at,
        }))
    };
    for arc in arcs {
        let least = written(arc);
        let room = tol.is_finite() && arc.reach.is_finite() && least < tol;
        if !room {
            return Err(refuse(least, arc.point(0.0)));
        }
    }
    let mut knots = vec![0.0];
    let mut rows = [const { Vec::new() }; 4];
    let mut rests = [None; 4];
    let mut proved = 0.0_f64;
    // The spans still to fit, the next on top: where it starts, its length, and how many
    // times it is halved.
    let mut todo = vec![(0.0_f64, 1.0_f64, 0_u32)];
    while let Some((z0, h, halvings)) = todo.pop() {
        cx.stop.check()?;
        let fits = arcs.map(|arc| span(&arc, z0, z0 + h, tol));
        let mut worst = 0.0_f64;
        let mut at = None;
        for (piece, arc) in fits.iter().zip(arcs) {
            if piece.cubic.is_none() || piece.within > tol {
                at = Some(arc.point(arc.contact(Jet2::variable(Ivl::from(z0))).f.mid()));
            }
            worst = worst.max(piece.within);
        }
        if let Some(at) = at {
            if halvings >= MOST_HALVINGS {
                return Err(refuse(worst, at));
            }
            let half = 0.5 * h;
            todo.push((z0 + half, half, halvings + 1));
            todo.push((z0, half, halvings + 1));
            continue;
        }
        for ((row, stop), piece) in rows.iter_mut().zip(&mut rests).zip(fits) {
            row.extend(piece.cubic);
            *stop = stop.or(piece.rest);
        }
        knots.push(z0 + h);
        proved = proved.max(worst);
    }
    // Every arc rests at one end of the sweep, and the spans reach both.
    let [Some(a0), Some(a1), Some(b0), Some(b1)] = rests else {
        return Err(MakeError::Defect(Defect::Interval));
    };
    Ok(Fit {
        knots,
        rows,
        rests: [a0, a1, b0, b1],
        within: proved,
    })
}
