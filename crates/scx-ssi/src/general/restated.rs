// Written for solidcorex. Apache-2.0.
//! What a branch traced on moved surfaces says of the surfaces as stored (row `PF7605`).
//!
//! The local frame moves a net by its stored numerators, and a side written as one point as
//! that point ([`super::local::Local::asked`]). The net traced, `S'`, then stands off the exact
//! image `S` of the stored one: `S = S' + d` at the same uv, `d = (sum w N e) / (sum w N)` with the
//! net's own weights and each `|e|` at most the stated `off`. At `x = 2^36` that is `7.6e-6`, far
//! past what the trace itself rounds, so no bound of the trace holds of `S` until `off` is in it:
//!
//! - a pcurve's residual, the 3D curve's distance from a surface and a span's from the walls
//!   ([`CurveBound::ToSurfaces`], [`Certificate::walls`]) read the surface at one uv, so they
//!   grow by `off` (the larger side's where the bound is of both);
//! - what the caller's stated gaps prove ([`Certificate::definitions`]) has `off` in the gaps
//!   it was proved with ([`super::moved`]), and is left alone here;
//! - a crossing's distance ([`CurveBound::ToIntersection`]) moves by the inverse of the pair's
//!   Jacobian times both displacements: without limit as the surfaces turn tangent, where the
//!   crossing may be gone. It is proved again ([`reached`]) or not claimed: a branch with a span
//!   that has no proof (at a tangent node, at a pole, along a graze) claims its distance from
//!   both surfaces alone and stays a branch along which they cross
//!   ([`super::traced::Branch::contact`]), as a branch through a crossing strip does (PF3776).
//!
//! # The proof
//!
//! As the march's Krawczyk test (`march::certify`), on the finished curve and on any kind of
//! surface: at a parameter `t`, the unknowns are the four uv offsets `x` from the pcurves' points
//! and `F(x)` is `S_A - S_B` and the mean point's height over the plane through `C(t)`, whose
//! normal is the span's chord. `|F(0)|` is at most the residuals, `off` in them. `J` encloses
//! the first partials of `S'` widened by those of `d`, so of `S` and of every surface between.
//! Where `Y F(0) + (I - Y J) X` lies strictly inside `X`, each of them has one crossing in `X`,
//! and its offset `e` holds `e <= |Y| |F(0)| + |I - Y J| e`. So the crossing of `S` lies within the
//! residual plus `|J| e` of `C(t)`. That is a bound of its own: it is not the trace's `d` with a shift
//! added, as `d` was proved on the plane of the trace's own span, which a halved span's or a
//! compacted curve's is not. The larger of the two is stated.

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::interval::{Ivl, round_up};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_surface::patch::{Jet1, Patch};

use super::march::{inv4, jacobian, radius, reach};
use super::net::up;
use super::traced::{Branch, Certificate, CurveBound, OnSurface, Reading, Traced, WallSpans};
use crate::error::SsiError;

/// A span the test does not close on is halved at most this often: its boxes shrink with it,
/// what is left at a node or a pole does not close at any size.
const HALVINGS: u32 = 8;

/// The boxes a span's test is asked on, each grown to twice what the last one gave: an offset the
/// surfaces hold tightly by itself still turns with one they hold loosely (along a graze), and
/// its side must have room for that.
const BOXES: u32 = 5;

/// `t`, traced on `s`, as it holds of the surfaces `off` away from them at the same uv (module
/// docs). The same bits where neither is moved.
///
/// perf: a Krawczyk test a span of every crossing branch, four surface jets each, on up to
/// [`BOXES`] boxes and halved up to [`HALVINGS`] times where a span does not close; only for a pair one of whose nets has a side kept a
/// point, away from the origin.
///
/// # Errors
///
/// [`SsiError::Budget`] or [`SsiError::Stopped`]: the caller's cut.
pub(super) fn restated(
    mut t: Traced,
    s: [&Surface; 2],
    off: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    if off == [0.0; 2] {
        return Ok(t);
    }
    for b in &mut t.branches {
        let by = match b.certificate.curve {
            CurveBound::ToIntersection(d) => reached(b, d.mm(), s, off, budget, stop)?,
            CurveBound::ToSurfaces(_) => None,
        };
        b.certificate = carried(&b.certificate, off, by);
    }
    Ok(t)
}

/// `c` with the displacements `off` in each bound, a crossing's distance at least `to`, or
/// its claim withheld where there is none.
fn carried(c: &Certificate, off: [f64; 2], to: Option<f64>) -> Certificate {
    let [oa, ob] = off;
    let either = oa.max(ob);
    let grow = |l: Length, by: f64| Length::from_mm(up(l.mm() + by));
    let least = |l: Length, to: f64| l.max(Length::from_mm(to));
    let crossing = matches!(c.curve, CurveBound::ToIntersection(_));
    let curve = match (c.curve, to) {
        (CurveBound::ToIntersection(d), Some(to)) => CurveBound::ToIntersection(least(d, to)),
        // The crossing the claim was of lies on both surfaces traced.
        (CurveBound::ToIntersection(d) | CurveBound::ToSurfaces(d), _) => {
            CurveBound::ToSurfaces(grow(d, either))
        }
    };
    let walls = c
        .walls
        .as_ref()
        .map(|w| w.iter().map(|&(p, d)| (p, up(d + either))).collect());
    let [a, b] = c.on_surface;
    let on = |o: OnSurface, by: f64| match o {
        // A chart's inverse is exact of the surface it was read on alone.
        OnSurface::Exact if by == 0.0 => o,
        OnSurface::Exact => OnSurface::Within(Length::from_mm(by)),
        OnSurface::Within(l) => OnSurface::Within(grow(l, by)),
    };
    Certificate {
        curve,
        on_surface: [on(a, oa), on(b, ob)],
        away: c.away.and_then(|a| to.map(|to| a.map(|l| least(l, to)))),
        definitions: c.definitions.clone(),
        // The surfaces cross along the branch though its distance from the crossing is not
        // claimed: no span is named.
        walls: walls.or_else(|| (crossing && to.is_none()).then(|| WallSpans::from(Vec::new()))),
        read: c.read.map(|r| {
            let [ra, rb] = r.on_surface;
            Reading {
                curve: to.map_or_else(|| grow(r.curve, either), |to| least(r.curve, to)),
                on_surface: [grow(ra, oa), grow(rb, ob)],
            }
        }),
    }
}

/// How far at most a crossing of the surfaces `off` away from `s` lies from `b`'s curve (module
/// docs), `d` the branch's own bound; `None` where a span has no proof.
fn reached(
    b: &Branch,
    d: f64,
    s: [&Surface; 2],
    off: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, SsiError> {
    let on = b.certificate.on_surface.map(|o| match o {
        OnSurface::Within(l) => l.mm(),
        OnSurface::Exact => d,
    });
    let dom = b.curve.domain();
    let (lo, hi) = (dom.min(), dom.max());
    let mut ts: Vec<f64> = b.curve.knots().to_vec();
    for p in &b.pcurves {
        if let Curve2::Nurbs(n) = p {
            ts.extend_from_slice(n.knots());
        }
    }
    ts.retain(|t| (lo..=hi).contains(t));
    ts.sort_by(f64::total_cmp);
    ts.dedup();
    let mut spans: Vec<([f64; 2], u32)> = ts
        .windows(2)
        .filter_map(|w| match w {
            [a, b] => Some(([*a, *b], 0)),
            _ => None,
        })
        .collect();
    let curve = Curve::Nurbs(b.curve.clone());
    let mut worst = 0.0_f64;
    while let Some(([t0, t1], depth)) = spans.pop() {
        stop.check()?;
        budget.charge(1)?;
        if let Some(by) = over([t0, t1], (&curve, &b.pcurves), s, on, off, budget)? {
            worst = worst.max(by);
            continue;
        }
        let mid = 0.5 * (t0 + t1);
        if depth == HALVINGS || !(t0 < mid && mid < t1) {
            return Ok(None);
        }
        spans.extend([([t0, mid], depth + 1), ([mid, t1], depth + 1)]);
    }
    Ok(worst.is_finite().then_some(worst))
}

/// [`reached`] over the parameters `[t0, t1]`: `None` where the test does not close on it.
fn over(
    [t0, t1]: [f64; 2],
    (curve, [pa, pb]): (&Curve, &[Curve2; 2]),
    s: [&Surface; 2],
    on: [f64; 2],
    off: [f64; 2],
    budget: &mut Budget,
) -> Result<Option<f64>, SsiError> {
    // Across the chord; across the tangent where the chord is too short to have a direction.
    let Some(nrm) = (curve.point(t1) - curve.point(t0))
        .normalized()
        .or_else(|| {
            let [d] = curve.jet::<1>(0.5 * (t0 + t1), Approach::Above).d;
            d.normalized()
        })
        .map(Vec3::from)
    else {
        return Ok(None);
    };
    let [xa, xb] = [pa, pb].map(|p| {
        let e = p.enclose_over(t0, t1);
        [e.x, e.y]
    });
    let [sa, sb] = s;
    let mut firsts = |s: &Surface, [u, v]: [Ivl; 2]| Patch::jet1_over_pieces(s, u, v, budget);
    let (Some(ja), Some(jb)) = (firsts(sa, xa)?, firsts(sb, xb)?) else {
        return Ok(None);
    };
    let mid = |v: Vec3<Ivl>| v.map(Ivl::mid);
    let Some(y) = inv4(&jacobian(
        [mid(ja.su), mid(ja.sv), -mid(jb.su), -mid(jb.sv)],
        nrm,
    )) else {
        return Ok(None);
    };
    // The box is not known before the displacement over it is: the displacement over the pcurves'
    // own, doubled, is held against the box's below.
    let [oa, ob] = off.map(|o| 2.0 * o);
    let image = |f: f64| {
        y.map(|[r0, r1, r2, r3]| {
            let len = up(up(r0 * r0 + r1 * r1 + r2 * r2).sqrt());
            up(up(len * f) + up(r3.abs() * up(0.5 * f)))
        })
    };
    let [ra, rb] = on;
    let z = image(up(up(ra + oa) + up(rb + ob)));
    let mut r = radius(z, [xa, xb]);
    for _ in 0..BOXES {
        let [r0, r1, r2, r3] = r;
        let widen = |[u, v]: [Ivl; 2], ru: f64, rv: f64| {
            [
                Ivl::checked(u.lo - ru, u.hi + ru),
                Ivl::checked(v.lo - rv, v.hi + rv),
            ]
        };
        let (wa, wb) = (widen(xa, r0, r1), widen(xb, r2, r3));
        let (Some(da), Some(db)) = (displaced(sa, wa, off[0]), displaced(sb, wb, off[1])) else {
            return Ok(None);
        };
        if !(da.at <= oa && db.at <= ob) {
            return Ok(None);
        }
        let (Some(ja), Some(jb)) = (firsts(sa, wa)?, firsts(sb, wb)?) else {
            return Ok(None);
        };
        let (ja, jb) = (da.partials(&ja), db.partials(&jb));
        let neg = |v: Vec3<Ivl>| v.map(|x| Ivl::new(-x.hi, -x.lo));
        let n3 = nrm.map(Ivl::from);
        let half = |v: Vec3<Ivl>| Ivl::from(0.5) * n3.dot(v);
        let jc = [ja.su, ja.sv, neg(jb.su), neg(jb.sv)];
        let rows: [[Ivl; 4]; 4] = [
            jc.map(|v| v.x),
            jc.map(|v| v.y),
            jc.map(|v| v.z),
            [half(ja.su), half(ja.sv), half(jb.su), half(jb.sv)],
        ];
        // `rho`: how much of the box `|I - Y J|` keeps. `of`: how much of it the residual takes.
        let mut inside = true;
        let moved = image(up(up(ra + da.at) + up(rb + db.at)));
        let (mut rho, mut of, mut room) = (0.0_f64, 0.0_f64, [0.0_f64; 4]);
        for (i, (((yi, ri), zi), mi)) in y.iter().zip(&r).zip(&z).zip(&moved).enumerate() {
            let mut kept = 0.0;
            for (j, rj) in r.iter().enumerate() {
                let mut c = Ivl::from(if i == j { 1.0 } else { 0.0 });
                for (yl, row) in yi.iter().zip(&rows) {
                    let Some(jl) = row.get(j) else {
                        return Ok(None);
                    };
                    c = c - Ivl::from(*yl) * *jl;
                }
                kept = up(kept + up(c.mag() * rj));
            }
            if let Some(x) = room.get_mut(i) {
                *x = up(2.0 * up(zi + kept)).max(*ri);
            }
            rho = rho.max(up(kept / ri));
            of = of.max(up(mi / ri));
            inside &= up(zi + kept) < *ri;
        }
        // Not strictly inside, or not a number: no proof on this box.
        if !inside {
            r = room;
            if r.iter().all(|x| x.is_finite()) {
                continue;
            }
            return Ok(None);
        }
        let left = (1.0 - rho).next_down();
        if left.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return Ok(None);
        }
        let of = up(of / left);
        let [e0, e1, e2, e3] = r.map(|r| up(of * r));
        // Both sides' ways from the curve to the crossing hold; the shorter is taken.
        let by = up(up(ra + da.at) + reach(ja.su, ja.sv, e0, e1))
            .min(up(up(rb + db.at) + reach(jb.su, jb.sv, e2, e3)));
        return Ok(by.is_finite().then_some(by));
    }
    Ok(None)
}

/// How far the displacement `d` of a surface goes over a uv box, and how fast (module docs).
#[derive(Clone, Copy, Debug)]
struct Displaced {
    /// `|d|`.
    at: f64,
    /// `|d_u|` and `|d_v|`.
    rate: [f64; 2],
}

impl Displaced {
    /// The first partials `j` of the surface traced, held for every surface up to `d` away.
    fn partials(&self, j: &Jet1) -> Jet1 {
        let [du, dv] = self.rate;
        let by = |v: Vec3<Ivl>, d: f64| {
            v.map(|x| Ivl::new((x.lo - d).next_down(), (x.hi + d).next_up()))
        };
        Jet1 {
            p: by(j.p, self.at),
            su: by(j.su, du),
            sv: by(j.sv, dv),
        }
    }
}

/// The displacement of `s` over the box `uv`, each control point's at most `off`.
///
/// Of a net, on one piece in its Bézier form: `d = (sum w B e) / (sum w B)`, the weights between
/// the net's least and most. Inside the piece `|d| <= off`. A box past the domain reads the end
/// piece continued: `eps` of its width past it in one direction, the degree-`p` basis sums to at
/// most `(1 + 2 eps)^p` in magnitude and to 1 in value, so a part `neg` of it is negative, the
/// weight is at least `w_min - (w_max - w_min) neg`, and `|d| <= off (1 + 2 w_max neg / W)`. The
/// derivative of the basis sums to at most `2 p / h` times that of the degree below, `h` the
/// piece's width, so `|d_u| <= (2 p_u / h_u) w_max sum (off + |d|) / W`. An analytic kind's
/// displacement is its frame origin's, the same everywhere.
fn displaced(s: &Surface, uv: [Ivl; 2], off: f64) -> Option<Displaced> {
    let Surface::Nurbs(n) = s else {
        return Some(Displaced {
            at: off,
            rate: [0.0; 2],
        });
    };
    if off == 0.0 {
        return Some(Displaced {
            at: 0.0,
            rate: [0.0; 2],
        });
    }
    let (least, most) = n.weights().map_or((1.0, 1.0), |w| {
        w.points()
            .iter()
            .fold((f64::INFINITY, 0.0_f64), |(a, b), &w| (a.min(w), b.max(w)))
    });
    let [u, v] = uv;
    let one = |axis: ParamAxis, t: Ivl| along(n.knot_vector(axis), t);
    let ((sum_u, rate_u), (sum_v, rate_v)) = (one(ParamAxis::U, u)?, one(ParamAxis::V, v)?);
    let sum = up(sum_u * sum_v);
    let neg = up(0.5 * (sum - 1.0).max(0.0));
    let weight = (least - up(up(most - least) * neg)) * (1.0 - 4.0 * f64::EPSILON);
    if weight.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    let at = if neg == 0.0 {
        off
    } else {
        up(off * up(1.0 + up(2.0 * most * neg / weight)))
    };
    let rate = [rate_u, rate_v].map(|r| up(up(r * up(most * sum) / weight) * up(off + at)));
    Some(Displaced { at, rate })
}

/// Over `t`, on any piece of `kv` or its end pieces continued: the most the basis sums to in
/// magnitude, and `2 p / h` for the narrowest piece.
fn along(kv: &KnotVector, t: Ivl) -> Option<(f64, f64)> {
    let d = kv.domain();
    let narrowest = kv
        .knots()
        .windows(2)
        .filter_map(|w| match w {
            [a, b] if a < b && *a >= d.min() && *b <= d.max() => Some(b - a),
            _ => None,
        })
        .reduce(f64::min)?;
    let past = (d.min() - t.lo).max(t.hi - d.max()).max(0.0);
    #[allow(clippy::cast_precision_loss)]
    let p = kv.degree() as f64;
    let sum = if past == 0.0 {
        1.0
    } else {
        let one = up(1.0 + up(2.0 * round_up(past) / narrowest));
        (0..kv.degree()).fold(1.0, |m, _| up(m * one))
    };
    let rate = up(2.0 * p / narrowest);
    (sum.is_finite() && rate.is_finite()).then_some((sum, rate))
}
