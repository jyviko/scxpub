// Written for solidcorex. Apache-2.0.
//! Where the sections of a loft all touch at one point inside a wall (row PF3286): two
//! circles on planes hinged about a line both are tangent to. The skin is collapsed on that
//! point across the sections, so the one wall round the circles pinches to nothing there. As a
//! face it would have a pole inside it; cut there it is a face with a point for a side, and
//! the caps and walls about the point close round it at one vertex. A sheet is cut so where
//! its sections meet at a joint ([`super::sheet`], the pin's skin, PF946), and a solid where
//! they share a corner (PF3059); a touch need be at neither, nor at a knot. The pin leaves the
//! solid's wall whole, with the pole inside it.
//!
//! A smooth touch lies on both end planes, and the first section, in its own plane, does not
//! cross their common line there: its signed distance from the last section's plane has a
//! stationary zero. So the places are the skin's knots along the sections and, between them,
//! the zeros of that distance's derivative, its numerator over the row's positive weight read
//! in Bernstein form; each is kept only where the whole line across the skin is one point.

use scx_algo::bernstein::{RootLimits, bernstein_roots};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs::bezier::{HomogeneousSpan, bezier_spans};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::error::LoftError;
use super::grid::met_at;

/// A section's curve as its Bezier spans, each with the parameters it runs over.
pub(super) struct Meets {
    spans: Vec<(HomogeneousSpan<3>, [f64; 2])>,
}

impl Meets {
    /// The spans of `row`; none for a curve that is not clamped (a section's always is).
    pub(super) fn new(row: &NurbsCurve<3>) -> Self {
        let knots: Vec<f64> = row.knot_vector().breakpoints().map(|(t, _)| t).collect();
        let ends = knots.windows(2).filter_map(|w| w.try_into().ok());
        let spans = bezier_spans(row).unwrap_or_default();
        Self {
            spans: spans.into_iter().zip(ends).collect(),
        }
    }

    /// How many spans it has.
    pub(super) const fn spans(&self) -> usize {
        self.spans.len()
    }
}

/// `span`'s heights over the plane through `o` of unit normal `n`, times its weights: the
/// height's numerator in Bernstein form. `o` is to be a point beside the curve: each height is
/// off by a rounding of the distance to `o` as well as of the curve's own coordinates, and a
/// section's frame may have its origin anywhere in its plane.
fn heights(span: &HomogeneousSpan<3>, (o, n): (Point3, Vec3)) -> Vec<f64> {
    let high = |&(p, w): &([f64; 3], f64)| (Vec3::from(p) - o.to_vec() * w).dot(n);
    span.iter().map(high).collect()
}

/// Whether the whole of `span` is within `zone` of the plane its `high` are over.
fn lies_on(span: &HomogeneousSpan<3>, high: &[f64], zone: f64) -> bool {
    span.iter()
        .zip(high)
        .all(|(&(_, w), h)| h.abs() <= zone * w)
}

/// The derivative's Bernstein coefficients of the polynomial with the coefficients `c`, up to
/// a positive factor.
fn slope(c: &[f64]) -> Vec<f64> {
    c.iter().zip(c.iter().skip(1)).map(|(h, k)| k - h).collect()
}

/// The places on `[a, b]` where the heights `high` may touch 0: its ends and the zeros of the
/// derivative.
fn stationary(high: &[f64], [a, b]: [f64; 2]) -> impl Iterator<Item = f64> {
    let inner = bernstein_roots(&slope(high), a, b, RootLimits::DEFAULT).places;
    [a, b].into_iter().chain(inner)
}

/// Candidates only: parameters of `row` at which it may come within `zone` of `plane` (a point of
/// it beside the row, and its unit normal), for the caller to judge the points at. Of each span
/// not wholly farther than that they are its ends, the zeros of the height's numerator (the
/// crossings) and the zeros of that numerator's derivative, which on a rational span need not be
/// where the height itself is stationary, so a near approach there may be missed; of a span that lies on the plane the ends and the middle. Where the roots of
/// either are not all isolated, the ends of each piece left undecided stand for those it holds,
/// and the middles between places are read too.
pub(super) fn meets(row: &Meets, plane: (Point3, Vec3), zone: f64) -> Vec<f64> {
    let mut out = Vec::new();
    for (span, on) in &row.spans {
        let high = heights(span, plane);
        let clear = |side: f64| {
            span.iter()
                .zip(&high)
                .all(|(&(_, w), h)| side * h > zone * w)
        };
        if clear(1.0) || clear(-1.0) {
            continue;
        }
        let &[a, b] = on;
        if lies_on(span, &high, zone) {
            out.extend([a, f64::midpoint(a, b), b]);
            continue;
        }
        out.extend([a, b]);
        for c in [&high, &slope(&high)] {
            let roots = bernstein_roots(c, a, b, RootLimits::DEFAULT);
            if !roots.isolated {
                let middles = roots.places.windows(2).filter_map(|w| match *w {
                    [s, t] => Some(f64::midpoint(s, t)),
                    _ => None,
                });
                out.extend(middles);
            }
            out.extend(roots.places);
        }
    }
    out
}

/// Where the height of `row` over `plane` may be stationary: the zeros of its numerator's
/// derivative inside each span, exactly those of a row of one weight.
pub(super) fn turns(row: &Meets, plane: (Point3, Vec3)) -> Vec<f64> {
    let spans = row.spans.iter();
    spans
        .flat_map(|(span, [a, b])| {
            bernstein_roots(&slope(&heights(span, plane)), *a, *b, RootLimits::DEFAULT).places
        })
        .collect()
}

/// The parameters inside `(lo, hi)`, increasing, where `skin`'s line across the sections is
/// one point within `zone` though not beside it, the last section in the plane through
/// `last`'s point square to its unit normal. The wall over `[lo, hi]` is to be cut at each. A
/// stretch the sections share (its first row within `zone` of the last plane) is not a touch.
// perf: one read of the first row a span, a root search of degree one less than the row's,
// and a line across the skin for each knot and root (PF3286).
pub(super) fn touches(
    skin: &NurbsSurface<3>,
    last: (Point3, Vec3),
    (lo, hi): (f64, f64),
    zone: f64,
) -> Result<Vec<f64>, LoftError> {
    let row = skin.iso(ParamAxis::V, skin.domain().y_min())?;
    let mut found: Vec<(f64, Point3)> = Vec::new();
    for (span, on) in &Meets::new(&row).spans {
        let &[a, b] = on;
        if b <= lo || a >= hi {
            continue;
        }
        let high = heights(span, last);
        if lies_on(span, &high, zone) {
            continue;
        }
        for t in stationary(&high, *on) {
            if !(lo < t && t < hi) {
                continue;
            }
            // A root a rounding off its span's end is the end, which is read first.
            if let Some(p) = met_at(skin, t, zone)?
                && found.iter().all(|(_, q)| q.distance(p) > zone)
            {
                found.push((t, p));
            }
        }
    }
    found.sort_by(|(a, _), (b, _)| a.total_cmp(b));
    Ok(found.into_iter().map(|(t, _)| t).collect())
}
