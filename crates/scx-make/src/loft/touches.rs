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
use scx_nurbs::bezier::bezier_spans;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::error::LoftError;
use super::grid::met_at;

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
    let Some(spans) = bezier_spans(&row) else {
        return Ok(Vec::new());
    };
    let (o, n) = last;
    let level = o.to_vec().dot(n);
    let knots: Vec<f64> = row.knot_vector().breakpoints().map(|(t, _)| t).collect();
    let mut found: Vec<(f64, Point3)> = Vec::new();
    for (span, on) in spans.iter().zip(knots.windows(2)) {
        let &[a, b] = on else { continue };
        if b <= lo || a >= hi {
            continue;
        }
        // The distance from the last plane times the weight, in Bernstein form.
        let high: Vec<f64> = span
            .iter()
            .map(|&(p, w)| Vec3::from(p).dot(n) - w * level)
            .collect();
        if span
            .iter()
            .zip(&high)
            .all(|(&(_, w), h)| h.abs() <= zone * w)
        {
            continue;
        }
        let slope: Vec<f64> = high
            .iter()
            .zip(high.iter().skip(1))
            .map(|(h, k)| k - h)
            .collect();
        let inner = bernstein_roots(&slope, a, b, RootLimits::DEFAULT).places;
        for t in [a, b].into_iter().chain(inner) {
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
