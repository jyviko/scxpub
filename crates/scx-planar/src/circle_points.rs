// Written for solidcorex. Apache-2.0.
//! Which of some points place a circle or a line best, and whether the rest lie on it (PF5074,
//! research 107 slice S8; the choosing half of SolidCraft's `cad_geom::circle_points`): what a
//! drawing's pitch circle through hole centres, or a centre line through them, is made from.
//!
//! | SolidCraft (`cad_geom::circle_points`) | here |
//! |---|---|
//! | `spread_three`, `line_ends` | the same names |
//! | `first_off_circle` | the same name; the circle is a [`Circle`] |
//! | `off_line(a, along, p)` | `along.cross(p - a)` ([`Vec2::cross`](scx_num::vector2d::Vec2::cross)) |
//! | the circle through the three | [`scx_num::math::circumcentre_2d`] |
//! | `radial_through`, `along`, `moved_along` | not here: a drawing's strokes (slice S9) |

use scx_num::vector2d::Point2;

use crate::sketch_geom::Circle;

/// The index and value of the greatest `key`, the last of equal ones.
fn farthest(points: &[Point2], key: impl Fn(Point2) -> f64) -> Option<(usize, f64)> {
    points
        .iter()
        .map(|&p| key(p))
        .enumerate()
        .max_by(|(_, a), (_, b)| a.total_cmp(b))
}

/// Three of `points` spread as far apart as they go, as indices: the first, the one farthest
/// from it, and the one farthest from the line through those two (of points as far, the last
/// listed). The circle through them is the best placed of the circles through three of the points.
/// `None` for no points, for points that all coincide or lie within `tol` of one line, and for a
/// point that is not finite. A `tol` that is not a number never calls points a line.
#[must_use]
pub fn spread_three(points: &[Point2], tol: f64) -> Option<[usize; 3]> {
    if !points.iter().all(|p| p.is_finite()) {
        return None;
    }
    let a = *points.first()?;
    let (b, _) = farthest(points, |p| p.distance(a))?;
    let along = (*points.get(b)? - a).normalized()?;
    let (c, off) = farthest(points, |p| along.cross(p - a).abs())?;
    let on_one_line = off <= tol;
    (!on_one_line).then_some([0, b, c])
}

/// The ends of `points` that lie on one line, as indices: the point farthest from the first, then
/// the point farthest from that one (of points as far, the last listed). On one line the point
/// farthest from any of them is an end, and the point farthest from an end is the other end.
/// `None` for no points and for a point that is not finite.
#[must_use]
pub fn line_ends(points: &[Point2]) -> Option<[usize; 2]> {
    if !points.iter().all(|p| p.is_finite()) {
        return None;
    }
    let first = *points.first()?;
    let (a, _) = farthest(points, |p| p.distance(first))?;
    let end = *points.get(a)?;
    let (b, _) = farthest(points, |p| p.distance(end))?;
    Some([a, b])
}

/// The first of `points` farther than `tol` off `circle`, by its index, and how far off it is. A
/// point, a circle or a `tol` that is not a number counts as off, so nothing hostile passes.
#[must_use]
pub fn first_off_circle(points: &[Point2], circle: Circle, tol: f64) -> Option<(usize, f64)> {
    points
        .iter()
        .map(|p| (p.distance(circle.centre) - circle.radius).abs())
        .enumerate()
        .find(|&(_, off)| {
            let on = off <= tol;
            !on
        })
}
