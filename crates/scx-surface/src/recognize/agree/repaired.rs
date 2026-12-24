// Written for solidcorex. Apache-2.0.
//! The side of a net with its rounded poles made points (row `PF7505`).
//!
//! A ball's pole row is one control point, but its stored products `w P` round apart, so the stored
//! surface may face the other way beside it and its side there is owed ([`Owed::RoundedPole`](
//! scx_num::cert::Owed::RoundedPole)). That debt stands: nothing here is a claim of the stored surface.
//! Where the stored numbers of each such row are one point's products rounded
//! ([`NurbsSurface::rows_rounding`](scx_nurbs_surface::NurbsSurface::rows_rounding)), the surface less
//! those errors, every row at once, is another surface: it has the points themselves, lies within
//! the errors' bound of the stored one, and is proved here to take one side over the whole extent. A
//! caller that replaces the net may take that repaired surface for it, and says so.
//!
//! One surface is signed on every piece. Its point and partials are enclosed as the stored
//! surface's less the errors', so `w Q` is never rounded again. A row's error reaches every span its basis
//! functions do, so each piece asks the errors' own jet; where that is zero the two surfaces are one
//! there and the stored normal is read. Nothing is left out: a piece not signed, the sphere's
//! own centre and a sliver span included, declines.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::{Forward, Poles, boxed, normal_sign, split};
use crate::error::SurfaceError;
use crate::normal_angle::{ANGLE_SPLITS, cuts};
use crate::surface::Surface;

/// A net with its rounded poles made points, and the side it takes ([`crate::repaired_side`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct RepairedSide {
    /// Whether the repaired net's normals oppose the sphere's, over the whole extent.
    pub opposed: bool,
    /// How far at most the repaired surface is from the stored one, anywhere.
    pub by: Length,
    /// The points the extent's ends are drawn to, one for each such end.
    pub poles: Vec<Point3>,
}

/// The poles of a net over an extent, those by rounding alone made points.
struct Made {
    poles: Poles,
    /// The errors taken off ([`scx_nurbs_surface::RowsRounding::net`]).
    errors: Surface,
    by: f64,
}

/// `None` where no end is a point by rounding alone, one of those is not one point's products
/// rounded, or two ends of different directions are drawn to points.
fn made(given: &Surface, n: &NurbsSurface<3>, over: &Extent2d) -> Option<Made> {
    let mut poles = Poles::of(given, over);
    let along = poles.0.first()?.along;
    if poles.0.iter().any(|l| l.along != along) {
        return None;
    }
    let ats: Vec<f64> = poles.0.iter().filter(|l| !l.exact).map(|l| l.at).collect();
    if ats.is_empty() {
        return None;
    }
    let r = n.rows_rounding(along, &ats)?;
    for l in &mut poles.0 {
        l.exact = true;
    }
    Some(Made {
        poles,
        errors: Surface::from(r.net),
        by: r.by,
    })
}

/// [`crate::rounded_poles`].
pub(in crate::recognize) fn rounded_poles(given: &Surface, over: &Extent2d) -> Option<Length> {
    let Surface::Nurbs(n) = given else {
        return None;
    };
    made(given, n, over).map(|m| Length::from_mm(m.by))
}

/// [`crate::repaired_side`], against `forward`, which the sphere's sense turns where `turned`.
pub(in crate::recognize) fn side(
    given: &Surface,
    over: &Extent2d,
    (forward, turned): (Forward, bool),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RepairedSide>, SurfaceError> {
    let Surface::Nurbs(n) = given else {
        return Ok(None);
    };
    let Some(m) = made(given, n, over) else {
        return Ok(None);
    };
    let (lo, hi) = (over.min(), over.max());
    let mut stack = Vec::new();
    for x in cuts(lo.x, hi.x, Some(n.knots(ParamAxis::U))) {
        for y in cuts(lo.y, hi.y, Some(n.knots(ParamAxis::V))) {
            stack.extend(Extent2d::from_bounds(x[0], y[0], x[1], y[1]).map(|r| (r, [0, 0], None)));
        }
    }
    let mut side = None;
    // perf: a second sign proof of the net, for a sphere the first left a rounded pole of
    while let Some((r, splits, len)) = stack.pop() {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        match sign(given, &m, &r, forward) {
            Some(neg) if side.is_none_or(|s| s == neg) => side = Some(neg),
            Some(_) => return Ok(None),
            None if splits.iter().all(|&k| k >= ANGLE_SPLITS) => return Ok(None),
            None => stack.extend(split(r, splits, len)),
        }
    }
    let mid = over.mid();
    let poles = m.poles.0.iter().map(|l| {
        given.point(match l.along {
            ParamAxis::U => Point2::new(mid.x, l.at),
            ParamAxis::V => Point2::new(l.at, mid.y),
        })
    });
    Ok(side.map(|neg| RepairedSide {
        opposed: neg != turned,
        by: Length::from_mm(m.by),
        poles: poles.collect(),
    }))
}

/// The sign of the repaired surface's normal over `r` against the field, `None` where not proved.
fn sign(given: &Surface, m: &Made, r: &Extent2d, forward: Forward) -> Option<bool> {
    let off = m.errors.swept_jet_over(*r)?;
    let f = forward.over(boxed(given.box_over(*r)?) - off.p);
    let zero = |v: Vec3<Ivl>| [v.x, v.y, v.z].iter().all(|x| x.lo == 0.0 && x.hi == 0.0);
    let n = if zero(off.su) && zero(off.sv) {
        given.normal_direction_over(*r)
    } else {
        given
            .swept_jet_over(*r)
            .map(|j| (j.su - off.su).cross(j.sv - off.sv))
    };
    let jet = |e: Extent2d| {
        let (j, off) = (given.swept_jet_over(e)?, m.errors.swept_jet_over(e)?);
        Some([j.su - off.su, j.sv - off.sv, j.suv - off.suv])
    };
    normal_sign(jet, r, f, n, &m.poles)
}
