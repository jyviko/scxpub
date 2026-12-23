// Written for solidcorex. Apache-2.0.
//! Whether one extension parameter past a side is one distance all along it
//! ([`distance_is_uniform`]; the pin's `Surface::distance_is_uniform`,
//! `surface/extend/uniform.rs`).
//!
//! [`super::extend_by_distance`] solves one parameter so that the length across the side at its
//! middle is the distance. The new edge is that distance from the old one all along, across the
//! surface, exactly when the rows across the side are one row moved and are the surface's
//! shortest paths from the side, square to it. Where they are not, the caller grows its trim by
//! the side's geodesic offset instead: this only picks the shorter way to the same answer; on a
//! sheet of several faces, which grows no such way yet, it refuses.
//!
//! "Is that distance" is to [`super::ACROSS_STOP`] of it, what the distance is itself solved to. A
//! net is first asked whether it is even exactly. One that is so but for the rounding of its
//! numbers (a lofted arch turned in space) is grown, and what its unevenness comes to in the
//! distance is bounded over the piece it grew by ([`uneven_by`]): never a number of roundings of
//! its coordinates, which says nothing of the distance asked or of how an error grows past the side.
//!
//! Against the pin: a sphere, torus or cone is itself under every continuation here, so its
//! generators are uniform in all of them (the pin's Natural only, its mirrors being of
//! stretched rows); a revolution's or extrusion's exact form is also read as a B-spline's is, so a
//! right cylinder revolved is uniform round its axis too.

use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::piece_bounds::enclosed_piece;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{
    Boundary, NurbsSurface, ParamAxis, SideRows, rows_moved_within, square_to, uneven_by,
};

use super::{ContinueAs, form_box, run_on};
use crate::procedural::{Definition, Revolution};
use crate::{Result, Surface};

/// Whether `distance`, as [`super::extend_by_distance`] meets it at the middle of `side` of the
/// face box `dom`, is met all along it, continued as `how` says (module docs):
///
/// - a plane or cylinder: every side; a cone, sphere or torus: along its generators (the `v`
///   sides), not round its axis, whose parallels differ in radius;
/// - a B-spline: where the rows across the side are translates of one another, square to the
///   direction they are moved in, proved exactly on the net
///   ([`SideRows::is_square_translates`]), or bounded over the piece it is grown by (module docs);
/// - an extrusion: every side where its generator's own net is square to the extrusion, proved
///   exactly, or where its exact form is uniform as a B-spline;
/// - a revolution: along its generator, Natural, where the stretch it is run on by keeps to a
///   meridian so nearly that the distance is met to what it is solved to ([`super::ACROSS_STOP`]);
///   else where its exact form is uniform as a B-spline;
/// - an offset: where its base is, which it is extended by (the pin says no, and measures it at
///   the middle where its trim does not build);
/// - any other kind: no.
///
/// It errs only towards "no".
///
/// # Errors
///
/// Those of a revolution's or extrusion's exact form; those of [`super::extend_by_distance`] for a
/// net even but for its rounding, whose growth past the side they stop whichever way it is made.
pub fn distance_is_uniform(
    surface: &Surface,
    dom: Extent2d,
    side: Boundary,
    distance: f64,
    how: ContinueAs,
) -> Result<bool> {
    uniform(surface, dom, side, distance, how, true)
}

/// [`distance_is_uniform`]; `near`: a net even but for its rounding is taken where its growth by
/// `distance` bears it. Not under an offset, whose base is run on by another distance.
fn uniform(
    surface: &Surface,
    dom: Extent2d,
    side: Boundary,
    distance: f64,
    how: ContinueAs,
    near: bool,
) -> Result<bool> {
    let along_generator = matches!(side, Boundary::VMin | Boundary::VMax);
    let rows = |n: &NurbsSurface<3>| -> Result<bool> {
        if SideRows::of(n, side).is_ok_and(|r| r.is_square_translates()) {
            return Ok(true);
        }
        Ok(near && grows_evenly(surface, n, dom, side, distance, how)?)
    };
    Ok(match surface {
        Surface::Plane(_) | Surface::Cylinder(_) => true,
        Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_) => along_generator,
        Surface::Nurbs(n) => rows(n)?,
        Surface::Procedural(p) => match p.definition() {
            Definition::Extrusion(e) => {
                e.generator_nurbs()
                    .is_some_and(|c| square_to(c.points(), e.along().to_array()))
                    || rows(&p.to_nurbs(&form_box(p.domain(), dom))?)?
            }
            Definition::Revolution(r) => {
                (along_generator
                    && how == ContinueAs::Natural
                    && on_meridian(r, dom, side, distance))
                    || rows(&p.to_nurbs(&form_box(p.domain(), dom))?)?
            }
            // Rows moved along a line or turned round an axis, square to it, stay so moved a
            // distance along the normal, which lies in their own planes.
            Definition::Offset(o) => uniform(o.base(), dom, side, distance, how, false)?,
            _ => false,
        },
    })
}

/// Whether `surface`, whose net is `net`, not even exactly, grown past `side` of `dom` by
/// `distance` at the middle, is so by `distance` all along the side to [`super::ACROSS_STOP`] of
/// it: the bound over the piece grown ([`uneven_by`]).
fn grows_evenly(
    surface: &Surface,
    net: &NurbsSurface<3>,
    dom: Extent2d,
    side: Boundary,
    distance: f64,
    how: ContinueAs,
) -> Result<bool> {
    let across = match side.along() {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    };
    let slack = super::ACROSS_STOP * distance;
    if !rows_moved_within(net, across, slack) {
        return Ok(false);
    }
    // perf: the surface is grown here and again by the caller; only for a net that is even but
    // for errors under the slack.
    let grown = super::extend_by_distance(surface, dom, side, distance, how)?;
    let (d, to) = (dom, grown.to);
    let piece = match side {
        Boundary::UMin => Extent2d::from_corners(to.min(), Point2::new(d.x_min(), d.y_max())),
        Boundary::UMax => Extent2d::from_corners(Point2::new(d.x_max(), d.y_min()), to.max()),
        Boundary::VMin => Extent2d::from_corners(to.min(), Point2::new(d.x_max(), d.y_min())),
        Boundary::VMax => Extent2d::from_corners(Point2::new(d.x_min(), d.y_max()), to.max()),
    };
    let Surface::Nurbs(whole) = &grown.extended.surface else {
        return Ok(false);
    };
    // a piece that cannot be cut out is not bounded; the distance is met to 1e-6 of it at the worst
    let strip = piece.and_then(|b| whole.restrict(&b).ok());
    Ok(strip
        .and_then(|s| uneven_by(&s, across, (1.0 - 1e-6) * distance))
        .is_some_and(|by| by <= slack))
}

/// The most equal parts a span of the stretch is read in ([`on_meridian`]).
const PARTS: u32 = 64;

/// Whether revolution `r`'s generator, run on by `distance` past `side` of the box `dom`, is
/// proved to keep to a meridian: whether the new parallel is `distance` from the old one across
/// the surface, to [`super::ACROSS_STOP`] of it.
///
/// The turned copies of the generator all run `distance` from the old parallel to the new; the
/// way between them is a meridian's, shorter by what the generator turns round the axis. Take the
/// half-plane of the axis through the generator's point on the old parallel, `x` the distance out
/// in it and `y` the distance off it. The generator moves round the axis at `|x y' - y x'| / r`,
/// `r >= x` its own distance out, which is at most `|y'| + |y| / x` times its speed. Over the
/// stretch run on that comes to at most `V + Y distance / X`: `V` the way `y` goes in all, `Y` its
/// largest value and `X` the least `x`, each read on the stretch's control points (positive
/// weights: a coordinate goes no further than its control points' do). So a small parallel's own
/// direction is what the lean is measured by, not a plane chosen for the whole generator.
///
/// Every number the yes rests on is enclosed, so rounding can only make it a no:
///
/// - The frame encloses one that is square exactly: `e1` the axis crossed with the coordinate
///   direction least along it (at least `sqrt(2/3)` of that is square to the axis, so nothing
///   cancels wherever the generator stands), `e2` the axis crossed with `e1`. The pair is turned
///   towards the rim by a rotation. Which rotation is only a choice: the bound holds in the
///   half-plane it gives, and is least in the rim's.
/// - The generator's control points are enclosed in that frame, from the axis point, as `(w P, w)`
///   and as every reader of the curve takes them ([`Revolution::generator_in`]), and the stretch's
///   are the blossoms of those ([`enclosed_piece`]), the last span's polynomial past the end. Only
///   these are divided by their weights, whose enclosures are positive.
/// - The stretch is long enough where the chords between its parts' ends add up to the distance:
///   a curve is no shorter than its chords. (The control polygon is no shorter than the curve, and
///   shows nothing.) The parts are halved until they do, or [`PARTS`] are not enough.
fn on_meridian(r: &Revolution, dom: Extent2d, side: Boundary, distance: f64) -> bool {
    keeps_to_meridian(r, dom.y_interval(), side == Boundary::VMax, distance).unwrap_or(false)
}

/// [`on_meridian`] past the high or low end of `v`; `None` where it is not decided.
fn keeps_to_meridian(r: &Revolution, v: Extent1d, high: bool, distance: f64) -> Option<bool> {
    let from = if high { v.max() } else { v.min() };
    let axis = r.axis().as_vec();
    let [a, b, c] = axis.to_array().map(f64::abs);
    let least = if a <= b && a <= c {
        Vec3::X
    } else if b <= c {
        Vec3::Y
    } else {
        Vec3::Z
    };
    let z = unit(axis.map(Ivl::from));
    let e1 = unit(z.cross(least.map(Ivl::from)));
    let e2 = z.cross(e1);
    let (degree, knots, net) = r.generator_in([e1, e2, z])?;
    let knots = KnotVector::new(degree, knots).ok()?;

    // Where to look: how the half-plane is turned and how far the stretch goes are read off the
    // middles of the enclosures, and proved below.
    let middle = NurbsCurve::new(
        knots.clone(),
        net.iter()
            .map(|&[x, y, z, w]| [x, y, z].map(|c| (c / w).mid()))
            .collect(),
        Some(net.iter().map(|[_, _, _, w]| w.mid()).collect()),
    )
    .ok()?;
    let [rim_x, rim_y, _] = middle.point(from, Approach::Above).ok()?.map(Ivl::from);
    // a hundredth more than the distance, for the chords to come to it
    let ask = [1.01 * distance, 0.01 * distance];
    // a generator that cannot be run on so far is not grown so either: the longer way says why
    let end = run_on(&middle, ParamAxis::V, v, high, v.length(), ask)
        .ok()?
        .param;

    let rim = (rim_x.square() + rim_y.square()).sqrt();
    let (cos, sin) = (rim_x / rim, rim_y / rim);
    let net: Vec<[Ivl; 4]> = net
        .iter()
        .map(|&[x, y, z, w]| [cos * x + sin * y, cos * y - sin * x, z, w])
        .collect();
    let (lo, hi) = (from.min(end), from.max(end));
    let (first, last) = knots.ends();
    let mut breaks = vec![lo];
    breaks.extend(
        knots
            .knots()
            .iter()
            .copied()
            .filter(|&k| lo < k && k < hi && first < k && k < last),
    );
    breaks.push(hi);
    breaks.dedup();

    // the length the solve meets, at most
    let run = Ivl::from(distance) * (Ivl::from(1.0) + Ivl::from(super::ACROSS_STOP));
    let mut parts = 1;
    while parts <= PARTS {
        if let Some(s) = Stretch::read(&knots, &net, &breaks, parts)
            && s.length >= run.hi
        {
            let least = Ivl::from(s.least_x);
            let turns = Ivl::from(s.y_goes) * least + Ivl::from(s.most_y) * run;
            let allowed = Ivl::from(super::ACROSS_STOP) * Ivl::from(distance) * least;
            return Some(s.least_x > 0.0 && turns.hi <= allowed.lo);
        }
        parts *= 2;
    }
    None
}

/// `v` over its length, enclosed; the whole line in each coordinate where the length may be 0.
fn unit(v: Vec3<Ivl>) -> Vec3<Ivl> {
    let [x, y, z] = v.to_array();
    let length = (x.square() + y.square() + z.square()).sqrt();
    v.map(|c| c / length)
}

/// What [`on_meridian`] reads of the stretch run on, each a bound on the safe side.
struct Stretch {
    /// At most its length.
    length: f64,
    /// At least the way `y` goes in all.
    y_goes: f64,
    /// At least the largest `|y|`.
    most_y: f64,
    /// At most the least `x`.
    least_x: f64,
}

impl Stretch {
    /// The stretch of the curve on `knots` with the homogeneous control points `net`, between
    /// `breaks` (its ends and the knots inside), each span read in `parts`. `None` where a weight
    /// may be 0 or below, or a part has no length in the parameter.
    fn read(knots: &KnotVector, net: &[[Ivl; 4]], breaks: &[f64], parts: u32) -> Option<Self> {
        let zero = Ivl::from(0.0);
        let (mut length, mut y_goes) = (zero, zero);
        let (mut most_y, mut least_x) = (0.0_f64, f64::INFINITY);
        for (&a, &b) in breaks.iter().zip(breaks.iter().skip(1)) {
            let at = |k: u32| {
                if k == parts {
                    b
                } else {
                    a + (b - a) * (f64::from(k) / f64::from(parts))
                }
            };
            for k in 0..parts {
                let mut points = Vec::with_capacity(knots.degree() + 1);
                for [x, y, z, w] in enclosed_piece(knots, net, at(k), at(k + 1))? {
                    if !w.is_positive() {
                        return None;
                    }
                    points.push([x / w, y / w, z / w]);
                }
                let (&[x0, y0, z0], &[x1, y1, z1]) = (points.first()?, points.last()?);
                let chord = (x1 - x0).square() + (y1 - y0).square() + (z1 - z0).square();
                length = length + chord.sqrt();
                for (p, q) in points.iter().zip(points.iter().skip(1)) {
                    y_goes = y_goes + Ivl::from((q[1] - p[1]).mag());
                }
                for [x, y, _] in &points {
                    most_y = most_y.max(y.mag());
                    least_x = least_x.min(x.lo);
                }
            }
        }
        (length.is_finite() && y_goes.is_finite()).then_some(Self {
            length: length.lo,
            y_goes: y_goes.hi,
            most_y,
            least_x,
        })
    }
}
