// Written for solidcorex. Apache-2.0.
//! How a surface and a set of points lie about an axis (PF53, #23832; the pin's ops
//! `axial_section::turns_about`, `spread_about_axis` and `points_round_axis`, over the kernel's
//! `eval::surface::turns_about` and `geom::axial_section`).
//!
//! - [`turns_about`]: whether a surface's own axis, the one its parametrisation turns about
//!   (so the axis its seam is a profile about), is a given line within a tolerance over a
//!   reach. A whole-turn revolve reads it to tell a seam on its own axis from one on another.
//! - [`spread_about_axis`]: how points (with the normals of the surfaces they lie on) lie about
//!   a line: their least and greatest distance, the widest empty turn, the most a normal leans.
//! - [`points_round_axis`]: points evenly round a line, where to probe the material round a
//!   hole.
//! - [`wall_point`], [`axis_sense`], [`wedge_about_axis`]: a point beside a cylinder's wall put
//!   onto it, which way a cylinder's own axis runs along a line, and the angles and heights of a
//!   hull about a line (PF5074, research 107 slice S8).
//!
//! | SolidCraft (`cad_geom::cylinder`) | here |
//! |---|---|
//! | `wall_point(p, axis_point, axis, radius, start, end)` | [`wall_point`]; the heights are an [`Extent1d`] |
//! | `frame_on_axis -> Option<bool>` (`true`: against) | [`axis_sense`] ([`Sense`]) |
//! | `hull_round_axis -> Option<[f64; 4]>` | [`wedge_about_axis`] ([`AxisWedge`]) |
//! | `quarter_radials(axis, radius)` added to a centre | [`points_round_axis`] of 4 (from the axis's own first direction) |
//! | `station(p, o, axis)` | [`Point3::distance_along`] |
//! | `towards_axis(p, o, axis)` | `(o - p).project_to_plane(axis)` ([`Vec3::project_to_plane`]) |
//! | `inward_normal(p, o, axis, n)` | `(p - o).project_to_plane(axis).dot(n) < 0` |
//! | `generator(o, axis, r, way)` | `o + way * r`, `axis.cross(way)` |
//! | `y_turned_back(x, y, u)` | the y of [`Frame::turned`](scx_num::frame::Frame::turned) by `-u` |
//!
//! The axis is a [`UnitVec3`], so the pin's "`false` or `None` for a direction of no length"
//! does not survive.

use core::f64::consts::{PI, TAU};

use scx_num::extent1d::Extent1d;
use scx_num::fmath::{atan2, sin_cos};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use crate::Surface;
use scx_curve::arcs::Arcs;

/// The line a surface's parametrisation turns about: a cylinder's, cone's, sphere's or
/// torus's frame z through its origin, a revolution's axis. `None` for any other surface.
fn own_axis(surface: &Surface) -> Option<(Point3, Vec3)> {
    let axes = match surface {
        Surface::Cylinder(k) => k.axes(),
        Surface::Cone(k) => k.axes(),
        Surface::Sphere(k) => k.axes(),
        Surface::Torus(k) => k.axes(),
        Surface::Procedural(p) => {
            return match p.definition() {
                crate::Definition::Revolution(r) => Some((r.origin(), r.axis().as_vec())),
                _ => None,
            };
        }
        _ => return None,
    };
    Some((axes.o, axes.z))
}

/// A cylinder's, cone's, sphere's or torus's turn ([`turn_of`]): `S(u, v)` is `S(0, v)`
/// turned by `arcs.angle(u)` radians about the line through `origin` along `axis`
/// (right-handed).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Turn {
    /// A point of the axis: the frame's origin.
    pub origin: Point3,
    /// The axis, `X × Y` of the frame (the way `u` turns, whatever the surface's sense).
    pub axis: UnitVec3,
    /// The arcs of `u`: `arcs.angle(u)` is the angle `u` has turned from `S(0, v)`.
    pub arcs: Arcs,
}

/// The turn of an analytic surface of revolution (the pin's `eval_surface` draws exactly
/// these four as a revolution, PF4705): `u` is the angle about the frame's z in each, as
/// quarter arcs (a cylinder's by arc length). `None` for any other surface, a revolution
/// procedural included.
#[must_use]
pub fn turn_of(surface: &Surface) -> Option<Turn> {
    let (frame, arcs) = match surface {
        Surface::Cylinder(k) => (k.frame(), k.arcs()),
        Surface::Cone(k) => (k.frame(), crate::cone::U),
        Surface::Sphere(k) => (k.frame(), crate::sphere::U),
        Surface::Torus(k) => (k.frame(), crate::torus::TURN),
        _ => return None,
    };
    let axis = frame.x().as_vec().cross(frame.y().as_vec()).normalized()?;
    Some(Turn {
        origin: frame.origin(),
        axis,
        arcs,
    })
}

/// The distance of `q` from the line through `p` along `v` (not zero).
fn off_line(p: Point3, v: Vec3, q: Point3) -> f64 {
    let w = q - p;
    w.cross(v).length() / v.length()
}

/// Whether `surface` turns about the line through `origin` along `axis`: its own axis
/// ([`own_axis`]: a cylinder's, cone's, sphere's or torus's frame z, a revolution's axis) and
/// the line each pass within `tol` of the other's origin and of the points `reach` either side
/// of it along the line (the pin's `Axis2Placement::are_coaxial`). `false` for any other
/// surface, and for an own axis of no length.
///
/// A sphere answers for its frame's z, the axis its seam turns about, as the pin does; it is
/// revolved about every line through its centre, but its seam is not.
#[must_use]
pub fn turns_about(
    surface: &Surface,
    origin: Point3,
    axis: UnitVec3,
    tol: Length,
    reach: Length,
) -> bool {
    let Some((own_o, own_z)) = own_axis(surface) else {
        return false;
    };
    let Some(own_z) = own_z.normalized() else {
        return false;
    };
    let (own_z, z) = (own_z.as_vec(), axis.as_vec());
    let (tol, reach) = (tol.mm().abs(), reach.mm());
    let far = |p: Point3, v: Vec3, q: Point3| off_line(p, v, q) > tol;
    !(far(own_o, own_z, origin)
        || far(origin, z, own_o)
        || far(own_o, own_z, origin + z * reach)
        || far(own_o, own_z, origin - z * reach)
        || far(origin, z, own_o + own_z * reach)
        || far(origin, z, own_o - own_z * reach))
}

/// How a set of points lies about an axis ([`spread_about_axis`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AxisSpread {
    /// The least distance of a point from the axis.
    pub near: f64,
    /// The greatest.
    pub far: f64,
    /// The widest turn about the axis with no point in it (radians; a full turn when no point
    /// stands off the axis or only one direction does).
    pub gap: f64,
    /// The most a normal leans along the axis: the greatest `|n . axis|` of the unit normals,
    /// 0 with none.
    pub lean: f64,
}

/// The pin's share of a point's distance from the origin below which it counts as on the axis
/// for its turn (`geom::axial_section::spread_about_axis`, `1e-12` of `max(|w|, 1)`).
const ON_AXIS: f64 = 1e-12;

/// How `points` lie about the line through `origin` along `axis`, with `normals` of the
/// surfaces they lie on ([`AxisSpread`]). A point within [`ON_AXIS`] of its scale from the line
/// counts for the distances only; a normal of no length is skipped. `None` for no points or a
/// point or normal that is not finite.
#[must_use]
pub fn spread_about_axis(
    origin: Point3,
    axis: UnitVec3,
    points: &[Point3],
    normals: &[Vec3],
) -> Option<AxisSpread> {
    if points.is_empty() || !origin.is_finite() {
        return None;
    }
    let [k, e1, e2] = axis.as_vec().make_unit_ortho_vectors(None).ok()?;
    let (k, e1, e2) = (k.as_vec(), e1.as_vec(), e2.as_vec());
    let (mut near, mut far) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut angles = Vec::with_capacity(points.len());
    for &p in points {
        if !p.is_finite() {
            return None;
        }
        let w = p - origin;
        let r = k.cross(w).length();
        (near, far) = (near.min(r), far.max(r));
        if r > ON_AXIS * w.length().max(1.0) {
            angles.push(atan2(w.dot(e2), w.dot(e1)).rem_euclid(TAU));
        }
    }
    angles.sort_by(f64::total_cmp);
    let gap = match (angles.first(), angles.last()) {
        (Some(&a), Some(&b)) => angles
            .iter()
            .zip(angles.iter().skip(1))
            .map(|(x, y)| y - x)
            .fold(a + TAU - b, f64::max),
        _ => TAU,
    };
    let mut lean: f64 = 0.0;
    for &n in normals {
        if !n.is_finite() {
            return None;
        }
        if let Some(n) = n.normalized() {
            lean = lean.max(n.as_vec().dot(k).abs());
        }
    }
    Some(AxisSpread {
        near,
        far,
        gap,
        lean,
    })
}

/// `count` points `radius` from the line through `origin` along `axis`, at `level` along it
/// from `origin`, evenly round it from the axis's first square direction
/// (`make_unit_ortho_vectors`), turning right-handed about it. `None` for a level or radius
/// that is not finite.
#[must_use]
pub fn points_round_axis(
    origin: Point3,
    axis: UnitVec3,
    level: f64,
    radius: f64,
    count: usize,
) -> Option<Vec<Point3>> {
    if !(origin.is_finite() && level.is_finite() && radius.is_finite()) {
        return None;
    }
    let [k, e1, e2] = axis.as_vec().make_unit_ortho_vectors(None).ok()?;
    let centre = origin + k.as_vec() * level;
    // A count far below 2^53, so exact.
    #[allow(clippy::cast_precision_loss)]
    let n = count as f64;
    Some(
        (0..count)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let (sin, cos) = sin_cos(TAU * i as f64 / n);
                centre + e1.as_vec() * (radius * cos) + e2.as_vec() * (radius * sin)
            })
            .collect(),
    )
}

/// How near a cylinder's axis (mm) a point has no way out to the wall (the pin's).
const ON_THE_AXIS: f64 = 1e-12;
/// How near a cylinder's axis runs along a line: one less the cosine between them, about 4.5e-5
/// radians (the pin's).
const ALONG: f64 = 1e-9;

/// The point on the wall of the cylinder of `radius` about the line through `origin` along
/// `axis`, between `heights` along the axis from `origin`, square across from `p`. It is kept off
/// the rims: where `p` lies within 1% of the wall's length (at most 1e-3) of a rim or beyond it, the
/// point is a tenth of the wall's length (of at most 1) in from that rim. `None` when `p` is on the
/// axis or not finite, or the wall has no length.
#[must_use]
pub fn wall_point(
    p: Point3,
    origin: Point3,
    axis: UnitVec3,
    radius: f64,
    heights: Extent1d,
) -> Option<Point3> {
    let (start, end) = (heights.min(), heights.max());
    let v = p - origin;
    let along = v.dot(*axis);
    let radial = v - *axis * along;
    let off = radial.dot(radial).sqrt();
    if off <= ON_THE_AXIS || end <= start {
        return None;
    }
    let margin = ((end - start) * 0.01).min(1e-3);
    let inset = (end - start).min(1.0) * 0.1;
    let along = if along > start + margin && along < end - margin {
        along
    } else {
        along.clamp(start + inset, end - inset)
    };
    let on = origin + *axis * along + radial * (radius / off);
    on.is_finite().then_some(on)
}

/// Which way the z axis of `frame` (a cylinder's own axis) runs along the line through `point`
/// along `axis`, where it lies on that line. `None` when it is turned off the line's way (by more
/// than about 4.5e-5 radians) or the frame's origin lies farther than `off` from the line.
///
/// [`turns_about`] asks the same of a surface over a stated reach, and does not say which way.
#[must_use]
pub fn axis_sense(frame: &Frame, point: Point3, axis: UnitVec3, off: f64) -> Option<Sense> {
    let along = frame.z().dot(*axis);
    let across = (frame.origin() - point).project_to_plane(*axis);
    let on = along.abs() >= 1.0 - ALONG && across.length_squared() <= off * off;
    on.then_some(if along < 0.0 {
        Sense::Reversed
    } else {
        Sense::Forward
    })
}

/// The angles and heights about an axis that hold a hull ([`wedge_about_axis`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AxisWedge {
    /// The angles (radians), less than half a turn from least to greatest.
    pub angles: Extent1d,
    /// The heights along the axis from its origin.
    pub heights: Extent1d,
}

/// The wedge round every curve in the convex hull of `points` (a Bézier curve's control points
/// with positive weights, a polyline's points), about the line through `origin`: angles from
/// `radial` towards `tangent`, on the turn about the angle `near`, and heights along `axis`. The
/// three directions are square to one another, of either hand.
///
/// The hull lies between the points' least and greatest angles once those are less than half a
/// turn apart (a wedge that narrow is convex), and between their heights. `None` when they are
/// half a turn apart or more on that turn (also for a narrow hull opposite `near`, which the
/// turn's ends would split), a point is on the axis (it has no angle), or a number is not finite.
///
/// [`Cylinder::box_holding`](crate::Cylinder::box_holding) boxes a net in a cylinder's own uv,
/// on whichever turn the net lies.
#[must_use]
pub fn wedge_about_axis(
    points: &[Point3],
    origin: Point3,
    [radial, tangent, axis]: [UnitVec3; 3],
    near: f64,
) -> Option<AxisWedge> {
    let polar = points
        .iter()
        .map(|&p| {
            let v = p - origin;
            let height = v.dot(*axis);
            let off = v - *axis * height;
            let len = off.dot(off).sqrt();
            if !(len > 0.0 && len.is_finite() && height.is_finite()) {
                return None;
            }
            let angle = atan2(off.dot(*tangent), off.dot(*radial)) - near;
            Some((near + (angle - TAU * (angle / TAU).round()), height))
        })
        .collect::<Option<Vec<_>>>()?;
    let angles = Extent1d::hull(polar.iter().map(|&(angle, _)| angle))?;
    let heights = Extent1d::hull(polar.iter().map(|&(_, height)| height))?;
    (angles.max() - angles.min() < PI).then_some(AxisWedge { angles, heights })
}
