// Written for solidcorex. Apache-2.0.
//! The plane a face's own corners span, and whether the face's net stays on it (rows `PF7782`,
//! `PF7783`).
//!
//! A choice between two bodies must answer alike for a face stored as a plane and for the same
//! face written as a net, with geometry promotion disabled too (row `PF6194`): no surface is
//! looked for in the net. The plane is made here from the body's own points, a vertex or an
//! edge's line and the face's other vertices, and the net is only measured against it.

use scx_brep::{Brep, FaceId, UvSide};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

/// The points tried along each parameter for one of the face proved off the plane.
const TRIED: u32 = 8;

/// How a net stands to the plane its face's corners span.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum OwnPlane {
    /// The whole face stays within the tolerance of the plane through `at` square to the unit
    /// `normal`. A bound of place alone, not of the net's normals.
    On { at: Point3, normal: Vec3 },
    /// A point of the face is proved farther than the tolerance from that plane.
    Off { at: Point3, normal: Vec3 },
    /// Neither is proved. `seen` where every point tried on the face lies within the tolerance
    /// and one was tried: a sample, no proof.
    Untold {
        at: Point3,
        normal: Vec3,
        seen: bool,
    },
}

impl OwnPlane {
    /// The plane: its point and unit normal.
    pub(crate) const fn plane(&self) -> (Point3, Vec3) {
        match *self {
            Self::On { at, normal }
            | Self::Off { at, normal }
            | Self::Untold { at, normal, .. } => (at, normal),
        }
    }
}

/// The plane through `at` that `face`'s vertices span: with the direction `along` (a straight
/// edge of the face through `at`) and the vertex farthest from that line, or where it is `None`
/// with the farthest vertex and the one farthest from the line to it. Its normal is turned to
/// `toward`'s side. `None` where they span none.
fn spanned(
    body: &Brep,
    face: FaceId,
    at: Point3,
    along: Option<Vec3>,
    toward: Vec3,
) -> Option<Vec3> {
    let corners: Vec<Point3> = body
        .face(face)?
        .uses()
        .flat_map(|u| {
            let e = u.edge();
            [e.start().point(), e.end().point()]
        })
        .collect();
    let farthest = |by: &dyn Fn(Vec3) -> Vec3| {
        corners
            .iter()
            .map(|&c| by(c - at))
            .max_by(|a, b| a.length().total_cmp(&b.length()))
    };
    let along = match along {
        Some(d) => d,
        None => *farthest(&|d| d)?.normalized()?,
    };
    let n = *farthest(&|d| along.cross(d))?.normalized()?;
    let side = n.dot(toward);
    if side == 0.0 || side.is_nan() {
        return None;
    }
    Some(if side > 0.0 { n } else { -n })
}

/// How the net of `face` stands to the plane its own vertices span through `at` ([`spanned`]),
/// within `tol`. `None` for a face that is no net, or whose corners span no plane.
///
/// On it where the control points of the net's knot spans over the face's uv box are, by the
/// hull property, their rounding counted. Off it only where a point proved inside the face's
/// loops is, so a net that leaves the plane outside its face is not called curved: that is
/// [`OwnPlane::Untold`].
///
/// perf: one pass over a net's control points, and up to [`TRIED`] squared points of a face not
/// held; nothing for any other surface.
pub(crate) fn of_net(
    body: &Brep,
    face: FaceId,
    at: Point3,
    along: Option<Vec3>,
    toward: Vec3,
    tol: f64,
) -> Option<OwnPlane> {
    let f = body.face(face)?;
    let s = f.surface();
    let Surface::Nurbs(net) = s else {
        return None;
    };
    let normal = spanned(body, face, at, along, toward)?;
    let Some(over) = f.uv_box().and_then(|b| crate::flat::clipped(s, b)) else {
        let seen = false;
        return Some(OwnPlane::Untold { at, normal, seen });
    };
    let [nx, ny, nz] = [normal.x, normal.y, normal.z].map(Ivl::from);
    let height = |x: Ivl, y: Ivl, z: Ivl| nx * x + ny * y + nz * z;
    let base = height(Ivl::from(at.x), Ivl::from(at.y), Ivl::from(at.z));
    // the unit normal's own rounding
    let most = tol * (1.0 - 8.0 * f64::EPSILON);
    let held = net.visit_hulls_over(&over, |hull| {
        let off = hull.range_along(normal) - base;
        (-most <= off.lo && off.hi <= most).then_some(())
    });
    if held.is_some() {
        return Some(OwnPlane::On { at, normal });
    }
    let least = tol * (1.0 + 8.0 * f64::EPSILON);
    let part = |i: u32, lo: f64, hi: f64| lo + (hi - lo) * (f64::from(i) + 0.5) / f64::from(TRIED);
    // the points of the face tried, and how many of them are within the tolerance
    let (mut tried, mut near) = (0_u32, 0_u32);
    for i in 0..TRIED {
        for j in 0..TRIED {
            let (u, v) = (
                part(i, over.x_min(), over.x_max()),
                part(j, over.y_min(), over.y_max()),
            );
            if f.contains_uv(Point2::new(u, v)) != Some(UvSide::Inside) {
                continue;
            }
            tried += 1;
            let Some(b) = Extent2d::from_bounds(u, v, u, v).and_then(|uv| s.box_over(uv)) else {
                continue;
            };
            let (lo, hi) = (b.min(), b.max());
            let off = height(
                Ivl::new(lo.x, hi.x),
                Ivl::new(lo.y, hi.y),
                Ivl::new(lo.z, hi.z),
            ) - base;
            if off.lo > least || off.hi < -least {
                return Some(OwnPlane::Off { at, normal });
            }
            if -most <= off.lo && off.hi <= most {
                near += 1;
            }
        }
    }
    let seen = tried > 0 && near == tried;
    Some(OwnPlane::Untold { at, normal, seen })
}

/// The plane through `at` square to the unit `normal`, as a surface whose natural normal it is.
pub(crate) fn surface(at: Point3, normal: Vec3) -> Option<Surface> {
    let frame = Frame::toward_first(at, normal, &[Vec3::X, Vec3::Y, Vec3::Z])?;
    Some(Surface::Plane(Plane::new(frame)))
}
