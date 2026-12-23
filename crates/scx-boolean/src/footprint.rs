// Written for solidcorex. Apache-2.0.
//! PF7541: the most volume a film between two faces read as one place can hold, for the bound
//! the result records on a film it leaves out ([`scx_brep::Removed::bound`]).
//!
//! The film's area is read on one of its faces, and walls that lean carry it wider on the
//! other: a pocket 39 wide where its walls meet a plate's underside, cut to a floor under the
//! resolution short of it, leaves out more than the floor's area times the web's thickness.
//! So the footprint is bounded across the whole thickness.
//!
//! Proof. Let `P` be what the two faces share, over one of them, `d` the most they stand
//! apart, and `Q` the film's section at some height between them. A point of `Q` outside `P`
//! is reached from `P`'s rim along a wall, which moves aside by at most `cot` of its angle to
//! the faces per unit of height. So `Q` lies within `drift = d cot` of `P`, whose neighbourhood
//! that wide has an area of at most `A + L drift + pi drift^2` for each convex piece of area
//! `A` and perimeter `L` (Steiner). A wall whose angle has no such bound adds instead the area
//! it can lie over within the film. The volume is the sections' integral over the heights.
//!
//! Corners. Where two walls meet, the walls' own drift does not hold the corner: in a wedge of
//! angle `t` with both sides moved out by `drift` it moves by `drift / sin(t / 2)`. A point of `Q`
//! outside `P` and farther than `drift` from it lies on the inner side of both walls and outside
//! where one of them stood, so within `drift` of the way the corner went, which is no longer than
//! the corner's `reach`: two strips of `reach` by `drift` hold all such points. Two flat walls meet
//! along a line, whose lean to the faces gives the reach. A rod that lies along the film and a flat
//! end square to it meet on that end, where the corner goes as far as the rod's side does. Any
//! other two are taken to reach as far as the shorter wall is long.

use core::f64::consts::PI;

use scx_brep::{Brep, Face, FaceId};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::geom::Operands;
use crate::guard::feet_rounding;

/// What a film's two faces share, over one of them.
#[derive(Debug, Clone, Default)]
pub(crate) struct Shared {
    /// An upper bound on its area.
    pub(crate) area: f64,
    /// An upper bound on the perimeters of the convex pieces holding it, summed.
    pub(crate) rim: f64,
    /// How many those are.
    pub(crate) pieces: f64,
    /// Their corners in the first face's uv, where the pieces are polygons there.
    pub(crate) corners: Vec<Point2>,
}

/// An upper bound on the length of the closed polygon `poly` of `surface`'s uv; `None` for a
/// surface whose uv has no such scale here.
pub(crate) fn rim(surface: &Surface, poly: &[Point2]) -> Option<f64> {
    let (su, sv) = match surface {
        Surface::Plane(_) => (1.0, 1.0),
        Surface::Cylinder(c) => (c.radius().mm(), 1.0),
        Surface::Sphere(s) => (s.radius().mm(), s.radius().mm()),
        _ => return None,
    };
    let around = poly.iter().zip(poly.iter().cycle().skip(1));
    let sum: f64 = around
        .map(|(p, q)| scx_num::fmath::hypot((q.x - p.x) * su, (q.y - p.y) * sv))
        .sum();
    Some(sum * (1.0 + gamma(poly.len() + 4)))
}

/// [`rim`] of the uv box `b`.
pub(crate) fn box_rim(surface: &Surface, b: Extent2d) -> Option<f64> {
    rim(surface, &corners(b))
}

/// The corners of `b`, in order round it.
fn corners(b: Extent2d) -> [Point2; 4] {
    let (lo, hi) = (b.min(), b.max());
    [lo, Point2::new(hi.x, lo.y), hi, Point2::new(lo.x, hi.y)]
}

/// An upper bound on the volume of the film between `faces` (`a`'s, then `b`'s) over `shared`:
/// its whole footprint times the most its sides stand apart, no less than the resolution.
/// `toward`: as [`crate::guard::pair_depth`]'s.
///
/// A film on a plane, a cylinder or a sphere. On any other surface the footprint is `shared`
/// alone, as no width of its rim is read there: the bound does not cover walls that lean.
///
/// perf: one box test per face beside the two, and a closed form for a plane's, a cylinder's,
/// a cone's or a sphere's wall near the film; `CELLS^2` boxes and normals for a wall of any
/// other kind near it. Only for a film left out.
pub(crate) fn film_volume(
    ops: Operands<'_>,
    faces: [FaceId; 2],
    shared: &Shared,
    toward: Option<Vec3>,
) -> f64 {
    let zone = ops.a.resolution().zone().mm();
    let (Some(a), Some(b)) = (ops.a.face(faces[0]), ops.b.face(faces[1])) else {
        return f64::INFINITY;
    };
    // The pair was read as one place, so it stands within the reach it was read at.
    let depth = apart(a, b, shared)
        .unwrap_or_else(|| {
            crate::guard::pair_depth(ops, faces, toward).min(ops.coincidence(None, None))
        })
        .max(zone);
    let grown = grown(ops, [a, b], shared, 2.0 * depth);
    // Two planes part farther over what the footprint gains, by their tilt.
    let tilt = match (a.surface(), b.surface()) {
        (Surface::Plane(p), Surface::Plane(q)) => p
            .frame()
            .z()
            .as_vec()
            .cross(q.frame().z().as_vec())
            .length(),
        _ => 0.0,
    };
    let depth = if grown.drift > 0.0 {
        depth + 2.0 * tilt * grown.drift
    } else {
        depth
    };
    (shared.area + grown.area) * grown.outward * depth * (1.0 + gamma(4))
}

/// The most two planes stand apart over the shared polygons, along `a`'s normal, with its
/// rounding: an affine height is largest at a corner. `None` for any other pair, or with no
/// polygon.
fn apart(a: Face<'_>, b: Face<'_>, shared: &Shared) -> Option<f64> {
    let (Surface::Plane(p), Surface::Plane(q)) = (a.surface(), b.surface()) else {
        return None;
    };
    let n = q.frame().z().as_vec();
    let lean = n.dot(p.frame().z().as_vec()).abs();
    shared
        .corners
        .iter()
        .map(|&uv| {
            let at = p.point(uv);
            (at - q.frame().origin()).dot(n).abs() / lean + feet_rounding([a, b], at)
        })
        .reduce(f64::max)
}

/// What a footprint gains across a film.
struct Grown {
    /// The area gained.
    area: f64,
    /// How far aside it reaches where the walls' lean bounds that.
    drift: f64,
    /// The most an area on `a` grows moved off it by the film's thickness.
    outward: f64,
}

/// What the footprint `shared` gains over a film `band` thick between `pair`, from the walls
/// beside the two faces that come near it.
fn grown(ops: Operands<'_>, pair: [Face<'_>; 2], shared: &Shared, band: f64) -> Grown {
    let [a, b] = pair;
    let outward = match a.surface() {
        Surface::Plane(_) => 1.0,
        Surface::Cylinder(c) => 1.0 + band / c.radius().mm(),
        Surface::Sphere(s) => (1.0 + band / s.radius().mm()) * (1.0 + band / s.radius().mm()),
        _ => {
            return Grown {
                area: 0.0,
                drift: 0.0,
                outward: 1.0,
            };
        }
    };
    let near = Extent2d::hull(shared.corners.iter().copied())
        .and_then(|uv| a.surface().box_over(uv))
        .or_else(|| a.bounding_box());
    let (mut drift, mut over) = (0.0_f64, 0.0_f64);
    let mut walls: Vec<(Face<'_>, Option<Extent3d>, f64)> = Vec::new();
    for (body, face) in [(ops.a, a), (ops.b, b)] {
        for wall in beside(body, face) {
            let wall_box = wall.bounding_box();
            if let (Some(x), Some(y)) = (&near, &wall_box)
                && x.are_disjoint(y, 2.0 * band)
            {
                continue;
            }
            let size = wall_box.map_or(f64::INFINITY, |x| x.size().length());
            match aside(a.surface(), wall.surface(), band, wall_box.as_ref()) {
                Some(d) if d <= size => drift = drift.max(d),
                _ => over += lying(a.surface(), wall, wall_box.as_ref(), band),
            }
            walls.push((wall, wall_box, size));
        }
    }
    let reach = if drift > 0.0 {
        corners_reach(a.surface(), &walls, band, drift)
    } else {
        0.0
    };
    let ring = shared.rim * drift + shared.pieces * PI * drift * drift + 2.0 * reach * drift;
    Grown {
        area: (ring + over) * (1.0 + gamma(12)),
        drift,
        outward,
    }
}

/// The most the corners between the `walls` move aside across a height of `band`, summed: of
/// every two that come together there (module docs, "Corners").
///
/// perf: one box test for each two of the walls near the film.
fn corners_reach(
    on: &Surface,
    walls: &[(Face<'_>, Option<Extent3d>, f64)],
    band: f64,
    drift: f64,
) -> f64 {
    let mut sum = 0.0;
    for (i, (f, f_box, f_size)) in walls.iter().enumerate() {
        for (g, g_box, g_size) in walls.iter().skip(i + 1) {
            if let (Some(x), Some(y)) = (f_box, g_box)
                && x.are_disjoint(y, 2.0 * (band + drift))
            {
                continue;
            }
            let shorter = f_size.min(*g_size);
            let reach = match (on, f.surface(), g.surface()) {
                (Surface::Plane(p), Surface::Plane(f), Surface::Plane(g)) => corner_reach(
                    p.frame().z().as_vec(),
                    [f.frame().z().as_vec(), g.frame().z().as_vec()],
                    band,
                ),
                (on, Surface::Cylinder(rod), Surface::Plane(end))
                | (on, Surface::Plane(end), Surface::Cylinder(rod))
                    if square_end(on, rod, end) =>
                {
                    2.0 * drift
                }
                _ => f64::INFINITY,
            };
            sum += reach.min(shorter);
        }
    }
    sum * (1.0 + gamma(walls.len() * walls.len() + 1))
}

/// Whether `rod` lies along `on` and the plane `end` stands square to it, both to a tenth: the
/// corner between them stays on `end`, so it moves by the rod's own drift and a tenth of it
/// for each of the two tilts, under twice the drift.
fn square_end(on: &Surface, rod: &scx_surface::Cylinder, end: &scx_surface::Plane) -> bool {
    let z = rod.frame().z().as_vec();
    let along = match on {
        Surface::Plane(p) => p.frame().z().as_vec().dot(z).abs() < 0.1,
        Surface::Cylinder(c) => c.frame().z().as_vec().cross(z).length() < 0.1,
        _ => false,
    };
    along && end.frame().z().as_vec().cross(z).length() < 0.1
}

/// How far the line two planes of normals `walls` share moves aside across a height of `band`
/// along `n`, at most; infinite where it may run square to `n`.
fn corner_reach(n: Vec3, walls: [Vec3; 2], band: f64) -> f64 {
    let e = walls[0].cross(walls[1]);
    let up = e.dot(n).abs() - gamma(12);
    if up <= 0.0 {
        return f64::INFINITY;
    }
    band * (e.cross(n).length() + gamma(12)) / up * (1.0 + gamma(8))
}

/// The faces of `body` across `face`'s edges, each once.
fn beside<'b>(body: &'b Brep, face: Face<'b>) -> Vec<Face<'b>> {
    let mut ids: Vec<FaceId> = face
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .flat_map(|u| u.edge().fins().map(|fin| fin.face))
        .filter(|&f| f != face.id())
        .collect();
    ids.sort_unstable();
    ids.dedup();
    ids.into_iter().filter_map(|f| body.face(f)).collect()
}

/// How far aside `wall` moves along `on` across a height of `band`, at most, rounded up; `None`
/// where its angle to `on` has no bound here. `over`: the box of the wall as it is trimmed.
fn aside(on: &Surface, wall: &Surface, band: f64, over: Option<&Extent3d>) -> Option<f64> {
    let size = over.map_or(f64::INFINITY, |x| x.size().length());
    // The most the unit normals' product can be, over all of a wall of one lean.
    let cos = match (on, wall) {
        (Surface::Plane(p), Surface::Plane(w)) => {
            p.frame().z().as_vec().dot(w.frame().z().as_vec()).abs()
        }
        (Surface::Plane(p), Surface::Cylinder(w)) => {
            let (n, z) = (p.frame().z().as_vec(), w.frame().z().as_vec());
            let along = n.dot(z).abs();
            // The rod lies along the plane: square to its axis its section is a circle, whose
            // heights along the plane's normal are `up` of those in its own plane.
            let up = n.cross(z).length();
            if let Some(over) = over
                && along * size <= band
                && up > 0.5
            {
                let high = axis_height(w, over, p.frame().origin(), n);
                return Some(round(w.radius().mm(), high / up, band / up));
            }
            n.cross(z).length()
        }
        (Surface::Plane(p), Surface::Cone(w)) => {
            let (n, z) = (p.frame().z().as_vec(), w.frame().z().as_vec());
            let (sin, cos) = scx_num::fmath::sin_cos(w.half_angle());
            cos.abs() * n.cross(z).length() + sin.abs() * n.dot(z).abs()
        }
        (Surface::Plane(p), Surface::Sphere(w)) => {
            let n = p.frame().z().as_vec();
            let high = (w.frame().origin() - p.frame().origin()).dot(n).abs();
            return Some(round(w.radius().mm(), high, band));
        }
        (Surface::Cylinder(c), Surface::Plane(w)) => c
            .frame()
            .z()
            .as_vec()
            .cross(w.frame().z().as_vec())
            .length(),
        (Surface::Cylinder(c), Surface::Cylinder(w)) => return rods(c, w, band, over?),
        (Surface::Sphere(s), Surface::Plane(w)) => {
            let n = w.frame().z().as_vec();
            let high = (s.frame().origin() - w.frame().origin()).dot(n).abs();
            (high + band) / s.radius().mm()
        }
        _ => return None,
    };
    // A product of two rounded unit normals: none where the wall stands square.
    let cos = if cos <= gamma(8) { 0.0 } else { cos + gamma(8) };
    let sin = (1.0 - cos * cos).max(0.0).sqrt();
    (sin > 0.0).then(|| band * cos / sin * (1.0 + gamma(8)))
}

/// The stretch of the axis of `rod` beside the box `over`, from its frame's origin, which may lie
/// anywhere along it.
fn stretch(rod: &scx_surface::Cylinder, over: &Extent3d) -> [f64; 2] {
    let (o, z) = (rod.frame().origin(), rod.frame().z().as_vec());
    let [lo, hi] = over.span_along(o, z);
    // The corners' offsets from the origin are rounded, and multiplied out.
    let slack =
        gamma(8) * (Vec3::new(o.x, o.y, o.z).length() + lo.abs() + hi.abs() + size_of(over));
    [lo - slack, hi + slack]
}

fn size_of(b: &Extent3d) -> f64 {
    let (lo, hi) = (b.min(), b.max());
    Vec3::new(lo.x, lo.y, lo.z).length() + Vec3::new(hi.x, hi.y, hi.z).length()
}

/// The most the axis of `rod` stands off the plane through `at` square to `n`, beside the box
/// `over`: linear along the axis, so at an end of the [`stretch`]. Its rounding is on it.
fn axis_height(rod: &scx_surface::Cylinder, over: &Extent3d, at: Point3, n: Vec3) -> f64 {
    let (o, z) = (rod.frame().origin(), rod.frame().z().as_vec());
    let i = |x: f64| Ivl::new(x, x);
    let base =
        (i(o.x) - i(at.x)) * i(n.x) + (i(o.y) - i(at.y)) * i(n.y) + (i(o.z) - i(at.z)) * i(n.z);
    let rise = i(z.x) * i(n.x) + i(z.y) * i(n.y) + i(z.z) * i(n.z);
    let [lo, hi] = stretch(rod, over);
    (base + Ivl::new(lo, hi) * rise).mag()
}

/// [`aside`] for the rod `wall` beside the rod `on`; `None` unless their axes are parallel to
/// within `band` over the wall's length.
///
/// Proof. Square to the axes, `d` apart, a point of the wall's circle at the angle `t` from the
/// line of centres is `rho` from `on`'s axis, `rho^2 = d^2 + r^2 + 2 d r cos t`. From either end
/// of that line `|rho^2 - rho_0^2| = 2 d r (1 - cos t) >= 4 d (r t)^2 / (pi^2 r)`, so an arc within
/// a height `h` of the end is at most `(pi / 2) (h (rho + rho_0) r / d)^(1/2)` long to each side. Away
/// from the ends an arc rises faster, so none within the band is longer than the two sides.
fn rods(
    on: &scx_surface::Cylinder,
    wall: &scx_surface::Cylinder,
    band: f64,
    over: &Extent3d,
) -> Option<f64> {
    let size = over.size().length();
    let (z, w) = (on.frame().z().as_vec(), wall.frame().z().as_vec());
    let turn = z.cross(w).length();
    if turn * size > band {
        return None;
    }
    let (ra, r) = (on.radius().mm(), wall.radius().mm());
    // The axes' distance beside the wall, not where the frames' origins lie: from one point there
    // it changes by no more than the axes turn apart over the wall.
    let mid = {
        let [lo, hi] = stretch(wall, over);
        wall.frame().origin() + w * (0.5 * (lo + hi))
    };
    let far = mid - on.frame().origin();
    let d = far.cross(z).length() - turn * size - gamma(12) * (far.length() + size_of(over));
    // The band either side of `on`, and the axes' turn over the wall.
    let h = 4.0 * band;
    (d > band).then(|| PI * (h * 2.0 * (ra + h) * r / (d - band)).sqrt() * (1.0 + gamma(12)))
}

/// How far aside a circle of radius `r` moves across heights within `band` of a line `high`
/// from its centre: by its steepest lean there, and no more than the two halves of the cap
/// `band` high at its top, each `(2 r band)^(1/2)` wide.
fn round(r: f64, high: f64, band: f64) -> f64 {
    let cap = 2.0 * (2.0 * r * 2.0 * band).sqrt();
    let cos = (high + band) / r;
    let lean = if cos < 1.0 {
        2.0 * band * cos / (1.0 - cos * cos).sqrt()
    } else {
        f64::INFINITY
    };
    cap.min(lean) * (1.0 + gamma(8))
}

/// The cells a side of a wall's uv box is cut into by [`lying`]: a bound on the work, not a
/// tolerance; the sum is an upper bound for any count.
const CELLS: usize = 16;

/// An upper bound on the area over `on` of what of `wall` lies within `band` of it: the area
/// each of its cells near the plane shows it, or for any other surface the wall's whole area.
/// Where that cannot be enclosed, the square of the wall's box's diagonal.
fn lying(on: &Surface, wall: Face<'_>, wall_box: Option<&Extent3d>, band: f64) -> f64 {
    let coarse = wall_box.map_or(f64::INFINITY, |x| x.size().dot(x.size()));
    let Some(uv) = wall.uv_box() else {
        return coarse;
    };
    let surface = wall.surface();
    let Surface::Plane(p) = on else {
        return Some(crate::removed::area_over_cells(surface, uv))
            .filter(|a| a.is_finite())
            .unwrap_or(coarse);
    };
    let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
    cells(uv)
        .map(|cell| shown(surface, cell?, o, n, band))
        .sum::<Option<f64>>()
        .map_or(coarse, |a| a * (1.0 + gamma(CELLS * CELLS)))
}

/// `uv` cut into [`CELLS`] by [`CELLS`] cells that share their computed sides.
fn cells(uv: Extent2d) -> impl Iterator<Item = Option<Extent2d>> {
    let (x, y) = (uv.x_interval(), uv.y_interval());
    #[expect(clippy::cast_precision_loss, reason = "a small count")]
    let at = |e: scx_num::extent1d::Extent1d, i: usize| {
        if i == CELLS {
            e.max()
        } else {
            e.min() + e.length() * (i as f64) / (CELLS as f64)
        }
    };
    (0..CELLS * CELLS).map(move |k| {
        let (i, j) = (k / CELLS, k % CELLS);
        Extent2d::from_corners(
            Point2::new(at(x, i), at(y, j)),
            Point2::new(at(x, i + 1), at(y, j + 1)),
        )
    })
}

/// The area `surface` over `cell` shows the plane through `o` square to `n`, at most; 0 where
/// the cell stays more than `band` off that plane, `None` where it cannot be enclosed.
fn shown(surface: &Surface, cell: Extent2d, o: Point3, n: Vec3, band: f64) -> Option<f64> {
    let [lo, hi] = surface.box_over(cell)?.span_along(o, n);
    if lo > band || hi < -band {
        return Some(0.0);
    }
    let normal = surface.normal_over(cell)?;
    let up = normal.dot(Vec3::new(Ivl::from(n.x), Ivl::from(n.y), Ivl::from(n.z)));
    let (w, h) = (cell.x_interval().length(), cell.y_interval().length());
    Some(up.mag() * w * h * (1.0 + gamma(4)))
}

#[cfg(test)]
mod tests;
