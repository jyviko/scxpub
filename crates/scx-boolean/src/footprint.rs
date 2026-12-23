// Written for solidcorex. Apache-2.0.
//! PF7541: the most volume a film between two faces read as one place can hold, for the bound
//! the result records on a film it leaves out ([`scx_brep::Removed::bound`]).
//!
//! The film's area is read on one of its faces, and walls that lean carry it wider on the
//! other: a pocket 39 wide where its walls meet a plate's underside, cut to a floor under the
//! resolution short of it, leaves out more than the floor's area times the web's thickness.
//! So the footprint is bounded across the whole thickness.
//!
//! Proof. Let `P` be what the two faces share, over one of them, and `K` the lump left out, no
//! higher than `deep` off that face. Take a line along the film's normal (a radius, for a film on
//! a cylinder or a ball) and a stretch of it in `K`. It ends on `K`'s boundary: on both faces, and
//! then it is over `P`, or on a wall at one end at least, and then it is over what that wall shows
//! the face within the film. So `K` lies over `P` and the walls' own shadows, and its volume is no
//! more than `P`'s area times the most the faces part over `P`, and the shadows' areas times
//! `deep`. Nothing is asked of where walls meet, of how many branches a wall has in the film, or
//! of stretches where a wall leaves the film and comes back: each is in its wall's shadow.
//!
//! A wall's shadow ([`shadow`]) is the integral over the heights of `cot` of its angle to the face
//! along its level line there. The level lines of a plane, a cylinder, a cone or a ball over a
//! flat face are convex, so those within a box of diagonal `D` are at most `pi D` long, both
//! branches of a closed one counted; a flat wall's is straight, at most `D`. Where a rod lies
//! along the face the lean has no bound, and the shadow is read square to its axis instead, both
//! its sides, over all of its trimmed length: at a height where it only touches the face it
//! can lie in the film anywhere along that.
//!
//! Which walls: those whose boxes come on `P`'s, then those that come on a wall with a shadow, as
//! the film can go on there, until no more do.
//!
//! A gap closed under a post is bounded by the post's walls run on to the other face, so a wall
//! read by its lean is taken as much longer as it runs across the film's thickness. A wall read
//! by the cells of its box is not: that stretch of a gap is not in the bound.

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
    /// Their corners in the first face's uv, where the pieces are polygons there.
    pub(crate) corners: Vec<Point2>,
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
/// other kind near it. Where a wall near it leans, one box test per face of both operands, again
/// for each round that finds more such walls. Only for a film left out.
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
    // Two planes part farther over what the footprint gains, by their tilt.
    let tilt = match (a.surface(), b.surface()) {
        (Surface::Plane(p), Surface::Plane(q)) => {
            let turn = p.frame().z().as_vec().cross(q.frame().z().as_vec());
            turn.length() + gamma(8)
        }
        _ => 0.0,
    };
    let grown = grown(ops, [a, b], shared, depth, tilt);
    let gained = if grown.area > 0.0 {
        grown.area * grown.deep
    } else {
        0.0
    };
    (shared.area * depth + gained) * grown.outward * (1.0 + gamma(6))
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
    /// The area gained: the shadows of the walls in the film, summed.
    area: f64,
    /// The most the film is thick over it.
    deep: f64,
    /// The most an area on `a` grows moved off it by the film's thickness.
    outward: f64,
}

/// What the footprint `shared` gains over a film between `pair` that is `depth` thick over it,
/// and thicker by `tilt` for each unit of length away from it (module docs, "Which walls").
fn grown(ops: Operands<'_>, pair: [Face<'_>; 2], shared: &Shared, depth: f64, tilt: f64) -> Grown {
    let [a, b] = pair;
    let none = |outward| Grown {
        area: 0.0,
        deep: depth,
        outward,
    };
    if !matches!(
        a.surface(),
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Sphere(_)
    ) {
        return none(1.0);
    }
    let first = Extent2d::hull(shared.corners.iter().copied())
        .and_then(|uv| a.surface().box_over(uv))
        .or_else(|| a.bounding_box());
    let mut deep = depth;
    // Once more where the walls take the film so far that its faces part more there: `deep`
    // grows with the walls' boxes alone, which are finitely many.
    loop {
        let band = 2.0 * deep;
        let (area, far) = shadows(ops, [a, b], first, band);
        let outward = outward(a.surface(), band);
        if area <= 0.0 {
            return none(outward);
        }
        let reached = if tilt > 0.0 {
            depth + tilt * far
        } else {
            depth
        };
        if reached <= deep || !reached.is_finite() {
            return Grown {
                area,
                deep: deep.max(reached),
                outward,
            };
        }
        deep = reached;
    }
}

/// The most an area on `on` grows moved off it by `band`.
fn outward(on: &Surface, band: f64) -> f64 {
    match on {
        Surface::Cylinder(c) => 1.0 + band / c.radius().mm(),
        Surface::Sphere(s) => (1.0 + band / s.radius().mm()) * (1.0 + band / s.radius().mm()),
        _ => 1.0,
    }
}

/// The shadows of the walls within `band` of `pair`'s first face, summed, and how far across
/// the boxes of those and of `first`, the shared region's, reach (`None`: everywhere).
fn shadows(
    ops: Operands<'_>,
    pair: [Face<'_>; 2],
    first: Option<Extent3d>,
    band: f64,
) -> (f64, f64) {
    let on = pair[0].surface();
    let (mut sum, mut region) = (0.0_f64, first);
    let mut found = false;
    let mut walls: Vec<Face<'_>> = [(ops.a, pair[0]), (ops.b, pair[1])]
        .into_iter()
        .flat_map(|(body, face)| beside(body, face))
        .collect();
    loop {
        let (mut left, mut more) = (Vec::new(), false);
        for wall in walls {
            let wall_box = wall.bounding_box();
            if wall_box.is_some_and(|x| clear(on, &x, band)) {
                continue;
            }
            if let (Some(x), Some(y)) = (&region, &wall_box)
                && x.are_disjoint(y, 2.0 * band)
            {
                left.push(wall);
                continue;
            }
            let area = shadow(on, wall, wall_box.as_ref(), band);
            if area > 0.0 {
                sum += area * (1.0 + gamma(2));
                more = true;
                region = match (region, wall_box) {
                    (Some(x), Some(y)) => Some(x.union(y)),
                    _ => None,
                };
            }
        }
        if !more {
            break;
        }
        walls = left;
        if !found {
            // The film goes on under a wall: any face of the two bodies may bound it there.
            found = true;
            let known: Vec<FaceId> = beside(ops.a, pair[0]).iter().map(|f| f.id()).collect();
            let seen: Vec<FaceId> = beside(ops.b, pair[1]).iter().map(|f| f.id()).collect();
            let rest = |body, own: FaceId, known: Vec<FaceId>| {
                Brep::faces(body).filter(move |f| f.id() != own && !known.contains(&f.id()))
            };
            walls.extend(rest(ops.a, pair[0].id(), known));
            walls.extend(rest(ops.b, pair[1].id(), seen));
        }
    }
    let far = region.map_or(f64::INFINITY, |x| x.size().length());
    (sum, far)
}

/// Whether all of `wall`, a box, stays more than `band` off `on`.
fn clear(on: &Surface, wall: &Extent3d, band: f64) -> bool {
    // A point's distance from a cylinder's axis or a ball's centre changes by no more than the
    // point moves.
    let off = |rho: f64, r: f64| {
        let half = 0.5 * wall.size().length();
        (rho - r).abs() > (half + band) * (1.0 + gamma(8)) + gamma(12) * (rho + r)
    };
    match on {
        Surface::Plane(p) => {
            let [lo, hi] = wall.span_along(p.frame().origin(), p.frame().z().as_vec());
            lo > band || hi < -band
        }
        Surface::Cylinder(c) => {
            let from = wall.mid() - c.frame().origin();
            off(from.cross(c.frame().z().as_vec()).length(), c.radius().mm())
        }
        Surface::Sphere(s) => off((wall.mid() - s.frame().origin()).length(), s.radius().mm()),
        _ => false,
    }
}

/// An upper bound on the area over `on`, a plane, a cylinder or a ball, of what of `wall` lies
/// within `band` of it (module docs).
fn shadow(on: &Surface, wall: Face<'_>, wall_box: Option<&Extent3d>, band: f64) -> f64 {
    // A radius meets `on` where the wall's own area is this much larger, at most.
    let inward = |r: f64| {
        if band < r {
            1.0 / (1.0 - band / r)
        } else {
            f64::INFINITY
        }
    };
    let scale = match on {
        Surface::Cylinder(c) => inward(c.radius().mm()),
        Surface::Sphere(s) => inward(s.radius().mm()) * inward(s.radius().mm()),
        _ => 1.0,
    };
    let closed = wall_box.and_then(|b| by_lean(on, wall.surface(), band, b));
    let coarse = wall_box.map_or(f64::INFINITY, |x| x.size().dot(x.size()));
    let area = match closed {
        Some(x) if x <= coarse => x,
        Some(x) => x.min(lying(on, wall, wall_box, band)),
        None => lying(on, wall, wall_box, band),
    };
    if area > 0.0 {
        area * scale * (1.0 + gamma(8))
    } else {
        0.0
    }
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

/// [`shadow`] in closed form, rounded up; `None` where the wall's angle to `on` has no bound here
/// and it is no rod along it. `over`: the box of the wall as it is trimmed.
fn by_lean(on: &Surface, wall: &Surface, band: f64, over: &Extent3d) -> Option<f64> {
    let size = over.size().length();
    // The shadow of a wall whose unit normal's part along the film's is `cos` at most and whose
    // level lines within a box are `turns` times its diagonal long: the box grown by what the wall
    // runs on across the film. `band` either side of the face.
    let leaning = |cos: f64, turns: f64| {
        // A product of two rounded unit normals: none where the wall stands square.
        let cos = if cos <= gamma(8) { 0.0 } else { cos + gamma(8) };
        let sin = (1.0 - cos * cos).max(0.0).sqrt();
        (sin > 0.0).then(|| {
            let long = turns * (size + 4.0 * band / sin);
            2.0 * band * cos / sin * long * (1.0 + gamma(12))
        })
    };
    let least = |x: Option<f64>, y: f64| Some(x.map_or(y, |x| x.min(y)));
    match (on, wall) {
        (Surface::Plane(p), Surface::Plane(w)) => leaning(
            p.frame().z().as_vec().dot(w.frame().z().as_vec()).abs(),
            1.0,
        ),
        (Surface::Plane(p), Surface::Cylinder(w)) => {
            let (n, z) = (p.frame().z().as_vec(), w.frame().z().as_vec());
            // Square to the axis the section is a circle, whose heights along the plane's
            // normal are `up` of those in its own plane.
            let up = n.cross(z).length();
            let lean = leaning(up, PI);
            if up <= gamma(8) {
                return lean;
            }
            let high = axis_height(w, over, p.frame().origin(), n);
            let side = round(w.radius().mm(), high / up, band / up);
            least(lean, 2.0 * side * run(w, over, side + band))
        }
        (Surface::Plane(p), Surface::Cone(w)) => {
            let (n, z) = (p.frame().z().as_vec(), w.frame().z().as_vec());
            let (sin, cos) = scx_num::fmath::sin_cos(w.half_angle());
            leaning(
                cos.abs() * n.cross(z).length() + sin.abs() * n.dot(z).abs(),
                PI,
            )
        }
        (Surface::Plane(p), Surface::Sphere(w)) => {
            let n = p.frame().z().as_vec();
            let r = w.radius().mm();
            let high = (w.frame().origin() - p.frame().origin()).dot(n).abs();
            let high = high + gamma(12) * (size_of(over) + r);
            // The whole ring between the two heights, or its lean along the trimmed part.
            let ring = 4.0 * PI * (high + band) * band;
            let side = round(r, high, band);
            Some(ring.min(PI * (size + 2.0 * (side + band)) * side) * (1.0 + gamma(8)))
        }
        (Surface::Cylinder(c), Surface::Plane(w)) => {
            let across = c.frame().z().as_vec().cross(w.frame().z().as_vec());
            leaning(across.length(), PI)
        }
        (Surface::Cylinder(c), Surface::Cylinder(w)) => {
            let arcs = rods(c, w, band, over)?;
            Some(arcs * run(w, over, arcs + band))
        }
        (Surface::Sphere(s), Surface::Plane(w)) => {
            let n = w.frame().z().as_vec();
            let from = s.frame().origin() - w.frame().origin();
            let high = from.dot(n).abs() + gamma(12) * from.length();
            // At the least radius in the film.
            let r = s.radius().mm() - band;
            if r <= 0.0 {
                None
            } else {
                leaning(high / r, PI)
            }
        }
        _ => None,
    }
}

/// How long the part of `rod` in the box `over` is along its axis, `more` added at each end.
fn run(rod: &scx_surface::Cylinder, over: &Extent3d, more: f64) -> f64 {
    let [lo, hi] = stretch(rod, over);
    (hi - lo + 2.0 * more) * (1.0 + gamma(4))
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

/// How much of the circle of the rod `wall`, square to its axis, lies within `band` of the rod
/// `on` beside it, both its sides and wherever along the wall it is taken; `None` unless their axes are parallel to
/// within `band` over the wall's length.
///
/// Proof. Square to the axes, `d` apart, a point of the wall's circle at the angle `t` from the
/// line of centres is `rho` from `on`'s axis, `rho^2 = d^2 + r^2 + 2 d r cos t`. From either end
/// of that line `|rho^2 - rho_0^2| = 2 d r (1 - cos t) >= 4 d (r t)^2 / (pi^2 r)`, so an arc within
/// a height `h` of the end is at most `(pi / 2) (h (rho + rho_0) r / d)^(1/2)` long to each side. Away
/// from the ends an arc rises faster, and on each side the distance only grows, so what lies in the
/// band there is one arc no longer than that: twice it holds both sides.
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

/// How far aside one side of a circle of radius `r` moves across heights within `band` of a line
/// at most `high` from its centre: by its steepest lean there, and no more than the two halves of the cap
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
/// Where that cannot be enclosed, twice the square of its box's diagonal for a plane, a cylinder,
/// a cone or a ball: a convex surface in a box has no more area than the box. Infinite for others.
fn lying(on: &Surface, wall: Face<'_>, wall_box: Option<&Extent3d>, band: f64) -> f64 {
    let coarse = match (wall.surface(), wall_box) {
        (
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_),
            Some(x),
        ) => 2.0 * x.size().dot(x.size()) * (1.0 + gamma(8)),
        _ => f64::INFINITY,
    };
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
