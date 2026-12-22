// Written for solidcorex. Apache-2.0.
// Ported from SolidCraft's `cad_geom::{mesh_qualification, retained_triangle}` at the pin
// 784a872481 (PF5079, research 107 S13).
//! What a renderer asks of the triangles it was given, before it relies on them: whether they are
//! exactly a box ([`box_front`]) or a flat cap ([`FlatCap`]), whether two of them, or a rectangle
//! and a box, are surely apart ([`triangles_apart`], [`rectangle_clears_box`]), whether a view
//! looks only down ([`view_stays_down`]), and which corner order keeps a small triangle's area in
//! single precision ([`stable_winding`]).
//!
//! Each answer is one-sided: yes is certain at the precision given, no may only mean not shown.
//! Nothing repairs or moves a vertex. What a renderer holds as `f32` is judged in `f32`, since that
//! is what it draws.

use std::cmp::Ordering;

use scx_num::extent3d::Extent3d;
use scx_num::predicates::orient2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Axis, Point3, Vec3};

/// Why triangles are not one box ([`box_front`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NotABox {
    /// The tolerance is not finite or below 0, or the box is not wider than twice the tolerance.
    Bounds,
    /// This point lies on no corner of the box.
    Point(usize),
    /// This triangle names a point that is not there.
    Index(usize),
    /// Two corners of this triangle are one corner of the box.
    Degenerate(usize),
    /// This triangle lies on no face of the box.
    NotOnAFace(usize),
    /// This triangle faces into the box, or, with its corners where they really are, along the
    /// face.
    Inward(usize),
    /// A face is not two triangles over its four corners that share a diagonal.
    Face {
        /// The axis the face is square to.
        axis: Axis,
        /// Whether it is the face at the box's upper end.
        upper: bool,
    },
}

/// The two triangles on the lower face square to `front` of a mesh that is exactly the box
/// `bounds`: every point within `tolerance` of a corner in each coordinate, and every face two
/// triangles facing out that share a diagonal. A corner may be several points. In input order.
///
/// A triangle faces out both with its corners at the box's and, seen square to the face, with them
/// where they are: a tolerance near half the box lets a corner move far enough to turn it over.
/// The sign of its area there is exact.
///
/// # Errors
/// [`NotABox`]: the first thing that is not so.
pub fn box_front(
    points: &[Point3],
    triangles: &[[u32; 3]],
    bounds: &Extent3d,
    tolerance: f64,
    front: Axis,
) -> Result<[usize; 2], NotABox> {
    let axes = [Axis::X, Axis::Y, Axis::Z];
    let ends = axes.map(|axis| (bounds.min_at(axis), bounds.max_at(axis)));
    let wide = |&(lo, hi): &(f64, f64)| hi - lo > 2.0 * tolerance;
    if !(tolerance >= 0.0 && tolerance.is_finite() && ends.iter().all(wide)) {
        return Err(NotABox::Bounds);
    }
    // Each point's corner: bit 0 set for the upper x, 1 for y, 2 for z.
    let corner = |p: &Point3| {
        let mut bits = 0_u8;
        for ((x, (lo, hi)), bit) in p.to_array().into_iter().zip(ends).zip([1, 2, 4]) {
            if (x - hi).abs() <= tolerance {
                bits |= bit;
            } else if (x - lo).abs() > tolerance || x.is_nan() {
                return None;
            }
        }
        Some(bits)
    };
    let mut corners = Vec::with_capacity(points.len());
    for (i, p) in points.iter().enumerate() {
        corners.push(corner(p).ok_or(NotABox::Point(i))?);
    }
    // The triangles on each face as sets of corners (a bit each), lower faces first.
    let mut faces: [[Vec<(usize, u8)>; 2]; 3] = Default::default();
    for (i, t) in triangles.iter().enumerate() {
        let at = |v: u32| corners.get(v as usize).copied().ok_or(NotABox::Index(i));
        let [a, b, c] = *t;
        let (a, b, c) = (at(a)?, at(b)?, at(c)?);
        if a == b || b == c || a == c {
            return Err(NotABox::Degenerate(i));
        }
        // The one coordinate all three share is the face's.
        let shared = !((a ^ b) | (a ^ c)) & 7;
        if shared.count_ones() != 1 {
            return Err(NotABox::NotOnAFace(i));
        }
        let unit = |bits: u8| {
            let [x, y, z] = [1, 2, 4].map(|bit| f64::from(u8::from(bits & bit != 0)));
            Vec3::new(x, y, z)
        };
        let normal = (unit(b) - unit(a)).cross(unit(c) - unit(a));
        let upper = a & shared != 0;
        let out = if upper { 1.0 } else { -1.0 };
        let facing_out = if upper {
            Ordering::Greater
        } else {
            Ordering::Less
        };
        let lies = seen_along(points, *t, shared).ok_or(NotABox::Index(i))?;
        for ((face, along), bit) in faces.iter_mut().zip(normal.to_array()).zip([1, 2, 4]) {
            if shared != bit {
                continue;
            }
            if along * out <= 0.0 || lies != facing_out {
                return Err(NotABox::Inward(i));
            }
            let [low, high] = face;
            let side = if upper { high } else { low };
            side.push((i, 1 << a | 1 << b | 1 << c));
        }
    }
    let mut found = [0; 2];
    for (axis, face) in axes.into_iter().zip(&faces) {
        for (upper, side) in [false, true].into_iter().zip(face) {
            let bad = NotABox::Face { axis, upper };
            let &[(i, s), (j, t)] = side.as_slice() else {
                return Err(bad);
            };
            // Four corners between them, and the two they share across the face: corners that
            // differ in two coordinates.
            let both = s & t;
            let (first, last) = (both.trailing_zeros(), 7 - both.leading_zeros().min(7));
            let diagonal = both.count_ones() == 2 && (first ^ last).count_ones() == 2;
            if (s | t).count_ones() != 4 || !diagonal {
                return Err(bad);
            }
            if axis == front && !upper {
                found = [i, j];
            }
        }
    }
    Ok(found)
}

/// Which way triangle `t` turns seen against the axis of `bit` (1, 2 or 4 for x, y or z):
/// `Greater` for a normal along it, exact. `None` for a point that is not there.
fn seen_along(points: &[Point3], t: [u32; 3], bit: u8) -> Option<Ordering> {
    let flat = |v: u32| {
        points.get(v as usize).map(|p| match bit {
            1 => Point2::new(p.y, p.z),
            2 => Point2::new(p.z, p.x),
            _ => Point2::new(p.x, p.y),
        })
    };
    let [a, b, c] = t.map(flat);
    Some(orient2d(a?, b?, c?))
}

/// How near a triangle must be to a [`FlatCap`], in the cap's own units.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CapTolerance {
    /// Twice a triangle's area is above this.
    pub double_area: f32,
    /// The cosine between a triangle's normal and the cap's is above this.
    pub alignment: f32,
    /// Each corner's distance from the cap's plane is below this.
    pub distance: f32,
    /// How far (length squared) past a side the centre may lie and still be in the triangle.
    pub side: f32,
}

/// A flat cap looked for among a mesh's faces: a point on it, its outward unit normal, and the
/// tolerances, as a renderer holds them. The normal is taken as given.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FlatCap {
    /// A point inside the cap.
    pub centre: [f32; 3],
    /// The outward unit normal.
    pub normal: [f32; 3],
    /// How near a triangle must be.
    pub tolerance: CapTolerance,
}

/// Why no one face is the cap ([`FlatCap::face`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NoCap<E> {
    /// There is not one face label for each triangle.
    Labels,
    /// A triangle's corner could not be read.
    Corner(E),
    /// Two faces lie on the cap's plane.
    TwoFaces([u32; 2]),
    /// No triangle on the cap's plane holds its centre.
    CentreOutside,
    /// This triangle of the cap's face is not on the cap.
    OffTheCap(usize),
}

impl FlatCap {
    /// Whether a triangle lies on the cap and faces out.
    #[must_use]
    pub fn holds(&self, triangle: [[f32; 3]; 3]) -> bool {
        let [a, b, c] = triangle;
        let n = cross(sub(b, a), sub(c, a));
        let length = dot(n, n).sqrt();
        let height = |p| dot(sub(p, self.centre), self.normal).abs();
        length > self.tolerance.double_area
            && dot(n, self.normal) / length > self.tolerance.alignment
            && triangle
                .into_iter()
                .all(|p| height(p) < self.tolerance.distance)
    }

    /// The label of the one face that is the cap: the only one with a triangle on the cap, a
    /// triangle over the cap's centre, and none off the cap. `at` reads a corner.
    ///
    /// # Errors
    /// [`NoCap`]: the first thing that is not so.
    pub fn face<E>(
        &self,
        triangles: &[[u32; 3]],
        labels: &[u32],
        mut at: impl FnMut(u32) -> Result<[f32; 3], E>,
    ) -> Result<u32, NoCap<E>> {
        if labels.len() != triangles.len() {
            return Err(NoCap::Labels);
        }
        let mut held = Vec::with_capacity(triangles.len());
        let (mut face, mut over_centre) = (None, false);
        for (&[a, b, c], &label) in triangles.iter().zip(labels) {
            let mut corner = |v| at(v).map_err(NoCap::Corner);
            let t @ [a, b, c] = [corner(a)?, corner(b)?, corner(c)?];
            let on = self.holds(t);
            held.push(on);
            if !on {
                continue;
            }
            match face {
                Some(other) if other != label => return Err(NoCap::TwoFaces([other, label])),
                _ => face = Some(label),
            }
            over_centre |= [(a, b), (b, c), (c, a)].into_iter().all(|(p, q)| {
                dot(cross(sub(q, p), sub(self.centre, p)), self.normal) >= -self.tolerance.side
            });
        }
        let face = face.filter(|_| over_centre).ok_or(NoCap::CentreOutside)?;
        let off = |(&on, &label): (&bool, &u32)| label == face && !on;
        match held.iter().zip(labels).position(off) {
            Some(i) => Err(NoCap::OffTheCap(i)),
            None => Ok(face),
        }
    }
}

/// Whether two triangles are surely more than `clearance` apart: some axis (a coordinate, a
/// normal, a side of one across a side or the normal of the other) parts them by more, the
/// rounding counted. No is not contact. A clearance that is negative or not a finite number is no
/// question, and gets a no. An axis with a place or a product that is not a finite number is
/// skipped: another one can still part the triangles.
#[must_use]
pub fn triangles_apart(a: [Point3; 3], b: [Point3; 3], clearance: f64) -> bool {
    if !(clearance >= 0.0 && clearance.is_finite()) {
        return false;
    }
    let [origin, ..] = a;
    let [a, b] = [a, b].map(|t| t.map(|p| p - origin));
    // A corner that is not a number would drop out of every least and most below.
    if !a.iter().chain(&b).all(|p| p.is_finite()) {
        return false;
    }
    let sides = |[p, q, r]: [Vec3; 3]| [q - p, r - q, p - r];
    let (sa, sb) = (sides(a), sides(b));
    let normal = |[p, q, _]: [Vec3; 3]| p.cross(q);
    let (na, nb) = (normal(sa), normal(sb));
    let parted = |axis: Vec3| {
        let square = axis.length_squared();
        // Below this the square has lost digits; an axis passed over can only leave a no.
        if !(square > 1e-280 && square.is_finite()) {
            return false;
        }
        let span = |t: [Vec3; 3]| {
            let [p, q, r] = t.map(|p| axis.dot(p));
            (p.min(q).min(r), p.max(q).max(r))
        };
        let ((a0, a1), (b0, b1)) = (span(a), span(b));
        let size = |p: &Vec3| {
            axis.x.abs() * p.x.abs() + axis.y.abs() * p.y.abs() + axis.z.abs() * p.z.abs()
        };
        let largest = a.iter().chain(&b).map(size).fold(0.0, f64::max);
        // Every partial sum of a projection is within its size, so a finite size (the first test:
        // `f64::max` drops what is no number, which only an infinite product can lead to) makes
        // each projection a number. Under 1e-290 the products may have lost digits.
        if !(largest > 1e-290 && largest.is_finite()) {
            return false;
        }
        // Any stored axis will do, however it was rounded; what counts is the rounding on it. In
        // half epsilons of the largest size M: a projection has 4 (the difference from the origin,
        // a product, two sums), so the gap between two has 8, and 2 of its own, being under 2 M.
        // At the decision `clearance * length` is under 2 M too, so its 4 (the squares' sum and
        // the root 3, the product 1) are 8, and the sum with this allowance is 2 more. M itself
        // is short by at most 4 parts in as many. That is 20 half epsilons, or 10 epsilons; the
        // pin's 128 are kept.
        let rounding = 128.0 * f64::EPSILON * largest;
        (b0 - a1).max(a0 - b1) > clearance * square.sqrt() + rounding
    };
    [Vec3::X, Vec3::Y, Vec3::Z, na, nb].into_iter().any(parted)
        || sa.iter().any(|p| sb.iter().any(|q| parted(p.cross(*q))))
        || sa.iter().any(|p| parted(na.cross(*p)))
        || sb.iter().any(|p| parted(nb.cross(*p)))
}

/// Whether the plane of a rectangle (its centre and its two half sides) surely clears a box, by
/// more than 0.001 and the rounding of an `f32` at that size: they do not touch, though their own
/// boxes may overlap. No for half sides along one line.
#[must_use]
pub fn rectangle_clears_box(
    centre: [f32; 3],
    half_sides: [[f32; 3]; 2],
    bounds: [[f32; 3]; 2],
) -> bool {
    let wide = |[x, y, z]: [f32; 3]| Vec3::new(f64::from(x), f64::from(y), f64::from(z));
    let p = wide(centre);
    let ([u, w], [lo, hi]) = (half_sides.map(wide), bounds.map(wide));
    let Some(n) = u.cross(w).normalized() else {
        return false;
    };
    let (middle, half) = ((lo + hi) * 0.5, (hi - lo) * 0.5);
    // How far the box reaches from its middle along the normal.
    let reach = (half.x * n.x).abs() + (half.y * n.y).abs() + (half.z * n.z).abs();
    let size = [p, lo, hi, u, w]
        .iter()
        .map(|v| v.max_dimension())
        .fold(1.0, f64::max);
    let margin = (64.0 * f64::from(f32::EPSILON) * size).max(0.001);
    (middle - p).dot(*n).abs() - reach > margin
}

/// Whether every ray of a perspective view points down (its `z` below 0, by 1e-4). `right`, `up`
/// and `back` are the camera's unit axes, the view against `back`; `half_width` and `half_height`
/// the tangents of its half angles.
#[must_use]
pub fn view_stays_down(
    right: Vec3,
    up: Vec3,
    back: Vec3,
    half_width: f64,
    half_height: f64,
) -> bool {
    back.z > right.z.abs() * half_width + up.z.abs() * half_height + 1e-4
}

/// The corner order that keeps a triangle's area in `f32`, for one whose sides from its first
/// corner lost it: of the two other cyclic orders, the one whose normal is nearest the triangle's
/// own in `f64`, with that normal (not of unit length). `None` where neither is within an eighth of
/// it, or the triangle has no area to speak of (its normal's length at most 1e-10).
#[must_use]
pub fn stable_winding(packed: [[f32; 3]; 3], own: [Point3; 3]) -> Option<([usize; 3], [f32; 3])> {
    let [p, q, r] = own;
    let normal = (q - p).cross(r - p);
    let square = normal.length_squared();
    if !(square.is_finite() && square > 1e-20) {
        return None;
    }
    let mut best = None;
    let mut least = square / 64.0;
    let [a, b, c] = packed;
    for (order, [p, q, r]) in [([1, 2, 0], [b, c, a]), ([2, 0, 1], [c, a, b])] {
        let n = cross(sub(q, p), sub(r, p));
        if dot(n, n) <= 1e-20 {
            continue;
        }
        let [x, y, z] = n.map(f64::from);
        let off = (Vec3::new(x, y, z) - normal).length_squared();
        if off < least {
            least = off;
            best = Some((order, n));
        }
    }
    best
}

fn sub([ax, ay, az]: [f32; 3], [bx, by, bz]: [f32; 3]) -> [f32; 3] {
    [ax - bx, ay - by, az - bz]
}

fn cross([ax, ay, az]: [f32; 3], [bx, by, bz]: [f32; 3]) -> [f32; 3] {
    [ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx]
}

fn dot([ax, ay, az]: [f32; 3], [bx, by, bz]: [f32; 3]) -> f32 {
    ax * bx + ay * by + az * bz
}
