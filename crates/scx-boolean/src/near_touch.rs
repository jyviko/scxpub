// Written for solidcorex. Apache-2.0.
//! Where a wall lies along a plane within the coincidence and the result has nothing there
//! (PF7300): [`WarningKind::TouchNotJoined`](scx_brep::op::WarningKind::TouchNotJoined).
//!
//! A long wall leaning a hair from a plane, a rod or a net's valley, is within the coincidence
//! of it over a part of its length only. The two have no section, so stage 4 answers the pair
//! as apart, and the Boolean builds the two solids as if they stood clear. That body stands; what
//! is found here is only said.
//!
//! The rulings are [`near_rulings`]'s. Each stretch is cut to both trimmed faces by halving: a
//! piece all of which is outside either face goes, and a place inside both, its distance enclosed
//! from the wall's own point there ([`Pair::enclosed`]), is a contact. A contact that a section, a
//! lying edge or a merged point holds already is none of these: one nearer the place than the wall
//! is wide within the coincidence.
//!
//! This names a representative of each contact it detects, on the pairs nothing else answers; it is
//! no list of every contact. Left out are
//!
//! - a second stretch of one ruling: a rod over a slot across it touches on both sides of the slot,
//!   and one place is named;
//! - every pair with a section, a shared region or a stated tangent anywhere, whose search is not
//!   run, wherever else the two come near;
//! - a stretch shorter than the wall is wide within the coincidence, measured before either face's
//!   trims are read;
//! - a place that a point, a section or a lying edge of any pair passes near.
//!
//! Beyond solidcore, which says nothing of such a contact either.

use std::collections::{BTreeSet, VecDeque};

use scx_brep::{EdgeShape, Entity, Face, FaceId, Stage, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::{NearRuling, near_rulings};
use scx_surface::{Plane, Surface};

use crate::boolean::Interference;
use crate::error::{BooleanError, NurbsSite};
use crate::faceface::FaceFace;
use crate::geom::{FaceFoot, Operands, Side, face_foot, passes_within};

/// The most pieces one stretch is cut into.
const PIECES: usize = 64;

/// A contact along a ruling the result does not join.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct NearTouch {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// A place of it, on the wall.
    pub(crate) at: Point3,
    /// How far the other face is from there: an estimate where there is no `bound`.
    pub(crate) gap: f64,
    /// How far `gap` may be from the true distance, where that is enclosed.
    pub(crate) bound: Option<f64>,
    /// The coincidence the two were held to: the resolution, or a face's larger accuracy.
    pub(crate) reach: f64,
    /// Whether the place is proved inside both faces and within the coincidence; else neither
    /// that nor its being clear of either is.
    pub(crate) proved: bool,
    /// How far across the wall reaches from the ruling within the coincidence.
    pub(crate) width: f64,
}

/// What a place on a ruling is.
enum Met {
    /// Outside either face, or farther than the coincidence.
    Clear,
    /// Held by what stage 4 found.
    Held,
    /// A contact nothing holds.
    Open(NearTouch),
}

/// What is said of a place whose distance was read as `read` and enclosed as `enclosed`, `inside`
/// where it is proved inside both faces: the gap, its bound and whether the contact is proved;
/// `None` where it is farther than `reach`.
fn told(
    read: f64,
    enclosed: Option<Ivl>,
    inside: bool,
    reach: f64,
) -> Option<(f64, Option<f64>, bool)> {
    let Some(d) = enclosed.filter(|d| d.is_finite()) else {
        return (read <= reach).then_some((read, None, false));
    };
    let gap = d.mid();
    let off = Ivl::from(gap);
    let bound = (off - Ivl::from(d.lo)).hi.max((Ivl::from(d.hi) - off).hi);
    (d.lo <= reach).then_some((gap, Some(bound), inside && d.hi <= reach))
}

/// The contacts along rulings of the pairs of a plane and a wall that `ff` gives no section and
/// no shared region of, a representative place each, the proved ones first (the module's
/// documentation says which are left out).
///
/// # Errors
///
/// The budget's and the stop flag's, and those of the feet read.
// perf: a few operations for a plane and a cylinder's wall; for a net's, its control points once,
// and its generator's turns only where those are not all farther than the coincidence.
pub(crate) fn find(
    ops: Operands<'_>,
    found: &mut Interference,
    ff: &FaceFace,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<NearTouch>, BooleanError> {
    let answered: BTreeSet<[FaceId; 2]> = ff
        .sections
        .iter()
        .map(|s| s.faces)
        .chain(ff.coincident.iter().map(|c| c.faces))
        // stated tangent along an edge, which holds the contact
        .chain(found.tangent.iter().map(|t| [t.0, t.1]))
        .collect();
    let twins = crate::twin_faces::TwinFaces::of(ops, &found.pairs);
    let mut out: Vec<NearTouch> = Vec::new();
    for at in 0..found.pairs.len() {
        stop.check()?;
        let Some(&(fa, fb)) = found.pairs.get(at) else {
            break;
        };
        if answered.contains(&[fa, fb]) || twins.stand_in(fa, fb) {
            continue;
        }
        let (Some(a), Some(b)) = (ops.a.face(fa), ops.b.face(fb)) else {
            continue;
        };
        for (wall, on, plane_side) in [(a, b, Side::B), (b, a, Side::A)] {
            if !matches!(
                wall.surface(),
                Surface::Cylinder(_) | Surface::Nurbs(_) | Surface::Procedural(_)
            ) {
                continue;
            }
            let plane: Plane = match on.surface() {
                Surface::Plane(p) => *p,
                Surface::Nurbs(_) => {
                    let read = found.readings.of(ops, plane_side, on, budget, stop)?;
                    match read.map(crate::reading::Reading::surface) {
                        Some(Surface::Plane(p)) => *p,
                        _ => continue,
                    }
                }
                _ => continue,
            };
            let Some(over) = wall.uv_enclosure().or_else(|| wall.uv_box()) else {
                continue;
            };
            let reach = ops.coincidence(wall.accuracy(), on.accuracy());
            for ruling in near_rulings(wall.surface(), &over, &plane, reach) {
                let pair = Pair {
                    faces: [fa, fb],
                    wall,
                    on,
                    plane_side,
                    plane,
                    reach,
                };
                out.extend(pair.along(ops, found, ff, &ruling, budget, stop)?);
            }
        }
    }
    out.sort_by_key(|t| !t.proved);
    let mut one: Vec<NearTouch> = Vec::with_capacity(out.len());
    for t in out {
        // A wall's seam along the ruling gives the contact once for each side of it.
        let same = |o: &NearTouch| (o.at - t.at).length() <= o.width + t.width;
        if !one.iter().any(same) {
            one.push(t);
        }
    }
    Ok(one)
}

/// A wall and a plane face of one pair.
struct Pair<'a> {
    faces: [FaceId; 2],
    wall: Face<'a>,
    on: Face<'a>,
    plane_side: Side,
    /// The plane `on` is, or is read as.
    plane: Plane,
    reach: f64,
}

impl Pair<'_> {
    /// The contact along `ruling`: the first place found proved, else the first neither proved nor
    /// clear, else none.
    fn along(
        &self,
        ops: Operands<'_>,
        found: &Interference,
        ff: &FaceFace,
        ruling: &NearRuling,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<NearTouch>, BooleanError> {
        let point = |uv: Point2| self.wall.surface().point(uv);
        let [lo, hi] = ruling.strip;
        let mut may = None;
        let mut pieces = VecDeque::from([ruling.along]);
        for _ in 0..PIECES {
            let Some([a, b]) = pieces.pop_front() else {
                break;
            };
            stop.check()?;
            budget.charge(1)?;
            let corners = [(lo, a), (hi, a), (lo, b), (hi, b)].map(|(x, y)| ruling.uv(x, y));
            if Extent2d::hull(corners).and_then(|e| self.wall.side_of_cell(e))
                == Some(UvSide::Outside)
            {
                continue;
            }
            let mut feet = Vec::with_capacity(corners.len());
            for uv in corners {
                feet.push(face_foot(self.on, self.plane_side, point(uv), budget, stop)?.uv);
            }
            if Extent2d::hull(feet).and_then(|e| self.on.side_of_cell(e)) == Some(UvSide::Outside) {
                continue;
            }
            let middle = 0.5 * (a + b);
            let [low, side, other] = [1, 0, 2].map(|i: usize| ruling.across.get(i).copied());
            for across in [low, side, other].into_iter().flatten() {
                match self.met(ops, found, ff, (ruling, across, middle), budget, stop)? {
                    Met::Open(t) if t.proved => return Ok(Some(t)),
                    Met::Open(t) => may = may.or(Some(t)),
                    // the rulings beside it are nearer than what holds it reaches
                    Met::Held => break,
                    Met::Clear => {}
                }
            }
            let long = (point(ruling.uv(ruling.across[1], b))
                - point(ruling.uv(ruling.across[1], a)))
            .length();
            if long > 2.0 * ruling.width {
                pieces.extend([[a, middle], [middle, b]]);
            }
        }
        Ok(may)
    }

    /// What the wall's place `across` the rulings and `along` them is.
    fn met(
        &self,
        ops: Operands<'_>,
        found: &Interference,
        ff: &FaceFace,
        (ruling, across, along): (&NearRuling, f64, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Met, BooleanError> {
        let uv = ruling.uv(across, along);
        let at = self.wall.surface().point(uv);
        let foot = face_foot(self.on, self.plane_side, at, budget, stop)?;
        let sides = [self.wall.contains_uv(uv), foot.side];
        if sides.contains(&Some(UvSide::Outside)) {
            return Ok(Met::Clear);
        }
        let (enclosed, on_inside) = self
            .enclosed(uv, at, &foot)
            .map_or((None, false), |(d, inside)| (Some(d), inside));
        // The foot on a net is the nearest point of its own patch: one well to the side of the place
        // is on the patch's end, and the face is not under it.
        let beside = enclosed.is_some_and(|d| {
            !matches!(self.on.surface(), Surface::Plane(_))
                && (Ivl::from(foot.distance).square() - Ivl::from(d.lo).square()).lo
                    > self.reach * self.reach
        });
        if beside {
            return Ok(Met::Clear);
        }
        let inside = on_inside && sides == [Some(UvSide::Inside); 2];
        let Some((gap, bound, proved)) = told(foot.distance, enclosed, inside, self.reach) else {
            return Ok(Met::Clear);
        };
        if held(ops, found, ff, at, ruling.width + self.reach, budget, stop)? {
            return Ok(Met::Held);
        }
        Ok(Met::Open(NearTouch {
            faces: self.faces,
            at,
            gap,
            bound,
            reach: self.reach,
            proved,
            width: ruling.width,
        }))
    }

    /// The distance to the flat face's surface of the wall's point at `uv`, and of `at`, that point
    /// rounded: certified, the evaluations' rounding included. With it whether the nearest place is
    /// proved inside the flat face. `None` where a surface cannot be enclosed.
    ///
    /// A plane's is the height over it, not the distance to the point its foot gives, whose `u` and
    /// `v` round as far as its origin is away. A net's lies between the wall's height over the whole
    /// of the net's face, which no point of it is nearer than, and the distance to its point at
    /// `foot`, which the nearest is no farther than, however short the search for it stopped.
    fn enclosed(&self, uv: Point2, at: Point3, foot: &FaceFoot) -> Option<(Ivl, bool)> {
        let p = self
            .wall
            .surface()
            .box_over(Extent2d::from_point(uv)?)?
            .union(Extent3d::from_point(at)?);
        let spans = |e: &Extent3d| {
            let (a, b) = (e.min(), e.max());
            Vec3::new(Ivl::new(a.x, b.x), Ivl::new(a.y, b.y), Ivl::new(a.z, b.z))
        };
        let length = |v: Vec3<Ivl>| (v.x.square() + v.y.square() + v.z.square()).sqrt();
        let lift = |v: Vec3| Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z));
        let f = self.plane.frame();
        // the plane is what its two axes span, whatever its stored normal rounds to
        let n = match self.on.surface() {
            Surface::Plane(_) => lift(*f.x()).cross(lift(*f.y())),
            _ => lift(*f.z()),
        };
        let size = |h: Ivl| {
            let d = Ivl::new(h.mig(), h.mag()) / length(n);
            Ivl::new(d.lo.max(0.0), d.hi)
        };
        let o = f.origin();
        if matches!(self.on.surface(), Surface::Plane(_)) {
            let h = (spans(&p) - lift(Vec3::new(o.x, o.y, o.z))).dot(n);
            let [u, v] = self.plane.foot_over(&p, 0.0);
            let side = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)
                .and_then(|cell| self.on.side_of_cell(cell));
            return Some((size(h), side == Some(UvSide::Inside)));
        }
        let q = self.on.surface().box_over(Extent2d::from_point(foot.uv)?)?;
        let most = length(spans(&p) - spans(&q)).hi;
        let over = self
            .on
            .surface()
            .range_along(*f.z(), self.on.uv_enclosure()?)?;
        let least = size(spans(&p).dot(n) - over).lo;
        Some((
            Ivl::new(least.min(most), most),
            foot.side == Some(UvSide::Inside),
        ))
    }
}

/// Whether what stage 4 found, a section, an edge lying on a face or a merged point, passes
/// within `reach` of `p`.
fn held(
    ops: Operands<'_>,
    found: &Interference,
    ff: &FaceFace,
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let points = found.points.iter().map(|q| q.at);
    if points
        .chain(ff.touches.iter().map(|t| t.at))
        .any(|q| (q - p).length() <= reach)
    {
        return Ok(true);
    }
    for s in &ff.sections {
        if passes_within(&s.curve, s.t, p, reach, budget, stop)? {
            return Ok(true);
        }
    }
    for l in &ff.lying {
        let body = match l.side {
            Side::A => ops.a,
            Side::B => ops.b,
        };
        if let Some(EdgeShape::Curve { curve, .. }) = body.edge(l.edge).map(scx_brep::Edge::shape)
            && passes_within(curve, l.t, p, reach, budget, stop)?
        {
            return Ok(true);
        }
    }
    Ok(false)
}

impl NearTouch {
    /// The face the warning names: a kept piece of one of the two faces that holds the place, of
    /// `pieces` (each live face, its side and the operand face it is of); `None` where neither
    /// face is in the result there.
    pub(crate) fn named<'f, S: Stage>(
        &self,
        pieces: impl Iterator<Item = (Face<'f, S>, Side, FaceId)>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Entity>, BooleanError> {
        let [fa, fb] = self.faces;
        for (face, side, of) in pieces {
            if (side, of) != (Side::A, fa) && (side, of) != (Side::B, fb) {
                continue;
            }
            let foot = face
                .surface()
                .invert(self.at, None, face.uv_box().as_ref(), budget, stop)
                .map_err(|e| {
                    BooleanError::of_surface(e, side.operand(), of, NurbsSite::SurfaceFoot)
                })?
                .into_foot();
            if face.contains_uv(foot.at) != Some(UvSide::Outside) {
                return Ok(Some(Entity::Face(face.id())));
            }
        }
        Ok(None)
    }
}

#[cfg(test)]
mod tests {
    use scx_num::interval::Ivl;

    use super::told;

    /// Reach 1, distances exact in binary.
    #[test]
    fn a_distance_that_is_not_enclosed_is_told_as_an_estimate_with_no_bound() {
        assert_eq!(told(0.5, None, true, 1.0), Some((0.5, None, false)));
        assert_eq!(
            told(0.5, Some(Ivl::whole()), true, 1.0),
            Some((0.5, None, false))
        );
        assert_eq!(told(1.5, None, true, 1.0), None);
    }

    /// The bound reaches both ends, and only a distance all within the reach is proved.
    #[test]
    fn an_enclosed_distance_is_told_with_its_bound() {
        for (d, inside, proved) in [
            (Ivl::new(0.25, 0.75), true, true),
            (Ivl::new(0.25, 0.75), false, false),
            (Ivl::new(0.75, 1.25), true, false),
        ] {
            // the distance read is not what is told
            let (gap, bound, is) = told(7.0, Some(d), inside, 1.0).unwrap();
            let bound = bound.unwrap();
            assert!(
                gap - bound <= d.lo && d.hi <= gap + bound,
                "{gap} +- {bound}"
            );
            assert!(bound < 0.25 + 1e-15, "{bound}");
            assert_eq!(is, proved);
        }
        assert_eq!(told(0.5, Some(Ivl::new(1.25, 1.5)), true, 1.0), None);
    }
}
