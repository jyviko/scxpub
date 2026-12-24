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
//! piece all of which is outside either face goes, and a place inside both, its distance read
//! from the wall's own point there, is a contact. A contact that a section, a lying edge or a
//! merged point holds already is none of these: one nearer the place than the wall is wide
//! within the coincidence.
//!
//! Beyond solidcore, which says nothing of such a contact either.

use std::collections::{BTreeSet, VecDeque};

use scx_brep::{EdgeShape, Entity, Face, FaceId, Stage, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_ssi::analytic::{NearRuling, near_rulings};
use scx_surface::{Plane, Surface};

use crate::boolean::Interference;
use crate::error::{BooleanError, NurbsSite};
use crate::faceface::FaceFace;
use crate::geom::{Operands, Side, face_foot, passes_within};

/// The most pieces one stretch is cut into.
const PIECES: usize = 64;

/// The rounding allowed a distance read between two surfaces, relative to the operands' size.
const REL_SLACK: f64 = 1e-12;

/// A contact along a ruling the result does not join.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct NearTouch {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// A place of it, on the wall.
    pub(crate) at: Point3,
    /// How far the other face is from there.
    pub(crate) gap: f64,
    /// How far `gap` may be from the true distance.
    pub(crate) bound: f64,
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

/// The contacts along rulings of every pair of a plane and a wall that `ff` gives no section
/// and no shared region of, one a contact, the proved ones first.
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
                Surface::Plane(p) => p.clone(),
                Surface::Nurbs(_) => {
                    let read = found.readings.of(ops, plane_side, on, budget, stop)?;
                    match read.map(crate::reading::Reading::surface) {
                        Some(Surface::Plane(p)) => p.clone(),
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
        let bound = REL_SLACK * ops.size();
        let sides = [self.wall.contains_uv(uv), foot.side];
        if sides.contains(&Some(UvSide::Outside)) || foot.distance > self.reach + bound {
            return Ok(Met::Clear);
        }
        if held(ops, found, ff, at, ruling.width + self.reach, budget, stop)? {
            return Ok(Met::Held);
        }
        Ok(Met::Open(NearTouch {
            faces: self.faces,
            at,
            gap: foot.distance,
            bound,
            proved: sides == [Some(UvSide::Inside); 2] && foot.distance + bound <= self.reach,
            width: ruling.width,
        }))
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
        if let Some(EdgeShape::Curve { curve, .. }) = body.edge(l.edge).map(|e| e.shape())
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
