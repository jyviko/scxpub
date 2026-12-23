// Written for solidcorex. Apache-2.0.
//! A member: a section swept along a tangent chain of lines and arcs, its section's axes, its
//! ends and the planes they lie in (research 86 §4, task FR1).
//!
//! **Axes** ([`Axes::square_to`]): the section's `y` as near world up (`+Z`) as the path's
//! tangent allows, `x = y × tangent`, then both turned by the member's [`Turn`] about the
//! tangent. A tangent within [`VERTICAL_SINE`] of vertical has no "nearest up"; its `x` is the
//! part of world `+X` square to it. Both are unit and square to the tangent to rounding, and
//! `x × y` is the tangent.
//!
//! **End frames** ([`Member::end_frames`]): the section's frame at each end. The start's is
//! the axes at the path's start; the end's is the start's carried by the path's
//! rotation-minimising frame (scx-make's [`frames`], the rotation the sweep itself places the
//! end cap with), at the path's end. Both `z` axes point along travel.
//!
//! **End planes** ([`Member::end_planes`]): the plane each [`End`] lies in, as a [`Cut`] whose
//! normal points along travel: square at the path's end, the caller's plane, or a mitre's
//! bisecting plane through the path's end.
//!
//! **The body** ([`member`]): the section swept along the path by scx-make's plain sweep,
//! returned as an operation's [`Done`] (86 R19). The caller runs the result contract (80
//! R17). Bend clearance is the sweep's refusal of a section reaching an arc's axis.

use scx_boolean::{BooleanOp, boolean_all};
use scx_brep::op::{Cx, Done, Outcome, Report, Warning};
use scx_brep::{Brep, Changes, Entity, FaceId};
use scx_make::{
    Path, PathFrame, Piece, Shape, Station, Stop, SweepFaces, block, cylinder, frames, sweep,
};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::Region;
use std::borrow::Cow;

use crate::cope::{Cope, Mate, Tube, cope};
use crate::cut::{MIN_CROSSING, MIN_LENGTH, Plan, faces_in, faces_on, plan, reach, section_box};
use crate::error::{Defect, FramesError, Which};
use crate::path::chain;

/// The sine of the angle from vertical below which a member's tangent counts as vertical for
/// its axes: SolidCraft's frame-member convention, kept as the switch between two rules for
/// `x` (there is no continuous choice of "nearest up" through vertical), not as a tolerance on
/// any geometry.
pub const VERTICAL_SINE: f64 = 1e-6;

/// The section's turn about the path (radians, finite).
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Turn(f64);

impl Turn {
    /// No turn.
    pub const NONE: Self = Self(0.0);

    /// A turn of `radians`.
    ///
    /// # Errors
    ///
    /// [`FramesError::Turn`] when it is not finite.
    pub fn radians(radians: f64) -> Result<Self, FramesError> {
        if radians.is_finite() {
            Ok(Self(radians))
        } else {
            Err(FramesError::Turn(radians))
        }
    }

    /// The turn (radians).
    #[must_use]
    pub const fn get(self) -> f64 {
        self.0
    }
}

/// A section's axes square to a tangent: `x × y` is the tangent.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Axes {
    /// The section's x axis.
    pub x: UnitVec3,
    /// Its y axis.
    pub y: UnitVec3,
}

impl Axes {
    /// The axes of a section square to `tangent`, turned by `turn` (module docs).
    #[must_use]
    pub fn square_to(tangent: UnitVec3, turn: Turn) -> Self {
        let d = tangent.as_vec();
        // `Z × d` is exact in its two nonzero coordinates; `d × (Z × d) = Z - d (d · Z)` is
        // the part of up square to `d`, without the cancellation of `1 - dz^2`.
        let across = Vec3::Z.cross(d);
        let (x, y) = match (d.cross(across)).normalized() {
            Some(y) if across.length() > VERTICAL_SINE => (y.as_vec().cross(d), y.as_vec()),
            _ => {
                let x = Vec3::X - d * d.x;
                (x, d.cross(x))
            }
        };
        let (s, c) = (fmath::sin(turn.0), fmath::cos(turn.0));
        let unit = |v: Vec3, fallback: UnitVec3| v.normalized().unwrap_or(fallback);
        // A unit tangent always leaves a nonzero x and y above; the fallbacks are never taken.
        let x0 = unit(x, UnitVec3::X);
        let y0 = unit(y, UnitVec3::Y);
        Self {
            x: unit(x0.as_vec() * c + y0.as_vec() * s, x0),
            y: unit(y0.as_vec() * c - x0.as_vec() * s, y0),
        }
    }
}

/// A plane an end lies in: a point of it and its unit normal.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cut {
    /// A point of the plane.
    pub at: Point3,
    /// Its unit normal.
    pub normal: UnitVec3,
}

/// How a member ends.
#[derive(Debug, Clone, PartialEq)]
pub enum End {
    /// Square to the path, at the path's end.
    Square,
    /// In the caller's plane (trimmed or extended to it).
    Plane(Cut),
    /// Mitred with a member that runs away from the joint along `other`: in the plane
    /// bisecting the two at the path's end.
    Mitre {
        /// The direction the mating member runs away from the joint.
        other: UnitVec3,
    },
    /// A round tube's straight end coped to fit the outside cylinders of these mates, each
    /// axis through the path's end ([`crate::cope`]): the stock inside any of them is cut away.
    Cope(Vec<Mate>),
}

/// A pair of values, one per end.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ends<T> {
    /// At the path's start.
    pub start: T,
    /// At the path's end.
    pub end: T,
}

impl<T> Ends<T> {
    /// The value at `which`.
    #[must_use]
    pub const fn get(&self, which: Which) -> &T {
        match which {
            Which::Start => &self.start,
            Which::End => &self.end,
        }
    }
}

/// A member laid out: a section swept along a tangent chain, with its ends. Built only by
/// [`Member::new`], which checks the path and ends once.
#[derive(Debug, Clone, PartialEq)]
pub struct Member {
    path: Path,
    section: Region,
    turn: Turn,
    ends: Ends<End>,
    stations: Ends<Station>,
    copes: Ends<Option<Cope>>,
}

impl Member {
    /// The member sweeping `section` along `path`, the section drawn in its own plane with
    /// the path through its origin and turned by `turn` from [`Axes::square_to`]'s axes.
    ///
    /// # Errors
    ///
    /// [`FramesError::NotTangent`] for a path with a corner; [`FramesError::Closed`] for one
    /// that ends where it starts; [`FramesError::CutAlong`] for a cut plane whose normal is
    /// square to its end's tangent; [`FramesError::MitreFolds`] for a mitre whose mating
    /// member runs back along this one.
    pub fn new(
        path: Path,
        section: Region,
        turn: Turn,
        ends: Ends<End>,
    ) -> Result<Self, FramesError> {
        let res = section.resolution();
        chain(&path, res)?;
        let stations = match frames(&path, &[Stop::At(0.0), Stop::At(1.0)])?.as_slice() {
            [s, e] => Ends { start: *s, end: *e },
            _ => return Err(FramesError::Path(scx_make::FrameError::Pieces(0))),
        };
        let mut m = Self {
            path,
            section,
            turn,
            ends,
            stations,
            copes: Ends {
                start: None,
                end: None,
            },
        };
        for which in [Which::Start, Which::End] {
            m.cut(which)?;
            if let End::Cope(mates) = m.ends.get(which) {
                let fitted = Tube::of(&m, which)
                    .and_then(|tube| cope(&tube, mates))
                    .map_err(|cause| FramesError::Cope { end: which, cause })?;
                match which {
                    Which::Start => m.copes.start = Some(fitted),
                    Which::End => m.copes.end = Some(fitted),
                }
            }
        }
        Ok(m)
    }

    /// The path.
    #[must_use]
    pub const fn path(&self) -> &Path {
        &self.path
    }

    /// The section.
    #[must_use]
    pub const fn section(&self) -> &Region {
        &self.section
    }

    /// The section's turn.
    #[must_use]
    pub const fn turn(&self) -> Turn {
        self.turn
    }

    /// How each end ends.
    #[must_use]
    pub const fn ends(&self) -> &Ends<End> {
        &self.ends
    }

    /// The cope at end `which`, fitted when the member was laid out; `None` for an end that is
    /// not [`End::Cope`].
    #[must_use]
    pub const fn cope(&self, which: Which) -> Option<&Cope> {
        self.copes.get(which).as_ref()
    }

    /// The section's axes at the path's start.
    #[must_use]
    pub fn axes(&self) -> Axes {
        Axes::square_to(self.stations.start.tangent, self.turn)
    }

    /// The section's frame at each end, `z` along travel (module docs).
    ///
    /// # Errors
    ///
    /// [`FramesError::Defect`] if a frame cannot be laid (never, for a member
    /// [`Member::new`] made).
    pub fn end_frames(&self) -> Result<Ends<Frame>, FramesError> {
        let x = self.axes().x.as_vec();
        let lay = |s: &Station, x: Vec3, end: Which| {
            Frame::new(s.at, s.tangent.as_vec(), x)
                .ok_or(FramesError::Defect(Defect::Frame { end }))
        };
        let (s, e) = (&self.stations.start, &self.stations.end);
        Ok(Ends {
            start: lay(s, x, Which::Start)?,
            end: lay(e, e.turn.apply(x), Which::End)?,
        })
    }

    /// The plane each end lies in, its normal along travel (module docs).
    #[must_use]
    pub fn end_planes(&self) -> Ends<Cut> {
        // `new` checked both cuts; the square plane stands in for one it would have refused.
        let or_square = |which: Which| {
            self.cut(which).unwrap_or_else(|_| {
                let s = self.stations.get(which);
                Cut {
                    at: s.at,
                    normal: s.tangent,
                }
            })
        };
        Ends {
            start: or_square(Which::Start),
            end: or_square(Which::End),
        }
    }

    /// The plane end `which` lies in, its normal along travel.
    fn cut(&self, which: Which) -> Result<Cut, FramesError> {
        let s = self.stations.get(which);
        let t = s.tangent.as_vec();
        match self.ends.get(which) {
            End::Square | End::Cope(_) => Ok(Cut {
                at: s.at,
                normal: s.tangent,
            }),
            &End::Plane(c) => {
                let along = c.normal.dot(t);
                if !(along.abs() >= MIN_CROSSING) {
                    return Err(FramesError::CutAlong { end: which });
                }
                let normal = if along > 0.0 { c.normal } else { -c.normal };
                Ok(Cut { at: c.at, normal })
            }
            &End::Mitre { other } => {
                // Where the mate runs on along the member (at the end) or arrives along it
                // (at the start) the plane is square: `t + other` at the end, `t - other` at
                // the start.
                let o = other.as_vec();
                let n = match which {
                    Which::Start => t - o,
                    Which::End => t + o,
                };
                let normal = n
                    .normalized()
                    .filter(|n| n.dot(t) > 0.0)
                    .ok_or(FramesError::MitreFolds { end: which })?;
                Ok(Cut { at: s.at, normal })
            }
        }
    }
}

/// A member made: the operation's result and its faces by role.
#[derive(Debug, Clone)]
pub struct Framed {
    /// The body, its changes (none: a new body, every entity new, 72 S6) and the report.
    pub done: Done<NoItems>,
    /// The sweep's caps and walls, as the sweep names them. The ids are the sweep's own body's:
    /// they name the faces of `done.body` only for a member with no cut end, because the cuts'
    /// Boolean renumbers.
    pub faces: SweepFaces,
    /// The faces of `done.body` lying in each end's plane: the cap of a square end, the cut
    /// face of a cut one (several where the cut meets a bent member more than once), the faces
    /// on the mates' cylinders of a coped one.
    pub ends: Ends<Vec<FaceId>>,
}

impl Outcome for Framed {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn warnings(&self) -> Cow<'_, [Warning]> {
        Cow::Borrowed(&self.done.report.warnings)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

/// A member has no items to skip: it is made whole or refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoItems {}

/// The member's body: its section swept along its path, its ends cut (module docs).
///
/// A square end is the sweep's cap. A plane or mitre end is made as research 86 §4 says: where
/// the plane is square to the path and beyond the cap the path is run on to it (no cut);
/// otherwise the path is run on past the farthest corner of the section's box and one
/// half-space tool per cut end is subtracted, all in one Boolean.
///
/// The work charged is one unit per wall (path pieces times section segments) and one per
/// cap, before the sweep starts, plus the Boolean's own.
///
/// # Errors
///
/// [`FramesError::TooFar`] for an end plane past [`MAX_REACH`](crate::MAX_REACH);
/// [`FramesError::EndsCross`] when the end planes leave nothing of a straight member (or of
/// any member, found as an empty result); [`FramesError::Exhausted`] when the work is past
/// the budget; [`FramesError::Stopped`]; [`FramesError::Make`] for the sweep's refusal (a
/// section reaching an arc's axis is [`Refusal::TightArc`](scx_make::Refusal::TightArc)) or
/// failure; [`FramesError::Boolean`] for the cuts'.
pub fn member(m: &Member, cx: &mut Cx<'_>) -> Result<Framed, FramesError> {
    let segments = m.section.outer().segments().len()
        + m.section
            .holes()
            .iter()
            .map(|h| h.segments().len())
            .sum::<usize>();
    let pieces = m.path.joints().count();
    let work = (pieces as u64)
        .saturating_mul(segments as u64)
        .saturating_add(2);
    let mut budget = cx.budget();
    budget.charge(work).map_err(FramesError::Exhausted)?;
    cx.stop.check().map_err(FramesError::Stopped)?;

    let res = m.section.resolution();
    let zone = res.zone().mm();
    let frames = m.end_frames()?;
    let planes = m.end_planes();
    let bx = section_box(&m.section);
    let diag = bx.0.distance(bx.1);
    let rho = |which: Which| -> Result<[f64; 4], FramesError> {
        match m.ends.get(which) {
            End::Square | End::Cope(_) => Ok([0.0; 4]),
            _ => reach(frames.get(which), bx, planes.get(which), which),
        }
    };
    let (rho_s, rho_e) = (rho(Which::Start)?, rho(Which::End)?);
    // A cope's cut reaches up to its depth in from the end, at any point of the section.
    let inward = |which: Which, r: [f64; 4]| match m.cope(which) {
        Some(c) => [-c.depth(); 4],
        None => r,
    };
    let (in_s, in_e) = (inward(Which::Start, rho_s), inward(Which::End, rho_e));
    let single = match m.path.joints().collect::<Vec<_>>().as_slice() {
        [(Piece::Line { from, to }, ..)] => Some(from.distance(*to)),
        _ => None,
    };
    // A bent member's path cannot be shortened to a plane: that move is a cut.
    let settle = |p: Plan| match p {
        Plan::Move(r) if single.is_none() && r < 0.0 => Plan::Cut { ext: 0.0 },
        p => p,
    };
    let (plan_s, plan_e) = (
        settle(plan(&rho_s, zone, diag)),
        settle(plan(&rho_e, zone, diag)),
    );

    // A straight member's ends cross when, at any corner, the end's plane is not past the
    // start's. (Other members: an empty result, below.)
    if let Some(l) = single
        && in_s
            .iter()
            .zip(&in_e)
            .any(|(a, b)| !(l + a + b > MIN_LENGTH))
    {
        return Err(FramesError::EndsCross);
    }

    // Move or run on the path where an end needs it.
    let (out_s, out_e) = (plan_s.ext(), plan_e.ext());
    let (moved_s, moved_e) = (out_s.abs() > zone, out_e.abs() > zone);
    let mut start = frames.start;
    let path = if moved_s || moved_e {
        let (at_s, t_s) = (frames.start.origin(), frames.start.z().as_vec());
        let (at_e, t_e) = (frames.end.origin(), frames.end.z().as_vec());
        let from = if moved_s { at_s - t_s * out_s } else { at_s };
        let to = if moved_e { at_e + t_e * out_e } else { at_e };
        let list: Vec<Piece> = if single.is_some() {
            vec![Piece::Line { from, to }]
        } else {
            // A line is lengthened, never followed by a collinear one: two lines on one
            // cylinder would be two walls of the same surface.
            let mut list: Vec<Piece> = m.path.joints().map(|(p, _, _)| *p).collect();
            if moved_e {
                match list.last_mut() {
                    Some(Piece::Line { to: t, .. }) => *t = to,
                    _ => list.push(Piece::Line { from: at_e, to }),
                }
            }
            if moved_s {
                match list.first_mut() {
                    Some(Piece::Line { from: f, .. }) => *f = from,
                    _ => list.insert(0, Piece::Line { from, to: at_s }),
                }
            }
            list
        };
        if moved_s {
            start = Frame::new(from, t_s, frames.start.x().as_vec())
                .ok_or(FramesError::Defect(Defect::Frame { end: Which::Start }))?;
        }
        Path::new(&list, res)?
    } else {
        m.path.clone()
    };
    let made = sweep(
        &m.section,
        &start,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        cx,
    )?;

    // One half-space tool per cut end, subtracted in one Boolean.
    let mut tools: Vec<Brep> = Vec::new();
    // A cope's tools are its mates' outside cylinders, as long as the mates.
    for which in [Which::Start, Which::End] {
        // The cylinder's seam faces into the stock: scx-ssi cannot yet certify a
        // cylinder/cylinder curve where it crosses a seam, and this keeps the mate's seam
        // off the cut for the joints the tests cover (86, FR3 as built).
        let into = m.cope(which).map(|c| c.tube().end().frame().z().as_vec());
        for f in m.cope(which).map_or_default(Cope::fits) {
            let z = f.axis.as_vec();
            let fallback = if z.x.abs() < 0.5 { Vec3::X } else { Vec3::Y };
            let hints: &[Vec3] = match into {
                Some(a) => &[a, fallback],
                None => &[fallback],
            };
            let frame = Frame::toward_first(f.origin, z, hints)
                .ok_or(FramesError::Defect(Defect::Frame { end: which }))?;
            let len = Length::from_mm(f.length);
            tools.push(cylinder(&frame, Length::from_mm(f.radius), len, cx)?.body);
        }
    }
    let cuts = [(Which::Start, plan_s), (Which::End, plan_e)];
    if cuts.iter().any(|(_, p)| matches!(p, Plan::Cut { .. })) {
        let hull = made
            .body
            .bounding_box()
            .ok_or(FramesError::Defect(Defect::Frame { end: Which::End }))?;
        for (which, p) in cuts {
            if !matches!(p, Plan::Cut { .. }) {
                continue;
            }
            let (cut, f) = (planes.get(which), frames.get(which));
            let (n, z) = (cut.normal.as_vec(), f.z().as_vec());
            // Where the path's line through the end meets the plane, and the tool's axis
            // (out of the member) and size: a cube reaching past the whole body.
            let p0 = f.origin() + z * (n.dot(cut.at - f.origin()) / n.dot(z));
            let h = 1.5 * hull.max_distance_to_point(p0) + 1.0;
            let out = match which {
                Which::Start => -n,
                Which::End => n,
            };
            let hint = f.x().as_vec();
            let basis = Frame::new(p0, out, hint)
                .ok_or(FramesError::Defect(Defect::Frame { end: which }))?;
            let corner = p0 - basis.x().as_vec() * h - basis.y().as_vec() * h;
            let frame = Frame::new(corner, out, basis.x().as_vec())
                .ok_or(FramesError::Defect(Defect::Frame { end: which }))?;
            let size = [
                Length::from_mm(2.0 * h),
                Length::from_mm(2.0 * h),
                Length::from_mm(h),
            ];
            tools.push(block(&frame, size, cx)?.body);
        }
    }
    // What the sweep left out (PF3831) is on its own body's entities: carried through the
    // Boolean's changes onto the result's, with the Boolean's own warnings beside.
    let (body, work, warnings) = if tools.is_empty() {
        (made.body, 0, made.faces.warnings.clone())
    } else {
        let refs: Vec<&Brep> = tools.iter().collect();
        let done = boolean_all(&made.body, &refs, BooleanOp::Subtract, cx)?;
        if done.body.faces().len() == 0 {
            return Err(FramesError::EndsCross);
        }
        let mut warnings = carried(&made.faces.warnings, &done.changes, &done.body);
        warnings.extend(done.report.warnings.iter().copied());
        (done.body, done.report.work, warnings)
    };
    let at = |which: Which| match m.cope(which) {
        Some(c) => faces_on(&body, c.fits(), zone),
        None => faces_in(&body, planes.get(which), zone),
    };
    let ends = Ends {
        start: at(Which::Start),
        end: at(Which::End),
    };
    Ok(Framed {
        done: Done::new(
            body,
            Changes::default(),
            Report::new(
                warnings,
                Vec::new(),
                Vec::new(),
                budget.used().saturating_add(work),
            ),
        ),
        faces: made.faces,
        ends,
    })
}

/// `warnings`, on entities of the body a Boolean was given, on the entities of its result:
/// each on every entity of its kind `changes` sends it to (a split's pieces, the survivor of
/// a merge). A warning whose entity the Boolean removed with nothing taking its place, or
/// that names a region or shell (the Boolean does not track them), keeps its kind on the
/// result's first solid region: the kind says what the sweep left out, which the cut does not
/// undo, and the region is where the sweep's own region-level warnings sit
/// (`CornerNotMitred`). Sorted, each once. The sweep's warnings carry no ids in their kinds.
fn carried(warnings: &[Warning], changes: &Changes, body: &Brep) -> Vec<Warning> {
    let solid = body.lumps().next().map(Entity::Region);
    let mut out: Vec<Warning> = Vec::new();
    for w in warnings {
        let to: Vec<Entity> = match w.entity {
            Entity::Face(f) => changes
                .faces
                .kept(f)
                .into_iter()
                .map(Entity::Face)
                .collect(),
            Entity::Edge(e) => changes
                .edges
                .kept(e)
                .into_iter()
                .map(Entity::Edge)
                .collect(),
            Entity::Vertex(v) => changes
                .vertices
                .kept(v)
                .into_iter()
                .map(Entity::Vertex)
                .collect(),
            Entity::Region(_) | Entity::Shell(_) => Vec::new(),
        };
        let to = if to.is_empty() {
            solid.into_iter().collect()
        } else {
            to
        };
        out.extend(to.into_iter().map(|entity| Warning { entity, ..*w }));
    }
    out.sort();
    out.dedup();
    out
}

#[cfg(test)]
mod tests {
    //! [`carried`]: where a Boolean's changes put the sweep's warnings.

    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use scx_brep::op::{PlainCx, Removal, WarningKind};
    use scx_brep::{Merge, Split};

    #[test]
    fn warnings_follow_merges_and_splits_and_a_lost_entity_goes_to_the_solid() {
        let doc = scx_brep::Document::default();
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let size = [Length::from_mm(2.0); 3];
        let body = block(&frame, size, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let f: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
        let v: Vec<_> = body.vertices().map(scx_brep::Vertex::id).collect();
        let solid = Entity::Region(body.lumps().next().unwrap());
        let how = WarningKind::FeatureRemoved {
            how: Removal::Collapsed,
        };
        let on = |entity| Warning { entity, kind: how };

        let mut changes = Changes::default();
        // f0 merged into f1; f2 removed; v0 split into v0 and v1.
        changes.faces.merged.push(Merge {
            survivor: f[1],
            absorbed: vec![f[0]],
            taken: Vec::new(),
        });
        changes.faces.removed.push(f[2]);
        // f4 cut, its remnant removed and its other piece merged into f5 (row PF7052)
        changes.faces.merged.push(Merge {
            survivor: f[5],
            absorbed: Vec::new(),
            taken: vec![scx_brep::Origin::Face(f[4])],
        });
        changes.faces.removed.push(f[4]);
        changes.vertices.split.push(Split {
            from: v[0],
            pieces: vec![v[0], v[1]],
        });
        let got = carried(
            &[
                on(Entity::Face(f[0])),
                on(Entity::Face(f[2])),
                on(Entity::Vertex(v[0])),
                on(Entity::Face(f[3])),
                on(Entity::Face(f[4])),
                on(solid),
            ],
            &changes,
            &body,
        );
        let mut want = vec![
            on(Entity::Face(f[1])),
            on(solid),
            on(Entity::Vertex(v[0])),
            on(Entity::Vertex(v[1])),
            on(Entity::Face(f[3])),
            on(Entity::Face(f[5])),
        ];
        want.sort();
        assert_eq!(got, want);
    }
}
