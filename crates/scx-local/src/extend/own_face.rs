// Written for solidcorex. Apache-2.0.
//! Whether an extension runs back through the face it continues ([`runs_back`]; the pin's
//! `runs_back_through_nothing`, SolidCraft #34464).
//!
//! The grown face is one face on one surface, so no pair of faces of the sheet shows it: the
//! surface is asked whether it comes back to one place at two parameters, one of them in the
//! extension. The box of the grown face's parameters is cut into cells, the old face's own box a
//! cell where the face is its surface's whole box, and each pair of cells is
//!
//! - **left out**, where both are the old face (as it was), or either is off the grown face;
//! - **clear**, where their images are apart, or, for two cells that touch, where the surface is
//!   one to one over the box holding both ([`scx_surface::one_to_one`]). That box is what keeps
//!   the edge the extension leaves the face along out of the question: next to it the two are
//!   proved one sheet, over as much of either as the proof reaches;
//! - **asked of the general intersector** ([`scx_ssi::general::intersect`]), where they do not
//!   touch and [`APART`] boxes do not part them; no meeting is a proof too. A curve on which the
//!   two are proved to cross, with a point in the grown face on both, one of them off the old face,
//!   is the crossing: [`ExtendRefusal::RunsBack`];
//! - cut, else.
//!
//! The pin splits the extension off, imprints each piece on the old face and reads points along
//! what they share, dropping those within a thousandth of the face's least side of its edges;
//! where its kernel can do neither, it reads a grid of 17 by 17. Nothing is dropped here.
//!
//! What is left undecided (a surface that comes back to touch itself or its edge, one too bent
//! for [`PIECES`], a pair the intersector refuses) is no crossing found and none ruled out: Prove
//! refuses by name ([`ExtendUnsupported::RunBackUndecided`]); any other mode builds the sheet,
//! which owes [`Owed::RunsBack`] and warns (the pin's `ExtendNote::SelfCrossingUnchecked`).
//!
//! A plane, a cylinder, a cone, a sphere or a ring torus never passes through itself, and an
//! extension that is still on one is not asked.

use std::sync::Arc;

use scx_brep::{Brep, CellSides, Entity, FaceId, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Resolution};
use scx_num::vector2d::Point2;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_ssi::SsiError;
use scx_ssi::general::{self, CurveBound};
use scx_surface::one_to_one::{apart, injective, injective_over, less};
use scx_surface::{Definition, Surface};

use super::{
    BTreeSet, Cx, ExtendRefusal, ExtendUnsupported, LocalError, absent, net_view, pcurve_box,
};

/// Pairs of cells looked at for one face at most.
const PIECES: usize = 2048;

/// Pieces one box holding two touching cells is cut into at most before the cells are.
const TOGETHER: usize = 16;

/// Boxes two cells that do not touch are parted by at most, before the intersector is asked.
const APART: usize = 64;

/// The work the intersector is given for one face, a caller's limit aside: a pair it does not
/// finish in this is undecided.
const MEETINGS: u64 = 1 << 20;

/// Even steps along a crossing curve between the points read for being in the face.
const STEPS: u32 = 16;

/// Halvings of a cell's side at most in finding where to cut it ([`Grown::cut`]).
const HALVINGS: usize = 24;

/// What is known of a grown face and itself.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Verdict {
    /// Proved clear of itself, but where the old face is.
    Clear,
    /// Proved to cross itself.
    Crosses,
    /// Neither.
    Undecided,
}

/// Refuses `made`, `sheet` with its faces `faces` grown, where one of them runs back through
/// itself (module docs).
pub(super) fn runs_back(
    sheet: &Brep,
    made: &Brep,
    faces: &BTreeSet<FaceId>,
    proofs: Proofs,
    cx: &mut Cx<'_>,
) -> Result<(), LocalError> {
    let mut budget = cx.budget();
    for &f in faces {
        let was = sheet.face(f).ok_or_else(|| absent(f.into()))?;
        let now = made.face(f).ok_or_else(|| absent(f.into()))?;
        if never_meets_itself(now.surface()) {
            continue;
        }
        let verdict = match Grown::of(was, now) {
            Some(mut g) => g.verdict(cx.doc.resolution(), &mut budget, cx.stop)?,
            None => Verdict::Undecided,
        };
        match (verdict, proofs) {
            (Verdict::Clear, _) => {}
            (Verdict::Crosses, _) => return Err(ExtendRefusal::RunsBack(f).into()),
            (Verdict::Undecided, Proofs::Prove) => {
                return Err(ExtendUnsupported::RunBackUndecided(f).into());
            }
            (Verdict::Undecided, _) => cx.scratch.owe(Owed::RunsBack, Some(Entity::Face(f))),
        }
    }
    Ok(())
}

/// Whether `s` passes through no place twice, by its kind: a torus's tube short of its axis.
fn never_meets_itself(s: &Surface) -> bool {
    match s {
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) => true,
        Surface::Torus(t) => t.minor().mm() < t.major().mm(),
        _ => false,
    }
}

/// A grown face, read on its surface.
struct Grown<'a> {
    /// Its surface, by its net where it has one that is the surface exactly.
    s: Surface,
    /// The box of its parameters.
    to: Extent2d,
    /// The old face's box on it, where that is a whole box of the surface as it was.
    old_box: Option<Extent2d>,
    /// The old face, where its parameters are the grown one's.
    old: Option<CellSides<'a>>,
    now: CellSides<'a>,
    /// Whether the surface joins itself across the cut of each parameter, at the ends of `to`.
    joins: [bool; 2],
}

/// Two cells to settle, or one with itself.
#[derive(Clone, Copy)]
enum Ask {
    One(Extent2d),
    Two(Extent2d, Extent2d),
}

impl<'a> Grown<'a> {
    /// The grown face `now`, `was` before; `None` where its parameters have no finite box.
    fn of(was: scx_brep::Face<'a>, now: scx_brep::Face<'a>) -> Option<Self> {
        // its box where it is one, exactly, else the box its trim is proved in
        let boxed = pcurve_box(now);
        let to = match boxed {
            Some(b) => b,
            None => now.uv_enclosure()?,
        };
        let s = match now.surface() {
            Surface::Procedural(p)
                if matches!(
                    p.definition(),
                    Definition::Blend(_) | Definition::Revolution(_) | Definition::Extrusion(_)
                ) =>
            {
                Surface::Nurbs(Arc::new(net_view(now.surface(), to)?.into_owned()))
            }
            s => s.clone(),
        };
        // An analytic or swept face grown by its B-spline form keeps the ends of its box, not the
        // parameters between.
        let same = matches!(
            (was.surface(), now.surface()),
            (Surface::Nurbs(_), Surface::Nurbs(_))
                | (Surface::Procedural(_), Surface::Procedural(_))
        );
        let old_box = whole_box(was).filter(|_| whole_box(now).is_some());
        let joins = [ParamAxis::U, ParamAxis::V].map(|axis| joined(&s, to, axis));
        Some(Self {
            s,
            to,
            old_box,
            old: same.then(|| was.cell_sides()),
            now: now.cell_sides(),
            joins,
        })
    }

    /// Whether all of `cell` is the old face.
    fn is_old(&mut self, cell: Extent2d) -> bool {
        if let Some(b) = self.old_box {
            return b.intersect(cell) == Some(cell);
        }
        self.old
            .as_mut()
            .is_some_and(|o| o.side_of(cell) == Some(UvSide::Inside))
    }

    /// Whether none of `cell` is in the grown face.
    fn is_off(&mut self, cell: Extent2d) -> bool {
        self.old_box.is_none() && self.now.side_of(cell) == Some(UvSide::Outside)
    }

    fn verdict(
        &mut self,
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Verdict, LocalError> {
        let cells = match self.old_box {
            Some(b) => {
                let mut cells = less(self.to, b);
                cells.push(b);
                cells
            }
            None => vec![self.to],
        };
        let mut asks: Vec<Ask> = Vec::new();
        for (i, &a) in cells.iter().enumerate() {
            asks.push(Ask::One(a));
            asks.extend(cells.iter().skip(i + 1).map(|&b| Ask::Two(a, b)));
        }
        let mut meetings = Budget::new(MEETINGS.min(budget.remaining()));
        let mut looked = 0;
        let mut verdict = Verdict::Clear;
        while let Some(ask) = asks.pop() {
            looked += 1;
            if looked > PIECES {
                verdict = Verdict::Undecided;
                break;
            }
            let cells = match ask {
                Ask::One(c) => [c, c],
                Ask::Two(a, b) => [a, b],
            };
            if cells.iter().all(|&c| self.is_old(c)) || cells.iter().any(|&c| self.is_off(c)) {
                continue;
            }
            match ask {
                Ask::One(c) => {
                    if injective(&self.s, c, TOGETHER, budget, stop)? {
                        continue;
                    }
                    let [a, b] = self.cut(c)?;
                    asks.extend([Ask::One(a), Ask::One(b), Ask::Two(a, b)]);
                }
                Ask::Two(a, b) => {
                    if apart(&self.s, &[a], &[b], 2, budget, stop)? {
                        continue;
                    }
                    let touching = self.touch(a, b);
                    if touching.is_empty() {
                        if apart(&self.s, &[a], &[b], APART, budget, stop)? {
                            continue;
                        }
                        match self.meet(a, b, res, &mut meetings, stop)? {
                            Verdict::Clear => {}
                            Verdict::Crosses => {
                                budget.record(meetings.used());
                                return Ok(Verdict::Crosses);
                            }
                            // a crossing may still be found elsewhere
                            Verdict::Undecided => verdict = Verdict::Undecided,
                        }
                        continue;
                    }
                    // Touching both ways round a closed surface, no one box holds all they share.
                    if let [parts] = touching.as_slice() {
                        let at = parts.first().map_or_else(|| a.mid(), Extent2d::mid);
                        if injective_over(&self.s, parts.clone(), at, TOGETHER, budget, stop)? {
                            continue;
                        }
                    }
                    let size = |c: Extent2d| {
                        self.s
                            .box_over(c)
                            .map_or(f64::INFINITY, |b| b.size().length())
                    };
                    let (cut, kept) = if size(a) >= size(b) { (a, b) } else { (b, a) };
                    asks.extend(self.cut(cut)?.map(|c| Ask::Two(c, kept)));
                }
            }
        }
        budget.record(meetings.used());
        Ok(verdict)
    }

    /// `c` in two, across the side the longer in space by chords, where the two parts are about as
    /// long as each other: the parameter's middle, unless one is more than twice the other there. A
    /// net grown nearly as far as its parameter goes has a long stretch of it over next to no
    /// length, and its middle cuts nothing off.
    fn cut(&self, c: Extent2d) -> Result<[Extent2d; 2], LocalError> {
        let m = c.mid();
        let at = |axis: ParamAxis, t: f64| {
            self.s.point(match axis {
                ParamAxis::U => Point2::new(t, m.y),
                ParamAxis::V => Point2::new(m.x, t),
            })
        };
        // the chords from `t` back to the start of `c` along `axis` and on to its end
        let chords = |axis, [lo, hi]: [f64; 2], t| {
            let o = at(axis, t);
            [at(axis, lo).distance(o), at(axis, hi).distance(o)]
        };
        let (u, v) = ([c.x_min(), c.x_max()], [c.y_min(), c.y_max()]);
        let long = |[a, b]: [f64; 2]| a + b;
        let (axis, ends) =
            if long(chords(ParamAxis::U, u, m.x)) >= long(chords(ParamAxis::V, v, m.y)) {
                (ParamAxis::U, u)
            } else {
                (ParamAxis::V, v)
            };
        let [mut lo, mut hi] = ends;
        let mut t = 0.5 * (lo + hi);
        // any place inside serves as a cut: this only finds a good one
        for _ in 0..HALVINGS {
            let [back, on] = chords(axis, ends, t);
            if back > 2.0 * on {
                hi = t;
            } else if on > 2.0 * back {
                lo = t;
            } else {
                break;
            }
            let next = 0.5 * (lo + hi);
            if next <= lo || next >= hi {
                break;
            }
            t = next;
        }
        let two = match axis {
            ParamAxis::U => [
                Extent2d::from_bounds(c.x_min(), c.y_min(), t, c.y_max()),
                Extent2d::from_bounds(t, c.y_min(), c.x_max(), c.y_max()),
            ],
            ParamAxis::V => [
                Extent2d::from_bounds(c.x_min(), c.y_min(), c.x_max(), t),
                Extent2d::from_bounds(c.x_min(), t, c.x_max(), c.y_max()),
            ],
        };
        match two {
            [Some(a), Some(b)] => Ok([a, b]),
            _ => Err(super::LocalDefect::NoBox.into()),
        }
    }

    /// Each way `a` and `b` touch or overlap in the parameters, as the parts of the box holding
    /// both: straight, and across a cut the surface joins itself at.
    fn touch(&self, a: Extent2d, b: Extent2d) -> Vec<Vec<Extent2d>> {
        let mut out = Vec::new();
        if a.intersect(b).is_some() {
            out.push(vec![a.union(b)]);
        }
        let to = self.to;
        for (lo, hi) in [(a, b), (b, a)] {
            if self.joins[0]
                && lo.x_min() == to.x_min()
                && hi.x_max() == to.x_max()
                && lo.x_max() < hi.x_min()
                && lo.y_interval().intersect(hi.y_interval()).is_some()
            {
                let y = lo.union(hi).y_interval();
                out.push(vec![
                    Extent2d::from_intervals(hi.x_interval(), y),
                    Extent2d::from_intervals(lo.x_interval(), y),
                ]);
            }
            if self.joins[1]
                && lo.y_min() == to.y_min()
                && hi.y_max() == to.y_max()
                && lo.y_max() < hi.y_min()
                && lo.x_interval().intersect(hi.x_interval()).is_some()
            {
                let x = lo.union(hi).x_interval();
                out.push(vec![
                    Extent2d::from_intervals(x, hi.y_interval()),
                    Extent2d::from_intervals(x, lo.y_interval()),
                ]);
            }
        }
        out
    }

    /// Whether the surface over `a` and over `b`, cells that do not touch, meet in the grown face,
    /// off the old one.
    fn meet(
        &mut self,
        a: Extent2d,
        b: Extent2d,
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Verdict, LocalError> {
        // The intersector places a point of one side on the other by its foot on that side's
        // whole surface: where the surface crosses itself there is a foot on either cell, and the
        // curve could be lost. So each cell is asked as the patch it is, cut out exactly to
        // rounding, far below the distance `res` the intersector calls apart by. A surface that
        // is not cut gives no proof.
        let cut = |c: Extent2d| match &self.s {
            Surface::Nurbs(n) => n.restrict(&c).ok().map(|n| Surface::Nurbs(Arc::new(n))),
            _ => None,
        };
        let (Some(sa), Some(sb)) = (cut(a), cut(b)) else {
            return Ok(Verdict::Undecided);
        };
        let exact = [Accuracy::ZERO; 2];
        let within = res.approx();
        let traced = match general::intersect(&sa, &a, &sb, &b, exact, res, within, budget, stop) {
            Ok(t) => t,
            Err(SsiError::Stopped) => return Err(LocalError::Stopped),
            Err(_) => return Ok(Verdict::Undecided),
        };
        if traced.is_empty() {
            return Ok(Verdict::Clear);
        }
        for branch in &traced.branches {
            if !matches!(branch.certificate.curve, CurveBound::ToIntersection(_)) {
                continue;
            }
            let d = branch.curve.domain();
            for k in 0..=STEPS {
                let t = d.min() + (d.max() - d.min()) * f64::from(k) / f64::from(STEPS);
                let [p, q] = branch.pcurves.each_ref().map(|c| c.point(t));
                if self.is_in(p) && self.is_in(q) && !(self.was_in(p) && self.was_in(q)) {
                    return Ok(Verdict::Crosses);
                }
            }
        }
        Ok(Verdict::Undecided)
    }

    fn is_in(&mut self, p: Point2) -> bool {
        self.now.side_of_point(p) == Some(UvSide::Inside)
    }

    /// Whether `p` may be in the old face, its edges with it.
    fn was_in(&mut self, p: Point2) -> bool {
        match (self.old_box, self.old.as_mut()) {
            (Some(b), _) => b.contains_point(p, 0.0),
            (None, Some(o)) => o.side_of_point(p) != Some(UvSide::Outside),
            (None, None) => true,
        }
    }
}

/// The box of `f`'s parameters where its trim is all of that box: four straight sides, each along
/// a side of the box.
fn whole_box(f: scx_brep::Face<'_>) -> Option<Extent2d> {
    let b = pcurve_box(f)?;
    if f.loops().count() != 1 {
        return None;
    }
    // a pcurve's ends are a side's within the rounding they were written with
    let near = |p: f64, q: f64, over: f64| (p - q).abs() <= 1e-9 * over;
    let along = |p: [f64; 2], at: [f64; 2], over: f64| {
        at.iter().any(|&s| p.iter().all(|&p| near(p, s, over)))
    };
    let on = |x: [f64; 2], y: [f64; 2]| {
        along(x, [b.x_min(), b.x_max()], b.x_length())
            || along(y, [b.y_min(), b.y_max()], b.y_length())
    };
    f.uses()
        .all(|u| match u.geom() {
            scx_brep::UseGeom::Point(_) => true,
            scx_brep::UseGeom::Pcurve { curve, interval } => {
                let [p, q] = [curve.point(interval.min()), curve.point(interval.max())];
                on([p.x, q.x], [p.y, q.y])
            }
        })
        .then_some(b)
}

/// Whether the ends of `to` along `axis` are one row of `s`: the ends of its net, clamped, the
/// same points and weights there.
fn joined(s: &Surface, to: Extent2d, axis: ParamAxis) -> bool {
    let Surface::Nurbs(n) = s else { return false };
    let (d, t) = match axis {
        ParamAxis::U => (n.domain().x_interval(), to.x_interval()),
        ParamAxis::V => (n.domain().y_interval(), to.y_interval()),
    };
    d == t && n.knot_vector(axis).is_clamped() && one_row(n, axis)
}

/// Whether the first and last rows of `n` along `axis` are the same to the bit.
fn one_row(n: &NurbsSurface<3>, axis: ParamAxis) -> bool {
    fn meet<P: PartialEq>(net: &scx_nurbs_surface::Net<P>, axis: ParamAxis) -> bool {
        match axis {
            ParamAxis::U => net.row(0) == net.row(net.nrows().saturating_sub(1)),
            ParamAxis::V => net.rows().all(|r| r.first() == r.last()),
        }
    }
    meet(n.points(), axis) && n.weights().is_none_or(|w| meet(w, axis))
}
