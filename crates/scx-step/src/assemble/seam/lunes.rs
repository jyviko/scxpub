// Written for solidcorex. Apache-2.0.
//! Which side of its loop a face between both poles of its surface is on (row PF6038; the
//! pin's `Assembly::settle_lunes` and `lune_confirmed`, #34147).
//!
//! A lune runs up one meridian and down another. STEP has no edge at a pole, so the loop's way
//! round alone says which of the two lunes between its meridians the face is: a narrow one
//! whose bound, or whose `same_sense`, is written the wrong way round reads as the rest of the
//! turn, a good face by itself that no check of its own can fault. The faces beside it tell
//! them apart.
//!
//! **What a flat says.** A flat through the axis that lies between a meridian and the axis has
//! the solid on the side its normal points away from, and the lune leaves the meridian on that
//! side. Where the lune as read does, it stays. Where it does not, and it runs the shared edge
//! the same way as the flat, its own bound is wrong and it is the other lune. Where it does not
//! and yet the two run the edge against each other, as faces of one shell do, two readings are
//! left, each one mistake: a lune whose `same_sense` is wrong is, entity for entity, the other
//! lune's solid with every face written inside out. No face tells those apart, and the
//! narrower lune is taken, as the pin takes it, and said so ([`Note::NarrowerLune`]).
//!
//! **A flat that is wrong itself.** One whose own loop bounds it from inside is written wrongly,
//! whatever the lune is, and has no say beside one that is right. Where none beside the lune is
//! right, a sheet's lune stays as written, and so does one that runs the edge the same way as
//! the flat: the flat's own bound, turned, puts that right. A closed shell whose faces run their
//! edges against each other and whose flats are still all wrong has every loop wrong, or every
//! flat's `same_sense`: the narrower is taken there too, unless the lune is on the side the
//! flats' normals point away from.
//!
//! Each side of the lune is proved to lie in one half-plane through the axis, by its control
//! points. A loop that wanders between the poles bounds no lune this can read, and stays.
//!
//! The pin reads every lune it cannot confirm the narrow way. Here one that nothing beside it
//! speaks about stays as its loop says, and a wide one whose bound alone is wrong is read wide.

use core::f64::consts::{PI, TAU};
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::EdgeId;
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::{pole_owed, poles, revolution};
use crate::ShellRole;
use crate::assemble::{Assembler, reversed};
use crate::import::Note;

/// Two widths this close to half a turn (radians) are half a turn: neither lune is narrower.
/// Rounding of the angles, not a shape.
const HALF_TURN: f64 = 1e-9;

/// The rounding of a distance taken from coordinates, relative to their size: the subtraction,
/// the product and the sum of three, and a unit direction's own.
const ROUNDING: f64 = 16.0 * f64::EPSILON;

/// The pieces a net's middle parallel is read in ([`net_grows`]): of a circle each spans 45
/// degrees, whose control points stand well to one side of its centre.
const PIECES: u32 = 8;

/// What a face beside a lune says of it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Says {
    /// The lune is the one its loop bounds as read.
    AsRead,
    /// It is the other one.
    Other,
    /// Its loop or its sense is wrong, or the whole shell is inside out: the narrower one.
    Narrower,
}

/// What one face beside a lune says, and how far that goes.
#[derive(Clone, Copy, Debug)]
struct Word {
    says: Says,
    /// Whether the face is right by itself: one that is not is heard only where none is.
    right: bool,
    /// Whether the two run their edge against each other, as faces of one shell do.
    against: bool,
}

/// How a lune is made the other one of its loop.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Mend {
    /// Its bound is turned: the faces beside it run their edges the same way as it does.
    Bound,
    /// Its normal is turned: they run them against it.
    Normal,
}

/// What the faces beside a lune settle.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Settled {
    /// It is as its loop says, or nothing is said.
    Stands,
    /// It is the other lune.
    Corrected(Mend),
    /// Either fits: the narrower, which is the lune as read (`None`) or the other.
    Narrower(Option<Mend>),
}

/// One side of a lune: its edges from pole to pole, in the loop's senses about the face's
/// normal.
struct Leg {
    uses: Vec<(EdgeId, Sense)>,
    /// Whether the loop runs it from the low pole to the high one.
    up: bool,
    /// The unit direction from the axis to it: the whole leg lies in the half-plane through the
    /// axis that way, within the build's allowance.
    out: Vec3,
    /// Points it lies in the convex hull of: the control points of its edges.
    hull: Vec<Point3>,
}

/// A face's loop past both poles of its surface.
struct Lune {
    low: Point3,
    high: Point3,
    /// The unit axis, from the low pole (the lower `v`) to the high one.
    axis: Vec3,
    legs: [Leg; 2],
    /// Whether the face as read leaves the leg that runs up the way angles about `axis` grow.
    up_grows: bool,
}

impl Lune {
    /// The direction the face as read leaves `leg` in, square to the axis.
    fn leaves(&self, leg: &Leg) -> Vec3 {
        let grows = self.axis.cross(leg.out);
        if leg.up == self.up_grows {
            grows
        } else {
            -grows
        }
    }

    /// The angle the face as read turns through, in `[0, 2 pi)`.
    fn width(&self) -> f64 {
        let [a, b] = &self.legs;
        let turn = fmath::atan2(b.out.dot(self.leaves(a)), b.out.dot(a.out));
        if turn < 0.0 { turn + TAU } else { turn }
    }
}

/// The unit direction from the axis (through `low` along `axis`) of the half-plane that holds
/// everything `hull` spans, within `reach`; `None` where none is proved to, or where nothing
/// stands well clear of the axis. A half-plane is convex, so what holds of the control points
/// holds of the curves.
fn half_plane(hull: &[Point3], low: Point3, axis: Vec3, reach: f64) -> Option<Vec3> {
    let from_axis = |p: &Point3| {
        let d = *p - low;
        d - axis * d.dot(axis)
    };
    let rounding = hull.iter().map(|p| rounding(*p, low)).fold(0.0, f64::max);
    let far = hull.iter().map(from_axis).fold(Vec3::default(), |a, b| {
        if b.length() > a.length() { b } else { a }
    });
    // a point only just off the axis gives no direction: at four times the allowance a plane
    // that holds it within the allowance is turned by less than 15 degrees
    if far.length().is_nan() || far.length() <= 4.0 * reach {
        return None;
    }
    let out = far / far.length();
    let across = axis.cross(out);
    hull.iter()
        .map(from_axis)
        .all(|q| q.dot(across).abs() + rounding <= reach && q.dot(out) - rounding >= -reach)
        .then_some(out)
}

/// A bound on the rounding of a distance measured between `p` and `o` along a unit direction.
fn rounding(p: Point3, o: Point3) -> f64 {
    let size = |q: Point3| q.x.abs() + q.y.abs() + q.z.abs();
    ROUNDING * (size(p) + size(o))
}

/// Whether angles about `axis` (from the low pole of `surface`, at `low`, to its high one) grow
/// with its `u`; `None` where that is not proved. A sphere's and a revolution's turn is about
/// their own axis by construction. `v` is halfway between the poles.
fn grows(surface: &Surface, low: Point3, axis: Vec3, v: f64) -> Option<bool> {
    let about = match surface {
        // `u` turns about the frame's z whichever way the poles lie
        Surface::Sphere(s) => s.frame().z().as_vec(),
        Surface::Nurbs(n) => {
            let row = n.iso(ParamAxis::V, v).ok()?;
            return net_grows(&Curve::from(row), low, axis);
        }
        _ => revolution(surface)?.axis().as_vec(),
    };
    let along = axis.dot(about);
    // the poles lie on that axis, so this is 1 or -1 to rounding
    (along.abs() > 0.5).then_some(along > 0.0)
}

/// Whether the closed curve `row` turns once about the axis the way angles about it grow
/// (`Some(true)`) or the other way; `None` where neither is proved. Each of [`PIECES`] pieces
/// lies in the hull of its control points; where that hull stands to one side of the axis, the
/// piece turns by the angle between its ends, the one less than half a turn, whatever it does
/// between them. The angles sum to a whole number of turns.
fn net_grows(row: &Curve, low: Point3, axis: Vec3) -> Option<bool> {
    let Curve::Nurbs(n) = row else { return None };
    let d = n.domain();
    let at = |k: u32| {
        if k == PIECES {
            d.max()
        } else {
            d.min() + d.length() * (f64::from(k) / f64::from(PIECES))
        }
    };
    let mut turned = 0.0;
    for k in 0..PIECES {
        let hull = hull_of(row, Extent1d::new(at(k), at(k + 1))?)?;
        let err = hull.iter().map(|p| rounding(*p, low)).fold(0.0, f64::max);
        let out: Vec<Vec3> = hull
            .iter()
            .map(|p| {
                let q = *p - low;
                q - axis * q.dot(axis)
            })
            .collect();
        let side = out.iter().fold(Vec3::default(), |a, &q| a + q);
        let side = side / side.length();
        // false for a side that is not a number too
        if !out.iter().all(|q| q.dot(side) > err) {
            return None;
        }
        let (a, z) = (*out.first()?, *out.last()?);
        turned += fmath::atan2(axis.dot(a.cross(z)), a.dot(z));
    }
    // one turn: past half of one and short of one and a half
    (turned.abs() > PI && turned.abs() < 3.0 * PI).then_some(turned > 0.0)
}

/// Points whose convex hull holds `curve` over `over`: the control points of its NURBS form
/// there. `None` where it has none, or a weight that is not positive.
fn hull_of(curve: &Curve, over: Extent1d) -> Option<Vec<Point3>> {
    let n = curve.nurbs_over(over).ok()?;
    let positive = n.weights().unwrap_or_default().iter().all(|&w| w > 0.0);
    positive.then(|| n.points().iter().map(|&p| Point3::from_array(p)).collect())
}

impl Assembler<'_> {
    /// Turns each face between both poles of its surface that the faces beside it say is the
    /// other lune of its loop (module docs): its bound, or its normal, is turned over
    /// ([`Note::TurnedFace`]). Where they leave both open the narrower is taken, and that is
    /// noted whether or not it turns the face ([`Note::NarrowerLune`]). Before the seams and
    /// the gaps, which read the face's side.
    ///
    /// perf: the poles of every face are read once more; the rest is spent on a lune only.
    pub(in crate::assemble) fn settle_lunes(&mut self) {
        let mut users: Option<BTreeMap<EdgeId, Vec<(usize, Sense)>>> = None;
        let mut settled = Vec::new();
        for fi in 0..self.faces.len() {
            let Some(lune) = self.lune(fi) else { continue };
            let users = users.get_or_insert_with(|| self.edge_users());
            settled.push((fi, self.settled(fi, &lune, users)));
        }
        for (fi, settled) in settled {
            let Some(f) = self.faces.get_mut(fi) else {
                continue;
            };
            let face = f.entity;
            let (mend, note) = match settled {
                Settled::Stands => continue,
                Settled::Corrected(mend) => (Some(mend), Note::TurnedFace { face }),
                Settled::Narrower(mend) => {
                    let turned = mend.is_some();
                    (mend, Note::NarrowerLune { face, turned })
                }
            };
            match mend {
                Some(Mend::Bound) => {
                    for l in &mut f.loops {
                        *l = reversed(l);
                    }
                    for g in &mut f.given {
                        g.1 = g.1.reversed();
                    }
                }
                Some(Mend::Normal) => f.natural = !f.natural,
                None => {}
            }
            self.notes.push(note);
        }
    }

    /// Each edge's uses, by face.
    fn edge_users(&self) -> BTreeMap<EdgeId, Vec<(usize, Sense)>> {
        let mut users: BTreeMap<EdgeId, Vec<(usize, Sense)>> = BTreeMap::new();
        for (fi, f) in self.faces.iter().enumerate() {
            for &(e, s) in f.loops.iter().flatten() {
                users.entry(e).or_default().push((fi, s));
            }
        }
        users
    }

    /// The loop of face `fi` that passes both poles of its surface once each, runs no edge
    /// twice (one that does has a seam) and is proved to run each way in one half-plane through
    /// the axis ([`half_plane`]); `None` where it has none, or where a pole is not certified.
    fn lune(&self, fi: usize) -> Option<Lune> {
        let f = self.faces.get(fi)?;
        let [low, high] = poles(&f.surface)[..] else {
            return None;
        };
        // An end row of a net taken as a pole from samples may leave it between them: nothing
        // is turned on that.
        if pole_owed(&f.surface).is_some() {
            return None;
        }
        let (low, high) = if low.v < high.v {
            (low, high)
        } else {
            (high, low)
        };
        let reach = self.allowance();
        let length = (high.point - low.point).length();
        // a plane within the allowance of both poles is then within 15 degrees of the axis
        if length.is_nan() || length <= 8.0 * reach {
            return None;
        }
        let axis = (high.point - low.point) / length;
        let on = |use_: (EdgeId, Sense), p: Point3| {
            self.start_of(use_)
                .and_then(|x| self.point_of(x))
                .is_some_and(|x| (x - p).length() <= reach)
        };
        f.loops.iter().find_map(|l| {
            let starts = |p: Point3| -> Option<usize> {
                let mut at = (0..l.len()).filter(|&i| l.get(i).is_some_and(|&x| on(x, p)));
                let first = at.next()?;
                at.next().is_none().then_some(first)
            };
            let (i, j) = (starts(low.point)?, starts(high.point)?);
            let edges: BTreeSet<EdgeId> = l.iter().map(|&(e, _)| e).collect();
            if edges.len() < l.len() || i == j {
                return None;
            }
            let round: Vec<_> = l.iter().cycle().skip(i).take(l.len()).copied().collect();
            let (up, down) = round.split_at((j + l.len() - i) % l.len());
            let leg = |uses: &[(EdgeId, Sense)], up| {
                let hull = self.leg_hull(uses)?;
                let out = half_plane(&hull, low.point, axis, reach)?;
                // the edges themselves, not their control points alone, stand clear of the axis
                // on that side
                let clear = uses.iter().any(|&(e, _)| {
                    self.edge_in(e).is_some_and(|edge| {
                        let p = edge.curve.point(edge.interval.mid());
                        (p - low.point).dot(out) - rounding(p, low.point) > reach
                    })
                });
                clear.then(|| Leg {
                    uses: uses.to_vec(),
                    up,
                    out,
                    hull,
                })
            };
            Some(Lune {
                low: low.point,
                axis,
                high: high.point,
                legs: [leg(up, true)?, leg(down, false)?],
                // About the natural normal a face lies to the left of its loop: beside a leg
                // that runs with `v`, on the side `u` falls.
                up_grows: grows(&f.surface, low.point, axis, 0.5 * (low.v + high.v))? != f.natural,
            })
        })
    }

    /// Points whose convex hull holds every edge of `uses` over its interval ([`hull_of`]).
    fn leg_hull(&self, uses: &[(EdgeId, Sense)]) -> Option<Vec<Point3>> {
        let mut hull = Vec::new();
        for &(e, _) in uses {
            let edge = self.edge_in(e)?;
            hull.extend(hull_of(&edge.curve, edge.interval)?);
        }
        Some(hull)
    }

    /// What the faces beside face `fi`, a lune, settle: those that are right themselves, or
    /// where none of them says anything those that are not. One that says it is as read keeps
    /// it so; else one that says it is the other turns it; else, where a face says one of the
    /// two is wrong, the narrower is taken. With nothing said it stands.
    fn settled(
        &self,
        fi: usize,
        lune: &Lune,
        users: &BTreeMap<EdgeId, Vec<(usize, Sense)>>,
    ) -> Settled {
        // one flat can lie beside both legs, along many edges: its loops are read once
        let mut ways: BTreeMap<usize, Option<bool>> = BTreeMap::new();
        let mut said = Vec::new();
        for leg in &lune.legs {
            for &(e, s) in &leg.uses {
                for &(gi, gs) in users.get(&e).into_iter().flatten() {
                    if gi == fi {
                        continue;
                    }
                    said.extend(self.says(fi, lune, leg, s, (gi, gs), &mut ways));
                }
            }
        }
        if said.iter().any(|w| w.right) {
            said.retain(|w| w.right);
        }
        let mend = |says: Says| {
            let mut of = said.iter().filter(|w| w.says == says).peekable();
            of.peek()?;
            Some(if of.any(|w| w.against) {
                Mend::Normal
            } else {
                Mend::Bound
            })
        };
        if said.iter().any(|w| w.says == Says::AsRead) {
            Settled::Stands
        } else if let Some(m) = mend(Says::Other) {
            Settled::Corrected(m)
        } else if let Some(m) = mend(Says::Narrower) {
            Settled::Narrower((lune.width() > PI + HALF_TURN).then_some(m))
        } else {
            Settled::Stands
        }
    }

    /// What face `gi`, which runs an edge of `leg` in the sense `gs` where the lune, face
    /// `fi`, runs it in `s`, says of the lune; `None` for a face whose way round is not certain
    /// (on another surface, or a plane whose loops are not read), and for a flat written wrongly
    /// itself where that alone can be the fault (module docs).
    fn says(
        &self,
        fi: usize,
        lune: &Lune,
        leg: &Leg,
        s: Sense,
        (gi, gs): (usize, Sense),
        ways: &mut BTreeMap<usize, Option<bool>>,
    ) -> Option<Word> {
        let (f, g) = (self.faces.get(fi)?, self.faces.get(gi)?);
        if f.shell != g.shell {
            return None;
        }
        // two faces of a closed shell run an edge they share against each other
        let against = s != gs;
        let kept = |yes: bool| if yes { Says::AsRead } else { Says::Narrower };
        let Surface::Plane(plane) = &g.surface else {
            // another part of the lune's surface
            return (g.surface == f.surface).then(|| Word {
                says: kept(against && g.natural == f.natural),
                right: true,
                against,
            });
        };
        let right = (*ways.entry(gi).or_insert_with(|| self.plane_way(gi)))?;
        let role = self.shells.get(f.shell)?.role;
        if !right && role == ShellRole::Sheet {
            return None;
        }
        let word = |says| {
            Some(Word {
                says,
                right,
                against,
            })
        };
        let n = *plane.frame().z();
        let normal = if g.natural { n } else { -n };
        let (o, reach) = (plane.frame().origin(), self.allowance());
        // both poles and the whole leg on the plane itself
        let through = leg
            .hull
            .iter()
            .chain([&lune.low, &lune.high])
            .all(|&p| (p - o).dot(normal).abs() + rounding(p, o) <= reach);
        if !through {
            return if against || !right {
                None
            } else {
                word(Says::Narrower)
            };
        }
        // The flat lies to the left of its loop about its normal, where its loop is right. The
        // leg's direction lies within 30 degrees of the plane ([`half_plane`]) and the axis
        // within 15, so the signs below are those of the exact directions in it.
        let runs = if leg.up == against {
            -lune.axis
        } else {
            lune.axis
        };
        let inner = (normal.cross(runs).dot(leg.out) < 0.0) == right;
        let shell = self.shells.get(f.shell)?;
        // On the lune's far side a flat allows either (a boss or a notch against a wall), and a
        // void's shell or a sheet's may face either way: only the shared edge speaks there.
        let sided = inner && !matches!(role, ShellRole::Void | ShellRole::Sheet);
        let outward = if shell.reversed { -normal } else { normal };
        if sided && lune.leaves(leg).dot(outward) < 0.0 {
            return word(Says::AsRead);
        }
        match (sided, right, against) {
            (true, true, false) => word(Says::Other),
            (false, true, _) => word(kept(against)),
            // its own bound, turned, runs the edge against the lune
            (false, false, false) => None,
            _ => word(Says::Narrower),
        }
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_brep::Document;
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::Owed;
    use scx_num::frame::Frame;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Plane;

    use super::*;
    use crate::assemble::{BoundSpec, EdgeSpec, FaceSpec, ShellSpec};
    use crate::{ProvedTo, SolidOrSheet, Uncertainty};

    /// The profile of the turned face, in (radius, height).
    const PROFILE: [(f64, f64); 4] = [(0.0, -10.0), (10.0, -10.0), (10.0, 10.0), (0.0, 10.0)];

    fn bezier() -> KnotVector {
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap()
    }

    /// [`PROFILE`] turned about z from the angle pi on, a quarter turn to each knot span. With
    /// `open`, one corner of the low end row lies 0.01 mm off the pole with a millionth of its
    /// weight: the row stays 7.1e-9 mm from it, inside what a pole is read to, and no control
    /// point says so.
    fn turned(open: bool) -> Surface {
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for k in 0..9_u32 {
            let corner = k % 2 == 1;
            let (sin, cos) = fmath::sin_cos(PI + 0.25 * PI * f64::from(k % 8));
            let (reach, w) = if corner {
                (core::f64::consts::SQRT_2, core::f64::consts::FRAC_1_SQRT_2)
            } else {
                (1.0, 1.0)
            };
            for (i, (r, h)) in PROFILE.into_iter().enumerate() {
                let off = open && k == 1 && i == 0;
                let r = if off { 1e-2 } else { r * reach };
                points.push([r * cos, r * sin, h]);
                weights.push(if off { 1e-6 * w } else { w });
            }
        }
        let turn = vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ];
        let net = NurbsSurface::new(
            KnotVector::new(2, turn).unwrap(),
            bezier(),
            Net::new(9, 4, points).unwrap(),
            Some(Net::new(9, 4, weights).unwrap()),
        )
        .unwrap();
        Surface::Nurbs(Arc::new(net.with_periods()))
    }

    /// Row PF6038 (review 1222kN): the solid of a quarter turn of [`PROFILE`], the bound of its
    /// curved face the wrong way round. On the exact net the bound is put right; where one end row
    /// is a pole by samples alone the face is no lune and stays as written, with nothing noted.
    /// Asked of the assembler: a file's net with such a row is refused later, its pcurves not
    /// built, so no body shows it.
    #[test]
    fn a_lune_to_a_pole_known_from_samples_is_not_settled() {
        let doc = Document::default();
        for open in [false, true] {
            let shell = ShellSpec {
                entity: 1,
                role: ShellRole::Outer,
                reversed: false,
            };
            let mut asm = Assembler::new(
                &doc,
                SolidOrSheet::Solid,
                Uncertainty::Stated(1e-5),
                ProvedTo::Document,
                vec![shell],
                None,
            );
            let (low, high) = (Point3::new(0.0, 0.0, -10.0), Point3::new(0.0, 0.0, 10.0));
            let start = asm.add_vertex(10, low).unwrap();
            let end = asm.add_vertex(11, high).unwrap();
            let profile = |x: f64, y: f64| {
                let points = PROFILE.map(|(r, h)| [r * x, r * y, h]).to_vec();
                Curve::Nurbs(Arc::new(NurbsCurve::new(bezier(), points, None).unwrap()))
            };
            let axis = scx_curve::Line::new(low, high - low).unwrap();
            let curves = [profile(1.0, 0.0), profile(0.0, 1.0), Curve::Line(axis)];
            let mut edges = Vec::new();
            for (entity, curve) in (20..).step_by(2).zip(curves) {
                let spec = EdgeSpec {
                    entity,
                    curve_entity: entity + 1,
                    curve,
                    start,
                    end,
                    same_sense: true,
                };
                edges.push(
                    asm.add_edge(spec, &mut Budget::new(1 << 20), &Stop::new())
                        .unwrap(),
                );
            }
            let [first, last, axis] = edges[..] else {
                panic!("three edges")
            };
            let way = |(e, s): (EdgeId, Sense), up: bool| (e, if up { s } else { s.reversed() });
            let plane = |normal: Vec3, x: Vec3| {
                let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), normal, x).unwrap();
                Surface::Plane(Plane::new(frame))
            };
            let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
            let faces = [
                // the right bound runs up `last` and down `first`
                (turned(open), [way(first, true), way(last, false)]),
                (plane(-y, x), [way(first, true), way(axis, false)]),
                (plane(-x, y), [way(axis, true), way(last, false)]),
            ];
            for (entity, (surface, uses)) in (40..).zip(faces) {
                asm.add_face(FaceSpec {
                    entity,
                    shell: 0,
                    surface,
                    natural: true,
                    bounds: vec![BoundSpec {
                        uses: uses.to_vec(),
                        outer: true,
                        pcurves: vec![None, None],
                    }],
                    points: Vec::new(),
                });
            }
            let written = asm.faces[0].loops.clone();
            assert_eq!(poles(&asm.faces[0].surface).len(), 2, "open {open}");
            assert_eq!(
                pole_owed(&asm.faces[0].surface),
                open.then_some(Owed::SplinePoleSampled)
            );
            asm.settle_lunes();
            if open {
                assert_eq!(asm.faces[0].loops, written);
                assert!(asm.notes.is_empty(), "{:?}", asm.notes);
            } else {
                assert_eq!(asm.faces[0].loops, vec![reversed(&written[0])]);
                assert_eq!(asm.notes, vec![Note::TurnedFace { face: 40 }]);
            }
        }
    }
}
