// Written for solidcorex. Apache-2.0.
//! A deleted wall whose rails are whole hole loops, pierced by a hole (a
//! bore a cross hole runs through). The sibling of [`super::mouths`], where the deleted face is
//! a rim round between a side and a plane.
//!
//! **The gap's cycles.** Each is either a *whole loop* of one neighbour, an inner loop whose
//! face, run on over it, covers it (the bore's rims on the top and the bottom), or a *mouth*:
//! one run of a neighbour's loop from a vertex round to it again, where the pierced hole's wall
//! comes out through the deleted face. The mouths come in one pair, on two faces of one surface
//! (the cross hole's wall on either side of the bore), each run standing between that face's
//! seam uses, the vertex it starts and ends at on the seam.
//!
//! **The closure.** Each whole loop is dropped: its face runs on over it. The hole's wall runs
//! on through the gap between its mouths: the first face's mouth gives way to the seam carried
//! across the gap (a line between the two mouths' seam vertices, on one ruling), the second
//! face's mouth run the same way round the axis as the first face's mouth ran, and the seam back;
//! the second face's mouth edges stay as the edges the two faces share, and the heal makes them
//! one face.
//!
//! **What is decided, not tried.** The cycles' kinds are read off the gap: a cycle that is
//! neither, a pair that is not on one surface, a mouth that is not one run round from a seam
//! vertex, or seam vertices off one ruling, leave the gap to the routes after this one.

use std::collections::BTreeSet;

use scx_brep::{Brep, EdgeShape, EdgeUse, FaceId, FaceRecord, VertexId};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{
    Bound, Ins, Plan, Reach, gap_box, loop_cover, nth, one_surface, out_reversed, whole_loop,
};
use crate::error::{LocalDefect, LocalError};
use crate::replace::{Work, absent};

/// A mouth: the face, its loop, the positions of its run in the loop's order, and the vertex
/// the run starts and ends at.
struct Mouth {
    face: FaceId,
    lp: usize,
    run: Vec<usize>,
    at: VertexId,
}

/// The use's start and end vertices, read along its sense.
fn ends_of(body: &Brep, u: &EdgeUse) -> Result<[VertexId; 2], LocalError> {
    let [a, b] = body
        .edge(u.edge)
        .ok_or_else(|| absent(u.edge.into()))?
        .ends();
    Ok(if u.sense == Sense::Forward {
        [a, b]
    } else {
        [b, a]
    })
}

/// The cycle `c` as a mouth: one run of its face's loop, in the loop's order, starting and
/// ending at one vertex; `None` where it is not.
fn mouth(body: &Brep, c: &[Bound]) -> Result<Option<Mouth>, LocalError> {
    let b = *nth(c, 0)?;
    if !c.iter().all(|x| x.face == b.face && x.lp == b.lp) {
        return Ok(None);
    }
    let rec = body
        .face(b.face)
        .ok_or_else(|| absent(b.face.into()))?
        .record();
    let uses = &rec.loops.get(b.lp).ok_or(LocalDefect::Boundary)?.uses;
    let n = uses.len();
    let taken: BTreeSet<usize> = c.iter().map(|x| x.pos).collect();
    if taken.len() >= n {
        return Ok(None);
    }
    // The run starts where the use before it is not taken.
    let Some(start) = (0..n).find(|&p| taken.contains(&p) && !taken.contains(&((p + n - 1) % n)))
    else {
        return Ok(None);
    };
    let run: Vec<usize> = (0..taken.len()).map(|k| (start + k) % n).collect();
    if !run.iter().all(|p| taken.contains(p)) {
        return Ok(None);
    }
    let first = uses.get(*nth(&run, 0)?).ok_or(LocalDefect::Boundary)?;
    let last = uses
        .get(*run.last().ok_or(LocalDefect::Boundary)?)
        .ok_or(LocalDefect::Boundary)?;
    let (from, to) = (ends_of(body, first)?[0], ends_of(body, last)?[1]);
    Ok((from == to).then_some(Mouth {
        face: b.face,
        lp: b.lp,
        run,
        at: from,
    }))
}

/// Points read along each edge of a run to follow it round the axis: steps under a quarter
/// turn for an edge that goes once round.
const STEPS: u32 = 16;

/// How far the uses at `run` of `uses` turn about the axis through `o` along `k` (radians,
/// right-handed), run in turn: a mouth goes once round, `+-2 pi`.
fn winding(
    body: &Brep,
    uses: &[EdgeUse],
    run: &[usize],
    o: Point3,
    k: Vec3,
) -> Result<f64, LocalError> {
    let mut points: Vec<Point3> = Vec::new();
    for &p in run {
        let u = uses.get(p).ok_or(LocalDefect::Boundary)?;
        let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let (a, b) = (interval.min(), interval.max());
        for i in 0..=STEPS {
            let s = f64::from(i) / f64::from(STEPS);
            let t = if u.sense == Sense::Forward {
                a + (b - a) * s
            } else {
                b - (b - a) * s
            };
            points.push(curve.point(t));
        }
    }
    let across = |q: Point3| {
        let r = q - o;
        r - k * r.dot(k)
    };
    let mut turn = 0.0;
    for w in points.windows(2) {
        if let [p, q] = w {
            let (a, b) = (across(*p), across(*q));
            turn += fmath::atan2(a.cross(b).dot(k), a.dot(b));
        }
    }
    Ok(turn)
}

/// The closure of the [module](self), where the gap's `cycles` are its kinds; `None` where they
/// are not.
pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    plan: &mut Plan,
) -> Result<Option<Reach>, LocalError> {
    let body = work.body;
    let mut whole: Vec<Bound> = Vec::new();
    let mut mouths: Vec<&[Bound]> = Vec::new();
    for c in cycles {
        if whole_loop(body, c) {
            let b = *nth(c, 0)?;
            let rec = body
                .face(b.face)
                .ok_or_else(|| absent(b.face.into()))?
                .record();
            let lp = rec.loops.get(b.lp).ok_or(LocalDefect::Boundary)?;
            let alone = FaceRecord::new(rec.surface.clone(), rec.sides, vec![lp.clone()]);
            // Only a loop its face covers when run on over it (an inner loop).
            if alone.is_bounded_region() != Some(false) {
                return Ok(None);
            }
            whole.push(b);
        } else {
            mouths.push(c);
        }
    }
    let [c0, c1] = mouths[..] else {
        return Ok(None);
    };
    let (Some(m0), Some(m1)) = (mouth(body, c0)?, mouth(body, c1)?) else {
        return Ok(None);
    };
    if m0.face == m1.face || !one_surface(work, m0.face, m1.face)? {
        return Ok(None);
    }
    // The seam carried across: on one ruling of the wall, its two seam vertices on it.
    let Some(Surface::Cylinder(wall)) = body.face(m0.face).map(|f| f.surface().clone()) else {
        return Ok(None);
    };
    let point = |v: VertexId| {
        body.vertex(v)
            .map(scx_brep::Vertex::point)
            .ok_or_else(|| absent(v.into()))
    };
    let (p0, p1) = (point(m0.at)?, point(m1.at)?);
    let along = p1 - p0;
    let axis = wall.frame().z().as_vec();
    if along.cross(axis).length() > work.tol {
        return Ok(None);
    }
    // The near face's seam, on either side of its mouth: one edge, used up and back.
    let near = &body
        .face(m0.face)
        .ok_or_else(|| absent(m0.face.into()))?
        .record()
        .loops;
    let near = &near.get(m0.lp).ok_or(LocalDefect::Boundary)?.uses;
    let n = near.len();
    let first = *nth(&m0.run, 0)?;
    let last = *m0.run.last().ok_or(LocalDefect::Boundary)?;
    let (Some(before), Some(after)) = (near.get((first + n - 1) % n), near.get((last + 1) % n))
    else {
        return Ok(None);
    };
    if before.edge != after.edge || before.sense == after.sense {
        return Ok(None);
    }
    let seam = before.edge;
    let ends = body.edge(seam).ok_or_else(|| absent(seam.into()))?.ends();
    let moved = ends.map(|v| if v == m0.at { m1.at } else { v });
    if moved == ends {
        return Ok(None);
    }
    let [a, b] = moved.map(point);
    let Ok(line) = Line::through(a?, b?) else {
        return Ok(None);
    };
    let interval = Extent1d::new(0.0, 1.0).ok_or(LocalDefect::Boundary)?;
    // The patch: the deleted faces, and each whole loop's cover.
    let mut patch: Option<Extent3d> = None;
    for &g in faces {
        let b = gap_box(body, work.held, g)?;
        patch = Some(patch.map_or(b, |p| p.union(b)));
    }
    for b in &whole {
        let rec = body
            .face(b.face)
            .ok_or_else(|| absent(b.face.into()))?
            .record();
        let lp = rec.loops.get(b.lp).ok_or(LocalDefect::Boundary)?;
        let cover = loop_cover(body, work.held, &rec.surface, lp)?;
        patch = Some(patch.map_or(cover, |p| p.union(cover)));
    }
    let Some(patch) = patch else {
        return Ok(None);
    };
    // The near face's seam runs on to the far mouth's seam vertex, and the far mouth takes the
    // near one's place, run the same way round the axis as the near mouth ran (the faces'
    // frames may run round it opposite ways, so it is read off the edges).
    for b in &whole {
        plan.drops.entry(b.face).or_default().insert(b.lp);
    }
    plan.spokes.insert(seam, (Curve::Line(line), interval));
    plan.merges.insert(m0.at, m1.at);
    let far = &body
        .face(m1.face)
        .ok_or_else(|| absent(m1.face.into()))?
        .record()
        .loops;
    let far = &far.get(m1.lp).ok_or(LocalDefect::Boundary)?.uses;
    let (o, k) = (wall.frame().origin(), axis);
    let w0 = winding(body, near, &m0.run, o, k)?;
    let w1 = winding(body, far, &m1.run, o, k)?;
    // The far mouth as the near face's record runs it: as the far face's record runs it where
    // that goes round the same way as the near mouth, else reversed. A plan's loops are read the
    // way out ([`Bound`]): a face whose material lies in front of its natural normal reads them
    // reversed, so its edit is given reversed again.
    let record_same = (w0 > 0.0) == (w1 > 0.0);
    let same = record_same != out_reversed(body, m0.face)?;
    let order: Vec<usize> = if same {
        m1.run.clone()
    } else {
        m1.run.iter().rev().copied().collect()
    };
    let mut list: Vec<(Ins, Sense)> = Vec::new();
    for p in order {
        let u = far.get(p).ok_or(LocalDefect::Boundary)?;
        list.push((
            Ins::Old(u.edge),
            if same { u.sense } else { u.sense.reversed() },
        ));
        plan.kept.insert(u.edge);
    }
    plan.touched.insert(m0.face);
    let ed = plan.edits.entry((m0.face, m0.lp)).or_default();
    ed.out.extend(m0.run.iter().copied());
    ed.new.entry(first).or_default().extend(list);
    plan.fuse.push((m0.face, m1.face));
    Ok(Some(Reach::whole(patch)))
}
