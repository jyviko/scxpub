// Written for solidcorex. Apache-2.0.
//! Which holes bound one flat face together (the pin's `cad_geom::flat_loop::holed_outlines`,
//! solidcore #37306): an outline and the loops straight inside it in its plane, a missing flat
//! face with holes. A loop inside a hole of that face is the outline of a face of its own (a pin
//! standing in a bore).
//!
//! The pin decides it on polygons sampled from the curves; here each outline is a face of the
//! loop's own edges on its own plane, and a point of the other loop is placed against that face
//! by the pcurves' enclosures ([`scx_brep::FaceRecord::contains_uv`]). Loops that bound faces
//! do not cross, so one point the enclosures decide says which way the whole loop lies.

use scx_brep::{Brep, Document, Draft, EdgeUse, FaceRecord, LoopRecord, ShellId, UseGeom, UvSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use super::{Fail, PatchCause, Run, defect, off_plane, plane_of, sides_of};
use crate::error::RepairError;

/// The points tried along each side of a loop, until one is clear of the other loop.
const TRIES: u32 = 4;

/// One hole to fill: a loop, and the loops inside it that bound the same flat face.
pub(super) struct Ring {
    pub outline: Vec<Run>,
    /// Each run as the face uses it: the other way round from the outline.
    pub holes: Vec<Vec<Run>>,
}

impl Ring {
    pub const fn alone(outline: Vec<Run>) -> Self {
        Self {
            outline,
            holes: Vec::new(),
        }
    }

    /// Every run, the outline's first.
    pub fn runs(&self) -> impl Iterator<Item = &Run> {
        self.outline.iter().chain(self.holes.iter().flatten())
    }
}

type Sides<'a> = Vec<(&'a Curve, Extent1d, Sense)>;

/// A loop on a plane of its own.
struct Flat<'a> {
    /// Its place in the loops given.
    item: usize,
    sides: Sides<'a>,
    /// Its plane, `z` such that the loop runs counter-clockwise.
    frame: Frame,
    /// The face the loop bounds alone, made when first asked.
    face: Option<FaceRecord>,
}

/// `loops` with each flat loop's holes joined to it, at the outline's place in the list.
pub(super) fn grouped(
    body: &Brep,
    loops: Vec<Result<Vec<Run>, PatchCause>>,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Result<Ring, PatchCause>>, RepairError> {
    let alone =
        |l: Vec<Result<Vec<Run>, PatchCause>>| l.into_iter().map(|l| l.map(Ring::alone)).collect();
    if loops.len() < 2 {
        return Ok(alone(loops));
    }
    let zone = doc.resolution().zone().mm();
    let mut flats: Vec<Flat<'_>> = Vec::new();
    for (item, l) in loops.iter().enumerate() {
        let Ok(runs) = l else { continue };
        let sides = sides_of(body, runs).map_err(raised)?;
        if let Some(frame) = plane_of(&sides, zone) {
            flats.push(Flat {
                item,
                sides,
                frame,
                face: None,
            });
        }
    }
    // The loops round each loop, by their place in `flats`.
    let mut around: Vec<Vec<usize>> = vec![Vec::new(); flats.len()];
    for outer in 0..flats.len() {
        for (inner, round) in around.iter_mut().enumerate() {
            budget
                .charge(1)
                .map_err(|_| RepairError::Exhausted { item: 0, work: 0 })?;
            if inner != outer
                && inside(body, &loops, &mut flats, [inner, outer], doc, budget, stop)
                    .map_err(raised)?
            {
                round.push(outer);
            }
        }
    }
    // A loop with an odd count round it is a hole of the innermost of them: the one with one
    // fewer round it.
    let mut holes_of: Vec<Vec<(usize, bool)>> = loops.iter().map(|_| Vec::new()).collect();
    let mut taken = vec![false; loops.len()];
    for (hole, round) in flats.iter().zip(&around) {
        if round.len() % 2 == 0 {
            continue;
        }
        let outline = round
            .iter()
            .find(|&&j| around.get(j).is_some_and(|r| r.len() + 1 == round.len()))
            .and_then(|&j| flats.get(j));
        if let Some(outline) = outline
            && let Some(list) = holes_of.get_mut(outline.item)
            && let Some(t) = taken.get_mut(hole.item)
        {
            *t = true;
            list.push((
                hole.item,
                Vec3::from(hole.frame.z()).dot(outline.frame.z().into()) > 0.0,
            ));
        }
    }
    if !taken.contains(&true) {
        return Ok(alone(loops));
    }
    let turned = |&(item, same): &(usize, bool)| {
        let runs = loops.get(item).and_then(|l| l.as_ref().ok())?;
        Some(if same { reversed(runs) } else { runs.clone() })
    };
    Ok(loops
        .iter()
        .zip(&holes_of)
        .zip(&taken)
        .filter(|&(_, &t)| !t)
        .map(|((l, holes), _)| {
            l.clone().map(|outline| Ring {
                outline,
                holes: holes.iter().filter_map(turned).collect(),
            })
        })
        .collect())
}

fn raised(f: Fail) -> RepairError {
    match f {
        Fail::Error(e) => e,
        Fail::Item(c) => RepairError::Cause(crate::error::RepairCause::Patch(c)),
    }
}

/// The loop run the other way.
fn reversed(runs: &[Run]) -> Vec<Run> {
    runs.iter()
        .rev()
        .map(|r| Run {
            edge: r.edge,
            sense: r.sense.reversed(),
            start: r.end,
            end: r.start,
        })
        .collect()
}

/// Whether the loop `inner` lies in the plane of `outer` and inside it. A loop the enclosures
/// cannot place at any point tried is not inside: it is then filled alone.
fn inside(
    body: &Brep,
    loops: &[Result<Vec<Run>, PatchCause>],
    flats: &mut [Flat<'_>],
    [inner, outer]: [usize; 2],
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Fail> {
    let (Some(i), Some(o)) = (flats.get(inner), flats.get(outer)) else {
        return Ok(false);
    };
    let zone = doc.resolution().zone().mm();
    let (at, z): (Point3, Vec3) = (o.frame.origin(), o.frame.z().into());
    let flat = i
        .sides
        .iter()
        .all(|(c, over, _)| off_plane(c, *over, at, z).is_some_and(|d| d <= zone));
    if !flat {
        return Ok(false);
    }
    let points: Vec<Point2> = (0..TRIES)
        .flat_map(|k| i.sides.iter().map(move |s| (k, s)))
        .map(|(k, (c, over, _))| {
            let f = f64::from(k) / f64::from(TRIES);
            let p = o
                .frame
                .to_local(c.point(over.min() + (over.max() - over.min()) * f));
            Point2::new(p.x, p.y)
        })
        .collect();
    let Some(o) = flats.get_mut(outer) else {
        return Ok(false);
    };
    if o.face.is_none() {
        let Some(Ok(runs)) = loops.get(o.item) else {
            return Ok(false);
        };
        o.face = Some(face_of(body, runs, o.frame, doc, budget, stop)?);
    }
    let Some(face) = &o.face else {
        return Ok(false);
    };
    Ok(points
        .into_iter()
        .find_map(|p| match face.contains_uv(p) {
            Some(UvSide::Inside) => Some(true),
            Some(UvSide::Outside) => Some(false),
            _ => None,
        })
        .unwrap_or(false))
}

/// The plane face `runs` bound alone, in a draft of its own.
fn face_of(
    body: &Brep,
    runs: &[Run],
    frame: Frame,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FaceRecord, Fail> {
    let mut t: Draft = body.edit();
    let first = runs.first().ok_or_else(defect)?;
    let around = body
        .edge(first.edge)
        .and_then(|e| e.fins().next())
        .ok_or_else(defect)?
        .face;
    let sides = body.face(around).ok_or_else(defect)?.record().sides;
    let face = t
        .add_face(FaceRecord::new(
            Surface::Plane(Plane::new(frame)),
            sides,
            vec![uses(runs)],
        ))
        .map_err(|_| defect())?;
    let edges: Vec<_> = runs.iter().map(|r| r.edge).collect();
    t.write_pcurves_projecting(face, &doc, doc.resolution().zone(), budget, stop)
        .map_err(|cause| super::pcurve_fail(stop, &edges, cause))?;
    Ok(t.face(face).ok_or_else(defect)?.record().clone())
}

/// `runs` as a loop, each pcurve a placeholder the writer replaces.
pub(super) fn uses(runs: &[Run]) -> LoopRecord {
    LoopRecord::new(
        runs.iter()
            .map(|r| EdgeUse::new(r.edge, r.sense, UseGeom::Point(Point2::new(0.0, 0.0))))
            .collect(),
    )
}

/// The shells round each of `holes` made one with the outline's `into`: the face joins them.
pub(super) fn join_shells(t: &mut Draft, holes: &[Vec<Run>], into: ShellId) -> Result<(), Fail> {
    for run in holes.iter().filter_map(|h| h.first()) {
        // As the draft has it: a shell an earlier face joined is gone.
        let face = t
            .edge(run.edge)
            .and_then(|e| e.fins().next())
            .ok_or_else(defect)?
            .face;
        let [gone, other] = t.face(face).ok_or_else(defect)?.record().sides;
        // An open edge's face has one shell on both sides.
        if gone == into || gone != other {
            continue;
        }
        let faces: Vec<_> = t
            .faces()
            .filter(|f| f.record().sides.contains(&gone))
            .map(scx_brep::Face::id)
            .collect();
        for f in faces {
            let sides = &mut t.face_mut(f).ok_or_else(defect)?.sides;
            *sides = sides.map(|s| if s == gone { into } else { s });
        }
        let rec = t.remove_shell(gone).ok_or_else(defect)?;
        let keep = t.shell_mut(into).ok_or_else(defect)?;
        keep.wires.extend(rec.wires);
        keep.lone_vertices.extend(rec.lone_vertices);
    }
    Ok(())
}
