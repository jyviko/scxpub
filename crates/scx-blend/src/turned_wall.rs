// Written for solidcorex. Apache-2.0.
//! A blend whose ends' planes meet before its contact line (row `PF9124`): told of, never refused.
//!
//! Where a side turns out past a picked edge's end by more than the edge runs on through, the blend ends on
//! the turned wall's plane, carried on over the edge. Off the edge that plane leans back along it: at `x` in
//! from a side turned by the angle `a` it stands `x / tan a` back from the end. A blend takes its section
//! between its two ends' planes, clipped to the part, at every size (t2 1299D). Once the planes meet within the
//! section, the contact line on that face is gone and the blend ends short of it: the volume is right, and
//! who asked for a blend between two faces is told that it reaches one of them no more
//! ([`WarningKind::BlendLostContact`]), and up to what size it does.
//!
//! Only where the part is there: the planes meet along a line, and the contact is lost to them where the
//! section takes a point of that line inside the material ([`in_material`]). Beside a face narrower than
//! that, or over a hole or a notch there, the blend ends on the part's own faces first. What the
//! part does elsewhere is not asked.

use scx_bodyq::PointClass;
use scx_brep::op::{Cx, Mm, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, Entity, FaceId};
use scx_num::budget::Budget;
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

use crate::carry_on::{Wedge, concave_edge, stopped, stops, wedge_read};
use crate::flat::Flats;
use crate::insert::Blended;
use crate::{BlendAsk, InsertError, Overflow, Plan, Size};

/// How far apart along the edge, in resolutions over the sine of the flatter one's angle with it, the ends'
/// planes are where the material between them is read: midway is off each by four.
const CLEAR_OF_BOTH: f64 = 8.0;

/// The plane a blend ends on at one end of its edge.
struct End {
    /// How far back along the edge the plane stands, for each unit in along either face.
    back: [f64; 2],
    /// The sine of the plane's angle with the edge.
    facing: f64,
    /// The wall turned out past the end that it is the plane of.
    turned: Option<FaceId>,
}

/// The end of `w`'s edge at its vertex `i`, for no other asked edge there. `None` where the blend ends on
/// no one plane face there.
fn end_of(
    body: &Brep,
    w: &Wedge,
    (i, size): (usize, f64),
    asked: &dyn Fn(EdgeId) -> bool,
    flats: &mut Flats,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<End>, InsertError> {
    let square = End {
        back: [0.0; 2],
        facing: 1.0,
        turned: None,
    };
    let Some(&v) = w.vertices.get(i) else {
        return Ok(None);
    };
    let Some(at) = body.vertex(v) else {
        return Ok(None);
    };
    let others: Vec<EdgeId> = at
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&e| e != w.edge)
        .collect();
    if others.iter().any(|&e| asked(e)) {
        return Ok(None);
    }
    if crate::side_trim::runs_on(body, w.edge, v) {
        return Ok(Some(square));
    }
    let [a, b] = others.as_slice() else {
        return Ok(None);
    };
    let past = |e: EdgeId| -> Vec<FaceId> {
        let fins = body.edge(e).into_iter().flat_map(scx_brep::Edge::fins);
        fins.map(|f| f.face)
            .filter(|f| !w.faces.contains(f))
            .collect()
    };
    let on_b = past(*b);
    let Some(wall) = past(*a).into_iter().find(|f| on_b.contains(f)) else {
        return Ok(None);
    };
    let Some(out) = flats.outward(body, wall, budget, cx)? else {
        return Ok(None);
    };
    // into the edge from this end
    let into = if i == 0 { w.along } else { w.along * -1.0 };
    let facing = out.dot(into);
    if facing.abs() <= crate::corner::FLUSH {
        return Ok(None);
    }
    // a wall whose foot runs back over the edge covers a part of it, and bounds the blend only there
    // (row PF8917): it is not past the end
    let past_end = facing > 0.0 && crate::side_trim::clear(body, w.edge, v);
    let mut turned = false;
    for &foot in &[*a, *b] {
        turned |= past_end && concave_edge(body, foot, size, budget, cx)? == Some(true);
    }
    Ok(Some(End {
        back: w.into.map(|x| -x.dot(out) / facing),
        facing: facing.abs(),
        turned: turned.then_some(wall),
    }))
}

/// Whether a wall can be turned out past an end of `e`: the edge runs on through neither smoothly nor
/// between convex edges alone.
fn may_turn(body: &Brep, e: EdgeId) -> bool {
    let ends = body.edge(e).into_iter().flat_map(scx_brep::Edge::ends);
    ends.filter_map(|v| body.vertex(v)).any(|at| {
        let v = at.id();
        let mut others = at.edges().map(scx_brep::Edge::id).filter(|&o| o != e);
        others.any(|o| !crate::side_trim::convex(body, o, v))
            && !crate::side_trim::runs_on(body, e, v)
    })
}

/// The part of its size at which a blend first takes a point of its section, whose shares of the two legs are
/// `at`: the smallest `f` whose section, `f` of the whole one, holds it.
///
/// Between its contacts a chamfer, a ball round and a conic are each one conic tangent to both faces: with
/// `x` and `y` a point's shares of the legs, `(1 - x - y)^2 = k x y`, where `k` is 0 for the chord,
/// `2 (1 - cos)` of the angle between the faces for the circle and `(2 rho / (1 - rho))^2` for a conic.
/// `f` of it passes `at` where `f = x + y + sqrt(k x y)`. `None` for a point off both faces of a section of
/// another kind, whose curve is not read; on a face every section reaches as far as its contact.
fn first_taken(section: Section, cosine: f64, at: [f64; 2]) -> Option<f64> {
    let [x, y] = at.map(|v| v.max(0.0));
    let k = match section {
        _ if x * y == 0.0 => 0.0,
        Section::Chord => 0.0,
        Section::Circle => 2.0 * (1.0 - cosine),
        Section::Conic(rho) => {
            let r = 2.0 * rho.get() / (1.0 - rho.get());
            r * r
        }
        _ => return None,
    };
    Some(x + y + (k * x * y).sqrt())
}

/// Where the line `back . x = room` crosses the triangle of the section's corner and its two `legs`: the
/// places, in along either face, at which the band between the two ends' planes has no length left. `None`
/// where the whole triangle leaves it some.
fn gone(back: [f64; 2], legs: [f64; 2], room: f64) -> Option<[[f64; 2]; 2]> {
    let [ga, gb] = [back[0] * legs[0], back[1] * legs[1]];
    let along_a = (ga >= room).then(|| [legs[0] * room / ga, 0.0]);
    let along_b = (gb >= room).then(|| [0.0, legs[1] * room / gb]);
    let across = || {
        let t = ((ga - room) / (ga - gb)).clamp(0.0, 1.0);
        [legs[0] * (1.0 - t), legs[1] * t]
    };
    match (along_a, along_b) {
        (Some(a), Some(b)) => Some([a, b]),
        (Some(a), None) => Some([a, across()]),
        (None, Some(b)) => Some([across(), b]),
        (None, None) => None,
    }
}

/// The stretches of the segment `ends` inside the part's material, longer than its resolution, each by its
/// two ends' shares of the way: between the places the segment meets the part's faces, the part is one
/// thing, read at the middle. A stretch along a face is on the part's skin and is none. `None` where a face or a middle
/// is not read.
fn in_material(
    body: &Brep,
    ends: [Point3; 2],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<[f64; 2]>>, InsertError> {
    let [from, to] = ends;
    let long = (to - from).length();
    let tol = body.resolution().approx().mm();
    if long <= tol {
        return Ok(Some(Vec::new()));
    }
    let mut cuts = vec![long];
    for f in body.faces() {
        let hits = scx_bodyq::face_line_hits(body, f.id(), from, to - from, budget, cx.stop);
        match hits {
            Ok(hits) => cuts.extend(hits.iter().map(|h| h.t).filter(|t| *t > 0.0 && *t < long)),
            Err(e) if stops(e.kind()) => return Err(stopped(e.kind(), cx)),
            Err(_) => return Ok(None),
        }
    }
    cuts.sort_by(f64::total_cmp);
    let mut held = Vec::new();
    let mut a = 0.0;
    // (a cut within the resolution of the one before is the same cut)
    for b in cuts {
        if b - a <= tol {
            continue;
        }
        let part = [a / long, b / long];
        a = b;
        let middle = from + (to - from) * (0.5 * (part[0] + part[1]));
        let proofs = cx.settings.proofs;
        match scx_bodyq::classify_point_under(body, middle, proofs, budget, cx.stop) {
            Ok(PointClass::In(r)) if body.region(r).is_some_and(scx_brep::Region::is_solid) => {
                held.push(part);
            }
            Ok(_) => {}
            Err(e) if stops(e.kind()) => return Err(stopped(e.kind(), cx)),
            Err(_) => return Ok(None),
        }
    }
    Ok(Some(held))
}

/// `made`, the blend of `asks` on `body`, told of each contact line its ends' planes meet before (the module
/// docs). The work is charged to what `spent`, the blend's own, left of the operation's budget, and is
/// in the report. A budget that ends in the read takes nothing from the blend, and is told of.
///
/// # Errors
///
/// [`InsertError::Stopped`].
// perf: PF9124: on every edge asked: whether the edges at its ends are convex. Only where one is not: the
// edge's faces and its ends' (a NURBS one proved flat); one line against the body's faces, and a point in it for
// each stretch between them, only where the ends' planes meet within the section
pub(crate) fn noted(
    body: &Brep,
    asks: &[BlendAsk],
    mut made: Blended,
    spent: u64,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let mut budget = cx.budget();
    budget.record(spent);
    let asked = |e: EdgeId| asks.iter().any(|a| a.edges.contains(&e));
    let mut flats = Flats::default();
    let mut found = Vec::new();
    for (ask, &e) in asks
        .iter()
        .flat_map(|a| a.edges.iter().map(move |e| (a, e)))
    {
        let lost = match lost_contact(body, (ask, e), &asked, &mut flats, &mut budget, cx) {
            Ok(Some(lost)) => lost,
            Ok(None) => continue,
            Err(InsertError::Exhausted(_)) => {
                let Some(fin) = body.edge(e).and_then(|e| e.fins().next()) else {
                    continue;
                };
                (fin.face, None)
            }
            Err(stopped) => return Err(stopped),
        };
        found.push(Warning {
            entity: Entity::Edge(e),
            kind: WarningKind::BlendLostContact {
                face: lost.0,
                up_to: lost.1.map(Mm::new),
            },
        });
    }
    let work = budget.used().saturating_sub(spent);
    cx.scratch.note_charged(work);
    let report = &mut made.done.report;
    report.work += work;
    if !found.is_empty() {
        report.warnings.extend(found);
        report.warnings.sort();
        report.warnings.dedup();
    }
    Ok(made)
}

/// A blend between two planes whose two ends are planes, one or both a wall's turned out.
struct Between {
    /// The edge and its faces.
    w: Wedge,
    /// How far in along either face the section reaches.
    legs: [f64; 2],
    /// The cosine of the angle between the faces.
    cosine: f64,
    /// Its ends, at the edge's start and its end.
    ends: [End; 2],
    /// How far the two planes close on each other along the edge, for each unit in along either face.
    back: [f64; 2],
}

/// The blend of `edge` by `ask` between its ends' planes. `None` for an edge not between two planes, a
/// concave one, a size by a law, another asked edge at an end, or ends neither of which is on a wall turned out.
///
/// # Errors
///
/// A spent budget, a stop, or a bend not read.
fn between(
    body: &Brep,
    (ask, edge): (&BlendAsk, EdgeId),
    asked: &dyn Fn(EdgeId) -> bool,
    flats: &mut Flats,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Between>, InsertError> {
    if matches!(ask.size, Size::Law(_)) || !may_turn(body, edge) {
        return Ok(None);
    }
    let size = ask.size.scale().mm();
    // (a NURBS face proved a plane is read on it, as the ends are)
    let read = wedge_read(
        body,
        edge,
        size,
        |f, b| flats.outward(body, f, b, cx),
        budget,
        cx,
    )?;
    let Some(w) = read.filter(|w| !w.concave) else {
        return Ok(None);
    };
    let cosine = w.into[0].dot(w.into[1]);
    let angle = fmath::acos(cosine.clamp(-1.0, 1.0));
    let legs = match &ask.size {
        Size::Radius(r) => [r.mm() / fmath::tan(0.5 * angle); 2],
        size => match size.setbacks(edge, w.faces, angle) {
            Ok(Some(b)) => b,
            _ => return Ok(None),
        },
    };
    if !legs.iter().all(|l| l.is_finite() && *l > 0.0) {
        return Ok(None);
    }
    let ends = [
        end_of(body, &w, (0, size), asked, flats, budget, cx)?,
        end_of(body, &w, (1, size), asked, flats, budget, cx)?,
    ];
    let [Some(near), Some(far)] = ends else {
        return Ok(None);
    };
    if near.turned.is_none() && far.turned.is_none() {
        return Ok(None);
    }
    let back = [near.back[0] + far.back[0], near.back[1] + far.back[1]];
    Ok(Some(Between {
        w,
        legs,
        cosine,
        ends: [near, far],
        back,
    }))
}

/// The end of the first blend of `plan` whose two ends' planes meet before its contact line on a face: that
/// line has no length on the face, so no loop of rails closes the blend's own, and a rail run out to the one end's plane is
/// past the other's (row `PF9282`). The crease trim takes the region between the two planes from the body
/// as it stands ([`crate::crease`]). `None` where every contact line is left some length, and in a plan the trim
/// does not cut.
///
/// # Errors
///
/// A spent budget, a stop, or a bend not read.
// perf: PF9282: [`between`] for every edge of a plan that comes here
pub(crate) fn ends_meet(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Overflow>, InsertError> {
    let asked = |e: EdgeId| asks.iter().any(|a| a.edges.contains(&e));
    let mut flats = Flats::default();
    for (chain, planned) in plan.chains().iter().enumerate() {
        let ([link], Some(ask)) = (planned.chain().links(), asks.get(planned.ask())) else {
            continue;
        };
        // (the crease trim takes no conic)
        if !matches!(ask.section, Section::Chord | Section::Circle) {
            continue;
        }
        let e = link.sole();
        let Some(b) = between(body, (ask, e), &asked, &mut flats, budget, cx)? else {
            continue;
        };
        let room = (b.w.end - b.w.start).length() - body.resolution().zone().mm();
        if gone(b.back, b.legs, room).is_none() {
            continue;
        }
        let mut ends = b.w.vertices.into_iter().zip(&b.ends);
        let turned = ends.find_map(|(v, end)| Some((v, end.turned?)));
        if let Some((vertex, face)) = turned
            && crate::crease::crease_shaped(body, plan, cx.doc.resolution().approx().mm())
        {
            return Ok(Some(Overflow::End {
                chain,
                vertex,
                face,
                met: None,
            }));
        }
    }
    Ok(None)
}

/// The face whose contact line the blend of `edge` by `ask` loses where its ends' planes meet, and the size up to
/// which it has one, `None` where that is not read. `None` for no such face: an edge between two planes,
/// of a fixed size, with no other asked edge at its ends, one of which is on a wall turned out.
///
/// # Errors
///
/// A spent budget, a stop, or a bend not read.
fn lost_contact(
    body: &Brep,
    (ask, edge): (&BlendAsk, EdgeId),
    asked: &dyn Fn(EdgeId) -> bool,
    flats: &mut Flats,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(FaceId, Option<f64>)>, InsertError> {
    let Some(b) = between(body, (ask, edge), asked, flats, budget, cx)? else {
        return Ok(None);
    };
    let size = ask.size.scale().mm();
    let Between {
        w,
        legs,
        cosine,
        ends: [near, far],
        back,
    } = b;
    // the two planes meet along a line; where it runs in the part, within the section, the blend ends
    // there (a contact no longer than the zone is none)
    let long = (w.end - w.start).length();
    let room = long - body.resolution().zone().mm();
    let apart = CLEAR_OF_BOTH * body.resolution().approx().mm() / near.facing.min(far.facing);
    if long <= apart || gone(back, legs, room).is_none() {
        return Ok(None);
    }
    // the line lies in the ends' own planes, on the part's skin where a wall of its stands in one: the
    // material is read midway between the planes, where they are only so far apart that the place is off
    // both by more than the resolution. Over twice the section: at a size just past the first loss
    // the line is only grazed
    let Some([from, to]) = gone(back, legs.map(|l| 2.0 * l), long - apart) else {
        return Ok(None);
    };
    let place = |[a, b]: [f64; 2]| {
        let off = a * near.back[0] + b * near.back[1] + 0.5 * apart;
        w.start + w.along * off + w.into[0] * a + w.into[1] * b
    };
    let [f0, f1] = w.faces;
    let face = if back[1] * legs[1] > back[0] * legs[0] {
        f1
    } else {
        f0
    };
    let Some(held) = in_material(body, [from, to].map(place), budget, cx)? else {
        return Ok(Some((face, None)));
    };
    // what it takes over a stretch dips between its ends or is level, so the first loss is at one
    let mut first = f64::INFINITY;
    for t in held.into_iter().flatten() {
        let share = |a: f64, b: f64, leg: f64| (a * (1.0 - t) + b * t) / leg;
        let at = [
            share(from[0], to[0], legs[0]),
            share(from[1], to[1], legs[1]),
        ];
        match first_taken(ask.section, cosine, at) {
            Some(f) => first = first.min(f),
            // (a section not read, reaching no farther than its chord: not known, unless past that)
            None if at[0] + at[1] < 1.0 => return Ok(Some((face, None))),
            None => {}
        }
    }
    // (from there out to where they meet: a section takes twice a point at twice the size)
    let meets = first * long / (long - apart);
    Ok((meets * room < long).then_some((face, Some(meets * size))))
}
