// Written for solidcorex. Apache-2.0.
//! The one picked edge of a flat top that its own blend takes whole (row `PF8550`).
//!
//! **The case.** Two bites whose circles cross a little inside a disc's rim leave a sliver of the
//! disc between them, a second body. Its top `F` has three edges, the rim and the two bites', and
//! where the rim is rounded wider than the sliver is deep, the ball's rail on `F` lies past the
//! corner where the bites meet. All of `F` goes; the walls stay where they are and meet the round,
//! and each other in the edge they had, now shorter. The insert has no rail to put on `F` and
//! the crease trim no plane to end on ([`crate::RollWhy`]), and the pin refuses it (`TooLarge`).
//!
//! **Decided** ([`find`]) before anything is built, from closed forms. `F` is a plane face of one
//! loop of lines and circles, one of them (a line, or an arc of less than a turn) picked at a
//! constant size, no other edge at its corners picked; a line has a curved face at one of its ends
//! at least (between plane ends the crease trim, [`crate::crease`], answers). A curved face at an
//! end is a bite's, hollow and at a corner: a bulging one carried on past its corner runs through the part, and
//! where the blend ends there is the run-out's to say ([`crate::runout`]). No wall at an end of the
//! picked edge turns out past it (row `PF9226`): `F` would lie partly beyond the edge's end, where the
//! blend stops, and taking all of it would run the blend on along the part. Every wall
//! round `F` stands square on it, a plane or a cylinder along its normal, and at every corner of
//! `F` one edge runs down into the part, further than the blend reaches. The material under `F`
//! is then the column on `F`, and as deep as the blend goes it is joined to nothing beside it:
//! each wall is bounded there by `F`'s edges and those drops alone ([`Column::stands_alone`]), so
//! no tab, hole or notch opens it. A plate the column stands on lies deeper. `F` is
//! used up where each of its edges lies nearer the picked one than the blend's foot does, by
//! more than the tolerance: the greatest distance over a line or a circle is at an end or where
//! it turns ([`Lone::nearest_axis`], [`Lone::turning`]).
//!
//! **Built** ([`build`]). The solid between the blend and its edge, run on past all of `F`, meets
//! the part in the column's piece, and may meet others beyond the walls (the neck of the disc
//! behind the sliver). The piece that holds `F` is taken away, so nothing else is touched. The
//! other picks are then blended on what is left, which holds their edges as they were.
//!
//! **Left as it was:** a blend wide enough to pass right over a bite that another pick ends on.
//! That is one blend over the bite, not one on each side of it.
//!
//! A corner whose three edges are all picked is another case: there the walls close to a sharp
//! corner and it is their edges that are rounded.

use std::collections::BTreeSet;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done, marked};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, Operand, Origin, RegionId, VertexId};
use scx_curve::Curve;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::crease::{CreaseError, Lone, Nets};
use crate::groove_tip::carried;
use crate::insert::reported;
use crate::keep_features::{carry_made, operand_origins};
use crate::past_opening::faces_at;
use crate::{
    BlendAsk, BlendOptions, Blended, CornerChoice, InsertError, MadeBlend, MadeFace, Size,
    TurnChoice,
};

/// A flat top its one picked edge's blend takes whole.
pub(crate) struct UsedUp {
    ask: usize,
    edge: EdgeId,
    top: FaceId,
    blend: Lone,
    /// Where the blend's solid begins and ends along the edge, past all of the top.
    span: [f64; 2],
    /// What finding it charged.
    work: u64,
}

/// The first of the picks whose blend takes its flat top whole (module docs).
///
/// # Errors
///
/// A spent budget or a stop, or a reading of the edge that fails.
pub(crate) fn find(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<UsedUp>, InsertError> {
    // a turn's or a corner's style is asked of corners this route leaves none of
    if !(opts.setbacks.is_empty()
        && opts.edge_turns.is_empty()
        && opts.corner_at.is_empty()
        && opts.turn == TurnChoice::default()
        && opts.corner == CornerChoice::default())
    {
        return Ok(None);
    }
    let picked: BTreeSet<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let tol = cx.doc.resolution().approx().mm();
    let mut budget = cx.budget();
    let mut found = None;
    // perf: PF8550: the topology round each picked edge and the kinds of the faces there; the
    // section is read only where a flat top with square walls ends at a curved one
    'picks: for (i, ask) in asks.iter().enumerate() {
        let constant = matches!(
            ask.size,
            Size::Radius(_) | Size::Chamfer(_) | Size::ChordWidth(_)
        );
        if !constant || !matches!(ask.section, Section::Circle | Section::Chord) {
            continue;
        }
        for &edge in &ask.edges {
            let Some(e) = body.edge(edge) else { continue };
            for top in e.fins().map(|f| f.face) {
                let Some(col) = Column::on(body, top, edge, &picked, tol) else {
                    continue;
                };
                let nets = Nets::default();
                let Some(blend) = Lone::read(body, (i, ask), edge, &nets, &mut budget, cx)? else {
                    continue;
                };
                if let Some(span) = col.used_up(body, &blend, tol)
                    && !col.passed_over(body, &blend, edge, &picked, tol)
                {
                    found = Some(UsedUp {
                        ask: i,
                        edge,
                        top,
                        blend,
                        span,
                        work: 0,
                    });
                    break 'picks;
                }
            }
        }
    }
    // with nothing found no report carries what was read
    match &mut found {
        Some(f) => {
            f.work = budget.used();
            cx.scratch.note_charged(f.work);
        }
        None => cx.scratch.note_unreported(budget.used()),
    }
    Ok(found)
}

/// A flat top with square walls all round.
struct Column {
    top: FaceId,
    /// The picked edge's other face.
    wall: FaceId,
    /// The top's edges but the picked one.
    others: Vec<EdgeId>,
    /// How far down the shortest edge at the top's corners runs.
    deep: f64,
    /// The faces round the top, the picked edge's among them.
    walls: BTreeSet<FaceId>,
    /// The top's edges and the edges down from its corners.
    frame: BTreeSet<EdgeId>,
    /// A point of the top, and the unit normal from it into the part.
    under: (Point3, Vec3),
}

impl Column {
    /// The column under `top`, whose edge `edge` is picked (module docs, without the size).
    fn on(
        body: &Brep,
        top: FaceId,
        edge: EdgeId,
        picked: &BTreeSet<EdgeId>,
        tol: f64,
    ) -> Option<Self> {
        let face = body.face(top)?;
        let Surface::Plane(plane) = face.surface() else {
            return None;
        };
        let n = plane.frame().z().as_vec();
        let mut loops = face.loops();
        let around: Vec<EdgeId> = loops.next()?.uses().map(|u| u.edge().id()).collect();
        if loops.next().is_some() || around.len() < 2 {
            return None;
        }
        let others: Vec<EdgeId> = around.iter().copied().filter(|e| *e != edge).collect();
        if others.len() + 1 != around.len() || others.iter().any(|e| picked.contains(e)) {
            return None;
        }
        let ends = {
            let e = body.edge(edge)?;
            [e.start().id(), e.end().id()]
        };
        let mut wall = None;
        let mut walls: BTreeSet<FaceId> = BTreeSet::new();
        let mut frame: BTreeSet<EdgeId> = around.iter().copied().collect();
        // between the plane ends of a straight edge the crease trim answers
        let mut curved = matches!(
            body.edge(edge)?.shape(),
            EdgeShape::Curve {
                curve: Curve::Circle(_),
                ..
            }
        );
        let mut corners: BTreeSet<VertexId> = BTreeSet::new();
        for &a in &around {
            let e = body.edge(a)?;
            let mut beside = e.fins().map(|f| f.face).filter(|f| *f != top);
            let (Some(side), None) = (beside.next(), beside.next()) else {
                return None;
            };
            let square = match body.face(side)?.surface() {
                Surface::Plane(p) => along(p.frame().z().as_vec().cross(n).length(), 1.0),
                Surface::Cylinder(c) => along(c.frame().z().as_vec().dot(n).abs(), 1.0),
                _ => false,
            };
            if !square {
                return None;
            }
            walls.insert(side);
            let at = [e.start().id(), e.end().id()];
            if a == edge {
                wall = Some(side);
            } else if let Some(v) = at.iter().find(|v| ends.contains(v)) {
                let p = body.vertex(*v)?.point();
                let away = crate::cliff::outward_at(body, side, p)?;
                // the edge ends at a corner here: where the side turns out past the edge's end, some
                // of the top lies beyond it, where the blend does not go (row PF9226), and
                // where it runs on smoothly from the picked wall there is no corner
                let back = crate::runout::leaving(body, edge, *v)?;
                if !under(away.dot(back), -crate::crease::SMOOTH) {
                    return None;
                }
                if let Surface::Cylinder(c) = body.face(side)?.surface() {
                    if !under(away.dot(p - c.frame().origin()), 0.0) {
                        return None;
                    }
                    curved = true;
                }
            }
            corners.extend(at);
        }
        if !curved {
            return None;
        }
        // the one edge down at each corner, all to the one side of the top the part is on
        let mut deep = f64::INFINITY;
        let mut down: Option<f64> = None;
        for v in corners {
            let vertex = body.vertex(v)?;
            let mut away = vertex.edges().filter(|e| !around.contains(&e.id()));
            let (Some(e), None) = (away.next(), away.next()) else {
                return None;
            };
            if picked.contains(&e.id())
                || !matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                )
            {
                return None;
            }
            let (a, b) = (e.start().point(), e.end().point());
            let run = if e.start().id() == v { b - a } else { a - b };
            let fall = run.dot(n);
            if !under(tol, fall.abs()) || down.is_some_and(|d| d * fall < 0.0) {
                return None;
            }
            // between two of the walls and no other face
            let (mut beside, mut sides) = (e.fins().map(|f| f.face), 0);
            if !beside.all(|f| {
                sides += 1;
                walls.contains(&f)
            }) || sides != 2
            {
                return None;
            }
            frame.insert(e.id());
            down = Some(fall);
            deep = deep.min(fall.abs());
        }
        // the part is under the top, not over it
        let out = if face.shell(scx_brep::FaceSide::Front).region().is_solid() {
            -1.0
        } else {
            1.0
        };
        let down = down?;
        (down * out < 0.0).then_some(Self {
            top,
            wall: wall?,
            others,
            deep,
            walls,
            frame,
            under: (plane.frame().origin(), n * down.signum()),
        })
    }

    /// Whether every wall is whole down to `foot` below the top: no edge of it but the frame's
    /// comes that near the top. The column is then joined to nothing beside it down to there.
    fn stands_alone(&self, body: &Brep, foot: f64) -> bool {
        self.walls.iter().all(|&w| {
            body.face(w).is_some_and(|f| {
                f.loops()
                    .flat_map(scx_brep::Loop::uses)
                    .map(scx_brep::Use::edge)
                    .filter(|e| !self.frame.contains(&e.id()))
                    .all(|e| self.nearest(&e).is_some_and(|d| under(foot, d)))
            })
        })
    }

    /// How far below the top the edge `e` begins, or less: a circle is read whole, a curve that
    /// is neither a line nor a circle by its box. `None` where that has none.
    fn nearest(&self, e: &scx_brep::Edge<'_>) -> Option<f64> {
        let (at, n) = self.under;
        let below = |p: Point3| (p - at).dot(n);
        Some(match e.shape() {
            EdgeShape::Collapsed
            | EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } => below(e.start().point()).min(below(e.end().point())),
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => {
                let tilt = c.frame().z().as_vec().cross(n).length();
                below(c.frame().origin()) - c.radius().mm() * tilt
            }
            EdgeShape::Curve { .. } => {
                let over = e.bounding_box()?;
                let half = (over.max() - over.min()) * 0.5;
                let mid = over.min() + half;
                below(mid) - half.x * n.x.abs() - half.y * n.y.abs() - half.z * n.z.abs()
            }
        })
    }

    /// Where the blend's solid runs from and to along the edge where the blend takes the top
    /// whole, `None` where it does not.
    fn used_up(&self, body: &Brep, blend: &Lone, tol: f64) -> Option<[f64; 2]> {
        let low = blend.foot(self.wall)? + tol;
        if !under(low, self.deep) || !self.stands_alone(body, low) {
            return None;
        }
        let foot = blend.foot(self.top)?;
        let run = blend.run(body)?;
        let [mut from, mut to] = [0.0_f64, run];
        for &o in &self.others {
            for p in extremes(body, self.top, o, blend)? {
                let at = blend.place(self.top, p)?;
                if !under(at.in_mm + tol, foot) {
                    return None;
                }
                from = from.min(at.along);
                to = to.max(at.along);
            }
        }
        // past the top by a tenth of its own length each way: the solid's ends then cross no
        // corner of it, and what it meets beyond the walls is not taken
        let past = 0.1 * (to - from);
        let span = [from - past, to + past];
        (!blend.is_turned() || span[1] - span[0] < std::f64::consts::PI).then_some(span)
    }
}

impl Column {
    /// Whether the blend passes over a bite beside the top that another pick ends on: its foot
    /// lies further in than the bite's wall reaches. The two picks are then one blend over the
    /// bite as if it were cut after it ([`crate::past_opening`]), not two each up to its wall.
    fn passed_over(
        &self,
        body: &Brep,
        blend: &Lone,
        edge: EdgeId,
        picked: &BTreeSet<EdgeId>,
        tol: f64,
    ) -> bool {
        let (Some(foot), Some(over)) = (blend.foot(self.top), body.bounding_box()) else {
            return false;
        };
        let beside = |e: EdgeId| -> BTreeSet<FaceId> {
            body.edge(e)
                .into_iter()
                .flat_map(scx_brep::Edge::ends)
                .flat_map(|v| faces_at(body, v))
                .collect()
        };
        let ends: Vec<FaceId> = picked
            .iter()
            .filter(|e| **e != edge)
            .flat_map(|e| beside(*e))
            .collect();
        beside(edge).into_iter().any(|side| {
            let Some(wall) = body.face(side).map(scx_brep::Face::surface) else {
                return false;
            };
            let Surface::Cylinder(c) = wall else {
                return false;
            };
            side != self.wall
                && blend
                    .turning(self.top, c.frame().origin(), c.radius().mm())
                    .into_iter()
                    .filter_map(|p| blend.place(self.top, p))
                    .all(|at| at.in_mm + tol < foot)
                && ends.iter().any(|f| {
                    body.face(*f).is_some_and(|f| {
                        scx_surface::same_surface(f.surface(), wall, &over, body.resolution())
                    })
                })
        })
    }
}

/// Whether `x` is less than `y`: a length that is no number is under nothing.
fn under(x: f64, y: f64) -> bool {
    x < y
}

/// Whether `x` is `y` to within the rounding of a unit vector's product.
fn along(x: f64, y: f64) -> bool {
    (x - y).abs() <= 1e-12
}

/// The points of the edge `e` of the plane face `top` among which its places along and across
/// `blend` are least and greatest; `None` for a curve that is neither a line nor a circle.
fn extremes(body: &Brep, top: FaceId, e: EdgeId, blend: &Lone) -> Option<Vec<Point3>> {
    let edge = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let mut at = vec![edge.start().point(), edge.end().point()];
    match curve {
        Curve::Line(_) => at.extend(
            at.first()
                .zip(at.last())
                .and_then(|(a, b)| blend.nearest_axis(*a, *b)),
        ),
        Curve::Circle(c) => {
            let b = c.radius().mm();
            let o: Point3 = c.frame().origin();
            let on = |p: &Point3| {
                let v: Vec3 = *p - o;
                let (x, y) = (
                    c.frame().x().as_vec().dot(v),
                    c.frame().y().as_vec().dot(v) * c.sense().sign(),
                );
                let turn = scx_num::fmath::atan2(y, x) - interval.min();
                interval.min() + turn.rem_euclid(std::f64::consts::TAU) <= interval.max()
            };
            at.extend(blend.turning(top, o, b).into_iter().filter(on));
        }
        _ => return None,
    }
    Some(at)
}

/// `body` with the blend `found` built and then the other picks blended by `rest` (module docs).
///
/// # Errors
///
/// [`InsertError::FaceUsedUp`], naming the edge, where a step does not finish; the other picks'
/// own refusal.
pub(crate) fn build(
    body: &Brep,
    asks: &[BlendAsk],
    found: &UsedUp,
    cx: &mut Cx<'_>,
    rest: impl FnOnce(&Brep, &[BlendAsk], &mut Cx<'_>) -> Result<Blended, InsertError>,
) -> Result<Blended, InsertError> {
    let edge = found.edge;
    let failed = |cause| InsertError::FaceUsedUp { edge, cause };
    let mut budget = cx.budget();
    let (tool, band) = found
        .blend
        .region(body, found.span, &mut budget, cx)
        .map_err(failed)?
        .ok_or_else(|| failed(CreaseError::NoRound))?;
    let within = boolean(body, &tool, BooleanOp::Intersect, cx)
        .map_err(|e| failed(CreaseError::Boolean(e)))?;
    // the pieces the blend's face has in there
    let bands = made_from(&within, band);
    let held = region_of(&within, found.top).ok_or_else(|| failed(CreaseError::NoRound))?;
    let piece = crate::carry_on::piece(&within.body, held, cx)?
        .ok_or_else(|| failed(CreaseError::NoRound))?;
    let cut = boolean(body, &piece, BooleanOp::Subtract, cx)
        .map_err(|e| failed(CreaseError::Boolean(e)))?;
    cx.scratch.note_charged(budget.used());
    let mut work = found.work + budget.used() + within.report.work + cut.report.work;
    let faces: BTreeSet<FaceId> = bands.iter().flat_map(|b| made_from(&cut, *b)).collect();
    let definition = found
        .blend
        .blend()
        .ok_or_else(|| failed(CreaseError::NoRound))?;
    if faces.is_empty() {
        return Err(failed(CreaseError::NoRound));
    }
    let mut made: Vec<MadeFace> = faces
        .into_iter()
        .map(|face| MadeFace {
            face,
            edge,
            chain: 0,
            ask: found.ask,
            blend: MadeBlend::Rolled(definition.clone()),
        })
        .collect();
    let mut changes = operand_origins(cut.changes, |e| match e {
        Entity::Face(f) if bands.contains(&f) => vec![Origin::Edge(edge)],
        _ => vec![Origin::Free],
    });
    // what the cut says of its result, then what the other picks' blend says of its own: that
    // edits the cut's body, so what it names keeps its identity
    let mut said = cut.report.warnings;
    let mut out = cut.body;
    // the other picks, each still under its own ask
    let mut places = Vec::new();
    let mut left = Vec::new();
    for (i, a) in asks.iter().enumerate() {
        let edges: Vec<EdgeId> = a.edges.iter().copied().filter(|e| *e != edge).collect();
        if !edges.is_empty() {
            places.push(i);
            left.push(BlendAsk { edges, ..a.clone() });
        }
    }
    let mut corners = Vec::new();
    if !left.is_empty() {
        let next = rest(&out, &left, cx)?;
        work += next.done.report.work;
        said = carried(&said, None, &next.done.changes, &next.done.body);
        said.extend(next.done.report.warnings);
        carry_made(&mut made, &mut corners, &next.done.changes, &next.done.body);
        for mut m in next.made {
            m.ask = places.get(m.ask).copied().unwrap_or(m.ask);
            m.chain += 1;
            made.push(m);
        }
        corners = crate::made_corner::joined(
            corners,
            next.corners,
            &changes,
            &next.done.changes,
            &next.done.body,
        );
        changes = changes.then(next.done.changes, &next.done.body, |o| o);
        out = next.done.body;
    }
    let mut report = reported(&out, work);
    said.append(&mut report.warnings);
    report.warnings = marked(said, &out);
    report.warnings.dedup();
    Ok(Blended::new(Done::new(out, changes, report), made, corners))
}

/// The faces of `done` that came of the face `f` of its tool.
fn made_from<K>(done: &Done<K>, f: FaceId) -> Vec<FaceId> {
    let from = Origin::Operand(Operand::from_raw(1), Entity::Face(f));
    done.changes
        .faces
        .created
        .iter()
        .filter(|(g, os)| done.body.face(*g).is_some() && os.contains(from))
        .map(|(g, _)| *g)
        .collect()
}

/// The one solid region of `done` whose boundary holds what is left of the edited body's face
/// `f`.
fn region_of<K>(done: &Done<K>, f: FaceId) -> Option<RegionId> {
    let mut held = BTreeSet::new();
    for g in done.changes.faces.kept(f) {
        let Some(face) = done.body.face(g) else {
            continue;
        };
        for side in [scx_brep::FaceSide::Front, scx_brep::FaceSide::Back] {
            let region = face.shell(side).region();
            if region.is_solid() {
                held.insert(region.id());
            }
        }
    }
    let one = held.pop_first()?;
    held.is_empty().then_some(one)
}
