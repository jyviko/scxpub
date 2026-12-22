// Written for solidcorex. Apache-2.0.
//! The round where a ball sits in a ring groove, rolled past the groove's sharp rim
//! ([`crate::groove_rim`], row PF6362), written straight into the body's faces (no Boolean:
//! its region's rim would run along the body's own rim).
//!
//! The round is a torus band about the groove's axis: the ball of radius `r` inside the tube
//! and outside the sphere, its centre's circle in closed form. Its two contact circles take
//! the place of the edge on the wall and on the sphere ([`Work::clip`]): each face keeps what
//! lies past its circle, seams split where they cross it. Where the wall's circle runs off the
//! wall over the rim, the wall is left in one face per rim corner, and the rim's pieces between
//! the crossings are
//!
//! - **rolled past** ([`crate::EdgeOverflow::RollPast`]): dropped, the outer face cut by the
//!   round's section with it, certified ([`scx_ssi::general::intersect`]). The round is one
//!   face, its own seam at a rim corner's azimuth, where the wall always stays
//!   ([`crate::groove_rim::Groove::limit`]);
//! - **kept** (the default): the ball rolls on them. The round is one torus face over each piece
//!   of wall left and, over each run of the rim, the ball rolling on the sphere and the rim
//!   ([`crate::groove_net`]), its foot on the sphere in the circle's place there; it joins the
//!   torus smoothly, in the section where the contact reaches the rim. The outer faces must be
//!   flat along the axis there.
//!
//! The rim crosses the contact circle at a shallow angle, so on a flat face the crossings are
//! taken where the circle itself, in closed form, meets the flat face; elsewhere they are the
//! edge's with the circle's plane. Every one is certified ([`intersect_curve`]); an undecided
//! one is refused ([`RollWhy::NotExact`]).

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_boolean::{BooleanError, analytic_reading};
use scx_brep::op::Cx;
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, Origin,
    ShellId, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Curve2, CurveError, Line2};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Basis, Reads, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::blend::{Blend, Section, Support};
use scx_surface::{
    Contact as Meets, CurveSurfaceHit, PcurveAim, PcurveFit, PcurveFitError, Plane, Surface,
    SurfaceError, Torus, extend_by_margin, fit_pcurve, intersect_curve,
};

use crate::crease_trim::Creased;
use crate::groove_net::{Flat, OnRim, RimNet};
use crate::groove_rim::Groove;
use crate::{BlendAsk, InsertError, Plan, RollWhy, TraceError};

/// The surfaces' normals read from above in both directions.
const ABOVE: [scx_nurbs::Approach; 2] = [scx_nurbs::Approach::Above, scx_nurbs::Approach::Above];

/// An edge written on a contact circle or across a face: its curve, its ends (in its own
/// sense) and its span.
#[derive(Clone)]
struct Arc1 {
    id: EdgeId,
    curve: Curve,
    ends: [VertexId; 2],
    over: Extent1d,
}

/// A contact circle about the groove's axis: its frame's x at the round's seam, and the
/// distance from the axis past which the face is kept (`out`) or short of which it is.
struct Contact {
    curve: Curve,
    frame: Frame,
    radius: f64,
    height: f64,
    /// The radius at which the face's meridian passes the circle's plane again.
    other: f64,
    /// Past every point of the face from the axis at this height.
    reach: f64,
    /// The meridian's point the kept side runs from, and its direction there, in
    /// `(rho, height)`.
    keep: [f64; 2],
}

impl Contact {
    fn meridian(&self, p: Point3) -> ([f64; 2], f64) {
        let w = p - self.frame.origin();
        let (x, y) = (
            w.dot(Vec3::from(self.frame.x())),
            w.dot(Vec3::from(self.frame.y())),
        );
        (
            [(x * x + y * y).sqrt(), w.dot(Vec3::from(self.frame.z()))],
            wrap(fmath::atan2(y, x)),
        )
    }

    /// Above zero on the kept side of the circle, along the face's meridian.
    fn side(&self, p: Point3) -> f64 {
        let ([rho, h], _) = self.meridian(p);
        (rho - self.radius) * self.keep[0] + (h - self.height) * self.keep[1]
    }

    fn azimuth(&self, p: Point3) -> f64 {
        self.meridian(p).1
    }
}

/// `a` in `[0, 2 pi)`.
fn wrap(a: f64) -> f64 {
    let b = a.rem_euclid(TAU);
    if b >= TAU { 0.0 } else { b }
}

/// `a` in `[-pi, pi)`.
fn near(a: f64) -> f64 {
    wrap(a + PI) - PI
}

/// What [`clip`] leaves on a face's contact circle: its arcs on the face, counterclockwise
/// from the seam's azimuth, the vertex at that azimuth, and the edges of the face that went.
struct Clipped {
    arcs: Vec<Arc1>,
    start: VertexId,
    dropped: Vec<EdgeId>,
}

/// The ball's foot on the sphere over one run of the kept rim: it takes the contact circle's
/// place on the sphere there.
struct Rail {
    curve: Curve,
    over: Extent1d,
    /// The azimuths it runs between, ascending in `[0, 2 pi]`, and the vertices there.
    at: [f64; 2],
    ends: [VertexId; 2],
    /// How far it is at most off the sphere.
    gap: f64,
    /// Its edges, once the sphere's face is cut.
    arcs: Vec<Arc1>,
}

impl Rail {
    fn holds(&self, azimuth: f64) -> bool {
        let [a, b] = self.at;
        a < azimuth && azimuth < b
    }
}

/// A run of the kept rim on one flat face, by ascending offset along it.
struct Run {
    face: FaceId,
    flat: Flat,
    /// The offsets it spans, the vertices there, and its edges.
    over: Extent1d,
    ends: [VertexId; 2],
    rim: Vec<EdgeId>,
}

/// The round in the half plane through the axis, `(rho, height)` from the tube circle's centre:
/// the ball's centre and its feet on the wall and on the sphere.
struct Meridian {
    centre: [f64; 2],
    wall: [f64; 2],
    ball: [f64; 2],
    /// The sphere's centre's height and radius.
    sphere: (f64, f64),
    /// The edge rounded.
    edge: [f64; 2],
}

impl Meridian {
    /// Of `g`'s round of radius `r` at the edge through `from`: the ball inside the tube by
    /// `r` and outside the sphere by `r`, on the edge's side.
    fn of(g: &Groove, r: f64, from: Point3) -> Option<Self> {
        let (s, big) = g.ball;
        let sh = (s - g.centre).dot(g.axis);
        let (dt, ds) = (g.minor - r, big + r);
        let gap = (g.major * g.major + sh * sh).sqrt();
        let along = (ds * ds - dt * dt + gap * gap) / (2.0 * gap);
        let off = ds * ds - along * along;
        if !(dt > 0.0 && off > 0.0) {
            return None;
        }
        let off = off.sqrt();
        // from the sphere's centre towards the tube's, and square to it
        let (ux, uy) = (g.major / gap, -sh / gap);
        let w = from - g.centre;
        let h0 = w.dot(g.axis);
        let at = |sign: f64| {
            [
                along * ux - sign * off * uy,
                sh + along * uy + sign * off * ux,
            ]
        };
        let c = at(if h0 >= sh + along * uy { 1.0 } else { -1.0 });
        let (k, m) = (g.minor / dt, big / ds);
        Some(Self {
            centre: c,
            wall: [g.major + (c[0] - g.major) * k, c[1] * k],
            ball: [c[0] * m, sh + (c[1] - sh) * m],
            sphere: (sh, big),
            edge: [(w - g.axis * h0).length(), h0],
        })
    }

    /// The contact circle through `p`, whose face's meridian passes its plane again at radius
    /// `other`, its frame's x along `x`.
    fn contact(&self, g: &Groove, x: Vec3, p: [f64; 2], other: f64) -> Option<Contact> {
        let frame = Frame::new(g.centre + g.axis * p[1], g.axis, x)?;
        Some(Contact {
            curve: Curve::Circle(Circle::new(frame, Length::from_mm(p[0]), Sense::Forward).ok()?),
            frame: Frame::new(g.centre, g.axis, x)?,
            radius: p[0],
            height: p[1],
            other,
            reach: 2.0 * (g.major + g.minor + self.sphere.1 + self.sphere.0.abs()),
            keep: [p[0] - self.edge[0], p[1] - self.edge[1]],
        })
    }
}

/// The parts every step reads.
struct Work<'a, 'c, 'd> {
    draft: &'a mut Draft,
    tol: f64,
    budget: &'a mut Budget,
    cx: &'a mut Cx<'c>,
    bad: &'d InsertError,
}

/// The rounds of every chain of `plan`, each a groove's ([`crate::groove_rim::takes`], which
/// the caller has asked), its rim kept (`keep`) or rolled past.
///
/// # Errors
///
/// [`InsertError::TooLarge`] naming the size whose contact reaches a corner of the rim;
/// [`InsertError::Unrolled`] ([`RollWhy::Concave`]) where the rim is kept and the ball would
/// roll on it off a face not flat along the axis, ([`RollWhy::NotExact`]) where a face's loops do not close or a
/// crease is not traced as one certified arc; [`InsertError::Exhausted`],
/// [`InsertError::Stopped`].
pub(crate) fn write(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    keep: bool,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Creased, InsertError> {
    let doc = *cx.doc;
    let tol = doc.resolution().approx().mm();
    let bad = match plan.overflows().first() {
        Some(o) => InsertError::Unrolled {
            overflow: Box::new(*o),
            why: RollWhy::NotExact,
        },
        None => InsertError::Crease {
            chain: 0,
            cause: crate::crease::CreaseError::NoRound,
        },
    };
    let mut draft = body.edit();
    let mut made = Vec::new();
    for (chain, c) in plan.chains().iter().enumerate() {
        let edges: Vec<EdgeId> = c
            .chain()
            .links()
            .iter()
            .map(crate::chain::Link::edge)
            .collect();
        let first = *edges.first().ok_or_else(|| bad.clone())?;
        let ask = asks.get(c.ask()).ok_or_else(|| bad.clone())?;
        let crate::size::Size::Radius(r) = ask.size else {
            return Err(bad);
        };
        let r = r.mm();
        let groove = Groove::of(body, plan, c, tol).ok_or_else(|| bad.clone())?;
        // a rim with no flat face along the axis (already rounded or chamfered) is neither rolled
        // past nor rolled on: the size that stays on the wall is looked for
        let flats = flats(body, &groove, tol, budget, cx)?;
        if flats.is_empty() {
            return Err(concave(&bad));
        }
        let (limit, corner) = groove.limit(body, tol).ok_or_else(|| bad.clone())?;
        let named = limit - crate::plan::FIT_MARGIN * tol;
        if r > named {
            let site = crate::insert::FitSite {
                face: groove.face,
                at: Some(corner),
            };
            return Err(InsertError::too_large_at(first, named, Some(site)));
        }
        // a round off the wall where its chain starts has no trace: its ball between the wall
        // continued and the sphere, in closed form
        let blend = match c.trace().and_then(|t| t.runs().first()) {
            Some(run) => run.blend().clone(),
            None => rolled(
                body,
                plan,
                &groove,
                first,
                (r, ask.section),
                budget,
                (cx.doc.resolution(), cx.stop),
            )?
            .ok_or_else(|| bad.clone())?,
        };
        let mut w = Work {
            draft: &mut draft,
            tol,
            budget,
            cx,
            bad: &bad,
        };
        let reached = Meridian::of(&groove, r, middle(body, first).ok_or_else(|| bad.clone())?)
            .is_some_and(|m| flats.values().any(|f| f.reach(m.wall[0]).is_some()));
        let faces = if keep && reached {
            w.keep(body, &groove, &flats, &edges, r)?
        } else {
            vec![(w.round(body, &groove, &flats, &edges, r, corner)?, None)]
        };
        for (face, rim) in faces {
            let blend = match rim {
                None => crate::MadeBlend::Rolled(blend.clone()),
                Some(flat) => {
                    on_rim(body, &groove, &blend, first, flat).ok_or_else(|| bad.clone())?
                }
            };
            made.push(crate::MadeFace {
                face,
                edge: first,
                chain,
                ask: c.ask(),
                blend,
            });
        }
    }
    let vertices: BTreeSet<VertexId> = made
        .iter()
        .filter_map(|m| draft.face(m.face))
        .flat_map(|f| f.record().loops.iter().flat_map(|l| &l.uses))
        .filter_map(|u| draft.edge(u.edge))
        .flat_map(scx_brep::Edge::ends)
        .collect();
    for v in vertices {
        crate::insert::cover_ends(&mut draft, doc.resolution().zone().mm(), v);
    }
    let (done, changes) = draft.finish(&doc).map_err(|_| bad.clone())?;
    if crate::crease::solids(&done) != crate::crease::solids(body) {
        return Err(bad);
    }
    Ok((done, changes, made, Vec::new()))
}

impl Work<'_, '_, '_> {
    /// Writes one groove's round; its face.
    fn round(
        &mut self,
        body: &Brep,
        g: &Groove,
        flats: &BTreeMap<FaceId, Flat>,
        edges: &[EdgeId],
        r: f64,
        corner: Point3,
    ) -> Result<FaceId, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let first = *edges.first().ok_or_else(bad)?;
        let from = middle(body, first).ok_or_else(bad)?;
        let w = corner - g.centre;
        let x = crate::crease::unit(w - g.axis * w.dot(g.axis)).ok_or_else(bad)?;
        let base = Frame::new(g.centre, g.axis, x).ok_or_else(bad)?;
        let m = Meridian::of(g, r, from).ok_or_else(bad)?;
        let (c, on_wall, on_ball) = (m.centre, m.wall, m.ball);
        let wall_at = m
            .contact(g, x, on_wall, 2.0 * g.major - on_wall[0])
            .ok_or_else(bad)?;
        let ball_at = m.contact(g, x, on_ball, -on_ball[0]).ok_or_else(bad)?;
        let ball_face = self.ball_face(body, g, first)?;
        // the round's torus about the axis
        let round_at = Frame::new(g.centre + g.axis * c[1], g.axis, x).ok_or_else(bad)?;
        let round = Torus::new(
            round_at,
            Length::from_mm(c[0]),
            Length::from_mm(r),
            Sense::Forward,
        )
        .map_err(|_| bad())?;
        let torus = Surface::Torus(round);
        let tube = |p: [f64; 2]| wrap(fmath::atan2(p[1] - c[1], p[0] - c[0]));
        // the section's angles, radians: the seam's circle runs in them, the torus's own
        // parameters are turns
        let (v_wall, v_ball) = (tube(on_wall), tube(on_ball));

        let sides_from = self.draft.face(g.face).ok_or_else(bad)?.record().clone();
        let wall = self.clip(g.face, edges, &wall_at, flats, &mut [], first)?;
        let ball = self.clip(ball_face, edges, &ball_at, flats, &mut [], first)?;
        let vs = Extent1d::new(v_wall.min(v_ball), v_wall.max(v_ball)).ok_or_else(bad)?;
        let creases = self.creases(
            body,
            &wall,
            &torus,
            band(&round, vs).ok_or_else(bad)?,
            first,
        )?;

        // the round's loop: the wall's circle and the creases counterclockwise, the seam, the
        // sphere's circle back, the seam back
        let mut uses = Vec::new();
        let mut at = wall.start;
        let mut arcs = wall.arcs.iter().peekable();
        let mut left: Vec<&(Arc1, EdgeUse)> = creases.iter().collect();
        loop {
            if let Some(a) = arcs.next_if(|a| a.ends[0] == at) {
                uses.push(self.on(&torus, a, Sense::Forward)?);
                at = a.ends[1];
            } else if let Some(k) = left.iter().position(|(a, _)| a.ends.contains(&at)) {
                let (a, u) = left.swap_remove(k);
                let forward = a.ends[0] == at;
                let mut u = u.clone();
                u.sense = if forward {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                uses.push(u);
                at = if forward { a.ends[1] } else { a.ends[0] };
            } else {
                return Err(bad());
            }
            if at == wall.start {
                break;
            }
        }
        if arcs.next().is_some() || !left.is_empty() {
            return Err(bad());
        }
        // the seam: the section at the frame's x
        let y = Vec3::from(base.y());
        let section = Curve::Circle(
            Circle::new(
                Frame::new(g.centre + g.axis * c[1] + x * c[0], y * -1.0, x).ok_or_else(bad)?,
                Length::from_mm(r),
                Sense::Forward,
            )
            .map_err(|_| bad())?,
        );
        let from_wall = v_wall < v_ball;
        let ends = if from_wall {
            [wall.start, ball.start]
        } else {
            [ball.start, wall.start]
        };
        let seam = self.edge(&section, vs, ends, Origin::Edge(first))?;
        let (down, up) = if from_wall {
            (Sense::Forward, Sense::Reversed)
        } else {
            (Sense::Reversed, Sense::Forward)
        };
        uses.push(self.on(&torus, &seam, down)?);
        for a in ball.arcs.iter().rev() {
            uses.push(self.on(&torus, a, Sense::Reversed)?);
        }
        uses.push(self.on(&torus, &seam, up)?);
        if !crate::insert::fit_loop(&mut uses, 0, &torus.domain()) {
            return Err(bad());
        }
        crate::insert::turn_outer(&mut uses, &torus, g.face)?;
        let a = wall.arcs.first().ok_or_else(bad)?;
        let sides = self.sides(&torus, &sides_from, a, first)?;
        let id = self
            .draft
            .add_face(FaceRecord::new(torus, sides, vec![LoopRecord::new(uses)]))?;
        self.draft.derive(id, Origin::Edge(first))?;
        self.clear(edges.iter().chain(&wall.dropped).chain(&ball.dropped))?;
        Ok(id)
    }

    /// The face across the edge rounded from the wall: the sphere's.
    fn ball_face(&self, body: &Brep, g: &Groove, e: EdgeId) -> Result<FaceId, InsertError> {
        body.edge(e)
            .and_then(|e| e.fins().map(|f| f.face).find(|f| *f != g.face))
            .ok_or_else(|| self.bad.clone())
    }

    /// The sides of a face on `surface` smooth to the wall (`from`) along `a`.
    fn sides(
        &mut self,
        surface: &Surface,
        from: &FaceRecord,
        a: &Arc1,
        first: EdgeId,
    ) -> Result<[ShellId; 2], InsertError> {
        let normal = |s: &Surface, u: &EdgeUse| match &u.geom {
            UseGeom::Pcurve { curve, .. } => s.normal(curve.point(a.over.mid()), ABOVE),
            UseGeom::Point(_) => None,
        };
        let here = self.on(surface, a, Sense::Forward)?;
        let there = self.on(&from.surface, a, Sense::Forward)?;
        let (Some(here), Some(there)) = (normal(surface, &here), normal(&from.surface, &there))
        else {
            return Err(InsertError::Side { edge: first });
        };
        let [front, back] = from.sides;
        Ok(if Vec3::from(here).dot(Vec3::from(there)) >= 0.0 {
            [front, back]
        } else {
            [back, front]
        })
    }

    /// Removes those of `edges` no face uses any more, and their vertices left alone.
    fn clear<'e>(&mut self, edges: impl Iterator<Item = &'e EdgeId>) -> Result<(), InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let gone: BTreeSet<EdgeId> = edges.copied().collect();
        let mut ends = BTreeSet::new();
        for e in gone {
            let edge = self.draft.edge(e).ok_or_else(bad)?;
            if edge.fins().next().is_some() {
                continue;
            }
            ends.extend(edge.ends());
            self.draft.remove_edge(e).ok_or_else(bad)?;
        }
        for v in ends {
            if self
                .draft
                .vertex(v)
                .is_some_and(|v| v.edges().next().is_none())
            {
                self.draft.remove_vertex(v).ok_or_else(bad)?;
            }
        }
        Ok(())
    }

    /// Writes one groove's round with its rim kept: its faces, each rolled on the rim with the
    /// flat face whose rim that is.
    fn keep(
        &mut self,
        body: &Brep,
        g: &Groove,
        flats: &BTreeMap<FaceId, Flat>,
        edges: &[EdgeId],
        r: f64,
    ) -> Result<Vec<(FaceId, Option<FaceId>)>, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let first = *edges.first().ok_or_else(bad)?;
        let from = middle(body, first).ok_or_else(bad)?;
        let m = Meridian::of(g, r, from).ok_or_else(bad)?;
        // azimuth 0 at the end of a run on the rim, a vertex of every face there
        let x = flats
            .values()
            .find_map(|f| f.reach(m.wall[0]).map(|t| f.out * f.off + f.along * t))
            .and_then(crate::crease::unit)
            .ok_or_else(|| concave(self.bad))?;
        let wall_at = m
            .contact(g, x, m.wall, 2.0 * g.major - m.wall[0])
            .ok_or_else(bad)?;
        let ball_at = m.contact(g, x, m.ball, -m.ball[0]).ok_or_else(bad)?;
        let ball_face = self.ball_face(body, g, first)?;
        let wall_from = self.draft.face(g.face).ok_or_else(bad)?.record().clone();
        let wall = self.clip(g.face, edges, &wall_at, flats, &mut [], first)?;
        let runs = self.runs(g, flats, &wall)?;

        // the ball on each run, and the sections it leaves and joins the torus in, by their
        // vertices on the rim
        let mut nets: Vec<(Run, RimNet)> = Vec::with_capacity(runs.len());
        let mut rails: Vec<Rail> = Vec::with_capacity(runs.len());
        let mut sections: BTreeMap<VertexId, Arc1> = BTreeMap::new();
        for run in runs {
            let up = m.wall[1].signum();
            let net = OnRim::new(g, run.flat, r, up, run.over)
                .ok_or_else(bad)?
                .net(
                    g.centre,
                    run.over,
                    0.25 * self.tol,
                    self.budget,
                    self.cx.stop,
                )?;
            let net = net.ok_or_else(bad)?;
            let mut feet = [run.ends[0]; 2];
            for ((foot, v), section) in feet.iter_mut().zip(run.ends).zip(&net.ends) {
                let curve = Curve::Nurbs(Arc::clone(section));
                *foot = self.draft.add_vertex(VertexRecord::new(curve.point(0.0)))?;
                let over = Extent1d::new(0.0, 1.0).ok_or_else(bad)?;
                let arc = self.edge(&curve, over, [*foot, v], Origin::Edge(first))?;
                if sections.insert(v, arc).is_some() {
                    return Err(bad());
                }
            }
            let azimuth = |v: VertexId| {
                let a = self.draft.vertex(v).map(|v| wall_at.azimuth(v.point()));
                a.ok_or_else(bad)
            };
            let [a, b] = [azimuth(run.ends[0])?, azimuth(run.ends[1])?];
            let zero = |a: f64| near(a).abs() * wall_at.radius <= self.tol;
            let at = [if zero(a) { 0.0 } else { a }, if zero(b) { TAU } else { b }];
            if at[0] >= at[1] {
                return Err(bad());
            }
            rails.push(Rail {
                curve: Curve::Nurbs(Arc::clone(&net.rail)),
                over: run.over,
                at,
                ends: feet,
                gap: net.gap,
                arcs: Vec::new(),
            });
            nets.push((run, net));
        }
        let ball = self.clip(ball_face, edges, &ball_at, flats, &mut rails, first)?;

        let mut faces = Vec::new();
        // the torus over each piece of the wall left
        let round_at = Frame::new(g.centre + g.axis * m.centre[1], g.axis, x).ok_or_else(bad)?;
        let torus = Surface::Torus(
            Torus::new(
                round_at,
                Length::from_mm(m.centre[0]),
                Length::from_mm(r),
                Sense::Forward,
            )
            .map_err(|_| bad())?,
        );
        let mut sides = None;
        for piece in wall
            .arcs
            .chunk_by(|a, b| a.ends[1] == b.ends[0] && !sections.contains_key(&b.ends[0]))
        {
            let (Some(a), Some(z)) = (piece.first(), piece.last()) else {
                continue;
            };
            let (Some(back), Some(down)) = (sections.get(&a.ends[0]), sections.get(&z.ends[1]))
            else {
                return Err(bad());
            };
            let (back, down) = (back.clone(), down.clone());
            let mut uses = Vec::new();
            for a in piece {
                uses.push(self.on(&torus, a, Sense::Forward)?);
            }
            uses.push(self.on(&torus, &down, Sense::Reversed)?);
            // the sphere's circle back, between the two feet
            let (lo, hi) = (back.ends[0], down.ends[0]);
            let from = ball.arcs.iter().position(|a| a.ends[0] == lo);
            let to = ball.arcs.iter().position(|a| a.ends[1] == hi);
            let under = from
                .zip(to)
                .and_then(|(p, q)| ball.arcs.get(p..=q))
                .ok_or_else(bad)?;
            for a in under.iter().rev() {
                uses.push(self.on(&torus, a, Sense::Reversed)?);
            }
            uses.push(self.on(&torus, &back, Sense::Forward)?);
            let own = match sides {
                Some(s) => s,
                None => self.sides(&torus, &wall_from, a, first)?,
            };
            sides = Some(own);
            let id = self.face(&torus, uses, own, g.face, first)?;
            faces.push((id, None));
        }
        let sides = sides.ok_or_else(bad)?;
        let smooth = FaceRecord::new(torus, sides, Vec::new());
        for ((run, net), rail) in nets.iter().zip(&rails) {
            let surface = Surface::Nurbs(Arc::clone(&net.surface));
            let mut uses = Vec::new();
            for e in &run.rim {
                uses.push(self.on_net(g, run, net, *e)?);
            }
            let end = |k: usize| run.ends.get(k).and_then(|v| sections.get(v));
            let (Some(back), Some(down)) = (end(0), end(1)) else {
                return Err(bad());
            };
            // the net's own sides: exact
            let line = |a: &Arc1, sense: Sense, at: Point2, way: Vec2| -> Option<EdgeUse> {
                let curve = Curve2::Line(Line2::new(at, way).ok()?);
                Some(EdgeUse::new(
                    a.id,
                    sense,
                    UseGeom::Pcurve {
                        curve,
                        interval: a.over,
                    },
                ))
            };
            let across = Vec2::new(0.0, 1.0);
            let far = Point2::new(run.over.max(), 0.0);
            let start = Point2::new(run.over.min(), 0.0);
            uses.push(line(down, Sense::Reversed, far, across).ok_or_else(bad)?);
            for a in rail.arcs.iter().rev() {
                let along = line(a, Sense::Reversed, Point2::ORIGIN, Vec2::new(1.0, 0.0));
                uses.push(along.ok_or_else(bad)?);
            }
            uses.push(line(back, Sense::Forward, start, across).ok_or_else(bad)?);
            let back = back.clone();
            let sides = self.sides(&surface, &smooth, &back, first)?;
            let id = self.face(&surface, uses, sides, g.face, first)?;
            faces.push((id, Some(run.face)));
        }
        self.clear(edges.iter().chain(&wall.dropped).chain(&ball.dropped))?;
        Ok(faces)
    }

    /// A new face of the round, its one loop `uses`.
    fn face(
        &mut self,
        surface: &Surface,
        mut uses: Vec<EdgeUse>,
        sides: [ShellId; 2],
        wall: FaceId,
        first: EdgeId,
    ) -> Result<FaceId, InsertError> {
        if !crate::insert::fit_loop(&mut uses, 0, &surface.domain()) {
            return Err(self.bad.clone());
        }
        crate::insert::turn_outer(&mut uses, surface, wall)?;
        let record = FaceRecord::new(surface.clone(), sides, vec![LoopRecord::new(uses)]);
        let id = self.draft.add_face(record)?;
        self.draft.derive(id, Origin::Edge(first))?;
        Ok(id)
    }

    /// The runs of the rim the wall's circle has left, each on one flat face.
    fn runs(
        &self,
        g: &Groove,
        flats: &BTreeMap<FaceId, Flat>,
        wall: &Clipped,
    ) -> Result<Vec<Run>, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let mut pieces: Vec<(FaceId, [f64; 2], [VertexId; 2], EdgeId)> = Vec::new();
        for e in &wall.dropped {
            let edge = self.draft.edge(*e).ok_or_else(bad)?;
            // the wall's own seam is on no other face
            let Some(f) = edge.fins().map(|f| f.face).next() else {
                continue;
            };
            let flat = flats.get(&f).ok_or_else(|| concave(self.bad))?;
            let [a, b] = edge.ends();
            let at = |v: VertexId| {
                let p = self.draft.vertex(v).map(scx_brep::Vertex::point);
                p.map(|p| (p - g.centre).dot(flat.along)).ok_or_else(bad)
            };
            let (s, t) = (at(a)?, at(b)?);
            pieces.push(if s < t {
                (f, [s, t], [a, b], *e)
            } else {
                (f, [t, s], [b, a], *e)
            });
        }
        pieces.sort_by(|p, q| p.0.cmp(&q.0).then(p.1[0].total_cmp(&q.1[0])));
        let mut out = Vec::new();
        for run in pieces.chunk_by(|p, q| p.0 == q.0 && p.2[1] == q.2[0]) {
            let (Some(a), Some(z)) = (run.first(), run.last()) else {
                continue;
            };
            out.push(Run {
                face: a.0,
                flat: *flats.get(&a.0).ok_or_else(bad)?,
                over: Extent1d::new(a.1[0], z.1[1]).ok_or_else(bad)?,
                ends: [a.2[0], z.2[1]],
                rim: run.iter().map(|p| p.3).collect(),
            });
        }
        Ok(out)
    }

    /// The use of the rim's edge `e` on its run's net, at `v = 1`: the edge's offset along the
    /// flat is a spline of the edge's own knots, so the two run in step.
    fn on_net(
        &mut self,
        g: &Groove,
        run: &Run,
        net: &RimNet,
        e: EdgeId,
    ) -> Result<EdgeUse, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let edge = self.draft.edge(e).ok_or_else(bad)?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Err(bad());
        };
        let off = edge
            .geometry()
            .accuracy
            .as_ref()
            .map_or(self.tol, |r| r.acc.length().mm().max(self.tol));
        let offset = |p: Point3| (p - g.centre).dot(run.flat.along);
        let sense = if offset(curve.point(interval.min())) < offset(curve.point(interval.max())) {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        let Curve::Nurbs(n) = curve else {
            return Err(bad());
        };
        let points = n
            .points()
            .iter()
            .map(|&[x, y, z]| [offset(Point3::new(x, y, z)), 1.0])
            .collect();
        let knots = KnotVector::new(n.degree(), n.knots().to_vec()).map_err(|_| bad())?;
        let flat =
            NurbsCurve::new(knots, points, n.weights().map(<[f64]>::to_vec)).map_err(|_| bad())?;
        let mut u = EdgeUse::new(
            e,
            sense,
            UseGeom::Pcurve {
                curve: Curve2::Nurbs(Arc::new(flat)),
                interval: *interval,
            },
        );
        // the edge is within `off` of the exact rim, whose point at the same offset is no
        // farther than that and what the rim runs over it
        let bound = off * (1.0 + net.speed) + net.gap;
        u.bound = crate::insert::use_bound(Some(bound)).map_err(|_| bad())?;
        Ok(u)
    }
    fn edge(
        &mut self,
        curve: &Curve,
        over: Extent1d,
        ends: [VertexId; 2],
        from: Origin,
    ) -> Result<Arc1, InsertError> {
        let id = self.draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval: over,
            },
            ends,
        ))?;
        self.draft.derive(id, from)?;
        Ok(Arc1 {
            id,
            curve: curve.clone(),
            ends,
            over,
        })
    }

    /// The use of `a` on `surface`.
    fn on(&mut self, surface: &Surface, a: &Arc1, sense: Sense) -> Result<EdgeUse, InsertError> {
        let fit = fit_pcurve(
            &a.curve,
            surface,
            a.over,
            PcurveAim::within(self.tol),
            self.cx.doc.resolution(),
            self.budget,
            self.cx.stop,
        )
        .map_err(|e| match e {
            PcurveFitError::Exhausted(x) => InsertError::Exhausted(x),
            PcurveFitError::Stopped => InsertError::Stopped,
            _ => self.bad.clone(),
        })?;
        let mut u = EdgeUse::new(
            a.id,
            sense,
            UseGeom::Pcurve {
                curve: fit.curve(),
                interval: a.over,
            },
        );
        if let PcurveFit::Fitted(f) = &fit {
            u.bound = crate::insert::use_bound(Some(f.bound)).map_err(|_| self.bad.clone())?;
        }
        Ok(u)
    }

    /// Cuts `face` along the contact circle `at`, whose kept side takes the loops, or along
    /// `rails` over their azimuths: the face's edges are split where they cross it, the pieces
    /// short of it go, and its arcs on the face close the loops left. A face left in several
    /// loops over a broken rim is one face each.
    fn clip(
        &mut self,
        face: FaceId,
        junction: &[EdgeId],
        at: &Contact,
        flats: &BTreeMap<FaceId, Flat>,
        rails: &mut [Rail],
        first: EdgeId,
    ) -> Result<Clipped, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let mine: BTreeSet<EdgeId> = {
            let f = self.draft.face(face).ok_or_else(bad)?;
            f.record()
                .loops
                .iter()
                .flat_map(|l| l.uses.iter().map(|u| u.edge))
                .filter(|e| !junction.contains(e))
                .collect()
        };
        let mut marks: Vec<(f64, VertexId)> = Vec::new();
        let mut on_rails: Vec<Vec<(f64, VertexId)>> = vec![Vec::new(); rails.len()];
        let mut dropped: Vec<EdgeId> = Vec::new();
        // the azimuths over which the circle runs off the face, over the rim: middle and ends
        let mut off: Vec<[f64; 3]> = Vec::new();
        for e in mine {
            let Some(EdgeShape::Curve { curve, interval }) =
                self.draft.edge(e).map(|x| x.geometry().shape.clone())
            else {
                continue;
            };
            let across = self
                .draft
                .edge(e)
                .and_then(|x| x.fins().map(|f| f.face).find(|f| *f != face));
            let flat = across.and_then(|f| flats.get(&f));
            let mut roots: Vec<(f64, Option<(usize, f64)>)> = self
                .crossings(&curve, interval, at, flat)?
                .into_iter()
                .filter(|t| {
                    let a = at.azimuth(curve.point(*t));
                    !rails.iter().any(|r| r.holds(a))
                })
                .map(|t| (t, None))
                .collect();
            for (k, rail) in rails.iter().enumerate() {
                for (t, s) in self.crossings_on_rail(&curve, interval, rail, at.reach)? {
                    roots.push((t, Some((k, s))));
                }
            }
            roots.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut knots = vec![interval.min()];
            knots.extend(roots.iter().map(|r| r.0));
            knots.push(interval.max());
            // cut from the far end, so the edge itself stays the first piece
            let mut ids = Vec::with_capacity(knots.len());
            for (t, rail) in roots.iter().rev() {
                let (v, tail) = self.draft.split_edge(e, *t).map_err(|_| self.bad.clone())?;
                match rail {
                    None => marks.push((at.azimuth(curve.point(*t)), v)),
                    Some((k, s)) => on_rails.get_mut(*k).ok_or_else(bad)?.push((*s, v)),
                }
                ids.push(tail);
            }
            ids.push(e);
            ids.reverse();
            for (id, k) in ids.into_iter().zip(knots.windows(2)) {
                let &[a, b] = k else { continue };
                if self.kept(curve.point(0.5 * (a + b)), at, rails)? {
                    continue;
                }
                dropped.push(id);
                if across.is_some() {
                    off.push([0.5 * (a + b), a, b].map(|t| at.azimuth(curve.point(t))));
                }
            }
        }
        for r in rails.iter() {
            marks.extend(r.at.map(wrap).into_iter().zip(r.ends));
        }
        marks.sort_by(|a, b| a.0.total_cmp(&b.0));
        // the round's seam, at azimuth 0: a vertex there already, or a new one
        let close = |a: f64| near(a).abs() * at.radius <= self.tol;
        let start = if let Some(k) = marks.iter().position(|m| close(m.0)) {
            marks.remove(k).1
        } else {
            self.draft
                .add_vertex(VertexRecord::new(at.curve.point(0.0)))?
        };
        let mut knots = vec![(0.0, start)];
        knots.extend(marks);
        knots.push((TAU, start));
        let mut arcs = Vec::new();
        for k in knots.windows(2) {
            let &[(a, va), (b, vb)] = k else { continue };
            let m = 0.5 * (a + b);
            let past = rails.iter().any(|r| r.holds(m))
                || off.iter().any(|&[c, p, q]| {
                    let (d, p, q) = (near(m - c), near(p - c), near(q - c));
                    // the wall's seam cuts the rim where the arc's middle may lie: a tie is within
                    p.min(q) - 1e-9 <= d && d <= p.max(q) + 1e-9
                });
            if past {
                continue;
            }
            let over = Extent1d::new(a, b).ok_or_else(|| self.bad.clone())?;
            arcs.push(self.edge(&at.curve, over, [va, vb], Origin::Edge(first))?);
        }
        let mut all = arcs.clone();
        for (rail, mut on) in rails.iter_mut().zip(on_rails) {
            on.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut knots = vec![(rail.over.min(), rail.ends[0])];
            knots.extend(on);
            knots.push((rail.over.max(), rail.ends[1]));
            for k in knots.windows(2) {
                let &[(a, va), (b, vb)] = k else { continue };
                let over = Extent1d::new(a, b).ok_or_else(|| self.bad.clone())?;
                let arc = self.edge(&rail.curve, over, [va, vb], Origin::Edge(first))?;
                rail.arcs.push(arc);
            }
            all.extend(rail.arcs.iter().cloned());
        }
        self.reloop(face, junction, at, &all, &dropped, !off.is_empty())?;
        Ok(Clipped {
            arcs,
            start,
            dropped,
        })
    }

    /// Whether the face's point `p` is on the kept side of its boundary: of the contact circle,
    /// or, over a rail's azimuths, of the rail there.
    fn kept(&mut self, p: Point3, at: &Contact, rails: &[Rail]) -> Result<bool, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let (q, a) = at.meridian(p);
        let Some(rail) = rails.iter().find(|r| r.holds(a)) else {
            return Ok(at.side(p) >= 0.0);
        };
        let f = &at.frame;
        let out = p - f.origin();
        let z = Vec3::from(f.z());
        let x = crate::crease::unit(out - z * out.dot(z)).ok_or_else(bad)?;
        let plane = Frame::new(f.origin(), z.cross(x), x).ok_or_else(bad)?;
        for (_, on) in self.meets(&rail.curve, rail.over, plane, at.reach)? {
            if (on - f.origin()).dot(x) > 0.0 {
                let ([rho, h], _) = at.meridian(on);
                return Ok((q[0] - rho) * at.keep[0] + (q[1] - h) * at.keep[1] >= 0.0);
            }
        }
        Err(bad())
    }

    /// Where `curve` over `interval` crosses the plane of `frame` (its x and y), each parameter
    /// and point; refused where it touches the plane or lies in it, or a root is not decided.
    fn meets(
        &mut self,
        curve: &Curve,
        interval: Extent1d,
        frame: Frame,
        reach: f64,
    ) -> Result<Vec<(f64, Point3)>, InsertError> {
        let over =
            Extent2d::from_bounds(-reach, -reach, reach, reach).ok_or_else(|| self.bad.clone())?;
        let hits = intersect_curve(
            curve,
            &interval,
            &Surface::Plane(Plane::new(frame)),
            &over,
            self.cx.doc.resolution(),
            self.budget,
            self.cx.stop,
        )
        .map_err(|e| match e {
            SurfaceError::Exhausted(x) => InsertError::Exhausted(x),
            SurfaceError::Stopped => InsertError::Stopped,
            _ => self.bad.clone(),
        })?;
        hits.into_iter()
            .map(|h| match h {
                CurveSurfaceHit::Point {
                    t,
                    point,
                    contact: Meets::Crossing,
                    ..
                } => Ok((t, point)),
                _ => Err(self.bad.clone()),
            })
            .collect()
    }

    /// Where the edge `curve` over `interval`, on the circle's face, crosses the contact circle,
    /// ascending: on `flat`, the face across, where the circle meets it in closed form; else the
    /// edge's crossings of the circle's plane on the circle's side of the face's meridian.
    fn crossings(
        &mut self,
        curve: &Curve,
        interval: Extent1d,
        at: &Contact,
        flat: Option<&Flat>,
    ) -> Result<Vec<f64>, InsertError> {
        let bad = self.bad;
        let bad = || bad.clone();
        let (o, z) = (at.frame.origin(), Vec3::from(at.frame.z()));
        let planes: Vec<Frame> = if let Some(f) = flat {
            let Some(t) = f.reach(at.radius) else {
                return Ok(Vec::new());
            };
            [-t, t]
                .into_iter()
                .map(|t| Frame::new(o + f.along * t, f.along, z).ok_or_else(bad))
                .collect::<Result<_, _>>()?
        } else {
            let x = Vec3::from(at.frame.x());
            vec![Frame::new(o + z * at.height, z, x).ok_or_else(bad)?]
        };
        let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
        let mut out = Vec::new();
        for plane in planes {
            for (t, point) in self.meets(curve, interval, plane, at.reach)? {
                // the face's meridian passes there twice: the other point is not the circle's
                let ([rho, h], _) = at.meridian(point);
                let other = if flat.is_some() {
                    (h - at.height).abs() >= (h + at.height).abs()
                } else {
                    (rho - at.radius).abs() >= (rho - at.other).abs()
                };
                // a crossing at the edge's own end splits nothing
                let end = ends.iter().any(|e| (point - *e).length() <= self.tol);
                if !other && !end {
                    out.push(t);
                }
            }
        }
        out.sort_by(f64::total_cmp);
        Ok(out)
    }

    /// Where the sphere's edge `curve` over `interval`, a circle, crosses `rail`: its parameter
    /// and the rail's, the rail's crossings of the circle's plane.
    fn crossings_on_rail(
        &mut self,
        curve: &Curve,
        interval: Extent1d,
        rail: &Rail,
        reach: f64,
    ) -> Result<Vec<(f64, f64)>, InsertError> {
        let bad = self.bad;
        let bad = || bad.clone();
        let Curve::Circle(c) = curve else {
            return Err(bad());
        };
        let mut out = Vec::new();
        for (s, point) in self.meets(&rail.curve, rail.over, *c.frame(), reach)? {
            let scx_curve::Inversion::Inside(f) = curve
                .invert_within(point, Some(&interval), self.budget, self.cx.stop)
                .map_err(|e| match e {
                    CurveError::Exhausted(x) => InsertError::Exhausted(x),
                    CurveError::Stopped => InsertError::Stopped,
                    _ => bad(),
                })?
            else {
                continue;
            };
            if (curve.point(f.at) - point).length() <= rail.gap + self.tol {
                out.push((f.at, s));
            }
        }
        Ok(out)
    }

    /// Closes `face`'s kept uses with the circle's `arcs`, run in the sense of the edge they
    /// replace.
    fn reloop(
        &mut self,
        face: FaceId,
        junction: &[EdgeId],
        at: &Contact,
        arcs: &[Arc1],
        dropped: &[EdgeId],
        broken: bool,
    ) -> Result<(), InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let rec = self.draft.face(face).ok_or_else(bad)?.record().clone();
        // the way round the axis the edge's uses run here
        let turn = rec
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .find(|u| junction.contains(&u.edge))
            .and_then(|u| {
                let e = self.draft.edge(u.edge)?;
                let EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
                    return None;
                };
                let m = interval.mid();
                let d = (interval.max() - m) * 0.125;
                let up = near(at.azimuth(curve.point(m + d)) - at.azimuth(curve.point(m))) > 0.0;
                Some(up == (u.sense == Sense::Forward))
            })
            .ok_or_else(bad)?;
        let sense = if turn {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        // each item: its use, its ends in that use's sense, and the item after it in its loop
        // where that is kept
        let mut items: Vec<(EdgeUse, [VertexId; 2], Option<usize>)> = Vec::new();
        for l in &rec.loops {
            let n = l.uses.len();
            let base = items.len();
            let kept: Vec<bool> = l
                .uses
                .iter()
                .map(|u| !junction.contains(&u.edge) && !dropped.contains(&u.edge))
                .collect();
            let mut place = Vec::with_capacity(n);
            let mut next = base;
            for k in &kept {
                place.push(k.then_some(next));
                next += usize::from(*k);
            }
            for (k, u) in l.uses.iter().enumerate() {
                if !kept.get(k).copied().unwrap_or(false) {
                    continue;
                }
                let [a, b] = self.draft.edge(u.edge).ok_or_else(bad)?.ends();
                let ends = if u.sense == Sense::Forward {
                    [a, b]
                } else {
                    [b, a]
                };
                items.push((u.clone(), ends, place.get((k + 1) % n).copied().flatten()));
            }
        }
        let old = items.len();
        for a in arcs {
            let u = self.on(&rec.surface, a, sense)?;
            let ends = if turn { a.ends } else { [a.ends[1], a.ends[0]] };
            items.push((u, ends, None));
        }
        let mut free: BTreeSet<usize> = (0..items.len()).collect();
        let mut loops: Vec<LoopRecord> = Vec::new();
        while let Some(head) = free.pop_first() {
            let mut lp = Vec::new();
            let mut k = head;
            loop {
                let (u, ends, after) = items.get(k).ok_or_else(bad)?;
                lp.push(u.clone());
                let starts = |j: &usize| items.get(*j).is_some_and(|x| x.1[0] == ends[1]);
                // a kept use runs on in its loop, or onto the circle; an arc onto a kept use
                // that leaves the circle, or the next arc
                let next = after.or_else(|| {
                    let on_arc = (old..items.len()).find(starts);
                    let on_kept = (0..old)
                        .find(|j| starts(j) && !items.iter().take(old).any(|x| x.2 == Some(*j)));
                    if k < old { on_arc } else { on_kept.or(on_arc) }
                });
                let next = next.ok_or_else(bad)?;
                if next == head {
                    break;
                }
                if !free.remove(&next) {
                    return Err(bad());
                }
                k = next;
            }
            if !crate::insert::fit_loop(&mut lp, 0, &rec.surface.domain()) {
                return Err(bad());
            }
            loops.push(LoopRecord::new(lp));
        }
        if !broken {
            return self
                .draft
                .edit_face(face, |r| r.loops = loops)
                .ok_or_else(|| self.bad.clone());
        }
        let mut loops = loops.into_iter();
        let kept = loops.next().ok_or_else(bad)?;
        self.draft
            .edit_face(face, |r| r.loops = vec![kept])
            .ok_or_else(|| self.bad.clone())?;
        for l in loops {
            let mut r = rec.clone();
            r.loops = vec![l];
            let id = self.draft.add_face(r)?;
            self.draft.derive(id, Origin::Face(face))?;
        }
        Ok(())
    }

    /// The outer faces' new edges: each run of the rim's dropped pieces in an outer face's
    /// loop replaced by the round's section with that face. Each with its use on the round.
    fn creases(
        &mut self,
        body: &Brep,
        wall: &Clipped,
        torus: &Surface,
        band: Extent2d,
        first: EdgeId,
    ) -> Result<Vec<(Arc1, EdgeUse)>, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let outer: BTreeSet<FaceId> = wall
            .dropped
            .iter()
            .filter_map(|e| self.draft.edge(*e))
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
            .collect();
        let mut out = Vec::new();
        for f in outer {
            let (surface, fbox, mut loops) = {
                let face = self.draft.face(f).ok_or_else(bad)?;
                let rec = face.record();
                let fbox = face.uv_box().ok_or_else(bad)?;
                let (surface, fbox) = past_the_rim(&rec.surface, fbox, torus);
                (surface, fbox, rec.loops.clone())
            };
            for l in &mut loops {
                let gone = |u: &EdgeUse| wall.dropped.contains(&u.edge);
                if !l.uses.iter().any(gone) {
                    continue;
                }
                let k = l.uses.iter().position(|u| !gone(u)).ok_or_else(bad)?;
                l.uses.rotate_left(k);
                let mut put: Vec<EdgeUse> = Vec::with_capacity(l.uses.len());
                let mut run: Option<[VertexId; 2]> = None;
                // one more turn than uses, to close a run at the loop's end
                for u in l.uses.iter().map(Some).chain([None]) {
                    if let Some(u) = u.filter(|u| gone(u)) {
                        let [a, b] = self.draft.edge(u.edge).ok_or_else(bad)?.ends();
                        let [a, b] = if u.sense == Sense::Forward {
                            [a, b]
                        } else {
                            [b, a]
                        };
                        run = Some([run.map_or(a, |r| r[0]), b]);
                        continue;
                    }
                    if let Some(ends) = run.take() {
                        let (arc, on_round, on_face) =
                            self.crease(body, [torus, &surface], [band, fbox], f, ends, first)?;
                        out.push((arc, on_round));
                        put.push(on_face);
                    }
                    put.extend(u.cloned());
                }
                if !crate::insert::fit_loop(&mut put, 0, &surface.domain()) {
                    return Err(bad());
                }
                l.uses = put;
            }
            self.draft
                .edit_face(f, |r| {
                    r.surface = surface;
                    r.loops = loops;
                })
                .ok_or_else(|| self.bad.clone())?;
        }
        Ok(out)
    }

    /// The round's section with the outer face `f` between `ends` (in its loop's sense): the
    /// edge, its use on the round and its use on the face.
    fn crease(
        &mut self,
        body: &Brep,
        [torus, surface]: [&Surface; 2],
        [band, fbox]: [Extent2d; 2],
        f: FaceId,
        ends: [VertexId; 2],
        first: EdgeId,
    ) -> Result<(Arc1, EdgeUse, EdgeUse), InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let res = self.cx.doc.resolution();
        let floor = Accuracy::new(res.zone()).ok_or_else(bad)?;
        let acc = body
            .face(f)
            .and_then(scx_brep::Face::accuracy)
            .unwrap_or(floor);
        let traced = scx_ssi::general::intersect(
            torus,
            &band,
            surface,
            &fbox,
            [floor, acc],
            res,
            res.approx(),
            self.budget,
            self.cx.stop,
        )
        .map_err(|e| match e {
            scx_ssi::SsiError::Budget(x) => InsertError::Exhausted(x),
            scx_ssi::SsiError::Stopped => InsertError::Stopped,
            _ => bad(),
        })?;
        let place = |v: VertexId| self.draft.vertex(v).map(scx_brep::Vertex::point);
        let (Some(p), Some(q)) = (place(ends[0]), place(ends[1])) else {
            return Err(bad());
        };
        for b in &traced.branches {
            let d = b.curve.domain();
            let over = Extent1d::new(d.min(), d.max()).ok_or_else(bad)?;
            let curve = Curve::Nurbs(Arc::clone(&b.curve));
            let (s, e) = (curve.point(d.min()), curve.point(d.max()));
            let stated = b.certificate.curve.cert(Reads::NONE);
            // only which branch it is and which way it runs; the vertices cover the gaps. The rim's
            // curve crosses the contact circle at a shallow angle, so its own error is
            // several times larger along the circle
            let reach = 8.0 * res.zone().mm() + stated.bound.mm();
            let fits =
                |x: Point3, y: Point3| (x - s).length() <= reach && (y - e).length() <= reach;
            let forward = if fits(p, q) {
                true
            } else if fits(q, p) {
                false
            } else {
                continue;
            };
            let own = if forward { ends } else { [ends[1], ends[0]] };
            let held = curve.clone();
            let mut g = EdgeGeom::new(
                EdgeShape::Curve {
                    curve,
                    interval: over,
                },
                own,
            );
            g.accuracy = Accuracy::new(stated.bound).map(|acc| {
                Arc::new(Recorded {
                    acc,
                    basis: Basis::Certified(stated),
                })
            });
            let id = self.draft.add_edge(g)?;
            self.draft.derive(id, Origin::Edge(first))?;
            let [on_round, on_face] = &b.pcurves;
            let on = |k: usize, pcurve: &Curve2, sense: Sense| -> Result<EdgeUse, InsertError> {
                let mut u = EdgeUse::new(
                    id,
                    sense,
                    UseGeom::Pcurve {
                        curve: pcurve.clone(),
                        interval: over,
                    },
                );
                if let Some(scx_ssi::general::OnSurface::Within(w)) =
                    b.certificate.on_surface.get(k)
                    && w.mm() > self.tol
                {
                    u.bound = crate::insert::use_bound(Some(w.mm() * (1.0 + f64::EPSILON)))
                        .map_err(|_| self.bad.clone())?;
                }
                Ok(u)
            };
            let along = if forward {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            let arc = Arc1 {
                id,
                curve: held,
                ends: own,
                over,
            };
            return Ok((
                arc,
                on(0, on_round, Sense::Forward)?,
                on(1, on_face, along)?,
            ));
        }
        Err(bad())
    }
}

/// The refusal `bad` as the one that has the caller look for the size that stays on the wall.
fn concave(bad: &InsertError) -> InsertError {
    match bad {
        InsertError::Unrolled { overflow, .. } => InsertError::Unrolled {
            overflow: overflow.clone(),
            why: RollWhy::Concave,
        },
        e => e.clone(),
    }
}

/// An outer face's surface over its box `fbox` and what lies past the box: the round's section
/// with the face dips past the rim's piece, by less than the round's own size. A plane is cut
/// on past its face as it is; a NURBS face is continued as the same surface on its own
/// parameters ([`extend_by_margin`]), so its other uses stand.
fn past_the_rim(surface: &Surface, fbox: Extent2d, torus: &Surface) -> (Surface, Extent2d) {
    let Surface::Torus(t) = torus else {
        return (surface.clone(), fbox);
    };
    let d = 2.0 * t.minor().mm();
    match surface {
        Surface::Plane(_) => {
            let wide = Extent2d::from_bounds(
                fbox.x_min() - d,
                fbox.y_min() - d,
                fbox.x_max() + d,
                fbox.y_max() + d,
            );
            (surface.clone(), wide.unwrap_or(fbox))
        }
        Surface::Nurbs(_) => extend_by_margin(surface, fbox, d),
        _ => (surface.clone(), fbox),
    }
}

/// The flat faces along `g`'s axis across its wall's edges, a NURBS one read as its plane where
/// the operation promotes geometry.
fn flats(
    body: &Brep,
    g: &Groove,
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<BTreeMap<FaceId, Flat>, InsertError> {
    let mut out = BTreeMap::new();
    let Some(wall) = body.face(g.face) else {
        return Ok(out);
    };
    let across: BTreeSet<FaceId> = wall
        .uses()
        .flat_map(|u| u.edge().fins())
        .map(|f| f.face)
        .filter(|f| *f != g.face)
        .collect();
    for f in across {
        let Some(own) = body.face(f).map(scx_brep::Face::surface) else {
            continue;
        };
        // With geometry promotion disabled (PF6194) only a face stored as a plane is flat.
        let read = if cx.promotes() {
            match analytic_reading(own, cx.doc.resolution(), budget, cx.stop) {
                Ok(r) => r,
                Err(BooleanError::Exhausted { limit }) => return Err(Exhausted { limit }.into()),
                Err(BooleanError::Cancelled) => return Err(InsertError::Stopped),
                // not read as a plane: no flat, so not rolled on
                Err(_) => None,
            }
        } else {
            None
        };
        let Surface::Plane(p) = read.as_ref().unwrap_or(own) else {
            continue;
        };
        let n = Vec3::from(p.frame().z());
        let off = (p.frame().origin() - g.centre).dot(n);
        if n.dot(g.axis).abs() > crate::fill_past_rim::SQUARE || off.abs() <= tol {
            continue;
        }
        let out_of = n * off.signum();
        out.insert(
            f,
            Flat {
                off: off.abs(),
                out: out_of,
                along: g.axis.cross(out_of),
            },
        );
    }
    Ok(out)
}

/// The middle point of edge `e`.
fn middle(body: &Brep, e: EdgeId) -> Option<Point3> {
    match body.edge(e)?.shape() {
        EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
        EdgeShape::Collapsed => None,
    }
}

/// The definition of `g`'s round of radius `r` along the edge `e`, a circle: the ball between
/// the wall and the sphere, its feet on the two contact circles over the edge's own angles;
/// `None` where they do not give one.
///
/// # Errors
///
/// [`InsertError::Exhausted`], [`InsertError::Stopped`]: never taken for a shape not built.
fn rolled(
    body: &Brep,
    plan: &Plan,
    g: &Groove,
    e: EdgeId,
    (r, section): (f64, Section),
    budget: &mut Budget,
    (res, stop): (Resolution, &Stop),
) -> Result<Option<Blend>, InsertError> {
    let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(scx_brep::Edge::shape) else {
        return Ok(None);
    };
    let Curve::Circle(c) = curve else {
        return Ok(None);
    };
    let Some(m) = middle(body, e).and_then(|p| Meridian::of(g, r, p)) else {
        return Ok(None);
    };
    let reading = match crate::chain::read(body, e, interval.min(), budget, stop) {
        Ok(x) => x,
        Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(TraceError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };
    let Ok((sides, _)) = crate::chain::decide_sides(body, e, &reading, r) else {
        return Ok(None);
    };
    let mut supports = Vec::with_capacity(2);
    for (f, side) in reading.faces.into_iter().zip(sides) {
        let Some(own) = body.face(f).map(scx_brep::Face::surface) else {
            return Ok(None);
        };
        let foot = if f == g.face { m.wall } else { m.ball };
        let Some(rail) = Frame::new(
            g.centre + g.axis * foot[1],
            Vec3::from(c.frame().z()),
            Vec3::from(c.frame().x()),
        )
        .and_then(|at| Circle::new(at, Length::from_mm(foot[0]), c.sense()).ok()) else {
            return Ok(None);
        };
        let on = match fit_pcurve(
            &Curve::Circle(rail),
            own,
            *interval,
            PcurveAim::within(res.approx().mm()),
            res,
            budget,
            stop,
        ) {
            Ok(fit) => fit.curve(),
            Err(PcurveFitError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(PcurveFitError::Stopped) => return Err(InsertError::Stopped),
            Err(_) => return Ok(None),
        };
        let read = plan.surface_of(f, own);
        supports.push(if read == own {
            Support::new(Arc::new(own.clone()), side, on)
        } else {
            Support::standing_for(Arc::new(own.clone()), side, on, Arc::new(read.clone()))
        });
    }
    let Ok(supports) = <[Support; 2]>::try_from(supports) else {
        return Ok(None);
    };
    let size = scx_surface::blend::Size::Constant(Length::from_mm(r));
    Ok(Blend::new(supports, curve.clone(), size, section).ok())
}

/// The definition of a face the ball rolls on the sphere and on the wall's rim at the face
/// `flat`, named by the input body's edge there.
fn on_rim(
    body: &Brep,
    g: &Groove,
    blend: &Blend,
    first: EdgeId,
    flat: FaceId,
) -> Option<crate::MadeBlend> {
    let rim = body
        .face(g.face)?
        .uses()
        .map(scx_brep::Use::edge)
        .find(|e| e.fins().any(|f| f.face == flat))?
        .id();
    let curve = |e: EdgeId| match body.edge(e)?.shape() {
        EdgeShape::Curve { curve, .. } => Some(curve.clone()),
        EdgeShape::Collapsed => None,
    };
    let wall = body.face(g.face)?.surface();
    // a trace may hold the wall continued: the sphere's is the support on its own face
    let ball = crate::on_edge::faces_of(body, first)
        .into_iter()
        .find(|f| *f != g.face)
        .and_then(|f| body.face(f))?
        .surface();
    let mut supports = blend.supports().iter();
    let support = supports
        .clone()
        .find(|s| s.surface() == ball)
        .or_else(|| supports.find(|s| s.surface() != wall))?;
    Some(crate::MadeBlend::OnEdge(crate::EdgeRoll {
        support: support.clone(),
        rim,
        rim_curve: curve(rim)?,
        spine: curve(first)?,
        size: blend.size(),
        section: blend.section(),
        round: None,
    }))
}

/// The torus's whole turn about its axis between the section's angles `vs` (radians), in the
/// torus's own parameters, which are turns.
fn band(t: &Torus, vs: Extent1d) -> Option<Extent2d> {
    let [lo, hi] = [vs.min(), vs.max()].map(|v| t.from_step(Point2::new(0.0, v)).y);
    Extent2d::from_bounds(0.0, lo, 1.0, hi)
}
