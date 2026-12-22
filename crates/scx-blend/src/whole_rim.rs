// Written for solidcorex. Apache-2.0.
//! A blend along the edge a slanted plane leaves on a cylinder or cone, ending at both sides of
//! a flat end face its band has swallowed the sharp rim of (row `PF7156`).
//!
//! A cone's flat top `F` is partly cut away by a slanted plane `S`. The picked rim `S`/wall ends
//! at two corners on `F`, where the crease `S`/`F` and `F`'s own rim run on. The body is the one
//! the band along the **whole** ellipse `S`/wall gives, cut by `F`'s plane; where the crease is
//! picked too, its own band is taken as well. While `F`'s rim survives, each corner is built by
//! itself (the turn, or the end on `F`). Once the band's foot on the wall lies below `F` all the
//! way round, that rim is gone and the band is one ring: no corner has an end to find, so this
//! route builds the ring.
//!
//! **Decided before the blend** ([`ahead`]), from closed forms. With heights measured from `F`
//! along its outward normal, the wall's radius `R - k z`, `S` at height `h` on the axis and
//! falling by `t`, the ball's radius `b`, `a = sqrt(1 + k^2)`, `q = sqrt(1 + t^2)`,
//! `H = h - b q` and `A = R - b a - k H`, the centre's distance from the axis at the azimuth of
//! sine `u` (1 where `S` is lowest) is `A / (1 - t k u)`, and the wall's foot is at
//! `H - t A u / (1 - t k u) + b k / a`. Its derivative in `u` is `-t A / (1 - t k u)^2`, so while
//! `A > 0` and `|t k| < 1` it is highest at `u = -1`. That height is enclosed by intervals, the
//! surfaces' places widened by the approximation tolerance; the ring is built only where the
//! whole enclosure lies below `F` by more than that tolerance. A straddling enclosure, the exact
//! tangency among them, keeps the corners' own path.
//!
//! **The ball** is the one the given body's plan rolls along the picked arc. An equal chamfer's
//! size is read at a station of the arc; read again on the whole ellipse it gives another ball.
//!
//! **Built** ([`ring`]): `F` deleted (the wall and `S` run on until they close), the whole rim
//! blended, and one prism along the crease taken away: what lies above `F`'s plane, and past
//! the crease's band where the crease is picked.
//!
//! **The largest size.** The band's foot on `S` is the centre's ellipse moved along `S`'s
//! normal. `S` is used up where that ellipse no longer reaches past the crease (past the
//! crease's own foot on `S` where it is picked), or where it closes to a point (`A = 0`),
//! whichever comes first ([`WholeRim::largest`]). A larger size is refused, naming that one. A
//! trace or a Boolean that refuses below it keeps its own cause.
//!
//! **Left to the other paths:** an end where `F`'s rim continues the picked edge within the
//! pin's fillet tangency and the crease is not picked (the square end of
//! [`crate::EndKind::AtSmooth`]), at every size; a wall that is not a cylinder or cone about
//! `F`'s normal; any other face of the body reaching into the prism.

// `!(x < bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::collections::BTreeSet;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, FaceSide, Operand, Origin, VertexId};
use scx_make::{Span, extrude};
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::{Section, Size as DefSize};

use crate::flat::line_of;
use crate::insert::{FitSite, blend_with, reported};
use crate::keep_features::{KeepError, carry_made, operand_origins};
use crate::plan::{Bend, Character, character, continues_at};
use crate::{
    BlendAsk, BlendOptions, Blended, Chamfer, InsertError, MadeBlend, MadeFace, PlanError,
};
use crate::{Planned, Size, Trace};

/// How far the prism reaches past what it takes, as a share of that part's own extent.
const PAST: f64 = 0.5;

/// A plane face's point and outward normal.
#[derive(Debug, Clone, Copy)]
struct Flat {
    at: Point3,
    out: Vec3,
}

/// The rim, its faces and their closed form (module docs).
#[derive(Debug, Clone)]
pub(crate) struct WholeRim {
    /// The flat end face `F`.
    end: FaceId,
    /// The slanted plane face `S`.
    slant: FaceId,
    /// The picked arc's edges.
    rim: Vec<EdgeId>,
    /// The rim's ask, and the crease's where it is picked.
    asks: (usize, Option<usize>),
    /// The crease's edge.
    crease: EdgeId,
    /// On the crease, on the plane through the axis square to it.
    at: Point3,
    /// `y` on `F` toward `S`, square to the crease, and `z` out of `F`.
    axes: [Vec3; 2],
    form: Form,
    /// The ball along the rim.
    ball: Ivl,
}

/// The closed form's numbers (module docs), lengths in mm.
#[derive(Debug, Clone, Copy)]
struct Form {
    /// The wall's radius at `F`.
    radius: Ivl,
    /// How much it narrows per mm of height.
    k: Ivl,
    /// `S`'s fall per mm along `y`.
    t: Ivl,
    /// `S`'s height on the axis.
    h: Ivl,
    /// The axis's place along `y` from the crease.
    axis: Ivl,
}

impl Form {
    fn roots(&self) -> (Ivl, Ivl) {
        let one = Ivl::from(1.0);
        (
            (one + self.k.square()).sqrt(),
            (one + self.t.square()).sqrt(),
        )
    }

    /// `A`, the centre's distance from the axis at `u = 0`.
    fn centre(&self, b: Ivl) -> Ivl {
        let (a, q) = self.roots();
        self.radius - b * a - self.k * (self.h - b * q)
    }

    /// The highest the wall's foot stands over `F`: at `u = -1`.
    fn wall_foot(&self, b: Ivl) -> Ivl {
        let (a, q) = self.roots();
        let one = Ivl::from(1.0);
        self.h - b * q + self.t * self.centre(b) / (one + self.t * self.k) + b * self.k / a
    }

    /// How far the foot on `S` reaches past the crease along `y`, at `u = 1`.
    fn slant_foot(&self, b: Ivl) -> Ivl {
        let (_, q) = self.roots();
        let one = Ivl::from(1.0);
        self.axis + self.centre(b) / (one - self.t * self.k) + b * self.t / q
    }
}

/// The plane of `f`, facing out of the material.
fn flat(body: &Brep, f: FaceId) -> Option<Flat> {
    let face = body.face(f)?;
    let Surface::Plane(p) = face.surface() else {
        return None;
    };
    let solid = |s: FaceSide| face.shell(s).region().is_solid();
    let sign = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => 1.0,
        (true, false) => -1.0,
        _ => return None,
    };
    Some(Flat {
        at: p.frame().origin(),
        out: Vec3::from(p.normal(Point2::new(0.0, 0.0))) * sign,
    })
}

fn faces_of(body: &Brep, e: EdgeId) -> Option<[FaceId; 2]> {
    let fs: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
    <[FaceId; 2]>::try_from(fs).ok()
}

/// The edges of a face of one loop.
fn loop_edges(body: &Brep, f: FaceId) -> Option<Vec<EdgeId>> {
    let mut loops = body.face(f)?.loops();
    let edges = loops.next()?.uses().map(|u| u.edge().id()).collect();
    loops.next().is_none().then_some(edges)
}

fn corners(b: Extent3d) -> [Point3; 8] {
    let (lo, hi) = (b.min(), b.max());
    core::array::from_fn(|i| {
        Point3::new(
            if i & 1 == 0 { lo.x } else { hi.x },
            if i & 2 == 0 { lo.y } else { hi.y },
            if i & 4 == 0 { lo.z } else { hi.z },
        )
    })
}

/// `x` within `by` either way.
fn about(x: f64, by: f64) -> Ivl {
    Ivl::from(x) + Ivl::new(-by, by)
}

/// The asks' one size: a round of one radius or an equal chamfer, else `None`.
fn size_of(asks: &[BlendAsk]) -> Option<&Size> {
    let first = asks.first()?;
    let taken = matches!(
        (&first.size, first.section),
        (Size::Radius(_), Section::Circle) | (Size::Chamfer(Chamfer::Equal(_)), Section::Chord)
    );
    (taken
        && asks
            .iter()
            .all(|a| a.size == first.size && a.section == first.section))
    .then_some(&first.size)
}

/// The rim whose band has swallowed its flat end face's sharp rim (module docs), or `None`.
///
/// # Errors
///
/// [`InsertError::TooLarge`] where the bands take the whole slanted face;
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub(crate) fn ahead(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Option<WholeRim>, InsertError> {
    // perf: PF7156: topology and the faces' kinds only on any other blend; where the shape is
    // this one, the picked edges' plan once more (its trace), for the ball
    let Some(size) = size_of(asks) else {
        return Ok(None);
    };
    let tolerance = cx.doc.resolution().approx();
    let tol = tolerance.mm();
    let Some(mut found) = shape(body, asks, tol) else {
        return Ok(None);
    };
    let mut budget = cx.budget();
    for &e in found.rim.iter().chain([&found.crease]) {
        match character(body, e, size.scale().mm(), &mut budget, cx.stop) {
            Ok(Character::Sharp(Bend::Convex)) => {}
            Err(PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(PlanError::Stopped) => return Err(InsertError::Stopped),
            _ => return Ok(None),
        }
    }
    let proofs = cx.settings.proofs;
    let plan = match crate::plan::plan_under(body, asks, tolerance, &mut budget, cx.stop, proofs) {
        Ok(p) => p,
        Err(PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(PlanError::Stopped) => return Err(InsertError::Stopped),
        // a plan that does not read: the blend answers, as before
        Err(_) => return Ok(None),
    };
    cx.scratch.note_charged(budget.used());
    // every run along the rim rolls one ball
    let mut ball: Option<Ivl> = None;
    for run in plan
        .chains()
        .iter()
        .filter_map(Planned::trace)
        .flat_map(Trace::runs)
        .filter(|r| found.rim.contains(&r.edge()))
    {
        let b = match run.blend().size() {
            DefSize::Constant(r) => Ivl::from(r.mm()),
            DefSize::Offsets([r, s]) => Ivl::from(r.mm()).hull(Ivl::from(s.mm())),
            _ => return Ok(None),
        };
        ball = Some(ball.map_or(b, |x| x.hull(b)));
    }
    let Some(ball) = ball.filter(|b| b.hi - b.lo <= tol) else {
        return Ok(None);
    };
    found.ball = ball;
    let form = &found.form;
    if !((Ivl::from(1.0) - (form.t * form.k).square()).lo > 0.0) {
        return Ok(None);
    }
    let centre = form.centre(ball);
    let left = form.slant_foot(ball) - found.crease_foot(size);
    if centre.hi <= 0.0 || (centre.lo > 0.0 && left.hi <= 0.0) {
        let edge = found.rim.first().copied().unwrap_or(found.crease);
        let Some((fits, at)) = found.largest(size) else {
            return Ok(None);
        };
        let site = Some(FitSite {
            face: found.slant,
            at: Some(at),
        });
        return Err(InsertError::too_large_at(edge, fits, site));
    }
    let gone = centre.lo > 0.0 && form.wall_foot(ball).hi < -tol;
    Ok((gone && found.alone(body, size)).then_some(found))
}

/// The shape, its ball not read yet: the topology, then the surfaces.
fn shape(body: &Brep, asks: &[BlendAsk], tol: f64) -> Option<WholeRim> {
    let picked: BTreeSet<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let ask_of = |e: EdgeId| asks.iter().position(|a| a.edges.contains(&e));
    // S: a plane face of one loop, all of it picked but at most its one edge onto a plane
    let first = *picked.first()?;
    let (slant, crease, end) = faces_of(body, first)?.into_iter().find_map(|s| {
        flat(body, s)?;
        let around = loop_edges(body, s)?;
        if around.len() < 2 || !picked.iter().all(|e| around.contains(e)) {
            return None;
        }
        let mut across = around.iter().filter_map(|&e| {
            let g = faces_of(body, e)?.into_iter().find(|g| *g != s)?;
            flat(body, g).map(|_| (e, g))
        });
        let (crease, end) = across.next()?;
        let rest =
            across.next().is_none() && around.iter().all(|e| *e == crease || picked.contains(e));
        rest.then_some((s, crease, end))
    })?;
    let rim: Vec<EdgeId> = picked.iter().copied().filter(|e| *e != crease).collect();
    let rim_ask = ask_of(*rim.first()?)?;
    let crease_ask = ask_of(crease);
    // F: one loop, the crease and its own rim with the wall
    let top = loop_edges(body, end)?;
    let own: Vec<EdgeId> = top.iter().copied().filter(|e| *e != crease).collect();
    if own.is_empty() {
        return None;
    }
    // the picks and the ends first: a square end stays one at every size
    if crease_ask.is_none() && ends_square(body, &rim, &own) {
        return None;
    }
    let mut walls: BTreeSet<FaceId> = BTreeSet::new();
    for (es, from) in [(&rim, slant), (&own, end)] {
        for &e in es {
            walls.insert(faces_of(body, e)?.into_iter().find(|g| *g != from)?);
        }
    }
    let (s, f) = (flat(body, slant)?, flat(body, end)?);
    let edge = body.edge(crease)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let (on, along) = line_of(curve, *interval, tol)?;
    let (centre, radius, k) = wall_of(body, &walls, f, tol)?;
    let y = Vec3::from(along.cross(f.out).normalized()?);
    let y = y * y.dot(s.out).signum();
    let (fall, rise) = (s.out.dot(y), s.out.dot(f.out));
    if !(fall > 0.0 && rise > 0.0) {
        return None;
    }
    let t = fall / rise;
    let at = on + along * ((centre - on).dot(along) / along.dot(along));
    let axis = (centre - at).dot(y);
    // a direction known to the tolerance over the wall's radius
    let turn = tol / radius;
    Some(WholeRim {
        end,
        slant,
        rim,
        asks: (rim_ask, crease_ask),
        crease,
        at,
        axes: [y, f.out],
        form: Form {
            radius: about(radius, tol),
            k: about(k, turn * (1.0 + k * k)),
            t: about(t, turn * (1.0 + t * t)),
            h: about(-t * axis, tol * (1.0 + t)),
            axis: about(axis, tol),
        },
        ball: Ivl::from(0.0),
    })
}

/// The one cylinder or cone about `f`'s normal the wall faces lie on: its axis at `f`, its radius
/// there and how much it narrows per mm out of `f`.
fn wall_of(body: &Brep, walls: &BTreeSet<FaceId>, f: Flat, tol: f64) -> Option<(Point3, f64, f64)> {
    let mut wall: Option<(Point3, f64, f64)> = None;
    for &w in walls {
        let (origin, axis, radius, slope) = match body.face(w)?.surface() {
            Surface::Cylinder(c) => (
                c.frame().origin(),
                Vec3::from(c.frame().z()),
                c.radius().mm(),
                0.0,
            ),
            Surface::Cone(c) => (
                c.frame().origin(),
                Vec3::from(c.frame().z()) * c.sense().sign(),
                c.radius().mm(),
                c.slope(),
            ),
            _ => return None,
        };
        let k = -slope * axis.dot(f.out).signum();
        let rise = (f.at - origin).dot(f.out);
        let here = (origin + f.out * rise, radius - k * rise, k);
        // square to F within the tolerance over the wall's radius
        if !(here.1 > tol && axis.cross(f.out).length() * here.1 <= tol) {
            return None;
        }
        match wall {
            None => wall = Some(here),
            Some((o, r, k)) => {
                let same = (o - here.0).length() <= tol
                    && (r - here.1).abs() <= tol
                    && (k - here.2).abs() * r <= tol;
                if !same {
                    return None;
                }
            }
        }
    }
    wall
}

/// Whether the picked arc runs on at an end into the flat's own rim, where its band ends square
/// ([`crate::EndKind::AtSmooth`]'s rule).
fn ends_square(body: &Brep, rim: &[EdgeId], own: &[EdgeId]) -> bool {
    let ends = |e: EdgeId| -> Vec<VertexId> {
        body.edge(e)
            .map_or_else(Vec::new, |x| vec![x.start().id(), x.end().id()])
    };
    rim.iter().any(|&e| {
        ends(e).into_iter().any(|v| {
            own.iter()
                .any(|&o| ends(o).contains(&v) && continues_at(body, e, o, v))
        })
    })
}

/// The prism's section, in `y` and `z` from the crease, and its half length along the crease.
struct Reach {
    /// The crease's band's setback along each face, 0 where the crease is not picked.
    setback: f64,
    far: f64,
    near: Point2,
    top: f64,
    half: f64,
}

impl WholeRim {
    /// The crease's band's setback along each face: 0 where the crease is not picked.
    fn setback(&self, size: &Size) -> f64 {
        match (self.asks.1, size) {
            (None, _) => 0.0,
            // the radius by the tangent of half the angle S turns down from F
            (_, Size::Radius(r)) => {
                let t = self.form.t.mid();
                r.mm() * t / (1.0 + (1.0 + t * t).sqrt())
            }
            (_, s) => s.scale().mm(),
        }
    }

    /// How far along `y` the crease's own foot on `S` stands.
    fn crease_foot(&self, size: &Size) -> Ivl {
        Ivl::from(self.setback(size)) / self.form.roots().1
    }

    /// The largest size that leaves some of `S`, and the point it closes to: each foot's place
    /// is linear in the size (the ball is in proportion to it).
    fn largest(&self, size: &Size) -> Option<(f64, Point3)> {
        let f = &self.form;
        let (b, zero) = (Ivl::from(self.ball.mid()), Ivl::from(0.0));
        // the share of this size at which a length going from `from` to `to` is zero
        let share = |from: f64, to: f64| (from > 0.0 && to < from).then(|| from / (from - to));
        let closes = share(f.centre(zero).mid(), f.centre(b).mid());
        let left = f.slant_foot(b) - self.crease_foot(size);
        let meets = share(f.slant_foot(zero).mid(), left.mid());
        let share = closes.into_iter().chain(meets).reduce(f64::min)?;
        let y = f.slant_foot(Ivl::from(self.ball.mid() * share)).mid();
        let [along, out] = self.axes;
        let at = self.at + along * y - out * (f.t.mid() * y);
        Some((size.scale().mm() * share, at))
    }

    /// The prism's extent: past the wall and `S` run on over `F`, and past the crease's band.
    fn reach(&self, size: &Size) -> Reach {
        let f = &self.form;
        let (r, k, t, h, axis) = (
            f.radius.mid(),
            f.k.mid(),
            f.t.mid(),
            f.h.mid(),
            f.axis.mid(),
        );
        let setback = self.setback(size);
        // where the wall and S meet at the back
        let back = (r - k * h) / (1.0 + t * k);
        let (wide, high) = (r.max(back), h + t * back);
        let pad = PAST * (wide + high.abs() + setback);
        let q = (1.0 + t * t).sqrt();
        let near = (setback + pad) / q;
        Reach {
            setback,
            far: (wide - axis).max(setback) + pad,
            near: Point2::new(near, -t * near),
            top: high.max(0.0) + pad,
            half: wide + pad,
        }
    }

    /// Whether no other face of the body reaches into the prism.
    fn alone(&self, body: &Brep, size: &Size) -> bool {
        let reach = self.reach(size);
        let [y, z] = self.axes;
        let x = y.cross(z);
        let mut own: BTreeSet<FaceId> = [self.end, self.slant].into_iter().collect();
        for e in self
            .rim
            .iter()
            .copied()
            .chain(loop_edges(body, self.end).unwrap_or_default())
        {
            own.extend(faces_of(body, e).into_iter().flatten());
        }
        body.faces().filter(|f| !own.contains(&f.id())).all(|f| {
            f.bounding_box().is_some_and(|b| {
                let ps = corners(b).map(|p| p - self.at);
                let apart = |d: Vec3, lo: f64, hi: f64| {
                    ps.iter().all(|p| p.dot(d) < lo) || ps.iter().all(|p| p.dot(d) > hi)
                };
                apart(x, -reach.half, reach.half)
                    || apart(y, -reach.far, reach.near.x)
                    || apart(z, reach.near.y, reach.top)
            })
        })
    }

    /// The prism along the crease: above `F`'s plane, and past the crease's band.
    fn prism(&self, ask: &BlendAsk, cx: &mut Cx<'_>) -> Result<Prism, InsertError> {
        let refuse = |cause: KeepError| InsertError::WholeRim {
            face: self.end,
            cause,
        };
        let reach = self.reach(&ask.size);
        let [y, z] = self.axes;
        let frame = Frame::new(self.at, y.cross(z), y).ok_or(InsertError::Full)?;
        let span = Span::new(Length::from_mm(-reach.half), Length::from_mm(reach.half));
        let t = self.form.t.mid();
        let q = (1.0 + t * t).sqrt();
        let s = reach.setback;
        // the band's feet on F and on S: both on the crease where it is not picked
        let (on_flat, on_slant) = (Point2::new(-s, 0.0), Point2::new(s / q, -s * t / q));
        let (far, top) = (-reach.far, reach.top);
        let turns = [
            on_slant,
            reach.near,
            Point2::new(reach.near.x, top),
            Point2::new(far, top),
            Point2::new(far, 0.0),
            on_flat,
        ];
        let mut sides: Vec<Segment> = turns
            .windows(2)
            .filter_map(|w| match *w {
                [a, b] => Some(Segment::line(a, b)),
                _ => None,
            })
            .collect();
        let resolution = cx.doc.resolution();
        let region = |sides: Vec<Segment>| {
            Region::new(sides, Vec::new(), resolution)
                .map_err(|e| refuse(KeepError::Make(e.into())))
        };
        let mut work = 0;
        let mut blend = None;
        if self.asks.1.is_some() {
            sides.push(match ask.size {
                Size::Radius(r) => {
                    Segment::arc(Point2::new(-s, -r.mm()), on_flat, on_slant, Sense::Reversed)
                }
                _ => Segment::line(on_flat, on_slant),
            });
            // the band's definition: the crease alone, between the same two planes
            let deep = 4.0 * ask.size.scale().mm().max(s);
            let low = -2.0 * deep * (1.0 + t);
            let wedge = [
                Point2::new(0.0, 0.0),
                Point2::new(-deep, 0.0),
                Point2::new(-deep, low),
                Point2::new(deep, low),
                Point2::new(deep, -t * deep),
            ];
            let sides = (0..wedge.len())
                .filter_map(|i| {
                    let (a, b) = (wedge.get(i)?, wedge.get((i + 1) % wedge.len())?);
                    Some(Segment::line(*a, *b))
                })
                .collect();
            let made = extrude(&region(sides)?, &frame, span, cx)
                .map_err(|e| refuse(KeepError::Make(e)))?;
            let walls = made.faces.walls.first().ok_or(InsertError::Full)?;
            let (Some(&f), Some(&g)) = (walls.first(), walls.last()) else {
                return Err(InsertError::Full);
            };
            let edge = crate::corner::shared_edge(&made.body, f, g).ok_or(InsertError::Full)?;
            let alone = BlendAsk {
                edges: vec![edge],
                size: ask.size.clone(),
                section: ask.section,
            };
            let done = blend_with(&made.body, &[alone], &BlendOptions::default(), cx)?;
            work += done.done.report.work;
            blend = done.made.first().map(|m| m.blend.clone());
        }
        let made =
            extrude(&region(sides)?, &frame, span, cx).map_err(|e| refuse(KeepError::Make(e)))?;
        let walls = made.faces.walls.first().ok_or(InsertError::Full)?;
        Ok(Prism {
            flat: *walls.get(4).ok_or(InsertError::Full)?,
            band: walls.get(5).copied().zip(blend),
            body: made.body,
            work,
        })
    }
}

/// The prism taken from the ring's body.
struct Prism {
    body: Brep,
    /// Its face on `F`'s plane.
    flat: FaceId,
    /// Its face on the crease's band, with the band's definition.
    band: Option<(FaceId, MadeBlend)>,
    work: u64,
}

/// The blend of `body` with the whole rim's band (module docs).
///
/// # Errors
///
/// [`InsertError::WholeRim`] where a step does not finish, and [`blend_with`]'s errors of the
/// body without the flat end face.
pub(crate) fn ring(
    body: &Brep,
    asks: &[BlendAsk],
    found: &WholeRim,
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let refuse = |cause: KeepError| InsertError::WholeRim {
        face: found.end,
        cause,
    };
    let (rim_ask, crease_ask) = found.asks;
    let ask = asks.get(rim_ask).ok_or(InsertError::Full)?;
    let open = scx_local::delete_faces(body, &[found.end], cx)
        .map_err(|e| refuse(KeepError::Delete(e)))?;
    // the arc's own ball, not the size read again on the whole ellipse
    let size = match ask.size {
        Size::Radius(r) => Size::Radius(r),
        _ => Size::Chamfer(Chamfer::Offsets {
            first: Length::from_mm(found.ball.mid()),
            second: Length::from_mm(found.ball.mid()),
            along: found.slant,
        }),
    };
    let whole = BlendAsk {
        edges: loop_edges(&open.body, found.slant).ok_or(InsertError::Full)?,
        size,
        section: ask.section,
    };
    let Blended {
        done,
        mut made,
        mut fills,
    } = blend_with(&open.body, &[whole], opts, cx)?;
    for m in &mut made {
        m.ask = rim_ask;
        if !found.rim.contains(&m.edge) {
            m.edge = found.rim.first().copied().unwrap_or(m.edge);
        }
    }
    // perf: PF7156: the end face's delete, the ring's blend, a prism and one Boolean, where the
    // corners refused before; where the crease is picked, its band alone on a wedge too
    let tool = found.prism(ask, cx)?;
    let cut = boolean(&done.body, &tool.body, BooleanOp::Subtract, cx)
        .map_err(|e| refuse(KeepError::Boolean(e)))?;
    let work = open.report.work + done.report.work + tool.work + cut.report.work;
    // the crease's band, read off the prism's face before its names go
    let band: Vec<MadeFace> = crease_ask
        .zip(tool.band)
        .map(|(ask, (face, blend))| {
            let from = Origin::Operand(Operand::from_raw(1), Entity::Face(face));
            let chain = made.iter().map(|m| m.chain + 1).max().unwrap_or(0);
            cut.changes
                .faces
                .created
                .iter()
                .filter(|(p, os)| cut.body.face(*p).is_some() && os.contains(from))
                .map(|(p, _)| MadeFace {
                    face: *p,
                    edge: found.crease,
                    chain,
                    ask,
                    blend: blend.clone(),
                })
                .collect()
        })
        .unwrap_or_default();
    let mapped = operand_origins(cut.changes, |e| match e {
        Entity::Face(f) if f == tool.flat => vec![Origin::Face(found.end)],
        _ => vec![Origin::Free],
    });
    carry_made(&mut made, &mut fills, &mapped, &cut.body);
    made.extend(band);
    let changes = open
        .changes
        .then(done.changes, &done.body, |o| o)
        .then(mapped, &cut.body, |o| o);
    let report = reported(&cut.body, work);
    Ok(Blended::new(
        Done::new(cut.body, changes, report),
        made,
        fills,
    ))
}
