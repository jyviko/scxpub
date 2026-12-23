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
//! **The ball** is a round's radius, and for an equal chamfer the one the given body's plan rolls
//! along the picked arc ([`planned_ball`]). A chamfer's size is read at a station of the arc; read
//! again on the whole ellipse it gives another ball.
//!
//! **Built** ([`ring`]): the wall and `S` run on over `F` until they close (a cap joined on, its
//! seam where the wall's is), the crease's old ends taken off the rim ([`one_rim`]: beside the
//! wall's seam they left a link the rail does not meet the seam on), the whole rim blended, and
//! what lies above `F`'s plane taken away; where the crease is picked, then the sliver past its
//! own band.
//!
//! **The largest size.** The band's foot on `S` is the centre's ellipse moved along `S`'s
//! normal. `S` is used up where that ellipse no longer reaches past the crease (past the
//! crease's own foot on `S` where it is picked), or where it closes to a point (`A = 0`),
//! whichever comes first ([`WholeRim::largest`]). A larger size is refused, naming that one less
//! the fit margin, or no size where the blend does not build it. A trace or a Boolean that refuses
//! below it keeps its own cause, but a trace that reads the ball as too large there is refused as
//! [`KeepError::Planes`], with no size.
//!
//! **Left to the other paths:** an end where `F`'s rim continues the picked edge within the
//! pin's fillet tangency and the crease is not picked (the square end of
//! [`crate::EndKind::AtSmooth`]), at every size; the wall's edge alone at a size the arc's own
//! plan refuses (a steep flat on a shaft, `tests/open_shaft_flat.rs`: the pin refuses those sizes
//! too, though the whole band's cut is a body there); a wall that is not a cylinder or cone about
//! `F`'s normal; any other face of the body reaching into the prism.

// `!(x < bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done};
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, FaceSide, Operand, Origin, VertexId,
};
use scx_make::{Span, extrude};
use scx_num::budget::Budget;
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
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
    TraceError,
};
use crate::{Planned, Size, Trace};

/// How far the prism reaches past what it takes, as a share of that part's own extent.
const PAST: f64 = 0.5;

/// The largest size a chamfer's ball is read at, as a share of the wall's radius at `F`.
const READ: f64 = 0.05;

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
    /// The axis at `F`, and the way to the wall's seam.
    wall: (Point3, Vec3),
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
    // this one, a chamfer's picked edges planned once more (their trace), for the ball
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
    let ball = match size {
        Size::Radius(r) if found.asks.1.is_some() => Some(Ivl::from(r.mm())),
        _ => planned_ball(body, asks, size, &found, &mut budget, cx)?,
    };
    cx.scratch.note_charged(budget.used());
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
        // the size named leaves a strip of `S`
        let fits = (fits - crate::plan::FIT_MARGIN * tol).max(0.0);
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
    let (centre, radius, k, seam) = wall_of(body, &walls, f, tol)?;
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
        wall: (centre, seam),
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
/// there, how much it narrows per mm out of `f`, and the way to its seam.
fn wall_of(
    body: &Brep,
    walls: &BTreeSet<FaceId>,
    f: Flat,
    tol: f64,
) -> Option<(Point3, f64, f64, Vec3)> {
    let mut wall: Option<(Point3, f64, f64, Vec3)> = None;
    for &w in walls {
        let (origin, axis, radius, slope, seam) = match body.face(w)?.surface() {
            Surface::Cylinder(c) => (
                c.frame().origin(),
                Vec3::from(c.frame().z()),
                c.radius().mm(),
                0.0,
                Vec3::from(c.frame().x()),
            ),
            Surface::Cone(c) => (
                c.frame().origin(),
                Vec3::from(c.frame().z()) * c.sense().sign(),
                c.radius().mm(),
                c.slope(),
                Vec3::from(c.frame().x()),
            ),
            _ => return None,
        };
        let k = -slope * axis.dot(f.out).signum();
        let rise = (f.at - origin).dot(f.out);
        let here = (origin + f.out * rise, radius - k * rise, k, seam);
        // square to F within the tolerance over the wall's radius
        if !(here.1 > tol && axis.cross(f.out).length() * here.1 <= tol) {
            return None;
        }
        match wall {
            None => wall = Some(here),
            Some((o, r, k, _)) => {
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
    /// The wall's radius where it and `S` close.
    closes: f64,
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
        let near = (r + axis).max(setback / q) + pad;
        Reach {
            setback,
            far: (wide - axis).max(setback) + pad,
            near: Point2::new(near, -t * near),
            closes: back,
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
                    || apart(z, -reach.setback, reach.top)
            })
        })
    }

    fn refuse(&self, cause: KeepError) -> InsertError {
        InsertError::WholeRim {
            face: self.end,
            cause,
        }
    }

    /// `e` of the whole rim's blend, a trace's reading of a ball too large named for what it is.
    /// The size is below [`Self::largest`], so `A > 0`: the wall's radius of curvature at the
    /// foot at `u`, `b + a A / (1 - t k u)`, is wider than the ball all the way round, and `S` is
    /// plane. No face is too tight for it. What fails is the trace's planes, square to the edge.
    fn off_planes(&self, e: InsertError) -> InsertError {
        match e {
            InsertError::Plan(PlanError::Trace {
                cause:
                    TraceError::TooTight { .. }
                    | TraceError::BallFolds { .. }
                    | TraceError::Folds { .. },
                ..
            }) if let Some(&edge) = self.rim.first() => self.refuse(KeepError::Planes { edge }),
            e => e,
        }
    }

    /// The prism on `turns`, in `y` and `z` from the crease, joined by lines, its last side
    /// `closing` where given.
    fn extruded(
        &self,
        turns: &[Point2],
        closing: Option<Segment>,
        half: f64,
        cx: &mut Cx<'_>,
    ) -> Result<(Brep, Vec<FaceId>), InsertError> {
        let [y, z] = self.axes;
        let frame = Frame::new(self.at, y.cross(z), y).ok_or(InsertError::Full)?;
        let mut sides: Vec<Segment> = turns
            .windows(2)
            .filter_map(|w| match *w {
                [a, b] => Some(Segment::line(a, b)),
                _ => None,
            })
            .collect();
        sides.extend(closing.or_else(|| Some(Segment::line(*turns.last()?, *turns.first()?))));
        let region = Region::new(sides, Vec::new(), cx.doc.resolution())
            .map_err(|e| self.refuse(KeepError::Make(e.into())))?;
        let span = Span::new(Length::from_mm(-half), Length::from_mm(half));
        let made =
            extrude(&region, &frame, span, cx).map_err(|e| self.refuse(KeepError::Make(e)))?;
        let walls = made.faces.walls.into_iter().next();
        Ok((made.body, walls.ok_or(InsertError::Full)?))
    }

    /// What the wall and `S` hold run on over `F`.
    fn cap(&self, reach: &Reach, cx: &mut Cx<'_>) -> Result<Brep, InsertError> {
        let (r, k, t) = (self.form.radius.mid(), self.form.k.mid(), self.form.t.mid());
        let (centre, seam) = self.wall;
        let up = Frame::new(centre, self.axes[1], seam).ok_or(InsertError::Full)?;
        // past where they close, short of a cone's apex
        let make = |e| self.refuse(KeepError::Make(e));
        let post = if k == 0.0 {
            scx_make::cylinder(&up, Length::from_mm(r), Length::from_mm(reach.top), cx)
                .map_err(make)?
                .body
        } else {
            let height = if k > 0.0 {
                reach.top.min((r - 0.5 * reach.closes) / k)
            } else {
                reach.top
            };
            let radii = [r, r - k * height].map(Length::from_mm);
            scx_make::cone(&up, radii, Length::from_mm(height), cx)
                .map_err(make)?
                .body
        };
        let high = 2.0 * reach.top + t * reach.far;
        let above = [
            Point2::new(-reach.far, t * reach.far),
            reach.near,
            Point2::new(reach.near.x, high),
            Point2::new(-reach.far, high),
        ];
        let (above, _) = self.extruded(&above, None, reach.half, cx)?;
        boolean(&post, &above, BooleanOp::Subtract, cx)
            .map(|d| d.body)
            .map_err(|e| self.refuse(KeepError::Boolean(e)))
    }

    /// The sliver the crease's band takes, its face on the band and the band's definition: the
    /// blend of the crease alone, between the same two planes.
    fn sliver(
        &self,
        ask: &BlendAsk,
        reach: &Reach,
        cx: &mut Cx<'_>,
    ) -> Result<(Brep, FaceId, Option<MadeBlend>), InsertError> {
        let t = self.form.t.mid();
        let q = (1.0 + t * t).sqrt();
        let s = reach.setback;
        let (on_flat, on_slant) = (Point2::new(-s, 0.0), Point2::new(s / q, -s * t / q));
        let band = match ask.size {
            Size::Radius(r) => {
                Segment::arc(Point2::new(-s, -r.mm()), on_flat, on_slant, Sense::Reversed)
            }
            _ => Segment::line(on_flat, on_slant),
        };
        let turns = [on_slant, Point2::new(0.0, 0.0), on_flat];
        let (body, walls) = self.extruded(&turns, Some(band), reach.half, cx)?;
        let face = *walls.last().ok_or(InsertError::Full)?;
        let deep = 4.0 * ask.size.scale().mm().max(s);
        let low = -2.0 * deep * (1.0 + t);
        let wedge = [
            Point2::new(0.0, 0.0),
            Point2::new(-deep, 0.0),
            Point2::new(-deep, low),
            Point2::new(deep, low),
            Point2::new(deep, -t * deep),
        ];
        let (wedge, sides) = self.extruded(&wedge, None, reach.half, cx)?;
        let (Some(&f), Some(&g)) = (sides.first(), sides.last()) else {
            return Err(InsertError::Full);
        };
        let alone = BlendAsk {
            edges: vec![crate::corner::shared_edge(&wedge, f, g).ok_or(InsertError::Full)?],
            size: ask.size.clone(),
            section: ask.section,
        };
        let made = blend_with(&wedge, &[alone], &BlendOptions::default(), cx)?.made;
        Ok((body, face, made.first().map(|m| m.blend.clone())))
    }
}

/// The ball `size` rolls along the picked arc, from the arc's own plan. An equal chamfer's is in
/// proportion to its size (the distance over the tangent of half the angle at the station), so
/// with the crease picked it is read at a size small against the wall ([`READ`]) and scaled: read
/// near the largest, the plan's trace refuses, and nothing would say why. With the wall's edge
/// alone it is read at the size asked, and `None` where that plan does not read: the sizes the
/// blend refuses there for the band's end past the flat's edge, naming the largest that ends on
/// it, stay refused so (a shaft's steep flat, `tests/open_shaft_flat.rs`). `None` too where the
/// arc's runs do not roll one ball.
fn planned_ball(
    body: &Brep,
    asks: &[BlendAsk],
    size: &Size,
    found: &WholeRim,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Ivl>, InsertError> {
    let asked = size.scale().mm();
    let read = if found.asks.1.is_some() {
        asked.min(READ * found.form.radius.mid())
    } else {
        asked
    };
    let small: Vec<BlendAsk> = asks
        .iter()
        .map(|a| BlendAsk {
            edges: a.edges.clone(),
            size: match size {
                Size::Radius(_) => Size::Radius(Length::from_mm(read)),
                _ => Size::Chamfer(Chamfer::Equal(Length::from_mm(read))),
            },
            section: a.section,
        })
        .collect();
    let (tolerance, proofs) = (cx.doc.resolution().approx(), cx.settings.proofs);
    let plan = match crate::plan::plan_under(body, &small, tolerance, budget, cx.stop, proofs) {
        Ok(p) => p,
        Err(PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(PlanError::Stopped) => return Err(InsertError::Stopped),
        // a plan that does not read: the blend answers, as before
        Err(_) => return Ok(None),
    };
    let mut ball: Option<Ivl> = None;
    for run in plan
        .chains()
        .iter()
        .filter_map(Planned::trace)
        .flat_map(Trace::runs)
        .filter(|r| found.rim.contains(&r.lead()))
    {
        let b = match run.blend().size() {
            DefSize::Constant(r) => Ivl::from(r.mm()),
            DefSize::Offsets([r, s]) => Ivl::from(r.mm()).hull(Ivl::from(s.mm())),
            _ => return Ok(None),
        };
        ball = Some(ball.map_or(b, |x| x.hull(b)));
    }
    Ok(ball.map(|b| b * Ivl::from(asked) / Ivl::from(read)))
}

/// The blend of `body` with the whole rim's band (module docs).
///
/// # Errors
///
/// [`InsertError::WholeRim`] where a step does not finish, and [`blend_with`]'s errors of the
/// body run on over the flat end face.
pub(crate) fn ring(
    body: &Brep,
    asks: &[BlendAsk],
    found: &WholeRim,
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let failed = |e| found.refuse(KeepError::Boolean(e));
    let (rim_ask, crease_ask) = found.asks;
    let ask = asks.get(rim_ask).ok_or(InsertError::Full)?;
    let reach = found.reach(&ask.size);
    let free = |c| operand_origins(c, |_| vec![Origin::Free]);
    // perf: PF7156: a cap and its union, the ring's blend and one cut, where the corners refused
    // before; where the crease is picked, its band alone on a wedge and a second cut too
    let cap = found.cap(&reach, cx)?;
    let open = boolean(body, &cap, BooleanOp::Union, cx).map_err(failed)?;
    let mut work = open.report.work;
    let opened = free(open.changes);
    let slant = descends(&open.body, &opened, found.slant).ok_or(InsertError::Full)?;
    // the crease's old ends part the whole ellipse: beside the wall's seam they leave a link
    // shorter than the rail's own step round the wall, and the rail meets the seam two links on
    let mut parted: Vec<VertexId> = loop_edges(&open.body, slant)
        .ok_or(InsertError::Full)?
        .iter()
        .filter_map(|&e| open.body.edge(e))
        .flat_map(|e| [e.start().id(), e.end().id()])
        .collect();
    parted.sort_unstable();
    parted.dedup();
    let (whole_body, joined) = one_rim(&open.body, &parted, cx).ok_or(InsertError::Full)?;
    let opened = opened.then(joined, &whole_body, |o| o);
    // the arc's own ball, not the size read again on the whole ellipse
    let size = match ask.size {
        Size::Radius(r) => Size::Radius(r),
        _ => Size::Chamfer(Chamfer::Offsets {
            first: Length::from_mm(found.ball.mid()),
            second: Length::from_mm(found.ball.mid()),
            along: slant,
        }),
    };
    let whole = BlendAsk {
        edges: loop_edges(&whole_body, slant).ok_or(InsertError::Full)?,
        size,
        section: ask.section,
    };
    let Blended {
        done,
        mut made,
        mut fills,
    } = blend_with(&whole_body, &[whole], opts, cx).map_err(|e| found.off_planes(e))?;
    work += done.report.work;
    for m in &mut made {
        m.ask = rim_ask;
        if !found.rim.contains(&m.edge) {
            m.edge = found.rim.first().copied().unwrap_or(m.edge);
        }
    }
    let over = [
        Point2::new(reach.near.x, 0.0),
        Point2::new(reach.near.x, reach.top),
        Point2::new(-reach.far, reach.top),
        Point2::new(-reach.far, 0.0),
    ];
    let (over, sides) = found.extruded(&over, None, reach.half, cx)?;
    let flat = *sides.last().ok_or(InsertError::Full)?;
    let cut = boolean(&done.body, &over, BooleanOp::Subtract, cx).map_err(failed)?;
    work += cut.report.work;
    // what is left of the flat stands for the flat
    let mapped = operand_origins(cut.changes, |e| match e {
        Entity::Face(f) if f == flat => vec![Origin::Face(found.end)],
        _ => vec![Origin::Free],
    });
    carry_made(&mut made, &mut fills, &mapped, &cut.body);
    let mut changes = opened
        .then(done.changes, &done.body, |o| o)
        .then(mapped, &cut.body, |o| o);
    let mut at = cut.body;
    if let Some(crease_ask) = crease_ask {
        let (sliver, face, blend) = found.sliver(ask, &reach, cx)?;
        let cut = boolean(&at, &sliver, BooleanOp::Subtract, cx).map_err(failed)?;
        work += cut.report.work;
        let from = Origin::Operand(Operand::from_raw(1), Entity::Face(face));
        let chain = made.iter().map(|m| m.chain + 1).max().unwrap_or(0);
        let band: Vec<FaceId> = cut
            .changes
            .faces
            .created
            .iter()
            .filter(|(p, os)| cut.body.face(*p).is_some() && os.contains(from))
            .map(|(p, _)| *p)
            .collect();
        let mapped = free(cut.changes);
        carry_made(&mut made, &mut fills, &mapped, &cut.body);
        for (face, blend) in band.into_iter().filter_map(|f| Some((f, blend.clone()?))) {
            made.push(MadeFace {
                face,
                edge: found.crease,
                chain,
                ask: crease_ask,
                blend,
            });
        }
        changes = changes.then(mapped, &cut.body, |o| o);
        at = cut.body;
    }
    let report = reported(&at, work);
    Ok(Blended::new(Done::new(at, changes, report), made, fills))
}

/// `body` with each vertex of `parted` that ends two edges only taken out, the two joined into
/// one. The body's own piece of the ellipse and the cap's come from two readings of the same wall
/// and plane, apart by rounding, and neither records an accuracy: the joined edge records how far
/// the kept curve lies from the other piece, a bound with no certificate. A vertex whose join is
/// refused stays.
fn one_rim(body: &Brep, parted: &[VertexId], cx: &Cx<'_>) -> Option<(Brep, Changes)> {
    let mut draft = body.edit();
    let record = |acc: Accuracy| {
        Arc::new(Recorded {
            acc,
            basis: Basis::Unproven(Cert {
                claim: Claim::CurveOnSurfaces,
                bound: acc.length(),
                method: Method::Interval,
                reads: Reads::NONE,
            }),
        })
    };
    let none = BTreeSet::new();
    for &v in parted {
        let pair: Vec<EdgeId> = body.vertex(v)?.edges().map(scx_brep::Edge::id).collect();
        if pair.len() != 2 || draft.join_edges_at(v, &none).is_ok() {
            continue;
        }
        let ends: Vec<EdgeId> = draft.vertex(v)?.edges().map(scx_brep::Edge::id).collect();
        let mut bare = Vec::with_capacity(2);
        for &e in &ends {
            let g = draft.edge_mut(e)?;
            if g.accuracy.is_none() {
                g.accuracy = Some(record(Accuracy::new(Length::from_mm(0.0))?));
                bare.push(e);
            }
        }
        match draft.join_curves_at(v, cx.doc) {
            Ok(j) if bare.len() == ends.len() => {
                let g = draft.edge_mut(j.survivor)?;
                let acc = g.accuracy.as_ref()?.acc;
                g.accuracy = Some(record(acc));
            }
            Ok(_) => {}
            Err(_) => {
                for e in bare {
                    draft.edge_mut(e)?.accuracy = None;
                }
            }
        }
    }
    draft.finish(cx.doc).ok()
}

/// The one face of `body` that `face` became.
fn descends(body: &Brep, changes: &Changes, face: FaceId) -> Option<FaceId> {
    if body.face(face).is_some() {
        return Some(face);
    }
    let mut made = changes
        .faces
        .created
        .iter()
        .filter(|(p, os)| body.face(*p).is_some() && os.contains(Origin::Face(face)))
        .map(|(p, _)| *p);
    made.next().filter(|_| made.next().is_none())
}
