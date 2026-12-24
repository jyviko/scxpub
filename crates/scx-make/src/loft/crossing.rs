// Written for solidcorex. Apache-2.0.
//! A solid loft whose skin crosses its own end face or itself between the sections (row
//! PF6872), read from the skin before any body is made. `super::lies_back` reads the sections;
//! here it is what the skin does between them:
//!
//! - **Through an end face.** The wall starts on an end section. A point of it that is in that
//!   section's plane again, inside the section and farther than the zone from its curve, is a
//!   point of the wall on the end face ([`LoftRefusal::BackThroughEnd`]).
//! - **Two walls that change places.** Along the rail two neighbouring walls share, with tangent
//!   `t` and the walls leaving it along `a` and `b`, `det(t, a, b)` has the sign of the angle
//!   from the one wall to the other. Where it changes sign with `a` and `b` on one side of the
//!   rail the angle goes through 0, not through a half turn: beside the rail the one wall is
//!   above the other before that place and below it after, so between the two they cross
//!   ([`LoftRefusal::WallsCross`]). The rail is read whole: `det(t, a, b)` and the side are
//!   polynomials along it, and a stretch is halved until each has one sign by its coefficients
//!   (read at 16 places a span, a change nearer a section than the stretch between two of
//!   them could be narrowed to was lost).
//! - **A straight wall that turns round**, its two neighbours proved to go through each other
//!   beside it ([`LoftRefusal::WallsCross`], [`super::reverse`]).
//! - **Shrunk to a segment.** A whole slice across the loft is within the zone of a line, clear of
//!   both ends and longer than a point. The closed curve runs along it there and back, so two parts
//!   of the wall meet all along it ([`LoftRefusal::Pinched`], [`super::slices`]).
//! - **Shrunk through the centre.** Where every slice is one shape scaled, the scale is followed
//!   from section to section ([`super::scale`]). Where it goes through 0 and back, the whole wall
//!   runs through its centre twice, for a lobe between that no section asks for
//!   ([`LoftRefusal::WallsCross`]). Where the sections themselves are turned half round to each
//!   other it goes through 0 once, and two solids share a point and nothing else: each is written
//!   with its own walls up to one vertex there, which is warned of
//!   ([`WarningKind::Pinched`](scx_brep::op::WarningKind::Pinched), PF7206). A narrow neck is
//!   built, and one that is not told from a point is too, and owes [`Owed::LoftNeck`] (PF7644).
//!
//! The pin builds such bodies, and its own check calls most of them valid
//! (`bug:loft-walls-cross-between-sections`).
//!
//! The other places are searched for by samples; a refusal is made only on what is proved at them from
//! the skin's control points in interval arithmetic, so a place not found, or found and left
//! open, is a loft built as before and no claim. Both ask for more than the zone, so that walls
//! that only touch are left alone. A wall flat within the zone becomes its plane, which need not
//! leave the rail as the skin does: its rails are passed over. A loft with marked folds
//! ([`Loft::with_folds`](super::Loft::with_folds)) is not read.

use scx_algo::bernstein::{Bernstein2, Bounded, Bounded3, Poly3};
use scx_num::budget::Stop;
use scx_num::cert::Owed;
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::bezier::bezier_spans;
use scx_nurbs::{Approach, CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::error::{Crossed, LoftDefect, LoftError, LoftRefusal};
use super::grid::mean;
use super::lies_back::{CapPlane, height};
use super::reverse::{narrowed, reversed};
use super::scale::{Scale, scale};
use super::slab::inside;
use super::slices::{Fault, faulty};
use super::touches::{Meets, meets};
use crate::error::MakeError;

/// How many parts of each stretch between two of the skin's own places are looked at, along the
/// sections for a wall that nears an end face.
const PARTS: u32 = 16;
/// How often a stretch of a rail is halved at most: the 52 that take a span to single steps of
/// its parameter.
const STEPS: u32 = 52;
/// How near its own section a wall is looked at that runs along the end face, in halvings.
const NEARER: usize = 12;

/// A loft's walls, as they are asked whether they cross.
pub(super) struct Walls<'a> {
    pub(super) skin: &'a NurbsSurface<3>,
    /// The rails, the ends of the skin among them; the first and the last are one where the
    /// sections are closed.
    pub(super) us: &'a [f64],
    /// The sections' parameters across the skin.
    pub(super) stations: &'a [f64],
    /// Whether the first section and the last are points.
    pub(super) points: [bool; 2],
}

/// Refuses a solid loft of closed sections `curves` whose skin is proved to cross an end face
/// ([`LoftRefusal::BackThroughEnd`]), to shrink to a segment between them ([`LoftRefusal::Pinched`]),
/// to turn inside out between level sections ([`LoftRefusal::TurnsOver`]),
/// or to have neighbouring walls that cross at the rail they share, or a wall that runs through its
/// own centre ([`LoftRefusal::WallsCross`]); the [module](self) has the rules. Gives the
/// loft's necks: where it is to be two solids that share a point, and what it owes.
///
/// `caps` are the unit normals of the end faces the walls may not come through, and `level` that of
/// the first section; a skin whose rows are not level in it is not read for turning over.
// perf: the heights of the skin's inner control points over each end plane, and two forms a
// span for each rail, halved only where one changes sign; more only for a skin that reaches an end
// plane between the sections (PF6872), and there only its spans near the end face (PF7656).
pub(super) fn crossing(
    walls: &Walls<'_>,
    curves: &CompatibleCurves<3>,
    caps: [Option<Vec3>; 2],
    level: Option<Vec3>,
    zone: f64,
    stop: &Stop,
) -> Result<Necks, LoftError> {
    let &Walls { skin, us, .. } = walls;
    let lost = || LoftError::Defect(LoftDefect::Matching);
    for (k, n) in [0, curves.count().saturating_sub(1)].into_iter().zip(caps) {
        let Some(n) = n else { continue };
        stop.check().map_err(LoftError::Stopped)?;
        let section = curves.curve(k).ok_or_else(lost)?;
        if let Some(cap) = CapPlane::new(&section, n)
            && through(skin, &section, &cap, k == 0, zone)
        {
            return Err(LoftError::Refused(LoftRefusal::BackThroughEnd));
        }
    }
    stop.check().map_err(LoftError::Stopped)?;
    let copies = centred(walls, zone)?;
    let neck = match faulty(skin, level, zone) {
        Some(Fault::Pinched(pinch)) if pinch.along => {
            return Err(LoftError::Refused(LoftRefusal::Pinched { at: pinch.at }));
        }
        Some(Fault::TurnsOver(at)) => {
            return Err(LoftError::Refused(LoftRefusal::TurnsOver { at }));
        }
        neck => neck.is_some(),
    };
    let on = rails(skin, us);
    let crossed = swapped(skin, us, &on, zone).or_else(|| reversed(skin, us, &on, zone));
    if let Some(at) = crossed {
        return Err(LoftError::Refused(LoftRefusal::WallsCross {
            at,
            how: Crossed::Walls,
        }));
    }
    Ok(Necks::of(copies, neck))
}

/// The necks of a loft that is not refused for them.
#[derive(Debug, Clone, PartialEq, Default)]
pub(super) struct Necks {
    /// Where across the sections the whole wall is one point, in order.
    pub(super) at: Vec<f64>,
    /// [`Owed::LoftNeck`] where one is left that is not decided, or is one point only within what
    /// the slices differ by from copies of one shape.
    pub(super) owed: Option<Owed>,
}

impl Necks {
    /// What the scale says, or `seen`, whether a slice was found within the zone of a point where
    /// there is no scale to ask.
    pub(super) fn of(copies: Option<Scale>, seen: bool) -> Self {
        let (at, open) = match copies {
            Some(Scale::Points { at, exact }) => (at, !exact),
            Some(Scale::Unsure(_)) => (Vec::new(), true),
            Some(_) => (Vec::new(), false),
            None => (Vec::new(), seen),
        };
        Self {
            at,
            owed: open.then_some(Owed::LoftNeck),
        }
    }
}

/// [`crossing`] for walls with no end faces, `round` where the sections are closed: refused where
/// they run through their centre, or those beside a straight one that turns round cross
/// ([`LoftRefusal::WallsCross`]).
///
/// An open sheet that is flat is not asked: where its sides cross it is refused by its width
/// ([`named`]).
pub(super) fn crossing_alone(
    walls: &Walls<'_>,
    round: bool,
    zone: f64,
) -> Result<Necks, LoftError> {
    let &Walls { skin, us, .. } = walls;
    if !round && flat(skin, 0, skin.points().nrows().saturating_sub(1), zone) {
        return Ok(Necks::default());
    }
    let found = Necks::of(centred(walls, zone)?, false);
    let turned = round
        .then(|| reversed(skin, us, &rails(skin, us), zone))
        .flatten();
    match turned {
        Some(at) => Err(LoftError::Refused(LoftRefusal::WallsCross {
            at,
            how: Crossed::Walls,
        })),
        None => Ok(found),
    }
}

/// What the scale of the slices of `walls` does between the sections, where they are copies of one
/// shape; refused where the wall is proved to run through its centre and back.
fn centred(walls: &Walls<'_>, zone: f64) -> Result<Option<Scale>, LoftError> {
    let found = scale(walls.skin, walls.stations, walls.points, zone);
    match found {
        Some(Scale::Crosses(v)) => Err(LoftError::Refused(LoftRefusal::WallsCross {
            at: [walls.us.first().copied().unwrap_or(0.0), v],
            how: Crossed::Centre,
        })),
        _ => Ok(found),
    }
}

/// Whether a point of `skin` off its first row (its last where not `first`) is proved on the end
/// face `section` bounds in the plane `cap`: within `zone` of the plane, and inside the section
/// farther than that from its curve.
fn through(
    skin: &NurbsSurface<3>,
    section: &NurbsCurve<3>,
    cap: &CapPlane,
    first: bool,
    zone: f64,
) -> bool {
    let rows = reaches(skin, cap);
    // The skin's rows but its own on the cap: all on one side of the plane, so is the wall.
    let own = if first {
        0
    } else {
        skin.points().ncols().saturating_sub(1)
    };
    let others = rows.iter().flatten().enumerate().filter(|&(i, _)| i != own);
    if let Some([high, ..]) = others.map(|(_, &r)| r).reduce(join)
        && (high.lo > zone || high.hi < -zone)
    {
        return false;
    }
    // A wall that leaves its section along the end face is on the face a way, not at one place.
    let dom = skin.domain();
    let (own, far) = if first {
        (dom.y_min(), dom.y_max())
    } else {
        (dom.y_max(), dom.y_min())
    };
    let beside: Vec<f64> = core::iter::successors(Some(0.5), |&part| Some(part * 0.5))
        .take(NEARER)
        .map(|part| own + (far - own) * part)
        .collect();
    let on = match (rows, reach_of(section, cap)) {
        (Some(rows), Some(face)) => stretches(skin, &rows, &face, zone),
        _ => vec![[dom.y_min(), dom.y_max()]],
    };
    on.into_iter().any(|[lo, hi]| {
        let beside: Vec<f64> = beside
            .iter()
            .copied()
            .filter(|v| (lo..=hi).contains(v))
            .collect();
        // A stretch that cannot be cut out is looked for on the skin itself.
        let piece = Extent2d::from_bounds(dom.x_min(), lo, dom.x_max(), hi)
            .and_then(|over| skin.restrict(&over).ok());
        let piece = piece.as_ref().unwrap_or(skin);
        lands([skin, piece], section, cap, &beside, zone)
    })
}

/// Bounds of the height over a plane, of x, of y and of z of some points.
type Reach = [Ivl; 4];

/// The bounds of both.
fn join(a: Reach, b: Reach) -> Reach {
    let ([a, b, c, d], [e, f, g, h]) = (a, b);
    [a.hull(e), b.hull(f), c.hull(g), d.hull(h)]
}

/// The [`Reach`] over `cap` of the control point `p`, and of the numerator over the weight that an
/// enclosure is read from (`stored`), which may be a rounding off it.
fn reach(p: [f64; 3], stored: Option<([f64; 3], f64)>, cap: &CapPlane) -> Reach {
    let [x, y, z] = p.map(Ivl::from);
    let at = stored.map_or([x, y, z], |(q, w)| {
        let [a, b, c] = q.map(|q| Ivl::from(q) / Ivl::from(w));
        [x.hull(a), y.hull(b), z.hull(c)]
    });
    let [x, y, z] = at;
    [height(at, cap.at, cap.n), x, y, z]
}

/// The [`Reach`] over `cap` of each row of control points of `skin` along the sections; `None`
/// where a weight is not positive, whose points hold no hull.
fn reaches(skin: &NurbsSurface<3>, cap: &CapPlane) -> Option<Vec<Reach>> {
    let (points, weighted) = (skin.points(), skin.weighted_points());
    let row = |j: usize| -> Option<Reach> {
        let one = |i: usize| -> Option<Reach> {
            let stored = match (weighted, skin.weights()) {
                (Some(q), Some(w)) => Some((*q.get(i, j)?, *w.get(i, j).filter(|&&w| w > 0.0)?)),
                _ => None,
            };
            Some(reach(*points.get(i, j)?, stored, cap))
        };
        (1..points.nrows()).try_fold(one(0)?, |held, i| Some(join(held, one(i)?)))
    };
    (0..points.ncols()).map(row).collect()
}

/// [`reaches`] of all of a curve.
fn reach_of(c: &NurbsCurve<3>, cap: &CapPlane) -> Option<Reach> {
    let (weighted, weights) = (c.weighted_points(), c.weights());
    let one = |(i, &p): (usize, &[f64; 3])| -> Option<Reach> {
        let stored = match (weighted, weights) {
            (Some(q), Some(w)) => Some((*q.get(i)?, *w.get(i).filter(|&&w| w > 0.0)?)),
            _ => None,
        };
        Some(reach(p, stored, cap))
    };
    let all: Option<Vec<Reach>> = c.points().iter().enumerate().map(one).collect();
    all?.into_iter().reduce(join)
}

/// Where across the sections `skin`, whose [`reaches`] are `rows`, may be on the end face of reach
/// `face`, in stretches of whole spans.
///
/// A span is in the hull of the control points it reads, so its height over the plane and its
/// coordinates are within the bounds of theirs. A point on the face ([`CapPlane::holds`], [`inside`])
/// is within `zone` of the plane and, along the normal, no farther than that from a point of the
/// hull of the section's curve. So a span whose bounds are proved more than twice `zone` from the
/// face's, in height or along an axis, has no such point. Any other is kept, one whose rounding
/// leaves it open too.
fn stretches(skin: &NurbsSurface<3>, rows: &[Reach], face: &Reach, zone: f64) -> Vec<[f64; 2]> {
    let near = |span: &[Reach]| {
        let held = span.iter().copied().reduce(join);
        let apart = |(&h, &f): (&Ivl, &Ivl)| (h - f).lo > 2.0 * zone || (f - h).lo > 2.0 * zone;
        !held.is_some_and(|held| held.iter().zip(face).any(apart))
    };
    // The span that begins at knot `i` reads the rows `i - degree ..= i`.
    let degree = skin.degree(ParamAxis::V);
    let begins = skin.knots(ParamAxis::V).iter().skip(degree);
    let mut out: Vec<[f64; 2]> = Vec::new();
    for (span, (&lo, &hi)) in rows
        .windows(degree + 1)
        .zip(begins.clone().zip(begins.skip(1)))
    {
        if lo < hi && near(span) {
            match out.last_mut() {
                Some(last) if last[1] == lo => last[1] = hi,
                _ => out.push([lo, hi]),
            }
        }
    }
    out
}

/// Whether a point of `whole` is proved on the end face `section` bounds in the plane `cap`
/// ([`through`]), looked for on `skin`, a stretch of it across the sections, and at `beside`.
fn lands(
    [whole, skin]: [&NurbsSurface<3>; 2],
    section: &NurbsCurve<3>,
    cap: &CapPlane,
    beside: &[f64],
    zone: f64,
) -> bool {
    // Where to look along the sections: the skin's knots, where a row of its control points
    // passes through the plane (the wall leaves the cap's edge along the cap there), and parts
    // of each stretch between two such places.
    let mut us = skin.knots(ParamAxis::U).to_vec();
    for i in 0..skin.points().ncols() {
        let points = skin.points().rows().filter_map(|l| l.get(i).copied());
        let weights = skin
            .weights()
            .map(|w| w.rows().filter_map(|l| l.get(i).copied()).collect());
        if let Ok(row) = NurbsCurve::new(
            skin.knot_vector(ParamAxis::U).clone(),
            points.collect(),
            weights,
        ) {
            us.extend(meets(&Meets::new(&row), (cap.at, cap.n), zone));
        }
    }
    us.sort_by(f64::total_cmp);
    us.dedup();
    let between: Vec<f64> = us
        .windows(2)
        .flat_map(|w| parts(w, PARTS).skip(1))
        .collect();
    let side = [Approach::Above; 2];
    us.into_iter().chain(between).any(|u| {
        skin.iso(ParamAxis::U, u).is_ok_and(|line| {
            meets(&Meets::new(&line), (cap.at, cap.n), zone)
                .into_iter()
                .chain(beside.iter().copied())
                .any(|v| {
                    cap.holds(whole.point_over([u, v].map(Ivl::from), side), zone)
                        .is_some_and(|(p, off)| inside(section, p, cap.n, zone + off))
                })
        })
    })
}

/// `count` places from the first of the two in `w`, the second left out.
pub(super) fn parts(w: &[f64], count: u32) -> impl Iterator<Item = f64> + use<> {
    let (a, b) = (
        w.first().copied().unwrap_or(0.0),
        w.last().copied().unwrap_or(0.0),
    );
    (0..count).map(move |i| a + (b - a) * f64::from(i) / f64::from(count))
}

/// The refusal `e` of walls alone, a flat one whose two rails cross by the one name it has in a
/// solid too: [`LoftRefusal::Folded`] is [`LoftRefusal::WallsCross`] where the wall's width is
/// proved to go through 0.
pub(super) fn named(e: MakeError, skin: &NurbsSurface<3>, us: &[f64], zone: f64) -> MakeError {
    let MakeError::Loft(LoftError::Refused(LoftRefusal::Folded { at: [u, _] })) = e else {
        return e;
    };
    match narrowed(skin, us, &rails(skin, us), u, zone) {
        Some(at) => LoftError::Refused(LoftRefusal::WallsCross {
            at,
            how: Crossed::Width,
        })
        .into(),
        None => e,
    }
}

/// The control line on each of the rails `us` of `skin`: the one whose point the row passes
/// through there.
fn rails(skin: &NurbsSurface<3>, us: &[f64]) -> Vec<Option<usize>> {
    let (knots, degree) = (skin.knots(ParamAxis::U), skin.degree(ParamAxis::U));
    let last = us.len().saturating_sub(1);
    let one = |(j, &u): (usize, &f64)| match j {
        0 => Some(0),
        j if j == last => skin.points().nrows().checked_sub(1),
        _ => {
            let i = knots.iter().position(|&k| k == u)?;
            let held = knots.iter().skip(i).take_while(|&&k| k == u).count();
            (held >= degree).then(|| i.checked_sub(1))?
        }
    };
    us.iter().enumerate().map(one).collect()
}

/// The place on a rail of `skin` at which the walls either side of it are proved to change
/// places through an angle of 0. `us` are the rails, the first and the last being one.
fn swapped(
    skin: &NurbsSurface<3>,
    us: &[f64],
    on: &[Option<usize>],
    zone: f64,
) -> Option<[f64; 2]> {
    let faces = us.len().checked_sub(1)?;
    let curved: Vec<bool> = on
        .windows(2)
        .map(|w| match *w {
            [Some(a), Some(b)] => !flat(skin, a, b, zone),
            _ => false,
        })
        .collect();
    let across = skin.knot_vector(ParamAxis::V);
    let line = |c: usize| line(skin, across, c);
    for (j, &u) in us.iter().take(faces).enumerate() {
        let before = (j + faces).checked_sub(1)? % faces;
        if !(curved.get(j).copied()? && curved.get(before).copied()?) {
            continue;
        }
        // The seam's rail is the first line and the last.
        let near = if j == 0 { on.last() } else { on.get(j) };
        let (Some(&Some(c)), Some(&Some(d))) = (on.get(j), near) else {
            continue;
        };
        let (Some(rail), Some(next), Some(prev)) = (
            line(c),
            line(c.checked_add(1)?),
            d.checked_sub(1).and_then(line),
        ) else {
            continue;
        };
        let rail = Rail {
            on: rail,
            next,
            prev,
        };
        if let Some(v) = rail.changes(zone) {
            return Some([u, v]);
        }
    }
    None
}

/// The curve of control line `c` of `skin`, along `across`.
pub(super) fn line(skin: &NurbsSurface<3>, across: &KnotVector, c: usize) -> Option<NurbsCurve<3>> {
    let points = skin.points().rows().nth(c)?.to_vec();
    let weights = match skin.weights() {
        Some(w) => Some(w.rows().nth(c)?.to_vec()),
        None => None,
    };
    NurbsCurve::new(across.clone(), points, weights).ok()
}

/// Whether the control lines `a..=b` of `skin` are within `zone` of one plane, as a wall that is
/// written as its plane is (`super::grid`).
fn flat(skin: &NurbsSurface<3>, a: usize, b: usize, zone: f64) -> bool {
    let points: Vec<Point3> = skin
        .points()
        .rows()
        .skip(a)
        .take((b + 1).saturating_sub(a))
        .flatten()
        .map(|&p| Point3::from_array(p))
        .collect();
    let longest = |it: &mut dyn Iterator<Item = Vec3>| {
        it.max_by(|p, q| p.length_squared().total_cmp(&q.length_squared()))
    };
    let middle = mean(&points);
    let Some(far) = longest(&mut points.iter().map(|&p| p - middle)) else {
        return true;
    };
    let Some(n) = longest(&mut points.iter().map(|&p| far.cross(p - middle)))
        .and_then(Vec3::normalized)
        .map(Vec3::from)
    else {
        return true;
    };
    points.iter().all(|&p| (p - middle).dot(n).abs() <= zone)
}

/// What [`Rail::change`] has read of a span so far.
struct Seen<'a> {
    /// The last place at which the walls stood clear of each other, which way round, and
    /// whether they are proved on one side of the rail since.
    last: Option<(f64, f64, bool)>,
    /// How many stretches were read, over all spans.
    stretches: &'a mut usize,
}

/// A rail as a curve across the sections, and the control lines beside it in the two walls that
/// share it: a wall leaves the rail toward its own.
struct Rail {
    on: NurbsCurve<3>,
    next: NurbsCurve<3>,
    prev: NurbsCurve<3>,
}

impl Rail {
    /// The rail's tangent at `v`, from `side` at a knot, and the ways to the lines beside it.
    fn frame(&self, v: Ivl, side: Approach) -> [[Ivl; 3]; 3] {
        let (p, [t]) = self.on.jet_over::<Ivl, 1>(v, side);
        let to = |c: &NurbsCurve<3>| less(c.point_over(v, side), p);
        [t, to(&self.next), to(&self.prev)]
    }

    /// Which way round the rail the walls stand at `v`, proved clear of each other: the sign of
    /// `det(t, a, b)` where the sine of the angle between them times the narrower one's width
    /// is more than `zone`; 0 for no answer.
    fn sign(&self, v: f64, side: Approach, zone: f64) -> f64 {
        let [t, a, b] = self.frame(Ivl::from(v), side);
        let det = dot(t, cross(a, b));
        let wide = Ivl::from(length(a).hi.max(length(b).hi));
        let least = (Ivl::from(zone) * length(t) * wide).hi;
        if det.lo > least {
            1.0
        } else if det.hi < -least {
            -1.0
        } else {
            0.0
        }
    }

    /// The rail's spans across the sections, each with its two ends and the two forms the walls'
    /// places are read from, with their rounding ([`Bounded`]). With `(X, W)` the rail's
    /// homogeneous points and `(X_n, W_n)`, `(X_p, W_p)` the lines' beside it, `t~ = X' W − X W'`,
    /// `a~ = X_n W − X W_n` and `b~ = X_p W − X W_p` are the tangent and the ways to the two
    /// lines, each times positive weights. `order = det(t~, a~, b~)` has the sign of the angle
    /// from the one wall to the other; `beside = (a~·b~)(t~·t~) − (a~·t~)(b~·t~)` is above 0
    /// where the walls leave the rail less than a quarter turn apart.
    fn turns(&self) -> Option<Vec<([f64; 2], Bounded, Bounded)>> {
        let ends: Vec<f64> = self
            .on
            .knot_vector()
            .breakpoints()
            .map(|(t, _)| t)
            .collect();
        let forms = |c: &NurbsCurve<3>| -> Option<Vec<(Bounded3, Bounded)>> {
            // A span's points are convex combinations of the curve's, a level for each knot
            // put in: at most the degree.
            let levels = c.degree();
            bezier_spans(c)?
                .iter()
                .map(|span| {
                    let one = |k: usize| -> Option<Bounded> {
                        let c: Vec<f64> = span
                            .iter()
                            .map(|(p, w)| if k < 3 { p.get(k).copied() } else { Some(*w) })
                            .collect::<Option<_>>()?;
                        let f = Bernstein2::new(c.len().checked_sub(1)?, 0, c).ok()?;
                        let err = gamma(levels) * f.max_abs_coefficient();
                        Some(Bounded { f, err })
                    };
                    Some((Poly3::new(one(0)?, one(1)?, one(2)?), one(3)?))
                })
                .collect()
        };
        let (on, next, prev) = (forms(&self.on)?, forms(&self.next)?, forms(&self.prev)?);
        if on.len() + 1 != ends.len() || next.len() != on.len() || prev.len() != on.len() {
            return None;
        }
        on.iter()
            .zip(next.iter().zip(&prev))
            .zip(ends.windows(2))
            .map(|(((x, w), ((xn, wn), (xp, wp))), ends)| {
                let &[lo, hi] = ends else { return None };
                let along = x
                    .deriv_u()
                    .mul_each(w)
                    .ok()?
                    .sub(&x.mul_each(&w.deriv_u()).ok()?)
                    .ok()?;
                let to = |y: &Bounded3, v: &Bounded| -> Option<Bounded3> {
                    y.mul_each(w).ok()?.sub(&x.mul_each(v).ok()?).ok()
                };
                let (a, b) = (to(xn, wn)?, to(xp, wp)?);
                let order = along.dot(&a.cross(&b).ok()?).ok()?;
                let beside = a
                    .dot(&b)
                    .ok()?
                    .mul(&along.dot(&along).ok()?)
                    .ok()?
                    .sub(&a.dot(&along).ok()?.mul(&b.dot(&along).ok()?).ok()?)
                    .ok()?;
                Some(([lo, hi], order, beside))
            })
            .collect()
    }

    /// Where along the rail the walls are proved to change places through an angle of 0: clear
    /// of each other at two places ([`sign`](Self::sign)), the other way round at the second,
    /// and on one side of the rail all the way between them.
    ///
    /// Each span is read whole, from its two forms' coefficients ([`turns`](Self::turns)): a
    /// stretch is halved until each form has one sign over it (every coefficient past its
    /// bound), or is 0 to its rounding, or the stretch is one step of the parameter. So a change
    /// is found however near a span's end it is, and where neither form changes sign the span
    /// is one stretch.
    ///
    /// The work is bounded: no stretch is halved more than [`STEPS`] times, and only one that
    /// holds a change of sign of a form is halved, so a span has at most `2 STEPS` stretches for
    /// each root of its two forms, of degrees `6 q − 1` and `8 q − 2` for a rail of degree `q`.
    fn changes(&self, zone: f64) -> Option<f64> {
        self.read(zone).0
    }

    /// [`changes`](Self::changes), with the number of stretches read.
    fn read(&self, zone: f64) -> (Option<f64>, usize) {
        let mut stretches = 0;
        let Some(turns) = self.turns() else {
            return (None, 0);
        };
        let at = turns.into_iter().find_map(|(ends, order, beside)| {
            let mut seen = Seen {
                last: None,
                stretches: &mut stretches,
            };
            self.change(&order, &beside, ends, 0, zone, &mut seen)
        });
        (at, stretches)
    }

    /// [`changes`](Self::changes) over the stretch `[a, b]` of a span, `order` and `beside`
    /// the span's forms over it, after the stretches before it left `seen`.
    fn change(
        &self,
        order: &Bounded,
        beside: &Bounded,
        [a, b]: [f64; 2],
        halvings: u32,
        zone: f64,
        seen: &mut Seen<'_>,
    ) -> Option<f64> {
        // 1 or -1 where every coefficient is past the bound that way, 0 where all are within
        // it; `None` where the form may change sign.
        let sign = |f: &Bounded| -> Option<f64> {
            let (lo, hi) = (f.f.min_coefficient(), f.f.max_coefficient());
            if lo > f.err {
                Some(1.0)
            } else if hi < -f.err {
                Some(-1.0)
            } else if lo >= -f.err && hi <= f.err {
                Some(0.0)
            } else {
                None
            }
        };
        let mid = f64::midpoint(a, b);
        let (turn, side) = (sign(order), sign(beside));
        if (turn.is_none() || side.is_none()) && halvings < STEPS && a < mid && mid < b {
            let ([o0, o1], [s0, s1]) = (order.halves_u(), beside.halves_u());
            return self
                .change(&o0, &s0, [a, mid], halvings + 1, zone, seen)
                .or_else(|| self.change(&o1, &s1, [mid, b], halvings + 1, zone, seen));
        }
        *seen.stretches += 1;
        // A place where the walls stand clear: a change where they stood clear the other way
        // round before it and on one side of the rail since.
        let at = |last: &mut Option<(f64, f64, bool)>, v: f64, from: Approach| -> Option<f64> {
            let now = self.sign(v, from, zone);
            if now == 0.0 {
                return None;
            }
            if let Some((before, was, together)) = *last
                && together
                && was * now < 0.0
            {
                return Some(f64::midpoint(before, v));
            }
            *last = Some((v, now, true));
            None
        };
        if let Some(found) = at(&mut seen.last, a, Approach::Above) {
            return Some(found);
        }
        if let Some((_, _, together)) = seen.last.as_mut() {
            *together &= side == Some(1.0);
        }
        at(&mut seen.last, b, Approach::Below)
    }
}

pub(super) fn less([a, b, c]: [Ivl; 3], [x, y, z]: [Ivl; 3]) -> [Ivl; 3] {
    [a - x, b - y, c - z]
}

pub(super) fn dot([a, b, c]: [Ivl; 3], [x, y, z]: [Ivl; 3]) -> Ivl {
    a * x + b * y + c * z
}

pub(super) fn cross([a, b, c]: [Ivl; 3], [x, y, z]: [Ivl; 3]) -> [Ivl; 3] {
    [b * z - c * y, c * x - a * z, a * y - b * x]
}

pub(super) fn length([a, b, c]: [Ivl; 3]) -> Ivl {
    (a.square() + b.square() + c.square()).sqrt()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_nurbs_surface::Net;

    use super::*;

    type P = [f64; 3];

    /// Lines over halves of [0, 1] through `points`.
    fn bent(points: [P; 3]) -> NurbsCurve<3> {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
        NurbsCurve::new(knots, points.to_vec(), None).unwrap()
    }

    /// The rail through `on`, its walls' lines `next` and `prev` off it there.
    fn rail(on: [P; 3], next: [P; 3], prev: [P; 3]) -> Rail {
        let off = |by: [P; 3]| {
            let mut at = on;
            for (p, d) in at.iter_mut().zip(by) {
                for (x, d) in p.iter_mut().zip(d) {
                    *x += d;
                }
            }
            bent(at)
        };
        Rail {
            on: bent(on),
            next: off(next),
            prev: off(prev),
        }
    }

    /// At a corner of the rail the tangent turns at once, and `det(t, a, b)` with it: on neither
    /// side of it do the walls change places. On a straight rail they do where the one's line
    /// passes the other's.
    #[test]
    fn walls_that_keep_their_places_either_side_of_a_corner_do_not_cross_at_it() {
        let (a, b) = ([1.0, 0.0, 0.0], [1.0, 1.0, 0.0]);
        let up = [0.0, 0.0, 1.0];
        let corner = rail([[0.0; 3], up, [0.3, 0.0, 0.0]], [a; 3], [b; 3]);
        let sides = [Approach::Below, Approach::Above].map(|side| corner.sign(0.5, side, 1.0e-5));
        assert!(sides[0] * sides[1] < 0.0, "{sides:?}");
        assert_eq!(corner.changes(1.0e-5), None);

        let straight = [[0.0; 3], up, [0.0, 0.0, 2.0]];
        let passed = rail(straight, [a; 3], [b, b, [1.0, -1.0, 0.0]]);
        let at = passed.changes(1.0e-5).unwrap();
        assert!((0.7..0.8).contains(&at), "{at}");
        assert_eq!(rail(straight, [a; 3], [b; 3]).changes(1.0e-5), None);
    }

    /// A rail whose walls keep their places is read as one stretch a span (it was read at 16
    /// places a span); one whose walls change places is halved toward the change only, and a
    /// change a millionth of the way up a span is found.
    #[test]
    fn a_rail_is_read_whole_and_halved_only_at_a_change() {
        let (a, b) = ([1.0, 0.0, 0.0], [1.0, 1.0, 0.0]);
        let straight = [[0.0; 3], [0.0, 0.0, 1.0], [0.0, 0.0, 2.0]];
        assert_eq!(rail(straight, [a; 3], [b; 3]).read(1.0e-5), (None, 2));
        let (at, stretches) = rail(straight, [a; 3], [b, b, [1.0, -1.0, 0.0]]).read(1.0e-5);
        assert!(
            (0.7..0.8).contains(&at.unwrap()) && stretches <= 2 + 2 * 52,
            "{stretches}"
        );
        // the second wall's line starts 1e-6 to one side of the first's and ends far to the other
        let near = rail(
            straight,
            [a; 3],
            [[1.0, 1.0e-6, 0.0], [1.0, -1.0, 0.0], [1.0, -1.0, 0.0]],
        );
        let (at, stretches) = near.read(1.0e-9);
        assert!(
            at.unwrap() < 1.0e-5 && stretches <= 2 + 2 * 52,
            "{at:?} {stretches}"
        );
    }

    /// A square tube of straight spans up from its end face, over, down beside the face and
    /// under it: of its spans only the first comes near the face. One more, thinner, up through
    /// the face is found there though it is the last.
    #[test]
    fn a_wall_is_looked_for_on_its_end_face_only_where_a_span_comes_near_it() {
        let tube = |at: &[(P, f64)]| {
            let ring = [
                [1.0, 1.0],
                [-1.0, 1.0],
                [-1.0, -1.0],
                [1.0, -1.0],
                [1.0, 1.0],
            ];
            let points = ring.iter().flat_map(|[x, y]| {
                at.iter()
                    .map(move |([a, b, c], r)| [a + r * x, b + r * y, *c])
            });
            let knots = |n: u32| {
                let inner = (0..n).map(f64::from);
                let ends = [0.0].into_iter().chain(inner).chain([f64::from(n - 1)]);
                KnotVector::new(1, ends.collect()).unwrap()
            };
            let across = u32::try_from(at.len()).unwrap();
            let net = Net::new(ring.len(), at.len(), points.collect()).unwrap();
            NurbsSurface::new(knots(5), knots(across), net, None).unwrap()
        };
        let read = |skin: &NurbsSurface<3>| {
            let zone = 1.0e-5;
            let section = skin.iso(ParamAxis::V, 0.0).unwrap();
            let cap = CapPlane::new(&section, Vec3::Z).unwrap();
            let face = reach_of(&section, &cap).unwrap();
            let on = stretches(skin, &reaches(skin, &cap).unwrap(), &face, zone);
            (on, through(skin, &section, &cap, true, zone))
        };
        let mut at = vec![
            ([0.0, 0.0, 0.0], 1.0),
            ([0.0, 0.0, 3.0], 1.0),
            ([5.0, 0.0, 3.0], 1.0),
            ([5.0, 0.0, -3.0], 1.0),
            ([0.0, 0.0, -3.0], 0.2),
        ];
        assert_eq!(read(&tube(&at)), (vec![[0.0, 1.0]], false));
        at.push(([0.0, 0.0, 3.0], 0.2));
        assert_eq!(read(&tube(&at)), (vec![[0.0, 1.0], [4.0, 5.0]], true));
    }

    /// Two rows so far off that a coordinate less the cap's is rounded to itself, with a span
    /// between them that crosses the middle of the face: read in `f64` its corners are all more
    /// than twice the zone above the plane. It is kept, at that size and at a 2048th of it.
    #[test]
    fn a_span_whose_height_is_lost_to_rounding_is_still_looked_at() {
        for scale in [1.0, 1.0 / 2048.0] {
            let zone = 1.0e-5 * scale;
            let d = 1.0 / 16384.0;
            let (e, far) = (3.0 / 131_072.0, 3.0 * 549_755_813_888.0);
            let cap = [[d, 0.0, -d], [0.0, d, -d], [-d, 0.0, d], [0.0, -d, d]];
            let square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
            let round = cap.into_iter().zip(square).cycle().take(5);
            let points = round.flat_map(|([x, y, z], [i, j])| {
                let off = |s: f64| [s * far + i, -s * far + j, s * e];
                [[x, y, z], [x, y, z - 1.0], off(-1.0), off(1.0)]
            });
            let points = points.map(|p| p.map(|c| c * scale)).collect();
            let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
            let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap();
            let net = Net::new(5, 4, points).unwrap();
            let skin = NurbsSurface::new(along, across, net, None).unwrap();
            let n = Vec3::from(Vec3::new(1.0, 1.0, 1.0).normalized().unwrap());
            // In `f64`, the span's corners against the plane.
            let at = Point3::new(d * scale, 0.0, -d * scale);
            let high = skin.points().rows().flat_map(|r| r.iter().skip(2));
            let least = high
                .map(|&p| (Point3::from_array(p) - at).dot(n))
                .fold(f64::INFINITY, f64::min);
            assert!(least > 2.0 * zone, "{least}");

            let section = skin.iso(ParamAxis::V, 0.0).unwrap();
            let cap = CapPlane::new(&section, n).unwrap();
            let face = reach_of(&section, &cap).unwrap();
            let on = stretches(&skin, &reaches(&skin, &cap).unwrap(), &face, zone);
            assert!(on.iter().any(|&[lo, hi]| lo <= 2.0 && 3.0 <= hi), "{on:?}");
        }
    }
}
