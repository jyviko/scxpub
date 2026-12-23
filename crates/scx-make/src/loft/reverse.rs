// Written for solidcorex. Apache-2.0.
//! A straight wall of a loft that turns round between the sections (PF7471, solidcore's
//! `refuse_crossing_walls`, #30969): its two rails pass through each other, and so do the walls
//! beside it where both leave it to one side.
//!
//! Let the wall lie along one direction `d` in every slice across the skin, so that its rails `a`
//! and `b` differ by a multiple of `d` only, its signed width `(b - a) . d`. Seen along `d` the
//! two rails are one curve `q(v)`. The wall beyond either rail leaves `q` toward its first control
//! line `c` off the wall's line: the ones before it lie on `q`, so `c` leads. The triple
//! product of `q'`, `d` and that way tells the side of `q`. Where it has no zero and one sign for
//! both walls all along `[v0, v1]`, both walls are graphs over the same strip beside `q`, their
//! heights along `d`. The difference of the two heights tends to the width on `q`, so where the
//! width is positive at `v0` and negative at `v1` it is 0 between them along every line of the
//! strip near enough to `q`: the walls cross there. Where the two leave to opposite sides, as at a
//! step whose corner moves past the wall below it, they never meet beside `q` and nothing is wrong.
//!
//! Unlike the pin, which reads a wall along a coordinate axis at 32 places, this reads any
//! direction, and asks for both walls' sides between the two places too, not at them only.
//! Samples say where to look; the widths and sides are interval enclosures, the straightness is
//! read on the control points up to their rounding.

use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::crossing::{cross, dot, length, less, line, parts};
use super::touches::{Meets, turns};

/// How many parts of each span across the sections a wall's width is read in, besides the places
/// where it is least or most.
const PARTS: u32 = 16;
/// How often a stretch is halved to prove both walls on one side all along it.
const HALVED: u32 = 4;
/// How often the stretch is halved toward the turn while that is not proved.
const NEARER: usize = 12;
/// The rounding of a control point's reading, over the net's reach, with room to spare.
const ROUNDING: f64 = 1.0e-12;

/// The place on `skin` at which a straight wall is proved to turn round with both its neighbours
/// to one side of it. `us` are the rails, the first and the last being one, and `on` the control
/// line on each. Walls in one line with each other are read as one.
pub(super) fn reversed(
    skin: &NurbsSurface<3>,
    us: &[f64],
    on: &[Option<usize>],
    zone: f64,
) -> Option<[f64; 2]> {
    let net = Net::new(skin)?;
    let walls: Vec<Option<[usize; 2]>> = on
        .windows(2)
        .map(|w| match *w {
            [Some(a), Some(b)] if a < b => Some([a, b]),
            _ => None,
        })
        .collect();
    let faces = walls.len();
    let ways: Vec<Option<Vec3>> = walls.iter().map(|w| net.straight((*w)?)).collect();
    // The way `d` of a wall that goes on in the line of the one before it.
    let goes_on = |j: usize, d: Vec3| {
        let wall = walls.get(j).copied().flatten()?;
        ways.get(j).copied().flatten()?;
        Some((wall[0]..=wall[1]).all(|c| net.off(wall[0], c, d) <= net.noise))
    };
    for (j, d) in ways.iter().enumerate() {
        let Some(d) = *d else { continue };
        let before = (j + faces - 1) % faces;
        if goes_on(before, d) == Some(true) {
            continue;
        }
        let last = (0..faces)
            .map(|k| (j + k) % faces)
            .take_while(|&k| goes_on(k, d) == Some(true))
            .last();
        let Some(last) = last.filter(|&k| (k + 1) % faces != j) else {
            continue;
        };
        let after = (last + 1) % faces;
        let (Some(Some([a, _])), Some(Some([_, b]))) = (walls.get(j), walls.get(last)) else {
            continue;
        };
        let (Some(Some([p, q])), Some(Some([r, s]))) = (walls.get(before), walls.get(after)) else {
            continue;
        };
        // The first control line of each wall beside this one that is off its line.
        let net = &net;
        let off = |from: usize| move |c: &usize| net.off(from, *c, d) > net.noise;
        let (back, on) = ((*p..=*q).rev().find(off(*q)), (*r..=*s).find(off(*r)));
        let (Some(back), Some(on)) = (back, on) else {
            continue;
        };
        let turn = Turn {
            wall: Width {
                rails: [net.lines.get(*a)?, net.lines.get(*b)?],
                d,
            },
            leaves: [net.lines.get(back)?, net.lines.get(on)?],
            noise: net.noise,
        };
        // perf: only a wall some of whose control widths are negative and some positive is searched:
        // the width is a mean of them, of positive weights. Searching every
        // straight wall made a loft through 64 sections cost three times as much.
        if !turn.wall.may_turn() {
            continue;
        }
        if let Some(v) = turn.place(zone) {
            return Some([us.get(j).copied()?, v]);
        }
    }
    None
}

/// Where the straight wall of `skin` from the rail `u` on is proved to have a width that goes
/// through 0, whatever is beside it.
pub(super) fn narrowed(
    skin: &NurbsSurface<3>,
    us: &[f64],
    on: &[Option<usize>],
    u: f64,
    zone: f64,
) -> Option<[f64; 2]> {
    let net = Net::new(skin)?;
    let j = us.iter().position(|x| x.total_cmp(&u).is_eq())?;
    let (a, b) = ((*on.get(j)?)?, (*on.get(j + 1)?)?);
    let d = net.straight([a, b])?;
    let rails = [net.lines.get(a)?, net.lines.get(b)?];
    let wall = Width { rails, d };
    let signs = wall
        .places()
        .into_iter()
        .filter_map(|v| Some((v, wall.clear(v, zone)?)));
    let signs: Vec<(f64, bool)> = signs.collect();
    signs.windows(2).find_map(|w| match *w {
        [(p, x), (q, y)] if x != y => Some([u, f64::midpoint(p, q)]),
        _ => None,
    })
}

/// A skin's control lines across the sections.
struct Net {
    lines: Vec<NurbsCurve<3>>,
    /// How far off a line a control point may be by rounding.
    noise: f64,
}

impl Net {
    /// `None` for a skin with a weight that is not positive.
    fn new(skin: &NurbsSurface<3>) -> Option<Self> {
        let positive = skin
            .weights()
            .is_none_or(|w| w.points().iter().all(|&w| w > 0.0));
        let across = skin.knot_vector(ParamAxis::V);
        let count = positive.then(|| skin.points().nrows())?;
        let lines: Option<Vec<_>> = (0..count).map(|c| line(skin, across, c)).collect();
        let reach = skin
            .points()
            .points()
            .iter()
            .flatten()
            .fold(0.0_f64, |m, x| m.max(x.abs()));
        Some(Self {
            lines: lines?,
            noise: reach * ROUNDING,
        })
    }

    /// The most that control line `c` differs from line `a` square to `d`; infinite where their
    /// weights do not go alike, so that equal control points are not equal lines.
    fn off(&self, a: usize, c: usize, d: Vec3) -> f64 {
        let (Some(p), Some(q)) = (self.lines.get(a), self.lines.get(c)) else {
            return f64::INFINITY;
        };
        if !alike(p.weights(), q.weights()) {
            return f64::INFINITY;
        }
        p.points()
            .iter()
            .zip(q.points())
            .map(|(&p, &q)| {
                (Point3::from_array(q) - Point3::from_array(p))
                    .cross(d)
                    .length()
            })
            .fold(0.0, f64::max)
    }

    /// The one direction the wall of control lines `a..=b` lies along in every slice.
    fn straight(&self, [a, b]: [usize; 2]) -> Option<Vec3> {
        let (p, q) = (self.lines.get(a)?, self.lines.get(b)?);
        let d = p
            .points()
            .iter()
            .zip(q.points())
            .map(|(&p, &q)| Point3::from_array(q) - Point3::from_array(p))
            .max_by(|x, y| x.length_squared().total_cmp(&y.length_squared()))
            .and_then(Vec3::normalized)
            .map(Vec3::from)?;
        (a..=b)
            .all(|c| self.off(a, c, d) <= self.noise)
            .then_some(d)
    }
}

/// Whether two lines' weights are one the other's multiple, up to rounding.
fn alike(p: Option<&[f64]>, q: Option<&[f64]>) -> bool {
    let at = |w: Option<&[f64]>, i: usize| w.map_or(Some(1.0), |w| w.get(i).copied());
    let count = p.map_or(0, <[f64]>::len).max(q.map_or(0, <[f64]>::len));
    let ratio = |i: usize| Some(at(q, i)? / at(p, i)?);
    let Some(first) = ratio(0) else { return true };
    (0..count).all(|i| ratio(i).is_some_and(|r| (r - first).abs() <= ROUNDING * first))
}

/// A straight wall's rails across the sections, and the one direction from the one to the other.
struct Width<'a> {
    rails: [&'a NurbsCurve<3>; 2],
    d: Vec3,
}

impl Width<'_> {
    /// The wall's signed width at `v`.
    fn at(&self, v: f64) -> Ivl {
        let [a, b] = self
            .rails
            .map(|c| c.point_over(Ivl::from(v), Approach::Above));
        dot(less(b, a), self.d.to_array().map(Ivl::from))
    }

    /// Where the width may be least or most: the stationary places of its numerator, exactly the
    /// width's own where the rails' weights are one all along.
    fn least(&self) -> Vec<f64> {
        let [a, b] = self.rails;
        let apart = |(&p, &q): (&[f64; 3], &[f64; 3])| {
            (Point3::from_array(q) - Point3::from_array(p)).to_array()
        };
        let points = a.points().iter().zip(b.points()).map(apart).collect();
        let weights = a.weights().map(<[f64]>::to_vec);
        let Ok(apart) = NurbsCurve::new(a.knot_vector().clone(), points, weights) else {
            return Vec::new();
        };
        turns(&Meets::new(&apart), (Point3::ORIGIN, self.d))
    }

    /// Whether the control widths have both signs: where not, neither has the width.
    fn may_turn(&self) -> bool {
        let [a, b] = self.rails.map(NurbsCurve::points);
        let wide = |(&p, &q)| (Point3::from_array(q) - Point3::from_array(p)).dot(self.d);
        let widths = || a.iter().zip(b).map(wide);
        widths().any(|w| w > 0.0) && widths().any(|w| w < 0.0)
    }

    /// The sign of the width at `v`, where it is proved more than `zone`.
    fn clear(&self, v: f64, zone: f64) -> Option<bool> {
        let w = self.at(v);
        (w.lo > zone)
            .then_some(true)
            .or_else(|| (w.hi < -zone).then_some(false))
    }

    fn knots(&self) -> Vec<f64> {
        let [a, _] = self.rails;
        a.knot_vector().breakpoints().map(|(t, _)| t).collect()
    }

    /// Where to read the width, in order. However short the stretch the wall is turned round for,
    /// its width is least inside it.
    fn places(&self) -> Vec<f64> {
        let knots = self.knots();
        let mut places: Vec<f64> = knots.windows(2).flat_map(|w| parts(w, PARTS)).collect();
        places.extend(self.least());
        places.extend(knots.last());
        places.sort_by(f64::total_cmp);
        places
    }
}

/// A straight wall and the lines its neighbours leave its rails toward.
struct Turn<'a> {
    wall: Width<'a>,
    leaves: [&'a NurbsCurve<3>; 2],
    noise: f64,
}

impl Turn<'_> {
    /// The side of the wall's line, seen along it, that both neighbours are proved to leave to all
    /// along `v`, a stretch of one span.
    fn side(&self, v: Ivl, halvings: u32) -> Option<bool> {
        let d = self.wall.d.to_array().map(Ivl::from);
        let sides = [0, 1].map(|k| {
            let (rail, to) = (self.wall.rails.get(k)?, self.leaves.get(k)?);
            let (p, [t]) = rail.jet_over::<Ivl, 1>(v, Approach::Above);
            let det = dot(cross(t, d), less(to.point_over(v, Approach::Above), p));
            let least = (length(t) * Ivl::from(self.noise)).hi;
            (det.lo > least)
                .then_some(true)
                .or_else(|| (det.hi < -least).then_some(false))
        });
        if let [Some(a), Some(b)] = sides {
            return (a == b).then_some(a);
        }
        let mid = v.mid();
        let [a, b] = halvings
            .checked_sub(1)
            .map(|h| [Ivl::new(v.lo, mid), Ivl::new(mid, v.hi)].map(|half| self.side(half, h)))?;
        a.filter(|_| a == b)
    }

    /// [`side`](Self::side) along `[from, to]`, across the knots in it.
    fn along(&self, knots: &[f64], [from, to]: [f64; 2]) -> bool {
        let inner = knots.iter().copied().filter(|&k| from < k && k < to);
        let ends: Vec<f64> = core::iter::once(from)
            .chain(inner)
            .chain(core::iter::once(to))
            .collect();
        let mut sides = ends.windows(2).map(|w| match *w {
            [a, b] => self.side(Ivl::new(a, b), HALVED),
            _ => None,
        });
        let first = sides.next().flatten();
        first.is_some() && sides.all(|s| s == first)
    }

    /// Where the wall is proved to turn round, wider than `zone` either side of the turn.
    fn place(&self, zone: f64) -> Option<f64> {
        let knots = self.wall.knots();
        let mut last: Option<(f64, bool)> = None;
        for v in self.wall.places() {
            let Some(way) = self.wall.clear(v, zone) else {
                continue;
            };
            if let Some((mut from, was)) = last
                && was != way
            {
                let mut to = v;
                for _ in 0..NEARER {
                    if self.along(&knots, [from, to]) {
                        return Some(f64::midpoint(from, to));
                    }
                    let mid = f64::midpoint(from, to);
                    match self.wall.clear(mid, zone) {
                        Some(w) if w == was => from = mid,
                        Some(_) => to = mid,
                        None => break,
                    }
                }
            }
            last = Some((v, way));
        }
        None
    }
}
