// Written for solidcorex. Apache-2.0.
//! Where two patches that are one place over a piece may cross in it, each place on its own (rows
//! PF4990 and PF6815): what an answer owes for a piece whose normals are not proved parallel
//! ([`Proof::Turned`](super::Proof::Turned)).
//!
//! With the pairing `M` of the module above, `D = A - B o M` and a unit direction `n`, a cell is
//! read by the Bernstein coefficients of `D . n`. Where the patches meet at a point of the first,
//! `A(p) = B(q)` on the sheet of `M(p)`, `D(p) = B(q) - B(M(p))` is a chord of `B`, so `|D . n|`
//! is at most the chord's length across `n` times the tangent of the largest angle between `n`
//! and `B`'s normals about the image: the cell's **band**. (A `q` farther off than the image
//! widened by a few times the limit is of another sheet, and is not this piece's.) So:
//!
//! - **A cell where `D . n` keeps clear of the band holds no crossing.**
//! - **Nor does one whose normals are proved parallel**: the film between two readings of one
//!   wall changes its sign there, which is no curve.
//! - The other cells are taken row by row, one way along the piece and then the other. A **run** of
//!   them over which `D . n` rises, or falls, all the way is crossed at most once by each line
//!   along it (within the band over the slope, which is held to a fraction of the limit). Where
//!   its two ends stand on opposite sides, each line is crossed: one crossing the whole breadth
//!   of the row. On one side, none. Where an end is not told, but `D . n` is steady the other way
//!   too, the crossing is one arc between two points of the run's outline.
//!
//! Each such arc is one debt, however short, and only curves found that run along the whole of it
//! on the pairing's sheet pay it. Places are told apart to the limit, so an arc shorter than that
//! (a corner of a run that a crossing clips) is paid by a curve that passes within it. A piece where some run is none of these at the finest grid is
//! undecided there. Nothing is read at sample points but where on a run's outline an arc ends,
//! which is looked for by halving a function that is monotone there.

use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::norm3_upper;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::super::net::up;
use super::super::rims::{Cut, normal};
use super::{
    Apart, Asked, Bounded, Cell, DEPTH, Difference, Poly3, Within, each_span, is_one_sheet, pay,
};

/// The widest angle of `B`'s normals from the direction the distance is read along.
const LEAN: f64 = 1.2;

/// How often a run of a curve is halved to find where it enters a box: past the width of a
/// double's own steps.
const HALVINGS: u8 = 60;

/// A curve found: its line on the first patch and on the second, and its range.
pub(in super::super) type Along<'c> = ([&'c Curve2; 2], Extent1d);

/// The place, in the piece, of a crossing the two may have there that no one of `curves` is, or of
/// one not told; `None` where each is one of them (module docs). `near`, `within` and `feet` are
/// [`paired`](super::paired)'s.
///
/// # Errors
///
/// [`Cut::End`] when `budget` runs out or `stop` is set.
// perf: a grid of up to 16 by 16 cells, for a piece not proved parallel only.
#[allow(clippy::too_many_arguments)] // the pair, the piece, the limits and the curves
pub(in super::super) fn uncovered(
    s: [&Surface; 2],
    piece: &Extent2d,
    eb: &Extent2d,
    near: Point2,
    within: Within,
    feet: &dyn Fn(Point2, Point2) -> Option<Point2>,
    curves: &[Along<'_>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point2>, Cut> {
    let mut place = Some(piece.mid());
    let Some(asked) = Asked::of(s, piece, eb, near, within.gap, feet) else {
        return Ok(place);
    };
    let most = within.turn.unwrap_or(0.0);
    for depth in 0..=DEPTH {
        let Some(field) = Field::of(&asked, depth, most, budget, stop)? else {
            continue;
        };
        match field.owed(curves, budget, stop)? {
            Owing::Nothing => return Ok(None),
            Owing::Curve(at) => return Ok(Some(at)),
            Owing::Unknown(at) => place = Some(at),
        }
    }
    Ok(place)
}

/// What is left of the debts.
#[derive(Clone, Copy)]
enum Owing {
    Nothing,
    /// A crossing no curve is.
    Curve(Point2),
    /// A place not told at this grid.
    Unknown(Point2),
}

/// A cell and the differences over it.
struct Read {
    cell: Cell,
    spans: Vec<Difference>,
    gap: f64,
    /// Whether it is proved to hold no crossing by the distance.
    clear: bool,
    /// Whether its normals are not proved parallel.
    steep: bool,
}

/// The cells of the piece at one depth, `cells[i][j]` the `i`-th along `u` and `j`-th along `v`.
struct Field<'a, 'x> {
    asked: &'a Asked<'x>,
    cells: Vec<Vec<Read>>,
}

/// Cells `from..to` of row `row` along `axis`.
#[derive(Clone, Copy)]
struct Run {
    axis: ParamAxis,
    row: usize,
    from: usize,
    to: usize,
}

impl<'a, 'x> Field<'a, 'x> {
    /// `None` where the cells are not all proved one place at this depth.
    fn of(
        asked: &'a Asked<'x>,
        depth: usize,
        most: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, Cut> {
        let Some(read) = asked.reading(depth, budget, stop)? else {
            return Ok(None);
        };
        let [a, b] = asked.s;
        let [us, vs] = &read.cuts;
        let mut sense = None;
        let mut cells = Vec::with_capacity(us.len());
        for i in 0..us.len() - 1 {
            let mut line = Vec::with_capacity(vs.len());
            for j in 0..vs.len() - 1 {
                pay(budget, stop)?;
                let Some(cell) = asked.cell(&read, i, j).filter(|c| read.steady.holds(c)) else {
                    return Ok(None);
                };
                let mut bound = Apart {
                    gap: 0.0,
                    slopes: [0.0; 2],
                };
                let mut spans = Vec::new();
                let whole = each_span(asked, &cell, true, budget, stop, |d| {
                    bound.widen(&d.bounds(true)?);
                    spans.push(d);
                    Some(())
                })?;
                let here = cell.sense(a, b);
                if whole.is_none()
                    || bound.gap > asked.gap
                    || here.is_none()
                    || *sense.get_or_insert(here) != here
                {
                    return Ok(None);
                }
                let steep = !cell.turns_at_most(a, &bound, most);
                let mut read = Read {
                    cell,
                    spans,
                    gap: bound.gap,
                    clear: false,
                    steep,
                };
                read.clear = normal(a, read.cell.uv.mid())
                    .and_then(|n| read.is_clear(asked, n))
                    .unwrap_or(false);
                line.push(read);
            }
            cells.push(line);
        }
        Ok(Some(Self { asked, cells }))
    }

    fn at(&self, axis: ParamAxis, along: usize, row: usize) -> Option<&Read> {
        let [i, j] = turned(axis, [along, row]);
        self.cells.get(i)?.get(j)
    }

    /// What the piece owes: each patch of touching cells not clear, by the runs along the one
    /// axis or along the other.
    fn owed(&self, curves: &[Along<'_>], budget: &mut Budget, stop: &Stop) -> Result<Owing, Cut> {
        let mut unknown = Owing::Nothing;
        for patch in self.patches() {
            let first = self.by_runs(ParamAxis::U, &patch, curves, budget, stop)?;
            if matches!(first, Owing::Nothing) {
                continue;
            }
            match (
                first,
                self.by_runs(ParamAxis::V, &patch, curves, budget, stop)?,
            ) {
                (_, Owing::Nothing) => {}
                (Owing::Curve(at), _) | (_, Owing::Curve(at)) => return Ok(Owing::Curve(at)),
                (at @ Owing::Unknown(_), _) => unknown = at,
                (Owing::Nothing, _) => {}
            }
        }
        Ok(unknown)
    }

    /// The patches of cells not clear that touch, corners too, `patch[i][j]` whether a cell is of
    /// it; those with no steep cell left out.
    fn patches(&self) -> Vec<Vec<Vec<bool>>> {
        let none: Vec<Vec<bool>> = self.cells.iter().map(|c| vec![false; c.len()]).collect();
        let (mut seen, mut out) = (none.clone(), Vec::new());
        for (i, line) in self.cells.iter().enumerate() {
            for j in 0..line.len() {
                let (mut patch, mut steep) = (none.clone(), false);
                let mut next = vec![[i, j]];
                while let Some([i, j]) = next.pop() {
                    let Some(read) = self.cells.get(i).and_then(|c| c.get(j)) else {
                        continue;
                    };
                    let Some(seen) = seen.get_mut(i).and_then(|c| c.get_mut(j)) else {
                        continue;
                    };
                    if read.clear || std::mem::replace(seen, true) {
                        continue;
                    }
                    steep |= read.steep;
                    if let Some(x) = patch.get_mut(i).and_then(|c| c.get_mut(j)) {
                        *x = true;
                    }
                    next.extend(
                        (i.saturating_sub(1)..=i + 1)
                            .flat_map(|p| (j.saturating_sub(1)..=j + 1).map(move |q| [p, q])),
                    );
                }
                if steep {
                    out.push(patch);
                }
            }
        }
        out
    }

    fn by_runs(
        &self,
        axis: ParamAxis,
        patch: &[Vec<bool>],
        curves: &[Along<'_>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Owing, Cut> {
        let is_in = |along: usize, row: usize| {
            let [i, j] = turned(axis, [along, row]);
            patch
                .get(i)
                .and_then(|c| c.get(j))
                .copied()
                .unwrap_or(false)
        };
        let [rows, long] = {
            let (u, v) = (patch.len(), patch.first().map_or(0, Vec::len));
            let [long, rows] = turned(axis, [u, v]);
            [rows, long]
        };
        let mut unknown = Owing::Nothing;
        for row in 0..rows {
            let mut from = 0;
            while from < long {
                if !is_in(from, row) {
                    from += 1;
                    continue;
                }
                let to = (from..long).find(|&k| !is_in(k, row)).unwrap_or(long);
                let run = Run {
                    axis,
                    row,
                    from,
                    to,
                };
                from = to;
                pay(budget, stop)?;
                match self.by_run(run, curves, budget, stop)? {
                    Owing::Nothing => {}
                    Owing::Curve(at) => return Ok(Owing::Curve(at)),
                    Owing::Unknown(at) => unknown = Owing::Unknown(at),
                }
            }
        }
        Ok(unknown)
    }

    fn by_run(
        &self,
        run: Run,
        curves: &[Along<'_>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Owing, Cut> {
        let cells: Vec<&Read> = (run.from..run.to)
            .filter_map(|k| self.at(run.axis, k, run.row))
            .collect();
        if !cells.iter().any(|c| c.steep) {
            return Ok(Owing::Nothing);
        }
        let (Some(first), Some(last)) = (cells.first(), cells.last()) else {
            return Ok(Owing::Nothing);
        };
        let over = first.cell.uv.union(last.cell.uv);
        let arc = match self.arc(run.axis, &cells, over) {
            None => return Ok(Owing::Unknown(over.mid())),
            Some(Meeting::Never) => return Ok(Owing::Nothing),
            Some(Meeting::Along(arc)) => arc,
        };
        // The limit, in the first patch's parameters.
        let [a, _] = self.asked.s;
        let Some([du, dv]) = speeds(a, over.mid()) else {
            return Ok(Owing::Unknown(over.mid()));
        };
        let room = Vec2::new(self.asked.gap / du, self.asked.gap / dv);
        let [p, q] = arc.ends;
        let across = q - p;
        let mut runs = Vec::new();
        for c in curves {
            self.inside(c, over, room, &cells, &mut runs, budget, stop)?;
        }
        let whole = |lo: f64, hi: f64, room: f64, side: fn(&Extent2d) -> [f64; 2]| {
            let mut parts: Vec<[f64; 2]> = runs.iter().map(side).collect();
            parts.sort_by(|x, y| x[0].total_cmp(&y[0]));
            let mut to = lo;
            for [from, end] in parts {
                if from <= to + room {
                    to = to.max(end);
                }
            }
            !runs.is_empty() && to >= hi - room
        };
        let along_u = whole(p.x.min(q.x), p.x.max(q.x), room.x, |e| {
            [e.x_min(), e.x_max()]
        });
        let along_v = whole(p.y.min(q.y), p.y.max(q.y), room.y, |e| {
            [e.y_min(), e.y_max()]
        });
        // An arc across the whole row is one point of each line along the run.
        let met = match (arc.is_across, run.axis) {
            (true, ParamAxis::U) => along_v,
            (true, ParamAxis::V) => along_u,
            (false, _) => along_u && along_v,
        };
        Ok(if met {
            Owing::Nothing
        } else {
            Owing::Curve(p + across * 0.5)
        })
    }

    /// Whether the patches cross in a run over `over`, and where; `None` where it is not told.
    fn arc(&self, axis: ParamAxis, cells: &[&Read], over: Extent2d) -> Option<Meeting> {
        let ([a, b], zone) = (self.asked.s, self.asked.gap);
        let n = normal(a, over.mid())?;
        let mut band = 0.0_f64;
        for c in cells {
            band = band.max(c.band(self.asked, n)?);
        }
        let rising = steady(cells, axis, a, n, band, zone)?;
        let (low, high) = (cells.first()?, cells.last()?);
        let side = |[lo, hi]: [f64; 2]| {
            if lo > band {
                1
            } else if hi < -band {
                -1
            } else {
                0
            }
        };
        let ends = [
            side(low.rise(n, Some((axis, false)))?),
            side(high.rise(n, Some((axis, true)))?),
        ];
        let height = |p: Point2| {
            let c = cells.iter().find(|c| c.cell.uv.contains_point(p, 0.0))?;
            Some((a.point(p) - b.point(c.cell.at(p)?.mid())).dot(n))
        };
        let (lo, hi) = (over.min(), over.max());
        let corner = |along: bool, across: bool| match axis {
            ParamAxis::U => Point2::new(
                if along { hi.x } else { lo.x },
                if across { hi.y } else { lo.y },
            ),
            ParamAxis::V => Point2::new(
                if across { hi.x } else { lo.x },
                if along { hi.y } else { lo.y },
            ),
        };
        match ends {
            [1, 1] | [-1, -1] => Some(Meeting::Never),
            [1, -1] | [-1, 1] => {
                let end = |across| root(&[corner(false, across), corner(true, across)], &height);
                Some(Meeting::Along(Arc {
                    ends: [end(false)?, end(true)?],
                    is_across: true,
                }))
            }
            _ => {
                let other = match axis {
                    ParamAxis::U => ParamAxis::V,
                    ParamAxis::V => ParamAxis::U,
                };
                let across = steady(cells, other, a, n, band, zone)?;
                // From the lowest corner of the run to the highest, round either way.
                let (low, high) = (corner(!rising, !across), corner(rising, across));
                if height(low)? > band || height(high)? < -band {
                    return Some(Meeting::Never);
                }
                let end = |by| root(&[low, by, high], &height);
                Some(Meeting::Along(Arc {
                    ends: [end(corner(rising, !across))?, end(corner(!rising, across))?],
                    is_across: false,
                }))
            }
        }
    }

    /// Adds to `runs` the boxes of the parts of the curve that run inside `over`, to within `room`, on
    /// the pairing's sheet.
    #[allow(clippy::too_many_arguments)] // the curve, the run and the limits
    fn inside(
        &self,
        &([own, other], range): &Along<'_>,
        over: Extent2d,
        room: Vec2,
        cells: &[&Read],
        runs: &mut Vec<Extent2d>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Cut> {
        let Some(wide) = over.expanded_vec(room) else {
            return Ok(());
        };
        let tol = 1e-2 * room.x.min(room.y);
        let mut next = vec![(range.min(), range.max(), HALVINGS)];
        while let Some((lo, hi, left)) = next.pop() {
            pay(budget, stop)?;
            let Some(e) = own.extent_over(lo, hi, tol).and_then(|e| e.expanded(tol)) else {
                continue;
            };
            if e.are_disjoint(&wide, 0.0) {
                continue;
            }
            if e.is_contained_by(&wide, 0.0) {
                if self.is_paired(own.point(lo), other.point(lo), over, cells) {
                    runs.push(e);
                }
            } else if left > 0 && (e.x_length() > 0.5 * room.x || e.y_length() > 0.5 * room.y) {
                let mid = 0.5 * (lo + hi);
                next.extend([(mid, hi, left - 1), (lo, mid, left - 1)]);
            }
        }
        Ok(())
    }

    /// Whether the pair `(p, q)` of a curve found is on the sheet of the second patch that the
    /// map takes `p` to.
    fn is_paired(&self, p: Point2, q: Point2, over: Extent2d, cells: &[&Read]) -> bool {
        let ([a, b], eb) = (self.asked.s, self.asked.eb);
        let (p, q) = (over.clamp_point(p), eb.clamp_point(q));
        let sheet = || {
            let c = cells.iter().find(|c| c.cell.uv.contains_point(p, 0.0))?;
            let room = f64::EPSILON * eb.max_dimension();
            let m = c.cell.at(p)?.expanded(room)?;
            Extent2d::from_point(q)?.union(m).intersect(eb)
        };
        // A curve's lines are fits, and `p` was drawn in by up to the limit.
        (a.point(p) - b.point(q)).length() <= 3.0 * self.asked.gap
            && sheet().is_some_and(|over| is_one_sheet(b, over))
    }
}

/// How the patches meet in a run.
enum Meeting {
    Never,
    /// On one arc.
    Along(Arc),
}

/// The crossing of a run.
struct Arc {
    ends: [Point2; 2],
    /// Whether it goes from side to side of the row.
    is_across: bool,
}

impl Read {
    /// The band of the cell about `D . n = 0` that a crossing is within (module docs).
    fn band(&self, asked: &Asked<'_>, n: Vec3) -> Option<f64> {
        let [_, b] = asked.s;
        let image = self.cell.image()?;
        let [du, dv] = speeds(b, image.mid())?;
        let reach = 4.0 * self.gap;
        let about = image
            .expanded_vec(Vec2::new(reach / du, reach / dv))?
            .intersect(asked.eb)?;
        let (axis, half) = b.normal_cone_over(about)?;
        let cos = axis.normalized()?.as_vec().dot(n).abs();
        let lean = up(fmath::acos(cos.min(1.0)) + half);
        if lean > LEAN {
            return None;
        }
        let mut across = 0.0_f64;
        for d in &self.spans {
            let e = &d.e;
            let part = |p: &Bounded, x: f64, q: &Bounded, y: f64| {
                let c = p.scale(x).plus_scaled(q, -y).ok()?;
                Some(up(c.f.max_abs_coefficient() + c.err))
            };
            let c = [
                part(&e.y, n.z, &e.z, n.y)?,
                part(&e.z, n.x, &e.x, n.z)?,
                part(&e.x, n.y, &e.y, n.x)?,
            ];
            across = across.max(up(norm3_upper(c) / d.low + d.deltas));
        }
        let deltas = self.spans.iter().map(|d| d.deltas).fold(0.0, f64::max);
        Some(up(up(across * fmath::tan(lean)) + deltas))
    }

    fn is_clear(&self, asked: &Asked<'_>, n: Vec3) -> Option<bool> {
        let band = self.band(asked, n)?;
        let [lo, hi] = self.rise(n, None)?;
        Some(lo > band || hi < -band)
    }

    /// The range of `D . n` over the cell, or on its side at an axis' low or high (`true`) end.
    fn rise(&self, n: Vec3, on: Option<(ParamAxis, bool)>) -> Option<[f64; 2]> {
        let mut out = [f64::INFINITY, f64::NEG_INFINITY];
        for d in &self.spans {
            let f = dot(&d.e, n)?;
            let (du, dv) = f.f.degrees();
            let is_on = |k: usize| {
                let (i, j) = (k / (dv + 1), k % (dv + 1));
                match on {
                    None => true,
                    Some((ParamAxis::U, high)) => i == if high { du } else { 0 },
                    Some((ParamAxis::V, high)) => j == if high { dv } else { 0 },
                }
            };
            let on = f.f.coefficients().iter().enumerate();
            let on = on.filter(|&(k, _)| is_on(k)).map(|(_, &c)| c);
            let [lo, hi] = on.fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], c| {
                [lo.min(c), hi.max(c)]
            });
            let [lo, hi] = d.over_weights([lo - f.err, hi + f.err]);
            out = [out[0].min(lo), out[1].max(hi)];
        }
        Some(out)
    }

    /// The range of `D . n`'s partial along `axis`, the cell taken from 0 to 1.
    fn slope(&self, n: Vec3, axis: ParamAxis) -> Option<[f64; 2]> {
        let mut out = [f64::INFINITY, f64::NEG_INFINITY];
        for d in &self.spans {
            let [wa, wb] = &d.w;
            let (f, w) = (dot(&d.e, n)?, wa.mul(wb).ok()?);
            let (f, w) = match axis {
                ParamAxis::U => (f.deriv_u(), w.deriv_u()),
                ParamAxis::V => (f.deriv_v(), w.deriv_v()),
            };
            let off = up(self.gap * up(w.f.max_abs_coefficient() + w.err));
            let lo = f.f.min_coefficient() - up(f.err + off);
            let hi = f.f.max_coefficient() + up(f.err + off);
            let [lo, hi] = d.over_weights([lo, hi]);
            out = [out[0].min(lo), out[1].max(hi)];
        }
        Some(out)
    }
}

impl Difference {
    /// A range of `E` along a direction, as one of `D`.
    fn over_weights(&self, [lo, hi]: [f64; 2]) -> [f64; 2] {
        let [wa, wb] = &self.w;
        let most = |w: &Bounded| up(w.f.max_abs_coefficient() + w.err);
        let high = up(most(wa) * most(wb));
        [
            lo / if lo > 0.0 { high } else { self.low },
            hi / if hi < 0.0 { high } else { self.low },
        ]
    }
}

/// `e . n`.
fn dot(e: &Poly3<Bounded>, n: Vec3) -> Option<Bounded> {
    let xy = e.x.scale(n.x).plus_scaled(&e.y, n.y).ok()?;
    xy.plus_scaled(&e.z, n.z).ok()
}

/// Whether `D . n` rises (`true`) or falls all along `axis` over the cells, steeply enough that the
/// band about its zero is a quarter of `zone` wide at most each way; `None` where neither is
/// proved.
fn steady(
    cells: &[&Read],
    axis: ParamAxis,
    a: &Surface,
    n: Vec3,
    band: f64,
    zone: f64,
) -> Option<bool> {
    let mut rising = None;
    for c in cells {
        let [lo, hi] = c.slope(n, axis)?;
        let here = lo > 0.0;
        if (!here && hi >= 0.0) || *rising.get_or_insert(here) != here {
            return None;
        }
        let least = if here { lo } else { -hi };
        let jet = a.jet1_over(c.cell.uv)?;
        let (d, size) = match axis {
            ParamAxis::U => (jet.su, c.cell.uv.x_length()),
            ParamAxis::V => (jet.sv, c.cell.uv.y_length()),
        };
        let length = up(norm3_upper([d.x.mag(), d.y.mag(), d.z.mag()]) * size);
        if up(4.0 * band * length) > least * zone {
            return None;
        }
    }
    rising
}

/// The point of the path `by` where `height`, monotone along it, changes its sign: an end of it
/// where it does not.
fn root(by: &[Point2], height: &dyn Fn(Point2) -> Option<f64>) -> Option<Point2> {
    let above = |p: Point2| Some(height(p)? > 0.0);
    let from = above(*by.first()?)?;
    for w in by.windows(2) {
        let [mut lo, mut hi] = *w else { continue };
        if above(hi)? == from {
            continue;
        }
        for _ in 0..f64::MANTISSA_DIGITS {
            let mid = lo + (hi - lo) * 0.5;
            if above(mid)? == from {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        return Some(hi);
    }
    let (first, last) = (*by.first()?, *by.last()?);
    Some(if height(first)?.abs() < height(last)?.abs() {
        first
    } else {
        last
    })
}

/// The lengths of the partials at `uv`, both positive.
fn speeds(s: &Surface, uv: Point2) -> Option<[f64; 2]> {
    let jet = s.jet::<1>(uv, [super::Approach::Above; 2]);
    let out = [jet.get(1, 0)?.length(), jet.get(0, 1)?.length()];
    out.iter().all(|x| *x > 0.0 && x.is_finite()).then_some(out)
}

/// `[along, across]` an axis as `[u, v]`, and back.
const fn turned<T: Copy>(axis: ParamAxis, [x, y]: [T; 2]) -> [T; 2] {
    match axis {
        ParamAxis::U => [x, y],
        ParamAxis::V => [y, x],
    }
}
