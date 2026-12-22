// Written for solidcorex. Apache-2.0.
//! A broken view at its place on the sheet, and its strokes cut at the breaks.

use scx_num::extent2d::{Extent2d, Hull2d};
use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};
use scx_profile::Seg2;

use super::{BreakError, BreakMap, EPS, cut_coordinate, normal_at};
use crate::chords::chords;

/// How near (paper mm) the end of one kept piece and the start of the next must be for them to
/// stay one run of a stroke.
const JOIN: f64 = 1e-9;

/// How near (paper mm) a break line a stroke's end must be to be on it.
pub(super) const ON_LINE: f64 = 1e-7;

/// The most cutting one view's breaks need take: what a caller starts its limit at
/// ([`BrokenView::stroke`]).
pub const MAX_CUT_WORK: usize = 400_000;

/// Where a view's plane is on paper: its scale, and the place of the plane's origin.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Placement {
    origin: Point2,
    factor: f64,
}

impl Placement {
    /// A plane drawn at `factor` paper mm to a model mm with its origin at `origin`.
    ///
    /// # Errors
    ///
    /// [`BreakError::Placement`] for an `origin` not finite or a `factor` not finite and above 0.
    pub fn new(origin: Point2, factor: f64) -> Result<Self, BreakError> {
        if origin.is_finite() && factor.is_finite() && factor > 0.0 {
            Ok(Self { origin, factor })
        } else {
            Err(BreakError::Placement)
        }
    }

    /// Where a point of the plane is on the unbroken view's paper.
    #[must_use]
    pub fn to_paper(&self, model: Point2) -> Point2 {
        self.origin + model.to_vec() * self.factor
    }

    /// The point of the plane at `paper` on the unbroken view.
    #[must_use]
    pub fn to_model(&self, paper: Point2) -> Point2 {
        ((paper - self.origin) / self.factor).to_point()
    }

    /// The break line at `angle` radians and `coordinate` along its normal, as the unbroken view
    /// shows it within `plane_box`, a box of the view's plane. `None` where it misses the box or
    /// only touches a corner.
    ///
    /// # Errors
    ///
    /// [`BreakError::Angle`] for an `angle` and [`BreakError::Coordinate`] for a `coordinate`
    /// that is not finite.
    pub fn cut_line(
        &self,
        plane_box: Extent2d,
        angle: f64,
        coordinate: f64,
    ) -> Result<Option<[Point2; 2]>, BreakError> {
        let tangent = -normal_at(angle).ok_or(BreakError::Angle)?.perp();
        if !coordinate.is_finite() {
            return Err(BreakError::Coordinate);
        }
        // The farthest two of its crossings with the box's sides. A line through a corner crosses
        // two sides there, at points that differ by roundoff.
        let mut ends: Option<[(f64, Point2); 2]> = None;
        for [a, b] in sides(plane_box) {
            let (Some(start), Some(end)) = (cut_coordinate(angle, a), cut_coordinate(angle, b))
            else {
                return Err(BreakError::Angle);
            };
            let at = (coordinate - start) / (end - start);
            if (0.0..=1.0).contains(&at) {
                let p = a + (b - a) * at;
                let hit = (p.to_vec().dot(*tangent), p);
                ends = Some(ends.map_or([hit; 2], |[low, high]| {
                    [
                        if hit.0 < low.0 { hit } else { low },
                        if hit.0 > high.0 { hit } else { high },
                    ]
                }));
            }
        }
        Ok(ends
            .filter(|[low, high]| high.0 - low.0 > EPS)
            .map(|ends| ends.map(|(_, p)| self.to_paper(p))))
    }
}

/// A box's four sides, counter-clockwise from its low corner.
fn sides(b: Extent2d) -> [[Point2; 2]; 4] {
    let (low, high) = (b.min(), b.max());
    let (right, left) = (Point2::new(high.x, low.y), Point2::new(low.x, high.y));
    [[low, right], [right, high], [high, left], [left, low]]
}

/// A view with breaks at its place on the sheet. Its points are in the sheet's paper mm.
#[derive(Debug, Clone, PartialEq)]
pub struct BrokenView {
    pub(super) origin: Point2,
    pub(super) map: BreakMap,
}

/// One paper stroke after the breaks.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct CutStroke {
    /// Its kept runs, each end to end, in the stroke's order. A run ends where the stroke meets
    /// a break line or leaves a removed band.
    pub runs: Vec<Vec<Seg2>>,
    /// The runs as straight pieces, for [`BrokenView::end_marks`]: a straight piece as it is, a
    /// curved one as a chord from each end to a point inside it that is on no break line.
    pub outline: Vec<[Point2; 2]>,
    /// Where a removed part of the stroke meets a break line, as the paper shows it: the only
    /// places the outline crosses one. Where the stroke only touches a line, or two of its
    /// pieces meet on it, nothing was removed.
    pub cut_points: Vec<Point2>,
    /// Whether it is one run that ends where it starts: a closed stroke the breaks left whole.
    pub ends_at_start: bool,
    /// The cutting it took: 1 for each segment or chord cut and 1 for each piece kept.
    pub work: usize,
}

/// A kept piece of an arc.
struct ArcPiece {
    seg: Seg2,
    /// A point inside it, as the paper shows it, on no break line.
    inside: Point2,
}

fn joined(a: Option<Point2>, b: Option<Point2>) -> bool {
    a.zip(b).is_some_and(|(a, b)| a.distance(b) <= JOIN)
}

/// A stroke being cut.
struct Cutter {
    cut: CutStroke,
    run: Vec<Seg2>,
    limit: usize,
}

impl Cutter {
    fn spend(&mut self) -> Result<(), BreakError> {
        if self.cut.work >= self.limit {
            return Err(BreakError::TooMuchWork);
        }
        self.cut.work += 1;
        Ok(())
    }

    /// Adds a kept piece from `from` to `to`: to the run it goes on from, else as a new run's
    /// first.
    fn push(
        &mut self,
        piece: Seg2,
        [from, to]: [Point2; 2],
        inside: Option<Point2>,
    ) -> Result<(), BreakError> {
        self.spend()?;
        match inside {
            None => self.cut.outline.push([from, to]),
            Some(inside) => self.cut.outline.extend([[from, inside], [inside, to]]),
        }
        let last = self.run.last().and_then(Seg2::end);
        if !self.run.is_empty() && !joined(last, Some(from)) {
            self.cut.runs.push(core::mem::take(&mut self.run));
        }
        self.run.push(piece);
        Ok(())
    }

    /// The stroke, its last run carried on into its first where they meet: a closed stroke cut
    /// elsewhere than where it starts keeps its dashes across its start.
    fn finish(mut self) -> CutStroke {
        if !self.run.is_empty() {
            self.cut.runs.push(self.run);
        }
        let runs = &mut self.cut.runs;
        let start = runs
            .first()
            .and_then(|run| run.first())
            .and_then(Seg2::start);
        let end = runs.last().and_then(|run| run.last()).and_then(Seg2::end);
        let meets = joined(end, start);
        if runs.len() > 1
            && meets
            && let Some(mut last) = runs.pop()
            && let Some(first) = runs.first_mut()
        {
            last.append(first);
            *first = last;
        } else {
            self.cut.ends_at_start = meets && runs.len() == 1;
        }
        self.cut
    }
}

impl BrokenView {
    /// The breaks `map` of a view whose plane's origin is at `origin` on the sheet.
    ///
    /// # Errors
    ///
    /// [`BreakError::Placement`] for an `origin` that is not finite.
    pub fn new(origin: Point2, map: BreakMap) -> Result<Self, BreakError> {
        Placement::new(origin, map.factor())?;
        Ok(Self { origin, map })
    }

    /// The view's breaks.
    #[must_use]
    pub const fn map(&self) -> &BreakMap {
        &self.map
    }

    /// The view's place with no breaks.
    #[must_use]
    pub const fn placement(&self) -> Placement {
        Placement {
            origin: self.origin,
            factor: self.map.factor(),
        }
    }

    fn placed(&self, local: Point2) -> Point2 {
        local + self.origin.to_vec()
    }

    /// Where a point of the unbroken view's paper goes: `None` in a removed band.
    ///
    /// # Errors
    ///
    /// [`BreakError::Coordinate`], as [`BreakMap::to_paper`].
    pub fn paper_point(&self, unbroken: Point2) -> Result<Option<Point2>, BreakError> {
        let shown = self.map.to_paper(self.placement().to_model(unbroken))?;
        Ok(shown.map(|p| self.placed(p)))
    }

    /// The point of the view's plane shown at `paper`: `None` in a gap.
    ///
    /// # Errors
    ///
    /// [`BreakError::Coordinate`], as [`BreakMap::to_model`].
    pub fn model_point(&self, paper: Point2) -> Result<Option<Point2>, BreakError> {
        self.map.to_model((paper - self.origin).to_point())
    }

    /// Whether the line through `a` and `b` of the unbroken view's paper is shown in its own
    /// direction ([`BreakMap::keeps_direction`]).
    ///
    /// # Errors
    ///
    /// [`BreakError::Coordinate`], as [`BreakMap::to_paper`].
    pub fn keeps_direction(&self, a: Point2, b: Point2) -> Result<bool, BreakError> {
        let plane = self.placement();
        self.map
            .keeps_direction(plane.to_model(a), plane.to_model(b))
    }

    /// The kept pieces of the line from `a` to `b` of the unbroken view's paper
    /// ([`BreakMap::line`]); none where the two are one point.
    ///
    /// # Errors
    ///
    /// [`BreakError::Coordinate`], as [`BreakMap::to_paper`].
    pub fn line(&self, a: Point2, b: Point2) -> Result<Vec<[Point2; 2]>, BreakError> {
        Ok(self.step(a, b)?.0)
    }

    /// Where the paper shows an end of a removed part at `model`: moved with the break line it is
    /// on, `None` off every line.
    fn cut_point(&self, model: Point2) -> Result<Option<Point2>, BreakError> {
        let coordinate = model.to_vec().dot(*self.map.normal());
        let off = |line: f64| (coordinate - line).abs();
        let line = self
            .map
            .lines()
            .flatten()
            .map(|line| line.at)
            .min_by(|&a, &b| off(a).total_cmp(&off(b)))
            .filter(|&line| off(line) <= ON_LINE / self.map.factor());
        // A line is on its kept side: a band's first line before it, its second after.
        let Some(shift) = line.and_then(|line| self.map.shift_at(line)) else {
            return Ok(None);
        };
        let shown = self.map.translated(model, shift)?;
        Ok(Some(self.placed(shown)))
    }

    /// A straight step's kept pieces and its cut points.
    #[allow(clippy::type_complexity, reason = "two lists, read once")]
    fn step(&self, a: Point2, b: Point2) -> Result<(Vec<[Point2; 2]>, Vec<Point2>), BreakError> {
        let (mut pieces, mut cuts) = (Vec::new(), Vec::new());
        if a == b {
            return Ok((pieces, cuts));
        }
        let plane = self.placement();
        let (from, to) = (plane.to_model(a), plane.to_model(b));
        let delta = to - from;
        for stretch in self.map.stretches(from, to)? {
            let [low, high] = stretch.at.map(|t| from + delta * t);
            if let Some(shift) = stretch.shift {
                pieces.push([
                    self.placed(self.map.translated(low, shift)?),
                    self.placed(self.map.translated(high, shift)?),
                ]);
            } else {
                for end in [low, high] {
                    cuts.extend(self.cut_point(end)?);
                }
            }
        }
        Ok((pieces, cuts))
    }

    /// The kept pieces of a circular arc of the unbroken view's paper, in its order, each still
    /// an arc of its radius and way round. It is cut where its circle crosses a break line, not
    /// where it only touches one.
    ///
    /// # Errors
    ///
    /// [`BreakError::NotAnArc`]; [`BreakError::Arc`] for an arc, or a piece's new place, past
    /// what the paper takes; [`BreakError::Coordinate`], as [`BreakMap::to_paper`].
    pub fn arc(&self, arc: &Seg2) -> Result<Vec<Seg2>, BreakError> {
        let (pieces, _) = self.arc_pieces(arc)?;
        Ok(pieces.into_iter().map(|piece| piece.seg).collect())
    }

    /// An arc's kept pieces and its cut points.
    fn arc_pieces(&self, arc: &Seg2) -> Result<(Vec<ArcPiece>, Vec<Point2>), BreakError> {
        let Seg2::Arc {
            centre,
            radius,
            start,
            sweep,
        } = *arc
        else {
            return Err(BreakError::NotAnArc);
        };
        let map = &self.map;
        arc.check(map.limit).map_err(BreakError::Arc)?;
        // The circle in the view's plane, where the bands are.
        let middle = self.placement().to_model(centre);
        let size = radius / map.factor();
        let way = sweep.signum();
        let out = |along: f64| {
            let (sin, cos) = fmath::sin_cos(start + way * along);
            Vec2::new(cos, sin)
        };
        let coordinate = |along: f64| (middle + out(along) * size).to_vec().dot(*map.normal());
        let (mut pieces, mut removed) = (Vec::new(), Vec::new());
        for stretch in map.turn(middle, size, start, sweep) {
            let [from, to] = stretch.at;
            let part = |fraction: f64| from + (to - from) * fraction;
            let Some(shift) = stretch.shift else {
                for end in [from, to] {
                    removed.extend(self.cut_point(middle + out(end) * size)?);
                }
                continue;
            };
            let centre = centre - map.moved_by(shift);
            // The start may pass the largest angle an arc takes; the same angle within a turn
            // draws the same piece.
            let mut at = start + way * from;
            if at.abs() > 1e6 {
                at = at.rem_euclid(core::f64::consts::TAU);
            }
            let seg = Seg2::Arc {
                centre,
                radius,
                start: at,
                sweep: way * (to - from),
            };
            seg.check(map.limit).map_err(BreakError::Arc)?;
            // Of the middle and the thirds, the point farthest from every line. The circle can
            // touch a line inside the piece, but only at two opposite points, and the thirds are
            // less than half a turn apart.
            let room = |along: f64| {
                let c = coordinate(along);
                map.lines()
                    .flatten()
                    .fold(f64::INFINITY, |room, line| room.min((c - line.at).abs()))
            };
            let [half, low, high] = [0.5, 1.0 / 3.0, 2.0 / 3.0].map(|f| (room(part(f)), part(f)));
            let (_, clear) = [low, high]
                .into_iter()
                .fold(half, |best, next| if next.0 > best.0 { next } else { best });
            pieces.push(ArcPiece {
                seg,
                inside: centre + out(clear) * radius,
            });
        }
        Ok((pieces, removed))
    }

    /// The stroke `path` of the unbroken view's paper cut at the breaks: its lines and circular
    /// arcs exactly, any other curve as chords within `chord` paper mm of it. `limit` is the
    /// cutting the view has left ([`CutStroke::work`], [`MAX_CUT_WORK`] for a whole view).
    ///
    /// # Errors
    ///
    /// [`BreakError::Curve`] for a `chord` not finite and above 0 or a curve with no chords;
    /// [`BreakError::TooMuchWork`] past `limit`; [`BreakError::Coordinate`] and
    /// [`BreakError::Arc`], as [`BrokenView::line`] and [`BrokenView::arc`].
    pub fn stroke(&self, path: &[Seg2], chord: f64, limit: usize) -> Result<CutStroke, BreakError> {
        if !(chord.is_finite() && chord > 0.0) {
            return Err(BreakError::Curve);
        }
        let mut cutter = Cutter {
            cut: CutStroke::default(),
            run: Vec::new(),
            limit,
        };
        for seg in path {
            if let Seg2::Arc { .. } = seg {
                cutter.spend()?;
                let (pieces, cuts) = self.arc_pieces(seg)?;
                cutter.cut.cut_points.extend(cuts);
                for ArcPiece { seg, inside } in pieces {
                    let ends = seg.start().zip(seg.end()).ok_or(BreakError::Coordinate)?;
                    cutter.push(seg, ends.into(), Some(inside))?;
                }
                continue;
            }
            let points = chords(seg, chord).ok_or(BreakError::Curve)?;
            for (&a, &b) in points.iter().zip(points.iter().skip(1)) {
                cutter.spend()?;
                let (pieces, cuts) = self.step(a, b)?;
                cutter.cut.cut_points.extend(cuts);
                for [a, b] in pieces {
                    cutter.push(Seg2::Line { a, b }, [a, b], None)?;
                }
            }
        }
        Ok(cutter.finish())
    }

    /// A box round what the breaks leave of `unbroken`, the box of the unbroken view on paper.
    ///
    /// # Errors
    ///
    /// [`BreakError::NothingLeft`]; [`BreakError::Coordinate`], as [`BreakMap::to_paper`].
    pub fn boundary(&self, unbroken: Extent2d) -> Result<Extent2d, BreakError> {
        // Each kept strip of the box moves whole, and its corners are on the box's sides.
        let mut hull = Hull2d::EMPTY;
        for [a, b] in sides(unbroken) {
            for p in self.line(a, b)?.into_iter().flatten() {
                hull.add(p);
            }
        }
        hull.finish().ok_or(BreakError::NothingLeft)
    }

    /// The break line at `angle` radians and `coordinate` along its normal, not yet one of the
    /// breaks, within `plane_box` ([`Placement::cut_line`]), as the breaks there are show it: a
    /// line across a removed band is in several pieces.
    ///
    /// # Errors
    ///
    /// As [`Placement::cut_line`] and [`BrokenView::line`].
    pub fn cut_line(
        &self,
        plane_box: Extent2d,
        angle: f64,
        coordinate: f64,
    ) -> Result<Vec<[Point2; 2]>, BreakError> {
        match self.placement().cut_line(plane_box, angle, coordinate)? {
            Some([a, b]) => self.line(a, b),
            None => Ok(Vec::new()),
        }
    }
}
