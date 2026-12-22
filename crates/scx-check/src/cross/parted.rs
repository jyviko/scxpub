// Written for solidcorex. Apache-2.0.
//! Faces of separate shells that lie apart although their boxes and surfaces meet (row
//! PF6567): a mark's wall crosses the surface of the ring round it inside that ring's hole.

use scx_brep::{CellSides, Face, UvSide};
use scx_num::{
    budget::{Budget, Stop},
    extent2d::Extent2d,
    extent3d::Extent3d,
    vector2d::Point2,
};
use scx_surface::Surface;

use super::{Halt, boxes_apart, spend};

/// The most pairs of cells looked at for one pair of faces: a bound on the work, not a
/// tolerance (a ring's wall 0.55 from the ring round it takes a few hundred). With pairs still
/// waiting after it the faces are not proved apart and are asked of the intersector.
pub(super) const PAIRS: usize = 1 << 12;

/// A uv cell of a face that may hold points of it, and its surface's box over the cell.
#[derive(Clone, Copy)]
struct Cell {
    uv: Extent2d,
    image: Extent3d,
}

impl Cell {
    /// `Ok(None)` for a cell with no point of the face; `Err(())` for one not enclosed.
    fn of(s: &Surface, sides: &mut CellSides<'_>, uv: Extent2d) -> Result<Option<Self>, ()> {
        if sides.side_of(uv) == Some(UvSide::Outside) {
            return Ok(None);
        }
        let image = s.box_over(uv).ok_or(())?;
        Ok(Some(Self { uv, image }))
    }

    fn size(&self) -> f64 {
        (self.image.max() - self.image.min()).length()
    }

    /// The cell cut across the parameter it is longer along in space, as three points a side
    /// read it (any cut would do); `None` where it cannot be cut finer.
    fn halves(&self, s: &Surface) -> Option<[Extent2d; 2]> {
        let (lo, hi, m) = (self.uv.min(), self.uv.max(), self.uv.mid());
        let long = |a: Point2, b: Point2| {
            let at = s.point(m);
            (s.point(a) - at).length() + (s.point(b) - at).length()
        };
        let along_u = long(Point2::new(lo.x, m.y), Point2::new(hi.x, m.y));
        let along_v = long(Point2::new(m.x, lo.y), Point2::new(m.x, hi.y));
        if along_u >= along_v {
            (lo.x < m.x && m.x < hi.x).then_some(())?;
            Some([
                Extent2d::from_bounds(lo.x, lo.y, m.x, hi.y)?,
                Extent2d::from_bounds(m.x, lo.y, hi.x, hi.y)?,
            ])
        } else {
            (lo.y < m.y && m.y < hi.y).then_some(())?;
            Some([
                Extent2d::from_bounds(lo.x, lo.y, hi.x, m.y)?,
                Extent2d::from_bounds(lo.x, m.y, hi.x, hi.y)?,
            ])
        }
    }
}

/// Whether faces `a` and `b`, in their uv boxes, are proved further apart than `reach`: every
/// pair of their cells is, each cell with no point of its face dropped. `false` proves
/// nothing; it is also the answer where more than `pairs` pairs of cells would be looked at.
// perf: at most `pairs` pairs of cells ([`PAIRS`]), each cut enclosing two images and two sides, once on a
// pair of faces of separate shells whose boxes meet and no closed form answers; it takes the
// place of the intersector's ask where it proves the pair.
pub(super) fn parted(
    [a, b]: [Face<'_>; 2],
    [ea, eb]: [Extent2d; 2],
    reach: f64,
    pairs: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let surfaces = [a.surface(), b.surface()];
    let mut sides = [a.cell_sides(), b.cell_sides()];
    let [sides_a, sides_b] = &mut sides;
    let (Ok(first), Ok(second)) = (
        Cell::of(surfaces[0], sides_a, ea),
        Cell::of(surfaces[1], sides_b, eb),
    ) else {
        return Ok(false);
    };
    let (Some(first), Some(second)) = (first, second) else {
        return Ok(true);
    };
    let mut todo = vec![(first, second)];
    let mut read = 0;
    while let Some((x, y)) = todo.pop() {
        // Every pair looked at counts, those found apart too.
        if read >= pairs {
            return Ok(false);
        }
        spend(budget, stop)?;
        read += 1;
        if boxes_apart(Some(x.image), Some(y.image), reach) {
            continue;
        }
        let cut_first = x.size() >= y.size();
        let (cut, s, side) = if cut_first {
            (x, surfaces[0], &mut *sides_a)
        } else {
            (y, surfaces[1], &mut *sides_b)
        };
        // Two cells within the reach of each other, both no longer than it: near enough.
        if cut.size() <= reach {
            return Ok(false);
        }
        let Some(halves) = cut.halves(s) else {
            return Ok(false);
        };
        for uv in halves {
            match Cell::of(s, side, uv) {
                Ok(Some(c)) => todo.push(if cut_first { (c, y) } else { (x, c) }),
                Ok(None) => {}
                Err(()) => return Ok(false),
            }
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    //! Squares of side 3 turned 45 degrees about `x`, so that no box of a whole face tells
    //! them from their neighbours: two parallel ones 0.5 apart, and one standing with an edge
    //! on the inside of a level one.
    #![allow(clippy::unwrap_used)]

    use scx_brep::{Brep, Document, FaceId};
    use scx_num::{
        math::Affine,
        vector3d::{Point3, Vec3},
    };
    use scx_testkit::bodies::{Kind, generate};

    use super::*;

    /// Four allowances, as the check asks.
    const REACH: f64 = 4e-5;

    /// The box `[0, 3]^3` (the testkit's cavity) moved by `map`.
    fn cube(map: &Affine) -> Brep {
        let doc = Document::default();
        let mut draft = generate(Kind::Cavity, 0, 1).unwrap().draft;
        draft.transform(map, &doc).unwrap();
        draft.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// The box's face on which `within` holds of its bounding box.
    fn side(within: impl Fn(Extent3d) -> bool) -> FaceId {
        let b = cube(&Affine::IDENTITY);
        b.faces()
            .find(|f| within(f.bounding_box().unwrap()))
            .unwrap()
            .id()
    }

    fn turned(by: Vec3) -> Affine {
        let (o, x) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        Affine::translation(by) * Affine::rotation(o, x, core::f64::consts::FRAC_PI_4).unwrap()
    }

    /// The answer within `pairs` and `limit`, and the pairs looked at.
    fn ask(
        faces: [Face<'_>; 2],
        pairs: usize,
        limit: u64,
        stop: &Stop,
    ) -> (Result<bool, Halt>, u64) {
        let mut budget = Budget::new(limit);
        let boxes = faces.map(|f| f.uv_box().unwrap());
        let got = parted(faces, boxes, REACH, pairs, &mut budget, stop);
        (got, budget.used())
    }

    /// The side `y = 0` of the turned box and the same side moved 0.5 along its normal.
    fn parallel() -> ([Brep; 2], FaceId) {
        let d = 0.5 * core::f64::consts::FRAC_1_SQRT_2;
        let bodies = [Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, d, d)].map(|v| cube(&turned(v)));
        (bodies, side(|b| b.max().y < 0.01))
    }

    #[test]
    fn the_cap_counts_pairs_found_apart() {
        let ([a, b], id) = parallel();
        let faces = [a.face(id).unwrap(), b.face(id).unwrap()];
        let stop = Stop::new();
        let (got, all) = ask(faces, PAIRS, u64::MAX, &stop);
        assert!(matches!(got, Ok(true)), "{got:?}");
        assert!((8..PAIRS as u64).contains(&all), "{all}");
        // Enough for the last pair and no more: proved. One short of it, only a pair that is
        // apart is waiting, and the cap holds all the same; so it does at every smaller cap.
        for pairs in 0..=all {
            let (got, used) = ask(faces, usize::try_from(pairs).unwrap(), u64::MAX, &stop);
            assert!(
                matches!(got, Ok(p) if p == (pairs == all)),
                "{pairs}: {got:?}"
            );
            assert_eq!(used, pairs);
        }
    }

    #[test]
    fn a_rim_on_the_other_face_is_not_proved_apart() {
        // The turned box's lowest edge, its corner line `y = z = 0`, laid on the level top.
        let level = cube(&Affine::IDENTITY);
        let on = cube(&turned(Vec3::new(0.0, 1.5, 3.0)));
        let top = side(|b| b.min().z > 2.99);
        let stop = Stop::new();
        for wall in [side(|b| b.max().y < 0.01), side(|b| b.max().z < 0.01)] {
            let faces = [level.face(top).unwrap(), on.face(wall).unwrap()];
            let (got, all) = ask(faces, PAIRS, u64::MAX, &stop);
            assert!(matches!(got, Ok(false)), "{got:?}");
            assert!((8..=PAIRS as u64).contains(&all), "{all}");
            let (got, used) = ask(faces, 7, u64::MAX, &stop);
            assert!(matches!(got, Ok(false)), "{got:?}");
            assert_eq!(used, 7);
        }
    }

    #[test]
    fn a_spent_budget_and_a_stop_end_it_as_themselves() {
        let ([a, b], id) = parallel();
        let faces = [a.face(id).unwrap(), b.face(id).unwrap()];
        let stop = Stop::new();
        let (got, _) = ask(faces, PAIRS, 7, &stop);
        assert!(matches!(got, Err(Halt::Exhausted)), "{got:?}");
        // The cap reached with the budget: nothing more is charged.
        let (got, used) = ask(faces, 7, 7, &stop);
        assert!(matches!(got, Ok(false)), "{got:?}");
        assert_eq!(used, 7);
        stop.set();
        let (got, used) = ask(faces, PAIRS, u64::MAX, &stop);
        assert!(matches!(got, Err(Halt::Cancelled)), "{got:?}");
        assert_eq!(used, 0);
    }
}
