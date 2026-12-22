// Written for solidcorex. Apache-2.0.
//! The snaps of a dragged dimension (PF5075, research 107 slice S9): the tests of SolidCraft's
//! `cad_geom::dimension_snap`, on scx's types.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_drawing::dimension_snap::{
    Distances, Drawn, FRACTIONS, MAX_NEIGHBOURS, STEPS, Side, Snap, SnapKind, Snaps, across_snaps,
    extension_moved, line_moved_by, snaps,
};
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_profile::Seg2;

const DISTANCES: Distances = Distances {
    part_offset: 10.0,
    spacing: 7.0,
    gap: 1.0,
};

const fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// A level dimension of the edge from (0, 20) to (40, 20), its line at y = 30 and its text's
/// centre 1.5 above it, in the middle.
const EXTENSIONS: [[Point2; 2]; 2] = [[p(0.0, 21.0), p(0.0, 32.0)], [p(40.0, 21.0), p(40.0, 32.0)]];
const DRAGGED: Drawn<'static> = Drawn {
    line: [p(0.0, 30.0), p(40.0, 30.0)],
    extensions: &EXTENSIONS,
    outline: &[],
    text: p(20.0, 31.5),
};

/// A line beside the dragged one, across the same span, at `y`.
fn beside(y: f64) -> [Point2; 2] {
    [p(-5.0, y), p(45.0, y)]
}

fn places(snaps: &Snaps) -> Vec<(f64, SnapKind)> {
    snaps.across.iter().map(|s| (s.at, s.kind)).collect()
}

#[test]
fn alone_a_dimension_snaps_to_the_part_offset_and_its_middle() {
    let snaps = snaps(DRAGGED, &[], DISTANCES).unwrap();
    assert_eq!(snaps.unit, UnitVec2::X);
    // The edge at 20, plus 10, plus the text's lift of 1.5.
    assert_eq!(places(&snaps), [(31.5, SnapKind::PartOffset)]);
    let middle = Snap {
        at: 20.0,
        kind: SnapKind::Centre,
    };
    assert_eq!(snaps.along, [middle]);
}

#[test]
fn a_parallel_dimension_beside_it_gives_whole_spacings_both_ways() {
    let snaps = snaps(DRAGGED, &[beside(37.0)], DISTANCES).unwrap();
    let want = [
        (17.5, SnapKind::Spacing { steps: 3 }),
        (24.5, SnapKind::Spacing { steps: 2 }),
        // 37 - 7 = 30 is also the part offset, which is kept.
        (31.5, SnapKind::PartOffset),
        (45.5, SnapKind::Spacing { steps: 1 }),
        (52.5, SnapKind::Spacing { steps: 2 }),
        (59.5, SnapKind::Spacing { steps: 3 }),
    ];
    assert_eq!(places(&snaps), want);
}

/// Of two snaps at one place the lesser kind is kept, whichever a roundoff puts first.
#[test]
fn the_lesser_kind_is_kept_at_one_place_whatever_the_roundoff() {
    for off in [-5e-7, 0.0, 5e-7] {
        let found = across_snaps(Some(20.0 + off), Side::Left, 30.0, &[37.0], DISTANCES);
        let there: Vec<&Snap> = found.iter().filter(|s| (s.at - 30.0).abs() < 0.1).collect();
        assert_eq!(there.len(), 1, "{found:?}");
        assert_eq!(there[0].kind, SnapKind::PartOffset, "{off}");
    }
}

#[test]
fn between_two_parallel_dimensions_it_snaps_to_halves_thirds_and_quarters() {
    let none = Distances {
        part_offset: 0.0,
        spacing: 0.0,
        gap: 1.0,
    };
    let snaps = snaps(DRAGGED, &[beside(30.0), beside(51.0)], none).unwrap();
    let want = [
        (36.75, SnapKind::Fraction { num: 1, den: 4 }),
        (38.5, SnapKind::Fraction { num: 1, den: 3 }),
        (42.0, SnapKind::Fraction { num: 1, den: 2 }),
        (45.5, SnapKind::Fraction { num: 2, den: 3 }),
        (47.25, SnapKind::Fraction { num: 3, den: 4 }),
    ];
    assert_eq!(places(&snaps), want);
}

#[test]
fn two_dimensions_on_one_line_leave_no_gap_to_divide() {
    let snaps = snaps(DRAGGED, &[beside(37.0), beside(37.0)], DISTANCES).unwrap();
    let is_fraction = |s: &Snap| matches!(s.kind, SnapKind::Fraction { .. });
    assert!(!snaps.across.iter().any(is_fraction), "{snaps:?}");
}

#[test]
fn a_slanted_or_distant_dimension_gives_no_snaps() {
    let slanted = [p(0.0, 40.0), p(40.0, 41.0)];
    let off_to_the_side = [p(60.0, 40.0), p(90.0, 40.0)];
    let upright = [p(20.0, 40.0), p(20.0, 80.0)];
    let others = [slanted, off_to_the_side, upright];
    let snaps = snaps(DRAGGED, &others, DISTANCES).unwrap();
    assert_eq!(places(&snaps), [(31.5, SnapKind::PartOffset)]);
}

/// The same dimension below its edge, its line drawn right to left: the part offset is below.
#[test]
fn a_line_running_the_other_way_or_below_snaps_the_same() {
    let extensions = [[p(0.0, 19.0), p(0.0, 8.0)], [p(40.0, 19.0), p(40.0, 8.0)]];
    let below = Drawn {
        line: [p(40.0, 10.0), p(0.0, 10.0)],
        extensions: &extensions,
        outline: &[],
        text: p(20.0, 8.5),
    };
    let snaps = snaps(below, &[beside(3.0)], DISTANCES).unwrap();
    let moved = snaps.snapped(p(20.0, 8.8), 1.0);
    assert_eq!(moved.across.map(|s| s.kind), Some(SnapKind::PartOffset));
    assert!((moved.at.y - 8.5).abs() < 1e-12, "{moved:?}");
}

#[test]
fn a_point_in_a_snap_s_zone_lands_on_it_and_one_outside_stays() {
    let snaps = snaps(DRAGGED, &[beside(37.0)], DISTANCES).unwrap();
    let near = snaps.snapped(p(20.6, 45.0), 1.0);
    assert!(near.at.distance(p(20.0, 45.5)) < 1e-12, "{near:?}");
    let kinds = (near.across.map(|s| s.kind), near.along.map(|s| s.kind));
    let spacing = SnapKind::Spacing { steps: 1 };
    assert_eq!(kinds, (Some(spacing), Some(SnapKind::Centre)));
    let far = snaps.snapped(p(25.0, 48.0), 1.0);
    let stays = (p(25.0, 48.0), None, None);
    assert_eq!((far.at, far.across, far.along), stays);
}

#[test]
fn hostile_numbers_snap_nothing() {
    let nan = f64::NAN;
    for line in [[p(0.0, 30.0), p(0.0, 30.0)], [p(nan, 30.0), p(40.0, 30.0)]] {
        assert_eq!(snaps(Drawn { line, ..DRAGGED }, &[], DISTANCES), None);
    }
    let text = p(20.0, f64::INFINITY);
    assert_eq!(snaps(Drawn { text, ..DRAGGED }, &[], DISTANCES), None);
    for bad in [0.0, -7.0, nan, f64::INFINITY] {
        let distances = Distances {
            part_offset: bad,
            spacing: bad,
            gap: 1.0,
        };
        let snaps = snaps(DRAGGED, &[beside(37.0)], distances).unwrap();
        assert!(snaps.across.is_empty(), "{bad}: {snaps:?}");
    }
    let no_gap = Distances {
        gap: nan,
        ..DISTANCES
    };
    assert_eq!(snaps(DRAGGED, &[], no_gap).unwrap().reach, None);
    let wild = [
        beside(nan),
        beside(1e300),
        beside(-1e300),
        [p(nan, nan), p(1.0, 1.0)],
    ];
    let snaps = snaps(DRAGGED, &wild, DISTANCES).unwrap();
    assert!(snaps.across.iter().all(|s| s.at.is_finite()), "{snaps:?}");
    for zone in [0.0, -1.0, nan, f64::INFINITY] {
        let moved = snaps.snapped(p(20.0, 31.5), zone);
        assert_eq!((moved.across, moved.along), (None, None), "{zone}");
    }
}

/// With its line at 30 and lines at every whole number from 40 to 72, the line at 65 gives 72,
/// where a line is that is not one of the nearest.
#[test]
fn no_snap_lands_on_any_line_beside_it_however_far() {
    let beside: Vec<f64> = (40..=72).map(f64::from).collect();
    assert!(beside.len() > MAX_NEIGHBOURS);
    let found = across_snaps(None, Side::Left, 30.0, &beside, DISTANCES);
    let on_a_line = |s: &Snap| beside.iter().any(|line| (s.at - line).abs() <= 1e-9);
    assert!(!found.iter().any(on_a_line), "{found:?}");
}

#[test]
fn a_crowded_sheet_gives_at_most_its_nearest_neighbours_snaps() {
    let crowd: Vec<[Point2; 2]> = (0..500).map(|i| beside(40.0 + f64::from(i))).collect();
    let across = snaps(DRAGGED, &crowd, DISTANCES).unwrap().across;
    let spacings = MAX_NEIGHBOURS * 2 * usize::from(STEPS);
    assert!(across.len() <= 1 + spacings + (MAX_NEIGHBOURS - 1) * FRACTIONS.len());
    // The nearest are kept: the line at 40 gives 33 and the lift, where no line is.
    let nearest = across.iter().any(|s| (s.at - 34.5).abs() < 1e-9);
    assert!(nearest, "{across:?}");
}

/// Also a short one, measured at y = 0 with its line at y = 2: it runs from 1 to 4, so its end by
/// the part is the nearer to the line.
#[test]
fn an_extension_line_stretches_with_its_dimension_line() {
    let up = |y: f64| Vec2::new(0.0, y);
    let moved = extension_moved([p(30.0, 2.0), p(30.0, 12.0)], up(5.0));
    assert_eq!(moved, [p(30.0, 2.0), p(30.0, 17.0)]);
    let short = extension_moved([p(30.0, 1.0), p(30.0, 4.0)], up(1.0));
    assert_eq!(short, [p(30.0, 1.0), p(30.0, 5.0)]);
}

#[test]
fn only_a_move_across_moves_the_line() {
    let by = |unit, x, y| line_moved_by(unit, Vec2::new(x, y));
    assert_eq!(by(UnitVec2::X, 5.0, -2.0), Vec2::new(0.0, -2.0));
    assert_eq!(by(UnitVec2::X, 5.0, 0.0), Vec2::ZERO);
    assert_eq!(by(UnitVec2::Y, 3.0, 9.0), Vec2::new(3.0, 0.0));
}

/// The line is above its edge at y = 20: a point below the edge is on the other side, where the
/// line has other snaps; one on the edge is on the line's.
#[test]
fn a_point_past_what_is_measured_is_on_its_other_side() {
    let of = snaps(DRAGGED, &[], DISTANCES).unwrap();
    assert_eq!(of.reach, Some(20.0));
    for (y, side) in [
        (30.0, Side::Left),
        (40.0, Side::Left),
        (20.0, Side::Left),
        (19.0, Side::Right),
    ] {
        assert_eq!(of.side(p(5.0, y)), side, "{y}");
    }
    let alone = Drawn {
        extensions: &[],
        ..DRAGGED
    };
    let of = snaps(alone, &[], DISTANCES).unwrap();
    assert_eq!((of.reach, of.side(p(5.0, 19.0))), (None, Side::Left));
}

/// A block under the measured edge at y = 20, from x = 0 to 40, down to y = -10.
fn block() -> Vec<Seg2> {
    let corners = [
        p(0.0, 20.0),
        p(40.0, 20.0),
        p(40.0, -10.0),
        p(0.0, -10.0),
        p(0.0, 20.0),
    ];
    let line = |w: &[Point2]| Seg2::Line { a: w[0], b: w[1] };
    corners.windows(2).map(line).collect()
}

/// Where the edge at y = 20 dimensioned below the block, its line at y = -25 and its text 1.5
/// above that, has its part offset, with the block's `outline`.
fn part_offset_below(outline: &[Seg2]) -> f64 {
    let extensions = [
        [p(0.0, 19.0), p(0.0, -27.0)],
        [p(40.0, 19.0), p(40.0, -27.0)],
    ];
    let dragged = Drawn {
        line: [p(0.0, -25.0), p(40.0, -25.0)],
        extensions: &extensions,
        outline,
        text: p(20.0, -23.5),
    };
    let of = snaps(dragged, &[], DISTANCES).unwrap();
    assert_eq!(of.across.len(), 1, "{of:?}");
    assert_eq!(of.across[0].kind, SnapKind::PartOffset);
    of.across[0].at
}

#[test]
fn past_a_thick_part_the_part_offset_is_clear_of_its_far_outline() {
    // 10 below the block's bottom at -10, plus the lift; not 10 below the edge, inside the block.
    assert_eq!(part_offset_below(&block()), -18.5);
}

#[test]
fn on_its_own_side_the_part_offset_is_clear_of_an_outline_past_what_is_measured() {
    // Two hole centres at y = 10 under the block's top at 20: the line clears the top.
    let extensions = [[p(0.0, 11.0), p(0.0, 32.0)], [p(40.0, 11.0), p(40.0, 32.0)]];
    let outline = block();
    let dragged = Drawn {
        extensions: &extensions,
        outline: &outline,
        ..DRAGGED
    };
    let of = snaps(dragged, &[], DISTANCES).unwrap();
    assert_eq!(places(&of), [(31.5, SnapKind::PartOffset)]);
}

#[test]
fn only_the_outline_within_its_span_moves_the_part_offset() {
    let mut outline = block();
    // A tab past the span does nothing; a slope is at y = -20 where it leaves the span, x = 40.
    outline.push(Seg2::Line {
        a: p(60.0, -40.0),
        b: p(80.0, -40.0),
    });
    outline.push(Seg2::Line {
        a: p(30.0, -10.0),
        b: p(50.0, -30.0),
    });
    assert!((part_offset_below(&outline) + 28.5).abs() < 1e-9);
}

#[test]
fn a_curved_outline_is_followed_round() {
    // Half a circle and a whole one of radius 5 under y = -10 at x = 20: down to y = -15.
    for sweep in [PI, 2.0 * PI, -2.0 * PI] {
        let mut outline = block();
        outline.push(Seg2::Arc {
            centre: p(20.0, -10.0),
            radius: 5.0,
            start: PI,
            sweep,
        });
        let at = part_offset_below(&outline);
        assert!((at + 23.5).abs() < 0.02, "{sweep}: {at}");
    }
}

#[test]
fn an_outline_with_no_numbers_leaves_the_part_offset_on_what_is_measured() {
    let outline = [Seg2::Line {
        a: p(f64::NAN, -50.0),
        b: p(20.0, f64::INFINITY),
    }];
    // From the edge alone: 20 - 10, plus the lift.
    assert_eq!(part_offset_below(&outline), 11.5);
}
