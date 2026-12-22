// Written for solidcorex. Apache-2.0.
//! Broken views (PF5075, research 107 slice S9): the tests of SolidCraft's `cad_geom::drawing_break`
//! and of the app's map over it, on scx's types, and closed forms for the cut strokes, the marks
//! and the box, which those do not test.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

use scx_drawing::view_break::{
    Band, BreakError, BreakMap, BrokenView, CutStroke, MAX_BREAKS, MAX_CUT_WORK, Placement,
    cut_coordinate, same_shortening_axis, zigzag,
};
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_profile::Seg2;

/// The app's largest paper coordinate (mm).
const PAPER: f64 = 100_000.0;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn band(start: f64, end: f64, gap: f64) -> Band {
    Band { start, end, gap }
}

fn near(a: Point2, b: Point2) {
    assert!(a.distance(b) < 1e-8, "{a:?} against {b:?}");
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-9, "{a} against {b}");
}

/// Breaks that shorten the view square to their lines.
fn normal_map(angle: f64, factor: f64, bands: &[Band]) -> Result<BreakMap, BreakError> {
    let axis = UnitVec2::from_angle(angle).map_or(UnitVec2::X, UnitVec2::perp);
    BreakMap::new(angle, axis, factor, bands, PAPER)
}

/// Upright break lines: a band's coordinates are x.
fn map(factor: f64, bands: &[Band]) -> BreakMap {
    normal_map(-FRAC_PI_2, factor, bands).unwrap()
}

/// A view at (100, 50) on the sheet, at full size.
fn view(bands: &[Band]) -> BrokenView {
    BrokenView::new(p(100.0, 50.0), map(1.0, bands)).unwrap()
}

fn line(a: Point2, b: Point2) -> Seg2 {
    Seg2::Line { a, b }
}

fn cut(view: &BrokenView, path: &[Seg2]) -> CutStroke {
    view.stroke(path, 0.01, MAX_CUT_WORK).unwrap()
}

#[test]
fn shortening_keeps_true_length_and_a_fixed_paper_gap_at_every_scale() {
    for factor in [0.25, 0.5, 1.0, 2.0] {
        let m = map(factor, &[band(60.0, 140.0, 5.0)]);
        let shown = m.to_paper(p(200.0, 0.0)).unwrap().unwrap();
        near(shown, p(120.0 * factor + 5.0, 0.0));
        near(m.to_model(shown).unwrap().unwrap(), p(200.0, 0.0));
        close(m.shortening(), 80.0 * factor - 5.0);
        assert_eq!(m.to_paper(p(100.0, 0.0)), Ok(None));
        assert_eq!(m.to_model(p(60.0 * factor + 2.5, 0.0)), Ok(None));
    }
}

/// An edge keeps its direction on one side of every band or along the shortening axis; one across a
/// band at a slant is turned, and one that ends in a removed band has none to show.
#[test]
fn a_line_keeps_its_direction_unless_it_crosses_a_break_at_a_slant() {
    let m = map(0.5, &[band(60.0, 140.0, 5.0)]);
    for (a, b, keeps) in [
        (p(160.0, 50.0), p(200.0, 10.0), true),
        (p(0.0, 0.0), p(40.0, 30.0), true),
        (p(0.0, 50.0), p(160.0, 50.0), true),
        (p(200.0, 50.0), p(0.0, 50.0), true),
        (p(40.0, 0.0), p(160.0, 50.0), false),
        (p(0.0, 0.0), p(100.0, 0.0), false),
        (p(10.0, 10.0), p(10.0, 10.0), false),
    ] {
        assert_eq!(m.keeps_direction(a, b), Ok(keeps), "{a:?} {b:?}");
        let placed = BrokenView::new(p(7.0, -3.0), m.clone()).unwrap();
        let [a, b] = [a, b].map(|q| placed.placement().to_paper(q));
        assert_eq!(placed.keeps_direction(a, b), Ok(keeps), "{a:?} {b:?}");
    }
}

#[test]
fn line_clipping_keeps_both_sides_and_reversed_paths() {
    let m = map(0.5, &[band(60.0, 140.0, 5.0)]);
    let (a, b) = (p(0.0, 10.0), p(200.0, 10.0));
    let pieces = m.line(a, b).unwrap();
    let want = [[p(0.0, 5.0), p(30.0, 5.0)], [p(35.0, 5.0), p(65.0, 5.0)]];
    assert_eq!(pieces.len(), 2);
    for (got, want) in pieces.iter().flatten().zip(want.iter().flatten()) {
        near(*got, *want);
    }
    let back: Vec<Point2> = m.line(b, a).unwrap().into_iter().flatten().collect();
    for (got, want) in back.iter().rev().zip(want.iter().flatten()) {
        near(*got, *want);
    }
}

#[test]
fn several_bands_in_any_order() {
    let m = map(1.0, &[band(170.0, 130.0, 4.0), band(60.0, 30.0, 3.0)]);
    assert_eq!(m.bands(), [band(30.0, 60.0, 3.0), band(130.0, 170.0, 4.0)]);
    let shown = m.to_paper(p(200.0, 12.0)).unwrap().unwrap();
    near(shown, p(137.0, 12.0));
    near(m.to_model(shown).unwrap().unwrap(), p(200.0, 12.0));
    assert_eq!(m.line(p(0.0, 0.0), p(200.0, 0.0)).unwrap().len(), 3);
    for (got, want) in m.paper_gaps().iter().zip([[30.0, 33.0], [103.0, 107.0]]) {
        close(got[0], want[0]);
        close(got[1], want[1]);
    }
    near(
        map(1.0, &[]).to_paper(p(200.0, 12.0)).unwrap().unwrap(),
        p(200.0, 12.0),
    );
}

#[test]
fn slanted_cuts_keep_a_level_plate_and_its_holes_in_line() {
    let angle = (-42.0_f64).to_radians();
    let m = BreakMap::new(angle, UnitVec2::X, 1.0, &[band(75.0, 130.0, 8.0)], PAPER).unwrap();
    for x in [25.0, 215.0] {
        close(m.to_paper(p(x, 35.0)).unwrap().unwrap().y, 35.0);
    }
    for y in [0.0, 70.0] {
        let pieces = m.line(p(0.0, y), p(240.0, y)).unwrap();
        assert_eq!(pieces.len(), 2);
        pieces.iter().flatten().for_each(|q| close(q.y, y));
    }
}

#[test]
fn alignment_and_the_gap_along_the_axis_hold_when_turned_scaled_and_reversed() {
    for angle in [-140.0_f64, -90.0, -42.0, 30.0, 90.0, 135.0].map(f64::to_radians) {
        let n = UnitVec2::from_angle(angle).unwrap().perp();
        for factor in [0.25, 0.5, 1.0, 2.0] {
            for axis in [UnitVec2::X, -UnitVec2::X] {
                let bands = [band(n.x * 80.0, n.x * 160.0, 5.0)];
                let m = BreakMap::new(angle, axis, factor, &bands, PAPER).unwrap();
                for x in [25.0, 215.0] {
                    let shown = m.to_paper(p(x, 0.0)).unwrap().unwrap();
                    close(shown.y, 0.0);
                    near(m.to_model(shown).unwrap().unwrap(), p(x, 0.0));
                }
                let pieces = m.line(p(0.0, 0.0), p(240.0, 0.0)).unwrap();
                assert_eq!(pieces.len(), 2);
                close(pieces[1][0].x - pieces[0][1].x, 5.0);
                close(m.shortening(), 80.0 * factor - 5.0);
            }
        }
    }
    let bands = [band(30.0, 60.0, 5.0)];
    let m = BreakMap::new(-FRAC_PI_4, UnitVec2::Y, 1.0, &bands, PAPER).unwrap();
    let shown = m.to_paper(p(10.0, 100.0)).unwrap().unwrap();
    assert_eq!(shown.x, 10.0);
    near(m.to_model(shown).unwrap().unwrap(), p(10.0, 100.0));
}

#[test]
fn lines_along_the_shortening_axis_are_refused() {
    for angle in [0.0, 1e-8, PI] {
        let made = BreakMap::new(angle, UnitVec2::X, 1.0, &[band(0.0, 100.0, 5.0)], PAPER);
        assert_eq!(made, Err(BreakError::AlongAxis));
    }
    assert!(same_shortening_axis(UnitVec2::X, -UnitVec2::X));
    assert!(!same_shortening_axis(UnitVec2::X, UnitVec2::Y));
}

#[test]
fn slanted_and_level_lines_use_the_same_map() {
    for angle in [0.0, FRAC_PI_4, FRAC_PI_2, -FRAC_PI_4] {
        let m = normal_map(angle, 0.5, &[band(20.0, 60.0, 5.0)]).unwrap();
        let (normal, tangent) = (*m.normal(), -*m.normal().perp());
        let model = (normal * 100.0 + tangent * 30.0).to_point();
        let shown = m.to_paper(model).unwrap().unwrap();
        near(shown, (normal * 35.0 + tangent * 15.0).to_point());
        near(m.to_model(shown).unwrap().unwrap(), model);
        let across = m.line(Point2::ORIGIN, (normal * 100.0).to_point());
        assert_eq!(across.unwrap().len(), 2);
    }
}

#[test]
fn break_lines_stay_and_lines_in_removed_bands_go() {
    let m = normal_map(0.0, 1.0, &[band(20.0, 60.0, 5.0)]).unwrap();
    near(m.to_paper(p(10.0, 20.0)).unwrap().unwrap(), p(10.0, 20.0));
    near(m.to_paper(p(10.0, 60.0)).unwrap().unwrap(), p(10.0, 25.0));
    assert_eq!(m.line(p(0.0, 40.0), p(100.0, 40.0)), Ok(Vec::new()));
    assert_eq!(m.line(p(0.0, 20.0), p(100.0, 20.0)).unwrap().len(), 1);
}

#[test]
fn slanted_break_lines_survive_the_roundoff_of_their_coordinates() {
    for end in [60.0, 800_000_000.0] {
        for degrees in -179..180 {
            let angle = f64::from(degrees).to_radians();
            // The far band's lines are past the app's paper at half scale.
            let m = normal_map(angle, 0.5, &[band(20.0, end, 5.0)]).unwrap();
            let (normal, tangent) = (*m.normal(), -*m.normal().perp());
            let at = |across: f64, along: f64| (normal * across + tangent * along).to_point();
            assert_eq!(m.to_model(at(12.5, 3.5)), Ok(None), "{degrees}");
            for coordinate in [20.0, end] {
                let model = at(coordinate, 7.0);
                let shown = m.to_paper(model).unwrap().unwrap();
                let back = m.to_model(shown).unwrap().unwrap();
                assert!(back.distance(model) <= 32.0 * f64::EPSILON * coordinate + 1e-8);
            }
        }
    }
}

#[test]
fn hostile_breaks_are_refused_by_name() {
    let one = |b: Band| normal_map(0.0, 1.0, &[b]).unwrap_err();
    for b in [
        band(f64::NAN, 10.0, 1.0),
        band(0.0, f64::INFINITY, 1.0),
        band(0.0, 0.0, 1.0),
        band(0.0, 10.0, 0.0),
        band(0.0, 10.0, 10.0),
        band(0.0, 10.0, f64::NAN),
        band(0.0, 2e9, 1.0),
    ] {
        assert_eq!(one(b), BreakError::Band, "{b:?}");
    }
    assert_eq!(normal_map(f64::NAN, 1.0, &[]), Err(BreakError::Angle));
    assert_eq!(normal_map(2e6, 1.0, &[]), Err(BreakError::Angle));
    for b in [
        band(1e9 - 1e-6, 1e9, 1e-8),
        band(100_000.0, 100_010.0, 1.1e-9),
        band(0.0, 800_000_000.0, 1e-6),
    ] {
        assert_eq!(one(b), BreakError::Indistinct, "{b:?}");
    }
    for second in [band(10.0, 30.0, 1.0), band(20.0, 30.0, 1.0)] {
        let made = normal_map(0.0, 1.0, &[band(0.0, 20.0, 1.0), second]);
        assert_eq!(made, Err(BreakError::Overlap));
    }
    let start = |i: usize| f64::from(u32::try_from(i).unwrap()) * 20.0;
    let mut bands: Vec<Band> = (0..MAX_BREAKS)
        .map(|i| band(start(i), start(i) + 10.0, 1.0))
        .collect();
    assert!(normal_map(0.0, 1.0, &bands).is_ok());
    bands.push(band(2000.0, 2010.0, 1.0));
    assert_eq!(normal_map(0.0, 1.0, &bands), Err(BreakError::TooManyBreaks));
    for factor in [f64::NAN, f64::INFINITY, 0.0, -1.0] {
        let made = BreakMap::new(-FRAC_PI_2, UnitVec2::X, factor, &[], 100.0);
        assert_eq!(made, Err(BreakError::Placement));
        let place = Placement::new(Point2::ORIGIN, factor);
        assert_eq!(place, Err(BreakError::Placement));
    }
}

#[test]
fn hostile_points_are_refused() {
    let m = map(1.0, &[]);
    assert!(m.shortening().is_sign_positive());
    for bad in [p(f64::NAN, 0.0), p(1e6, 0.0)] {
        assert_eq!(m.to_paper(bad), Err(BreakError::Coordinate));
    }
    let far = m.to_model(p(f64::INFINITY, 0.0));
    assert_eq!(far, Err(BreakError::Coordinate));
    let none = m.line(Point2::ORIGIN, Point2::ORIGIN);
    assert_eq!(none, Err(BreakError::NoLength));
}

#[test]
fn a_view_off_the_origin_keeps_slanted_rails_in_line_at_half_scale() {
    let n = core::f64::consts::FRAC_1_SQRT_2;
    let bands = [band(20.0 * n, 60.0 * n, 3.0)];
    let m = BreakMap::new(-FRAC_PI_4, UnitVec2::X, 0.5, &bands, 1000.0).unwrap();
    let broken = BrokenView::new(p(11.0, -9.0), m).unwrap();
    for y in [0.0, 8.0] {
        let model = p(80.0, y);
        let unbroken = broken.placement().to_paper(model);
        let shown = broken.paper_point(unbroken).unwrap().unwrap();
        assert!(shown.distance(p(34.0, -9.0 + y * 0.5)) < 1e-12);
        let back = broken.model_point(shown).unwrap().unwrap();
        assert!(back.distance(model) < 1e-12);
    }
}

/// A step too short to have a direction is kept or removed whole, so its stroke stays joined.
#[test]
fn a_step_too_short_to_cut_goes_with_its_middle() {
    let v = view(&[band(40.0, 80.0, 5.0)]);
    let at = |x: f64| v.placement().to_paper(p(x, 0.0));
    let step = |x: f64| v.line(at(x), at(x + 5e-10)).unwrap();
    assert_eq!(step(20.0).len(), 1);
    assert_eq!(step(60.0).len(), 0);
    near(step(100.0)[0][0], p(165.0, 50.0));
    assert_eq!(v.line(at(1.0), at(1.0)), Ok(Vec::new()));
}

/// A circle of radius 10 about x = 40, where the band starts: its left half stays, from its top
/// round to its bottom, and its right half goes.
#[test]
fn an_arc_is_cut_where_it_crosses_a_break_line() {
    let v = view(&[band(40.0, 80.0, 5.0)]);
    let circle = |x: f64, start: f64| Seg2::Arc {
        centre: v.placement().to_paper(p(x, 0.0)),
        radius: 10.0,
        start,
        sweep: TAU,
    };
    let kept = v.arc(&circle(40.0, 0.0)).unwrap();
    assert_eq!(kept.len(), 1);
    near(kept[0].start().unwrap(), p(140.0, 60.0));
    near(kept[0].end().unwrap(), p(140.0, 40.0));
    near(kept[0].point(0.5).unwrap(), p(130.0, 50.0));
    // Past the band it moves by 40 - 5 and stays whole, even where it touches the line.
    for x in [90.0, 100.0] {
        let kept = v.arc(&circle(x, 1.0)).unwrap();
        assert_eq!(kept.len(), 1);
        let Seg2::Arc { centre, sweep, .. } = kept[0] else {
            panic!("an arc stays one: {kept:?}")
        };
        near(centre, p(100.0 + x - 35.0, 50.0));
        assert_eq!(sweep, TAU);
    }
    assert_eq!(v.arc(&circle(60.0, 0.0)), Ok(Vec::new()));
    let not_an_arc = v.arc(&line(p(0.0, 0.0), p(1.0, 0.0)));
    assert_eq!(not_an_arc, Err(BreakError::NotAnArc));
}

/// A plate 120 by 20 whose outline starts in the middle of its left side.
fn plate(v: &BrokenView) -> Vec<Seg2> {
    let corners = [
        (0.0, 10.0),
        (0.0, 0.0),
        (120.0, 0.0),
        (120.0, 20.0),
        (0.0, 20.0),
        (0.0, 10.0),
    ];
    let at: Vec<Point2> = corners
        .iter()
        .map(|&(x, y)| v.placement().to_paper(p(x, y)))
        .collect();
    at.windows(2).map(|w| line(w[0], w[1])).collect()
}

#[test]
fn a_broken_plate_is_two_runs_and_marked_across_its_height() {
    let v = view(&[band(40.0, 80.0, 5.0)]);
    let stroke = cut(&v, &plate(&v));
    // The run that starts mid-side carries on from the one that ends there.
    assert_eq!(stroke.runs.len(), 2);
    assert_eq!(stroke.runs[0].len(), 4);
    near(stroke.runs[0][0].start().unwrap(), p(140.0, 70.0));
    near(stroke.runs[0][3].end().unwrap(), p(140.0, 50.0));
    near(stroke.runs[1][0].start().unwrap(), p(145.0, 50.0));
    assert!(!stroke.ends_at_start);
    assert_eq!(stroke.cut_points.len(), 4);
    // 5 segments cut, 7 pieces kept.
    assert_eq!(stroke.work, 12);
    let marks = v
        .end_marks(&stroke.outline, Some(&stroke.cut_points))
        .unwrap();
    assert_eq!(marks, v.end_marks(&stroke.outline, None).unwrap());
    assert_eq!(marks.len(), 2);
    for ([low, high], x) in marks.into_iter().zip([140.0, 145.0]) {
        close(low.x, x);
        close(high.x, x);
        close((low.y - high.y).abs(), 20.0);
        close(low.y.min(high.y), 50.0);
    }
    let whole = Extent2d::spanning(p(100.0, 50.0), p(220.0, 70.0)).unwrap();
    let left = v.boundary(whole).unwrap();
    near(left.min(), p(100.0, 50.0));
    near(left.max(), p(185.0, 70.0));
}

#[test]
fn a_closed_stroke_the_breaks_miss_stays_whole() {
    let v = view(&[band(200.0, 240.0, 5.0)]);
    let stroke = cut(&v, &plate(&v));
    assert_eq!(stroke.runs.len(), 1);
    assert!(stroke.ends_at_start && stroke.cut_points.is_empty());
    let none = v.end_marks(&stroke.outline, Some(&stroke.cut_points));
    assert_eq!(none, Err(BreakError::NoCrossing));
}

/// A slot whose round end reaches just to the break line, drawn as two arcs that meet there: with
/// the cut points known it crosses nothing, so the plate round it is marked.
#[test]
fn a_stroke_that_only_touches_a_break_line_is_no_crossing() {
    let v = view(&[band(40.0, 80.0, 5.0)]);
    let centre = v.placement().to_paper(p(35.0, 10.0));
    let quarter = |start: f64| Seg2::Arc {
        centre,
        radius: 5.0,
        start,
        sweep: FRAC_PI_2,
    };
    let slot = cut(&v, &[quarter(-FRAC_PI_2), quarter(0.0)]);
    assert!(slot.cut_points.is_empty());
    let mut outline = cut(&v, &plate(&v));
    outline.outline.extend(slot.outline);
    let marks = v.end_marks(&outline.outline, Some(&outline.cut_points));
    assert_eq!(marks.unwrap().len(), 2);
    let unknown = v.end_marks(&outline.outline, None);
    assert_eq!(unknown, Err(BreakError::ManyCrossings));
}

/// A line that ends on a break line, a roundoff to either side of it, leaves no speck past it.
#[test]
fn a_line_ending_on_a_break_line_leaves_no_speck_past_it() {
    let bands = [band(0.0, 30.0, 2.0)];
    let m = map(1.0, &bands);
    for off in [-1e-10, -1e-15, 0.0, 1e-15, 1e-10] {
        let (inside, end) = (p(15.0, -10.0), p(off, -10.0));
        assert_eq!(m.line(inside, end), Ok(vec![]), "{off}");
        assert_eq!(m.line(end, inside), Ok(vec![]), "{off}");
        assert_eq!(m.line(p(-5.0, -10.0), end).unwrap().len(), 1, "{off}");
        // The same on the sheet, where the view's origin is at (100, 50).
        let on_sheet = cut(&view(&bands), &[line(p(115.0, 40.0), p(100.0 + off, 40.0))]);
        assert!(on_sheet.runs.is_empty(), "{off}: {on_sheet:?}");
    }
}

#[test]
fn a_curve_is_cut_as_chords_within_the_limit_given() {
    let v = view(&[band(40.0, 80.0, 5.0)]);
    let at = |x: f64, y: f64| v.placement().to_paper(p(x, y));
    // y = 0 to 0 over x = 0 to 120, 15 high: a cubic with x linear in its parameter.
    let curve = Seg2::Cubic {
        p0: at(0.0, 0.0),
        p1: at(40.0, 20.0),
        p2: at(80.0, 20.0),
        p3: at(120.0, 0.0),
    };
    let stroke = cut(&v, &[curve]);
    assert_eq!(stroke.runs.len(), 2);
    let ends = |run: &[Seg2]| {
        let (first, last) = (run.first().unwrap(), run.last().unwrap());
        (first.start().unwrap(), last.end().unwrap())
    };
    let (_, left) = ends(&stroke.runs[0]);
    let (right, far) = ends(&stroke.runs[1]);
    // At x = 40 and 80 the curve is 60 (1/3)(2/3) = 13.33 high.
    for (got, x) in [(left, 140.0), (right, 145.0)] {
        close(got.x, x);
        assert!((got.y - 50.0 - 40.0 / 3.0).abs() < 0.01, "{got:?}");
    }
    near(far, p(185.0, 50.0));
    let short = v.stroke(&[curve], 0.01, stroke.work - 1);
    assert_eq!(short, Err(BreakError::TooMuchWork));
    assert!(v.stroke(&[curve], 0.01, stroke.work).is_ok());
    for chord in [0.0, f64::NAN] {
        let none = v.stroke(&[curve], chord, MAX_CUT_WORK);
        assert_eq!(none, Err(BreakError::Curve));
    }
}

/// A break line being placed, across the box of the view's plane and the break already there.
#[test]
fn a_new_break_line_is_shown_across_the_view_s_box() {
    let plane = Extent2d::spanning(p(0.0, 0.0), p(120.0, 20.0)).unwrap();
    let v = view(&[band(40.0, 80.0, 5.0)]);
    let upright = v.cut_line(plane, -FRAC_PI_2, 100.0).unwrap();
    assert_eq!(upright.len(), 1);
    close(upright[0][0].x, 165.0);
    close((upright[0][0].y - upright[0][1].y).abs(), 20.0);
    // Along the plate, it is cut by the break there is.
    let level = v.cut_line(plane, 0.0, 10.0).unwrap();
    assert_eq!(level.len(), 2);
    assert_eq!(v.cut_line(plane, -FRAC_PI_2, 130.0), Ok(Vec::new()));
    assert_eq!(v.cut_line(plane, -FRAC_PI_2, 60.0), Ok(Vec::new()));
    let bad = v.cut_line(plane, f64::NAN, 1.0);
    assert_eq!(bad, Err(BreakError::Angle));
    close(cut_coordinate(-FRAC_PI_2, p(30.0, 7.0)).unwrap(), 30.0);
}

/// A line through two opposite corners of a box meets two sides at each, at points a roundoff
/// apart: it still goes from corner to corner.
#[test]
fn a_break_line_through_a_box_s_corners_goes_from_corner_to_corner() {
    let place = Placement::new(Point2::ORIGIN, 1e-6).unwrap();
    for i in 1..200 {
        let far = p(1e8 + f64::from(i) * 0.37, 7e7 - f64::from(i) * 1.3);
        let plane = Extent2d::spanning(Point2::ORIGIN, far).unwrap();
        let angle = far.to_vec().angle();
        let coordinate = cut_coordinate(angle, Point2::ORIGIN).unwrap();
        let ends = place.cut_line(plane, angle, coordinate).unwrap().unwrap();
        close(ends[0].distance(ends[1]), far.to_vec().length() * 1e-6);
    }
}

#[test]
fn a_break_that_takes_the_whole_view_leaves_no_box() {
    let v = view(&[band(-10.0, 130.0, 5.0)]);
    let whole = Extent2d::spanning(p(100.0, 50.0), p(220.0, 70.0)).unwrap();
    assert_eq!(v.boundary(whole), Err(BreakError::NothingLeft));
}

#[test]
fn a_zigzag_runs_from_end_to_end_with_low_teeth_on_a_short_mark() {
    for (length, height) in [(48.0, 0.7), (12.0, 0.5)] {
        let (a, b) = (p(3.0, 4.0), p(3.0 + length, 4.0));
        let teeth = zigzag([a, b]);
        assert_eq!(teeth.len(), 12);
        assert_eq!(teeth[0].start(), Some(a));
        assert_eq!(teeth[11].end(), Some(b));
        for (i, tooth) in teeth.iter().enumerate().take(11) {
            let want = if i % 2 == 0 { height } else { -height };
            close(tooth.end().unwrap().y - 4.0, want);
        }
    }
    assert!(zigzag([p(1.0, 1.0); 2]).is_empty());
    assert!(zigzag([p(0.0, 0.0), (Vec2::X * f64::INFINITY).to_point()]).is_empty());
}

/// A box whose corner alone is on a break line's kept side shows nothing of it there.
#[test]
fn a_box_with_a_corner_on_a_break_line_does_not_reach_across_it() {
    let bands = [
        band(-20.0, 0.0, 0.5),
        band(10.0, 40.0, 0.5),
        band(60.0, 70.0, 5.0),
    ];
    let m = normal_map(FRAC_PI_4, 1.0, &bands).unwrap();
    let low = p(30.0, 27.548_923_064_821_018);
    let high = p(107.936_950_543_481_69, 30.0);
    let shown = BrokenView::new(Point2::ORIGIN, m)
        .unwrap()
        .boundary(Extent2d::spanning(low, high).unwrap())
        .unwrap();
    // What is kept is below the line x - y = 20 sqrt 2, unmoved.
    near(shown.min(), p(low.y + 20.0 * 2.0_f64.sqrt(), low.y));
    near(shown.max(), high);
}

/// A break line along the box's right side, its cosine a roundoff off 0, is as long as the side.
#[test]
fn a_break_line_along_a_side_of_the_box_is_whole() {
    let plane = Placement::new(Point2::ORIGIN, 1.0).unwrap();
    let sheet = Extent2d::spanning(p(-10.0, -10.0), p(0.0, 10.0)).unwrap();
    for (coordinate, x) in [(0.0, 0.0), (-10.0, -10.0), (-4.0, -4.0)] {
        let [a, b] = plane
            .cut_line(sheet, -FRAC_PI_2, coordinate)
            .unwrap()
            .unwrap();
        close(a.distance(b), 20.0);
        close(a.x, x);
        close(b.x, x);
    }
}

/// The break lines at 0 and 30 along y, on paper no larger than `limit`.
fn level(factor: f64, limit: f64) -> BreakMap {
    BreakMap::new(0.0, UnitVec2::Y, factor, &[band(0.0, 30.0, 2.0)], limit).unwrap()
}

/// The roundoff (paper mm) within which a point is on one of [`level`]'s break lines.
fn on_line(factor: f64, limit: f64) -> f64 {
    16.0 * f64::EPSILON * (limit + 30.0 * factor)
}

/// A line at so shallow an angle to a break line that its end is a roundoff from it, though it
/// crosses it 20 mm along: those 20 mm are shown and no more, whichever way it is drawn, on any
/// paper, at any scale and on the sheet. Only where all of it is within the paper's roundoff of
/// the line is it on the line, and shown whole.
#[test]
fn a_line_that_crosses_a_break_line_at_a_shallow_angle_ends_there() {
    let (a, b) = (p(0.0, -3e-10), p(100.0, 1.2e-9));
    let mut whole = 0;
    for limit in [1000.0, PAPER] {
        for factor in [0.125, 0.25, 0.5, 1.0, 2.0, 8.0] {
            let on = 1.2e-9 * factor < on_line(factor, limit);
            whole += usize::from(on);
            let want = if on { 100.0 } else { 20.0 } * factor;
            let v = BrokenView::new(p(100.0, 50.0), level(factor, limit)).unwrap();
            for (ends, back) in [([a, b], false), ([b, a], true)] {
                let [mut piece] = v.map().line(ends[0], ends[1]).unwrap()[..] else {
                    panic!("one piece at {limit}, {factor}")
                };
                if back {
                    piece.reverse();
                }
                near(piece[0], p(0.0, 0.0));
                assert!(piece[1].distance(p(want, 0.0)) < 1e-5, "{piece:?}");
            }
        }
        // On the sheet, about (100, 50), where a coordinate is known to 7e-15.
        let v = BrokenView::new(p(100.0, 50.0), level(0.5, limit)).unwrap();
        let on = |q: Point2| v.placement().to_paper(q);
        for ends in [[a, b], [b, a]] {
            let stroke = cut(&v, &[line(on(ends[0]), on(ends[1]))]);
            assert_eq!((stroke.runs.len(), stroke.cut_points.len()), (1, 2));
            let [Seg2::Line { a: from, b: to }] = stroke.runs[0][..] else {
                panic!("{stroke:?}")
            };
            assert!((from.distance(to) - 10.0).abs() < 1e-3, "{from:?} {to:?}");
        }
    }
    assert_eq!(whole, 2);
}

/// How short a step is on the model does not say what it shows on paper: 9e-10 mm across a
/// break line at 1e8 to 1 is 0.09 mm, of which the 0.06 before the line are shown.
#[test]
fn a_step_short_on_the_model_is_cut_at_the_scale_it_is_drawn() {
    let bands = [band(0.0, 1e-6, 2.0)];
    let map = BreakMap::new(0.0, UnitVec2::Y, 1e8, &bands, 1000.0).unwrap();
    let v = BrokenView::new(p(100.0, 50.0), map).unwrap();
    let (a, b) = (p(0.0, -6e-10), p(0.0, 3e-10));
    for ends in [[a, b], [b, a]] {
        let [piece] = v.map().line(ends[0], ends[1]).unwrap()[..] else {
            panic!("one piece")
        };
        close(piece[0].distance(piece[1]), 0.06);
        assert!(piece.iter().all(|q| q.y < 1e-9), "{piece:?}");
        // On the sheet, 0.09 mm across the line.
        let across = ends.map(|q| p(100.0, 50.0 + q.y * 1e8));
        let stroke = cut(&v, &[line(across[0], across[1])]);
        let [Seg2::Line { a: from, b: to }] = stroke.runs[0][..] else {
            panic!("{stroke:?}")
        };
        assert_eq!(stroke.runs.len(), 1);
        close(from.distance(to), 0.06);
    }
}

/// What a line shows is what the map shows of its points, but for those a roundoff from a break
/// line: nothing removed is drawn, and nothing kept is left out.
#[test]
fn a_line_shows_what_the_map_shows_of_its_points() {
    let heights = [
        -5.0, -1e-6, -3e-9, -6e-10, -3e-10, -1e-10, 0.0, 2e-10, 3e-10, 1.2e-9, 1e-7, 4.0, 40.0,
    ];
    let mut told = 0;
    for limit in [1000.0, PAPER] {
        for factor in [0.25, 0.5, 1.0, 2.0] {
            let m = level(factor, limit);
            let clear = 4.0 * on_line(factor, limit) / factor;
            for near_line in [0.0, 30.0] {
                for (from, to) in heights.iter().flat_map(|&u| heights.map(|v| (u, v))) {
                    let (a, b) = (p(0.0, near_line + from), p(100.0, near_line + to));
                    let pieces = m.line(a, b).unwrap();
                    for i in 1..200 {
                        let q = a + (b - a) * (f64::from(i) / 200.0);
                        let shown = m.to_paper(q).unwrap();
                        let off = q.y.abs().min((q.y - 30.0).abs());
                        // A piece's ends are within 1e-9 mm on paper of where they are told apart.
                        let x = q.x * factor;
                        let mut on = pieces.iter().filter(|[u, v]| u.x < x && x < v.x);
                        let end = pieces.iter().flatten().any(|e| (e.x - x).abs() < 1e-6);
                        if off <= clear || end {
                            continue;
                        }
                        told += 1;
                        let drawn = on.next();
                        assert_eq!(drawn.is_some(), shown.is_some(), "{a:?} {b:?} {q:?}");
                        if let (Some(&[u, v]), Some(shown)) = (drawn, shown) {
                            near(u + (v - u) * ((x - u.x) / (v.x - u.x)), shown);
                        }
                    }
                }
            }
        }
    }
    assert!(told > 100_000, "{told}");
}

/// A box whose lower side crosses a break line at that angle is as wide as what is before it, at
/// every scale.
#[test]
fn a_box_keeps_the_part_of_its_side_before_a_shallow_crossing() {
    let bands = [band(0.0, 30.0, 2.0)];
    let model = Extent2d::spanning(p(0.0, -3e-10), p(100.0, 5.0)).unwrap();
    for limit in [1000.0, PAPER] {
        for factor in [0.5, 1.0, 2.0] {
            let m = BreakMap::new(-1.5e-11, UnitVec2::Y, factor, &bands, limit).unwrap();
            let v = BrokenView::new(Point2::ORIGIN, m).unwrap();
            let on = |q: Point2| v.placement().to_paper(q);
            let unbroken = Extent2d::spanning(on(model.min()), on(model.max())).unwrap();
            let shown = v.boundary(unbroken).unwrap();
            assert!((shown.max().x - 20.0 * factor).abs() < 1e-3, "{shown:?}");
            near(shown.min(), p(0.0, 0.0));
            assert!(shown.max().y.abs() < 1e-6);
        }
    }
}

/// The top of a circle of radius 5e4 reaches past a break line by less than a part in 1e13 of
/// it: `above` mm. The arc is `half` mm to either side of the top.
fn top(above: f64, half: f64) -> Seg2 {
    let radius = 5e4;
    Seg2::Arc {
        centre: p(0.0, above - radius),
        radius,
        start: FRAC_PI_2 - half / radius,
        sweep: 2.0 * half / radius,
    }
}

/// An arc that reaches past a break line by more than the paper's roundoff is cut there, though
/// most of what is past it is within the roundoff; one that reaches no farther than that touches
/// the line, and one all of which is that near is on it.
#[test]
fn an_arc_is_cut_at_a_shallow_crossing_and_whole_where_it_touches() {
    let v = BrokenView::new(Point2::ORIGIN, level(1.0, PAPER)).unwrap();
    let on = on_line(1.0, PAPER);
    // The first two thirds of the way up are 8/9 of 3.8e-10, within the roundoff.
    assert!(3.8e-10 > on && 3.8e-10 * 8.0 / 9.0 < on);
    for (above, half, pieces) in [
        (3.8e-10, 1.0, 2),
        (6e-10, 1.0, 2),
        (2e-10, 1.0, 1),
        (0.0, 1.0, 1),
        (-1e-9, 1.0, 1),
        (1e-10, 4e-3, 1),
    ] {
        let arc = top(above, half);
        let Seg2::Arc {
            centre,
            radius,
            start,
            sweep,
        } = arc
        else {
            panic!("an arc")
        };
        let back = Seg2::Arc {
            centre,
            radius,
            start: start + sweep,
            sweep: -sweep,
        };
        // How far to either side the circle is past the line.
        let past = (2.0 * radius * above.max(0.0)).sqrt();
        for arc in [arc, back] {
            let kept = v.arc(&arc).unwrap();
            assert_eq!(kept.len(), pieces, "{above} {half}");
            let drawn: f64 = kept
                .iter()
                .map(|seg| seg.start().unwrap().distance(seg.end().unwrap()))
                .sum();
            let gone = if pieces == 2 { 2.0 * past } else { 0.0 };
            assert!((drawn - 2.0 * half + gone).abs() < 5e-4, "{above} {drawn}");
            let stroke = cut(&v, &[arc]);
            assert_eq!(stroke.runs.len(), pieces);
            assert_eq!(stroke.cut_points.len(), if pieces == 2 { 2 } else { 0 });
        }
    }
    // From inside the band the same arcs are removed but for what is past its second line.
    let from_inside = |above: f64, half: f64| {
        let Seg2::Arc {
            centre,
            radius,
            start,
            sweep,
        } = top(above, half)
        else {
            panic!("an arc")
        };
        let centre = centre + Vec2::Y * 30.0;
        let kept = v.arc(&Seg2::Arc {
            centre,
            radius,
            start,
            sweep,
        });
        kept.unwrap()
    };
    let [cap] = from_inside(6e-10, 1.0)[..] else {
        panic!("the top alone")
    };
    let width = cap.start().unwrap().distance(cap.end().unwrap());
    assert!((width - 2.0 * (6e-5_f64).sqrt()).abs() < 5e-4, "{width}");
    near(cap.point(0.5).unwrap(), p(0.0, 2.0));
    assert!(from_inside(2e-10, 1.0).is_empty());
    // Within the roundoff of that line all along, it is on it, and moves with it.
    let [on_it] = from_inside(1e-10, 4e-3)[..] else {
        panic!("one piece")
    };
    near(on_it.point(0.5).unwrap(), p(0.0, 2.0));
}

/// A line along a break line, to roundoff, is on it: one piece, though it may cross it anywhere.
#[test]
fn a_line_along_a_break_line_to_roundoff_is_one_piece() {
    let m = map(1.0, &[band(20.0, 60.0, 5.0)]);
    for (x, moved) in [(20.0, 0.0), (60.0, 35.0)] {
        for off in [1e-14, 1e-12, 1e-10] {
            for [from, to] in [[-off, off], [off, -off], [-off, 0.3 * off]] {
                let kept = m.line(p(x + from, 0.0), p(x + to, 100.0)).unwrap();
                assert_eq!(kept.len(), 1, "{x} {from} {to}");
                near(kept[0][0], p(x - moved, 0.0));
                near(kept[0][1], p(x - moved, 100.0));
            }
        }
    }
}
