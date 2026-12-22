// Written for solidcorex. Apache-2.0.
//! The region Boolean with an ellipse arc or a cubic in an operand (PF1037): a cubic is cut
//! as chords, the arrangement runs on them, and the result's stretches along it come back as
//! the exact curve; an ellipse arc is an exact atom (PF1378). Judged by closed-form areas of
//! the pieces, and the basis it reports.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::fmath::{cos, sin};
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{
    CHORDED, Place, Region, RegionBooleanError, RegionOp, RegionPiece, Segment, boolean,
    boolean_chorded, eroded, regions_overlap,
};

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-6)).unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Region {
    let pts = [p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)];
    let segs = (0..4)
        .map(|i| Segment::line(pts[i], pts[(i + 1) % 4]))
        .collect();
    Region::new(segs, vec![], res()).unwrap()
}

/// The ellipse about the origin with semi-axes `a` along x and `b`, as two half arcs.
fn ellipse(a: f64, b: f64) -> Region {
    let major = Vec2::new(a, 0.0);
    let half = |from: Point2, to: Point2| {
        Segment::ellipse(p(0.0, 0.0), major, b / a, [from, to], Sense::Forward)
    };
    Region::new(
        vec![half(p(a, 0.0), p(-a, 0.0)), half(p(-a, 0.0), p(a, 0.0))],
        vec![],
        res(),
    )
    .unwrap()
}

/// Under the cubic `y = 1 + 3t(1 - t)`, `x = 3t`, down to `y = 0`: area 4.5.
fn bump() -> Region {
    Region::new(
        vec![
            Segment::line(p(0.0, 0.0), p(3.0, 0.0)),
            Segment::line(p(3.0, 0.0), p(3.0, 1.0)),
            Segment::cubic(p(3.0, 1.0), p(2.0, 2.0), p(1.0, 2.0), p(0.0, 1.0)),
            Segment::line(p(0.0, 1.0), p(0.0, 0.0)),
        ],
        vec![],
        res(),
    )
    .unwrap()
}

fn run(a: &Region, b: &Region, op: RegionOp) -> Vec<RegionPiece> {
    boolean_chorded(
        &[a],
        &[b],
        op,
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * b.abs().max(1.0)
}

#[test]
fn an_ellipse_cut_by_a_box_has_the_closed_form_area_exactly() {
    // the area of x in [-1, 1] under y = 0.5 sqrt(1 - x^2 / 4), both sides:
    // 2 (asin(1/2) + (1/2) sqrt(3) / 2 ) = 1.9132...
    let truth = 2.0 * (core::f64::consts::FRAC_PI_6 + 0.25 * 3.0_f64.sqrt());
    let pieces = run(
        &ellipse(2.0, 0.5),
        &rect(-1.0, -1.0, 1.0, 1.0),
        RegionOp::Intersect,
    );
    assert_eq!(pieces.len(), 1);
    assert!(
        close(pieces[0].region.area(), truth),
        "{}",
        pieces[0].region.area()
    );
    // exact atoms (PF1378): no chords, so nothing owed
    assert_eq!(pieces[0].basis, None);
    // the curved sides are the exact ellipse
    let curves = pieces[0]
        .region
        .outer()
        .segments()
        .iter()
        .filter(|s| s.is_general())
        .count();
    assert_eq!(curves, 2);
}

#[test]
fn a_cubic_cut_by_a_box_has_the_closed_form_area() {
    // x in [1, 2] under the bump: 3 [t + 3t^2/2 - t^3] from 1/3 to 2/3 = 31/18
    let pieces = run(&bump(), &rect(1.0, -1.0, 2.0, 3.0), RegionOp::Intersect);
    assert_eq!(pieces.len(), 1);
    assert!(
        close(pieces[0].region.area(), 31.0 / 18.0),
        "{}",
        pieces[0].region.area()
    );
    // and what the box leaves of it is the rest: 4.5 - 31/18
    assert_eq!(pieces[0].basis, Some(CHORDED));
    assert_eq!(
        CHORDED,
        Basis::Sampled {
            owed: Owed::ChordArrangement
        }
    );
    let rest = run(&bump(), &rect(1.0, -1.0, 2.0, 3.0), RegionOp::Subtract);
    let total: f64 = rest.iter().map(|q| q.region.area()).sum();
    assert!(close(total, 4.5 - 31.0 / 18.0), "{total}");
    assert_eq!(rest.len(), 2);
}

#[test]
fn a_union_and_a_disjoint_pair() {
    let far = rect(10.0, 10.0, 11.0, 11.0);
    let u = run(&bump(), &far, RegionOp::Union);
    assert_eq!(u.len(), 2);
    let total: f64 = u.iter().map(|q| q.region.area()).sum();
    assert!(close(total, 5.5), "{total}");
    assert!(run(&bump(), &far, RegionOp::Intersect).is_empty());
}

#[test]
fn exact_operands_report_no_basis() {
    let pieces = run(
        &rect(0.0, 0.0, 2.0, 2.0),
        &rect(1.0, 1.0, 3.0, 3.0),
        RegionOp::Intersect,
    );
    assert_eq!(pieces.len(), 1);
    assert_eq!(pieces[0].basis, None);
}

#[test]
fn overlap_with_a_curve() {
    let e = ellipse(2.0, 0.5);
    let o = |a: &Region, b: &Region| {
        regions_overlap(a, b, res(), &mut Budget::unlimited(), &Stop::new()).unwrap()
    };
    assert!(o(&e, &rect(0.0, 0.0, 1.0, 1.0)));
    assert!(!o(&e, &rect(5.0, 5.0, 6.0, 6.0)));
    // beside the ellipse's tip, past its end: no area shared
    assert!(!o(&e, &rect(2.5, -1.0, 3.0, 1.0)));
}

#[test]
fn erosion_of_regions_with_curves() {
    let wide = ellipse(2.0, 1.0);
    let e = eroded(
        std::slice::from_ref(&wide),
        1.0,
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(!e.regions.is_empty());
    // the ellipse's arcs are exact atoms (PF1378)
    assert_eq!(e.basis, None);
    let area: f64 = e.regions.iter().map(Region::area).sum();
    // worn by half the width all round, the ellipse of semi-axes 2 and 1 keeps about the
    // parallel set inside it, near an ellipse of 1.5 and 0.5 (area 2.36); the nine copies err
    // toward keeping
    assert!(area > 1.5 && area < 3.0, "{area}");
    assert_eq!(e.regions[0].classify(p(0.0, 0.0)).unwrap(), Place::Inside);
    // an ellipse thinner than the width wears away whole
    let thin = ellipse(2.0, 0.2);
    let e = eroded(&[thin], 1.0, res(), &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(e.regions.is_empty());
}

#[test]
fn the_exact_boolean_still_refuses_a_curve_by_name() {
    let r = boolean(
        &[&bump()],
        &[&rect(1.0, -1.0, 2.0, 3.0)],
        RegionOp::Intersect,
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert!(matches!(r, Err(RegionBooleanError::GeneralCurve)));
}

/// The cubic's controls raised to degree 7 (the same curve): each raise takes
/// `q_i = i/(n+1) p_(i-1) + (1 - i/(n+1)) p_i`.
fn raised_to_7(c: [Point2; 4]) -> Vec<Point2> {
    let mut pts = c.to_vec();
    while pts.len() < 8 {
        let n = pts.len() - 1;
        let k = (n + 1) as f64;
        let mut up = vec![pts[0]];
        for i in 1..=n {
            let a = i as f64 / k;
            let (x, y) = (pts[i - 1], pts[i]);
            up.push(p(a * x.x + (1.0 - a) * y.x, a * x.y + (1.0 - a) * y.y));
        }
        up.push(pts[n]);
        pts = up;
    }
    pts
}

/// The bump of [`bump`] at `(x, y)`, its top a degree-7 Bézier: area 4.5.
fn bump_hole(x: f64, y: f64) -> Vec<Segment> {
    let q = |a: f64, b: f64| p(x + a, y + b);
    let top = raised_to_7([q(3.0, 1.0), q(2.0, 2.0), q(1.0, 2.0), q(0.0, 1.0)]);
    vec![
        Segment::line(q(0.0, 0.0), q(3.0, 0.0)),
        Segment::line(q(3.0, 0.0), q(3.0, 1.0)),
        Segment::Bezier(scx_planar::Bezier::new(&top).unwrap()),
        Segment::line(q(0.0, 1.0), q(0.0, 0.0)),
    ]
}

/// Two operands sharing many Bézier holes (PF2427's shape: a sheet's cut-outs, each in both
/// operands): the intersection is the smaller outline less every hole, the holes put back
/// as the exact Béziers. Each traced line of the answer is matched to the chords it lies on
/// from the chords' ends as drawn, not by evaluating the curve again at both ends of every
/// chord for every line (14 s for one such Boolean before).
#[test]
fn shared_bezier_holes_come_back_exact_in_an_intersection() {
    let holes: Vec<Vec<Segment>> = (0..4)
        .flat_map(|i| {
            (0..3).map(move |j| bump_hole(5.0 + 8.0 * f64::from(i), 4.0 + 6.0 * f64::from(j)))
        })
        .collect();
    let outline = |x0: f64, y0: f64, x1: f64, y1: f64| -> Vec<Segment> {
        let pts = [p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)];
        (0..4)
            .map(|i| Segment::line(pts[i], pts[(i + 1) % 4]))
            .collect()
    };
    let a = Region::new(outline(0.0, 0.0, 60.0, 30.0), holes.clone(), res()).unwrap();
    let b = Region::new(outline(2.0, 1.0, 40.0, 25.0), holes, res()).unwrap();
    let pieces = run(&a, &b, RegionOp::Intersect);
    assert_eq!(pieces.len(), 1);
    let truth = 38.0 * 24.0 - 12.0 * 4.5;
    assert!(
        close(pieces[0].region.area(), truth),
        "{}",
        pieces[0].region.area()
    );
    let region = &pieces[0].region;
    assert_eq!(region.holes().len(), 12);
    // every hole's top is one exact Bézier again
    for h in region.holes() {
        let curves: Vec<_> = h.segments().iter().filter(|s| s.is_general()).collect();
        assert_eq!(curves.len(), 1, "{:?}", h.segments());
        assert!(matches!(curves[0], Segment::Bezier(_)));
    }
}

/// `c` cut at `t` by de Casteljau's construction: the two Béziers of the same curve.
fn split_at(c: &[Point2], t: f64) -> (Vec<Point2>, Vec<Point2>) {
    let (mut lo, mut hi) = (vec![c[0]], vec![*c.last().unwrap()]);
    let mut row = c.to_vec();
    while row.len() > 1 {
        row = row
            .windows(2)
            .map(|w| {
                p(
                    w[0].x + t * (w[1].x - w[0].x),
                    w[0].y + t * (w[1].y - w[0].y),
                )
            })
            .collect();
        lo.push(row[0]);
        hi.push(*row.last().unwrap());
    }
    hi.reverse();
    (lo, hi)
}

/// A 10 x 6 plate with [`bump_hole`]'s hole, its top one Bézier, or the same curve cut in two
/// at `t` (two operands holding one hole, each split its own way).
fn plate_with_bump(split: Option<f64>) -> Region {
    let mut hole = bump_hole(2.0, 2.0);
    if let Some(t) = split {
        let Segment::Bezier(top) = hole[2] else {
            unreachable!()
        };
        let (lo, hi) = split_at(top.controls(), t);
        let piece = |c: &[Point2]| Segment::Bezier(scx_planar::Bezier::new(c).unwrap());
        hole.splice(2..3, [piece(&lo), piece(&hi)]);
    }
    let pts = [p(0.0, 0.0), p(10.0, 0.0), p(10.0, 6.0), p(0.0, 6.0)];
    let outer = (0..4)
        .map(|i| Segment::line(pts[i], pts[(i + 1) % 4]))
        .collect();
    Region::new(outer, vec![hole], res()).unwrap()
}

/// Two operands holding one curved hole, one with its curve as one Bézier and one cut in two
/// (row PF4070, SolidCraft's sheet cut taken again after a later cut, its hole refitted): each
/// less the other is empty, as the pin answers, and their union and intersection are the plate
/// with the hole, the hole's top exact Béziers again. Cut only at its own even chord ends, each
/// curve's chord chain crossed the other's all along, millimetres apart from the resolution
/// (a 0.14 chord on the bump sags about 4e-3): a sliver region the curves do not hold, or a
/// piece left undecided on the other's chain (the SolidCraft sheet, where the two fits differ
/// by 2e-10 and the sags by about the resolution).
#[test]
fn one_curve_split_two_ways_less_itself_is_empty() {
    let truth = 60.0 - 4.5;
    for t in [0.3, 0.5, 0.77] {
        let (a, b) = (plate_with_bump(None), plate_with_bump(Some(t)));
        for (x, y) in [(&a, &b), (&b, &a)] {
            assert!(run(x, y, RegionOp::Subtract).is_empty(), "t {t}");
        }
        for op in [RegionOp::Union, RegionOp::Intersect] {
            let pieces = run(&a, &b, op);
            assert_eq!(pieces.len(), 1, "{op:?} t {t}");
            let region = &pieces[0].region;
            assert!(
                close(region.area(), truth),
                "{op:?} t {t}: {}",
                region.area()
            );
            assert_eq!(pieces[0].basis, Some(CHORDED));
            let h = &region.holes()[0];
            let lines = h.segments().iter().filter(|s| !s.is_general()).count();
            assert_eq!(lines, 3, "{op:?} t {t}: {:?}", h.segments());
        }
    }
}

/// A Bézier piece only a few zones long (1.75e-5 at the default zone 1e-5), as SolidCraft
/// sc-911 G9 [43] `holes_in_a_folded_spline_sheet_with_a_notch_a_hair_from_its_seam_are_cut`
/// leaves where a notch meets the outline a hair from its seam. Drawn as the usual 24 chords,
/// each chord was 7.3e-7 long, under the zone, and the chorded operand was no region, so the
/// Boolean was undecided. Its chords are spaced at least a zone apart; the intersection with a
/// box around it is the plate itself, 100 by 50 (the piece runs straight along its top).
#[test]
fn a_bezier_piece_a_few_zones_long_is_drawn_as_chords_no_shorter_than_the_zone() {
    let zone = Resolution::DEFAULT;
    let (x0, x1) = (100.0, 100.0 - 1.75e-5);
    let piece: Vec<Point2> = (0..=7)
        .map(|i| p(x0 + (x1 - x0) * f64::from(i) / 7.0, 50.0))
        .collect();
    let plate = Region::new(
        vec![
            Segment::line(p(0.0, 0.0), p(100.0, 0.0)),
            Segment::line(p(100.0, 0.0), p(100.0, 50.0)),
            Segment::bezier(&piece).unwrap(),
            Segment::line(p(x1, 50.0), p(0.0, 50.0)),
            Segment::line(p(0.0, 50.0), p(0.0, 0.0)),
        ],
        vec![],
        zone,
    )
    .unwrap();
    let pts = [p(-1.0, -1.0), p(101.0, -1.0), p(101.0, 51.0), p(-1.0, 51.0)];
    let around = Region::new(
        (0..4)
            .map(|i| Segment::line(pts[i], pts[(i + 1) % 4]))
            .collect(),
        vec![],
        zone,
    )
    .unwrap();
    let pieces = boolean_chorded(
        &[&plate],
        &[&around],
        RegionOp::Intersect,
        zone,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(pieces.len(), 1);
    assert!(
        (pieces[0].region.area() - 5000.0).abs() < 1e-9,
        "{}",
        pieces[0].region.area()
    );
}

/// The point at `t` of the cubic `c` (de Casteljau).
fn cubic_at(c: [Point2; 4], t: f64) -> Point2 {
    let lerp = |a: Point2, b: Point2| p(a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t);
    let (q0, q1, q2) = (lerp(c[0], c[1]), lerp(c[1], c[2]), lerp(c[2], c[3]));
    let (r0, r1) = (lerp(q0, q1), lerp(q1, q2));
    lerp(r0, r1)
}

/// A triangle with two corners on a curved side of a plate and its third inside, as SolidCraft
/// sc-911 G9 [43] cuts a notch's lens (an arc and its straight side, two points of the spline
/// outline) from the sheet. The corners lie on the curve but between its even chord ends, the
/// chords' sag (about 1e-4) away from them, so the triangle poked out of the chorded plate by
/// more than the zone and the Boolean was undecided. The plate's curve is now cut at the
/// triangle's corners too (the pin's sheet Boolean puts a vertex lying on an edge on it): the
/// triangle less the plate is empty and their union is the plate.
#[test]
fn a_triangle_with_two_corners_on_a_curved_side_lies_in_the_plate() {
    let zone = Resolution::DEFAULT;
    let side = [p(10.0, 0.0), p(13.0, 3.0), p(13.0, 7.0), p(10.0, 10.0)];
    let plate = Region::new(
        vec![
            Segment::line(p(0.0, 0.0), side[0]),
            Segment::cubic(side[0], side[1], side[2], side[3]),
            Segment::line(side[3], p(0.0, 10.0)),
            Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
        ],
        vec![],
        zone,
    )
    .unwrap();
    let (a, b, inner) = (cubic_at(side, 0.4), cubic_at(side, 0.6), p(9.0, 5.0));
    let triangle = Region::new(
        vec![
            Segment::line(a, b),
            Segment::line(b, inner),
            Segment::line(inner, a),
        ],
        vec![],
        zone,
    )
    .unwrap();
    let one = |op| {
        boolean_chorded(
            &[&triangle],
            &[&plate],
            op,
            zone,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    assert!(one(RegionOp::Subtract).is_empty());
    let union = one(RegionOp::Union);
    assert_eq!(union.len(), 1);
    assert!(
        close(union[0].region.area(), plate.area()),
        "{} {}",
        union[0].region.area(),
        plate.area()
    );
}

/// The unrolled side of a sheet rolled to radius `r` whose top a plane tilted `5e-5` cuts:
/// from `x = 0` to the wave `x = 190 + 5e-5 r sin y`, for `y` from `d` to `2 pi - d`, the wave
/// as 128 cubics with its points and tangents at the joints.
fn rolled_side(r: f64, d: f64, res: Resolution) -> Region {
    let (n, high) = (128, core::f64::consts::TAU - d);
    let h = (high - d) / f64::from(n);
    let wave = |y: f64| p(190.0 + 5e-5 * r * sin(y), y);
    let lead = |y: f64| Vec2::new(5e-5 * r * cos(y), 1.0) * (h / 3.0);
    let y = |i: i32| if i == n { high } else { d + h * f64::from(i) };
    let mut segs = vec![Segment::line(p(0.0, d), wave(d))];
    segs.extend((0..n).map(|i| {
        let (a, b) = (y(i), y(i + 1));
        Segment::cubic(wave(a), wave(a) + lead(a), wave(b) - lead(b), wave(b))
    }));
    segs.push(Segment::line(wave(high), p(0.0, high)));
    segs.push(Segment::line(p(0.0, high), p(0.0, d)));
    Region::new(segs, vec![], res).unwrap()
}

/// The two sides of one rolled sheet, 150 and 147 in radius (SolidCraft's tilted rim, PF5100).
/// Their waves cross at the ends and the middle and part by `1.5e-4 sin y`, so near each
/// crossing a joint of one lies 1.5e-5 from the other's: past the resolution, within the
/// section tolerance. The answer's loop goes from the one wave to the other there, and was
/// undecided. The common area is the band less the waves' share, `2 (0.00735 - 0.0075)`.
#[test]
fn two_waves_that_part_slowly_from_a_crossing_have_the_closed_form_areas() {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    // The area, and where the band's two straight sides stand: each one's mean `y` over the lines
    // along it.
    let area = |d: [f64; 2], op: RegionOp| -> (f64, [f64; 2]) {
        let (a, b) = (rolled_side(150.0, d[0], res), rolled_side(147.0, d[1], res));
        let got = boolean_chorded(
            &[&a],
            &[&b],
            op,
            res,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        let got = got.unwrap();
        let area = got.iter().map(|piece| piece.region.area()).sum();
        if op == RegionOp::Subtract {
            return (area, [0.0; 2]);
        }
        assert_eq!(got.len(), 1, "{op:?}");
        let mut sides = [[0.0; 2]; 2];
        for s in got[0].region.outer().segments() {
            let (p, q) = (s.start(), s.end());
            let (dx, dy) = ((q.x - p.x).abs(), (q.y - p.y).abs());
            if matches!(s, Segment::Line { .. }) && dx > dy {
                let y = 0.5 * (p.y + q.y);
                let side = &mut sides[usize::from(y > 1.0)];
                side[0] += dx * y;
                side[1] += dx;
            }
        }
        (area, sides.map(|[sum, long]| sum / long))
    };
    // Where the waves lie within the section tolerance, 2e-5, they are read as one: for
    // `|sin y|` up to 0.134, four stretches (one at each end, two at the middle) of 0.135.
    let read_as_one = 4.0 * 0.135 * 2e-5;
    let waves = 2.0 * (0.0075 - 0.00735);
    // One slit for both, and the sheet's slit unrolled: its half width, 0.05, over each radius,
    // the straight sides 6.8e-6 apart, one line at the resolution.
    let d = 1e-3 / 3.0;
    for d in [[d, d], [0.05 / 150.0, 0.05 / 147.0]] {
        for (op, wave) in [(RegionOp::Intersect, -waves), (RegionOp::Union, waves)] {
            let (got, [lo, hi]) = area(d, op);
            // Each side stands at one drawing's or between the two.
            let within = |y: f64| y > d[0] - 1e-9 && y < d[1] + 1e-9;
            assert!(within(lo), "{op:?} {lo}");
            assert!(within(core::f64::consts::TAU - hi), "{op:?} {hi}");
            // From side to side, wherever they stand, the waves' own area.
            let own = got - 190.0 * (hi - lo);
            assert!((own - wave).abs() < read_as_one, "{d:?} {op:?} {own:e}");
        }
        let (first, _) = area(d, RegionOp::Subtract);
        assert!((first - waves).abs() < read_as_one, "{d:?} {first:e}");
    }
}
