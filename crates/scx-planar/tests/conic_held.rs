// Written for solidcorex. Apache-2.0.
//! Conics below weight 1 held as their rational form (PF1614): [`Segment::conic`] keeps an
//! ellipse arc whose axes `conic_ellipse` cannot certify as a [`Segment::Conic`], exactly, as
//! the pin keeps its `Seg2::Conic`. Judged by an independent quadrature of the rational form
//! and by the certified [`Segment::Ellipse`] of the same conic where one exists.
#![allow(clippy::unwrap_used, clippy::float_cmp)]

use scx_num::budget::{Budget, Stop};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{Region, RegionOp, Segment, SegmentKind, boolean, join};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-6)).unwrap()
}

const A: [f64; 2] = [3.0, 0.5];
const APEX: [f64; 2] = [3.5, 2.5];
const B: [f64; 2] = [0.5, 3.0];

fn ctrl() -> [Point2; 3] {
    [p(A[0], A[1]), p(APEX[0], APEX[1]), p(B[0], B[1])]
}

/// The rational quadratic's point at `t`, by its definition.
fn at(w: f64, t: f64) -> (f64, f64, f64, f64) {
    let [a, m, b] = ctrl();
    let (b0, b1, b2) = ((1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t) * w, t * t);
    let d = b0 + b1 + b2;
    let (x, y) = (
        (b0 * a.x + b1 * m.x + b2 * b.x) / d,
        (b0 * a.y + b1 * m.y + b2 * b.y) / d,
    );
    // derivative by the quotient rule
    let (d0, d1, d2) = (-2.0 * (1.0 - t), 2.0 * w * (1.0 - 2.0 * t), 2.0 * t);
    let dd = d0 + d1 + d2;
    let dx = (d0 * a.x + d1 * m.x + d2 * b.x - x * dd) / d;
    let dy = (d0 * a.y + d1 * m.y + d2 * b.y - y * dd) / d;
    (x, y, dx, dy)
}

/// The region of the conic arc closed by the lines through the origin: area and first
/// moments by composite Simpson on Green's theorem over the arc (the lines' terms are 0
/// about the origin).
fn truth(w: f64) -> (f64, f64, f64) {
    let n = 20_000;
    let (mut area, mut mx, mut my) = (0.0, 0.0, 0.0);
    for i in 0..=n {
        let t = f64::from(i) / f64::from(n);
        let c = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        let (x, y, dx, dy) = at(w, t);
        let cross = x * dy - y * dx;
        area += c * 0.5 * cross;
        mx += c * cross * x / 3.0;
        my += c * cross * y / 3.0;
    }
    let h = 1.0 / (3.0 * f64::from(n));
    (area * h, mx * h, my * h)
}

fn region(seg: Segment) -> Region {
    let [a, _, b] = ctrl();
    let o = p(0.0, 0.0);
    Region::new(
        vec![seg, Segment::line(b, o), Segment::line(o, a)],
        vec![],
        res(),
    )
    .unwrap()
}

fn held(w: f64) -> Segment {
    let [a, m, b] = ctrl();
    Segment::rational(a, m, b, w).unwrap()
}

#[test]
fn a_conic_the_ellipse_cannot_certify_is_held_not_refused() {
    let [a, m, b] = ctrl();
    for w in [1.0 - 1e-7, 1.0 - 1e-9, 1.0 - 1e-15] {
        let s = Segment::conic(a, m, b, w).unwrap();
        assert_eq!(s.kind(), SegmentKind::Conic, "w={w}");
        assert_eq!((s.start(), s.end()), (a, b));
    }
    // certified below 1: still the ellipse; at 1 the parabola's cubic; above 1 held
    assert_eq!(
        Segment::conic(a, m, b, 0.6).unwrap().kind(),
        SegmentKind::Ellipse
    );
    assert_eq!(
        Segment::conic(a, m, b, 1.0).unwrap().kind(),
        SegmentKind::Cubic
    );
    assert_eq!(
        Segment::conic(a, m, b, 2.0).unwrap().kind(),
        SegmentKind::Conic
    );
    // the held form refuses only a weight not above the floor (the pin's 1e-9), of 1, or
    // not finite
    for w in [1e-10, 0.0, -1.0, 1.0, f64::NAN, f64::INFINITY] {
        assert!(Segment::rational(a, m, b, w).is_none(), "w={w}");
    }
}

#[test]
fn a_held_conics_area_and_centroid_are_its_rational_forms() {
    for w in [0.05, 0.3, 0.7, 0.9, 0.95, 0.995, 1.0 - 1e-7, 1.05, 1.2, 3.0] {
        let r = region(held(w));
        let (ta, tx, ty) = truth(w);
        let area = r.outer().signed_area();
        assert!((area - ta).abs() < 1e-11 * ta, "w={w}: {area} vs {ta}");
        let c = r.centroid().unwrap();
        let (cx, cy) = (tx / ta, ty / ta);
        assert!(
            (c.x - cx).abs() < 1e-10 && (c.y - cy).abs() < 1e-10,
            "w={w}: {c:?} vs ({cx}, {cy})"
        );
    }
}

#[test]
fn a_held_conic_measures_as_its_certified_ellipse() {
    let [a, m, b] = ctrl();
    for w in [0.2, 0.6, 0.85, 0.9, 0.95] {
        let e = region(Segment::conic(a, m, b, w).unwrap());
        let h = region(held(w));
        let (ea, ha) = (e.outer().signed_area(), h.outer().signed_area());
        assert!((ea - ha).abs() < 1e-12 * ea, "w={w}: {ea} vs {ha}");
        let (ec, hc) = (e.centroid().unwrap(), h.centroid().unwrap());
        assert!((ec - hc).length() < 1e-11, "w={w}");
    }
}

#[test]
fn a_part_of_a_held_conic_stays_held_on_its_conic() {
    let w = 0.7;
    let s = held(w);
    let part = s.part(0.25, 0.6).unwrap();
    let Segment::Conic { weight, .. } = part else {
        panic!("{part:?}");
    };
    assert!(weight < 1.0 && weight > w, "{weight}");
    for k in 0..=8 {
        let u = f64::from(k) / 8.0;
        let q = part.point_at(u);
        // on the parent: its implicit equation tau1^2 = 4 w^2 tau0 tau2 over the triangle
        let [a, m, b] = ctrl();
        let orient = |p: Point2, q: Point2, r: Point2| (q - p).cross(r - p);
        let area = orient(a, m, b);
        let (l0, l1, l2) = (
            orient(q, m, b) / area,
            orient(a, q, b) / area,
            orient(a, m, q) / area,
        );
        assert!((l1 * l1 - 4.0 * w * w * l0 * l2).abs() < 1e-14, "{k}");
    }
}

#[test]
fn a_held_conics_length_encloses_its_rational_forms() {
    for w in [0.3, 1.0 - 1e-7] {
        let n = 20_000;
        let mut len = 0.0;
        for i in 0..=n {
            let t = f64::from(i) / f64::from(n);
            let c = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            let (_, _, dx, dy) = at(w, t);
            len += c * scx_num::fmath::hypot(dx, dy);
        }
        len /= 3.0 * f64::from(n);
        let e = held(w).length(1e-9).unwrap();
        assert!(
            e.min() <= len + 1e-9 && len - 1e-9 <= e.max(),
            "w={w}: {len} {e:?}"
        );
    }
}

#[test]
fn the_boolean_cuts_a_held_conic_as_its_ellipse() {
    let [a, m, b] = ctrl();
    let square = {
        let q = [p(1.0, 1.0), p(4.0, 1.0), p(4.0, 4.0), p(1.0, 4.0)];
        Region::new(
            (0..4)
                .map(|i| Segment::line(q[i], q[(i + 1) % 4]))
                .collect(),
            vec![],
            res(),
        )
        .unwrap()
    };
    let area = |r: &Region| {
        let mut budget = Budget::unlimited();
        let out = boolean(
            &[r],
            &[&square],
            RegionOp::Intersect,
            res(),
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        out.iter().map(|q| q.region.area()).sum::<f64>()
    };
    // a held conic is one atom of its own weight, below the quarter turn's sqrt(1/2) too
    for w in [0.2, 0.6] {
        let (e, h) = (
            area(&region(Segment::conic(a, m, b, w).unwrap())),
            area(&region(held(w))),
        );
        assert!(e > 0.5 && (e - h).abs() < 1e-9, "w={w}: {e} vs {h}");
    }
}

/// The share and centroid lift of a conic's segment in its standard frame (ends `(-1, 0)`,
/// `(1, 0)`, apex `(0, 1)`), against truths by Romberg quadrature of the arc's height
/// `y = (1 - x^2) / (1 + sqrt(a + k x^2))` in 45-digit decimal arithmetic (offline, Python
/// `decimal`, 2^13 panels, 2^18 at 0.01 where the height turns sharply at the ends;
/// checked against the closed forms at 0.01, 0.3 and 3). The weights straddle the old
/// 0.9 and `|w^2 - 1| = 1e-2` switches and the series' switch at `|w^2 - 1| = 1/20` on both
/// sides of 1, and come within 1e-9 of 1.
#[test]
fn a_conics_segment_share_and_lift_hold_to_1e_11_across_every_switch() {
    let truths = [
        (0.01, 1.55102930871306356891e-02, 4.19864081272227750857e-03),
        (0.3, 3.38649653371212611130e-01, 9.57958844789252861318e-02),
        (
            0.899999999,
            6.38178016600244757406e-01,
            1.90309927420537705611e-01,
        ),
        (
            0.900000001,
            6.38178017208740677724e-01,
            1.90309927625897684633e-01,
        ),
        (
            0.97467,
            6.59800334811604716201e-01,
            1.97650418133852229241e-01,
        ),
        (
            0.97468,
            6.59803090299619365844e-01,
            1.97651359201795856491e-01,
        ),
        (
            0.99498,
            6.65323667043266731014e-01,
            1.99539719448674129909e-01,
        ),
        (
            0.99499,
            6.65326350981159664322e-01,
            1.99540638951788557032e-01,
        ),
        (
            0.999999999,
            6.66666666400000051951e-01,
            1.99999999908571424179e-01,
        ),
        (
            1.004987,
            6.67992282439809903494e-01,
            2.00454669189744139057e-01,
        ),
        (
            1.004988,
            6.67992547404029024527e-01,
            2.00454760103568940810e-01,
        ),
        (
            1.02469,
            6.73147672301441901688e-01,
            2.02226198854610100808e-01,
        ),
        (
            1.0247,
            6.73150256123920653906e-01,
            2.02227088048251429919e-01,
        ),
        (3.0, 8.91290534947413504163e-01, 2.83523544688769446598e-01),
    ];
    for (w, share, lift) in truths {
        // the standard frame's region, closed by its chord
        let s = Segment::rational(p(1.0, 0.0), p(0.0, 1.0), p(-1.0, 0.0), w).unwrap();
        let r = Region::new(
            vec![s, Segment::line(p(-1.0, 0.0), p(1.0, 0.0))],
            vec![],
            res(),
        )
        .unwrap();
        let area = r.outer().signed_area();
        let c = r.centroid().unwrap();
        assert!((area - share).abs() < 1e-11, "w={w}: {area} vs {share}");
        assert!((c.y - lift).abs() < 1e-11, "w={w}: {} vs {lift}", c.y);
    }
}

/// A conic whose control lies on its chord, between its ends or at one, is the line between
/// them, whatever its weight: at 0.5 with the control at the end it was an ellipse that ran 60
/// past its start.
#[test]
fn a_conic_whose_control_is_on_its_chord_is_a_line() {
    let (a, b) = (
        p(279.605_342_235_579_2, 38.307_462_419_780_99),
        p(100.0, 50.0),
    );
    let (c, d) = (p(-3.0, -5.0), p(5.0, 11.0));
    for [a, apex, b] in [
        [a, b, b],
        [a, a, b],
        [c, p(1.0, 3.0), d],
        [d, p(-1.0, -1.0), c],
    ] {
        for w in [1e-6, 0.3, 0.5, 0.9, 1.0 - 1e-9, 1.0, 1.5, 40.0] {
            let s = Segment::conic(a, apex, b, w).unwrap();
            assert_eq!(s, Segment::line(a, b), "w={w}");
        }
    }
}

/// A control on the chord's line past an end takes the conic out and back along the line: it is
/// no line, and is held as it is. One place three times over is no line either.
#[test]
fn a_conic_that_goes_out_and_back_along_its_line_is_held() {
    let (a, b) = (p(0.0, 0.0), p(4.0, 2.0));
    for apex in [p(6.0, 3.0), p(-2.0, -1.0)] {
        for w in [0.5, 2.0] {
            let s = Segment::conic(a, apex, b, w).unwrap();
            assert_eq!(s, Segment::rational(a, apex, b, w).unwrap());
        }
    }
    let same = Segment::conic(a, a, a, 0.5).unwrap();
    assert_eq!(same.kind(), SegmentKind::Conic);
}

/// How far each end of `s`, as its own parameter places it, is from where it was given.
fn end_misses(s: &Segment) -> [f64; 2] {
    [
        s.point_at(0.0).distance(s.start()),
        s.point_at(1.0).distance(s.end()),
    ]
}

/// The point at `t` of the conic of the control points `[a, apex, b]`, by its weights.
fn on_conic([a, apex, b]: [Point2; 3], w: f64, t: f64) -> Point2 {
    let (u, v, x) = ((1.0 - t) * (1.0 - t), 2.0 * w * t * (1.0 - t), t * t);
    let over = 1.0 / (u + v + x);
    let mix = |a: f64, m: f64, b: f64| (u * a + v * m + x * b) * over;
    p(mix(a.x, apex.x, b.x), mix(a.y, apex.y, b.y))
}

/// A conic nearly on its chord, its control off it by less and less and at every place along it,
/// ends at its ends, neither short of them nor past them, and goes through the conic's own middle,
/// whichever form holds it: an ellipse too thin for its ends to say where on it they are is not
/// one. Chords of 0.018 mm, 180 mm and 18 m, by the origin and 1e6 out, either way round. An
/// ellipse half as high as it is long is one at all of them.
#[test]
fn a_conic_nearly_on_its_chord_ends_at_its_ends() {
    let mut held = [0_u32; 2];
    for (scale, out) in [
        (1e-4, 0.0),
        (1.0, 0.0),
        (1.0, 1e6),
        (100.0, 0.0),
        (100.0, 1e6),
    ] {
        let at = |x: f64, y: f64| p(x * scale + out, y * scale + out);
        let (a, b) = (
            at(279.605_342_235_579_2, 38.307_462_419_780_99),
            at(100.0, 50.0),
        );
        let normal = (b - a).normalized().unwrap().perp();
        // What a coordinate here is known to: at 0.99 the ellipse is up to 25 chords long.
        let bit = f64::EPSILON * (out + 1e4 * scale);
        for off in (0..=36).map(|k| 1e-16 * scx_num::fmath::powi(10.0_f64.sqrt(), k)) {
            for along in [0.0, 1e-9, 0.2, 0.5, 0.8, 1.0 - 1e-9, 1.0] {
                for w in [0.05, 0.3, 0.5, 0.7, 0.9, 0.99] {
                    let apex = a.lerp(b, along) + *normal * (off * scale);
                    for [a, b] in [[a, b], [b, a]] {
                        let s = Segment::conic(a, apex, b, w).unwrap();
                        match s.kind() {
                            SegmentKind::Ellipse => held[0] += 1,
                            SegmentKind::Conic => held[1] += 1,
                            _ => {}
                        }
                        let what = || format!("{scale} {out} {off} {along} {w}: {s:?}");
                        let most = end_misses(&s).into_iter().fold(0.0, f64::max);
                        assert!(most <= 32.0 * bit, "{most} at {}", what());
                        let middle = on_conic([a, apex, b], w, 0.5);
                        // The conic's shoulder: halfway by its parameter, and by an ellipse's
                        // angle; along a line it may be anywhere.
                        let near = match s.kind() {
                            SegmentKind::Line => s.closest_param(middle).unwrap(),
                            _ => 0.5,
                        };
                        let miss = s.point_at(near) - middle;
                        // An end by a tip says the angle to the square root of what it is known
                        // to: the middle may slide so far along the curve, not off it.
                        let (across, along) = (miss.dot(*normal).abs(), miss.cross(*normal).abs());
                        assert!(across <= 64.0 * bit, "{across} off at {}", what());
                        let slide = (64.0 * bit * 1000.0 * scale).sqrt();
                        assert!(along <= slide, "{along} along at {}", what());
                    }
                }
            }
        }
        for w in [0.3, 0.7, 0.9] {
            let apex = a.midpoint(b) + *normal * (100.0 * scale);
            let s = Segment::conic(a, apex, b, w).unwrap();
            assert_eq!(s.kind(), SegmentKind::Ellipse, "{scale} {out} {w}");
        }
    }
    assert!(held.iter().all(|&n| n > 500), "{held:?}");
}

/// Two thin conics whose angles are off by far less than half a turn, so that a test of the angles
/// alone keeps them as ellipses: one ended 1.7e-5 inside its end, one 1e6 out 8.7e-4 from it.
#[test]
fn a_thin_conic_does_not_stop_short_of_its_end() {
    let (a, b) = (
        p(279.605_342_235_579_2, 38.307_462_419_780_99),
        p(100.0, 50.0),
    );
    for (out, along, off) in [(0.0, 0.5, 2.154_434_690_031_878e-10), (1e6, 0.8, 1e-6)] {
        let (a, b) = (p(a.x + out, a.y + out), p(b.x + out, b.y + out));
        let normal = (b - a).normalized().unwrap().perp();
        let s = Segment::conic(a, a.lerp(b, along) + *normal * off, b, 0.99).unwrap();
        for miss in end_misses(&s) {
            assert!(miss <= 1e-15 * (1000.0 + out), "{miss} at {out}: {s:?}");
        }
    }
}

/// Arcs of thin ellipses that start or end by a tip, on it, before it or just round it: each ends at
/// its ends and turns as it was drawn, not to the same place on the other side of the tip.
#[test]
fn a_thin_arc_by_a_tip_goes_round_it_or_not_as_drawn() {
    let mut ellipses = 0;
    for ratio in [0.5, 1e-2, 1e-4, 1e-6, 1e-8] {
        for tip in [0.0, 1e-9, 1e-6, 1e-3, 0.1] {
            for (from, to) in [(tip, 1.2), (-tip, 1.2), (-1.2, tip), (-1.2, -tip)] {
                let half = 0.5 * (to - from);
                let on = |t: f64, r: f64| {
                    let (sin, cos) = scx_num::fmath::sin_cos(t);
                    p(3.0 + 100.0 * r * cos, 7.0 + 100.0 * ratio * r * sin)
                };
                let w = scx_num::fmath::cos(half);
                let [a, apex, b] = [on(from, 1.0), on(from + half, 1.0 / w), on(to, 1.0)];
                let s = Segment::conic(a, apex, b, w).unwrap();
                ellipses += u32::from(s.kind() == SegmentKind::Ellipse);
                for miss in end_misses(&s) {
                    assert!(miss <= 1e-12, "{miss}: {ratio} {from} {to}");
                }
                for k in 1..8 {
                    let t = f64::from(k) / 8.0;
                    let q = on_conic([a, apex, b], w, t);
                    let near = s.point_at(s.closest_param(q).unwrap());
                    assert!(near.distance(q) <= 1e-10, "{ratio} {from} {to} at {t}");
                }
                // It reaches the tip only where it goes round it.
                let round = from <= 0.0 && to >= 0.0;
                let far = (0..=400).flat_map(|k| {
                    let t = f64::from(k * k) / 160_000.0;
                    [s.point_at(t).x, s.point_at(1.0 - t).x]
                });
                let far = far.fold(f64::NEG_INFINITY, f64::max);
                let want = if round { 103.0 } else { a.x.max(b.x) };
                assert!(far <= want + 1e-11, "{far}: {ratio} {from} {to}");
                assert!(far >= want - 1e-3, "{far}: {ratio} {from} {to}");
            }
        }
    }
    assert!((10..100).contains(&ellipses), "{ellipses}");
}

/// A thin conic joined to its neighbours, whose ends are a little off its own, and cut in two: the
/// joints are the pieces' ends as they are given and as they are placed.
#[test]
fn a_thin_conic_joined_and_cut_ends_at_its_joints() {
    let (a, b) = (p(0.0, 0.0), p(200.0, 10.0));
    for off in [1e-10, 1e-8, 1e-6, 1e-4] {
        let normal = (b - a).normalized().unwrap().perp();
        let side = Segment::conic(a, a.midpoint(b) + *normal * off, b, 0.9).unwrap();
        assert_eq!(side.kind(), SegmentKind::Conic, "{off}");
        let gap = p(3e-7, -4e-7).to_vec();
        let pieces = [
            side,
            Segment::line(b + gap, p(100.0, 90.0)),
            Segment::line(p(100.0, 90.0), a + gap),
        ];
        let joined = join(&pieces, res()).unwrap();
        assert_eq!((joined.chains.len(), joined.chains[0].closed), (1, true));
        let side = joined.chains[0].segments[0];
        assert!((side.start().distance(a) - 2.5e-7).abs() < 1e-12);
        let (l, r) = side.split_at(0.3).unwrap();
        assert_eq!((l.start(), r.end()), (side.start(), side.end()));
        assert_eq!(l.end(), r.start());
        for piece in [side, l, r] {
            for miss in end_misses(&piece) {
                assert!(miss <= 1e-12, "{miss} at {off}: {piece:?}");
            }
        }
    }
}

/// A triangle one side of which is given as a conic with its control at a corner is the triangle.
#[test]
fn a_triangle_with_a_side_given_as_a_straight_conic_has_the_triangles_area() {
    let (a, b, c) = (p(279.6, 38.3), p(100.0, 50.0), p(150.0, -40.0));
    for w in [0.5, 1.0, 2.0] {
        let side = Segment::conic(a, b, b, w).unwrap();
        let segments = vec![side, Segment::line(b, c), Segment::line(c, a)];
        let r = Region::new(segments, vec![], res()).unwrap();
        let twice = (b - a).cross(c - a);
        assert!(
            (r.outer().signed_area() - 0.5 * twice).abs() < 1e-9,
            "w={w}"
        );
    }
}
