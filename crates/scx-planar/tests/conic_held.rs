// Written for solidcorex. Apache-2.0.
//! Conics below weight 1 held as their rational form (PF1614): [`Segment::conic`] keeps an
//! ellipse arc whose axes `conic_ellipse` cannot certify as a [`Segment::Conic`], exactly, as
//! the pin keeps its `Seg2::Conic`. Judged by an independent quadrature of the rational form
//! and by the certified [`Segment::Ellipse`] of the same conic where one exists.
#![allow(clippy::unwrap_used, clippy::float_cmp)]

use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::tidy::{meet_at_shared_ends, meet_at_shared_ends_from};
use scx_planar::{MIN_CONIC_WEIGHT, Region, RegionOp, Segment, SegmentKind, boolean, join};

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

/// An ellipse arc whose ends a joint moves 2.5e-7 across the curve ends at the joint, and no point of
/// it moves further than that. A thin one would end up to 2.5e-5 along the curve from it, read back
/// as an ellipse, and is held as the conic it is. A rounder one, and one a last bit is all that
/// moves, stays an ellipse.
#[test]
fn an_ellipse_arc_ends_at_the_joint_it_is_moved_to() {
    let moved = 2.5e-7;
    for (ratio, kept) in [(0.5, true), (0.1, false), (0.02, false), (0.005, false)] {
        for (from, to) in [(-0.8, 0.8), (0.8, 2.3), (-2.0, 0.8), (0.8, -0.8)] {
            let on = |phi: f64, off: f64| {
                let (sin, cos) = scx_num::fmath::sin_cos(phi);
                let normal = Vec2::new(ratio * cos, sin).normalized().unwrap();
                p(10.0 * cos, 10.0 * ratio * sin) + *normal * off
            };
            let at = format!("{ratio} {from} to {to}");
            let sense = if to > from {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            let major = Vec2::new(10.0, 0.0);
            let ends = [on(from, 0.0), on(to, 0.0)];
            let arc = Segment::ellipse(p(0.0, 0.0), major, ratio, ends, sense);
            let [a, b] = [on(from, moved), on(to, -moved)];
            let far = p(0.0, 50.0);
            let lines = [Segment::line(far, a), Segment::line(b, far)];
            // The edges come first, so the arc is put at their ends; a join puts both between.
            let met = meet_at_shared_ends(vec![lines[0], lines[1], arc], 1e-6)[2];
            assert_eq!([met.start(), met.end()], [a, b], "{at}");
            let joined = join(&[arc, lines[1], lines[0]], res()).unwrap();
            let between = joined.chains[0].segments[0];
            for s in [met, between] {
                let want = if kept {
                    SegmentKind::Ellipse
                } else {
                    SegmentKind::Conic
                };
                assert_eq!(s.kind(), want, "{at}");
                for miss in end_misses(&s) {
                    // An ellipse kept ends within twice the move.
                    let most = if kept { 2.0 * moved } else { 1e-12 };
                    assert!(miss <= most, "{miss}: {at}");
                }
                for k in 0..=64 {
                    let q = s.point_at(f64::from(k) / 64.0);
                    let near = arc.point_at(arc.closest_param(q).unwrap());
                    assert!(near.distance(q) <= moved * (1.0 + 1e-6), "{at}: {k}");
                }
            }
            // The last bit of a coordinate leaves the kind.
            let bit = p(ends[1].x.next_up(), ends[1].y);
            let line = Segment::line(bit, far);
            let s = meet_at_shared_ends(vec![line, arc], 1e-6)[1];
            assert_eq!((s.kind(), s.end()), (SegmentKind::Ellipse, bit), "{at}");
        }
    }
}

/// The arc of the ellipse 10 by `10 ratio` about the origin from `from` by `sweep`, mirrored across its
/// long axis where `mirror`, and its two ends moved `off` out along the normal.
fn thin_arc(
    ratio: f64,
    [from, sweep]: [f64; 2],
    mirror: bool,
    off: [f64; 2],
) -> (Segment, [Point2; 2]) {
    let side = if mirror { -1.0 } else { 1.0 };
    let on = |phi: f64, off: f64| {
        let (sin, cos) = scx_num::fmath::sin_cos(phi);
        let normal = Vec2::new(ratio * cos, side * sin).normalized().unwrap();
        p(10.0 * cos, side * 10.0 * ratio * sin) + *normal * off
    };
    let sense = if (sweep > 0.0) == mirror {
        Sense::Reversed
    } else {
        Sense::Forward
    };
    let to = from + sweep;
    let ends = [on(from, 0.0), on(to, 0.0)];
    let arc = Segment::ellipse(p(0.0, 0.0), Vec2::new(10.0, 0.0), ratio, ends, sense);
    (arc, [on(from, off[0]), on(to, off[1])])
}

/// Just below a half turn the rational form's middle weight, the cosine of half the sweep, passes
/// [`MIN_CONIC_WEIGHT`]. Above it the arc is the one conic that ends at the joint. Not above it no
/// single conic holds the arc, as at a half turn and more, and it is split (PF6690).
#[test]
fn an_arc_near_a_half_turn_is_one_conic_down_to_the_least_weight_and_then_split() {
    for (short, one) in [(1e-6, true), (3e-9, true), (1e-9, false), (0.0, false)] {
        let sweep = core::f64::consts::PI - short;
        assert_eq!(0.5 * short > MIN_CONIC_WEIGHT, one);
        let (arc, [_, to]) = thin_arc(0.02, [0.8 - sweep, sweep], false, [0.0, 2.5e-7]);
        for (arc, end) in [(arc, 1), (arc.reversed(), 0)] {
            let line = Segment::line(to, p(0.0, 50.0));
            let met = &meet_at_shared_ends(vec![line, arc], 1e-6)[1..];
            assert_eq!(met.len() == 1, one, "{short}");
            let s = if end == 1 { met[met.len() - 1] } else { met[0] };
            assert_eq!(s.kind(), SegmentKind::Conic, "{short}");
            assert_eq!([s.start(), s.end()][end], to, "{short}");
            assert!(end_misses(&s)[end] <= 1e-12, "{short}");
        }
    }
}

/// A thin ellipse arc of about a half turn or more is split at its quarter pieces to end at its
/// joints: a conic at each moved end, and one ellipse arc for the rest. The pieces run end to end the
/// way the arc runs and keep its tangent, no point of them is further from it than the move, each
/// names the piece it came from, and tidied again they are what they were. A rounder one, or one that
/// is not moved, stays one arc.
#[test]
fn a_thin_ellipse_arc_of_a_half_turn_or_more_is_split_to_end_at_its_joints() {
    let (pi, moved) = (core::f64::consts::PI, 2.5e-7);
    let sweeps = [pi - 1e-9, pi, pi + 1e-9, 4.0, 5.0];
    let moves = [[0.0, moved], [-moved, 0.0], [moved, -moved]];
    for (ratio, sweep) in [0.5, 0.02, 0.005]
        .into_iter()
        .flat_map(|r| sweeps.map(|s| (r, s)))
    {
        for (turn, mirror) in [(1.0, false), (-1.0, false), (1.0, true), (-1.0, true)] {
            for off in moves {
                let at = format!("{ratio} {sweep} {turn} {mirror} {off:?}");
                let (arc, [a, b]) = thin_arc(ratio, [0.8, turn * sweep], mirror, off);
                assert_eq!(
                    arc.moved_to([arc.start(), arc.end()]).segments(),
                    [arc],
                    "{at}"
                );
                let far = p(0.0, 50.0);
                let given = vec![Segment::line(far, a), Segment::line(b, far), arc];
                let met = meet_at_shared_ends_from(given, 1e-6);
                assert!(met[2..].iter().all(|&(_, from)| from == 2), "{at}");
                let pieces: Vec<Segment> = met[2..].iter().map(|&(s, _)| s).collect();
                let last = pieces.len() - 1;
                assert_eq!([pieces[0].start(), pieces[last].end()], [a, b], "{at}");
                if ratio == 0.5 {
                    assert_eq!((last, pieces[0].kind()), (0, SegmentKind::Ellipse), "{at}");
                    continue;
                }
                let count = |k| pieces.iter().filter(|s| s.kind() == k).count();
                let (conics, ellipses) = (count(SegmentKind::Conic), count(SegmentKind::Ellipse));
                assert_eq!(conics, off.iter().filter(|&&d| d != 0.0).count(), "{at}");
                assert!(
                    ellipses <= 1 && conics + ellipses == last + 1 && last >= 1,
                    "{at}"
                );
                for s in &pieces {
                    assert!(end_misses(s).iter().all(|&m| m <= 1e-12), "{at}");
                    for k in 0..=32 {
                        let q = s.point_at(f64::from(k) / 32.0);
                        let near = arc.point_at(arc.closest_param(q).unwrap());
                        assert!(near.distance(q) <= moved * (1.0 + 1e-6), "{at}: {k}");
                    }
                }
                for w in pieces.windows(2) {
                    assert_eq!(w[0].end(), w[1].start(), "{at}");
                    let [u, v] = [w[0].derivative_at(1.0), w[1].derivative_at(0.0)];
                    let (u, v) = (*u.normalized().unwrap(), *v.normalized().unwrap());
                    assert!(u.dot(v) > 0.0 && u.cross(v).abs() < 1e-9, "{at}");
                }
                assert_eq!(meet_at_shared_ends(pieces.clone(), 1e-6), pieces, "{at}");
            }
        }
    }
}

/// The same move of an end 0.017 round from the thin ellipse's tip reads back where it was put, within
/// the test's limit, so the arc is not split.
#[test]
fn a_thin_ellipse_arc_ending_by_its_tip_is_not_split() {
    for mirror in [false, true] {
        let (arc, ends) = thin_arc(0.02, [0.8, 5.5], mirror, [0.0, 2.5e-7]);
        let met = arc.moved_to(ends);
        let [s] = met.segments() else {
            panic!("{met:?}")
        };
        assert_eq!((s.kind(), s.end()), (SegmentKind::Ellipse, ends[1]));
        assert!(end_misses(s)[1] <= 5e-7);
    }
}

/// Two thin major arcs side by side, given either way round, whose ends are 5e-7 apart: each is split
/// at the joint, the chain is closed and exact, and its members name each arc and the way it runs.
#[test]
fn two_thin_ellipses_side_by_side_are_both_split_at_their_joint() {
    let (left, _) = thin_arc(0.02, [0.8, 4.0], false, [0.0; 2]);
    let (right, _) = thin_arc(0.02, [0.8, 4.0], true, [0.0; 2]);
    // The right one starts beside where the left one ends, off it along the normal there.
    let (_, [_, out]) = thin_arc(0.02, [0.8, 4.0], false, [0.0, 5e-7]);
    let right = right.translated(out - right.start());
    for turned in [false, true] {
        let second = if turned { right.reversed() } else { right };
        let close = Segment::line(right.end(), left.start());
        let joined = join(&[left, second, close], res()).unwrap();
        assert_eq!((joined.chains.len(), joined.chains[0].closed), (1, true));
        let chain = &joined.chains[0];
        let named: Vec<_> = chain
            .members
            .iter()
            .map(|m| (m.piece, m.reversed))
            .collect();
        assert_eq!(
            named,
            [(0, false), (0, false), (1, turned), (1, turned), (2, false)]
        );
        for (i, s) in chain.segments.iter().enumerate() {
            let next = chain.segments[(i + 1) % chain.segments.len()];
            assert_eq!(s.end(), next.start());
            assert!(end_misses(s).iter().all(|&m| m <= 1e-12), "{i}");
        }
        let joint = chain.segments[1].end();
        assert!((joint.distance(left.end()) - 2.5e-7).abs() < 1e-12);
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
