// Written for solidcorex. Apache-2.0.
//! Loop recognition and the profile pieces (research 79 DX8): a loop of arcs forming a
//! circle is that circle, a loop of conics forming an ellipse is that ellipse (found within
//! its stated rounding, never by sampling), and each way a loop is not one is refused. The
//! pin's `prism/tests.rs` recognition cases are ported against closed forms: the ellipse
//! `x^2/225 + y^2/400 = 1` (centre 0, major `(0, 20)`, ratio 3/4), the conic through
//! `(0,-2)`, `(4,0)`, `(0,2)` at weight `w` (the quadratic `(1-w^2) x^2/(16 w^2) + x/2 +
//! y^2/4 = 1`), and quarters on conjugate semi-diameters.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::pedantic
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{
    Bezier, DirectedEllipseArc, Loop2, LoopCircle, MAX_BEZIER_DEGREE, ProfileError, Seg2,
    conic_ellipse, loop_circle, loop_ellipse,
};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn v(x: f64, y: f64) -> Vec2 {
    Vec2::new(x, y)
}

fn arc(centre: Point2, radius: f64, start: f64, sweep: f64) -> Seg2 {
    Seg2::Arc {
        centre,
        radius,
        start,
        sweep,
    }
}

fn circle_from(centre: Point2, radius: f64, start: f64) -> Loop2 {
    Loop2 {
        segs: vec![arc(centre, radius, start, TAU)],
    }
}

fn as_circle(lp: &Loop2) -> Option<(Point2, f64)> {
    loop_circle(lp).map(|c| (c.centre, c.radius))
}

fn as_ellipse(lp: &Loop2) -> Option<(Point2, Vec2, f64)> {
    loop_ellipse(lp).map(|e| (e.centre, e.major, e.ratio))
}

fn rotations(lp: &Loop2) -> Vec<Loop2> {
    let mut out = Vec::new();
    for base in [lp.clone(), lp.reversed()] {
        let mut path = base;
        for _ in 0..path.segs.len().max(1) {
            out.push(path.clone());
            path.segs.rotate_left(1);
        }
    }
    out
}

// ---- profile pieces ----------------------------------------------------------------------

#[test]
fn a_bezier_has_a_degree_from_one_to_nine() {
    let pts: Vec<Point2> = (0..12).map(|i| p(f64::from(i), f64::from(i * i))).collect();
    for n in 2..=MAX_BEZIER_DEGREE + 1 {
        let b = Bezier::new(&pts[..n]).unwrap();
        assert_eq!(b.degree(), n - 1);
        assert_eq!(b.controls(), &pts[..n]);
        assert_eq!((b.start(), b.end()), (pts[0], pts[n - 1]));
        let r = b.reversed();
        assert_eq!((r.start(), r.end()), (pts[n - 1], pts[0]));
        assert_eq!(r.reversed(), b);
    }
    for n in [0, 1, MAX_BEZIER_DEGREE + 2, 12] {
        let e = Bezier::new(&pts[..n]).unwrap_err();
        assert!(matches!(e, ProfileError::BezierDegree { .. }));
        assert_eq!(e.name(), "profile_bezier_degree");
    }
    // The tail past the degree is zero, so equality is the controls'.
    assert_eq!(
        Bezier::new(&pts[..4]).unwrap(),
        Bezier::new(&pts[..4]).unwrap()
    );
}

#[test]
fn segments_report_their_ends_and_reverse() {
    let a = arc(p(1.0, 2.0), 3.0, 0.0, PI / 2.0);
    let (s, e) = (a.start().unwrap(), a.end().unwrap());
    assert!((s.x - 4.0).abs() < 1e-15 && (s.y - 2.0).abs() < 1e-15);
    assert!((e.x - 1.0).abs() < 1e-15 && (e.y - 5.0).abs() < 1e-15);
    let r = a.reversed();
    assert!((r.start().unwrap().x - e.x).abs() < 1e-14);
    assert_eq!(r.reversed(), a);
    assert_eq!(arc(p(f64::NAN, 0.0), 1.0, 0.0, 1.0).start(), None);
    let c = Seg2::Conic {
        a: p(1.0, 0.0),
        apex: p(1.0, 1.0),
        b: p(0.0, 1.0),
        w: FRAC_1_SQRT_2,
    };
    assert_eq!((c.start(), c.end()), (Some(p(1.0, 0.0)), Some(p(0.0, 1.0))));
    assert_eq!(c.reversed().start(), Some(p(0.0, 1.0)));
    assert!(a.is_line_or_arc() && !c.is_line_or_arc());
}

// ---- circles -----------------------------------------------------------------------------

#[test]
fn a_loop_of_arcs_forming_a_circle_is_that_circle() {
    for (centre, radius) in [
        (p(0.0, 0.0), 2.0),
        (p(0.0, 0.0), 1e12),
        (p(1e12, -1e12), 1e9),
    ] {
        for count in [1, 2, 3, 4] {
            for start in [0.0, 0.1, 0.3, 2.7, 100.0, -100.0] {
                let sweep = TAU / f64::from(count);
                let circle = Loop2 {
                    segs: (0..count)
                        .map(|i| arc(centre, radius, start + f64::from(i) * sweep, sweep))
                        .collect(),
                };
                for path in rotations(&circle) {
                    assert_eq!(
                        loop_circle(&path),
                        Some(LoopCircle { centre, radius }),
                        "count={count}, start={start}, {path:?}"
                    );
                }
            }
        }
    }
    let circle = circle_from(p(1e12, -1e12), 1e9, 0.3);
    assert_eq!(as_circle(&circle), Some((p(1e12, -1e12), 1e9)));
    assert_eq!(as_circle(&circle.reversed()), as_circle(&circle));
    // Each piece may store an equivalent phase from a different turn.
    let mut two = Loop2 {
        segs: vec![
            arc(p(0.0, 0.0), 2.0, 0.0, PI),
            arc(p(0.0, 0.0), 2.0, PI, PI),
        ],
    };
    if let Seg2::Arc { start, .. } = &mut two.segs[1] {
        *start = 3.0 * PI;
    }
    for path in rotations(&two) {
        assert_eq!(as_circle(&path), Some((p(0.0, 0.0), 2.0)));
    }
}

#[test]
fn what_is_not_a_circle_is_not_recognised() {
    let a = |start, sweep| arc(p(0.0, 0.0), 2.0, start, sweep);
    for segs in [
        vec![],
        vec![a(0.0, PI)],
        vec![a(0.0, PI), a(0.0, PI)],
        vec![a(0.0, PI), a(PI + 0.01, PI)],
        vec![a(0.0, PI), a(PI + 1e-8, PI)],
        vec![a(0.0, PI), a(PI, -PI)],
        vec![a(0.0, PI), a(PI, PI), a(TAU, PI), a(TAU + PI, PI)],
        vec![a(0.0, TAU), a(0.0, TAU)],
        vec![
            a(0.0, PI),
            Seg2::Line {
                a: p(-2.0, 0.0),
                b: p(2.0, 0.0),
            },
        ],
    ] {
        let path = Loop2 { segs };
        assert_eq!(as_circle(&path), None, "{path:?}");
        assert_eq!(as_circle(&path.reversed()), None, "{path:?}");
    }
    for sweep in [
        0.0,
        TAU + 1e-13,
        -TAU - 1e-13,
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ] {
        assert_eq!(
            as_circle(&Loop2 {
                segs: vec![a(0.0, sweep)]
            }),
            None
        );
    }
    for start in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 1e20, f64::MAX] {
        assert_eq!(as_circle(&circle_from(p(0.0, 0.0), 2.0, start)), None);
    }
    for radius in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(as_circle(&circle_from(p(0.0, 0.0), radius, 0.0)), None);
    }
    assert_eq!(as_circle(&circle_from(p(f64::NAN, 0.0), 2.0, 0.0)), None);
    // Support equality is exact: one ulp of radius, or a centre off by 1e-15.
    let mut path = Loop2 {
        segs: vec![a(0.0, PI), a(PI, PI)],
    };
    path.segs[1] = arc(p(0.0, 0.0), 2.0_f64.next_up(), PI, PI);
    assert_eq!(as_circle(&path), None);
    path.segs[1] = arc(p(1e-15, 0.0), 2.0, PI, PI);
    assert_eq!(as_circle(&path), None);
    // A stored phase of 2^49 resolves an extra 0.125 rad: its rounding cell must not close
    // the gap by widening both arc ends independently.
    let start = fmath::powi(2.0, 49);
    let circle = Loop2 {
        segs: vec![a(start, PI), a((start + PI) + 0.125, PI)],
    };
    for path in rotations(&circle) {
        assert_eq!(as_circle(&path), None, "{path:?}");
    }
}

// ---- ellipses ----------------------------------------------------------------------------

fn conic(a: Point2, apex: Point2, b: Point2, w: f64) -> Seg2 {
    Seg2::Conic { a, apex, b, w }
}

/// The point of the rational quadratic at `t`.
fn conic_at(seg: &Seg2, t: f64) -> Vec2 {
    let Seg2::Conic { a, apex, b, w } = *seg else {
        panic!("a conic")
    };
    let (s, m, e) = ((1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t) * w, t * t);
    let d = s + m + e;
    v(
        (a.x * s + apex.x * m + b.x * e) / d,
        (a.y * s + apex.y * m + b.y * e) / d,
    )
}

fn quarters(centre: Point2, u: Vec2, vv: Vec2) -> Loop2 {
    let axes = [u, vv, -u, -vv];
    let at = |i: usize| p(centre.x + axes[i % 4].x, centre.y + axes[i % 4].y);
    Loop2 {
        segs: (0..4)
            .map(|i| {
                let apex = p(at(i).x + axes[(i + 1) % 4].x, at(i).y + axes[(i + 1) % 4].y);
                conic(at(i), apex, at(i + 1), FRAC_1_SQRT_2)
            })
            .collect(),
    }
}

#[test]
fn four_quarters_on_conjugate_diameters_are_their_ellipse() {
    for (centre, u, vv) in [
        (p(3.0, -2.0), v(5.0, 0.0), v(0.0, 2.0)),
        (p(17.0, -11.0), v(12.0, 9.0), v(-4.8, 6.4)),
    ] {
        let ellipse = quarters(centre, u, vv);
        for path in rotations(&ellipse) {
            let (c, major, ratio) = as_ellipse(&path).expect("four ellipse quarters");
            assert_eq!(c, centre);
            let (a, b) = (u.length(), vv.length());
            // The conjugate diameters are the axes only when square; the ellipse's own are
            // found, so compare the invariants: area and the implicit equation.
            let (a_major, b_minor) = (major.length(), major.length() * ratio);
            assert!(
                (a_major * b_minor - a * b * (u.x * vv.y - u.y * vv.x).abs() / (a * b)).abs()
                    < 1e-9
            );
            for seg in &path.segs {
                for t in [0.0, 0.25, 0.5, 0.75, 1.0] {
                    let d = conic_at(seg, t) - v(c.x, c.y);
                    let x = d.dot(major) / major.length_squared();
                    let y = (-d.x * major.y + d.y * major.x) / (major.length_squared() * ratio);
                    assert!((x * x + y * y - 1.0).abs() < 1e-12);
                }
            }
        }
    }
}

#[test]
fn quarters_that_are_not_an_ellipse_are_refused() {
    let ellipse = quarters(p(3.0, -2.0), v(5.0, 0.0), v(0.0, 2.0));
    let q = ellipse.segs[0];
    let lp = |segs: Vec<Seg2>| Loop2 { segs };
    for path in [
        lp(vec![q, q.reversed(), q, q.reversed()]),
        lp(vec![q; 4]),
        lp(ellipse.segs.repeat(2)),
        lp(ellipse.segs[..3].to_vec()),
        circle_from(p(0.0, 0.0), 2.0, 0.0),
        Loop2::default(),
    ] {
        assert_eq!(as_ellipse(&path), None, "{path:?}");
    }
    for delta in [v(0.001, 0.0), v(f64::NAN, 0.0)] {
        let mut path = ellipse.clone();
        if let Seg2::Conic { a, .. } = &mut path.segs[1] {
            *a = p(a.x + delta.x, a.y + delta.y);
        }
        assert_eq!(as_ellipse(&path), None);
    }
    for weight in [0.5, 1.0, 1.1, f64::NAN, f64::INFINITY] {
        let mut path = ellipse.clone();
        if let Seg2::Conic { w, .. } = &mut path.segs[1] {
            *w = weight;
        }
        assert_eq!(as_ellipse(&path), None);
    }
    // At 2^52 the world-coordinate midpoint rounds to the centre, but the x offsets are +4
    // and -3 or -3.5: the local asymmetry is significant and not a full ellipse.
    let c = fmath::powi(2.0, 52);
    for left in [3.0, 3.5] {
        let pts = [p(c + 4.0, 0.0), p(c, 2.0), p(c - left, 0.0), p(c, -2.0)];
        let apices = [
            p(c + 4.0, 2.0),
            p(c - left, 2.0),
            p(c - left, -2.0),
            p(c + 4.0, -2.0),
        ];
        let e = Loop2 {
            segs: (0..4)
                .map(|i| conic(pts[i], apices[i], pts[(i + 1) % 4], FRAC_1_SQRT_2))
                .collect(),
        };
        for path in rotations(&e) {
            assert_eq!(as_ellipse(&path), None, "{path:?}");
        }
    }
}

/// Original integer controls on `x^2/225 + y^2/400 = 1`, in three or four pieces. The
/// weights are `sqrt((1+h)/2)` for the neighbouring unit-ellipse dot products `h`.
fn unequal_pieces(three: bool) -> Loop2 {
    let pieces: Vec<(Point2, Point2, Point2, f64)> = if three {
        vec![
            (
                p(15.0, 0.0),
                p(15.0, 40.0),
                p(-9.0, 16.0),
                0.4472135954999579,
            ),
            (p(-9.0, 16.0), p(-25.0, 0.0), p(-9.0, -16.0), 0.6),
            (
                p(-9.0, -16.0),
                p(15.0, -40.0),
                p(15.0, 0.0),
                0.4472135954999579,
            ),
        ]
    } else {
        vec![
            (p(9.0, -16.0), p(25.0, 0.0), p(9.0, 16.0), 0.6),
            (p(9.0, 16.0), p(0.0, 25.0), p(-9.0, 16.0), 0.8),
            (p(-9.0, 16.0), p(-25.0, 0.0), p(-9.0, -16.0), 0.6),
            (p(-9.0, -16.0), p(0.0, -25.0), p(9.0, -16.0), 0.8),
        ]
    };
    Loop2 {
        segs: pieces
            .into_iter()
            .map(|(a, apex, b, w)| conic(a, apex, b, w))
            .collect(),
    }
}

fn transformed(path: &Loop2, centre: Point2, scale: f64, rotated: bool, reflected: bool) -> Loop2 {
    let t = |q: Point2| {
        let q = if rotated { p(-q.y, q.x) } else { q };
        let q = if reflected { p(q.x, -q.y) } else { q };
        p(centre.x + q.x * scale, centre.y + q.y * scale)
    };
    Loop2 {
        segs: path
            .segs
            .iter()
            .map(|s| match *s {
                Seg2::Conic { a, apex, b, w } => conic(t(a), t(apex), t(b), w),
                _ => panic!("conics only"),
            })
            .collect(),
    }
}

fn is_closed(lp: &Loop2) -> bool {
    lp.segs
        .iter()
        .zip(lp.segs.iter().cycle().skip(1))
        .all(|(a, b)| a.end() == b.start())
}

#[test]
fn an_ellipse_in_unequal_pieces_is_recognised_through_every_rotation_and_direction() {
    let far = fmath::powi(2.0, 52);
    for three in [false, true] {
        let original = unequal_pieces(three);
        assert!(is_closed(&original));
        for (centre, scale) in [(p(0.0, 0.0), 1.0), (p(7.0, -5.0), 2.0), (p(far, far), 1.0)] {
            for rotated in [false, true] {
                for reflected in [false, true] {
                    let t = transformed(&original, centre, scale, rotated, reflected);
                    let major = if rotated {
                        v(20.0 * scale, 0.0)
                    } else {
                        v(0.0, 20.0 * scale)
                    };
                    for path in rotations(&t) {
                        assert_eq!(
                            as_ellipse(&path),
                            Some((centre, major, 0.75)),
                            "three={three}, {path:?}"
                        );
                    }
                }
            }
        }
        // T(x,y) = (3x - 4y, 4x + 3y): its support [[8425,-2100],[-2100,7200]] has
        // eigenvalues 10000 and 5625, so the semi-axes are 100 and 75 and the major (80,-60).
        let tr = |q: Point2| p(3.0 * q.x - 4.0 * q.y, 4.0 * q.x + 3.0 * q.y);
        let inclined = Loop2 {
            segs: original
                .segs
                .iter()
                .map(|s| match *s {
                    Seg2::Conic { a, apex, b, w } => conic(tr(a), tr(apex), tr(b), w),
                    _ => unreachable!(),
                })
                .collect(),
        };
        assert!(is_closed(&inclined));
        for path in rotations(&inclined) {
            assert_eq!(
                as_ellipse(&path),
                Some((p(0.0, 0.0), v(80.0, -60.0), 0.75)),
                "{path:?}"
            );
        }
    }
}

#[test]
fn distinct_supports_gaps_retracing_and_repeats_are_refused() {
    for three in [false, true] {
        let path = unequal_pieces(three);
        let edit = |f: &dyn Fn(&mut Loop2)| {
            let mut c = path.clone();
            f(&mut c);
            c
        };
        let changed = [
            edit(&|c| {
                if let Seg2::Conic { apex, .. } = &mut c.segs[0] {
                    apex.x += 1e-8;
                }
            }),
            edit(&|c| {
                if let Seg2::Conic { w, .. } = &mut c.segs[0] {
                    *w += 1e-8;
                }
            }),
            edit(&|c| {
                if let Seg2::Conic { b, .. } = &mut c.segs[0] {
                    b.x += 1e-8;
                }
                if let Seg2::Conic { a, .. } = &mut c.segs[1] {
                    a.x += 1e-8;
                }
            }),
            edit(&|c| {
                if let Seg2::Conic { apex, .. } = &mut c.segs[1] {
                    apex.y += 0.25;
                }
            }),
        ];
        for c in changed {
            assert!(is_closed(&c));
            for r in rotations(&c) {
                assert_eq!(as_ellipse(&r), None, "{r:?}");
            }
        }
    }
    let ellipse = unequal_pieces(false);
    let q = ellipse.segs[0];
    let mut one_step_gap = ellipse.clone();
    if let Seg2::Conic { a, .. } = &mut one_step_gap.segs[1] {
        a.x = a.x.next_up();
    }
    let mut reordered = ellipse.clone();
    reordered.segs.swap(1, 2);
    for path in [
        one_step_gap,
        reordered,
        Loop2 {
            segs: vec![q, q.reversed(), q, q.reversed()],
        },
        Loop2 { segs: vec![q; 4] },
        Loop2 {
            segs: ellipse.segs.repeat(2),
        },
        Loop2 {
            segs: ellipse.segs[..3].to_vec(),
        },
        Loop2 {
            segs: vec![
                q,
                Seg2::Line {
                    a: p(1.0, 0.0),
                    b: p(0.0, 0.0),
                },
            ],
        },
    ] {
        assert_eq!(as_ellipse(&path), None, "{path:?}");
        assert_eq!(as_ellipse(&path.reversed()), None, "{path:?}");
    }
}

#[test]
fn large_world_coordinates_use_local_cells() {
    let c = fmath::powi(2.0, 52);
    let original = transformed(&unequal_pieces(false), p(c, c), 1.0, false, false);
    assert!(
        as_ellipse(&original).is_some(),
        "large coordinates alone are not a refusal"
    );
    let mut changed = original.clone();
    if let Seg2::Conic { b, .. } = &mut changed.segs[1] {
        b.x += 0.5;
    }
    if let Seg2::Conic { a, .. } = &mut changed.segs[2] {
        a.x += 0.5;
    }
    assert!(is_closed(&changed));
    assert_eq!(
        as_ellipse(&changed),
        None,
        "a resolved displacement cannot hide in a world-coordinate cell"
    );
    let mut centre_loss = original.clone();
    if let Seg2::Conic { apex, .. } = &mut centre_loss.segs[2] {
        apex.x += 1.0;
    }
    assert_eq!(as_ellipse(&centre_loss), None);
    let mut outlier = original;
    if let Seg2::Conic { apex, .. } = &mut outlier.segs[0] {
        apex.x = 1e100;
    }
    assert_eq!(
        as_ellipse(&outlier),
        None,
        "an apex cannot enlarge the vertex budget"
    );
}

#[test]
fn hostile_partitions_are_declined() {
    let original = unequal_pieces(false);
    for weight in [
        0.0,
        -1.0,
        1e-9,
        1.0 - 1e-6,
        1.0,
        1.1,
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ] {
        let mut path = original.clone();
        if let Seg2::Conic { w, .. } = &mut path.segs[0] {
            *w = weight;
        }
        assert_eq!(as_ellipse(&path), None, "w={weight}");
    }
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for control in 0..3 {
            for coordinate in 0..2 {
                let mut path = original.clone();
                if let Seg2::Conic { a, apex, b, .. } = &mut path.segs[0] {
                    let pt = match control {
                        0 => a,
                        1 => apex,
                        _ => b,
                    };
                    if coordinate == 0 {
                        pt.x = value;
                    } else {
                        pt.y = value;
                    }
                }
                assert_eq!(as_ellipse(&path), None);
            }
        }
    }
    for scale in [0.0, 1e-200, 1e200] {
        assert_eq!(
            as_ellipse(&transformed(&original, p(0.0, 0.0), scale, false, false)),
            None
        );
    }
    let mut collinear = original.clone();
    for seg in &mut collinear.segs {
        if let Seg2::Conic { a, apex, b, .. } = seg {
            a.y = 0.0;
            apex.y = 0.0;
            b.y = 0.0;
        }
    }
    assert_eq!(as_ellipse(&collinear), None);
    // Exact joins and nonzero chords, but the first piece has antipodal ends on the support
    // the left chord of length 32 supplies.
    let antipodal = Loop2 {
        segs: vec![
            conic(p(15.0, 0.0), p(0.0, 20.0), p(-15.0, 0.0), 0.6),
            conic(
                p(-15.0, 0.0),
                p(-15.0, -10.0),
                p(-9.0, -16.0),
                0.8944271909999159,
            ),
            conic(p(-9.0, -16.0), p(-25.0, 0.0), p(-9.0, 16.0), 0.6),
            conic(
                p(-9.0, 16.0),
                p(15.0, 40.0),
                p(15.0, 0.0),
                0.4472135954999579,
            ),
        ],
    };
    assert!(is_closed(&antipodal));
    assert_eq!(as_ellipse(&antipodal), None);
}

// ---- one conic ---------------------------------------------------------------------------

fn on(arc: &DirectedEllipseArc, t: f64) -> Vec2 {
    let (s, c) = fmath::sin_cos(t);
    v(arc.centre.x, arc.centre.y) + arc.major * c + v(-arc.major.y, arc.major.x) * (arc.ratio * s)
}

#[test]
fn a_conic_gives_its_ellipse_with_the_direction_it_runs() {
    let ellipse = quarters(p(3.0, -2.0), v(5.0, 0.0), v(0.0, 2.0));
    for seg in &ellipse.segs {
        for (piece, positive) in [(*seg, true), (seg.reversed(), false)] {
            let Seg2::Conic { a, apex, b, w } = piece else {
                unreachable!()
            };
            let arc = conic_ellipse(a, apex, b, w).expect("an elliptical quarter");
            assert_eq!(arc.end > arc.start, positive);
            for (t, expected) in [
                (arc.start, v(a.x, a.y)),
                ((arc.start + arc.end) * 0.5, conic_at(&piece, 0.5)),
                (arc.end, v(b.x, b.y)),
            ] {
                assert!((on(&arc, t) - expected).length() < 1e-12, "{piece:?}");
            }
        }
    }
    // A thin ellipse keeps its ratio: nothing is clamped.
    let thin = quarters(p(0.0, 0.0), v(1e12, 0.0), v(0.0, 0.5));
    let (_, _, ratio) = as_ellipse(&thin).expect("a thin ellipse from its axes");
    assert!((ratio - 5e-13).abs() < 1e-25);
    for seg in thin.segs {
        let Seg2::Conic { a, apex, b, w } = seg else {
            unreachable!()
        };
        if let Some(arc) = conic_ellipse(a, apex, b, w) {
            assert!(arc.ratio < 1e-12);
        }
    }
}

#[test]
fn a_conic_at_weight_w_is_the_ellipse_of_its_quadratic() {
    // Eliminating the rational parameter for A=(0,-2), P=(4,0), B=(0,2) gives
    // (1-w^2) x^2/(16 w^2) + x/2 + y^2/4 = 1; completing the square gives these centres and
    // axes. At w = 1/5 the longer axis is Y.
    let cases = [
        (
            0.2,
            v(-1.0 / 6.0, 0.0),
            v(0.0, 5.0 / 6.0_f64.sqrt()),
            1.0 / 6.0_f64.sqrt(),
            2.0 / 3.0,
        ),
        (
            0.5,
            v(-4.0 / 3.0, 0.0),
            v(8.0 / 3.0, 0.0),
            3.0_f64.sqrt() / 2.0,
            4.0 / 3.0,
        ),
        (0.6, v(-9.0 / 4.0, 0.0), v(15.0 / 4.0, 0.0), 2.0 / 3.0, 1.5),
        (
            0.8,
            v(-64.0 / 9.0, 0.0),
            v(80.0 / 9.0, 0.0),
            3.0 / 8.0,
            16.0 / 9.0,
        ),
    ];
    let (a, apex, b) = (p(0.0, -2.0), p(4.0, 0.0), p(0.0, 2.0));
    for (w, centre, major, ratio, middle_x) in cases {
        for (start, end, direction) in [(a, b, 1.0), (b, a, -1.0)] {
            let arc = conic_ellipse(start, apex, end, w).expect("a non-quarter elliptic conic");
            check_arc(
                &arc,
                centre,
                major,
                ratio,
                direction * 2.0 * fmath::acos(w),
                [v(start.x, start.y), v(middle_x, 0.0), v(end.x, end.y)],
            );
        }
    }
    // T(x,y) = (7 - 2y, -5 + 2x) of the w = 3/5 conic, and its mirror image: centre
    // (7, -19/2), semi-axes 15/2 and 5, the direction following the reflection.
    for reflection in [1.0, -1.0] {
        let (a, apex, b) = (
            p(11.0, -5.0 * reflection),
            p(7.0, 3.0 * reflection),
            p(3.0, -5.0 * reflection),
        );
        for (start, end, direction) in [(a, b, reflection), (b, a, -reflection)] {
            let arc = conic_ellipse(start, apex, end, 0.6).expect("a transformed partial arc");
            check_arc(
                &arc,
                v(7.0, -9.5 * reflection),
                v(0.0, 7.5),
                2.0 / 3.0,
                direction * 2.0 * fmath::acos(0.6),
                [
                    v(start.x, start.y),
                    v(7.0, -2.0 * reflection),
                    v(end.x, end.y),
                ],
            );
        }
    }
}

fn check_arc(
    arc: &DirectedEllipseArc,
    centre: Vec2,
    major: Vec2,
    ratio: f64,
    sweep: f64,
    pts: [Vec2; 3],
) {
    assert!(
        (v(arc.centre.x, arc.centre.y) - centre).length() < 1e-12,
        "centre: {arc:?}"
    );
    // The sign of the major axis and a shift of both parameters describe the same arc.
    let aligned = if arc.major.dot(major) < 0.0 {
        -arc.major
    } else {
        arc.major
    };
    assert!(
        (aligned - major).length() < 1e-12,
        "major: {arc:?}, expected {major:?}"
    );
    assert!((arc.ratio - ratio).abs() < 1e-12, "ratio: {arc:?}");
    assert!(
        (arc.end - arc.start - sweep).abs() < 1e-12,
        "sweep: {arc:?}"
    );
    // Only the symmetric rational midpoint is the angular midpoint.
    for (t, expected) in [arc.start, (arc.start + arc.end) * 0.5, arc.end]
        .into_iter()
        .zip(pts)
    {
        assert!((on(arc, t) - expected).length() < 1e-12, "{arc:?}");
    }
}

#[test]
fn a_conic_that_is_not_an_ellipse_or_not_resolved_is_declined() {
    let (a, apex, b) = (p(0.0, -2.0), p(4.0, 0.0), p(0.0, 2.0));
    for w in [
        -f64::MAX,
        -1.0,
        -0.0,
        0.0,
        1e-9_f64.next_down(),
        1e-9,
        1.0 - 1e-6,
        1.0 - 1e-7,
        1.0_f64.next_down(),
        1.0,
        1.0_f64.next_up(),
        1.5,
        f64::MAX,
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ] {
        assert!(conic_ellipse(a, apex, b, w).is_none(), "w={w}");
        assert!(conic_ellipse(b, apex, a, w).is_none(), "reversed w={w}");
    }
    for w in [0.2, 0.5, 0.8] {
        assert!(conic_ellipse(p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0), w).is_some());
    }
    let original = [a, apex, b];
    for position in 0..3 {
        for coordinate in 0..2 {
            for invalid in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                let mut c = original;
                if coordinate == 0 {
                    c[position].x = invalid;
                } else {
                    c[position].y = invalid;
                }
                assert!(conic_ellipse(c[0], c[1], c[2], 0.6).is_none());
            }
        }
    }
    for [a, apex, b] in [
        [p(3.0, -2.0); 3],
        [p(0.0, 0.0), p(1.0, 0.0), p(2.0, 0.0)],
        [p(-3.0, -5.0), p(1.0, 3.0), p(5.0, 11.0)],
        [p(0.0, -2.0), p(4.0, 0.0), p(0.0, -2.0)],
        [p(0.0, -2.0), p(0.0, -2.0), p(0.0, 2.0)],
        [p(0.0, -2.0), p(0.0, 2.0), p(0.0, 2.0)],
        // In line on a slant: the axis across them is rounding only.
        [
            p(279.605_342_235_579_2, 38.307_462_419_780_99),
            p(100.0, 50.0),
            p(100.0, 50.0),
        ],
        [p(f64::MAX, 0.0), p(f64::MAX, f64::MAX), p(0.0, f64::MAX)],
        [p(f64::MAX, 0.0), p(f64::MAX, 1.0), p(f64::MAX, 2.0)],
        // A real but very small ellipse is outside the extraction guard: a conservative miss.
        [p(0.0, -2e-10), p(4e-10, 0.0), p(0.0, 2e-10)],
    ] {
        assert!(
            conic_ellipse(a, apex, b, 0.6).is_none(),
            "{a:?} {apex:?} {b:?}"
        );
        assert!(conic_ellipse(b, apex, a, 0.6).is_none());
    }
}

/// The pin's b162f86ea8: a quarter of the ellipse centred at (C+1, 0) with semi-axes 3 (along
/// x) and 2, at C = 2^52 where the coordinates' cells are 1 wide. The world sum a + b would
/// round the chord's midpoint (C+2.5, 1) to (C+2, 1) and move A from C+4 to C+3 (declined
/// before, as a displacement lost); built from the apex, every displacement is a small integer
/// or half-integer times the weight's factor, so the axes come out as they are.
#[test]
fn a_quarter_far_from_the_origin_keeps_its_local_displacements() {
    let c = fmath::powi(2.0, 52);
    for x_sign in [1.0, -1.0] {
        for reflect in [1.0, -1.0] {
            let a = p(x_sign * (c + 4.0), 0.0);
            let apex = p(x_sign * (c + 4.0), 2.0 * reflect);
            let b = p(x_sign * (c + 1.0), 2.0 * reflect);
            let centre = p(x_sign * (c + 1.0), 0.0);
            for swap in [false, true] {
                let flip = |q: Point2| if swap { p(q.y, q.x) } else { q };
                let (a, apex, b, centre) = (flip(a), flip(apex), flip(b), flip(centre));
                for (start, end) in [(a, b), (b, a)] {
                    let arc = conic_ellipse(start, apex, end, 0.5_f64.sqrt())
                        .expect("a quarter far from the origin");
                    // the centre's far coordinate is C+1 to within 3e-16 before it is rounded
                    // to its cell of 1, so it lands on C+1; the other is near 0
                    assert!(
                        (arc.centre - centre).length() < 1e-12,
                        "{arc:?}, {centre:?}"
                    );
                    assert!((arc.major.length() - 3.0).abs() < 1e-12, "{arc:?}");
                    assert!((arc.ratio - 2.0 / 3.0).abs() < 1e-12, "{arc:?}");
                    assert!(
                        ((arc.end - arc.start).abs() - core::f64::consts::FRAC_PI_2).abs() < 1e-12,
                        "{arc:?}"
                    );
                }
            }
        }
    }
}

/// The pin's b162f86ea8: a 20 x 10 ellipse (semi-axes 20 and 10) turned by every 5 degrees
/// about centres away from the origin. Each quarter, either way round, is the arc from its start
/// to its end on that ellipse: its centre, semi-axes and end points within 1e-12 of the drawn
/// ones, and none declined.
#[test]
fn every_quarter_of_a_turned_ellipse_is_recognised() {
    let mut declined = Vec::new();
    for centre in [p(0.0, 0.0), p(50.0, 30.0), p(-123.4, 87.6)] {
        for degrees in (0..360).step_by(5) {
            let (sin, cos) = fmath::sin_cos(f64::from(degrees).to_radians());
            let u = v(20.0 * cos, 20.0 * sin);
            let vv = v(-10.0 * sin, 10.0 * cos);
            for seg in quarters(centre, u, vv).segs {
                for piece in [seg, seg.reversed()] {
                    let Seg2::Conic { a, apex, b, w } = piece else {
                        unreachable!()
                    };
                    let Some(arc) = conic_ellipse(a, apex, b, w) else {
                        declined.push((centre, degrees, a, b));
                        continue;
                    };
                    assert!((arc.centre - centre).length() < 1e-12, "{arc:?}");
                    assert!((arc.major.length() - 20.0).abs() < 1e-12, "{arc:?}");
                    assert!((arc.ratio - 0.5).abs() < 1e-12, "{arc:?}");
                    for (t, expected) in [(arc.start, a), (arc.end, b)] {
                        let got = on(&arc, t);
                        assert!(
                            (got - v(expected.x, expected.y)).length() < 1e-12,
                            "{got:?} != {expected:?}"
                        );
                    }
                }
            }
        }
    }
    assert!(
        declined.is_empty(),
        "{} of {} quarters declined, first {:?}",
        declined.len(),
        3 * 72 * 8,
        declined.first()
    );
}

// ---- turned sketch ellipses (the pin's #18410, issue #18399) -------------------------------

/// The four quarters a sketch ellipse with centre `c`, major end `m` and minor radius `r`
/// exports, in the sketch's own arithmetic: `v = perp(u) / hypot(u) * r` and each apex
/// `a + b - c`, every sum rounded to one f64.
fn sketch_ellipse_quarters(c: Point2, m: Point2, r: f64) -> Loop2 {
    let u = m - c;
    let vv = v(-u.y, u.x) / fmath::hypot(u.x, u.y) * r;
    let corners = [c + u, c + vv, c - u, c - vv];
    Loop2 {
        segs: (0..4)
            .map(|i| {
                let (a, b) = (corners[i], corners[(i + 1) % 4]);
                conic(a, p(a.x + b.x - c.x, a.y + b.y - c.y), b, FRAC_1_SQRT_2)
            })
            .collect(),
    }
}

fn assert_turned_sketch_quarters_are_one_ellipse(centre: Point2, end: Point2, minor: f64) {
    let u = end - centre;
    let ellipse = sketch_ellipse_quarters(centre, end, minor);
    let len = |x: Vec2| fmath::hypot(x.x, x.y);
    for mut path in [ellipse.clone(), ellipse.reversed()] {
        for _ in 0..4 {
            let (c, major, ratio) =
                as_ellipse(&path).unwrap_or_else(|| panic!("major end {end:?}: {path:?}"));
            assert!(c.distance(centre) < 1e-12, "{c:?}");
            assert!((len(major) - len(u)).abs() < 1e-12, "{major:?}");
            assert!(
                (major.x * u.y - major.y * u.x).abs() < 1e-9,
                "{major:?} {u:?}"
            );
            assert!((ratio - minor / len(u)).abs() < 1e-12, "{ratio}");
            for seg in &path.segs {
                for t in [0.0, 0.25, 0.5, 0.75, 1.0] {
                    let d = conic_at(seg, t) - v(c.x, c.y);
                    let m2 = major.x * major.x + major.y * major.y;
                    let x = (d.x * major.x + d.y * major.y) / m2;
                    let y = (d.x * -major.y + d.y * major.x) / (m2 * ratio);
                    assert!((x * x + y * y - 1.0).abs() < 1e-12);
                }
            }
            path.segs.rotate_left(1);
        }
    }
    // A control or a corner moved by 16 EPSILON of the largest coordinate (8 to 16 ULPs, several
    // times its cell) is not one ellipse; neither is a gap.
    let size = ellipse.segs.iter().fold(0.0_f64, |size, seg| match *seg {
        Seg2::Conic { a, apex, .. } => {
            size.max(a.x.abs().max(a.y.abs()).max(apex.x.abs()).max(apex.y.abs()))
        }
        _ => size,
    });
    let step = 16.0 * f64::EPSILON * size;
    for (index, delta) in [(1, v(step, 0.0)), (2, v(0.0, -step))] {
        let mut moved_apex = ellipse.clone();
        if let Seg2::Conic { apex, .. } = &mut moved_apex.segs[index] {
            *apex += delta;
        }
        assert_eq!(as_ellipse(&moved_apex), None, "{end:?}");
        // The corner moves in both quarters that share it, so the join stays closed.
        let mut moved_corner = ellipse.clone();
        if let Seg2::Conic { a, .. } = &mut moved_corner.segs[index] {
            *a += delta;
        }
        if let Seg2::Conic { b, .. } = &mut moved_corner.segs[index - 1] {
            *b += delta;
        }
        assert!(is_closed(&moved_corner));
        assert_eq!(as_ellipse(&moved_corner), None, "{end:?}");
        let mut gap = ellipse.clone();
        if let Seg2::Conic { a, .. } = &mut gap.segs[index] {
            *a += delta;
        }
        assert_eq!(as_ellipse(&gap), None, "{end:?}");
    }
}

/// A turned ellipse's quarters carry rounded cos/sin products, so exact parallelogram
/// equalities fail; the loop is still one ellipse (truth: the closed form of the ellipse the
/// quarters were made from, within rounding).
#[test]
fn turned_sketch_quarters_are_one_ellipse() {
    // The issue's ellipse at (40, 20), and the same shapes at (1000, 1000), where each
    // corner's world rounding is 64 times the local cell.
    for centre in [p(40.0, 20.0), p(1000.0, 1000.0)] {
        let mut ends = vec![
            p(centre.x - 25.0, centre.y - 20.0),
            p(centre.x + 10.0, centre.y + 10.0),
        ];
        ends.extend((0..48).map(|i| {
            let angle = f64::from(i) * TAU / 48.0 + 0.1;
            p(
                centre.x + fmath::cos(angle) * 32.0,
                centre.y + fmath::sin(angle) * 32.0,
            )
        }));
        for end in ends {
            assert_turned_sketch_quarters_are_one_ellipse(centre, end, 8.0);
        }
        // An axis-aligned sketch ellipse keeps its exact answer.
        let aligned = sketch_ellipse_quarters(centre, p(centre.x + 15.0, centre.y), 8.0);
        assert_eq!(
            as_ellipse(&aligned),
            Some((centre, v(15.0, 0.0), 8.0 / 15.0))
        );
    }
    assert_turned_sketch_quarters_are_one_ellipse(p(-4.0, -17.0), p(0.0, -14.0), 1.4);
    // The control a + b - c also rounds the sum a + b. Here the corners are exact and the
    // first control is 3 * 2^-43 off, more than the corners' and its own rounding.
    let e = |k: i32| fmath::powi(2.0, k);
    let c = p(1020.0 + 3.0 * e(-43), 0.0);
    let u = v(12.0 + 3.0 * e(-43), 0.0);
    let vv = v(12.0 + e(-43), 8.0);
    let corners = [c + u, c + vv, c - u, c - vv];
    let rounded = Loop2 {
        segs: (0..4)
            .map(|i| {
                let (a, b) = (corners[i], corners[(i + 1) % 4]);
                conic(a, p(a.x + b.x - c.x, a.y + b.y - c.y), b, FRAC_1_SQRT_2)
            })
            .collect(),
    };
    let (centre, _, _) = as_ellipse(&rounded).expect("controls rounded as a + b - c");
    assert_eq!(centre, c);
}

/// Inside their cells, the stored quarter points must also lie within sqrt(EPSILON) of each
/// semi-axis from the construction, so a loop whose shape the world spacing decides stays four
/// arcs, and an exact one is never refused for its size.
#[test]
fn ellipse_quarters_need_points_the_ellipse_resolves() {
    let e = |k: i32| fmath::powi(2.0, k);
    // At (2^40, 2^40) the corners are rounded to 2^-12, far above sqrt(EPSILON) * 8.
    let far = p(e(40), e(40));
    let turned = sketch_ellipse_quarters(far, p(far.x - 25.0, far.y - 20.0), 8.0);
    assert_eq!(as_ellipse(&turned), None);
    // An exact turned ellipse thinner than sqrt(EPSILON) keeps its answer.
    let u = v(e(26), e(26));
    let thin = quarters(p(0.0, 0.0), u, v(-1.0, 1.0));
    assert_eq!(
        as_ellipse(&thin),
        Some((p(0.0, 0.0), u, e(-26))),
        "{thin:?}"
    );
    // An exact turned circle at 2^52 keeps its answer: its points need no widening.
    let c = p(e(52) + 2.0, 0.0);
    let circle = quarters(c, v(1.0, 1.0), v(-1.0, 1.0));
    assert_eq!(
        as_ellipse(&circle),
        Some((c, v(1.0, 1.0), 1.0)),
        "{circle:?}"
    );
    let around = |c: Point2, corners: [Vec2; 4], controls: [Vec2; 4]| Loop2 {
        segs: (0..4)
            .map(|i| {
                conic(
                    c + corners[i],
                    c + controls[i],
                    c + corners[(i + 1) % 4],
                    FRAC_1_SQRT_2,
                )
            })
            .collect(),
    };
    // A sliver one ULP wide at 2^28, every control at its parallelogram corner.
    let c = p(e(28) + 64.0, e(28) + 64.0);
    let q = e(-24);
    let corners = [
        v(32.0, 32.0),
        v(16.0, 16.0),
        v(-32.0, -32.0),
        v(-16.0, -16.0 - q),
    ];
    let controls = [0, 1, 2, 3].map(|i| corners[i] + corners[(i + 1) % 4]);
    // A spike: the first quarter starts and ends at the same corner.
    let c2 = p(e(27) + 10.0, e(27) + 10.0);
    let spike = [
        v(4.0, 4.0),
        v(4.0, 4.0),
        v(-4.0, -4.0),
        v(-4.0, -4.0 + e(-25)),
    ];
    let spike_controls = [v(8.0, 8.0), v(0.0, 0.0), v(-8.0, -8.0), v(0.0, 0.0)];
    // A first quarter that goes out and back near the origin, thinner than even the local cell
    // resolves.
    let q = 3.0 * e(-55);
    let fold = [v(1.0, 1.0), v(1.0, 1.0), v(0.0, 0.0), v(0.0, q)];
    let fold_controls = [
        v(1.5, 1.5),
        v(0.5, 0.5),
        v(-0.5, -0.5 + e(-54)),
        v(0.5, 0.5),
    ];
    for ellipse in [
        around(c, corners, controls),
        around(c2, spike, spike_controls),
        around(p(0.0, 0.0), fold, fold_controls),
    ] {
        for mut path in [ellipse.clone(), ellipse.reversed()] {
            for _ in 0..4 {
                assert_eq!(as_ellipse(&path), None, "{path:?}");
                path.segs.rotate_left(1);
            }
        }
    }
}
