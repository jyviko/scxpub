// Written for solidcorex. Apache-2.0.
//! Curves and joints joined end to end (PF5072, research 107 slice S6): SolidCraft's
//! `cad_geom::chain` tests and `run::joined`'s, on scx's types, and closed forms for the path
//! joints make, which that module does not test.

#![allow(clippy::unwrap_used)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_algo::geom::chain::{
    Branches, Chain, CurveEnd, CurveEnds, NotOnePath, Piece, Step, gap_probe, joined,
    stretch_count, tangent_chain_order,
};
use scx_num::fmath;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

fn p(x: f64, y: f64) -> Point3 {
    Point3::new(x, y, 0.0)
}

fn unit(v: Vec3) -> UnitVec3 {
    v.normalized().unwrap()
}

fn line(a: Point3, b: Point3) -> CurveEnds {
    let tangent = unit(b - a);
    CurveEnds {
        start: CurveEnd { point: a, tangent },
        end: CurveEnd { point: b, tangent },
    }
}

/// The unit circle about the origin from angle `a` to `b`, counter-clockwise.
fn arc(a: f64, b: f64) -> CurveEnds {
    let at = |t: f64| {
        let (x, y) = (fmath::cos(t), fmath::sin(t));
        CurveEnd {
            point: p(x, y),
            tangent: unit(Vec3::new(-y, x, 0.0)),
        }
    };
    CurveEnds {
        start: at(a),
        end: at(b),
    }
}

fn tol(_: Point3) -> f64 {
    1e-6
}

fn order(curves: &[CurveEnds], i: usize) -> Result<Option<Vec<Step>>, Branches> {
    tangent_chain_order(curves, i, 0.99, tol)
}

fn all_along(indices: &[usize]) -> Vec<Step> {
    indices.iter().map(|&i| Step::along(i)).collect()
}

#[test]
fn a_straight_run_is_walked_from_behind_to_ahead_whichever_way_each_curve_points() {
    let curves = [
        line(p(1.0, 0.0), p(2.0, 0.0)),
        line(p(3.0, 0.0), p(2.0, 0.0)),
        line(p(0.0, 0.0), p(1.0, 0.0)),
    ];
    let want = vec![Step::along(2), Step::along(0), Step::against(1)];
    assert_eq!(order(&curves, 0), Ok(Some(want)));
}

#[test]
fn a_corner_stops_the_chain_and_a_fork_is_refused() {
    let corner = [
        line(p(0.0, 0.0), p(1.0, 0.0)),
        line(p(1.0, 0.0), p(1.0, 1.0)),
    ];
    assert_eq!(order(&corner, 0), Ok(None));
    let fork = [
        line(p(0.0, 0.0), p(1.0, 0.0)),
        line(p(1.0, 0.0), p(2.0, 0.0)),
        line(p(1.0, 0.0), p(2.0, 1e-9)),
    ];
    assert_eq!(order(&fork, 0), Err(Branches));
    assert_eq!(order(&fork, 7), Ok(None));
}

#[test]
fn a_closed_chain_starts_where_the_picked_curve_starts() {
    // A square's sides, each turning 90 degrees: with a cosine of -1 any turn goes on.
    let sides = [
        line(p(0.0, 0.0), p(1.0, 0.0)),
        line(p(1.0, 0.0), p(1.0, 1.0)),
        line(p(1.0, 1.0), p(0.0, 1.0)),
        line(p(0.0, 1.0), p(0.0, 0.0)),
    ];
    let got = tangent_chain_order(&sides, 1, -1.0, tol);
    assert_eq!(got, Ok(Some(all_along(&[1, 2, 3, 0]))));
}

/// A circle of three arcs with a line running on from where the first starts: coming round, the
/// walk can close or go on along the line. Whichever arc is picked, that is a branch. SolidCraft
/// tells it from two of the arcs, and from the first takes the line as the circle's fourth curve.
/// Picked from the line there is one way: back round the circle to where it is met.
#[test]
fn a_tail_leaving_where_a_circle_closes_is_a_branch_from_every_arc() {
    let third = 2.0 * PI / 3.0;
    let mut curves = vec![
        arc(0.0, third),
        arc(third, 2.0 * third),
        arc(2.0 * third, 3.0 * third),
    ];
    for i in 0..3 {
        let round = all_along(&[i, (i + 1) % 3, (i + 2) % 3]);
        assert_eq!(
            order(&curves, i),
            Ok(Some(round)),
            "the circle from arc {i}"
        );
    }
    curves.push(line(p(1.0, 0.0), p(1.0, 5.0)));
    for i in 0..3 {
        assert_eq!(
            order(&curves, i),
            Err(Branches),
            "with the tail, from arc {i}"
        );
    }
    assert_eq!(order(&curves, 3), Ok(Some(all_along(&[0, 1, 2, 3]))));
    // The same with the circle one closed curve.
    let whole = [arc(0.0, 2.0 * PI), line(p(1.0, 0.0), p(1.0, 5.0))];
    assert_eq!(order(&whole[..1], 0), Ok(None));
    assert_eq!(order(&whole, 0), Err(Branches));
}

/// The same circle and tail with any of the arcs given the other way round: the walk that goes
/// round against the tail does not meet the fork, the one with it does, so every arc is a branch
/// still, the circle alone is a chain, and the line still goes back round it.
#[test]
fn a_circle_s_tail_is_a_branch_whichever_way_its_arcs_run() {
    let third = 2.0 * PI / 3.0;
    let turned = |c: CurveEnds| {
        let back = |e: CurveEnd| CurveEnd {
            tangent: -e.tangent,
            ..e
        };
        CurveEnds {
            start: back(c.end),
            end: back(c.start),
        }
    };
    for senses in 0..8_u8 {
        let mut curves: Vec<CurveEnds> = (0..3_u8)
            .map(|i| {
                let from = f64::from(i) * third;
                let c = arc(from, from + third);
                if senses & (1 << i) == 0 { c } else { turned(c) }
            })
            .collect();
        for i in 0..3 {
            let round = order(&curves, i).unwrap().unwrap();
            assert_eq!(round[0], Step::along(i), "senses {senses:03b}");
            assert_eq!(round.len(), 3, "senses {senses:03b}, arc {i}");
        }
        curves.push(line(p(1.0, 0.0), p(1.0, 5.0)));
        for i in 0..3 {
            assert_eq!(order(&curves, i), Err(Branches), "{senses:03b}, arc {i}");
        }
        let from_line = order(&curves, 3).unwrap().unwrap();
        let indices: Vec<usize> = from_line.iter().map(|s| s.index).collect();
        assert_eq!(indices, [0, 1, 2, 3], "senses {senses:03b}");
    }
}

#[test]
fn curves_meeting_end_to_end_are_one_stretch() {
    let run = |a: f64, b: f64| [p(a, 0.0), p(b, 0.0)];
    let ends = [run(0.0, 10.0), run(10.0, 20.0), run(30.0, 40.0)];
    assert_eq!(stretch_count(&ends, 1e-6), 2);
    let ring = [
        [p(1.0, 0.0), p(0.0, 1.0)],
        [p(0.0, 1.0), p(-1.0, 0.0)],
        [p(-1.0, 0.0), p(1.0, 0.0)],
    ];
    assert_eq!(stretch_count(&ring, 1e-6), 1);
    assert_eq!(stretch_count(&[], 1e-6), 0);
}

/// The joint ends at x = 10 and the run-on starts at x = 18: the gap's middle x = 14, probed 2
/// below (a quarter of the gap), no more than `most`; nothing where either side has no end.
#[test]
fn a_gap_is_probed_a_quarter_of_its_length_off_its_middle() {
    let ends = [p(0.0, 0.0), p(10.0, 0.0)];
    let past = [p(18.0, 0.0), p(40.0, 0.0)];
    let probe = |most: f64| gap_probe(&ends, &past, Vec3::Z, most);
    assert_eq!(probe(5.0), Some(Point3::new(14.0, 0.0, -2.0)));
    assert_eq!(probe(0.5), Some(Point3::new(14.0, 0.0, -0.5)));
    assert_eq!(gap_probe(&[], &past, Vec3::Z, 5.0), None);
}

#[test]
fn runs_meeting_end_to_end_join_in_order_whichever_way_each_points() {
    // An L from (10, 10) down to (10, 0) and on to the origin, its second leg given from the
    // origin, and a run apart.
    let runs = [
        [p(10.0, 10.0), p(10.0, 0.0)],
        [p(50.0, 0.0), p(60.0, 0.0)],
        [p(0.0, 0.0), p(10.0, 0.0)],
    ];
    assert_eq!(
        joined(&runs, 1e-6),
        [vec![Step::along(0), Step::against(2)], vec![Step::along(1)]]
    );
    // The same L given from its middle: the walk goes back from its start too.
    assert_eq!(
        joined(&[runs[2], runs[0]], 1e-6),
        [vec![Step::along(0), Step::against(1)]]
    );
    assert_eq!(
        joined(&[[p(10.0, 0.0), p(20.0, 0.0)], runs[2], runs[0]], 1e-6),
        [vec![Step::along(1), Step::along(0)], vec![Step::along(2)]]
    );
}

#[test]
fn a_closed_loop_is_one_chain_and_runs_just_apart_stay_apart() {
    let corners = [p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)];
    let square = [0, 1, 2, 3].map(|i: usize| [corners[i], corners[(i + 1) % 4]]);
    assert_eq!(joined(&square, 1e-6), [all_along(&[0, 1, 2, 3])]);
    let apart = [[p(0.0, 0.0), p(1.0, 0.0)], [p(1.001, 0.0), p(2.0, 0.0)]];
    assert_eq!(joined(&apart, 1e-6).len(), 2);
    assert!(joined(&[], 1e-6).is_empty());
}

fn piece(a: Point3, b: Point3) -> Piece {
    Piece {
        ends: [a, b],
        length: a.distance(b),
    }
}

/// An L of 30 along x and 10 up y, its second leg given from its far end.
fn corner() -> ([Piece; 2], Vec<Vec<Point3>>) {
    let (o, bend, top) = (p(0.0, 0.0), p(30.0, 0.0), p(30.0, 10.0));
    let pieces = [piece(o, bend), piece(top, bend)];
    (pieces, vec![vec![o, bend], vec![top, p(30.0, 4.0), bend]])
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-12
}

/// Fractions of the L's 40 are shared at its corner (three quarters of the way): the second leg
/// runs against the path, so its share counts from its far end.
#[test]
fn a_length_over_a_corner_is_shared_between_the_joints() {
    let (pieces, paths) = corner();
    let chain = Chain::of(&pieces, 1e-6).unwrap();
    let steps: Vec<Step> = chain.links().iter().map(|l| l.step).collect();
    assert_eq!(steps, [Step::along(0), Step::against(1)]);
    assert_eq!(chain.length(), 40.0);
    assert_eq!(chain.ends(), [p(0.0, 0.0), p(30.0, 10.0)]);
    // 0 to 4, then 26 to 32: over the corner by 2 of the second leg's 10, then 36 to 40.
    let shares = chain.shares(&[[0.0, 0.1], [0.65, 0.8], [0.9, 1.0]]);
    let want = [
        vec![[0.0, 4.0 / 30.0], [26.0 / 30.0, 1.0]],
        vec![[0.0, 0.4], [0.8, 1.0]],
    ];
    assert_eq!(shares.len(), 2);
    for (got, want) in shares.iter().zip(&want) {
        assert_eq!(got.len(), want.len(), "{shares:?}");
        for (g, w) in got.iter().zip(want) {
            assert!(near(g[0], w[0]) && near(g[1], w[1]), "{shares:?}");
        }
    }
    // A span to the corner gives the second leg nothing; so does one past it by rounding.
    for end in [0.75, 0.75 + 1e-6] {
        let to_corner = chain.shares(&[[0.0, end]]);
        assert_eq!(to_corner.iter().map(Vec::len).collect::<Vec<_>>(), [1, 0]);
    }
    for (at, want) in [
        (0.0, p(0.0, 0.0)),
        (0.25, p(10.0, 0.0)),
        (0.75, p(30.0, 0.0)),
        (0.9, p(30.0, 6.0)),
        (1.0, p(30.0, 10.0)),
    ] {
        let got = chain.point(&paths, at);
        assert!(got.distance(want) <= 1e-12, "{at}: {got:?}");
        assert!(near(chain.place(&paths, want), at), "{at}");
    }
    // Off the path, the nearest point's place.
    assert!(near(chain.place(&paths, p(10.0, -3.0)), 0.25));
    assert!(near(chain.place(&paths, p(35.0, 6.0)), 0.9));
}

/// Two half circles of radius 2 close: length 4 pi, a quarter of the way at the top. The points
/// are chords' ends, each half's length its arc's.
#[test]
fn two_half_circles_make_a_closed_path() {
    let half = |from: f64| -> Vec<Point3> {
        (0..=64)
            .map(|i| from + PI * f64::from(i) / 64.0)
            .map(|t| p(2.0 * fmath::cos(t), 2.0 * fmath::sin(t)))
            .collect()
    };
    let paths = vec![half(0.0), half(PI)];
    let pieces = [0, 1].map(|i: usize| Piece {
        ends: [paths[i][0], paths[i][64]],
        length: 2.0 * PI,
    });
    let chain = Chain::of(&pieces, 1e-6).unwrap();
    assert!(near(chain.length(), 4.0 * PI));
    let [start, end] = chain.ends();
    assert!(start.distance(end) <= 1e-12);
    for (at, angle) in [(0.25, FRAC_PI_2), (0.625, 1.25 * PI)] {
        let want = p(2.0 * fmath::cos(angle), 2.0 * fmath::sin(angle));
        let got = chain.point(&paths, at);
        assert!(got.distance(want) <= 1e-12, "{at}: {got:?}");
        assert!(near(chain.place(&paths, want), at), "{at}");
    }
}

/// A ring of two joints with a joint in and a joint out where it closes: four ends meet at one
/// point. SolidCraft gives a path for some orders of the list and none for others; here every
/// order is a branch, and every order of a plain run is its path.
#[test]
fn a_path_does_not_depend_on_the_order_its_joints_are_listed_in() {
    let (at, far) = (p(0.0, 0.0), p(0.0, 5.0));
    let bend = |a: Point3, b: Point3| Piece {
        ends: [a, b],
        length: 8.0,
    };
    let branched = [
        piece(p(-10.0, 0.0), at),
        bend(at, far),
        bend(far, at),
        piece(at, p(10.0, 0.0)),
    ];
    let straight = [
        piece(p(0.0, 0.0), p(10.0, 0.0)),
        piece(p(10.0, 0.0), p(20.0, 0.0)),
        piece(p(20.0, 0.0), p(35.0, 0.0)),
        // No longer than the reach: a point there.
        piece(p(35.0, 0.0), p(35.0 + 5e-7, 0.0)),
    ];
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                let d = 6_usize.wrapping_sub(a + b + c);
                let list = [a, b, c, d];
                if (0..4).any(|i| !list.contains(&i)) {
                    continue;
                }
                let of = |pieces: &[Piece; 4]| Chain::of(&list.map(|i| pieces[i]), 1e-6);
                let refused = of(&branched);
                assert!(matches!(refused, Err(NotOnePath::Branch(_))), "{list:?}");
                let path = of(&straight).unwrap_or_else(|e| panic!("{list:?}: {e}"));
                assert_eq!(path.links().len(), 4, "{list:?}");
                assert!((path.length() - 35.0).abs() <= 1e-6, "{list:?}");
            }
        }
    }
}

/// Every order of `n` things.
fn orders(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![Vec::new()];
    }
    let shorter = orders(n - 1);
    let put = |o: &Vec<usize>, at: usize| {
        let mut o = o.clone();
        o.insert(at, n - 1);
        o
    };
    let all = shorter
        .iter()
        .flat_map(|o| (0..n).map(move |at| put(o, at)));
    all.collect()
}

/// A piece shorter than the reach, both its ends near the piece before it and one near the piece
/// after: it is walked the way that reaches both, whatever the order of the list, at any scale.
#[test]
fn a_short_piece_is_walked_the_way_that_meets_both_its_neighbours() {
    for scale in [1.0, 1e-6, 1e6] {
        // The second middle piece has its tighter fit to the first piece the wrong way round.
        for middle in [[0.95, 0.2], [0.39, -0.6]] {
            let next = middle[0] + 0.9;
            let on = |a: f64, b: f64| piece(p(a * scale, 0.0), p(b * scale, 0.0));
            let pieces = [on(-10.0, 0.0), on(middle[0], middle[1]), on(next, 10.0)];
            for list in orders(3) {
                let listed: Vec<Piece> = list.iter().map(|&i| pieces[i]).collect();
                let path = Chain::of(&listed, scale);
                let path = path.unwrap_or_else(|e| panic!("{list:?} at {scale}: {e}"));
                let mut walk: Vec<(usize, bool)> = path
                    .links()
                    .iter()
                    .map(|l| (list[l.step.index], l.step.reversed))
                    .collect();
                // The path runs the way its first piece does: the short one runs against it.
                if walk[0].0 == 2 {
                    walk.reverse();
                    for w in &mut walk {
                        w.1 = !w.1;
                    }
                }
                let want = [(0, false), (1, true), (2, false)];
                assert_eq!(walk, want, "{list:?} at {scale}");
            }
        }
    }
}

/// Two short pieces side by side between two long ones: either could come first, so no order of
/// the list is a path. More short pieces than a path sorts out are refused, in any order.
#[test]
fn short_pieces_that_fit_two_ways_are_refused_in_every_order() {
    let short = |y: f64| piece(p(-0.1, y), p(0.1, y));
    let long = [
        piece(p(-10.0, 0.0), p(-0.3, 0.0)),
        piece(p(0.3, 0.0), p(10.0, 0.0)),
    ];
    let pieces = [long[0], short(0.1), short(-0.1), long[1]];
    for list in orders(4) {
        let listed: Vec<Piece> = list.iter().map(|&i| pieces[i]).collect();
        let path = Chain::of(&listed, 1.0);
        assert_eq!(path, Err(NotOnePath::Ambiguous), "{list:?}");
    }
    let mut crowd: Vec<Piece> = (0..7).map(|i| short(f64::from(i) * 0.01)).collect();
    crowd.push(long[0]);
    assert_eq!(Chain::of(&crowd, 1.0), Err(NotOnePath::Ambiguous));
}

#[test]
fn joints_that_make_no_path_say_why() {
    let of = |pieces: &[Piece]| Chain::of(pieces, 1e-6).map(|_| ());
    let one = piece(p(0.0, 0.0), p(1.0, 0.0));
    let apart = piece(p(2.0, 0.0), p(3.0, 0.0));
    let unmeasured = |length: f64| Piece { length, ..one };
    assert_eq!(of(&[]), Err(NotOnePath::Empty));
    assert_eq!(of(&[one, apart]), Err(NotOnePath::Gap));
    for length in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            of(&[one, unmeasured(length)]),
            Err(NotOnePath::Unmeasured(1))
        );
    }
    assert_eq!(of(&[one]), Ok(()));
}

/// The path of `pieces` listed as `list` says, told by the pieces' own numbers: walked the way
/// piece 0 runs, from it where the path closes.
#[allow(clippy::indexing_slicing)]
fn told(
    pieces: &[Piece],
    list: &[usize],
    reach: f64,
) -> Result<(Vec<(usize, bool)>, f64), NotOnePath> {
    let listed: Vec<Piece> = list.iter().map(|&i| pieces[i]).collect();
    let path = Chain::of(&listed, reach)?;
    let mut walk: Vec<(usize, bool)> = path
        .links()
        .iter()
        .map(|l| (list[l.step.index], l.step.reversed))
        .collect();
    if walk.contains(&(0, true)) {
        walk.reverse();
        for w in &mut walk {
            w.1 = !w.1;
        }
    }
    let [start, end] = path.ends();
    if start.distance(end) <= reach {
        let first = walk.iter().position(|w| w.0 == 0).unwrap();
        walk.rotate_left(first);
    }
    Ok((walk, path.length()))
}

/// Asserts every order of `pieces` gives one answer, and returns it.
#[allow(clippy::indexing_slicing)]
fn one_answer(pieces: &[Piece], reach: f64) -> Result<Vec<(usize, bool)>, NotOnePath> {
    let lists = orders(pieces.len());
    let first = told(pieces, &lists[0], reach);
    for list in &lists {
        assert_eq!(told(pieces, list, reach), first, "{list:?} of {pieces:?}");
    }
    first.map(|(walk, _)| walk)
}

/// Two short pieces crossing where a long one ends, which fit after it in two ways as closely, to
/// the last bits: no order of the list may take one of the two for the closer. One of them moved
/// off by more and more, from less than the sum's rounding to well past it, each order says the
/// same at every step, a path once the two ways can be told apart.
#[test]
fn ways_that_fit_alike_to_rounding_are_one_answer_in_every_order() {
    let long = piece(p(-10.0, 0.0), p(0.0, 0.0));
    let first = piece(
        p(-0.299_999_999_999_994, 0.3),
        p(0.299_999_999_999_981, -0.300_000_000_000_005),
    );
    let second = |off: f64| {
        piece(
            p(0.300_000_000_000_007 + off, 0.299_999_999_999_998),
            p(-0.300_000_000_000_001 + off, -0.300_000_000_000_002),
        )
    };
    let ambiguous = Err(NotOnePath::Ambiguous);
    assert_eq!(one_answer(&[long, first, second(0.0)], 1.0), ambiguous);
    let mut told_apart = [0_u32; 2];
    for k in -60..=60 {
        let answer = one_answer(&[long, first, second(f64::from(k) * 1e-15)], 1.0);
        told_apart[usize::from(answer.is_ok())] += 1;
        assert!(answer.is_ok() || answer == ambiguous, "{k}: {answer:?}");
    }
    assert!(told_apart.iter().all(|&n| n > 0), "{told_apart:?}");
}

/// Four short pieces about the end of a long one, on a coarse grid so that many ways fit alike,
/// some a few last bits off it: each set has one answer in all of its 120 orders.
#[test]
fn a_crowd_of_short_pieces_has_one_answer_in_every_order() {
    let mut seed = 1_u32;
    let mut next = |n: u32| {
        seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        f64::from((seed >> 16) % n)
    };
    let mut paths = 0;
    for _ in 0..60 {
        let mut at = || {
            let mut c = || 0.1 * (next(7) - 3.0) + 1e-16 * next(9);
            p(c(), c())
        };
        let mut pieces = vec![piece(p(-10.0, 0.0), p(0.0, 0.0))];
        while pieces.len() < 5 {
            let (a, b) = (at(), at());
            if a.distance(b) > 0.05 {
                pieces.push(piece(a, b));
            }
        }
        paths += u32::from(one_answer(&pieces, 1.0).is_ok());
    }
    assert!((5..60).contains(&paths), "{paths}");
}
