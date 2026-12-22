// Written for solidcorex. Apache-2.0.
//! Members' lines in a plate's plane (PF5076): SolidCraft's tests of the frame half of
//! `cad_geom::plate_layout`, as geometry checks, and the joint of members that miss each other
//! (docs/12 `pin-joint-of-members-nearly-in-line`).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_frames::joint_lines::{
    AtJoint, MemberLine, MemberLineError, NoJoint, joint_point, mean_of_meetings, member_frame,
};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::{Point3, Vec3};

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn flat() -> Frame {
    Frame::new(
        p3(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The plane through (1, 2, 3) turned 30 degrees about x.
fn tilted() -> Frame {
    let (s, c) = (0.5, 0.75f64.sqrt());
    Frame::new(
        p3(1.0, 2.0, 3.0),
        Vec3::new(0.0, -s, c),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn line(a: [f64; 2], b: [f64; 2]) -> MemberLine {
    MemberLine::in_plane(&flat(), p3(a[0], a[1], 7.0), p3(b[0], b[1], 7.0), 1e-6).unwrap()
}

#[test]
fn a_line_in_a_plane_has_its_ends_and_direction() {
    let f = tilted();
    let (a, b) = (
        f.to_world(p3(-3.0, 1.0, 4.0)),
        f.to_world(p3(5.0, 7.0, 4.0)),
    );
    let l = MemberLine::in_plane(&f, a, b, 1e-6).unwrap();
    assert!(l.ends()[0].distance(Point2::new(-3.0, 1.0)) < 1e-12);
    assert!(l.ends()[1].distance(Point2::new(5.0, 7.0)) < 1e-12);
    assert!((l.dir().as_vec() - Vec2::new(0.8, 0.6)).length() < 1e-15);
}

#[test]
fn a_line_with_no_place_in_the_plane_is_refused() {
    let f = flat();
    let o = p3(0.0, 0.0, 0.0);
    let at = |b: Point3, sine: f64| MemberLine::in_plane(&f, o, b, sine);
    for b in [p3(0.0, 0.0, 10.0), p3(300.0, 0.0, 1.0)] {
        assert!(matches!(at(b, 1e-6), Err(MemberLineError::Tilted { .. })));
    }
    // Square to the plane has no direction in it, whatever is allowed.
    assert!(at(p3(0.0, 0.0, 10.0), 2.0).is_err());
    assert!(at(p3(10.0, 0.0, 0.0), f64::NAN).is_err());
    assert_eq!(at(o, 1e-6), Err(MemberLineError::NoLength));
    for bad in [f64::NAN, f64::INFINITY] {
        let q = p3(1.0, bad, 0.0);
        assert_eq!(at(q, 1e-6), Err(MemberLineError::NotFinite));
        assert_eq!(
            MemberLine::in_plane(&f, q, o, 1e-6),
            Err(MemberLineError::NotFinite)
        );
    }
    // Ends too far apart for f64.
    let (a, b) = (p3(-1.5e308, 0.0, 0.0), p3(1.5e308, 0.0, 0.0));
    assert_eq!(
        MemberLine::in_plane(&f, a, b, 1e-6),
        Err(MemberLineError::NotFinite)
    );
}

#[test]
fn a_line_runs_through_the_joint_or_ends_there() {
    let (x, tol) = (UnitVec2::X, 0.5);
    let at = |a: f64, b: f64, y: f64| line([a, y], [b, y]).at_joint(tol);
    assert_eq!(at(-5.0, 5.0, 0.0), Some(AtJoint::Through(x)));
    assert_eq!(at(0.2, 5.0, 0.0), Some(AtJoint::Ends(x)));
    assert_eq!(at(-5.0, -0.2, 0.0), Some(AtJoint::Ends(-x)));
    // Through, but only 0.3 past one end: it ends there.
    assert_eq!(at(-0.3, 5.0, 0.0), Some(AtJoint::Ends(x)));
    assert_eq!(at(-5.0, 5.0, 1.0), None);
    assert_eq!(at(1.0, 5.0, 0.0), None);
    assert_eq!(line([0.0, 0.0], [5.0, 0.0]).at_joint(f64::NAN), None);
}

/// SolidCraft's tolerance for a joint, mm.
const MEET: f64 = 0.5;

fn at(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn misses(lines: &[MemberLine], q: Point2) -> impl Iterator<Item = f64> {
    let off = move |l: &MemberLine| (q - l.ends()[0]).cross(l.dir().as_vec()).abs();
    lines.iter().map(off)
}

/// The largest distance of `q` from the lines.
fn farthest(lines: &[MemberLine], q: Point2) -> f64 {
    misses(lines, q).fold(0.0, f64::max)
}

/// The sum of the squared distances of `q` from the lines.
fn squares(lines: &[MemberLine], q: Point2) -> f64 {
    misses(lines, q).map(|d| d * d).sum()
}

/// The line through `(x, y)` along `(u, v)`.
fn along([x, y, u, v]: [f64; 4]) -> MemberLine {
    line([x, y], [x + 1000.0 * u, y + 1000.0 * v])
}

/// The lines moved by `(x, y)`.
fn moved(lines: &[MemberLine], x: f64, y: f64) -> Vec<MemberLine> {
    let to = |l: &MemberLine| {
        let [a, b] = l.ends();
        line([a.x + x, a.y + y], [b.x + x, b.y + y])
    };
    lines.iter().map(to).collect()
}

/// The least of `x^2 + y^2 + (x + y - 3)^2 / 2` is at (3/4, 3/4), 3 / (2 sqrt 2) from the slant.
/// A tolerance under that holds the joint to it, on the diagonal; one under the radius of the
/// circle in the lines' triangle, 3 / (2 + sqrt 2), leaves no point.
#[test]
fn the_joint_is_the_least_squares_point_within_the_tolerance() {
    let x = line([-5.0, 0.0], [5.0, 0.0]);
    let y = line([0.0, -5.0], [0.0, 5.0]);
    let lines = [x, y, line([3.0, 0.0], [0.0, 3.0])];
    let far = 1.5 / 2.0f64.sqrt();
    for tol in [far + 1e-9, 2.0, f64::INFINITY] {
        let j = joint_point(&lines, tol).unwrap();
        assert!(j.distance(at(0.75, 0.75)) < 1e-14, "{tol}: {j:?}");
    }
    let circle = 3.0 / (2.0 + 2.0f64.sqrt());
    for tol in [far - 1e-9, 1.0, circle + 1e-9] {
        let on = (3.0 - tol * 2.0f64.sqrt()) / 2.0;
        let j = joint_point(&lines, tol).unwrap();
        assert!(j.distance(at(on, on)) < 1e-8, "{tol}: {j:?}");
        assert!(lines.iter().all(|l| l.passes_within(tol, j)));
    }
    for tol in [circle - 1e-9, MEET, 0.0, -1.0, f64::NAN] {
        let Err(NoJoint::Apart { farthest }) = joint_point(&lines, tol) else {
            panic!("{tol}: a joint");
        };
        assert!((farthest - far).abs() < 1e-14);
    }
    assert!(!x.passes_within(MEET, at(0.0, 0.6)));
    assert!(!x.passes_within(MEET, at(0.0, f64::NAN)));
}

/// Nothing moves where the members meet: the point is the mean's, at the origin and far out.
#[test]
fn lines_through_one_point_have_their_joint_there() {
    for c in [at(0.0, 0.0), at(1200.0, -700.0), at(9e5, -8e5)] {
        let through = |deg: f64| {
            let u = UnitVec2::from_angle(deg.to_radians()).unwrap().as_vec();
            let (a, b) = (c + u * 30.0, c + u * 900.0);
            line([a.x, a.y], [b.x, b.y])
        };
        for angles in [
            vec![0.0, 90.0],
            vec![10.0, 11.0],
            vec![0.0, 45.0, 180.0],
            vec![0.0, 3.0, 45.0, 180.0, 291.0],
        ] {
            let lines: Vec<_> = angles.iter().copied().map(through).collect();
            let j = joint_point(&lines, MEET).unwrap();
            let mean = mean_of_meetings(&lines).unwrap();
            assert!(j.distance(c) < 1e-7, "{angles:?} at {c:?}: {j:?}");
            assert!(j.distance(mean) < 1e-7, "{angles:?} at {c:?}: {mean:?}");
        }
    }
}

/// Chord halves drawn `2 h` apart with a branch across: midway between them, `h` from each. And
/// one line `d` from two that are one: a third of the way at least squares, `2 d / 3` from the
/// one, so held at the tolerance from it past 0.75.
#[test]
fn a_joint_is_refused_past_the_tolerance_and_not_before() {
    let level = |y: f64| line([-9.0, y], [9.0, y]);
    let branch = line([0.4, 0.0], [0.4, 9.0]);
    for h in [0.4, MEET - 1e-9, MEET] {
        let j = joint_point(&[level(0.0), level(2.0 * h), branch], MEET).unwrap();
        assert!(j.distance(at(0.4, h)) < 1e-14, "{h}: {j:?}");
    }
    for h in [MEET + 1e-9, 0.6] {
        let got = joint_point(&[level(0.0), level(2.0 * h), branch], MEET);
        let Err(NoJoint::Apart { farthest }) = got else {
            panic!("{h}: {got:?}");
        };
        assert!((farthest - h).abs() < 1e-14);
    }
    for (d, y) in [
        (0.6, 0.2),
        (0.75 - 1e-9, 0.25),
        (0.75 + 1e-9, 0.25),
        (0.9, 0.4),
        (1.0 - 1e-9, 0.5),
    ] {
        let j = joint_point(&[level(0.0), level(0.0), level(d), branch], MEET).unwrap();
        assert!(j.distance(at(0.4, y)) < 2e-9, "{d}: {j:?}");
    }
    let past = [level(0.0), level(0.0), level(1.0 + 1e-9), branch];
    assert!(matches!(
        joint_point(&past, MEET),
        Err(NoJoint::Apart { .. })
    ));
}

/// y = 0, y = `apart`, x = 0, y = x + 1/2 and y = 2 x + 1/4, each from x = 0 (or -1) to 1.
fn five(apart: f64) -> [[[f64; 2]; 2]; 5] {
    [
        [[-1.0, 0.0], [1.0, 0.0]],
        [[-1.0, apart], [1.0, apart]],
        [[0.0, -1.0], [0.0, 1.0]],
        [[0.0, 0.5], [1.0, 1.5]],
        [[0.0, 0.25], [1.0, 2.25]],
    ]
}

/// Two members twice the tolerance apart leave a joint the line midway between them and no more.
/// On y = 1/2 the squares sum to x^2 + x^2 / 2 + (2 x - 1/4)^2 / 5, least at x = 1/23. The mean of
/// the nine meetings, (1/18, 1/2), is on it too, so SolidCraft lays this plate.
#[test]
fn strips_that_only_touch_have_their_joint_where_they_touch() {
    for (x, y) in [(0.0, 0.0), (1000.0, -700.0), (-524_288.0, 786_432.0)] {
        // Every order of the five, and each line drawn from either end.
        for order in 0..120 {
            for turned in 0..32 {
                let mut left = five(1.0).to_vec();
                let mut rest = order;
                let mut lines = Vec::new();
                for k in 0..5 {
                    let [a, b] = left.remove(rest % left.len());
                    rest /= left.len() + 1;
                    let (a, b) = if (turned >> k) & 1 == 0 {
                        (a, b)
                    } else {
                        (b, a)
                    };
                    lines.push(line([a[0] + x, a[1] + y], [b[0] + x, b[1] + y]));
                }
                let j = joint_point(&lines, MEET).unwrap();
                let off = j.distance(at(x + 1.0 / 23.0, y + 0.5));
                assert!(off < 4e-15 * (1.0 + x.abs()), "{x} {order} {turned}: {j:?}");
                assert!(lines.iter().all(|l| l.passes_within(MEET, j)));
            }
        }
    }
    let lines = five(1.0).map(|[a, b]| line(a, b));
    let mean = mean_of_meetings(&lines).unwrap();
    assert!(mean.distance(at(1.0 / 18.0, 0.5)) < 1e-15, "{mean:?}");
}

/// Five lines whose strips leave a stretch a thirtieth as wide as f64's spacing there, 1e6 from the
/// origin: a place on it is in steps of the grid that no small square about the least point holds.
/// Every order gives the same joint, and its sum is no more than that of a place found by a search of
/// its own, checked in exact fractions to be inside both strips. The mean of the meetings passes in
/// some orders only, 0.012 from it.
#[test]
fn an_oblique_strip_narrower_than_the_grid_has_one_joint_in_every_order() {
    let (c, s) = (0.3467555834313652, 0.937955524190339);
    let lines = five(1.0).map(|[a, b]| {
        let [a, b] = [a, b].map(|[x, y]| [1e6 + c * x - s * y, -7e5 + s * x + c * y]);
        line(a, b)
    });
    let known = at(999_999.546_098_568_5, -699_999.785_841_531);
    assert!(lines.iter().all(|l| l.passes_within(MEET, known)));
    let j = joint_point(&lines, MEET).unwrap();
    assert!(lines.iter().all(|l| l.passes_within(MEET, j)));
    assert!(squares(&lines, j) <= squares(&lines, known) + 1e-14);
    assert!(j.distance(known) < 1e-7, "{j:?}");
    for order in 0..120 {
        let mut rest = order;
        let mut left = lines.to_vec();
        let mut listed = Vec::new();
        for _ in 0..5 {
            listed.push(left.remove(rest % left.len()));
            rest /= left.len() + 1;
        }
        assert_eq!(joint_point(&listed, MEET), Ok(j), "order {order}");
    }
}

/// The least step apart leaves no point, and the joint is refused as proved; the least step
/// together leaves one.
#[test]
fn a_hair_past_touching_is_apart_and_a_hair_short_is_not() {
    for hair in [f64::EPSILON, 1e-12, 1e-6] {
        let past = five(1.0 + hair).map(|[a, b]| line(a, b));
        let got = joint_point(&past, MEET);
        assert!(matches!(got, Err(NoJoint::Apart { .. })), "{hair}: {got:?}");
        let short = five(1.0 - hair).map(|[a, b]| line(a, b));
        let j = joint_point(&short, MEET).unwrap();
        assert!(
            j.distance(at(1.0 / 23.0, 0.5)) < 2.0 * hair + 4e-15,
            "{hair}: {j:?}"
        );
        assert!(short.iter().all(|l| l.passes_within(MEET, j)));
    }
}

/// The same five drawn on a face anywhere in the world, where rounding leaves the strips a hair
/// over or under touching. Wherever, in these, the mean of the meetings is within the tolerance of
/// every line, as SolidCraft asks today, there is a joint (the next test has two others). Of members a metre or two long it is where they are
/// drawn to meet, or as far along the touching line as the first f64 place on it (4e-5 at worst);
/// ends 1 apart, rounded far out, turn the lines enough to move where they touch.
#[test]
fn no_joint_the_mean_has_is_lost_where_strips_touch_to_rounding() {
    let mut draw = Draw(0x2545_F491_4F6C_DD1D);
    let (mut kept, mut apart) = (0, 0);
    for case in 0..4000 {
        let far = [0.0, 10.0, 1e3, 1e6][case % 4];
        let mut any = || Vec3::new(draw.next(), draw.next(), draw.next());
        let (o, z, x) = (any() * far, any(), any());
        let there = Frame::new(p3(o.x, o.y, o.z), z, x).unwrap();
        let (o, x) = (any() * 100.0, any());
        let plate = Frame::new(there.to_world(p3(o.x, o.y, 0.0)), z, x).unwrap();
        let long = [1000.0, 1.0][case / 4 % 2];
        let lines = five(1.0).map(|[a, b]| {
            let b = [0, 1].map(|i| a[i] + (b[i] - a[i]) * long);
            let [a, b] = [a, b].map(|[x, y]| there.to_world(p3(x, y, 0.0)));
            MemberLine::in_plane(&plate, a, b, 1e-6).unwrap()
        });
        let mean = mean_of_meetings(&lines).unwrap();
        let today = lines.iter().all(|l| l.passes_within(MEET, mean));
        match joint_point(&lines, MEET) {
            Ok(j) => {
                assert!(lines.iter().all(|l| l.passes_within(MEET, j)));
                let better = squares(&lines, j) <= squares(&lines, mean) + 1e-12;
                assert!(better || !today, "case {case}: the mean is better");
                let mut listed = lines;
                listed.reverse();
                assert_eq!(joint_point(&listed, MEET), Ok(j), "case {case}");
                let want = plate.to_local(there.to_world(p3(1.0 / 23.0, 0.5, 0.0)));
                let off = j.distance(at(want.x, want.y));
                assert!(long == 1.0 || off < 1e-3, "case {case}: off by {off}");
                kept += usize::from(today);
            }
            Err(why) => {
                assert!(!today, "case {case}: {why:?}");
                apart += usize::from(matches!(why, NoJoint::Apart { .. }));
            }
        }
    }
    assert!(kept > 100 && apart > 100, "{kept} {apart}");
}

/// Two joints SolidCraft lays today and scx refuses, of 53,281 that touch to rounding. Exact
/// fractions, by a program of their own, put the least largest distance from the lines as stored
/// 5.0e-17 and 2.4e-17 past the tolerance, so they are apart; the mean passes by a rounding, and in
/// some orders of the members only. Here every order has the one answer, a refusal (Brett, D110).
#[test]
fn two_joints_the_mean_passes_by_a_rounding_are_apart_in_every_order() {
    let three = [
        [
            [-0.49840859056694853, -0.03986071812032359],
            [101.18217576394183, -1271.4288152065055],
        ],
        [
            [0.49840859056694853, 0.03986071812032359],
            [-158.56891540074102, 1988.9784572694352],
        ],
        [
            [-0.010516429375700888, 0.13149483978482282],
            [928.6827020278017, -680.3307463723329],
        ],
    ];
    let five = [
        [
            [0.11786487319985078, -0.9930296428936969],
            [-0.11786487319985078, 0.9930296428936969],
        ],
        [
            [-0.875164769693846, -1.1108945160935477],
            [-1.1108945160935477, 0.875164769693846],
        ],
        [
            [0.9930296428936969, 0.11786487319985078],
            [-0.9930296428936969, -0.11786487319985078],
        ],
        [
            [-0.49651482144684844, -0.05893243659992539],
            [-1.6074093375403962, 0.8162323330939207],
        ],
        [
            [-0.24825741072342422, -0.029466218299962696],
            [-2.3521815697106687, 0.7278336781940327],
        ],
    ];
    for (ends, orders, laid) in [(&three[..], 6, 4), (&five[..], 120, 93)] {
        let lines: Vec<_> = ends.iter().map(|&[a, b]| line(a, b)).collect();
        let passes = |lines: &[MemberLine]| {
            let mean = mean_of_meetings(lines).unwrap();
            lines.iter().all(|l| l.passes_within(MEET, mean))
        };
        assert!(passes(&lines), "SolidCraft lays it as listed");
        let refused = joint_point(&lines, MEET);
        assert!(matches!(refused, Err(NoJoint::Apart { .. })), "{refused:?}");
        let mut passed = 0;
        for order in 0..orders {
            let (mut rest, mut left) = (order, lines.clone());
            let mut listed = Vec::new();
            while !left.is_empty() {
                let next = rest % left.len();
                rest /= left.len();
                listed.push(left.remove(next));
            }
            assert_eq!(joint_point(&listed, MEET), refused, "order {order}");
            passed += usize::from(passes(&listed));
        }
        assert_eq!(passed, laid, "orders the mean passes in, of {orders}");
    }
}

/// Chord halves 0.3 out of line and a branch on x = 0, one half turned by a hair either way: the
/// joint stays on the branch, midway between the halves. Their own lines meet 300 to 3,000,000
/// along the chord, a third of which is the mean's distance from the branch.
#[test]
fn a_split_chord_that_leans_a_hair_keeps_its_joint() {
    for lean in [-1e-3, -1e-5, -1e-7, -1e-10, 0.0, 1e-10, 1e-7, 1e-5, 1e-3] {
        let lines = [
            line([0.0, 0.0], [3000.0, 0.0]),
            line([0.0, 0.3], [-3000.0, 0.3 - 3000.0 * lean]),
            line([0.0, 0.0], [0.0, 2000.0]),
        ];
        let j = joint_point(&lines, MEET).unwrap();
        // To first order in the lean the slope pulls it off by lean times 0.15.
        assert!(
            j.distance(at(0.0, 0.15)) <= 0.16 * lean.abs() + 1e-12,
            "{lean}: {j:?}"
        );
        let mean = mean_of_meetings(&lines).unwrap();
        assert_eq!(farthest(&lines, mean) > MEET, lean.abs() > 1e-9, "{lean}");
    }
}

/// A chord drawn in two halves 1e-5 out of line, with a square branch: all three pass within
/// 1e-5 of the origin. The halves' own lines meet 500 along the chord, which moves the mean of
/// the three meetings 167 off the joint.
#[test]
fn a_chord_in_two_halves_nearly_in_line_keeps_its_joint() {
    let lines = [
        line([0.0, 0.0], [1000.0, 0.0]),
        line([0.0, 1e-5], [-1000.0, 3e-5]),
        line([0.0, 0.0], [0.0, 800.0]),
    ];
    let j = joint_point(&lines, MEET).unwrap();
    assert!(j.distance(at(0.0, 5e-6)) < 1e-9, "{j:?}");
    let mean = mean_of_meetings(&lines).unwrap();
    assert!(
        mean.distance(at(500.0 / 3.0, 1e-5 / 3.0)) < 1e-6,
        "{mean:?}"
    );
}

/// The joint that moves most from the mean in 20,000 random ones: members at 296.6, 109.9 and
/// 117.3 degrees. The points are from the same lines in exact fractions.
#[test]
fn the_joint_moves_off_a_mean_that_nearly_parallel_members_pull_away() {
    let lines = [
        [0.046896968, 0.023464462, 0.447453324, -0.894307286],
        [936.568158705, -2584.451678040, -0.340722855, 0.940163782],
        [-0.071895810, -0.037157356, -0.459133212, 0.888367432],
    ]
    .map(along);
    let j = joint_point(&lines, MEET).unwrap();
    let mean = mean_of_meetings(&lines).unwrap();
    assert!(j.distance(at(-0.124210, 0.204822)) < 1e-5, "{j:?}");
    assert!(mean.distance(at(1.419356, -2.817000)) < 1e-4, "{mean:?}");
    assert!((j.distance(mean) - 3.3932).abs() < 1e-3);
    assert!((farthest(&lines, j) - 0.071873).abs() < 1e-5);
    assert!((farthest(&lines, mean) - 0.428904).abs() < 1e-5);
}

/// Five members that miss one point by up to 0.41. The mean is 0.494 from the farthest, so
/// SolidCraft lays the plate; the free least-squares point is 0.516 from it. The joint is held at
/// 0.5: at (-0.041265, -0.215060), from the same lines in exact fractions.
#[test]
fn a_joint_the_free_least_squares_point_loses_is_held_at_the_tolerance() {
    let lines = [
        line([-0.318136, -0.183676], [2404.130314, -4164.781051]),
        line([0.390771, 0.104707], [516.588240, -1929.355962]),
        line([0.137133, -0.137133], [2355.808593, 2356.302064]),
        line([-0.392565, 0.0], [-0.024508, 5323.633325]),
        line([-1869.555720, -3238.465443], [654.347642, 1133.384509]),
    ];
    let mean = mean_of_meetings(&lines).unwrap();
    let free = joint_point(&lines, 1.0).unwrap();
    assert!(free.distance(at(-0.054262, -0.229996)) < 1e-5, "{free:?}");
    assert!(farthest(&lines, mean) < MEET && farthest(&lines, free) > MEET);
    for (x, y) in [(0.0, 0.0), (9e5, -8e5)] {
        let lines = moved(&lines, x, y);
        let j = joint_point(&lines, MEET).unwrap();
        assert!(j.distance(at(x - 0.041265, y - 0.215060)) < 1e-5, "{j:?}");
        assert!(lines.iter().all(|l| l.passes_within(MEET, j)));
        assert!(farthest(&lines, j) > MEET - 1e-8);
    }
}

/// Where the tolerance decides, a line passes at just that from the joint. The members still reach
/// it from a frame moved there, far out in the world, with room for the rounding of the move.
#[test]
fn members_reach_a_joint_held_at_the_tolerance() {
    let (sin, cos) = (0.5, 0.75f64.sqrt());
    let (z, x) = (Vec3::new(0.0, -sin, cos), Vec3::new(1.0, 0.0, 0.0));
    let f = Frame::new(p3(7e5, -8e5, 6e5), z, x).unwrap();
    let ends = [
        [[-900.0, 0.0], [900.0, 0.0]],
        [[-700.0, 0.0], [800.0, 0.0]],
        [[-900.0, 0.9], [900.0, 0.9]],
        [[0.4, 0.0], [0.4, 900.0]],
    ];
    let lines = |frame: &Frame| {
        ends.map(|e| {
            let [a, b] = e.map(|[x, y]| f.to_world(p3(x, y, 0.0)));
            MemberLine::in_plane(frame, a, b, 1e-6).unwrap()
        })
    };
    let j = joint_point(&lines(&f), MEET).unwrap();
    assert!(j.distance(at(0.4, 0.4)) < 1e-8, "{j:?}");
    let there = Frame::new(f.to_world(p3(j.x, j.y, 0.0)), z, x).unwrap();
    let seen = lines(&there).map(|l| l.at_joint(MEET + 1e-8));
    let through = |a: &Option<AtJoint>| matches!(a, Some(AtJoint::Through(_)));
    assert!(seen[..3].iter().all(through), "{seen:?}");
    assert!(matches!(seen[3], Some(AtJoint::Ends(_))), "{seen:?}");
}

/// Lines within a billionth of parallel have no joint, however near each other they run. Past
/// that the place they meet is returned, and where it is off the members' ends they are told not
/// to reach it.
#[test]
fn lines_nearly_parallel_are_refused_and_no_point_is_made_up() {
    let x = line([0.0, 0.0], [1000.0, 0.0]);
    let half = |off: f64, slope: f64| line([0.0, off], [-1000.0, off - 1000.0 * slope]);
    for off in [0.0, 1e-6, 0.3, 40.0] {
        for slope in [0.0, 1e-12, 9e-10] {
            for lines in [
                vec![x, half(off, slope)],
                vec![x, half(off, slope), half(off / 2.0, 0.0)],
            ] {
                let got = joint_point(&lines, MEET);
                let Err(NoJoint::Parallel { sine }) = got else {
                    panic!("{off}, {slope}: {got:?}");
                };
                assert!((sine - slope).abs() < 1e-15, "{sine}");
                assert_eq!(mean_of_meetings(&lines), None);
            }
        }
    }
    let lines = [x, half(0.3, 1e-7)];
    let j = joint_point(&lines, MEET).unwrap();
    assert!(j.distance(at(-3e6, 0.0)) < 1e-2, "{j:?}");
    let seen = moved(&lines, -j.x, -j.y);
    assert!(seen.iter().all(|l| l.at_joint(MEET).is_none()));
}

#[test]
fn lines_with_no_joint_say_why() {
    let x = line([-5.0, 0.0], [5.0, 0.0]);
    assert_eq!(joint_point(&[], MEET), Err(NoJoint::TooFew));
    assert_eq!(joint_point(&[x], MEET), Err(NoJoint::TooFew));
    assert_eq!(mean_of_meetings(&[]), None);
    assert_eq!(mean_of_meetings(&[x]), None);
    let huge = line([1e200, -1e200], [1e200, 1e200]);
    let got = [huge, line([-1e200, 1e200], [1e200, 1.1e200]), x];
    let got = joint_point(&got, MEET).unwrap_err();
    assert!(matches!(got, NoJoint::NotFinite | NoJoint::Apart { .. }));
    for (why, name) in [
        (NoJoint::TooFew, "joint_too_few_lines"),
        (NoJoint::Parallel { sine: 0.0 }, "joint_lines_parallel"),
        (NoJoint::Apart { farthest: 0.6 }, "joint_lines_apart"),
        (NoJoint::Unresolved, "joint_unresolved"),
        (NoJoint::NotFinite, "joint_not_finite"),
    ] {
        assert_eq!(why.name(), name);
        let unfinished = why.kind() == ErrorKind::Unsupported;
        assert_eq!(unfinished, why == NoJoint::Unresolved);
        assert!(!why.to_string().is_empty());
    }
}

/// SolidCraft's own test of its rule: three lines that meet at (0, 0), (0, 3) and (3, 0).
#[test]
fn a_saved_joint_is_the_mean_of_the_places_two_lines_meet() {
    let x = line([-5.0, 0.0], [5.0, 0.0]);
    let y = line([0.0, -5.0], [0.0, 5.0]);
    assert_eq!(mean_of_meetings(&[x, y]), Some(at(0.0, 0.0)));
    let mean = mean_of_meetings(&[x, y, line([3.0, 0.0], [0.0, 3.0])]).unwrap();
    assert!(mean.distance(at(1.0, 1.0)) < 1e-12, "{mean:?}");
    // A parallel pair is left out.
    let above = line([-5.0, 1.0], [5.0, 1.0]);
    assert_eq!(mean_of_meetings(&[x, above]), None);
    assert_eq!(mean_of_meetings(&[x, above, y]), Some(at(0.0, 0.5)));
}

/// Numbers in [-1, 1) from a fixed start.
struct Draw(u64);

impl Draw {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        let top = u32::try_from(self.0 >> 32).unwrap();
        f64::from(top) / f64::from(1u32 << 31) - 1.0
    }
}

/// Lines of three to five members that miss one point by up to `miss`, two of them `lean`
/// (radians) from in line.
fn missing(draw: &mut Draw, miss: f64, lean: f64) -> Vec<MemberLine> {
    let count = 3 + usize::from(draw.next() > 0.0) + usize::from(draw.next() > 0.0);
    let first = draw.next() * 3.0;
    (0..count)
        .map(|k| {
            let turn = match k {
                0 => first,
                1 => first + core::f64::consts::PI + lean,
                _ => draw.next() * 3.0,
            };
            let u = UnitVec2::from_angle(turn).unwrap().as_vec();
            let (a, b) = (
                u.perp() * (miss * draw.next()),
                u * (3000.0 + 2000.0 * draw.next()) + u.perp() * (miss * draw.next()),
            );
            line([a.x, a.y], [b.x, b.y])
        })
        .collect()
}

/// No place within the tolerance has a lesser sum of squares than the joint, looked for around it
/// at every scale; the sum is convex, so none has anywhere. Where there is no joint, none of the
/// places is within the tolerance. The lines in another order give the same bits.
#[test]
fn no_place_within_the_tolerance_has_a_lesser_sum_of_squares() {
    let mut draw = Draw(0x9E37_79B9_7F4A_7C15);
    let (mut free, mut held, mut none) = (0, 0, 0);
    for case in 0..600 {
        let miss = [1e-3, 0.1, 0.5][case % 3];
        let lean = [0.0, 1e-8, 1e-6, 1e-3, 0.02][case % 5];
        // Every line passes within `miss` of the origin.
        let tol = miss * [1.0, 0.6, 0.4, 0.2][case % 4];
        let mut lines = missing(&mut draw, miss, lean);
        let got = joint_point(&lines, tol);
        let j = got.unwrap_or(Point2::new(0.0, 0.0));
        let least = if got.is_ok() {
            assert!(farthest(&lines, j) <= tol, "case {case}");
            squares(&lines, j)
        } else {
            assert!(matches!(got, Err(NoJoint::Apart { .. })), "case {case}");
            assert!(tol < miss, "case {case}: the origin is within {tol}");
            f64::INFINITY
        };
        match got {
            Err(_) => none += 1,
            Ok(_) if farthest(&lines, j) > tol - 1e-10 => held += 1,
            Ok(_) => free += 1,
        }
        for power in -8..4 {
            for k in 0..48 {
                let u = UnitVec2::from_angle(f64::from(k) * 0.131).unwrap();
                let q = j + u.as_vec() * fmath::powi(10.0, power);
                assert!(
                    farthest(&lines, q) > tol || squares(&lines, q) >= least - 1e-10,
                    "case {case}: {q:?} is better than {got:?} for {lines:?}"
                );
            }
        }
        for _ in 0..lines.len() {
            lines.rotate_left(1);
            assert_eq!(joint_point(&lines, tol), got, "case {case}");
            lines.swap(0, 1);
            assert_eq!(joint_point(&lines, tol), got, "case {case}");
        }
    }
    assert!(free > 30 && held > 30 && none > 30, "{free} {held} {none}");
}

/// 20,000 joints of two to five members that miss one point by 1e-6 to 0.5, half of them at whole
/// fifteens of degrees: every joint the mean has, as SolidCraft asks today, `joint_point` has too,
/// with the members listed or drawn either way round and the model moved.
#[test]
fn no_joint_the_mean_has_is_lost() {
    let mut draw = Draw(0xD1B5_4A32_D192_ED03);
    let (mut kept, mut gained) = (0, 0);
    for case in 0..20_000 {
        let count = 2.0 + (draw.next() + 1.0) * 2.0;
        let fifteens = draw.next() > 0.0;
        let miss = 0.5 * fmath::powi(10.0, -(case % 6)) * (1.0 - 0.45 * (draw.next() + 1.0));
        let mut turns: Vec<f64> = Vec::new();
        while f64::from(u32::try_from(turns.len()).unwrap()) < count.floor() {
            let any = 180.0 * (draw.next() + 1.0);
            let turn = if fifteens {
                15.0 * (any / 15.0).floor()
            } else {
                any
            };
            let near = |t: &f64| {
                let gap = (turn - t).abs();
                gap.min(360.0 - gap) < 1.0
            };
            if !turns.iter().any(near) {
                turns.push(turn);
            }
        }
        let ends: Vec<_> = turns
            .iter()
            .map(|t| {
                let u = UnitVec2::from_angle(t.to_radians()).unwrap().as_vec();
                let mut long = || 3250.0 + 2750.0 * draw.next();
                let (back, on) = (long(), long());
                let back = if draw.next() > 0.3 { back } else { 0.0 };
                let a = u * -back + u.perp() * (miss * draw.next());
                [a, u * on + u.perp() * (miss * draw.next())]
            })
            .collect();
        for (turned, listed, x, y) in [
            (false, false, 0.0, 0.0),
            (true, false, 0.0, 0.0),
            (false, true, 0.0, 0.0),
            (true, true, 1e6, -7e5),
        ] {
            let mut lines: Vec<_> = ends
                .iter()
                .map(|&[a, b]| {
                    let (a, b) = if turned { (b, a) } else { (a, b) };
                    line([a.x + x, a.y + y], [b.x + x, b.y + y])
                })
                .collect();
            if listed {
                lines.reverse();
            }
            let within = |q: Point2| lines.iter().all(|l| l.passes_within(MEET, q));
            let today = mean_of_meetings(&lines).is_some_and(within);
            match joint_point(&lines, MEET) {
                Ok(j) => {
                    assert!(within(j), "case {case}: {j:?}");
                    if today {
                        kept += 1;
                    } else {
                        gained += 1;
                    }
                }
                Err(why) => assert!(!today, "case {case}: {why:?} for {lines:?}"),
            }
        }
    }
    assert!(kept > 60_000 && gained > 1000, "{kept} {gained}");
}

#[test]
fn a_member_s_frame_is_along_it_with_the_plate_s_normal() {
    for f in [flat(), tilted()] {
        let c = core::f64::consts::FRAC_1_SQRT_2;
        let m = member_frame(
            &f,
            UnitVec2::from_angle(core::f64::consts::FRAC_PI_4).unwrap(),
        );
        let m = m.unwrap();
        let along = m.to_local(f.to_world(p3(300.0 * c, 300.0 * c, 0.0)));
        assert!(along.distance(p3(300.0, 0.0, 0.0)) < 1e-9, "{along:?}");
        let left_and_up = m.to_local(f.to_world(p3(-c, c, 1.0)));
        assert!(left_and_up.distance(p3(0.0, 1.0, 1.0)) < 1e-12);
    }
}
