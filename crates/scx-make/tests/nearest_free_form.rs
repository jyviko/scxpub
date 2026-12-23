// Written for solidcorex. Apache-2.0.
//! Row `PF6726`: the least distance, under `Proofs::Sample`, of faces that keep no distance from
//! an axis, a centre or a plane (two free-form faces, two cones, a free-form face and a cone or
//! a plane), at a contact and a hair from one ([`scx_bodyq::faces_nearest`]). Projecting the
//! points onto such faces in turn closes on a contact slower than any fixed ratio, so 400 rounds
//! stopped 5.9e-4 short on the first case here. Every distance is derived by hand, and each case
//! is asked where it is drawn and 2000 away on a skew axis.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_bodyq::NearSeed;
use scx_brep::{Brep, FaceId};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

use crate::sc_b26::{mm, with_cx};
use crate::sc_repin_c25_distance::{between, face_with, none, sampled, seeds, twin};

const GAPS: [f64; 3] = [0.0, 1e-5, 1e-2];

/// Where a case is drawn, or 2000 away and turned about a skew axis.
#[derive(Clone, Copy, Debug)]
enum Place {
    Here,
    Far,
}

impl Place {
    const ALL: [Self; 2] = [Self::Here, Self::Far];

    fn turn(self, v: [f64; 3]) -> [f64; 3] {
        let [x, y, z] = v;
        match self {
            Self::Here => v,
            Self::Far => {
                let (y, z) = (0.6 * y - 0.8 * z, 0.8 * y + 0.6 * z);
                [0.28 * x - 0.96 * y, 0.96 * x + 0.28 * y, z]
            }
        }
    }

    fn point(self, p: [f64; 3]) -> [f64; 3] {
        let [x, y, z] = self.turn(p);
        match self {
            Self::Here => p,
            Self::Far => [x + 2000.0, y - 1500.0, z + 700.0],
        }
    }

    fn at(self, p: [f64; 3]) -> Point3 {
        Point3::from_array(self.point(p))
    }

    /// The frame at `o` with `z` along `z` and `x` along `x`, moved.
    fn frame(self, o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
        let v = |v| Vec3::from_array(self.turn(v));
        Frame::new(self.at(o), v(z), v(x)).unwrap()
    }
}

/// The spline sheet with rows `(x, z)` along `u` on `knots`, of the degree their counts give,
/// straight in `y` between `ys`.
fn swept(place: Place, knots: Vec<f64>, rows: &[[f64; 2]], ys: [f64; 2]) -> Brep {
    let points = rows
        .iter()
        .flat_map(|&[x, z]| ys.map(|y| place.point([x, y, z])))
        .collect();
    let surface = NurbsSurface::new(
        KnotVector::new(knots.len() - rows.len() - 1, knots).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(rows.len(), 2, points).unwrap(),
        None,
    )
    .unwrap();
    with_cx(|cx| scx_make::nurbs_sheet(surface, None, cx).unwrap().body)
}

/// The sheet `z = side (x^2 / 2 + up)` over `x` in `[a, b]`, `y` in `ys`.
fn trough(place: Place, side: f64, up: f64, [a, b]: [f64; 2], ys: [f64; 2]) -> Brep {
    let rows = [
        [a, side * (0.5 * a * a + up)],
        [0.5 * (a + b), side * (0.5 * a * b + up)],
        [b, side * (0.5 * b * b + up)],
    ];
    swept(place, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], &rows, ys)
}

/// The flat spline sheet through the corners `o`, `o + a`, `o + b`, `o + a + b`.
fn flat(place: Place, o: [f64; 3], a: [f64; 3], b: [f64; 3]) -> NurbsSurface<3> {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let add = |p: [f64; 3], q: [f64; 3]| [p[0] + q[0], p[1] + q[1], p[2] + q[2]];
    let points = [o, add(o, b), add(o, a), add(add(o, a), b)].map(|p| place.point(p));
    NurbsSurface::new(k(), k(), Net::new(2, 2, points.to_vec()).unwrap(), None).unwrap()
}

/// The frustum about `z` at `o`, 20 high, of radii `r`, its seam towards `x`.
fn frustum(place: Place, o: [f64; 3], r: [f64; 2], x: [f64; 3]) -> Brep {
    let frame = place.frame(o, [0.0, 0.0, 1.0], x);
    with_cx(|cx| {
        scx_make::cone(&frame, r.map(mm), mm(20.0), cx)
            .unwrap()
            .body
    })
}

fn only_face(b: &Brep) -> FaceId {
    b.faces().next().unwrap().id()
}

/// The distance from one seed, or the seeds of the meshes, is `want`. A contact may read as a
/// crossing, never as more than nought by over the slack.
fn reads(
    failed: &mut Vec<String>,
    (a, b): (&Brep, &Brep),
    pairs: &[NearSeed],
    chord: f64,
    want: f64,
    what: &str,
) {
    let (g, whole, work) = sampled((a, b), pairs, chord, true, 1 << 28);
    let d = between(&g);
    println!("{what}: {d:?} against {want}, {work} units");
    if !whole || d.is_none_or(|d| (d - want).abs() > 1e-9) {
        failed.push(format!("{what}: {d:?} against {want}"));
    }
}

/// Both orders of [`reads`], seeded by the meshes.
fn reads_meshed(failed: &mut Vec<String>, a: &Brep, b: &Brep, want: f64, what: &str) {
    let chord = 0.05;
    for (x, y, order) in [(a, b, "a to b"), (b, a, "b to a")] {
        let pairs = seeds(x, y, chord);
        reads(
            failed,
            (x, y),
            &pairs,
            chord,
            want,
            &format!("{what}, {order}"),
        );
    }
}

/// `z = x^2 / 2 + g / 2` and its mirror image face each other along the whole line `x = 0`,
/// `g` apart: from one seed 0.1 aside, and from their meshes.
#[test]
fn two_troughs_back_to_back_are_as_far_as_their_lowest_lines() {
    let mut failed = Vec::new();
    for place in Place::ALL {
        for g in GAPS {
            let a = trough(place, 1.0, 0.5 * g, [-1.0, 1.0], [-1.0, 1.0]);
            let b = trough(place, -1.0, 0.5 * g, [-1.0, 1.0], [-1.0, 1.0]);
            let z = 0.005 + 0.5 * g;
            let seed = [NearSeed {
                a: (only_face(&a), place.at([0.1, 0.0, z])),
                b: (only_face(&b), place.at([0.1, 0.0, -z])),
            }];
            let what = format!("{place:?}, {g} apart");
            reads(
                &mut failed,
                (&a, &b),
                &seed,
                1e-3,
                g,
                &format!("{what}, one seed"),
            );
            // Neither the same box of parameters nor the same ends.
            let a = trough(place, 1.0, 0.5 * g, [-1.0, 1.3], [-1.0, 1.0]);
            let b = trough(place, -1.0, 0.5 * g, [-1.1, 1.0], [-1.2, 1.3]);
            reads_meshed(&mut failed, &a, &b, g, &what);
        }
    }
    none(&failed);
}

/// The same sheets cut short of the line they face each other along, over `x` from 0.2 on:
/// nearest at their edges there, `g + 0.2^2` apart.
#[test]
fn troughs_cut_short_of_their_lowest_lines_are_as_far_as_their_edges() {
    let mut failed = Vec::new();
    for place in Place::ALL {
        for g in GAPS {
            let a = trough(place, 1.0, 0.5 * g, [0.2, 1.0], [-1.0, 1.0]);
            let b = trough(place, -1.0, 0.5 * g, [0.2, 1.2], [-1.0, 1.0]);
            reads_meshed(&mut failed, &a, &b, g + 0.04, &format!("{place:?}, {g}"));
        }
    }
    none(&failed);
}

/// A sheet with three valleys, 0.3, 0.1 and 0.2 over a flat one: 0.1, from one seed in the
/// first valley.
#[test]
fn a_seed_in_one_valley_does_not_hide_a_deeper_one() {
    let mut failed = Vec::new();
    // Each valley is `z = h + (1 - h) (x - c)^2`, 2 wide.
    let mut rows = vec![[-1.0, 1.0]];
    for (c, h) in [(0.0, 0.3), (2.0, 0.1), (4.0, 0.2)] {
        rows.extend([[c, 2.0 * h - 1.0], [c + 1.0, 1.0]]);
    }
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0];
    for place in Place::ALL {
        let a = swept(place, knots.clone(), &rows, [-1.0, 1.0]);
        let s = flat(place, [-2.0, -2.0, 0.0], [8.0, 0.0, 0.0], [0.0, 4.0, 0.0]);
        let b = with_cx(|cx| scx_make::nurbs_sheet(s, None, cx).unwrap().body);
        let seed = [NearSeed {
            a: (only_face(&a), place.at([0.0, 0.0, 0.3])),
            b: (only_face(&b), place.at([0.0, 0.0, 0.0])),
        }];
        reads(
            &mut failed,
            (&a, &b),
            &seed,
            1e-3,
            0.1,
            &format!("{place:?}"),
        );
    }
    none(&failed);
}

/// The quartic `z(x)` over `x` in `[0, 4]`, of one span, with `z'` nought at `x` = 1, 5/4 and 2:
/// low at 1, where it is 1/32, and at 2, where it touches the flat sheet `z = 0`. Seeded at 1,
/// in either order: the span pair that holds that low place holds the contact too.
#[test]
fn a_low_place_does_not_hide_a_contact_in_the_same_spans() {
    let mut failed = Vec::new();
    let z = [5.0, -10.0, 21.0, -38.0, 61.0].map(|z| z / 8.0);
    let rows: Vec<_> = z.iter().zip(0..).map(|(&z, i)| [f64::from(i), z]).collect();
    let knots = [[0.0; 5], [1.0; 5]].concat();
    for place in Place::ALL {
        let a = swept(place, knots.clone(), &rows, [-1.0, 1.0]);
        let s = flat(place, [0.0, -1.0, 0.0], [4.0, 0.0, 0.0], [0.0, 2.0, 0.0]);
        let b = with_cx(|cx| scx_make::nurbs_sheet(s, None, cx).unwrap().body);
        let on_a = (only_face(&a), place.at([1.0, 0.0, 1.0 / 32.0]));
        let on_b = (only_face(&b), place.at([1.0, 0.0, 0.0]));
        for (x, y, a, b, order) in [
            (&a, &b, on_a, on_b, "quartic first"),
            (&b, &a, on_b, on_a, "flat first"),
        ] {
            let what = format!("{place:?}, {order}");
            reads(&mut failed, (x, y), &[NearSeed { a, b }], 0.02, 0.0, &what);
        }
    }
    none(&failed);
}

/// Two flat unit squares 2 apart, each a spline of 24 by 24 spans: every one of the 576 by 576
/// pairs of spans is within reach, and is paid for. With work enough for the seed and the two
/// lists of spans but for few of the pairs the search ends short, and still has the seed's pair.
#[test]
fn span_pairs_past_the_work_given_leave_the_pair_found() {
    const SIDE: usize = 24;
    let at = |i: usize| i as f64 / SIDE as f64;
    let sheet = |z: f64| {
        let knots = || {
            let inner = (0..=SIDE).map(at);
            let knots = [0.0].into_iter().chain(inner).chain([1.0]).collect();
            KnotVector::new(1, knots).unwrap()
        };
        let points = (0..=SIDE)
            .flat_map(|i| (0..=SIDE).map(move |j| Point3::new(at(i), at(j), z).to_array()))
            .collect();
        let net = Net::new(SIDE + 1, SIDE + 1, points).unwrap();
        let s = NurbsSurface::new(knots(), knots(), net, None).unwrap();
        with_cx(|cx| scx_make::nurbs_sheet(s, None, cx).unwrap().body)
    };
    let (a, b) = (sheet(0.0), sheet(2.0));
    let seed = [NearSeed {
        a: (only_face(&a), Point3::new(0.5, 0.5, 0.0)),
        b: (only_face(&b), Point3::new(0.5, 0.5, 2.0)),
    }];
    let (spans, pairs) = (2 * 576, 576 * 576);
    let (g, whole, work) = sampled((&a, &b), &seed, 1e-3, true, 1 << 28);
    assert!(whole && work > pairs, "{work} units");
    assert!((between(&g).unwrap() - 2.0).abs() < 1e-9);
    // The seed's pair is found within `4 spans`, so `6 spans` pay for it, for both lists and for
    // at least `spans` more, which only the pairs ask for.
    for given in [4 * spans, 6 * spans] {
        let (g, whole, work) = sampled((&a, &b), &seed, 1e-3, true, given);
        assert!(!whole, "{work} units of {given}");
        assert!((between(&g).unwrap() - 2.0).abs() < 1e-9);
    }
}

/// The horizontal way for `g` between walls that lean 3 in 20.
fn level(g: f64) -> f64 {
    g * (1.0 + 0.15 * 0.15_f64).sqrt()
}

/// Two frusta side by side, one upside down, radii 5 to 2 and 2 to 5 over 20: their rulings
/// between the axes are parallel, `g` apart where the axes are `7 + g sqrt(1 + 0.15^2)` apart.
/// As stored, and written as NURBS surfaces.
#[test]
fn cones_side_by_side_are_as_far_as_their_rulings() {
    let mut failed = Vec::new();
    for place in Place::ALL {
        for g in GAPS {
            let reach = 7.0 + level(g);
            let x = [1.0, 0.0, 0.0];
            let a = frustum(place, [0.0; 3], [5.0, 2.0], x);
            let b = frustum(place, [0.6 * reach, 0.8 * reach, 0.0], [2.0, 5.0], x);
            let (na, nb) = (twin(&a), twin(&b));
            for (x, y, which) in [
                (&a, &b, "stored"),
                (&na, &b, "one as NURBS"),
                (&na, &nb, "both as NURBS"),
            ] {
                reads_meshed(&mut failed, x, y, g, &format!("{place:?}, {g}, {which}"));
            }
        }
    }
    none(&failed);
}

/// The walls alone, seeded across the first cone's seam from the ruling they face each other
/// along: 0.1 to one side of the seam, the ruling 0.05 to the other.
#[test]
fn a_seed_across_a_seam_leads_over_it() {
    let mut failed = Vec::new();
    let is_wall = |s: &Surface| matches!(s, Surface::Cone(_));
    for place in Place::ALL {
        for g in GAPS {
            let reach = 7.0 + level(g);
            let (s, c) = fmath::sin_cos(0.05);
            let x = [1.0, 0.0, 0.0];
            let o = [c * reach, s * reach, 0.0];
            let a = frustum(place, [0.0; 3], [5.0, 2.0], x);
            let b = frustum(place, o, [2.0, 5.0], x);
            let walls = (face_with(&a, is_wall), face_with(&b, is_wall));
            let (sin, cos) = fmath::sin_cos(-0.1);
            let seed = [NearSeed {
                a: (walls.0, place.at([3.5 * cos, 3.5 * sin, 10.0])),
                b: (
                    walls.1,
                    place.at([o[0] - 3.5 * cos, o[1] + 3.5 * sin, 10.0]),
                ),
            }];
            let (na, nb) = (twin(&a), twin(&b));
            for (x, y, which) in [(&a, &b, "stored"), (&na, &nb, "as NURBS")] {
                let what = format!("{place:?}, {g}, {which}");
                reads(&mut failed, (x, y), &seed, 1e-3, g, &what);
            }
        }
    }
    none(&failed);
}

/// A frustum against a flat sheet that leans as its wall does, `g` off the ruling towards `x`:
/// the sheet written as a spline and as a plane.
#[test]
fn a_cone_beside_a_flat_sheet_is_as_far_as_its_ruling() {
    let mut failed = Vec::new();
    for place in Place::ALL {
        for g in GAPS {
            let a = frustum(place, [0.0; 3], [5.0, 2.0], [0.0, 1.0, 0.0]);
            // From below the cone's foot to above its top, along the ruling `x = 5 - 0.15 z`.
            let foot = [5.0 + level(g) + 0.15 * 3.0, -4.0, -3.0];
            let sheet = || flat(place, foot, [-0.15 * 26.0, 0.0, 26.0], [0.0, 9.0, 0.0]);
            let spline = with_cx(|cx| scx_make::nurbs_sheet(sheet(), None, cx).unwrap().body);
            let plane = with_cx(|cx| {
                scx_make::nurbs_sheet_on_plane(sheet(), None, cx)
                    .unwrap()
                    .body
            });
            for (b, which) in [(&spline, "a spline"), (&plane, "a plane")] {
                reads_meshed(&mut failed, &a, b, g, &format!("{place:?}, {g}, {which}"));
            }
        }
    }
    none(&failed);
}

/// A ball of radius 7 written as a NURBS surface, its pole 0.05 or 0.005 from straight
/// down, over a flat spline sheet `g` below it, seeded from the far side of the pole and from
/// beside it.
#[test]
fn a_seed_across_a_pole_leads_past_it() {
    let mut failed = Vec::new();
    for place in Place::ALL {
        for (g, off, turn) in GAPS.into_iter().flat_map(|g| {
            [(0.05, 0.0), (0.05, 1.4), (0.005, 0.0), (0.005, 1.4)].map(|(off, turn)| (g, off, turn))
        }) {
            let (s, c) = fmath::sin_cos(off);
            let frame = place.frame([0.0, 0.0, 7.0 + g], [s, 0.0, c], [c, 0.0, -s]);
            let ball = with_cx(|cx| scx_make::sphere(&frame, mm(7.0), cx).unwrap().body);
            let ball = twin(&ball);
            let s = flat(place, [-9.0, -9.0, 0.0], [18.0, 0.0, 0.0], [0.0, 18.0, 0.0]);
            let sheet = with_cx(|cx| scx_make::nurbs_sheet(s, None, cx).unwrap().body);
            let (s, c) = fmath::sin_cos(0.15);
            let (side, back) = fmath::sin_cos(turn);
            let p = [-7.0 * s * back, 7.0 * s * side, 7.0 + g - 7.0 * c];
            let seed = [NearSeed {
                a: (only_face(&ball), place.at(p)),
                b: (only_face(&sheet), place.at([p[0], p[1], 0.0])),
            }];
            let what = format!("{place:?}, {g}, pole {off} off, turned {turn}");
            reads(&mut failed, (&ball, &sheet), &seed, 1e-3, g, &what);
        }
    }
    none(&failed);
}
