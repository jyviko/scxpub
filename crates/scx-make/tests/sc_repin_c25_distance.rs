// Written for solidcorex. Apache-2.0.
//! The kernel half of SolidCraft's #33138 (`kernel-solidcore`'s `distance_tests`): the least
//! distance of two bodies whose nearest points lie where two features run nearly side by side
//! (a rod beside a rod, on a plate, in a bore), under `Proofs::Sample`, settled from mesh seeds
//! ([`scx_bodyq::faces_nearest`]). The gap is far smaller than the radius, so projecting the
//! points onto the faces in turn hardly moves them towards the line the bodies face each other
//! along; the sampled arm finds it from the features' axes (row PF6542). Every distance is
//! derived by hand from the makers' values. The same bodies with faces written as their exact
//! NURBS forms never read further than the projection rounds alone do, and as derived where the
//! other body's feature still has its axis outside; the certified arm's bracket holds the same
//! distances.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    missing_docs
)]

use scx_bodyq::{
    BoundaryGap, ContactError, NearSeed, Seeds, faces_nearest, faces_nearest_by_rounds,
};
use scx_brep::{Brep, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::{Aim, Surface};

use crate::sc_b26::{at, cuboid, cut, cyl, mm, res, with_cx};

const GAPS: [f64; 6] = [0.0, 1e-5, 2e-5, 1e-4, 1e-2, 0.5];

/// Each triangle corner of `body`'s mesh at `chord` with its face.
fn corners(body: &Brep, chord: f64) -> Vec<(FaceId, Point3)> {
    let spec = scx_tess::TessSpec::new(Length::from_mm(chord), res()).unwrap();
    let m = scx_tess::tessellate(body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let mut out = Vec::new();
    for (t, f) in m.triangles.iter().zip(&m.face_of) {
        for &i in t {
            let p = (scx_tess::face_id(*f), m.positions[i as usize]);
            if !out.contains(&p) {
                out.push(p);
            }
        }
    }
    out
}

/// The mesh points of `a` and `b` read at `chord` within the nearest pair's distance and
/// `2 (chord + chord)`.
fn seeds(a: &Brep, b: &Brep, chord: f64) -> Vec<NearSeed> {
    let (ca, cb) = (corners(a, chord), corners(b, chord));
    let mut least = f64::INFINITY;
    for x in &ca {
        for y in &cb {
            least = least.min(x.1.distance(y.1));
        }
    }
    let mut pairs = Vec::new();
    for x in &ca {
        for y in &cb {
            if x.1.distance(y.1) <= least + 4.0 * chord {
                pairs.push(NearSeed { a: *x, b: *y });
            }
        }
    }
    pairs
}

/// The least distance `a` to `b` as `proofs` finds it with `work`, seeded at `chord`: the
/// bracket reached, whole or cut short.
fn gap(a: &Brep, b: &Brep, chord: f64, proofs: Proofs, work: u64) -> BoundaryGap {
    let pairs = seeds(a, b, chord);
    let ids = |b: &Brep| b.faces().map(scx_brep::Face::id).collect::<Vec<_>>();
    let found = faces_nearest(
        a,
        &ids(a),
        b,
        &ids(b),
        &Seeds {
            pairs: &pairs,
            chord: [chord, chord],
        },
        Aim::Width(1e-7),
        proofs,
        &mut Budget::new(work),
        &Stop::new(),
    );
    match found {
        Ok(d) => d.settle_with(|_| {}),
        Err(ContactError::Short { reached, .. }) if proofs == Proofs::Prove => reached,
        Err(e) => panic!("{e}"),
    }
}

/// The least distance `a` to `b` by the sampled arm: its witness points' distance.
fn measured(a: &Brep, b: &Brep, chord: f64) -> f64 {
    let gap = gap(a, b, chord, Proofs::Sample, 1 << 28);
    let w = gap.witness.unwrap();
    w.a.point.distance(w.b.point)
}

/// What the sampled arm answers from `pairs` with `work` units, whole or by its rounds alone:
/// the gap reached, whether it ran to its end, and the units it used.
fn sampled(
    (a, b): (&Brep, &Brep),
    pairs: &[NearSeed],
    chord: f64,
    whole: bool,
    work: u64,
) -> (BoundaryGap, bool, u64) {
    let ids = |b: &Brep| b.faces().map(scx_brep::Face::id).collect::<Vec<_>>();
    let (fa, fb) = (ids(a), ids(b));
    let seeds = Seeds {
        pairs,
        chord: [chord, chord],
    };
    let (mut budget, stop) = (Budget::new(work), Stop::new());
    let proofs = Proofs::Sample;
    let found = if whole {
        let aim = Aim::Width(1e-7);
        faces_nearest(a, &fa, b, &fb, &seeds, aim, proofs, &mut budget, &stop)
    } else {
        faces_nearest_by_rounds(a, &fa, b, &fb, &seeds, proofs, &mut budget, &stop)
    };
    match found {
        Ok(d) => (d.settle_with(|_| {}), true, budget.used()),
        Err(ContactError::Short { reached, .. }) => (reached, false, budget.used()),
        Err(e) => panic!("{e}"),
    }
}

/// The distance of the witness's points, if there is one.
fn between(g: &BoundaryGap) -> Option<f64> {
    g.witness.map(|w| w.a.point.distance(w.b.point))
}

/// `b` with every face written as its exact NURBS form.
fn twin(b: &Brep) -> Brep {
    let t = scx_bodyq::nurbs_twin(b, &[]).unwrap();
    assert!(t.kept.is_empty(), "{:?}", t.kept);
    t.body
}

/// `a` and `b` are `want` apart to 1e-9 of `size`, asked in either order. A gap no wider than the
/// resolution may read as less (a point that far off a face counts as on it).
fn apart(failed: &mut Vec<String>, a: &Brep, b: &Brep, want: f64, size: f64, what: &str) {
    for (x, y, order) in [(a, b, "a to b"), (b, a, "b to a")] {
        let d = measured(x, y, 2e-3 * size);
        let touching = want <= res().zone().mm() && d < want;
        if !(touching || (d - want).abs() <= 1e-9 * size.max(1.0)) {
            failed.push(format!("{what}, {order}: {d} against {want}"));
        }
    }
}

fn none(failed: &[String]) {
    assert!(failed.is_empty(), "{failed:#?}");
}

/// Two parallel rods of radius `r` a gap apart, along z and along a line square to no axis, the
/// second one's facing side turned to every part of the mesh, at three sizes and far from the
/// origin.
#[test]
fn parallel_rods_are_as_far_apart_as_their_sides() {
    let mut failed = Vec::new();
    let sevenths = |p: [f64; 3]| p.map(|x| x / 7.0);
    for (axis, side, up) in [
        ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        (
            sevenths([2.0, 3.0, 6.0]),
            sevenths([3.0, -6.0, 2.0]),
            sevenths([6.0, 2.0, -3.0]),
        ),
    ] {
        for r in [0.05, 5.0, 5000.0] {
            for far in [[0.0; 3], [100.0, -200.0, 50.0].map(|x| x * 20.0 * r)] {
                let rod = cyl(far, axis, r, 4.0 * r);
                for (gap, (c, s)) in GAPS.into_iter().zip([
                    (1.0, 0.0),
                    (0.6, 0.8),
                    (-0.8, 0.6),
                    (0.28, -0.96),
                    (-0.96, -0.28),
                    (0.0, 1.0),
                ]) {
                    let reach = 2.0 * r + gap;
                    let base =
                        [0, 1, 2].map(|i| far[i] + (side[i] * c + up[i] * s) * reach + axis[i] * r);
                    let other = cyl(base, axis, r, 4.0 * r);
                    let what = format!("rods of radius {r}, gap {gap}, along {axis:?} at {far:?}");
                    apart(&mut failed, &rod, &other, gap, 5.0 * r, &what);
                }
            }
        }
    }
    none(&failed);
}

/// A rod lying a gap above a plate, at the pin's three sizes, and one whose far end is raised by
/// 1 in 10 000: the tilted one's lower rim comes nearest, its lowest point the base centre less
/// the radius along the tilted normal.
#[test]
fn a_rod_along_a_plate_is_as_far_as_its_lowest_point() {
    let mut failed = Vec::new();
    let long = (1.0_f64 + 1e-8).sqrt();
    let tilted = [1.0 / long, 0.0, 1e-4 / long];
    for k in [0.01, 1.0, 1000.0] {
        let plate = cuboid([0.0; 3], [60.0, 40.0, 25.0].map(|x| x * k));
        for gap in GAPS {
            let level = [15.0 * k, 20.0 * k, 30.0 * k + gap];
            let rod = cyl(level, [1.0, 0.0, 0.0], 5.0 * k, 30.0 * k);
            let what = format!("a rod {gap} above, {k} times the size");
            apart(&mut failed, &plate, &rod, gap, 60.0 * k, &what);
            let base = [15.0 * k, 20.0 * k, 25.0 * k + gap + 5.0 * k * tilted[0]];
            let rod = cyl(base, tilted, 5.0 * k, 30.0 * k);
            let what = format!("a tilted rod {gap} above, {k} times the size");
            apart(&mut failed, &plate, &rod, gap, 60.0 * k, &what);
        }
    }
    none(&failed);
}

/// A shaft lying to one side in a bore wider than it.
#[test]
fn a_shaft_to_one_side_of_its_bore_is_as_far_as_the_near_wall() {
    let mut failed = Vec::new();
    let z = [0.0, 0.0, 1.0];
    let plate = cuboid([-20.0, -20.0, 0.0], [20.0, 20.0, 10.0]);
    let bored = cut(&plate, &cyl([0.0, 0.0, -1.0], z, 5.2, 12.0));
    for gap in [0.0, 1e-5, 2e-5, 1e-4, 1e-2, 0.1] {
        let off = 0.2 - gap;
        let shaft = cyl([0.6 * off, 0.8 * off, -5.0], z, 5.0, 20.0);
        apart(
            &mut failed,
            &bored,
            &shaft,
            gap,
            40.0,
            &format!("a shaft {gap} from the wall"),
        );
    }
    none(&failed);
}

/// A ball above a plate and beside a rod, and a ring over a plate.
#[test]
fn balls_and_rings_are_as_far_as_their_nearest_point() {
    let mut failed = Vec::new();
    let plate = cuboid([-30.0, -20.0, -10.0], [30.0, 20.0, 0.0]);
    let rod = cyl([0.0; 3], [0.0, 0.0, 1.0], 5.0, 40.0);
    let ball = |c: [f64; 3]| with_cx(|cx| scx_make::sphere(&at(c), mm(7.0), cx).unwrap().body);
    for gap in GAPS {
        let above = ball([3.3, 1.7, 7.0 + gap]);
        apart(
            &mut failed,
            &plate,
            &above,
            gap,
            60.0,
            &format!("a ball {gap} above"),
        );
        let reach = 12.0 + gap;
        let beside = ball([0.6 * reach, 0.8 * reach, 17.3]);
        apart(
            &mut failed,
            &rod,
            &beside,
            gap,
            40.0,
            &format!("a ball {gap} beside a rod"),
        );
        let ring = with_cx(|cx| {
            scx_make::torus(&at([0.0, 0.0, 2.0 + gap]), mm(12.0), mm(2.0), cx)
                .unwrap()
                .body
        });
        apart(
            &mut failed,
            &plate,
            &ring,
            gap,
            60.0,
            &format!("a ring {gap} above"),
        );
    }
    none(&failed);
}

/// Two rods end to end along one line of their sides: their rims come nearest.
#[test]
fn rods_past_each_others_ends_are_as_far_as_their_rims() {
    let mut failed = Vec::new();
    let z = [0.0, 0.0, 1.0];
    let a = cyl([0.0; 3], z, 5.0, 20.0);
    for gap in [0.0, 1e-5, 1e-4, 1e-2] {
        for past in [1e-3, 1e-2, 0.5] {
            let reach = 10.0 + gap;
            let b = cyl([0.6 * reach, 0.8 * reach, 20.0 + past], z, 5.0, 20.0);
            let want = (gap * gap + past * past).sqrt();
            let what = format!("rims {gap} aside and {past} along");
            apart(&mut failed, &a, &b, want, 25.0, &what);
        }
    }
    none(&failed);
}

/// Two rods, and a rod and a plate, sharing a sliver a hair thick: their faces cross, so they
/// are no distance apart.
#[test]
fn bodies_overlapping_by_a_hair_are_no_distance_apart() {
    let mut failed = Vec::new();
    let z = [0.0, 0.0, 1.0];
    let rod = cyl([0.0; 3], z, 5.0, 20.0);
    let plate = cuboid([0.0; 3], [60.0, 40.0, 25.0]);
    for deep in [1e-6, 1e-5, 2e-5] {
        let reach = 10.0 - deep;
        let other = cyl([0.6 * reach, 0.8 * reach, 0.0], z, 5.0, 20.0);
        let what = format!("rods {deep} into each other");
        apart(&mut failed, &rod, &other, 0.0, 20.0, &what);
        let lying = cyl([15.0, 20.0, 30.0 - deep], [1.0, 0.0, 0.0], 5.0, 30.0);
        let what = format!("a rod {deep} into a plate");
        apart(&mut failed, &plate, &lying, 0.0, 60.0, &what);
    }
    none(&failed);
}

/// A tube coped round another with a gap between them: its whole end is that far off the
/// other's side. The cope's rims are splines fitted to the curves the walls meet in, so a pair
/// on one may read nearer by the fit's own error (the pin's test allows 5e-6). The facing search
/// changes nothing here: the answer is the rounds' own on the same input, to the bit.
#[test]
fn a_tube_coped_round_another_stands_off_by_its_gap() {
    let mut failed = Vec::new();
    let (x, y) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let tube = |base: [f64; 3], axis: [f64; 3], outer: f64, long: f64| {
        let before = [0, 1, 2].map(|i| base[i] - axis[i]);
        cut(
            &cyl(base, axis, outer, long),
            &cyl(before, axis, outer - 3.0, long + 2.0),
        )
    };
    let across = tube([-200.0, 0.0, 0.0], x, 20.0, 400.0);
    for outer in [20.0, 12.0] {
        let into = tube([0.0; 3], y, outer, 100.0);
        for gap in [2.0, 0.01] {
            let coped = cut(&into, &cyl([-100.0, 0.0, 0.0], x, 20.0 + gap, 200.0));
            for (a, b, order) in [(&across, &coped, "a to b"), (&coped, &across, "b to a")] {
                let d = measured(a, b, 0.1);
                if (d - gap).abs() >= 5e-6 {
                    failed.push(format!("radius {outer} coped {gap} off, {order}: {d}"));
                }
                let pairs = seeds(a, b, 0.1);
                let (rounds, ..) = sampled((a, b), &pairs, 0.1, false, 1 << 28);
                let rounds = between(&rounds).unwrap();
                if d.to_bits() != rounds.to_bits() {
                    failed.push(format!(
                        "radius {outer} coped {gap} off, {order}: {d}, by the rounds {rounds}"
                    ));
                }
            }
        }
    }
    none(&failed);
}

/// One pair of bodies of each class above, `gap` apart, with its size.
fn classes(gap: f64) -> Vec<(&'static str, Brep, Brep, f64)> {
    let z = [0.0, 0.0, 1.0];
    let plate = cuboid([0.0; 3], [60.0, 40.0, 25.0]);
    let bored = cut(
        &cuboid([-20.0, -20.0, 0.0], [20.0, 20.0, 10.0]),
        &cyl([0.0, 0.0, -1.0], z, 5.2, 12.0),
    );
    let ball = |c: [f64; 3]| with_cx(|cx| scx_make::sphere(&at(c), mm(7.0), cx).unwrap().body);
    let ring = with_cx(|cx| {
        scx_make::torus(&at([30.0, 20.0, 27.0 + gap]), mm(12.0), mm(2.0), cx)
            .unwrap()
            .body
    });
    let rod = cyl([0.0; 3], z, 5.0, 20.0);
    let (beside, off) = (10.0 + gap, 0.2 - gap);
    vec![
        (
            "rod beside rod",
            rod.clone(),
            cyl([0.6 * beside, 0.8 * beside, 5.0], z, 5.0, 20.0),
            25.0,
        ),
        (
            "rod on plate",
            plate.clone(),
            cyl([15.0, 20.0, 30.0 + gap], [1.0, 0.0, 0.0], 5.0, 30.0),
            60.0,
        ),
        (
            "shaft in bore",
            bored,
            cyl([0.6 * off, 0.8 * off, -5.0], z, 5.0, 20.0),
            40.0,
        ),
        (
            "ball on plate",
            plate.clone(),
            ball([23.3, 17.7, 32.0 + gap]),
            60.0,
        ),
        (
            "ball beside rod",
            rod,
            ball([0.6 * (12.0 + gap), 0.8 * (12.0 + gap), 11.3]),
            20.0,
        ),
        ("ring on plate", plate, ring, 60.0),
    ]
}

/// The same bodies with the faces of one, the other or both written as NURBS surfaces. No kind
/// is recognised, so a pair is right where the other feature's stored axis, centre or plane, or
/// a circular rim's centre, leads to it. The rest (row PF6726) has only the projection rounds,
/// which read too far: up to 0.0088 for a ball touching a plate. They read what the rounds do,
/// and never less than the truth.
#[test]
fn bodies_written_as_nurbs_are_never_read_further_than_by_the_rounds() {
    let mut failed = Vec::new();
    for gap in [0.0, 1e-5, 1e-2] {
        for (what, a, b, size) in classes(gap) {
            let (na, nb) = (twin(&a), twin(&b));
            for (x, y, which) in [(&na, &b, "first"), (&a, &nb, "second"), (&na, &nb, "both")] {
                let chord = 2e-3 * size;
                let pairs = seeds(x, y, chord);
                let read = |whole| {
                    let (g, ..) = sampled((x, y), &pairs, chord, whole, 1 << 28);
                    between(&g).unwrap()
                };
                let (d, rounds) = (read(true), read(false));
                // A shaft's own axis is not where its bore's leads: the nearest wall of the
                // shaft to the bore's axis is the far one.
                let open = match which {
                    "both" => !what.starts_with("rod "),
                    "second" => what == "shaft in bore",
                    _ => false,
                };
                let slack = 1e-9 * size;
                let right = (d - gap).abs() <= slack;
                if d > rounds || d < gap - slack || !(right || open) {
                    failed.push(format!(
                        "{what} {gap}, the {which} as NURBS: {d}, by the rounds {rounds}"
                    ));
                }
            }
        }
    }
    none(&failed);
}

/// The face of `body` whose surface passes `is`.
fn face_with(body: &Brep, is: impl Fn(&Surface) -> bool) -> FaceId {
    body.faces().find(|f| is(f.surface())).unwrap().id()
}

/// A budget that ends in the facing search still answers with the pair the rounds had settled,
/// and rounds that end in a contact spend nothing on facing.
#[test]
fn a_settled_pair_is_kept_before_facing_is_paid_for() {
    let plate = cuboid([0.0; 3], [60.0, 40.0, 25.0]);
    let top = face_with(
        &plate,
        |s| matches!(s, Surface::Plane(p) if p.frame().z().as_vec().z.abs() > 0.5 && p.frame().origin().z > 20.0),
    );
    let ball = |z: f64| {
        with_cx(|cx| {
            scx_make::sphere(&at([30.0, 20.0, z]), mm(7.0), cx)
                .unwrap()
                .body
        })
    };
    let round = |b: &Brep| face_with(b, |s| matches!(s, Surface::Sphere(_)));
    // One seed, 3 aside of the ball's lowest point, 0.01 above the plate.
    let above = ball(32.01);
    let seed = [NearSeed {
        a: (top, Point3::new(33.0, 20.0, 25.0)),
        b: (
            round(&above),
            Point3::new(33.0, 20.0, 32.01 - 40.0_f64.sqrt()),
        ),
    }];
    let run = |whole, work| sampled((&plate, &above), &seed, 0.01, whole, work);
    let (_, whole, rounds_work) = run(false, 1 << 28);
    assert!(whole);
    let (full, whole, work) = run(true, 1 << 28);
    assert!(whole && work > rounds_work, "{work} against {rounds_work}");
    assert!((between(&full).unwrap() - 0.01).abs() < 1e-9, "{full:?}");
    // The rounds have one pair to settle here, so all they spend comes before facing.
    let (settled, ..) = run(false, rounds_work);
    for short in rounds_work..work {
        let (g, whole, _) = run(true, short);
        assert!(!whole, "{short} of {work}");
        let (d, rounds) = (between(&g).unwrap(), between(&settled).unwrap());
        assert!(
            (0.01 - 1e-9..=rounds).contains(&d),
            "{d}, by the rounds {rounds}"
        );
    }
    // A ball through the plate's top, seeded on the circle they cross in.
    let through = ball(27.0);
    let p = Point3::new(30.0 + 45.0_f64.sqrt(), 20.0, 25.0);
    let seed = [NearSeed {
        a: (top, p),
        b: (round(&through), p),
    }];
    let run = |whole| sampled((&plate, &through), &seed, 0.01, whole, 1 << 28);
    let ((g, _, work), (_, _, rounds_work)) = (run(true), run(false));
    assert!(between(&g).unwrap() < 1e-10, "{g:?}");
    assert_eq!(work, rounds_work);
}

/// The certified arm on the same bodies: its bracket holds the distance, closed or cut short by
/// its budget.
#[test]
fn the_certified_bracket_holds_the_same_distances() {
    let mut failed = Vec::new();
    for want in [0.0, 1e-5, 1e-2] {
        for (what, a, b, size) in classes(want) {
            let g = gap(&a, &b, 2e-3 * size, Proofs::Prove, 1 << 18).gap;
            let slack = 1e-9 * size;
            if g.lower() > want + slack || g.upper() < want - slack {
                failed.push(format!("{what}: {g:?} against {want}"));
            }
            println!("prove {what} {want}: [{}, {}]", g.lower(), g.upper());
        }
    }
    none(&failed);
}
