// Written for solidcorex. Apache-2.0.
//! SolidCraft's tests of its blend entry points (row `PF3018`, batch B4; SolidCraft
//! `crates/kernel-solidcore/src/blend_smlib.rs` at 3ca17ff6e4), restated on scx's blend.
//! SolidCraft's `KernelError` texts are scx's named refusals and their fields; its record and
//! SMLib checks are the [`Full`](scx_check::Scope::Full) check, and its saved body the scx
//! record. Not ported: `a_pick_at_a_vertex_takes_the_nearest_edge_by_its_midpoint` (the
//! adapter's tie-break among the edges through a picked vertex), and
//! `smlib_edges_for_blend_maps_identity_permuted_pieces_and_missing` (SMLib's edge order).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_PI_4;

use crate::sc::b4::base::{
    block, chain, chamfer, chamfer_ask, cut, cylinder, edge_at, extrude_on, faces, full_clean, p3,
    plane_xy, polygon, round_ask, union, vol,
};
use crate::sc::b4::{
    Side, blended, chamfer_sides, fillet_turn, law_ask, moved, named_fit, open, outside, pick,
    removed_by_balls, reversed, saved, spline_prism,
};
use scx_blend::{InsertError, TurnChoice};
use scx_brep::{Brep, Origin};
use scx_num::vector3d::{Point3, Vec3};

const QUARTER: f64 = 1.0 - FRAC_PI_4;

fn cube() -> Brep {
    block([0.0; 3], [20.0; 3])
}

/// Within 5e-6 of `want` (SolidCraft's `near`).
fn near(got: f64, want: f64) -> bool {
    (got - want).abs() <= 5e-6 * want.abs()
}

/// SolidCraft's `fillet(.., FilletTurn::Mitre)`.
fn fillet(b: &Brep, picks: &[Point3], r: f64) -> Result<Brep, InsertError> {
    fillet_turn(b, picks, r, TurnChoice::Mitre)
}

/// SolidCraft `blend_smlib.rs::a_round_loses_its_corner_and_its_face_comes_from_the_edge`.
#[test]
fn a_round_loses_its_corner_and_its_face_comes_from_the_edge() {
    let b = cube();
    let at = p3(10.0, 20.0, 20.0);
    let e = edge_at(&b, at);
    let m = blended(&b, &[round_ask(vec![e], 2.0)]).unwrap();
    let r = &m.done.body;
    assert!(near(vol(r), 8000.0 - QUARTER * 4.0 * 20.0), "{}", vol(r));
    assert_eq!(faces(r), 7);
    let from_edges: Vec<_> = m
        .done
        .changes
        .faces
        .created
        .iter()
        .filter(|(_, o)| o.as_slice().iter().any(|o| matches!(o, Origin::Edge(_))))
        .collect();
    assert_eq!(from_edges.len(), 1);
    assert_eq!(from_edges[0].1.as_slice(), [Origin::Edge(e)]);
}

/// SolidCraft `crates/smlib/src/core/blend_tests.rs::the_body_stays_as_it_was`: a 30 x 20 x 10
/// block whose top front edge is rounded 2 is never changed by it (its faces, edges, vertices
/// and volume), while the round is there in the result. Under a name of its own: scx-boolean's
/// tests of `split` and `split_faces` have SolidCraft's.
#[test]
fn a_blended_body_stays_as_it_was() {
    let b = block([0.0; 3], [30.0, 20.0, 10.0]);
    let before = b.clone();
    let e = edge_at(&b, p3(15.0, 0.0, 10.0));
    let r = blended(&b, &[round_ask(vec![e], 2.0)]).unwrap().done.body;
    let taken = QUARTER * 4.0 * 30.0;
    assert!(
        (vol(&r) - (6000.0 - taken)).abs() < 1e-9 * 6000.0,
        "{}",
        vol(&r)
    );
    let counts = |b: &Brep| (b.faces().count(), b.edges().count(), b.vertices().count());
    assert_eq!(counts(&b), (6, 12, 8));
    assert!((vol(&b) - 6000.0).abs() < 1e-12 * 6000.0, "{}", vol(&b));
    let record = |b: &Brep| scx_record::encode(b).unwrap();
    assert!(record(&b) == record(&before), "its record");
}

/// SolidCraft `blend_smlib.rs::a_pick_where_a_bosss_seam_meets_its_base_takes_the_base_circle`:
/// a boss joined onto a block; a pick anywhere on its base circle, where its side's seam
/// starts among them, takes the circle (an edge lying in z = 20).
#[test]
fn a_pick_where_a_bosss_seam_meets_its_base_takes_the_base_circle() {
    let b = union(
        &block([0.0; 3], [40.0, 30.0, 20.0]),
        &cylinder([15.0, 15.0, 20.0], [0.0, 0.0, 1.0], 8.0, 10.0),
    );
    full_clean(&b, "boss");
    let in_plane = |e: scx_brep::EdgeId| {
        let edge = b.edge(e).unwrap();
        let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
            return false;
        };
        (0..=8).all(|i| {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 8.0;
            (curve.point(t).z - 20.0).abs() < 1e-9
        })
    };
    for k in 0..16 {
        let a = f64::from(k) * FRAC_PI_4 / 2.0;
        let q = p3(
            15.0 + 8.0 * scx_num::fmath::cos(a),
            15.0 + 8.0 * scx_num::fmath::sin(a),
            20.0,
        );
        let e = pick(&b, q, 1e-3).unwrap_or_else(|| panic!("nothing picked at {q:?}"));
        assert!(in_plane(e), "the pick at {a} took {e:?}");
    }
}

/// The 60 x 30 x 10 block with its uprights rounded R2.5 and its top loop: the four straight
/// edges and the four quarter circles.
fn rounded_block() -> (Brep, [Point3; 8]) {
    let block = block([0.0; 3], [60.0, 30.0, 10.0]);
    let uprights = [
        p3(0.0, 0.0, 5.0),
        p3(60.0, 0.0, 5.0),
        p3(60.0, 30.0, 5.0),
        p3(0.0, 30.0, 5.0),
    ];
    let rounded = fillet(&block, &uprights, 2.5).unwrap();
    let c = 2.5 - 2.5 * core::f64::consts::FRAC_1_SQRT_2;
    let top = [
        p3(30.0, 0.0, 10.0),
        p3(60.0, 15.0, 10.0),
        p3(30.0, 30.0, 10.0),
        p3(0.0, 15.0, 10.0),
        p3(c, c, 10.0),
        p3(60.0 - c, c, 10.0),
        p3(60.0 - c, 30.0 - c, 10.0),
        p3(c, 30.0 - c, 10.0),
    ];
    (rounded, top)
}

/// SolidCraft `blend_smlib.rs::a_chamfer_past_the_rounded_corners_builds_and_one_taller_than_the_block_is_refused_in_its_own_words`
/// (#12128, #12127, row `PF3899`): a 2 mm chamfer of the top loop of a block whose uprights are
/// rounded R2.5 builds; 3 mm, past the rounds' radius, builds too (a sharp inner corner, a cone
/// at each round), 18 faces, at the closed form: the 60 x 30 x 10 block less 10 r^2 (1 - pi/4)
/// at each round, less `L d^2/2 + (2/3) pi r^2 d - (4/3) d (d - r)(d - 2r)` with L = 160, the
/// four straight runs: at d = 3, `17026 + 50 pi`. 12 mm, more than the block's 10 mm sides, is
/// too large, naming a distance below it that builds.
#[test]
fn a_chamfer_past_the_rounded_corners_builds_and_one_taller_than_the_block_is_refused() {
    let (rounded, top) = rounded_block();
    let ok = chamfer(&rounded, &top, 2.0).unwrap();
    full_clean(&ok, "2 mm chamfer");
    let past = chamfer(&rounded, &top, 3.0).unwrap();
    full_clean(&past, "3 mm chamfer");
    assert_eq!(faces(&past), 18);
    let want = 17026.0 + 50.0 * core::f64::consts::PI;
    let got = vol(&past);
    assert!((got - want).abs() <= 1e-9 * want, "3 mm: {got} vs {want}");
    // Too large, naming a distance below it that builds, as the pin does (row `PF4290`, the
    // pin's `refuse_irregular_balls`): the corner rounds' radius 2.5, the chamfer's offset not
    // fitting the round it runs along (`TooTight`). 9.99 builds as well, on both kernels
    // (docs/12 `chamfer-past-wall-names-round-radius`, row `PF4341`).
    let e = chamfer(&rounded, &top, 12.0).unwrap_err();
    assert!(
        matches!(
            e,
            InsertError::Plan(scx_blend::PlanError::Trace {
                cause: scx_blend::TraceError::TooTight { .. },
                ..
            })
        ),
        "{e:?}"
    );
    let fits = named_fit(&e).unwrap_or_else(|| panic!("{e:?}"));
    assert!((fits - 2.5).abs() <= 1e-9, "{fits}");
    let at = chamfer(&rounded, &top, fits).unwrap_or_else(|e| panic!("{fits}: {e:?}"));
    full_clean(&at, "at the fit");
}

/// The 50 mm base with a 35 mm boss `offset` off its centre.
fn on_base(offset: f64) -> Brep {
    union(
        &cylinder([0.0; 3], [0.0, 0.0, 1.0], 25.0, 15.0),
        &cylinder([0.0, -offset, 15.0], [0.0, 0.0, 1.0], 17.5, 25.0),
    )
}

/// SolidCraft `blend_smlib.rs::a_round_beside_a_face_that_narrows_to_a_point_builds_trimmed_by_the_rim`
/// (#16404; refused at any radius until the pin's #33487, tangency-labs/solidcore#3466, row
/// PF4852): the boss's base circle touches the base's rim at (0, -25, 15), where the top face
/// between them narrows to a point. The round keeps its radius and the base's cylindrical
/// wall, continued up past the rim, trims it, so it dies out at the touch, as with the boss
/// 1 mm clear of the rim ([`a_round_beside_a_boss_1_mm_clear_of_the_rim_is_cut_by_the_disc_wall`]):
/// Full clean, the slice-integrated volume of the round clipped to the disc (to SolidCraft's
/// 1e-3), the air just past the rim over the round outside.
#[test]
fn a_round_beside_a_face_that_narrows_to_a_point_builds_trimmed_by_the_rim() {
    for (offset, radius) in [(7.5, 2.0), (7.5, 0.5)] {
        let part = on_base(offset);
        let at = format!("offset {offset} r{radius}");
        let built = fillet(&part, &[p3(17.5, -offset, 15.0)], radius)
            .unwrap_or_else(|e| panic!("{at}: {e:?}"));
        full_clean(&built, &at);
        let added = vol(&built) - vol(&part);
        let want = clipped_round_added(25.0, 17.5, offset, radius);
        assert!((added - want).abs() < 1e-3, "{at}: added {added} vs {want}");
        assert!(
            outside(&built, p3(0.0, -25.05, 15.0 + 0.5 * radius)),
            "{at}"
        );
    }
}

/// The added volume of a concave round of radius `r` about a boss of `r_boss` standing
/// `offset` off the centre of a disc of `r_disc`, clipped to the disc's wall continued up:
/// Simpson's rule over the quarter turn of the section, each slice the boss's circle grown by
/// the round's width there, met with the disc (SolidCraft's slice-integrated volume, #31695).
fn clipped_round_added(r_disc: f64, r_boss: f64, offset: f64, r: f64) -> f64 {
    use core::f64::consts::{FRAC_PI_2, PI};
    use scx_num::fmath::{acos, cos};
    let lens = |r1: f64, r2: f64, d: f64| -> f64 {
        if d >= r1 + r2 {
            return 0.0;
        }
        if d <= (r1 - r2).abs() {
            let small = r1.min(r2);
            return PI * small * small;
        }
        let a1 = acos(((d * d + r1 * r1 - r2 * r2) / (2.0 * d * r1)).clamp(-1.0, 1.0));
        let a2 = acos(((d * d + r2 * r2 - r1 * r1) / (2.0 * d * r2)).clamp(-1.0, 1.0));
        let t = ((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2))
            .max(0.0)
            .sqrt();
        r1 * r1 * a1 + r2 * r2 * a2 - 0.5 * t
    };
    let boss = PI * r_boss * r_boss;
    let n = 128_u32;
    let dth = FRAC_PI_2 / f64::from(n);
    let mut sum = 0.0;
    for i in 0..=n {
        let th = f64::from(i) * dth;
        let w = r * (1.0 - cos(th));
        let extra = lens(r_disc, r_boss + w, offset) - boss;
        let wt = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        sum += wt * extra * r * cos(th);
    }
    sum * dth / 3.0
}

/// The second half of SolidCraft
/// `blend_smlib.rs::a_round_beside_a_face_that_narrows_to_a_point_is_refused_naming_it`, as
/// the pin answers it since #31695 (row PF3042): with the boss 1 mm clear of the rim, R2
/// runs out over the rim and is cut by the disc's wall continued up. It builds Full clean,
/// adds the slice-integrated volume of the round clipped to the disc, and leaves the air
/// just past the rim outside.
#[test]
fn a_round_beside_a_boss_1_mm_clear_of_the_rim_is_cut_by_the_disc_wall() {
    let clear = on_base(6.5);
    let built = fillet(&clear, &[p3(17.5, -6.5, 15.0)], 2.0).unwrap();
    full_clean(&built, "clear boss R2");
    let added = vol(&built) - vol(&clear);
    let want = clipped_round_added(25.0, 17.5, 6.5, 2.0);
    assert!((added - want).abs() < 1e-3, "added {added} vs {want}");
    assert!(outside(&built, p3(0.0, -25.05, 16.0)));
}

/// SolidCraft `blend_smlib.rs::a_distance_angle_refusal_names_the_limiting_face_and_first_distance`:
/// a 30 x 0.6 x 10 fin's two top edges chamfered 1 along the top at 80°, or 1 and tan 80°:
/// too large, limited by the top face; at the angle the distance that fits is 0.3, the
/// top's half width (the pin names 0.29 to 0.3).
#[test]
fn a_distance_angle_refusal_names_the_limiting_face_and_first_distance() {
    let body = block([0.0; 3], [30.0, 0.6, 10.0]);
    let picks = [p3(15.0, 0.0, 10.0), p3(15.0, 0.6, 10.0)];
    let angle = 80.0_f64.to_radians();
    for second in [
        Side::Angle(angle),
        Side::Distance(scx_num::fmath::tan(angle)),
    ] {
        let e = chamfer_sides(&body, &picks, 1.0, second, false).unwrap_err();
        let InsertError::TooLarge { fits, site, .. } = e else {
            panic!("{second:?}: {e:?}")
        };
        let site = site.unwrap_or_else(|| panic!("{second:?}: no site named"));
        let n = scx_bodyq::face_normal_at(
            &body,
            site.face,
            p3(15.0, 0.3, 10.0),
            &mut scx_num::budget::Budget::unlimited(),
            &scx_num::budget::Stop::new(),
        )
        .unwrap();
        assert!(n.is_some_and(|n| n.z > 0.99), "{second:?}: {site:?}");
        if let Side::Angle(_) = second {
            assert!(fits > 0.29 && fits <= 0.3 + 1e-9, "fits {fits}");
        }
    }
}

/// SolidCraft `blend_smlib.rs::each_edge_takes_its_own_size`.
#[test]
fn each_edge_takes_its_own_size() {
    let b = cube();
    let (e0, e1) = (
        edge_at(&b, p3(10.0, 20.0, 20.0)),
        edge_at(&b, p3(10.0, 0.0, 20.0)),
    );
    let r = blended(&b, &[round_ask(vec![e0], 2.0), round_ask(vec![e1], 3.0)]).unwrap();
    assert!(
        near(vol(&r.done.body), 8000.0 - QUARTER * 13.0 * 20.0),
        "{}",
        vol(&r.done.body)
    );
    let c = blended(
        &b,
        &[chamfer_ask(vec![e0], 2.0), chamfer_ask(vec![e1], 3.0)],
    )
    .unwrap();
    assert!(
        near(vol(&c.done.body), 8000.0 - 0.5 * 13.0 * 20.0),
        "{}",
        vol(&c.done.body)
    );
    let single = c
        .done
        .changes
        .faces
        .created
        .iter()
        .filter(|(_, o)| matches!(o.as_slice(), [Origin::Edge(_)]))
        .count();
    assert_eq!(single, 2);
}

/// SolidCraft `blend_smlib.rs::a_linear_radius_runs_from_the_start_end`: 3 at x = 0 to 1 at
/// x = 20 on the cube's edge y = 20, z = 20: the balls' union, a cone, takes 18.5377834 (the
/// balls' quadrature, [`removed_by_balls`]), from either end given as the start with the law
/// reversed.
#[test]
fn a_linear_radius_runs_from_the_start_end() {
    let b = cube();
    let at = p3(10.0, 20.0, 20.0);
    let (knots, radii) = (vec![0.0, 0.0, 1.0, 1.0], vec![3.0, 1.0]);
    let truth = removed_by_balls(20.0, &|u| 3.0 - 2.0 * u, &open, &[]);
    assert!((truth - 18.537_783_4).abs() < 1e-5, "{truth}");
    let ask = law_ask(&b, at, p3(0.0, 20.0, 20.0), 1, &knots, &radii).unwrap();
    let r = blended(&b, &[ask]).unwrap().done.body;
    full_clean(&r, "linear law");
    assert!((vol(&r) - (8000.0 - truth)).abs() < 0.01, "{}", vol(&r));
    let (bk, br) = reversed(&knots, &radii);
    let ask = law_ask(&b, at, p3(20.0, 20.0, 20.0), 1, &bk, &br).unwrap();
    let back = blended(&b, &[ask]).unwrap().done.body;
    assert!((vol(&back) - vol(&r)).abs() < 1e-6 * 8000.0);
}

/// SolidCraft `blend_smlib.rs::a_chamfer_takes_its_two_setbacks`: 5 back along the top and 2
/// down the side of the cube's edge y = 20, z = 20 (2 along the top and 5 down flipped): a
/// 5 x 2 / 2 triangle along the 20 mm edge, its face from the edge; 5 at 45° takes 12.5 x 20.
#[test]
fn a_chamfer_takes_its_two_setbacks() {
    let b = cube();
    let at = p3(10.0, 20.0, 20.0);
    for flip in [false, true] {
        let r = chamfer_sides(&b, &[at], 5.0, Side::Distance(2.0), flip).unwrap();
        assert!(near(vol(&r), 8000.0 - 100.0), "{}", vol(&r));
        let top = if flip { 18.0 } else { 15.0 };
        assert!(
            r.edges().any(|e| {
                let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                [interval.min(), interval.max()].iter().all(|&t| {
                    let q = curve.point(t);
                    (q.y - top).abs() < 1e-6 && (q.z - 20.0).abs() < 1e-6
                })
            }),
            "flip {flip}"
        );
    }
    let r = chamfer_sides(&b, &[at], 5.0, Side::Angle(45f64.to_radians()), false).unwrap();
    assert!(near(vol(&r), 8000.0 - 12.5 * 20.0), "{}", vol(&r));
}

/// SolidCraft `blend_smlib.rs::an_smlib_blend_keeps_its_record_valid`: a 2 mm chamfer of a
/// cylinder's top rim is clean, and so is it read back from its record and moved.
#[test]
fn an_smlib_blend_keeps_its_record_valid() {
    let c = cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0, 20.0);
    let r = chamfer(&c, &[p3(10.0, 0.0, 20.0)], 2.0).unwrap();
    full_clean(&r, "chamfered rim");
    let back = saved(&r);
    full_clean(&back, "read back");
    full_clean(&moved(&back, Vec3::new(5.0, 0.0, 0.0)), "moved");
}

/// SolidCraft `blend_smlib.rs::a_round_a_hair_larger_than_the_chamfer_beside_it_is_built`
/// (#18204): a round beside a 0.8 mm chamfer on the neighbouring top edge, its radius 1.3e-5
/// to 3e-5 over the chamfer's size, is built clean with 8 faces.
#[test]
fn a_round_a_hair_larger_than_the_chamfer_beside_it_is_built() {
    let b = block([0.0, -4.15, 0.0], [33.0, 4.15, 9.7]);
    let c = chamfer(&b, &[p3(33.0, 0.0, 9.7)], 0.8).unwrap();
    for g in [1.3e-5, 1.5e-5, 1.8e-5, 2.0e-5, 2.5e-5, 3.0e-5] {
        let r =
            fillet(&c, &[p3(16.5, 4.15, 9.7)], 0.8 + g).unwrap_or_else(|e| panic!("g {g}: {e:?}"));
        assert_eq!(faces(&r), 8, "g {g}");
        full_clean(&r, "hair larger");
    }
}

/// SolidCraft `blend_smlib.rs::options_smlib_cannot_build_are_refused`: a radius law down to
/// zero inside the edge, a radius that is no number, and nothing asked, are refused. (The
/// adapter's own `unsupported` text and its pick of a point that is no number have no scx
/// counterpart.)
#[test]
fn options_smlib_cannot_build_are_refused() {
    let b = cube();
    let at = p3(10.0, 20.0, 20.0);
    let pinch = law_ask(
        &b,
        at,
        p3(0.0, 20.0, 20.0),
        1,
        &[0.0, 0.0, 0.5, 1.0, 1.0],
        &[4.0, 0.0, 4.0],
    );
    assert!(pinch.is_err() || blended(&b, &[pinch.unwrap()]).is_err());
    assert!(fillet(&b, &[at], f64::NAN).is_err());
    assert!(blended(&b, &[round_ask(vec![], 1.0)]).is_err());
}

/// SolidCraft `blend_smlib.rs::a_convex_and_a_concave_round_at_a_vertex_of_four_edges_are_refused_saying_why`:
/// the slab [0, 10] x [-10, 10] x [-10, 0] with the riser [-5, 10] x [0, 10] x [0, 10] on it,
/// rounded along the slab's convex top edge on its wall x = 0 and the concave edge under the
/// riser's front y = 0: each alone builds; together they are refused naming the vertex of
/// four edges (#10876).
#[test]
fn a_convex_and_a_concave_round_at_a_vertex_of_four_edges_are_refused_saying_why() {
    let b = union(
        &block([0.0, -10.0, -10.0], [10.0, 10.0, 0.0]),
        &block([-5.0, 0.0, 0.0], [10.0, 10.0, 10.0]),
    );
    let picks = [p3(0.0, -5.0, 0.0), p3(5.0, 0.0, 0.0)];
    for p in picks {
        let alone = fillet(&b, &[p], 1.0).unwrap();
        assert!(vol(&alone) != vol(&b), "{p:?}");
    }
    let e = fillet(&b, &picks, 1.0).unwrap_err();
    assert_eq!(e.name(), "blend_mixed_of_four_edges", "{e:?}");
}

const SEED: Point3 = Point3::new(1.5, 1.5, 50.0);

/// SolidCraft's bar, 3√2 chamfered at its corner, `len` long.
fn bar(len: f64) -> Brep {
    extrude_on(
        &plane_xy(),
        polygon(&[
            [-24.0, 40.0],
            [0.0, 3.0],
            [3.0, 0.0],
            [45.0, 0.0],
            [45.0, 40.0],
        ]),
        vec![],
        0.0,
        len,
    )
}

/// SolidCraft's boss under the bar's flat, its top at `y_top`, its wall square or bevelled 45°.
fn boss(y_top: f64, bevel45: bool, len: f64) -> Brep {
    let h = 1.5;
    let x0 = if bevel45 { 3.0 + h } else { 3.0 };
    extrude_on(
        &plane_xy(),
        polygon(&[
            [3.0, y_top],
            [x0, y_top - h],
            [11.6, y_top - h],
            [11.6, y_top],
        ]),
        vec![],
        0.0,
        len,
    )
}

/// The 50 long bar and the boss bevelled 45°, 5e-7 under the flat.
fn bevel() -> Brep {
    union(&bar(50.0), &boss(-5e-7, true, 50.0))
}

/// SolidCraft `blend_smlib.rs::oblique_chamfer_end_fillet_after_joined_boss_succeeds`: a bar
/// whose corner is chamfered 3√2 at 45°, a rectangular boss joined under its flat; the
/// chamfer's end edge rounded R1 removes `3√2 (1 - π/4) + (61/13 - 1)(5/6 - π/4)` (the boss's
/// wall square to the flat); both ends of the 300 long bar twice that; with the boss bevelled
/// 45° and 5e-7 under the flat, the edge builds clean and removes material (its tangent chain:
/// [`oblique_chamfer_end_fillet_tangent_chain_after_bevelled_boss`]).
#[test]
fn oblique_chamfer_end_fillet_after_joined_boss_succeeds() {
    let one_end = 3.0 * 2.0_f64.sqrt() * QUARTER + (48.0 / 13.0) * (5.0 / 6.0 - FRAC_PI_4);

    let joined_50 = union(&bar(50.0), &boss(0.0, false, 50.0));
    let r50 = fillet(&joined_50, &[p3(1.5, 1.5, 50.0)], 1.0).unwrap();
    full_clean(&r50, "len 50");
    let want = 2252.4 * 50.0 - one_end;
    assert!((vol(&r50) - want).abs() < 1e-3, "{} vs {want}", vol(&r50));

    let joined_300 = union(&bar(300.0), &boss(0.0, false, 300.0));
    let r300 = fillet(&joined_300, &[p3(1.5, 1.5, 300.0), p3(1.5, 1.5, 0.0)], 1.0).unwrap();
    full_clean(&r300, "len 300");
    let want = 2252.4 * 300.0 - 2.0 * one_end;
    assert!((vol(&r300) - want).abs() < 1e-2, "{} vs {want}", vol(&r300));

    let single = fillet(&bevel(), &[SEED], 1.0).unwrap();
    full_clean(&single, "bevel single");
    assert!(vol(&single) < vol(&bevel()));
}

/// The tangent chain of SolidCraft
/// `blend_smlib.rs::oblique_chamfer_end_fillet_after_joined_boss_succeeds`: the boss bevelled
/// 45° and 5e-7 under the flat, so the bevel runs on from the chamfer's end edge in line; the
/// edge's tangent chain runs on down the bevel to (4.5, -1.5) (the pin's two edges; scx joins
/// the chamfer's face and the bevel's, one plane within the resolution, so one edge), and its
/// round builds clean.
#[test]
fn oblique_chamfer_end_fillet_tangent_chain_after_bevelled_boss() {
    let (bevel, seed) = (bevel(), SEED);
    let chained = chain(&bevel, &[seed]);
    let reaches = chained.iter().any(|&e| {
        let scx_brep::EdgeShape::Curve { curve, interval } = bevel.edge(e).unwrap().shape() else {
            return false;
        };
        [interval.min(), interval.max()]
            .iter()
            .any(|&t| (curve.point(t) - p3(4.5, -1.5, 50.0)).length() < 1e-5)
    });
    assert!(reaches, "{chained:?}");
    let all = blended(&bevel, &[round_ask(chained, 1.0)])
        .unwrap()
        .done
        .body;
    full_clean(&all, "bevel chain");
    assert!(vol(&all) < vol(&bevel));
}

/// SolidCraft `blend_smlib.rs::a_pocket_edge_clipped_by_symmetric_through_bores_chamfers_both_sides`:
/// a plate's bottom pocket whose side edges x = ±60 are clipped by through bores; a 0.5 mm
/// chamfer of either edge ends on the bore's wall and is clean, the two remove the same (the
/// part is symmetric), both together twice that (row `PF3043`). Each takes the wedge
/// `0 <= u <= 0.5 - z` (`u` into the wall) from `y = 20` to the bore's near wall
/// `y = -18 + sqrt(100 - (8 - u)^2)`: with `w = 8 - u`, `int (w - 7.5)(38 - sqrt(100 - w^2))`
/// over `[7.5, 8]`, the pin's 3.973354857.
#[test]
fn a_pocket_edge_clipped_by_symmetric_through_bores_chamfers_both_sides() {
    let plate = block([-100.0, -40.0, 0.0], [100.0, 40.0, 12.0]);
    let body = cut(&plate, &block([-60.0, -20.0, -1.0], [60.0, 20.0, 4.0]));
    let body = cut(
        &body,
        &cylinder([-68.0, -18.0, -1.0], [0.0, 0.0, 1.0], 10.0, 14.0),
    );
    let body = cut(
        &body,
        &cylinder([68.0, -18.0, -1.0], [0.0, 0.0, 1.0], 10.0, 14.0),
    );
    let before = vol(&body);
    let (neg_pick, pos_pick) = (p3(-60.0, 4.0, 0.0), p3(60.0, 4.0, 0.0));
    let neg = chamfer(&body, &[neg_pick], 0.5).unwrap();
    let pos = chamfer(&body, &[pos_pick], 0.5).unwrap();
    let both = chamfer(&body, &[neg_pick, pos_pick], 0.5).unwrap();
    for (label, out) in [("neg", &neg), ("pos", &pos), ("both", &both)] {
        full_clean(out, label);
    }
    let (rn, rp, rb) = (before - vol(&neg), before - vol(&pos), before - vol(&both));
    let root = |w: f64| (100.0 - w * w).sqrt();
    let (cube, area) = (
        |w: f64| -scx_num::fmath::powf(100.0 - w * w, 1.5) / 3.0,
        |w: f64| 0.5 * w * root(w) + 50.0 * scx_num::fmath::asin(w / 10.0),
    );
    let want = 38.0 * 0.125 - ((cube(8.0) - cube(7.5)) - 7.5 * (area(8.0) - area(7.5)));
    assert!((rn - want).abs() < 1e-6, "neg {rn} against {want}");
    assert!((rn - rp).abs() < 1e-4, "neg {rn}, pos {rp}");
    assert!(
        (rb - 2.0 * rn).abs() < 1e-3,
        "both {rb}, 2 neg {}",
        2.0 * rn
    );
}

/// SolidCraft `blend_smlib.rs::notched_spline_micro_edge_does_not_fail_with_ambiguous_edge_pick`
/// (#18376): a Ø3.8 notch 2e-5 from a closed spline prism's seam at (30, 0) leaves a ~2e-5 mm
/// edge on the top loop; the long rim's tangent chain takes it, and a round of the chain is
/// built clean or refused by name (scx asks by edge, so no pick can be ambiguous).
#[test]
fn notched_spline_micro_edge_does_not_fail_with_ambiguous_edge_pick() {
    let (base, _) = spline_prism(
        &[
            [30.0, 0.0],
            [22.7, 15.1],
            [0.0, 18.0],
            [-22.7, 15.1],
            [-30.0, 0.0],
            [-19.7, -13.1],
            [0.0, -22.0],
            [19.7, -13.1],
            [30.0, 0.0],
        ],
        0.0,
        25.0,
    );
    let notch = extrude_on(
        &plane_xy(),
        vec![scx_planar::Segment::circle(
            crate::sc::b4::base::p2(30.0, 1.900_02),
            1.9,
            scx_num::frame::Sense::Forward,
        )],
        vec![],
        12.5,
        25.0,
    );
    let notched = cut(&base, &notch);
    let chained = chain(&notched, &[p3(-30.0, 0.0, 25.0)]);
    assert_eq!(
        chained.len(),
        2,
        "the long spline rim and the micro edge: {chained:?}"
    );
    if let Ok(m) = blended(&notched, &[round_ask(chained, 1.0)]) {
        full_clean(&m.done.body, "notched round");
    }
}
