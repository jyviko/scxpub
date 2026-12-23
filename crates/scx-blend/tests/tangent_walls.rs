// Written for solidcorex. Apache-2.0.
//! The joint of two cylinders of one radius rounded and chamfered (row `PF5739`, from the case
//! lab's pin sweep, bucket A of `two_cylinders`): cylinder A, radius 1 and length 6 along x
//! about the origin, united with cylinder B of the same radius from the origin, leaning from
//! x toward z (90: square to A), and ending 2 past A's wall. Their walls are tangent at
//! (0, +-1, 0), where the joint's two branches meet: each branch's round or chamfer runs to
//! zero there (a vanishing end), and the two blends of a vertex meet only at that point.
//!
//! scx refused every one (`blend_via_setback`: the rounds' rails at the vertex were not proved
//! apart, as each rail turns round the cylinders and meets the other again at the other
//! tangent vertex); the span-by-span rails-apart read of row PF5982 builds them. The pin
//! builds each as a valid body.
//!
//! Both kernels fit the blend faces to the approximation tolerance (half the zone, the pin's
//! `approx_tol3d`). The scale the volumes are compared at, in both modes, is the blend faces'
//! area times twice that (the section tolerance), plus an allowance for each volume's own
//! integration: a first-order estimate of what two such fits differ by, not a certified bound
//! on the volume's error.
//!
//! Rounds: the pin's volumes (its body checks valid, `Body::check(All)`; no closed form for a
//! round of a joint whose angle varies along it). Chamfers: scx's chamfer of a chain whose
//! wedge varies holds one ball radius `r = d tan(w/2)` at the wedge `w` its run is read at
//! (90 degrees at lean 90), so its setbacks are `r cot` of the station's half wedge; the pin
//! holds the setback `d` at every station (pin #34846, row `PF5758`), which is the truth
//! under D50 b (a chamfer held a distance `d` from the edge, measured along each face, D59).
//! At lean 90 the joint is the two branches `(+-sin t, cos t, sin t)`, `t` in `[0, pi]`, the
//! angle `psi` between the walls' normals has `cos psi = cos^2 t`, and the speed is
//! `sqrt(1 + cos^2 t)`: the held setback adds `d^2/2 sin psi` a unit length, `(8/3) d^2` in
//! all (over the two branches `d^2 sin t (1 + cos^2 t)`, `t` in `[0, pi]`), and scx's held
//! radius `d^2/2 sin psi tan^2(psi/2)`, which is `d^2/2 sin^3 t` a unit of `t`, `(4/3) d^2` in
//! all. The union itself is `9 pi - 8/3` there: `6 pi` and `3 pi`, less the half of two
//! crossed unit cylinders' common part (`16/3`) that B takes, so the pin's lean 90 volumes are
//! checked against `9 pi - 8/3 + (8/3) d^2` with no blend built.
//! `tangent_cylinder_walls_chamfer_holds_its_setback` asserts the truth and is ignored until
//! PF5758 lands. Until then `tangent_cylinder_walls_chamfer_to_the_tangent_points` is a
//! regression guard, not the truth: it takes any gain from the held radius's to the held
//! setback's at lean 90, and any up to the pin's at lean 60, so it passes before and after.
//!
//! Counts: scx carries one blend face along each whole branch, across B's seam vertex at
//! (1, 0, 1), so 7 faces, 14 edges and 5 vertices where the pin has one face per edge (8, 13,
//! 7): the same shape, represented with fewer faces.
//!
//! The Full check: clean under Sample (what SolidCraft runs). Under Prove it leaves one pair
//! undecided, the two blends at a tangent vertex: both vanish there and are tangent to each
//! other and to both walls, so the certified intersector meets their touch at the vertex and
//! refuses it (`Unresolved`, the vertex within the refused box's size of its middle), and the
//! corner's ball is not proved for a face whose chart is singular there (scx-check `corner`,
//! "A face vanishing at the vertex"; the vanishing run of row PF5286 reads a face against its
//! own supports only, and neither blend supports the other). The pin's check samples and
//! passes it. Under Prove at most that one undecided pair is accepted, and nothing else; none
//! passes too, for when the checker reads it (row `PF6379`, a Prove reading of two faces
//! vanishing at one vertex). The reproducer is each of [`ROUNDS`] under Prove; the pair is the
//! round of the branch through (1, 0, 1), at lean 90, and that of the branch through
//! (-1, 0, 1), and the point left is by the tangent vertex (0, 1, 0).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use crate::sc::b3::{chamfer_ask, cylinder, round_ask, sides_ask, vol};
use scx_blend::{BlendAsk, BlendOptions, InsertError, SetbackWhy};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope, Undecided};
use scx_mass::{RelAccuracy, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_ssi::SsiError;
use scx_surface::Surface;

/// The union of A and B at `lean` degrees, B of A's radius (the case's `rb = RA`).
fn joint(lean: f64) -> Brep {
    joint_cut(lean, Proofs::default())
}

/// [`joint`] with the union taken under `proofs`.
fn joint_cut(lean: f64, proofs: Proofs) -> Brep {
    let (s, c) = (fmath::sin(lean.to_radians()), fmath::cos(lean.to_radians()));
    let a = cylinder([-3.0, 0.0, 0.0], [1.0, 0.0, 0.0], 1.0, 6.0);
    let b = cylinder([0.0, 0.0, 0.0], [c, 0.0, s], 1.0, 1.0 / s + 2.0);
    with_proofs(proofs, |cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The edges between A's wall and B's wall: those whose two faces are different cylinders.
fn joint_edges(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            let wall = |f: &FaceId| {
                matches!(
                    b.face(*f).map(scx_brep::Face::surface),
                    Some(Surface::Cylinder(_))
                )
            };
            matches!(faces.as_slice(), [f, g] if f != g && wall(f) && wall(g))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The rounds of bucket A: lean, radius, and the pin's volume.
const ROUNDS: [(f64, f64, f64); 4] = [
    (90.0, 0.05, 25.609_015_321_504_494),
    (90.0, 0.1, 25.613_043_910_894),
    (60.0, 0.05, 25.683_338_744_311_506),
    (60.0, 0.1, 25.689_889_547_380_524),
];

/// The chamfers of bucket A: lean, distance, and the pin's volume (the held setback's).
const CHAMFERS: [(f64, f64, f64); 4] = [
    (90.0, 0.05, 25.614_333_882_308_138),
    (90.0, 0.1, 25.634_333_882_308_137),
    (60.0, 0.05, 25.689_798_775_546_627),
    (60.0, 0.1, 25.715_779_537_660_158),
];

/// A blended body: its volume and the scale it is compared at (module docs).
struct Blended {
    volume: f64,
    allowance: f64,
}

/// `ask` on the joint at `lean` under `proofs`: built, a solid with no finding under the Full
/// check, nothing undecided under Sample and under Prove at most the two blends' one touch at
/// a tangent vertex (row PF6379, module docs), of scx's counts; its volume, more than the
/// joint's, and allowance (module docs).
fn blended(lean: f64, ask: &BlendAsk, proofs: Proofs, what: &str) -> Blended {
    let body = joint(lean);
    let out = with_proofs(proofs, |cx| {
        scx_blend::blend_with(
            &body,
            core::slice::from_ref(ask),
            &BlendOptions::default(),
            cx,
        )
    })
    .unwrap_or_else(|e| panic!("{what}: {e}"))
    .done
    .body;
    let found = with_proofs(proofs, |cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert!(found.list.is_empty(), "{what}: {found:?}");
    let made = |f: FaceId| body.face(f).is_none();
    let at_vertex = |at: Point3, size: f64| {
        [1.0, -1.0]
            .iter()
            .any(|&y| at.distance(Point3::new(0.0, y, 0.0)) <= size)
    };
    assert!(found.undecided.len() <= 1, "{what}: {:?}", found.undecided);
    for u in &found.undecided {
        let touch = proofs == Proofs::Prove
            && matches!(u, Undecided::SsiRefused { a, b, cause: SsiError::Unresolved { at, size } }
                if a != b && made(*a) && made(*b) && at_vertex(*at, size.mm()));
        assert!(touch, "{what}: {u:?}");
    }
    assert_eq!(found.class, Class::Solid, "{what}");
    let counts = (
        out.faces().count(),
        out.edges().count(),
        out.vertices().count(),
    );
    assert_eq!(counts, (7, 14, 5), "{what}");
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let blend_area: f64 = out
        .faces()
        .filter(|f| body.face(f.id()).is_none())
        .map(|f| {
            face_area(
                f,
                accuracy,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum();
    let volume = vol(&out);
    assert!(volume > vol(&body), "{what}: {volume}");
    // a comparison scale: each side's fit at its approximation tolerance over the blend faces,
    // and each volume's integration to 1e-12
    let fits = blend_area * out.resolution().xsect().mm();
    Blended {
        volume,
        allowance: fits + 2e-12 * volume,
    }
}

/// Each round builds under Sample and Prove, with no finding, at the pin's volume; under Prove
/// the check may leave the one pair of PF6379 undecided ([`blended`]).
#[test]
fn tangent_cylinder_walls_round_to_the_tangent_points() {
    for (lean, r, pin) in ROUNDS {
        let ask = round_ask(joint_edges(&joint(lean)), r);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("lean {lean} round {r} {proofs:?}");
            let b = blended(lean, &ask, proofs, &what);
            assert!(
                (b.volume - pin).abs() <= b.allowance,
                "{what}: {} against the pin's {pin} (allowance {})",
                b.volume,
                b.allowance
            );
        }
    }
}

/// Row `PF7293`: two equal chamfers of the joint's two branches run into each other along B's and
/// A's rulings through each tangent vertex, where they would meet in an edge, a corner that is
/// not built: refused by that name, before any trace, at every lean, however the joint was cut.
/// Each was built up to 65 percent short before (row `PF1992`: one ball radius over the varying
/// wedge; at 0.1 and lean 90 it added 0.013333 where the held distance adds 0.026350).
#[test]
fn two_equal_chamfers_into_a_tangent_end_are_refused_as_meeting_along_a_wall() {
    for lean in [30.0, 45.0, 60.0, 75.0, 90.0, 105.0, 120.0, 135.0, 150.0] {
        for cut in [Proofs::Sample, Proofs::Prove] {
            let body = joint_cut(lean, cut);
            let ask = chamfer_ask(joint_edges(&body), 0.1);
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let what = format!("lean {lean} cut {cut:?} {proofs:?}");
                let got = with_proofs(proofs, |cx| {
                    scx_blend::blend(&body, core::slice::from_ref(&ask), cx)
                });
                let Err(InsertError::ViaSetback {
                    vertex,
                    why: SetbackWhy::ChamfersMeetAlong { face },
                    ..
                }) = got
                else {
                    panic!("{what}: {got:?}");
                };
                let at = body.vertex(vertex).unwrap().point();
                assert!(
                    at.distance(Point3::new(0.0, at.y.signum(), 0.0)) <= 1e-9,
                    "{what}: {at:?}"
                );
                let wall = body.face(face).unwrap().surface();
                assert!(matches!(wall, Surface::Cylinder(_)), "{what}: {wall:?}");
            }
        }
    }
}

/// One branch chamfered alone has no other chamfer to run into: it is not refused by that name
/// (row `PF7293`), and it builds.
#[test]
fn one_chamfer_alone_into_a_tangent_end_builds() {
    let mut failed = Vec::new();
    for lean in [60.0, 90.0] {
        let body = joint(lean);
        for branch in branches(&body) {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let what = format!("lean {lean} branch {branch:?} {proofs:?}");
                let ask = chamfer_ask(branch.clone(), 0.1);
                let got = with_proofs(proofs, |cx| {
                    scx_blend::blend(&body, core::slice::from_ref(&ask), cx)
                });
                match got {
                    Ok(b) => {
                        let out = b.done.body;
                        let check =
                            with_proofs(proofs, |cx| scx_check::check(&out, cx, Scope::Full))
                                .unwrap();
                        eprintln!("CH82 {what}: adds {}", vol(&out) - vol(&body));
                        if check.class != Class::Solid || !check.list.is_empty() {
                            failed.push(format!("{what}: {:?} {:?}", check.class, check.list));
                        }
                    }
                    Err(e) => failed.push(format!("{what}: {e:?}")),
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Two whole crossing cylinders of one radius: four branches leave each tangent vertex. Two that
/// face each other across it end on four different parts of the walls, their feet leaving along
/// different lines: not refused as running into each other (row `PF7293`), and built.
#[test]
fn two_chamfers_that_leave_a_tangent_end_along_different_lines_build() {
    let mut failed = Vec::new();
    let a = cylinder([-3.0, 0.0, 0.0], [1.0, 0.0, 0.0], 1.0, 6.0);
    let b = cylinder([0.0, 0.0, -3.0], [0.0, 0.0, 1.0], 1.0, 6.0);
    let body = with_proofs(Proofs::Sample, |cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body;
    // the branches through (r, 0, r) and (-r, 0, -r)
    let edges: Vec<EdgeId> = joint_edges(&body)
        .into_iter()
        .filter(|&e| {
            let m = middle(&body, e);
            m.x * m.z > 0.0
        })
        .collect();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let ask = chamfer_ask(edges.clone(), 0.1);
        let got = with_proofs(proofs, |cx| {
            scx_blend::blend(&body, core::slice::from_ref(&ask), cx)
        });
        match got {
            Ok(b) => {
                let out = b.done.body;
                let check =
                    with_proofs(proofs, |cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
                eprintln!("CH82 cross {proofs:?}: adds {}", vol(&out) - vol(&body));
                if check.class != Class::Solid || !check.list.is_empty() {
                    failed.push(format!("{proofs:?}: {:?} {:?}", check.class, check.list));
                }
            }
            Err(e) => failed.push(format!("{proofs:?}: {e:?}")),
        }
    }
    assert!(failed.is_empty(), "{edges:?}: {}", failed.join("\n"));
}

/// The point at the middle of `e`'s interval.
fn middle(b: &Brep, e: EdgeId) -> Point3 {
    match b.edge(e).unwrap().shape() {
        EdgeShape::Curve { curve, interval } => curve.point(interval.mid()),
        EdgeShape::Collapsed => panic!("{e:?} has no curve"),
    }
}

/// The joint's two branches, by the side of the tangent points their edges' middles lie on.
fn branches(b: &Brep) -> [Vec<EdgeId>; 2] {
    joint_edges(b)
        .into_iter()
        .partition::<Vec<_>, _>(|&e| middle(b, e).x > 0.0)
        .into()
}

/// The truth (D50 b): each chamfer holds its setback `d` along both walls at every station,
/// and adds `(8/3) d^2` at lean 90 (module docs), the pin's volume at both leans.
#[test]
#[ignore = "PF5758: scx holds one ball radius on a varying wedge; the held setback lands there"]
fn tangent_cylinder_walls_chamfer_holds_its_setback() {
    for (lean, d, pin) in CHAMFERS {
        let ask = chamfer_ask(joint_edges(&joint(lean)), d);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("lean {lean} chamfer {d} {proofs:?}");
            let b = blended(lean, &ask, proofs, &what);
            assert!(
                (b.volume - pin).abs() <= b.allowance,
                "{what}: {} against the held setback's {pin} (allowance {})",
                b.volume,
                b.allowance
            );
        }
    }
}

/// The joint's crease closes at both tangent vertices, where the proof that a held chamfer's
/// wedge does not turn over along its edge (row `PF6216`) has no sign to read: whatever the lean,
/// however the joint was cut and whichever side's distance is the longer, no chamfer is refused
/// there, and each adds to the joint.
#[test]
fn a_chamfer_into_closing_tangent_ends_is_not_refused_as_leaving_its_wedge() {
    let mut refused = Vec::new();
    for lean in [30.0, 45.0, 60.0, 75.0, 90.0, 105.0, 120.0, 135.0, 150.0] {
        for cut in [Proofs::Sample, Proofs::Prove] {
            let body = joint_cut(lean, cut);
            let edges = joint_edges(&body);
            assert!(edges.len() >= 2, "lean {lean} cut under {cut:?}: {edges:?}");
            let along = body.edge(edges[0]).unwrap().fins().next().unwrap().face;
            for (d1, d2) in [(0.1, 0.1), (0.1, 0.05), (0.05, 0.1)] {
                let ask = sides_ask(edges.clone(), d1, d2, along);
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let what = format!("lean {lean} cut {cut:?}, {d1} by {d2} {proofs:?}");
                    let got = with_proofs(proofs, |cx| {
                        scx_blend::blend(&body, core::slice::from_ref(&ask), cx)
                    });
                    match got {
                        Ok(b) => assert!(vol(&b.done.body) > vol(&body), "{what}"),
                        Err(e) => refused.push(format!("{what}: {e:?}")),
                    }
                }
            }
        }
    }
    assert!(
        refused.is_empty(),
        "{} refused:\n{}",
        refused.len(),
        refused.join("\n")
    );
}
