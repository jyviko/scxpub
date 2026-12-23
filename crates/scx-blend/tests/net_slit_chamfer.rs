// Written for solidcorex. Apache-2.0.
//! Row `PF6003`: the rims of a slit beside a thin wall chamfered past the wall's thickness, on
//! a body all of whose faces are nets (the case lab's `slit_in_block` `run_on_nurbs`, geometry
//! promotion disabled). Each chamfer's sheet is traced on the nets carried past their faces and
//! closed to a region of its own; the regions, proved apart, are taken from the body.
//!
//! The block is 60 x 20 x 10, the slit 3 wide and 4 deep along `x` with its near rim 2 from the
//! side face `y = 0`. A chamfer 3 takes a right triangle of area 9/2 off the far rim; off the
//! near one the same less the triangle of legs 1 that stands past the side face, 4.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_bodyq::{nurbs_twin, nurbs_twin_of};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const LONG: f64 = 60.0;
const HIGH: f64 = 10.0;
/// The slit's rims.
const RIMS: [f64; 2] = [2.0, 5.0];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `f` under `proofs`, geometry promotion disabled as the case lab runs a twin.
fn within<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The block between `lo` and `hi`.
fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let [x, y, z] = lo;
    let at = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let size = [mm(hi[0] - x), mm(hi[1] - y), mm(hi[2] - z)];
    made::block(&at, size, &Document::default()).unwrap().body
}

fn combine(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    within(Proofs::Prove, |cx| boolean(a, b, op, cx))
        .unwrap()
        .body
}

/// The block with its slit, its faces the kinds they are built as.
fn slit() -> Brep {
    combine(
        &block([0.0; 3], [LONG, 20.0, HIGH]),
        &block([-1.0, 2.0, 6.0], [LONG + 1.0, 5.0, 11.0]),
        BooleanOp::Subtract,
    )
}

fn all_nets(body: &Brep) -> Brep {
    let twin = nurbs_twin(body, &[]).unwrap().body;
    assert!(
        twin.faces()
            .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
    );
    twin
}

/// The top edge along `x` at `y`.
fn rim(body: &Brep, y: f64) -> EdgeId {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                [interval.min(), interval.max()].into_iter().all(|t| {
                    let q = curve.point(t);
                    (q.y - y).abs() < 1e-9 && (q.z - HIGH).abs() < 1e-9
                })
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let [e] = *found.as_slice() else {
        panic!("{found:?}");
    };
    e
}

fn chamfered(body: &Brep, rims: &[f64], d: f64, proofs: Proofs) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges: rims.iter().map(|y| rim(body, *y)).collect(),
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    within(proofs, |cx| blend(body, &[ask], cx))
}

/// `got` is clean under a full check, proved whole under Prove, with `faces` faces and the
/// volume `want`.
fn holds(got: &Brep, faces: usize, want: f64, proofs: Proofs, name: &str) {
    let report = within(proofs, |cx| scx_check::check(got, cx, Scope::Full)).unwrap();
    assert!(report.is_clean(), "{name}: {report:?}");
    assert!(
        proofs != Proofs::Prove || report.unchecked.is_empty(),
        "{name}: {:?}",
        report.unchecked
    );
    assert_eq!(got.faces().count(), faces, "{name}");
    let v = volume(
        got,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - want).abs() <= 1e-6, "{name}: {v}, want {want}");
}

/// `body` with `rims` chamfered `d` is clean under a full check, has `faces` faces, a face
/// made along each rim, and the volume `want`, in both modes.
fn chamfers_to(body: &Brep, rims: &[f64], d: f64, faces: usize, want: f64) {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let name = format!("rims {rims:?} by {d} {proofs:?}");
        let built = chamfered(body, rims, d, proofs).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        for y in rims {
            let e = rim(body, *y);
            assert_eq!(
                built.made.iter().filter(|m| m.edge() == e).count(),
                1,
                "{name}: along {y}"
            );
        }
        holds(&built.done.body, faces, want, proofs, &name);
    }
}

#[test]
fn both_rims_of_a_slit_are_chamfered_past_its_thin_wall_on_nets() {
    chamfers_to(&all_nets(&slit()), &RIMS, 3.0, 11, 10_770.0);
}

#[test]
fn either_rim_of_a_slit_is_chamfered_alone_on_nets() {
    let body = all_nets(&slit());
    chamfers_to(&body, &[RIMS[0]], 3.0, 10, 11_040.0);
    chamfers_to(&body, &[RIMS[1]], 3.0, 11, 11_010.0);
}

/// Simpson's rule for `f` over `[a, b]`.
fn simpson(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 2_000;
    let h = (b - a) / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * f(a + h * f64::from(i))
        })
        .sum();
    sum * h / 3.0
}

/// A cylinder of radius `r` along `dir` from `at`, `long` long.
fn rod(at: Point3, dir: Vec3, r: f64, long: f64) -> Brep {
    let x = if dir.x.abs() < 0.5 { Vec3::X } else { Vec3::Y };
    let f = Frame::new(at, dir, x).unwrap();
    made::cylinder(&f, mm(r), mm(long), &Document::default())
        .unwrap()
        .body
}

/// The slit's block with its end face at `x = 60` hollow, a cylinder of radius 100 about the
/// axis `x = 159.5, z = 0` along `y`, less `pocket`.
fn hollow_ended(pocket: &Brep) -> Brep {
    let body = combine(
        &block([0.0; 3], [LONG + 5.0, 20.0, HIGH]),
        &rod(Point3::new(159.5, -1.0, 0.0), Vec3::Y, 100.0, 22.0),
        BooleanOp::Subtract,
    );
    all_nets(&combine(&body, pocket, BooleanOp::Subtract))
}

/// An end face that is no plane cuts both regions. By levels: at height `z` the body runs along
/// `x` to the hollow end, and across `y` over what the slit and the chamfers leave.
#[test]
fn both_rims_are_chamfered_onto_a_hollow_end() {
    let body = hollow_ended(&block([-1.0, 2.0, 6.0], [LONG + 1.0, 5.0, 11.0]));
    let end = |z: f64| 159.5 - (1e4 - z * z).sqrt();
    // the chamfers' depth at the level, and the lip and the far side they leave
    let deep = |z: f64| (z - 7.0).max(0.0);
    let left = |z: f64| (2.0 - deep(z)).max(0.0) + 15.0 - deep(z);
    let want = simpson(0.0, 6.0, |z| 20.0 * end(z))
        + [6.0, 7.0, 9.0, HIGH]
            .windows(2)
            .map(|k| simpson(k[0], k[1], |z| end(z) * left(z)))
            .sum::<f64>();
    chamfers_to(&body, &RIMS, 3.0, 11, want);
}

/// The slit's far wall bends in the section (a cylinder of radius 20 along `x` through its rim
/// and its foot). The fixed offsets the trace takes there put the feet short of the 3 asked
/// along the faces, 46 mm3 too little taken off: refused until such a chamfer is held from its
/// edge (row `PF5465`).
#[test]
fn a_chamfer_whose_net_wall_bends_across_the_rim_is_refused() {
    let (rho, chord) = (20.0_f64, 2.0_f64);
    // the wall's axis, level with the slit's middle
    let yc = 5.0 - (rho * rho - chord * chord).sqrt();
    let pocket = combine(
        &block([-1.0, 2.0, 6.0], [LONG + 1.0, 6.0, 11.0]),
        &rod(Point3::new(-2.0, yc, 8.0), Vec3::X, rho, LONG + 4.0),
        BooleanOp::Intersect,
    );
    let body = hollow_ended(&pocket);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let got = chamfered(&body, &RIMS, 3.0, proofs);
        assert!(
            matches!(got, Err(InsertError::Unrolled { .. })),
            "{proofs:?}: {:?}",
            got.map(|b| b.done.body.faces().count())
        );
    }
}

/// What stands on the end face where a region runs on past it is not cut: refused. The same
/// boss clear of both regions stands, and the rims are chamfered.
#[test]
fn a_boss_on_the_end_face_in_a_regions_way_is_refused() {
    let with =
        |lo: [f64; 3], hi: [f64; 3]| all_nets(&combine(&slit(), &block(lo, hi), BooleanOp::Union));
    let beside = with([LONG, 5.5, 7.5], [LONG + 2.0, 7.0, 9.0]);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let got = chamfered(&beside, &RIMS, 3.0, proofs);
        assert!(
            matches!(got, Err(InsertError::Unrolled { .. })),
            "{proofs:?}: {:?}",
            got.map(|b| b.done.body.faces().count())
        );
    }
    let clear = with([LONG, 12.0, 4.0], [LONG + 2.0, 15.0, 6.0]);
    chamfers_to(&clear, &RIMS, 3.0, 16, 10_770.0 + 12.0);
}

/// The lip's two top edges chamfered 1.5 and 2.5 on a lip 2 wide: the regions meet, so neither is
/// made as if the other were not there. Refused.
#[test]
fn chamfers_whose_regions_meet_on_nets_are_refused() {
    let body = all_nets(&slit());
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for d in [1.5, 2.5] {
            let got = chamfered(&body, &[0.0, RIMS[0]], d, proofs);
            assert!(
                got.is_err(),
                "{proofs:?} {d}: {:?}",
                got.map(|b| b.done.body.faces().count())
            );
        }
    }
}

/// The near rim chamfered 3 with the block's bottom edge under it (`y = 0`, `z = 0`), at
/// another size. The two cuts are apart: the rim's lies past `y + z = 9`, the bottom's before
/// `y + z = d`.
#[test]
fn a_rim_is_chamfered_with_another_edge_at_another_size() {
    let body = all_nets(&slit());
    let bottom: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                [interval.min(), interval.max()].into_iter().all(|t| {
                    let q = curve.point(t);
                    q.y.abs() < 1e-9 && q.z.abs() < 1e-9
                })
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(bottom.len(), 1);
    let near = rim(&body, RIMS[0]);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let both = |d: f64| {
            let ask = |edges: Vec<EdgeId>, d: f64| BlendAsk {
                edges,
                size: Size::Chamfer(Chamfer::Equal(mm(d))),
                section: Section::Chord,
            };
            let asks = [ask(vec![near], 3.0), ask(bottom.clone(), d)];
            within(proofs, |cx| blend(&body, &asks, cx))
        };
        for d in [6.5, 7.5] {
            let name = format!("{proofs:?} {d}");
            let got = both(d).unwrap_or_else(|e| panic!("{name}: {e:?}"));
            holds(&got.done.body, 11, 11_040.0 - 30.0 * d * d, proofs, &name);
        }
    }
}

/// A rail that leaves the edge's face past its planar end face runs out at that face, as on
/// planes, and is not made a region of its own: a slab 1 thick standing off a plate 1 thick,
/// their fronts one face, a net. The slab's lower front edge is chamfered 0.5; the rail on the
/// front runs on over the plate and off its far side, past the plate's face the edge ends on.
#[test]
fn a_rail_that_leaves_past_a_flat_end_face_beside_a_net_runs_out_there() {
    let body = combine(
        &block([-1.0, 0.0, 0.0], [0.0, 5.0, 15.0]),
        &block([0.0, 0.0, 9.0], [50.0, 5.0, 10.0]),
        BooleanOp::Union,
    );
    let e = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let q = curve.point(interval.mid());
                (q - Point3::new(25.0, 0.0, 9.0)).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .unwrap();
    let sides: Vec<_> = body.edge(e).unwrap().fins().map(|f| f.face).collect();
    let front: Vec<_> = sides
        .into_iter()
        .filter(|f| body.face(*f).unwrap().uses().count() > 4)
        .collect();
    assert_eq!(front.len(), 1);
    let body = nurbs_twin_of(&body, &front).unwrap().body;
    let faces = body.faces().count();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let ask = BlendAsk {
            edges: vec![e],
            size: Size::Chamfer(Chamfer::Equal(mm(0.5))),
            section: Section::Chord,
        };
        let got = within(proofs, |cx| blend(&body, &[ask], cx));
        let got = got.unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
        // the plate 75, the slab 250, less 50 of a right triangle of legs 0.5
        holds(
            &got.done.body,
            faces + 1,
            325.0 - 6.25,
            proofs,
            "beside a net",
        );
    }
}
