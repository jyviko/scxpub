// Written for solidcorex. Apache-2.0.
//! `stitch` with [`Want::Solid`] (74 §4.3 step 5, ST3): solids taken apart into one sheet
//! per face and stitched back, judged against closed-form volumes and the solid they came
//! from; faces flipped; a cavity made a void; permuted input giving the same bits; and the
//! refusals, each naming the sheet entity.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, Entity, FaceId, FaceSide, Operand, RegionId,
    ShellRecord, VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};
use scx_stitch::{SolidFault, StitchError, StitchRefusal, StitchUnsupported, Want, stitch};
use scx_testkit::bodies::{Kind, generate};

mod common;
use common::*;

#[test]
fn a_stitched_block_is_its_volume() {
    for n in [1, 2, 3] {
        let block = solid(Kind::Block, 0, n);
        let out = run(&refs(&explode(&block, |_| false))).unwrap();
        let b = &out.done.body;
        assert_solid(b, 1.0);
        assert_eq!(regions(b), (1, 0));
        assert_eq!(b.faces().count(), block.faces().count());
        assert!(out.report.left.is_empty());
    }
}

#[test]
fn a_stitched_random_block_is_the_blocks_volume() {
    for seed in 1..6 {
        let block = solid(Kind::Block, seed, 2);
        let out = run(&refs(&explode(&block, |_| false))).unwrap();
        assert_solid(&out.done.body, vol(&block));
    }
}

#[test]
fn a_stitched_cylinder_is_pi_r2_h() {
    // Seed 0: radius 1, height 2.
    for n in [3, 4, 6] {
        let cyl = solid(Kind::Cylinder, 0, n);
        let out = run(&refs(&explode(&cyl, |_| false))).unwrap();
        assert_solid(&out.done.body, 2.0 * PI);
        assert_eq!(regions(&out.done.body), (1, 0));
    }
}

#[test]
fn a_stitched_sphere_is_four_thirds_pi() {
    // Seed 0: radius 1; the poles are collapsed edges of one fin each.
    let sphere = solid(Kind::Sphere, 0, 4);
    let out = run(&refs(&explode(&sphere, |_| false))).unwrap();
    assert_solid(&out.done.body, 4.0 / 3.0 * PI);
}

#[test]
fn flipped_faces_are_oriented_by_parity() {
    let block = solid(Kind::Block, 0, 2);
    // Every other face flipped, then all of them: the material is still inside.
    let ids: Vec<FaceId> = block.faces().map(scx_brep::Face::id).collect();
    for pick in [
        Box::new(|f: FaceId| ids.iter().position(|&x| x == f).unwrap() % 2 == 1)
            as Box<dyn Fn(FaceId) -> bool>,
        Box::new(|_| true),
        Box::new(|f| ids.first() == Some(&f)),
    ] {
        let out = run(&refs(&explode(&block, &pick))).unwrap();
        assert_solid(&out.done.body, 1.0);
    }
}

#[test]
fn an_all_flipped_block_is_flipped_back_by_the_sign() {
    // Every face's front inside: parity alone would put the material outside; the
    // certified volume sign moves it in. The faces keep their (flipped) surfaces.
    let block = solid(Kind::Block, 0, 1);
    let out = run(&refs(&explode(&block, |_| true))).unwrap();
    let b = &out.done.body;
    assert_solid(b, 1.0);
    for f in b.faces() {
        let front = f.shell(FaceSide::Front).region();
        assert!(front.is_solid(), "{}: the material is in front", f.id());
    }
}

/// The pin's `stitch_faces_leaves_a_closed_cavity_void` and
/// `stitched_solid_cavity_is_a_void`: a block with a block-shaped void, its faces stitched
/// back, is one solid with a cavity: 3³ - 1³ (seed 0).
#[test]
fn a_stitched_cavity_is_a_void() {
    let cavity = solid(Kind::Cavity, 0, 1);
    let sheets = explode(&cavity, |_| false);
    let out = run(&refs(&sheets)).unwrap();
    let b = &out.done.body;
    assert_solid(b, 26.0);
    assert_eq!(regions(b), (1, 1));
    // The void's shell's outer side is a shell of the solid.
    let solid_region = b.regions().find(|r| r.is_solid()).unwrap();
    assert_eq!(solid_region.shells().count(), 2);
    // The inner box's faces given first, and flipped: the same answer.
    let mut rev = sheets.clone();
    rev.reverse();
    let out = run(&refs(&rev)).unwrap();
    assert_solid(&out.done.body, 26.0);
    let flipped = explode(&cavity, |_| true);
    let out = run(&refs(&flipped)).unwrap();
    assert_solid(&out.done.body, 26.0);
    assert_eq!(regions(&out.done.body), (1, 1));
}

/// The pin's `stitch_faces_leaves_a_closed_cavity_void` (#21540): a cube of side 10 with a
/// cavity of side 4 as twelve loose faces, the cavity's faces turned either way and given
/// before or after the cube's. Both shells close; the material region holds two shells,
/// the cavity's region is a void of one, and the material's outer shell is across from the
/// outside's. 10³ - 4³ = 936.
#[test]
fn the_pins_cube_with_a_cavity() {
    let outer = explode(&cube(0.0, 10.0), |_| false);
    for (inward, cavity_first) in [(true, false), (false, false), (true, true), (false, true)] {
        let case = format!("inward {inward}, cavity first {cavity_first}");
        let inner = explode(&cube(3.0, 4.0), |_| inward);
        let sheets: Vec<&Brep> = if cavity_first {
            inner.iter().chain(&outer).collect()
        } else {
            outer.iter().chain(&inner).collect()
        };
        let out = run(&sheets).unwrap();
        let b = &out.done.body;
        assert_eq!(out.report.joined.len(), 24, "{case}");
        assert_eq!(b.faces().count(), 12, "{case}");
        assert_solid(b, 936.0);
        let mut rs: Vec<(bool, bool, usize)> = b
            .regions()
            .map(|r| (r.is_outside(), r.is_solid(), r.shells().count()))
            .collect();
        rs.sort_unstable();
        assert_eq!(
            rs,
            vec![(false, false, 1), (false, true, 2), (true, false, 1)],
            "{case}"
        );
        // Every face lies between the material and a void.
        for f in b.faces() {
            let solid = |s| f.shell(s).region().is_solid();
            assert_ne!(solid(FaceSide::Front), solid(FaceSide::Back), "{case}");
        }
    }
}

#[test]
fn two_apart_blocks_are_two_solids_and_nested_ones_are_solid_void_solid() {
    let a = solid(Kind::Block, 0, 1);
    let mut far = generate(Kind::Block, 0, 1).unwrap().draft;
    far.transform(
        &scx_num::math::Affine::translation(Vec3::new(3.0, 0.0, 0.0)),
        &Document::default(),
    )
    .unwrap();
    let b = finish(far);
    let mut sheets = explode(&a, |_| false);
    sheets.extend(explode(&b, |_| false));
    let out = run(&refs(&sheets)).unwrap();
    assert_solid(&out.done.body, 2.0);
    assert_eq!(regions(&out.done.body), (2, 0));

    // A block inside the cavity's void: solid, void, solid; 26 + 1/8.
    let cavity = solid(Kind::Cavity, 0, 1);
    let inner = cube(1.25, 0.5);
    let mut sheets = explode(&cavity, |_| false);
    sheets.extend(explode(&inner, |_| false));
    let out = run(&refs(&sheets)).unwrap();
    assert_solid(&out.done.body, 26.125);
    assert_eq!(regions(&out.done.body), (2, 1));
}

/// Each face by its vertices' points' bits, with whether the material is behind it, and the
/// volume's bits.
type Fingerprint = (Vec<(Vec<[u64; 3]>, bool, bool)>, u64);

/// The [`Fingerprint`] of `b`.
fn fingerprint(b: &Brep) -> Fingerprint {
    let mut faces: Vec<_> = b
        .faces()
        .map(|f| {
            let mut ps: Vec<[u64; 3]> = f
                .uses()
                .map(|u| {
                    let p = u.start().point();
                    [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
                })
                .collect();
            ps.sort_unstable();
            ps.dedup();
            let side = |s| f.shell(s).region().is_solid();
            (ps, side(FaceSide::Back), side(FaceSide::Front))
        })
        .collect();
    faces.sort();
    (faces, vol(b).to_bits())
}

#[test]
fn permuted_sheets_give_the_same_bits() {
    let cavity = solid(Kind::Cavity, 3, 2);
    let sheets = explode(&cavity, |f| f.index() % 3 == 0);
    let want = fingerprint(&run(&refs(&sheets)).unwrap().done.body);
    let n = sheets.len();
    for step in [1, 5, 7] {
        let order: Vec<&Brep> = (0..n).map(|i| &sheets[(i * step + 3) % n]).collect();
        let got = fingerprint(&run(&order).unwrap().done.body);
        assert_eq!(got, want, "step {step}");
    }
    // And again, bit for bit.
    let again = fingerprint(&run(&refs(&sheets)).unwrap().done.body);
    assert_eq!(again, want);
}

#[test]
fn an_open_box_is_not_a_solid() {
    let block = solid(Kind::Block, 0, 1);
    let mut sheets = explode(&block, |_| false);
    sheets.pop();
    let e = run(&refs(&sheets)).unwrap_err();
    let StitchError::Refused(StitchRefusal::NotSolid { at, why, .. }) = e else {
        panic!("{e:?}");
    };
    assert_eq!(why, SolidFault::Open);
    assert!(matches!(at, Entity::Edge(_)));
}

#[test]
fn one_sheet_is_not_a_solid() {
    let d = generate(Kind::QuadSheet, 0, 1).unwrap().draft;
    let e = run(&[&finish(d)]).unwrap_err();
    assert!(
        matches!(
            e,
            StitchError::Refused(StitchRefusal::NotSolid {
                operand,
                why: SolidFault::Open,
                ..
            }) if operand == Operand::from_raw(0)
        ),
        "{e:?}"
    );
}

#[test]
fn a_wire_beside_a_closed_box_is_refused() {
    let block = solid(Kind::Block, 0, 1);
    let mut sheets = explode(&block, |_| false);
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let (p, q) = (Point3::new(5.0, 0.0, 0.0), Point3::new(6.0, 0.0, 0.0));
    let a = d.add_vertex(VertexRecord::new(p)).unwrap();
    let b = d.add_vertex(VertexRecord::new(q)).unwrap();
    let e = d
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Line(Line::new(p, q - p).unwrap()),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            },
            [a, b],
        ))
        .unwrap();
    d.shell_mut(shell).unwrap().wires.push(e);
    sheets.push(finish(d));
    let err = run(&refs(&sheets)).unwrap_err();
    assert_eq!(
        err,
        StitchError::Refused(StitchRefusal::NotSolid {
            operand: Operand::from_raw(6),
            at: Entity::Edge(e),
            why: SolidFault::Wire,
        })
    );
}

#[test]
fn a_solid_operand_is_unsupported() {
    let block = solid(Kind::Block, 0, 1);
    let e = run(&[&block]).unwrap_err();
    assert_eq!(
        e,
        StitchError::Unsupported(StitchUnsupported::SolidOperand {
            operand: Operand::from_raw(0)
        })
    );
}

/// `sheets` stitched for `want` under default settings.
fn stitched(sheets: &[&Brep], want: Want) -> Brep {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    stitch(sheets, want, &mut cx).unwrap().done.body
}

/// `solid` with every region a void: its faces a closed sheet, as a union of open sheets that
/// closes leaves them.
fn emptied(solid: &Brep) -> Brep {
    let mut d = solid.edit();
    let ids: Vec<RegionId> = solid.regions().map(scx_brep::Region::id).collect();
    for r in ids {
        d.region_mut(r).unwrap().solid = false;
    }
    finish(d)
}

/// A sheet given closed is filled, as the pin's stitch does (`fill_closed_shell`, SolidCraft
/// #31037: two open boxes united into a closed sheet, then stitched to a solid): what it
/// encloses is material whichever way its faces look, a closed sheet inside another is a cavity,
/// and one beside open sheets that close too is filled with them. Left a sheet by
/// [`Want::Sheets`], and beside a sheet that stays open.
#[test]
fn a_sheet_given_closed_is_filled() {
    let block = solid(Kind::Block, 0, 1);
    let shut = emptied(&block);
    assert_eq!(regions(&shut), (0, 1));
    let all = explode(&block, |_| true);
    let turned = emptied(&run(&refs(&all)).unwrap().done.body);
    let hollow = emptied(&solid(Kind::Cavity, 0, 1));
    let ball = emptied(&solid(Kind::Sphere, 0, 4));
    for (what, body, volume, voids) in [
        ("block", &shut, 1.0, 0),
        ("faces looking in", &turned, 1.0, 0),
        ("one inside another", &hollow, 26.0, 1),
        ("ball", &ball, 4.0 / 3.0 * PI, 0),
    ] {
        for want in [Want::Closed, Want::Solid] {
            let b = stitched(&[body], want);
            assert_solid(&b, volume);
            assert_eq!(regions(&b), (1, voids), "{what} {want:?}");
            assert_eq!(b.faces().count(), body.faces().count(), "{what} {want:?}");
        }
        let b = stitched(&[body], Want::Sheets);
        assert_eq!(regions(&b).0, 0, "{what}: left a sheet");
    }
    // beside sheets that stay open nothing is filled
    let mut open: Vec<&Brep> = vec![&shut];
    let far: Vec<Brep> = explode(&cube(50.0, 1.0), |_| false);
    open.extend(far.iter().take(5));
    let b = stitched(&open, Want::Closed);
    assert_eq!(regions(&b).0, 0);
    // beside sheets that close, both are solids
    open.extend(far.iter().skip(5));
    let b = stitched(&open, Want::Closed);
    assert_solid(&b, 2.0);
    assert_eq!(regions(&b), (2, 0));
}

/// A sheet given closed that also holds a wire, or a lone vertex, is not read as a sheet to
/// fill, which would lose it (PF5097): [`Want::Closed`] leaves the body void with the wire or
/// vertex in it, [`Want::Solid`] refuses the operand.
#[test]
fn a_sheet_given_closed_with_a_wire_or_a_lone_vertex_is_not_filled() {
    let shut = emptied(&solid(Kind::Block, 0, 1));
    for wire in [true, false] {
        let mut d = shut.edit();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let (p, q) = (Point3::new(5.0, 0.0, 0.0), Point3::new(6.0, 0.0, 0.0));
        let a = d.add_vertex(VertexRecord::new(p)).unwrap();
        if wire {
            let b = d.add_vertex(VertexRecord::new(q)).unwrap();
            let e = d
                .add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: Curve::Line(Line::new(p, q - p).unwrap()),
                        interval: Extent1d::new(0.0, 1.0).unwrap(),
                    },
                    [a, b],
                ))
                .unwrap();
            d.shell_mut(shell).unwrap().wires.push(e);
        } else {
            d.shell_mut(shell).unwrap().lone_vertices.push(a);
        }
        let body = finish(d);
        let b = stitched(&[&body], Want::Closed);
        assert_eq!(regions(&b).0, 0, "wire {wire}");
        let held = |f: fn(&ShellRecord) -> usize| b.shells().map(|s| f(s.record())).sum::<usize>();
        let (wires, lone) = (held(|r| r.wires.len()), held(|r| r.lone_vertices.len()));
        assert_eq!((wires, lone), if wire { (1, 0) } else { (0, 1) });
        assert_eq!(
            run(&[&body]).unwrap_err(),
            StitchError::Unsupported(StitchUnsupported::SolidOperand {
                operand: Operand::from_raw(0)
            }),
            "wire {wire}"
        );
    }
}

#[test]
fn sheets_keep_their_sides_without_want_solid() {
    let block = solid(Kind::Block, 0, 1);
    let sheets = explode(&block, |_| false);
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = stitch(&refs(&sheets), Want::Sheets, &mut cx).unwrap();
    assert_eq!(regions(&out.done.body), (0, 0));
    assert_eq!(out.done.body.shells().count(), 1);
}

/// PF3500: under `Proofs::Sample` the side of each closed sheet is the pin's ray fire
/// (`Owed::VolumeSign`'s Sample arm, `scx_bodyq::outside_of_shell`): the same bodies as the
/// certified sign gives, bit for bit, flipped faces, a cavity and nesting included, each marked
/// Decided; under Prove and Defer the certified sign runs and nothing is marked.
#[test]
fn the_sampled_side_is_the_certified_one_and_is_marked() {
    use scx_brep::op::WarningKind;
    use scx_brep::op::decided;
    use scx_num::cert::{Owed, Proofs};
    let block = solid(Kind::Block, 0, 2);
    let cavity = solid(Kind::Cavity, 0, 1);
    let mut nested = explode(&cavity, |_| true);
    nested.extend(explode(&cube(1.25, 0.5), |_| false));
    let cases: Vec<(&str, Vec<Brep>)> = vec![
        ("block", explode(&block, |_| false)),
        ("flipped block", explode(&block, |_| true)),
        ("cylinder", explode(&solid(Kind::Cylinder, 0, 4), |_| false)),
        ("sphere", explode(&solid(Kind::Sphere, 0, 4), |_| false)),
        ("cavity", explode(&cavity, |_| false)),
        ("flipped cavity", explode(&cavity, |_| true)),
        ("nested", nested),
    ];
    for (name, sheets) in &cases {
        let proved = run_under(&refs(sheets), Proofs::Prove).unwrap();
        assert!(
            decided(&proved.done.body).is_empty(),
            "{name}: Prove marks nothing"
        );
        let deferred = run_under(&refs(sheets), Proofs::Defer).unwrap();
        assert!(
            decided(&deferred.done.body).is_empty(),
            "{name}: Defer marks nothing"
        );
        let sampled = run_under(&refs(sheets), Proofs::Sample).unwrap();
        let b = &sampled.done.body;
        assert_eq!(fingerprint(b), fingerprint(&proved.done.body), "{name}");
        assert!(
            decided(b).iter().any(|&(_, o)| o == Owed::VolumeSign),
            "{name}: the body is marked"
        );
        assert!(
            sampled.done.report.warnings.iter().any(|w| w.kind
                == WarningKind::Decided {
                    owed: Owed::VolumeSign
                }),
            "{name}: the warning"
        );
    }
}

/// Each face of `b` by its box's middle, with its plane's natural normal.
fn plane_normals(b: &Brep) -> Vec<(Point3, Vec3)> {
    b.faces()
        .map(|f| {
            let scx_surface::Surface::Plane(p) = f.surface() else {
                panic!("{}: not a plane", f.id());
            };
            (f.bounding_box().unwrap().mid(), Vec3::from(p.frame().z()))
        })
        .collect()
}

/// The normal of the face of `b` whose box's middle is `at`.
fn normal_at(b: &[(Point3, Vec3)], at: Point3) -> Vec3 {
    b.iter()
        .find(|(m, _)| (*m - at).length() < 1e-9)
        .map_or_else(|| panic!("no face at {at:?}"), |(_, n)| *n)
}

/// Every edge two faces share is used in opposite senses: the faces face one way.
fn faces_one_way(b: &Brep) -> bool {
    b.edges()
        .all(|e| match e.fins().collect::<Vec<_>>().as_slice() {
            [x, y] if x.face != y.face => x.sense != y.sense,
            _ => true,
        })
}

fn sheets_of(sheets: &[Brep], want: Want) -> Brep {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    stitch(&refs(sheets), want, &mut cx).unwrap().done.body
}

/// Row `PF3566`, the pin's stitch (`OrientTrimmedSurfaces` with `just_unify_normals` on a
/// body with lamina edges): an open box (a block less one face) stitched from sheets some of
/// whose faces are turned comes out facing one way, the smaller set of faces facing
/// differently turned over, on a tie the faces facing apart from the least face. For
/// [`Want::Sheets`], and for [`Want::Closed`] whose joins leave it open.
#[test]
fn stitched_sheets_face_one_way_as_most_of_their_faces() {
    let block = solid(Kind::Block, 0, 1);
    let ids: Vec<FaceId> = block.faces().map(scx_brep::Face::id).collect();
    let given = plane_normals(&block);
    let open = |turn: &dyn Fn(usize) -> bool| {
        let mut sheets = explode(&block, |f| turn(ids.iter().position(|&x| x == f).unwrap()));
        sheets.pop();
        sheets
    };
    // (faces turned of the five kept, whether the block's own sides win)
    let cases: [(&dyn Fn(usize) -> bool, bool); 4] = [
        (&|_| false, true),
        (&|i| i == 2, true),
        (&|i| i == 0 || i == 3, true),
        (&|i| i != 4, false),
    ];
    for (k, (turn, own)) in cases.into_iter().enumerate() {
        for want in [Want::Sheets, Want::Closed] {
            let b = sheets_of(&open(turn), want);
            assert_eq!(b.faces().count(), 5, "case {k}");
            assert!(faces_one_way(&b), "case {k} {want:?}: faces face apart");
            assert_eq!(regions(&b), (0, 0), "case {k}");
            let got = plane_normals(&b);
            for &(at, n) in given.iter().take(5) {
                let m = normal_at(&got, at);
                let same = (m - n).length() < 1e-12;
                let back = (m + n).length() < 1e-12;
                assert!(same || back, "case {k}: {at:?}");
                assert_eq!(same, own, "case {k} {want:?}: the face at {at:?}");
            }
        }
    }
}

/// [`stitched_sheets_face_one_way_as_most_of_their_faces`]'s tie: two walls of the block
/// joined along an edge, the second turned, come out facing as the least face (the first
/// wall, sheet 0's); with the first turned instead, as that turned first wall. Sheets that
/// join nothing keep their sides.
#[test]
fn a_tie_faces_as_the_least_face_and_lone_sheets_keep_their_sides() {
    let block = solid(Kind::Block, 0, 1);
    let ids: Vec<FaceId> = block.faces().map(scx_brep::Face::id).collect();
    let given = plane_normals(&block);
    let all = explode(&block, |_| false);
    let turned = explode(&block, |_| true);
    // Two faces of the block that share an edge, and one apart from the first.
    let share = |a: usize, b: usize| {
        let edges = |i: usize| -> Vec<_> {
            block
                .face(ids[i])
                .unwrap()
                .record()
                .loops
                .iter()
                .flat_map(|l| &l.uses)
                .map(|u| u.edge)
                .collect()
        };
        edges(a).iter().any(|e| edges(b).contains(e))
    };
    let first = 0;
    let next = (1..6).find(|&j| share(first, j)).unwrap();
    let apart = (1..6).find(|&j| !share(first, j)).unwrap();
    // (the sheets, whether the least face is the block's own side)
    for (sheets, own) in [
        (vec![all[first].clone(), turned[next].clone()], true),
        (vec![turned[first].clone(), all[next].clone()], false),
    ] {
        let b = sheets_of(&sheets, Want::Sheets);
        assert!(faces_one_way(&b), "own {own}");
        let got = plane_normals(&b);
        for i in [first, next] {
            let (at, n) = given[i];
            let want = if own { n } else { -n };
            assert!(
                (normal_at(&got, at) - want).length() < 1e-12,
                "own {own}: face {i}"
            );
        }
    }
    // Two sheets apart, one turned: each keeps its side.
    let b = sheets_of(&[all[first].clone(), turned[apart].clone()], Want::Sheets);
    let got = plane_normals(&b);
    let (a0, n0) = given[first];
    let (a1, n1) = given[apart];
    assert!((normal_at(&got, a0) - n0).length() < 1e-12);
    assert!((normal_at(&got, a1) + n1).length() < 1e-12);
}

/// A Moebius band of `n` bilinear patches about a circle of radius 10, 4 wide: patch `k` runs
/// from rung `k` to rung `k + 1`, rung `k` turned `k / n` of a half turn about the circle's
/// tangent, so the last patch meets the first rung turned end for end.
fn moebius(n: usize) -> Vec<Brep> {
    use std::sync::Arc;

    use scx_brep::iso_face::{box_loops, iso_sheet};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    let rung = |k: usize| {
        let t = 2.0 * PI * k as f64 / n as f64;
        let (c, s) = (scx_num::fmath::cos(t), scx_num::fmath::sin(t));
        let (ch, sh) = (scx_num::fmath::cos(t / 2.0), scx_num::fmath::sin(t / 2.0));
        let d = [2.0 * ch * c, 2.0 * ch * s, 2.0 * sh];
        let m = [10.0 * c, 10.0 * s, 0.0];
        [
            [m[0] - d[0], m[1] - d[1], m[2] - d[2]],
            [m[0] + d[0], m[1] + d[1], m[2] + d[2]],
        ]
    };
    (0..n)
        .map(|k| {
            let (a, b) = (rung(k), rung(k + 1));
            let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let net = Net::new(2, 2, vec![a[0], b[0], a[1], b[1]]).unwrap();
            let s = NurbsSurface::new(line(), line(), net, None).unwrap();
            let on = scx_surface::Surface::Nurbs(Arc::new(s.clone()));
            let loops = box_loops(&s.domain()).unwrap();
            let mut budget = scx_num::budget::Budget::unlimited();
            iso_sheet(&on, &s, loops, true, &mut budget, Document::default())
                .unwrap()
                .0
        })
        .collect()
}

/// Row `PF3634`, the pin's `orient_body` (`GatheredBothSides`): a Moebius band stitched from
/// sheets is one-sided. Gathered across its edges, and again across only those whose faces'
/// normals lie within 165 degrees of each other (every edge here: neighbouring patches turn
/// a few degrees), it still reaches both sides of a face, and is refused, naming the edge.
/// The open band it came from (all but one patch) faces one way.
#[test]
fn a_moebius_band_is_gathered_both_sides_and_refused() {
    let band = moebius(8);
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    for want in [Want::Sheets, Want::Closed] {
        let got = stitch(&refs(&band), want, &mut cx).map(|_| ());
        let Err(e @ StitchError::Refused(StitchRefusal::GatheredBothSides { .. })) = got else {
            panic!("{want:?}: {got:?}");
        };
        assert_eq!(e.name(), "gathered_both_sides");
    }
    let open = stitch(&refs(&band[..7]), Want::Sheets, &mut cx)
        .unwrap()
        .done
        .body;
    assert_eq!(open.faces().count(), 7);
    assert!(faces_one_way(&open));
}
