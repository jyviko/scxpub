// Written for solidcorex. Apache-2.0.
//! A shell open at a cylinder round (row PF7356): whole, split into pieces, at one piece only,
//! with the flats beside it, and at a corner's ball. Where the two walls' insets meet each other
//! before either reaches the round, each wall ends square where the round begins; where one
//! reaches it, it runs on to it. Each against its closed form. A face asked open is opened or
//! the shell is refused: a closed shell is never given back for it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{asin, cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, shell};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

/// Seams at +X, and where an app puts them.
const SEAMS: [f64; 2] = [0.0, 0.6131];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn p3([x, y, z]: [f64; 3]) -> Point3 {
    Point3::new(x, y, z)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        p3(o),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The frame at `o` about +Z with its x axis `seam` radians off +X.
fn about(o: [f64; 3], seam: f64) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [cos(seam), sin(seam), 0.0])
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    with_cx(|cx| scx_make::block(&about(o, 0.0), s.map(mm), cx))
        .unwrap()
        .body
}

fn cylinder(o: [f64; 3], r: f64, h: f64, seam: f64) -> Brep {
    with_cx(|cx| scx_make::cylinder(&about(o, seam), mm(r), mm(h), cx))
        .unwrap()
        .body
}

fn sphere(f: &Frame, r: f64) -> Brep {
    with_cx(|cx| scx_make::sphere(f, mm(r), cx)).unwrap().body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// The edges whose middles lie where `at` says rounded by `r`.
fn rounded(body: &Brep, r: f64, at: impl Fn(Point3) -> bool) -> Result<Brep, String> {
    let edges: Vec<_> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.1, 0.5, 0.8]
                .iter()
                .all(|s| at(curve.point(interval.min() + s * interval.length()))),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!edges.is_empty());
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend_with(body, &[ask], &BlendOptions::default(), cx))
        .map(|b| b.done.body)
        .map_err(|e| format!("{e:?}"))
}

fn on(b: &Brep, f: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|x| f(x.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

fn domes(b: &Brep) -> Vec<FaceId> {
    on(b, |s| matches!(s, Surface::Sphere(_)))
}

fn rounds(b: &Brep) -> Vec<FaceId> {
    on(b, |s| matches!(s, Surface::Cylinder(_)))
}

/// The faces on the plane through `p` with the normal `n`, either way.
fn flat(b: &Brep, p: [f64; 3], n: [f64; 3]) -> Vec<FaceId> {
    let n = Vec3::new(n[0], n[1], n[2]);
    on(b, |s| {
        matches!(s, Surface::Plane(s) if s.frame().z().as_vec().cross(n).length() < 1e-9
            && (s.frame().origin() - p3(p)).dot(n).abs() < 1e-7)
    })
}

/// `faces` of `b` split by the plane through `p` with the normal `n`.
fn split(b: &Brep, faces: &[FaceId], p: [f64; 3], n: [f64; 3]) -> Brep {
    let plane = Surface::Plane(Plane::new(frame(p, n, [0.3, 1.0, 0.1])));
    with_cx(|cx| split_faces(b, faces, &[Tool::Surface(&plane)], cx))
        .unwrap()
        .body
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-11).unwrap();
    volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// What is wrong with `made` as a clean solid of volume `want`, `faces` faces where given.
fn wrong<E: core::fmt::Debug>(
    made: &Result<Brep, E>,
    want: f64,
    faces: Option<usize>,
) -> Option<String> {
    let b = match made {
        Ok(b) => b,
        Err(e) => return Some(format!("{e:?}")),
    };
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import))
        .unwrap()
        .class;
    let (v, n) = (vol(b), b.faces().count());
    let good = class == Class::Solid
        && (v - want).abs() < 1e-9 * want.abs()
        && faces.is_none_or(|f| f == n);
    (!good).then(|| format!("{class:?}, volume {v} for {want}, {n} faces for {faces:?}"))
}

/// Gathers what is wrong in a table's cases, all of them named at once.
#[derive(Default)]
struct Table(Vec<String>);

impl Table {
    fn case<E: core::fmt::Debug>(
        &mut self,
        what: &str,
        made: &Result<Brep, E>,
        want: f64,
        faces: Option<usize>,
    ) {
        if let Some(why) = wrong(made, want, faces) {
            self.0.push(format!("{what}: {why}"));
        }
    }

    fn done(self) {
        assert!(self.0.is_empty(), "{}", self.0.join("\n"));
    }
}

fn shelled(b: &Brep, open: &[FaceId], t: f64) -> Result<Brep, OffsetError> {
    with_cx(|cx| shell(b, open, mm(-t), Join::Extend, cx)).map(|d| d.body)
}

/// The pin's `a_block_open_at_a_split_round_shells_with_its_walls_cut_square`: a 30 x 16 x 14
/// block with a long top edge rounded 5, open at the round, whole and split lengthwise. The two
/// walls' insets meet before either reaches the round, so each wall ends square where it begins.
#[test]
fn a_block_open_at_a_round_whole_or_split_cuts_its_walls_square() {
    let quarter = 25.0 * PI / 4.0;
    let whole = rounded_block();
    let mut table = Table::default();
    for at in [None, Some(9.0 + 5.0 * 0.5_f64.sqrt()), Some(11.0)] {
        let b = at.map_or_else(
            || whole.clone(),
            |z| split(&whole, &rounds(&whole), [0.0, 0.0, z], [0.0, 0.0, 1.0]),
        );
        assert_eq!(rounds(&b).len(), if at.is_some() { 2 } else { 1 });
        for t in [1.5, 2.0, 3.0, 4.0] {
            let inside = (16.0 - 2.0 * t) * (14.0 - 2.0 * t) + quarter - (5.0 - t) * (5.0 - t);
            let want = 30.0 * (16.0 * 14.0 - 25.0 + quarter) - (30.0 - 2.0 * t) * inside;
            table.case(
                &format!("split {at:?}, wall {t}"),
                &shelled(&b, &rounds(&b), t),
                want,
                None,
            );
        }
    }
    table.done();
}

/// The pin's `a_slot_shelled_open_at_a_split_round_end_keeps_the_round_up_to_its_inner_walls`:
/// the round end split by x = 22, short of the inner walls' crossing at x = 23.
#[test]
fn a_slot_open_at_its_split_round_end_opens_as_at_a_whole_one() {
    let mut table = Table::default();
    for seam in SEAMS {
        let b = op(
            &block([0.0, -5.0, 0.0], [20.0, 10.0, 10.0]),
            &cylinder([20.0, 0.0, 0.0], 5.0, 10.0, seam),
            BooleanOp::Union,
        );
        let b = split(&b, &rounds(&b), [22.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
        assert!(rounds(&b).len() >= 3);
        let want = 10.0 * (200.0 + 12.5 * PI) - 8.0 * (164.0 + 25.0 * asin(0.8));
        table.case(
            &format!("seam {seam}"),
            &shelled(&b, &rounds(&b), 1.0),
            want,
            None,
        );
    }
    table.done();
}

/// The rounded block's section less the wall `t` all round, and its length inside the walls.
fn rounded_block() -> Brep {
    rounded(&block([-15.0, -8.0, 0.0], [30.0, 16.0, 14.0]), 5.0, |p| {
        (p.y + 8.0).abs() < 1e-9 && (p.z - 14.0).abs() < 1e-9
    })
    .unwrap()
}

/// A block with the three edges at one corner rounded 5: three rounds and a ball.
fn rounded_corner() -> Brep {
    let cube = block([0.0; 3], [30.0, 16.0, 14.0]);
    rounded(&cube, 5.0, |p| {
        [p.x, p.y, p.z - 14.0]
            .iter()
            .filter(|c| c.abs() < 1e-9)
            .count()
            == 2
    })
    .unwrap()
}

/// The volume of the rounded block's wall round a cavity of section `inside`.
fn walls(t: f64, inside: f64) -> f64 {
    30.0 * (16.0 * 14.0 - 25.0 + 25.0 * PI / 4.0) - (30.0 - 2.0 * t) * inside
}

/// Open at one of the round's two halves: the other half keeps its wall, a round of `5 - t`,
/// and the cavity runs out to the open one over its 45 degrees, square at both its sides.
#[test]
fn a_block_open_at_half_its_round_opens_that_half() {
    let whole = rounded_block();
    let b = split(
        &whole,
        &rounds(&whole),
        [0.0, 0.0, 9.0 + 5.0 * 0.5_f64.sqrt()],
        [0.0, 0.0, 1.0],
    );
    assert_eq!(rounds(&b).len(), 2);
    let mut table = Table::default();
    for f in rounds(&b) {
        for t in [1.5, 2.0, 3.0, 4.0] {
            let r = 5.0 - t;
            let inside = (16.0 - 2.0 * t) * (14.0 - 2.0 * t) - (1.0 - PI / 4.0) * r * r
                + PI / 8.0 * (25.0 - r * r);
            table.case(
                &format!("at {f:?}, wall {t}"),
                &shelled(&b, &[f], t),
                walls(t, inside),
                None,
            );
        }
    }
    table.done();
}

/// Open at the round and the flats beside it: the wall left beside the round runs on to it.
#[test]
fn a_block_open_at_its_round_and_the_flats_beside_it_opens_at_each() {
    let b = rounded_block();
    let (top, front) = (
        flat(&b, [0.0, 0.0, 14.0], [0.0, 0.0, 1.0]),
        flat(&b, [0.0, -8.0, 0.0], [0.0, 1.0, 0.0]),
    );
    assert_eq!((top.len(), front.len()), (1, 1));
    let mut table = Table::default();
    for t in [1.0, 1.5, 2.0, 3.0, 4.0] {
        // the corner outside the round over the first 5 - t from its axis
        let r: f64 = 5.0 - t;
        let corner = 5.0 * r - 0.5 * (r * (25.0 - r * r).sqrt() + 25.0 * asin(r / 5.0));
        for (what, faces, inside) in [
            ("top", vec![&top], (16.0 - 2.0 * t) * (14.0 - t) - corner),
            (
                "front",
                vec![&front],
                (16.0 - t) * (14.0 - 2.0 * t) - corner,
            ),
            (
                "both",
                vec![&top, &front],
                (16.0 - t) * (14.0 - t) - 25.0 * (1.0 - PI / 4.0),
            ),
        ] {
            let mut open = rounds(&b);
            open.extend(faces.into_iter().flatten());
            table.case(
                &format!("with {what}, wall {t}"),
                &shelled(&b, &open, t),
                walls(t, inside),
                None,
            );
        }
    }
    table.done();
}

/// Walls thin enough to reach the round (under `5 (1 - sqrt(1 / 2))`, 1.464) run on to it, and
/// the round keeps the strip between: the cavity is the box inside the walls less the corner
/// outside the round.
#[test]
fn a_block_open_at_its_round_under_thin_walls_keeps_the_strips_beside_it() {
    let b = rounded_block();
    let mut table = Table::default();
    for t in [0.5, 1.0, 1.4] {
        // the box's corner outside the round: a square of 5 - t less the disc's part of it
        let r: f64 = 5.0 - t;
        let h = (25.0 - r * r).sqrt();
        let disc = |x: f64| 0.5 * (x * (25.0 - x * x).sqrt() + 25.0 * asin(x / 5.0));
        let corner = r * (r - h) - (disc(r) - disc(h));
        let inside = (16.0 - 2.0 * t) * (14.0 - 2.0 * t) - corner;
        table.case(
            &format!("wall {t}"),
            &shelled(&b, &rounds(&b), t),
            walls(t, inside),
            None,
        );
    }
    table.done();
}

/// Open at a corner's ball alone: the cavity runs out to it over its octant, the walls ending
/// square on its three arcs, `pi / 6 (5^3 - (5 - t)^3)` less than the closed shell (the pin's
/// answer at each of these walls).
#[test]
fn a_corner_open_at_its_ball_opens_that_octant() {
    let corner = rounded_corner();
    let mut table = Table::default();
    for t in [1.0, 1.5, 2.0, 3.0, 4.0] {
        let r: f64 = 5.0 - t;
        let closed = vol(&shelled(&corner, &[], t).unwrap());
        table.case(
            &format!("wall {t}"),
            &shelled(&corner, &domes(&corner), t),
            closed - PI / 6.0 * (125.0 - r * r * r),
            None,
        );
    }
    table.done();
}

/// Whatever a shell cannot open it refuses: a corner's ball, alone and with its rounds, and the
/// round as a net, are opened (less volume than the closed shell leaves) or refused.
#[test]
fn an_opening_not_made_is_never_given_back_closed() {
    let corner = rounded_corner();
    assert_eq!((domes(&corner).len(), rounds(&corner).len()), (1, 3));
    let round = rounded_block();
    let at = rounds(&round)[0];
    let face = round.face(at).unwrap();
    let net = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
    let (doc, mut draft) = (Document::default(), round.edit());
    draft.face_mut(at).unwrap().surface = Surface::Nurbs(net.into());
    draft
        .write_pcurves_fitting(
            at,
            &doc,
            Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let as_net = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let mut both = domes(&corner);
    both.extend(rounds(&corner));
    let mut wrong = Vec::new();
    for (what, b, open) in [
        ("ball", &corner, domes(&corner)),
        ("ball and rounds", &corner, both),
        ("net", &as_net, vec![at]),
    ] {
        for t in [1.0, 1.5, 2.0, 3.0, 4.0] {
            let made = shelled(b, &open, t);
            println!("{what}, wall {t}: {:?}", made.as_ref().map(vol));
            let Ok(made) = made else { continue };
            let closed = vol(&shelled(b, &[], t).unwrap());
            if vol(&made) > closed - 1.0 {
                wrong.push(format!("{what}, wall {t}: {} of {closed}", vol(&made)));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
