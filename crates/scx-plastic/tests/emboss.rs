// Written for solidcorex. Apache-2.0.
//! The emboss (`scx_plastic::emboss`, research 88 PT38) against closed-form volumes: a
//! raised and a sunk rectangle on a block's top, a rectangle on a cylinder's wall (the
//! prism's strip between the wall and the raised radius), and the pin's refusals typed.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines,
    clippy::float_cmp,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_bodyq::{PointClass, classify_point, nurbs_twin};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Finding, Scope, check};
use scx_make::{Span, Turn, extrude, polyhedron, revolve};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_plastic::FeatureError;
use scx_plastic::emboss::{DEPTH, Emboss, EmbossCause, emboss, emboss_anchor};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, cylinder};

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        p(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn rect(w: f64, h: f64) -> Region {
    let (a, b) = (0.5 * w, 0.5 * h);
    let c = [(-a, -b), (a, -b), (a, b), (-a, b)];
    let segs = (0..4)
        .map(|i| {
            Segment::line(
                Point2::new(c[i].0, c[i].1),
                Point2::new(c[(i + 1) % 4].0, c[(i + 1) % 4].1),
            )
        })
        .collect();
    Region::new(segs, Vec::new(), doc().resolution()).unwrap()
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn near(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} against {b} (tolerance {tol})");
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = doc();
    let settings = Settings::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// A 40 x 30 x 10 block and its top face.
fn slab() -> (Brep, FaceId) {
    let m = block(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [40.0, 30.0, 10.0].map(Length::from_mm),
        &doc(),
    )
    .unwrap();
    (m.body, m.faces.top)
}

fn cause<T: core::fmt::Debug>(r: Result<T, FeatureError<EmbossCause>>) -> EmbossCause {
    match r.unwrap_err() {
        FeatureError::Op { cause, .. } => cause,
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_raised_rectangle_adds_its_prism_over_the_face() {
    let (body, top) = slab();
    let r = rect(6.0, 4.0);
    // the sketch lies above the face: the prism reaches down onto it
    for z in [10.0, 25.0] {
        let e = Emboss {
            regions: std::slice::from_ref(&r),
            plane: frame([20.0, 15.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            face: top,
            at: p(20.0, 15.0, 10.0),
            depth: 2.0,
        };
        let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
        near(
            volume(out.body.body()),
            40.0 * 30.0 * 10.0 + 6.0 * 4.0 * 2.0,
            1e-7,
        );
    }
}

#[test]
fn a_sunk_rectangle_removes_its_prism_from_the_face() {
    let (body, top) = slab();
    let r = rect(6.0, 4.0);
    let e = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([20.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        face: top,
        at: p(20.0, 15.0, 10.0),
        depth: -3.0,
    };
    let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
    near(
        volume(out.body.body()),
        40.0 * 30.0 * 10.0 - 6.0 * 4.0 * 3.0,
        1e-7,
    );
}

#[test]
fn two_profiles_are_applied_together() {
    let (body, top) = slab();
    let at = |cx: f64, w: f64, h: f64| {
        let (a, b) = (0.5 * w, 0.5 * h);
        let c = [(cx - a, -b), (cx + a, -b), (cx + a, b), (cx - a, b)];
        let segs = (0..4)
            .map(|i| {
                Segment::line(
                    Point2::new(c[i].0, c[i].1),
                    Point2::new(c[(i + 1) % 4].0, c[(i + 1) % 4].1),
                )
            })
            .collect();
        Region::new(segs, Vec::new(), doc().resolution()).unwrap()
    };
    let regions = [at(-8.0, 6.0, 4.0), at(8.0, 5.0, 5.0)];
    let e = Emboss {
        regions: &regions,
        plane: frame([20.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        face: top,
        at: p(20.0, 15.0, 10.0),
        depth: 1.0,
    };
    let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
    near(volume(out.body.body()), 12_000.0 + 24.0 + 25.0, 1e-7);
    // one of them off the face names it
    let off = [at(-8.0, 6.0, 4.0), at(40.0, 5.0, 5.0)];
    let e = Emboss { regions: &off, ..e };
    assert_eq!(
        cause(with_cx(|cx| emboss(&body, &e, cx))),
        EmbossCause::NotFitting { profiles: vec![2] }
    );
}

/// The area of the annular strip `|y| <= w` between circles of radii `r1 < r2` (on one side).
fn strip(r1: f64, r2: f64, w: f64) -> f64 {
    let f = |r: f64| w * (r * r - w * w).sqrt() + r * r * (w / r).asin();
    f(r2) - f(r1)
}

#[test]
fn a_rectangle_on_a_cylinder_wall_is_the_prism_between_the_wall_and_the_raised_radius() {
    let m = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Length::from_mm(20.0),
        &doc(),
    )
    .unwrap();
    let body = m.body;
    let r = rect(2.0, 3.0);
    // tangent plane at x = 10: its x runs round the wall (+y), its y along the axis
    let e = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([10.0, 0.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        face: m.faces.wall,
        at: p(10.0, 0.0, 10.0),
        depth: 1.0,
    };
    let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
    let base = PI * 100.0 * 20.0;
    // the straight prism of width 2 through the ring, 3 high, outside the wall
    near(
        volume(out.body.body()),
        base + 3.0 * strip(10.0, 11.0, 1.0),
        1e-6,
    );
    // sunk by the same depth removes the strip between radii 9 and 10
    let e = Emboss { depth: -1.0, ..e };
    let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
    near(
        volume(out.body.body()),
        base - 3.0 * strip(9.0, 10.0, 1.0),
        1e-6,
    );
}

/// The rod of `radius` about z, 20 long, its wall one face with its seam at angle 0, or in two half
/// turns that meet at angles 0 and pi, or the bore of `radius` through a rod 10 thicker.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Round {
    Rod,
    Halves,
    Bore,
}

fn round(kind: Round, radius: f64) -> Brep {
    let upright = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let rod = |f: &Frame, r: f64, h: f64| {
        cylinder(f, Length::from_mm(r), Length::from_mm(h), &doc())
            .unwrap()
            .body
    };
    match kind {
        Round::Rod => rod(&upright, radius, 20.0),
        Round::Halves => {
            let (a, b) = (Point2::new(radius, 0.0), Point2::new(-radius, 0.0));
            let half = |s, e| Segment::arc(Point2::new(0.0, 0.0), s, e, Sense::Forward);
            let reg =
                Region::new(vec![half(a, b), half(b, a)], Vec::new(), doc().resolution()).unwrap();
            let span = Span::new(Length::from_mm(0.0), Length::from_mm(20.0));
            with_cx(|cx| extrude(&reg, &upright, span, cx))
                .unwrap()
                .body
        }
        Round::Bore => {
            let hole = frame([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let (outer, hole) = (rod(&upright, radius + 10.0, 20.0), rod(&hole, radius, 22.0));
            with_cx(|cx| boolean(&outer, &hole, BooleanOp::Subtract, cx))
                .unwrap()
                .body
        }
    }
}

/// `width` x 3 put on `kind`'s wall by `depth`, on the plane that touches the wall at `angle`, on
/// each face of the wall in turn (the answer must not depend on which half is picked): the volume
/// it changes, its body clean under the full check, or the cause it is refused by.
fn on_round(
    kind: Round,
    radius: f64,
    width: f64,
    depth: f64,
    angle: f64,
) -> Vec<Result<f64, EmbossCause>> {
    let body = round(kind, radius);
    let before = volume(&body);
    let (st, ct) = angle.sin_cos();
    let r = rect(width, 3.0);
    let walls: Vec<FaceId> = body
        .faces()
        .filter(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - radius).abs() < 1e-9),
        )
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(walls.len(), if kind == Round::Halves { 2 } else { 1 });
    walls
        .into_iter()
        .map(|face| {
            let e = Emboss {
                regions: std::slice::from_ref(&r),
                plane: frame(
                    [radius * ct, radius * st, 10.0],
                    [ct, st, 0.0],
                    [-st, ct, 0.0],
                ),
                face,
                at: p(radius * ct, radius * st, 10.0),
                depth,
            };
            match with_cx(|cx| emboss(&body, &e, cx)) {
                Ok(out) => {
                    let found = with_cx(|cx| check(out.body.body(), cx, Scope::Full)).unwrap();
                    assert!(
                        found.is_clean(),
                        "{kind:?} {width} by {depth} at {angle}: {found:?}"
                    );
                    Ok(volume(out.body.body()) - before)
                }
                Err(FeatureError::Op { cause, .. }) => Err(cause),
                Err(other) => panic!("{other:?}"),
            }
        })
        .collect()
}

/// The volume a rectangle `width` x 3 changes: the straight prism through the ring between the
/// wall and the raised or sunk radius.
fn ring_part(kind: Round, radius: f64, width: f64, depth: f64) -> f64 {
    let inward = (depth < 0.0) != (kind == Round::Bore);
    let (a, b) = if inward {
        (radius - depth.abs(), radius)
    } else {
        (radius, radius + depth.abs())
    };
    depth.signum() * 3.0 * strip(a, b, 0.5 * width)
}

/// A profile wide beside its wall: under its sides the wall falls far from the tangent plane at
/// its middle, and the emboss must still cover it there. On a rod of radius 30 a rectangle 40
/// wide has sides that land 7.6 below that plane. The same holds in a bore, and wherever the
/// wall's seam runs: through the profile's middle (angle 0), off it (1), beside it (pi / 2) and
/// opposite (pi).
#[test]
fn a_wide_rectangle_is_raised_and_sunk_over_its_whole_width() {
    for kind in [Round::Rod, Round::Halves, Round::Bore] {
        for angle in [0.0, 1.0, FRAC_PI_2, PI] {
            for depth in [1.0, -1.0] {
                let want = ring_part(kind, 30.0, 40.0, depth);
                for got in on_round(kind, 30.0, 40.0, depth, angle) {
                    near(got.unwrap(), want, 1e-6);
                }
            }
        }
    }
}

/// The pin's own cases (`a_projected_emboss_reaches_the_wall_at_a_wide_profiles_ends`): shallow,
/// narrow, deep, sunk, and 58 wide by 10, past the ring's inner circle on the overlap's side.
#[test]
fn a_projected_emboss_reaches_the_wall_at_a_wide_profile_s_ends() {
    for (width, depth) in [
        (40.0, 0.5),
        (4.0, 0.5),
        (40.0, 3.0),
        (50.0, -3.0),
        (58.0, 10.0),
    ] {
        for got in on_round(Round::Rod, 30.0, width, depth, 0.0) {
            near(
                got.unwrap(),
                ring_part(Round::Rod, 30.0, width, depth),
                1e-6,
            );
        }
    }
}

/// Almost as wide, and exactly as wide, as what it lands on: the rod where the depth leaves the axis, the floor's or
/// cap's circle where it goes towards it.
#[test]
fn a_rectangle_as_wide_as_the_wall_is_whole() {
    for (kind, width, depth) in [
        (Round::Rod, 19.0, 1.0),
        (Round::Rod, 19.98, 1.0),
        (Round::Rod, 15.98, -2.0),
        (Round::Bore, 19.98, -1.0),
        (Round::Bore, 15.98, 2.0),
        (Round::Rod, 20.0, 1.0),
        (Round::Rod, 16.0, -2.0),
        (Round::Halves, 20.0, 1.0),
        (Round::Bore, 20.0, -1.0),
        (Round::Bore, 16.0, 2.0),
    ] {
        for angle in [0.0, 1.0] {
            for got in on_round(kind, 10.0, width, depth, angle) {
                near(got.unwrap(), ring_part(kind, 10.0, width, depth), 1e-6);
            }
        }
    }
}

/// A profile wider than the wall it is put on does not land on it whole, and is refused: one wider
/// than the rod or bore where the depth leaves the axis, one wider than the floor's or cap's
/// circle where it goes towards it.
#[test]
fn a_profile_wider_than_the_wall_does_not_fit() {
    for (kind, width, depth) in [
        (Round::Rod, 21.0, 1.0),
        (Round::Rod, 17.0, -2.0),
        (Round::Halves, 21.0, 1.0),
        (Round::Bore, 21.0, -1.0),
        (Round::Bore, 17.0, 2.0),
    ] {
        for got in on_round(kind, 10.0, width, depth, 0.0) {
            assert_eq!(
                got.unwrap_err(),
                EmbossCause::NotFitting { profiles: vec![1] },
                "{kind:?} {width} by {depth}"
            );
        }
    }
    // within the floor's circle, of radius 8
    for got in on_round(Round::Rod, 10.0, 14.0, -2.0, 0.0) {
        near(got.unwrap(), ring_part(Round::Rod, 10.0, 14.0, -2.0), 1e-6);
    }
}

/// A boss on a plate over a blind bore of the same radius and axis: two walls, not one, so a
/// profile laid at the bore's height with the boss picked lies off the boss.
#[test]
fn a_bore_under_a_boss_of_its_radius_is_another_wall() {
    let at = |z: f64| frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let rod = |z: f64, r: f64, h: f64| {
        cylinder(&at(z), Length::from_mm(r), Length::from_mm(h), &doc())
            .unwrap()
            .body
    };
    let op = |a: &Brep, b: &Brep, how| with_cx(|cx| boolean(a, b, how, cx)).unwrap().body;
    let plate = op(
        &rod(0.0, 20.0, 12.0),
        &rod(-1.0, 10.0, 11.0),
        BooleanOp::Subtract,
    );
    let body = op(&plate, &rod(12.0, 10.0, 10.0), BooleanOp::Union);
    let boss = body
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 10.0).abs() < 1e-9)
                && f.bounding_box().is_some_and(|b| b.min().z > 11.0)
        })
        .unwrap()
        .id();
    let r = rect(6.0, 3.0);
    let on = |z: f64| {
        let e = Emboss {
            regions: std::slice::from_ref(&r),
            plane: frame([10.0, 0.0, z], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            face: boss,
            at: p(10.0, 0.0, 17.0),
            depth: 1.0,
        };
        with_cx(|cx| emboss(&body, &e, cx))
    };
    let out = on(17.0).unwrap();
    near(
        volume(out.body.body()) - volume(&body),
        3.0 * strip(10.0, 11.0, 3.0),
        1e-6,
    );
    assert_eq!(
        cause(on(5.0)),
        EmbossCause::NotFitting { profiles: vec![1] }
    );
}

/// A sketch turned on its plane is laid square to the axis, by its x across the wall or along it,
/// whichever it is nearer: the fit is read in the prism's frame, not off the turned sketch. On a
/// rod of radius 10, 13 x 18 fits however it is turned, though its turned box is 20.3 wide, and
/// 20.4 x 1 never does, though its turned box is 18.2 wide.
#[test]
fn a_turned_sketch_is_read_as_it_is_laid() {
    let m = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Length::from_mm(40.0),
        &doc(),
    )
    .unwrap();
    let base = volume(&m.body);
    let raise = |w: f64, h: f64, degrees: f64| {
        let r = rect(w, h);
        let (s, c) = degrees.to_radians().sin_cos();
        let e = Emboss {
            regions: std::slice::from_ref(&r),
            plane: frame([10.0, 0.0, 20.0], [1.0, 0.0, 0.0], [0.0, c, s]),
            face: m.faces.wall,
            at: p(10.0, 0.0, 20.0),
            depth: 1.0,
        };
        with_cx(|cx| emboss(&m.body, &e, cx)).map(|out| volume(out.body.body()) - base)
    };
    let want = 18.0 * strip(10.0, 11.0, 6.5);
    for degrees in [0.0, 30.0, -30.0, 180.0] {
        near(raise(13.0, 18.0, degrees).unwrap(), want, 1e-6);
        assert_eq!(
            cause(raise(20.4, 1.0, degrees)),
            EmbossCause::NotFitting { profiles: vec![1] },
            "{degrees}"
        );
    }
    // nearer the axis than across it: the sketch's x runs along the wall
    for degrees in [90.0, 60.0, -90.0, -120.0] {
        near(raise(18.0, 13.0, degrees).unwrap(), want, 1e-6);
        assert_eq!(
            cause(raise(1.0, 20.4, degrees)),
            EmbossCause::NotFitting { profiles: vec![1] },
            "{degrees}"
        );
    }
}

/// The rod of radius 30 with a hole of radius 0.5 drilled out through its wall along x at (`y`,
/// 10.8), and each face of its wall.
fn drilled(kind: Round, y: f64) -> (Brep, Vec<FaceId>) {
    let drill = cylinder(
        &frame([20.0, y, 10.8], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        Length::from_mm(0.5),
        Length::from_mm(20.0),
        &doc(),
    )
    .unwrap()
    .body;
    let body = with_cx(|cx| boolean(&round(kind, 30.0), &drill, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let walls: Vec<FaceId> = body
        .faces()
        .filter(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 30.0).abs() < 1e-9),
        )
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(walls.len(), if kind == Round::Halves { 2 } else { 1 });
    (body, walls)
}

/// Whether `q` is outside the solid.
fn open_at(body: &Brep, q: Point3) -> bool {
    classify_point(body, q, &mut Budget::unlimited(), &Stop::new()).unwrap()
        == PointClass::In(body.outside().id())
}

/// A circular hole of a sketch, of radius `r`.
fn void(at: Point2, r: f64) -> Vec<Segment> {
    let (a, b) = (at + Vec2::new(r, 0.0), at - Vec2::new(r, 0.0));
    vec![
        Segment::arc(at, a, b, Sense::Reversed),
        Segment::arc(at, b, a, Sense::Reversed),
    ]
}

/// A wide profile sunk over a small hole through the wall, away from its middle and its corners,
/// removes the ring less the hole, and the hole stays open. A profile with a hole of its own there
/// leaves that part of the wall as it was, raised or sunk. The same whether the wall is one face or
/// two, with the hole beside the edge the two share or across it.
#[test]
fn a_profile_sunk_over_an_opening_leaves_it_open() {
    for kind in [Round::Rod, Round::Halves] {
        for y in [7.0, 0.0] {
            let (body, walls) = drilled(kind, y);
            let before = volume(&body);
            let plain = rect(40.0, 3.0);
            let pierced = Region::new(
                plain.outer().segments().to_vec(),
                vec![void(Point2::new(y, 0.8), 0.6)],
                doc().resolution(),
            )
            .unwrap();
            for face in walls {
                let on = |r: &Region, depth: f64| {
                    let e = Emboss {
                        regions: std::slice::from_ref(r),
                        plane: frame([30.0, 0.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
                        face,
                        at: p(30.0, 0.0, 10.0),
                        depth,
                    };
                    let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
                    let out = out.body.body();
                    let found = with_cx(|cx| check(out, cx, Scope::Full)).unwrap();
                    assert!(found.is_clean(), "{kind:?} {y} {depth}: {found:?}");
                    for x in [25.0, 28.5, 29.5] {
                        assert!(open_at(out, p(x, y, 10.8)), "{kind:?} {y} {depth} {x}");
                    }
                    volume(out) - before
                };
                // the ring between the two radii, less its part over a hole of radius `r`
                let want = |depth: f64, r: f64| {
                    let (a, b) = if depth > 0.0 {
                        (30.0, 31.0)
                    } else {
                        (29.0, 30.0)
                    };
                    ring_part(Round::Rod, 30.0, 40.0, depth)
                        - depth.signum() * (round_part(b, y, r) - round_part(a, y, r))
                };
                near(on(&plain, -1.0), want(-1.0, 0.5), 1e-6);
                for depth in [1.0, -1.0] {
                    near(on(&pierced, depth), want(depth, 0.6), 1e-6);
                }
            }
        }
    }
}

/// The volume under the circle of `radius` along x, over the disc of radius `r` centred `y`
/// off its axis: the integral over the disc of `sqrt(radius^2 - s^2)`, by the middle rule in the
/// angle `t` of `s = y + r sin t`, where the integrand is smooth and has a period of half a turn.
fn round_part(radius: f64, y: f64, r: f64) -> f64 {
    let n = 400;
    let step = PI / f64::from(n);
    (0..n)
        .map(|k| {
            let (s, c) = (step * (f64::from(k) + 0.5) - FRAC_PI_2).sin_cos();
            let across = y + r * s;
            2.0 * r * c * (radius * radius - across * across).sqrt() * r * c * step
        })
        .sum()
}

/// A closed polygon.
fn polygon(c: &[(f64, f64)]) -> Region {
    let at = |i: usize| Point2::new(c[i % c.len()].0, c[i % c.len()].1);
    let sides = (0..c.len())
        .map(|i| Segment::line(at(i), at(i + 1)))
        .collect();
    Region::new(sides, Vec::new(), doc().resolution()).unwrap()
}

/// The emboss of `r` by `depth` under `proofs`, checked clean; the volume it adds.
fn added(body: &Brep, r: &Region, plane: Frame, face: FaceId, depth: f64, proofs: Proofs) -> f64 {
    let d = doc();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let e = Emboss {
        regions: std::slice::from_ref(r),
        plane,
        face,
        at: plane.origin(),
        depth,
    };
    let out = emboss(body, &e, &mut cx).unwrap();
    let out = out.body.body();
    assert!(check(out, &mut cx, Scope::Full).unwrap().is_clean());
    volume(out) - volume(body)
}

/// How a block's top ends at x = 38.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Beside {
    /// A chamfer falls away from it.
    Chamfer,
    /// A slope rises out of it, away from it.
    Rise,
    /// The side leans in under it, to x = 36, and goes down from there.
    Under,
    /// A slope rises out of it and leans back over it, to x = 36, where the block ends.
    Over,
}

/// PF6779. A letter 6 x 4 on a block's top, `gap` from an edge where the next face makes 30, 45 or 60
/// degrees with the top. Raised or sunk by 2, wholly on the top, it adds or removes its whole prism, less
/// only what the block has not there (sunk where the side leans in under the letter) or has already
/// (raised where a slope hangs over it). The face beside the wall used to be carried on through
/// the slab, and cut the letter off: 40.78 for 48 beside the 45 degree chamfer.
#[test]
fn a_letter_near_a_leaning_side_is_whole() {
    let square = rect(6.0, 4.0);
    for degrees in [30.0_f64, 45.0, 60.0] {
        // the slope goes 2 across and `fall` up or down
        let fall = 2.0 * degrees.to_radians().tan();
        for beside in [Beside::Chamfer, Beside::Rise, Beside::Under, Beside::Over] {
            let side = match beside {
                Beside::Chamfer => vec![(40.0, 0.0), (40.0, 10.0 - fall), (38.0, 10.0)],
                Beside::Rise => vec![(40.0, 0.0), (40.0, 10.0 + fall), (38.0, 10.0)],
                Beside::Under => vec![(36.0, 0.0), (36.0, 10.0 - fall), (38.0, 10.0)],
                Beside::Over => vec![
                    (40.0, 0.0),
                    (40.0, 10.0 + fall),
                    (36.0, 10.0 + fall),
                    (38.0, 10.0),
                ],
            };
            let mut c = vec![(0.0, 0.0)];
            c.extend(side);
            c.push((0.0, 10.0));
            let body = with_cx(|cx| {
                extrude(
                    &polygon(&c),
                    &frame([0.0, 30.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
                    Span::new(Length::from_mm(0.0), Length::from_mm(30.0)),
                    cx,
                )
            })
            .unwrap()
            .body;
            let level = |f: &scx_brep::Face<'_>| {
                f.bounding_box()
                    .is_some_and(|b| (b.min().z - 10.0).abs() < 1e-3 && b.max().z - 10.0 < 1e-3)
            };
            let top = body.faces().find(level).unwrap().id();
            let twin = nurbs_twin(&body, &[]).unwrap().body;
            let twin_top = twin.faces().find(level).unwrap().id();
            for gap in [0.1, 1.0] {
                // The area the slope takes from the letter's section, 2 high: it comes `2 - gap` in over
                // the height it reaches, and stays there under a side that goes on down.
                let across = 2.0 / fall;
                let h = fall.min(2.0);
                let wedge = 0.5 * (h * across - gap).max(0.0).powi(2) / across;
                let below = wedge + (2.0 - h) * (2.0 - gap);
                let plane = frame([35.0 - gap, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
                for (depth, want) in [
                    (
                        2.0,
                        if beside == Beside::Over {
                            48.0 - 4.0 * wedge
                        } else {
                            48.0
                        },
                    ),
                    (
                        -2.0,
                        if beside == Beside::Under {
                            4.0 * below - 48.0
                        } else {
                            -48.0
                        },
                    ),
                ] {
                    for (body, top) in [(&body, top), (&twin, twin_top)] {
                        for proofs in [Proofs::Sample, Proofs::Prove] {
                            let got = added(body, &square, plane, top, depth, proofs);
                            assert!(
                                (got - want).abs() < 1e-6,
                                "{degrees} {beside:?} {gap} {depth} {proofs:?}: {got} for {want}"
                            );
                        }
                    }
                }
            }
        }
    }
}

/// The same on a rod of radius 30 beside a cone that goes in or out by 5 over a height of 5.
#[test]
fn a_letter_on_a_wall_beside_a_cone_is_whole() {
    let square = rect(6.0, 4.0);
    for end in [25.0, 35.0] {
        let side = polygon(&[
            (0.0, 0.0),
            (30.0, 0.0),
            (30.0, 20.0),
            (end, 25.0),
            (0.0, 25.0),
        ]);
        let turned = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let body = with_cx(|cx| revolve(&side, &turned, Turn::Full, cx))
            .unwrap()
            .body;
        let wall = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        for gap in [0.1, 1.0] {
            let plane = frame([30.0, 0.0, 18.0 - gap], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
            for (depth, want) in [
                (2.0, 4.0 * strip(30.0, 32.0, 3.0)),
                (-2.0, -4.0 * strip(28.0, 30.0, 3.0)),
            ] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    near(
                        added(&body, &square, plane, wall, depth, proofs),
                        want,
                        1e-6,
                    );
                }
            }
        }
    }
}

/// A hole drilled askew through a block's top goes on straight through a raised letter over it, and a
/// sunk one leaves it as it was; the letter keeps its size.
#[test]
fn a_drilled_hole_goes_on_through_a_letter() {
    let (block, _) = slab();
    let lean = 30.0_f64.to_radians();
    let axis = [lean.sin(), 0.0, lean.cos()];
    let from = [20.0 - 30.0 * axis[0], 15.0, 10.0 - 30.0 * axis[2]];
    let drill = cylinder(
        &frame(from, axis, [0.0, 1.0, 0.0]),
        Length::from_mm(0.5),
        Length::from_mm(60.0),
        &doc(),
    )
    .unwrap()
    .body;
    let body = with_cx(|cx| boolean(&block, &drill, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let top = body
        .faces()
        .find(|f| f.bounding_box().is_some_and(|b| b.min().z > 9.0))
        .unwrap()
        .id();
    let plane = frame([20.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    // a level section of the hole is an ellipse
    let hole = PI * 0.25 / lean.cos();
    for depth in [2.0, -2.0] {
        let got = added(&body, &rect(8.0, 4.0), plane, top, depth, Proofs::Sample);
        near(got, depth * (32.0 - hole), 1e-6);
    }
}

/// A block's section, `x` to the right and `z` up, from (0, 0) along the floor to its right side and up to
/// the end of its top; and the body 30 deep along y with its top face.
fn sectioned(side: Vec<Segment>) -> (Brep, FaceId) {
    sectioned_on(side, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// The same with `z` along `up` and `x` along `right`.
fn sectioned_on(side: Vec<Segment>, up: [f64; 3], right: [f64; 3]) -> (Brep, FaceId) {
    let [up, right] = [up, right].map(|c| Vec3::new(c[0], c[1], c[2]));
    let y = up.cross(right);
    let foot = Point2::new(0.0, 0.0);
    let far = Point2::new(0.0, 10.0);
    let mut c = vec![Segment::line(foot, side[0].start())];
    let edge = side[side.len() - 1].end();
    c.extend(side);
    c.extend([Segment::line(edge, far), Segment::line(far, foot)]);
    let region = Region::new(c, Vec::new(), doc().resolution()).unwrap();
    let upright = Frame::new(p(0.0, 0.0, 0.0) + y * 30.0, -y, right).unwrap();
    let deep = Span::new(Length::from_mm(0.0), Length::from_mm(30.0));
    let body = with_cx(|cx| extrude(&region, &upright, deep, cx))
        .unwrap()
        .body;
    let top = body
        .faces()
        .find(|f| {
            let at = f.inner_point().unwrap().to_vec();
            at.dot(up) > 9.99 && at.dot(right) < 38.0
        })
        .unwrap()
        .id();
    (body, top)
}

/// The lines through `c` in turn.
fn lines(c: &[(f64, f64)]) -> Vec<Segment> {
    c.windows(2)
        .map(|w| Segment::line(Point2::new(w[0].0, w[0].1), Point2::new(w[1].0, w[1].1)))
        .collect()
}

fn arc(centre: (f64, f64), from: (f64, f64), to: (f64, f64), sense: Sense) -> Segment {
    let p = |c: (f64, f64)| Point2::new(c.0, c.1);
    Segment::arc(p(centre), p(from), p(to), sense)
}

/// A letter 4 deep along y, from x = 34 to `end`, sunk by `depth` into the top at z = 10 of a block
/// whose section past x = 38 is `side`. What it takes has the section it should: at each point of a grid
/// the result is solid where the block was, less the letter's outline above its floor as far as `stop`
/// (where the way down from the top ends) and above `under` (the next layer of the block). The volume
/// taken is 4 times `area`. Nothing is cut below the floor.
fn sinks(side: Vec<Segment>, end: f64, depth: f64, stop: f64, under: f64, area: f64) {
    let (body, top) = sectioned(side);
    let plane = frame(
        [(34.0 + end) / 2.0, 15.0, 10.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    );
    let letter = rect(end - 34.0, 4.0);
    let e = Emboss {
        regions: std::slice::from_ref(&letter),
        plane,
        face: top,
        at: plane.origin(),
        depth: -depth,
    };
    let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
    let out = out.body.body();
    assert!(
        with_cx(|cx| check(out, cx, Scope::Full))
            .unwrap()
            .is_clean()
    );
    near(volume(&body) - volume(out), 4.0 * area, 1e-6);
    // Off every line of the sections: they are at multiples of 0.05, or curved.
    for i in 0..36 {
        for k in 0..24 {
            let (x, z) = (33.52 + 0.25 * f64::from(i), 5.02 + 0.25 * f64::from(k));
            let q = p(x, 15.0, z);
            let gone = x > 34.0 && x < end.min(stop) && z > (10.0 - depth).max(under);
            assert_eq!(open_at(out, q), gone || open_at(&body, q), "{x} {z}");
        }
    }
    // Just under the floor, and past the letter's end in y, the block is as it was.
    for x in [34.5, 37.99, 38.01, 38.5, 39.5] {
        for q in [p(x, 15.0, 10.0 - depth - 1e-3), p(x, 17.001, 9.99 - depth)] {
            assert_eq!(open_at(out, q), open_at(&body, q), "{q:?}");
        }
    }
}

/// PF6779. The step beyond the chamfer goes down `slope` for each mm: 2.5e-6 is less than two faces part by
/// over the text's depth, yet it takes the step 2.5e-5 further down under the letter, past the resolution,
/// so the text goes on over it. A level step, or one that rises, is a ledge.
#[test]
fn a_step_that_goes_down_by_little_is_no_ledge() {
    let step = |slope: f64| {
        lines(&[
            (50.0, 0.0),
            (50.0, 9.0 - 11.0 * slope),
            (39.0, 9.0),
            (38.0, 10.0),
        ])
    };
    let (far, low) = (f64::INFINITY, f64::NEG_INFINITY);
    for slope in [2.5e-6, 4e-6] {
        sinks(step(slope), 49.0, 2.0, far, low, 19.5 - 50.0 * slope);
    }
    for slope in [0.0, -2.5e-6, -4e-6] {
        sinks(step(slope), 49.0, 2.0, 39.0, low, 9.5);
    }
}

/// PF6779. The level step stays a ledge, and the one that goes down 2.5e-6 for each mm none, however the
/// block is turned: its own planes then round off level.
#[test]
fn a_ledge_is_one_however_the_block_is_turned() {
    for (a, b) in [(0.3_f64, 1.1_f64), (1.0, 0.2), (2.4, 4.0), (4.4, 5.9)] {
        let ((sa, ca), (sb, cb)) = (a.sin_cos(), b.sin_cos());
        let (up, right) = ([sa * cb, sa * sb, ca], [ca * cb, ca * sb, -sa]);
        for (slope, area) in [(0.0, 9.5), (2.5e-6, 19.5 - 50.0 * 2.5e-6)] {
            let side = lines(&[
                (50.0, 0.0),
                (50.0, 9.0 - 11.0 * slope),
                (39.0, 9.0),
                (38.0, 10.0),
            ]);
            let (body, top) = sectioned_on(side, up, right);
            let [z, x] = [up, right].map(|c| Vec3::new(c[0], c[1], c[2]));
            let middle = p(0.0, 0.0, 0.0) + x * 41.5 + z.cross(x) * 15.0 + z * 10.0;
            let got = added(
                &body,
                &rect(15.0, 4.0),
                Frame::new(middle, z, x).unwrap(),
                top,
                -2.0,
                Proofs::Prove,
            );
            near(got, -4.0 * area, 1e-6);
        }
    }
}

/// PF6779. Text sunk past an edge takes the material under its outline down to its depth, as far as the
/// way from the top goes down: a chamfer, two in a row, a drafted side. It stops square at a ledge, at a
/// groove's foot, and does not touch the groove's far side, nor a second rise under the letter.
/// Before, the slab stood square to the top at its edge and left the chamfer as a sharp ridge.
#[test]
fn sunk_text_goes_down_past_the_edge_to_the_foot() {
    let far = f64::INFINITY;
    let low = f64::NEG_INFINITY;
    let chamfer = |a: f64| lines(&[(38.0 + a, 0.0), (38.0 + a, 10.0 - a), (38.0, 10.0)]);
    sinks(chamfer(2.0), 40.0, 2.0, far, low, 10.0);
    sinks(chamfer(1.0), 40.0, 2.0, far, low, 9.5);
    let two = || lines(&[(40.0, 0.0), (40.0, 7.5), (39.0, 9.5), (38.0, 10.0)]);
    sinks(two(), 40.0, 2.0, far, low, 41.25 / 4.0);
    sinks(two(), 40.0, 3.0, far, low, 65.0 / 4.0);
    let t = 5.0_f64.to_radians().tan();
    let draft = lines(&[(38.0 + 10.0 * t, 0.0), (38.0, 10.0)]);
    sinks(draft, 40.0, 2.0, far, low, 8.0 + 2.0 * t);
    // a ledge at z = 9
    let ledge = || lines(&[(50.0, 0.0), (50.0, 9.0), (39.0, 9.0), (38.0, 10.0)]);
    sinks(ledge(), 40.0, 2.0, 39.0, low, 9.5);
    sinks(ledge(), 40.0, 0.5, far, low, 2.125);
    // a groove with its foot at (40, 8)
    let groove = [
        (50.0, 0.0),
        (50.0, 10.0),
        (42.0, 10.0),
        (40.0, 8.0),
        (38.0, 10.0),
    ];
    for (end, depth, area) in [
        (40.0, 2.0, 10.0),
        (40.0, 3.0, 16.0),
        (41.0, 3.0, 16.0),
        (43.0, 3.0, 16.0),
    ] {
        sinks(lines(&groove), end, depth, 40.0, low, area);
    }
}

/// Over a rounded edge the floor is flat, at the depth asked, out to the block's side. Main used to move
/// the round down with the wall and cut 0.858 below the floor.
#[test]
fn text_sunk_over_a_rounded_edge_has_a_flat_floor() {
    let round = || {
        let mut c = lines(&[(39.0, 0.0), (39.0, 9.0)]);
        c.push(arc((38.0, 9.0), (39.0, 9.0), (38.0, 10.0), Sense::Forward));
        c
    };
    // under the round, down to `d` below the top: the integral of sqrt(2 u - u^2) from 0 to d
    let half = 0.5_f64;
    let first = FRAC_PI_2 / 2.0 - 0.5 * (half * (1.0 - half * half).sqrt() + half.asin());
    for (depth, area) in [
        (0.5, 2.0 + first),
        (1.0, 4.0 + FRAC_PI_2 / 2.0),
        (2.0, 9.0 + FRAC_PI_2 / 2.0),
    ] {
        sinks(round(), 40.0, depth, f64::INFINITY, f64::NEG_INFINITY, area);
    }
}

/// A side that goes down and up again, a trough of radius 2.5 with its lowest line at (40, 9), in one face
/// and in two: the text stops at that line. A round nose, whose side turns under at (40, 8): it is cut
/// off with its lower half standing below the floor.
#[test]
fn sunk_text_stops_where_a_curved_side_turns() {
    let up = [(50.0, 0.0), (50.0, 10.0), (42.0, 10.0)];
    let c = (40.0, 11.5);
    let whole = arc(c, (42.0, 10.0), (38.0, 10.0), Sense::Reversed);
    let halves = [
        arc(c, (42.0, 10.0), (40.0, 9.0), Sense::Reversed),
        arc(c, (40.0, 9.0), (38.0, 10.0), Sense::Reversed),
    ];
    // under the trough, above z = 8, from x = 38 to 40
    let area = 7.0 - (1.5 + 3.125 * 0.8_f64.asin());
    for sides in [vec![whole], halves.to_vec()] {
        for end in [40.0, 41.0] {
            let mut side = lines(&up);
            side.extend(sides.iter().copied());
            sinks(side, end, 2.0, 40.0, f64::NEG_INFINITY, 8.0 + area);
        }
    }
    let mut nose = lines(&[(38.0, 0.0), (38.0, 6.0)]);
    nose.push(arc((38.0, 8.0), (38.0, 6.0), (38.0, 10.0), Sense::Forward));
    let area = PI + 0.75_f64.sqrt() + PI / 3.0;
    sinks(
        nose,
        41.0,
        3.0,
        f64::INFINITY,
        f64::NEG_INFINITY,
        12.0 + area,
    );
}

/// Text deeper than the plate it is on leaves the next layer of the block alone, with the letter on the
/// plate and past its chamfered edge.
#[test]
fn sunk_text_leaves_the_layer_below() {
    let plate = lines(&[
        (45.0, 0.0),
        (45.0, 8.5),
        (20.0, 8.5),
        (20.0, 9.0),
        (39.0, 9.0),
        (38.0, 10.0),
    ]);
    sinks(plate.clone(), 36.0, 2.0, f64::INFINITY, 8.75, 2.0);
    sinks(plate, 41.0, 2.0, f64::INFINITY, 8.75, 4.5);
}

/// The body of t2's control for the way down past a sloping edge: a top at z = 0 for x <= 0 between y = 0
/// and 2, a slope z = -x from there to the line x = 1 + y, and past that line a triangle that
/// rises across it, z = x - 2 - 2 y, though it lies wholly under the line's upper end. `split` parts
/// the triangle along y = 1.
fn past_a_sloping_edge(split: bool) -> (Brep, FaceId) {
    let slope = |x: f64| p(x, x - 1.0, -x);
    let rise = |x: f64, y: f64| p(x, y, x - 2.0 - 2.0 * y);
    let mut corners = vec![
        p(-10.0, 0.0, 0.0),
        p(0.0, 0.0, 0.0),
        slope(1.0),
        rise(5.0, 3.5),
        slope(3.0),
        p(0.0, 2.0, 0.0),
        p(-10.0, 2.0, 0.0),
    ];
    let foot = |q: Point3| p(q.x, q.y, -10.0);
    for i in 0..7 {
        corners.push(foot(corners[i]));
    }
    let mut rings: Vec<Vec<usize>> = vec![vec![0, 1, 5, 6], (7..14).rev().collect()];
    rings.extend((0..7).map(|i| {
        let next = (i + 1) % 7;
        vec![i, i + 7, next + 7, next]
    }));
    if split {
        // on the line, and on the triangle's side from (1, 0) to (5, 3.5)
        corners.extend([slope(2.0), rise(1.0 + 4.0 / 3.5, 1.0)]);
        rings.extend([vec![1, 2, 14, 4, 5], vec![2, 15, 14], vec![14, 15, 3, 4]]);
        rings[4] = vec![2, 9, 10, 3, 15];
    } else {
        rings.extend([vec![1, 2, 4, 5], vec![2, 3, 4]]);
    }
    let made = with_cx(|cx| polyhedron(&corners, &rings, cx)).unwrap();
    let top = made
        .body
        .faces()
        .find(|f| f.bounding_box().is_some_and(|b| b.min().z > -1e-3))
        .unwrap()
        .id();
    (made.body, top)
}

/// Text sunk 2.5 over that top, its slope and the start of the triangle: it goes down to its depth as
/// far as the line, and the triangle, which rises from the line, is left alone.
#[test]
fn sunk_text_stops_at_a_sloping_edge_the_next_face_rises_from() {
    for split in [false, true] {
        let (body, top) = past_a_sloping_edge(split);
        let (x0, x1, half) = (-1.0, 2.1, 0.02);
        let plane = frame(
            [0.5 * (x0 + x1), 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
        );
        let letter = rect(x1 - x0, 2.0 * half);
        let e = Emboss {
            regions: std::slice::from_ref(&letter),
            plane,
            face: top,
            at: p(-0.5, 1.0, 0.0),
            depth: -2.5,
        };
        let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
        let out = out.body.body();
        let found = with_cx(|cx| check(out, cx, Scope::Full)).unwrap();
        assert!(found.is_clean(), "{split}: {found:?}");
        assert!(!open_at(out, p(2.08, 1.0, -2.2)), "{split}");
        assert!(open_at(out, p(1.9, 1.0, -2.2)), "{split}");
        // 2.5 deep under the top, and under the slope to x = 1 + y the integral of 2.5 - x
        let section = 2.5 + 2.5 * 2.0 - 0.5 * (4.0 + half * half / 3.0);
        near(volume(&body) - volume(out), 2.0 * half * section, 1e-9);
    }
}

/// Part of the block that hangs over a slot, less deep than the text: where the web that carries it is
/// under the letter, the letter and what is below the slot are one piece of the block, and the text
/// goes through the slot to its depth. Where the web is beside the letter
/// (`sunk_text_leaves_the_layer_below`) the block below the slot is another layer, and is left.
#[test]
fn sunk_text_goes_on_below_a_slot_whose_web_is_under_it() {
    let hanging = |web: f64| {
        lines(&[
            (45.0, 0.0),
            (45.0, 8.5),
            (web, 8.5),
            (web, 9.0),
            (39.0, 9.0),
            (38.0, 10.0),
        ])
    };
    let far = f64::INFINITY;
    // above the slot 4.5, the web 0.5 high from 34 to 36, and 0.5 below it as far as the chamfer's foot
    sinks(hanging(36.0), 41.0, 2.0, 39.0, f64::NEG_INFINITY, 8.0);
    sinks(hanging(33.0), 41.0, 2.0, far, 8.75, 4.5);
}

/// A block's top held as a net, where the operation may not read a net as the plane it is: a letter on
/// the top is sunk as ever, one past its rounded edge is refused by name, since the way for a curved
/// wall would cut below the depth. A stored plane is a plane either way.
#[test]
fn a_flat_net_is_not_read_as_a_plane_where_that_is_off() {
    let mut round = lines(&[(39.0, 0.0), (39.0, 9.0)]);
    round.push(arc((38.0, 9.0), (39.0, 9.0), (38.0, 10.0), Sense::Forward));
    let (body, top) = sectioned(round);
    // every face a net but the round one: a net that can be level is refused by itself
    let rounds: Vec<FaceId> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    let twin = nurbs_twin(&body, &rounds).unwrap().body;
    let level = |f: &scx_brep::Face<'_>| {
        f.bounding_box()
            .is_some_and(|b| b.min().z > 9.99 && b.min().x < 1e-3)
    };
    let twin_top = twin.faces().find(level).unwrap().id();
    let run = |body: &Brep, face, x: f64, off: bool| {
        let d = doc();
        let settings = Settings::new().with_geometry_promotion_disabled(off);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let letter = rect(6.0, 4.0);
        let e = Emboss {
            regions: std::slice::from_ref(&letter),
            plane: frame([x, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            face,
            at: p(20.0, 15.0, 10.0),
            depth: -1.0,
        };
        emboss(body, &e, &mut cx).map(|out| volume(body) - volume(out.body.body()))
    };
    for off in [false, true] {
        near(run(&twin, twin_top, 30.0, off).unwrap(), 24.0, 1e-6);
        near(run(&body, top, 37.0, off).unwrap(), 16.0 + PI, 1e-6);
    }
    near(run(&twin, twin_top, 37.0, false).unwrap(), 16.0 + PI, 1e-6);
    assert_eq!(
        cause(run(&twin, twin_top, 37.0, true)),
        EmbossCause::FlatUnread { profile: 1 }
    );
}

/// A side within the resolution of square over the letter's depth is square, and one just past it is cut
/// to its own slope: either way the body is sound and the volume is the letter's on the top.
#[test]
fn a_side_as_good_as_square_is_square() {
    let zone = doc().resolution().zone().mm();
    for off in [0.4, 0.9, 1.1, 4.0] {
        let side = lines(&[(38.0 + 5.0 * off * zone, 0.0), (38.0, 10.0)]);
        let (body, top) = sectioned(side);
        let plane = frame([37.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let got = added(&body, &rect(6.0, 4.0), plane, top, -2.0, Proofs::Sample);
        assert!((got + 32.0).abs() < 8.0 * off * zone + 1e-6, "{off}: {got}");
    }
}

/// A trough held as a spline: where it turns is not found, and the text over it is refused with the
/// profile and a point of the face.
#[test]
fn sunk_text_is_refused_where_a_turn_is_not_found() {
    let mut side = lines(&[(50.0, 0.0), (50.0, 10.0), (42.0, 10.0)]);
    side.push(arc(
        (40.0, 11.5),
        (42.0, 10.0),
        (38.0, 10.0),
        Sense::Reversed,
    ));
    let (body, _) = sectioned(side);
    let body = nurbs_twin(&body, &[]).unwrap().body;
    let top = body
        .faces()
        .find(|f| {
            f.bounding_box()
                .is_some_and(|b| b.min().z > 9.99 && b.min().x < 1e-3)
        })
        .unwrap()
        .id();
    let letter = rect(6.0, 4.0);
    let plane = frame([37.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let e = Emboss {
        regions: std::slice::from_ref(&letter),
        plane,
        face: top,
        at: plane.origin(),
        depth: -2.0,
    };
    let got = cause(with_cx(|cx| emboss(&body, &e, cx)));
    let EmbossCause::Turns {
        profile: 1,
        at: Some(at),
        ..
    } = got
    else {
        panic!("{got:?}");
    };
    assert!(at.x > 38.0 && at.x < 42.0 && at.z < 10.0, "{at:?}");
}

/// A countersunk hole under sunk text: the cone's side goes down into the hole, so the text takes the
/// material under it too, and leaves the hole as it was.
#[test]
fn text_sunk_over_a_countersink_leaves_no_ridge() {
    let (block, _) = slab();
    let side = polygon(&[
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 9.0),
        (2.0, 10.0),
        (3.0, 11.0),
        (0.0, 11.0),
    ]);
    let turned = frame([20.0, 15.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let sink = with_cx(|cx| revolve(&side, &turned, Turn::Full, cx))
        .unwrap()
        .body;
    let body = with_cx(|cx| boolean(&block, &sink, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let top = body
        .faces()
        .find(|f| f.bounding_box().is_some_and(|b| b.min().z > 9.99))
        .unwrap()
        .id();
    let plane = frame([20.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    // the cone's frustum between radius 2 and 1, 1 high, and the hole below it
    let hole = PI * (4.0 + 2.0 + 1.0) / 3.0 + PI;
    near(
        added(&body, &rect(8.0, 6.0), plane, top, -2.0, Proofs::Sample),
        -(96.0 - hole),
        1e-6,
    );
}

/// A slot 1 wide and 2 high through a rod's wall, its sides along one another and so not square to the
/// round wall. Text sunk over it leaves the slot as it was, with no wedge along its sides.
#[test]
fn text_sunk_over_a_slot_in_a_round_wall_leaves_no_wedge() {
    let cut = block(
        &frame([10.0, 6.5, 9.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [30.0, 1.0, 2.0].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body;
    for kind in [Round::Rod, Round::Halves] {
        let body = with_cx(|cx| boolean(&round(kind, 30.0), &cut, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        let wall = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        let plane = frame([30.0, 0.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        // the ring between radius 29 and 30 from y = `a` to `b`
        let ring = |a: f64, b: f64| {
            let under =
                |r: f64, y: f64| 0.5 * (y * (r * r - y * y).sqrt() + r * r * (y / r).asin());
            under(30.0, b) - under(30.0, a) - under(29.0, b) + under(29.0, a)
        };
        let want = 3.0 * ring(-10.0, 10.0) - 2.0 * ring(6.5, 7.5);
        near(want, 59.154, 1e-3);
        let got = added(&body, &rect(20.0, 3.0), plane, wall, -1.0, Proofs::Sample);
        near(got, -want, 1e-6);
    }
}

/// A wide hole that leans 60 degrees meets the top in an ellipse 16 long. The letter covers it, and the
/// hole goes through its whole height wherever round the hole the rim's one vertex is: at its far end,
/// its near end or beside it.
#[test]
fn a_leaning_hole_is_open_through_a_letter_wherever_its_rim_starts() {
    let block = block(
        &frame([-40.0, -20.0, -10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [80.0, 40.0, 10.0].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body;
    let (st, ct) = 60.0_f64.to_radians().sin_cos();
    let axis = [st, 0.0, ct];
    for start in [[ct, 0.0, -st], [-ct, 0.0, st], [0.0, 1.0, 0.0]] {
        let drill = cylinder(
            &frame(axis.map(|a| -40.0 * a), axis, start),
            Length::from_mm(4.0),
            Length::from_mm(80.0),
            &doc(),
        )
        .unwrap()
        .body;
        let body = with_cx(|cx| boolean(&block, &drill, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        let top = body
            .faces()
            .find(|f| f.bounding_box().is_some_and(|b| b.min().z > -0.1))
            .unwrap()
            .id();
        let plane = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        for depth in [1.0, -1.0] {
            let got = added(&body, &rect(24.0, 12.0), plane, top, depth, Proofs::Sample);
            near(got, depth * (288.0 - 16.0 * PI / ct), 1e-6);
        }
    }
}

/// A sketch leaning 30 degrees, sunk 2, its side on the rim of a hole of radius 1 at the face, or 4e-6 either side
/// of it: below the face the side is in the hole, so the pocket and the hole are one opening, and the walls
/// left on either side of it run out at the rim's one point. It is built whole, and the full check
/// finds the touch there and nothing else. The pocket's side cuts the hole's wall in an ellipse, which
/// runs past the rim by up to 7e-6 near that point.
#[test]
fn a_leaning_side_on_a_hole_s_rim_is_built() {
    let drill = cylinder(
        &frame([20.0, 15.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(1.0),
        Length::from_mm(12.0),
        &doc(),
    )
    .unwrap()
    .body;
    let body = with_cx(|cx| boolean(&slab().0, &drill, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let top = body
        .faces()
        .find(|f| f.bounding_box().is_some_and(|b| b.min().z > 9.0))
        .unwrap()
        .id();
    let (sin, cos) = (PI / 6.0).sin_cos();
    let r = rect(6.0 * cos, 4.0);
    // the disc of radius 1 at x > `u`
    let beyond = |u: f64| {
        let u = u.clamp(-1.0, 1.0);
        u.acos() - u * (1.0 - u * u).sqrt()
    };
    for (at, touch) in [
        (23.99, false),
        (23.999_996, true),
        (24.0, true),
        (24.000_004, true),
        (24.01, false),
    ] {
        let e = Emboss {
            regions: std::slice::from_ref(&r),
            plane: frame([at, 15.0, 10.0], [sin, 0.0, cos], [cos, 0.0, -sin]),
            face: top,
            at: p(5.0, 5.0, 10.0),
            depth: -2.0,
        };
        let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap_or_else(|e| panic!("{at}: {e:?}"));
        let out = out.body.body();
        // 6 x 4 by 2, less the hole's part of it: the middle rule over the depth, in steps of 1e-4
        let gone: f64 = (0..20_000)
            .map(|k| 1e-4 * beyond(at - 23.0 - 1e-4 * (f64::from(k) + 0.5) * sin / cos))
            .sum();
        near(volume(&body) - volume(out), 48.0 - gone, 1e-5);
        let found = with_cx(|cx| check(out, cx, Scope::Full)).unwrap();
        if touch {
            let [Finding::VertexNotManifold { vertex, pieces: 2 }] = found.list[..] else {
                panic!("{at}: {found:?}");
            };
            let v = out.vertex(vertex).unwrap().point();
            near((v - p(21.0, 15.0, 10.0)).length(), 0.0, 1e-5);
        } else {
            assert!(found.is_clean(), "{at}: {found:?}");
        }
    }
}

/// The straight edges of a wall: a trough of radius 15 cut half a turn round along the top of a
/// block (the pin's `projected_emboss_on_concave_and_convex_cylinders`). A square at its bottom is
/// whole; one laid past the trough's edge, and one laid short of it whose far side lands past it,
/// do not fit. Flush with a rod's end, a rectangle fits; 0.01 past it, it does not.
#[test]
fn a_profile_is_held_to_the_wall_s_straight_edges() {
    let cube = block(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [40.0; 3].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body;
    let tool = cylinder(
        &frame([20.0, -1.0, 40.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        Length::from_mm(15.0),
        Length::from_mm(42.0),
        &doc(),
    )
    .unwrap()
    .body;
    let trough = with_cx(|cx| boolean(&cube, &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let wall = trough
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let shifted = |x0: f64, x1: f64| {
        let c = [(x0, -3.0), (x1, -3.0), (x1, 3.0), (x0, 3.0)].map(|(x, y)| Point2::new(x, y));
        let sides = (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect();
        Region::new(sides, Vec::new(), doc().resolution()).unwrap()
    };
    let missed = EmbossCause::NotFitting { profiles: vec![1] };
    for depth in [1.0, -1.0] {
        let on = |r: &Region| {
            let e = Emboss {
                regions: std::slice::from_ref(r),
                plane: frame([20.0, 20.0, 45.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                face: wall,
                at: p(20.0, 20.0, 25.0),
                depth,
            };
            with_cx(|cx| emboss(&trough, &e, cx))
        };
        let out = on(&shifted(-3.0, 3.0)).unwrap();
        near(
            volume(out.body.body()) - volume(&trough),
            2.0 * ring_part(Round::Bore, 15.0, 6.0, depth),
            1e-6,
        );
        assert_eq!(cause(on(&shifted(20.0, 26.0))), missed);
        assert_eq!(cause(on(&shifted(1.0, 23.0))), missed);
    }
    let rod = round(Round::Rod, 10.0);
    let face = rod
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let r = rect(6.0, 4.0);
    let at = |z: f64| {
        let e = Emboss {
            regions: std::slice::from_ref(&r),
            plane: frame([10.0, 0.0, z], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            face,
            at: p(10.0, 0.0, 10.0),
            depth: 1.0,
        };
        with_cx(|cx| emboss(&rod, &e, cx))
    };
    let out = at(18.0).unwrap();
    near(
        volume(out.body.body()) - volume(&rod),
        4.0 * strip(10.0, 11.0, 3.0),
        1e-6,
    );
    assert_eq!(cause(at(18.01)), missed);
}

#[test]
fn profiles_that_miss_the_face_are_named() {
    let (body, top) = slab();
    let r = rect(6.0, 4.0);
    let e = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([100.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        face: top,
        at: p(20.0, 15.0, 10.0),
        depth: 2.0,
    };
    assert_eq!(
        cause(with_cx(|cx| emboss(&body, &e, cx))),
        EmbossCause::NotFitting { profiles: vec![1] }
    );
    // and a rectangle beyond the end of a cylinder's wall
    let m = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Length::from_mm(20.0),
        &doc(),
    )
    .unwrap();
    let e = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([10.0, 0.0, 19.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        face: m.faces.wall,
        at: p(10.0, 0.0, 10.0),
        depth: 1.0,
    };
    assert_eq!(
        cause(with_cx(|cx| emboss(&m.body, &e, cx))),
        EmbossCause::NotFitting { profiles: vec![1] }
    );
}

#[test]
fn bad_parameters_are_refused_by_cause() {
    let (body, top) = slab();
    let r = rect(6.0, 4.0);
    let base = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([20.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        face: top,
        at: p(20.0, 15.0, 10.0),
        depth: 2.0,
    };
    for depth in [0.0, f64::NAN, 1e-9, 2e6] {
        assert!(!DEPTH.contains(&depth.abs()) || depth.is_nan());
        let e = Emboss { depth, ..base };
        assert_eq!(
            cause(with_cx(|cx| emboss(&body, &e, cx))),
            EmbossCause::Params
        );
    }
    let none = Emboss {
        regions: &[],
        ..base
    };
    assert_eq!(
        cause(with_cx(|cx| emboss(&body, &none, cx))),
        EmbossCause::Params
    );
    let far = Emboss {
        at: p(f64::NAN, 0.0, 0.0),
        ..base
    };
    assert_eq!(
        cause(with_cx(|cx| emboss(&body, &far, cx))),
        EmbossCause::Frame
    );
    // a wall deeper than its radius
    let m = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Length::from_mm(20.0),
        &doc(),
    )
    .unwrap();
    let deep = Emboss {
        face: m.faces.wall,
        depth: 9.9,
        ..base
    };
    assert_eq!(
        cause(with_cx(|cx| emboss(&m.body, &deep, cx))),
        EmbossCause::DepthPastRadius
    );
}

#[test]
fn a_pick_is_put_on_its_surface() {
    let (body, top) = slab();
    let q = emboss_anchor(&body, top, p(20.0, 15.0, 10.0004)).unwrap();
    near(q.z, 10.0, 1e-12);
    assert!(matches!(
        emboss_anchor(&body, top, p(20.0, 15.0, 11.0)),
        Err(FeatureError::Op {
            cause: EmbossCause::Pick,
            ..
        })
    ));
    let m = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Length::from_mm(20.0),
        &doc(),
    )
    .unwrap();
    let q = emboss_anchor(&m.body, m.faces.wall, p(10.02, 0.0, 5.0)).unwrap();
    near(q.x, 10.0, 1e-12);
    assert!(emboss_anchor(&m.body, m.faces.wall, p(0.0, 0.0, 5.0)).is_err());
}
