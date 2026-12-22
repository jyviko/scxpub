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

use scx_bodyq::{PointClass, classify_point};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Scope, check};
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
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
