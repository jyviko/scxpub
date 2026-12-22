// Written for solidcorex. Apache-2.0.
//! Row PF3344: the edge roll's strip cut by an end face's surface only within that end's
//! reach. A 50 x 50 x 20 block notched `x < 10, z > 15`, its floor front edge rounded at the
//! block's height (20), then the notch's inner edge at more than the wall's height (the round
//! rolls on the wall's top edge). The floor round's cylinder ends the notch round's strip at
//! the front, and its whole surface crosses the strip a second time behind the floor round
//! (`y` about 40), off the round's face. That crossing used to end the strip too, short of the
//! back face (43437.088476 at 5.1 floor first, against 43495.089917 the other way). Both
//! orders now build the pin's body (its one after the other, in either order).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// `q` turned by `t` degrees about z.
fn turn(q: [f64; 3], t: f64) -> [f64; 3] {
    let (s, c) = scx_num::fmath::sin_cos(t.to_radians());
    [q[0] * c - q[1] * s, q[0] * s + q[1] * c, q[2]]
}

/// The block from `lo` of `size`, turned by `t` degrees about z.
fn block_turned(lo: [f64; 3], size: [f64; 3], t: f64) -> Brep {
    let o = turn(lo, t);
    let x = turn([1.0, 0.0, 0.0], t);
    let frame = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap();
    made::block(&frame, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

/// The block notched `x < 10, z > 15` through its depth.
fn notched() -> Brep {
    notched_at(50.0)
}

/// A `50 x d x 20` block notched `x < 10, z > 15` through its depth `d`.
fn notched_at(d: f64) -> Brep {
    notched_turned(d, 0.0)
}

/// [`notched_at`] turned by `t` degrees about z.
fn notched_turned(d: f64, t: f64) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let cut = block_turned([-1.0, -1.0, 15.0], [11.0, d + 2.0, 6.0], t);
    boolean(
        &block_turned([0.0; 3], [50.0, d, 20.0], t),
        &cut,
        BooleanOp::Subtract,
        &mut cx,
    )
    .unwrap()
    .body
}

/// The edge passing nearest `q`, within 0.1.
fn edge_at(b: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let near = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return f64::INFINITY;
        };
        (0..=400)
            .map(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 400.0;
                (curve.point(t) - q).length()
            })
            .fold(f64::INFINITY, f64::min)
    };
    let (d, e) = b
        .edges()
        .map(|e| (near(&e), e.id()))
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap();
    assert!(d < 0.1, "no edge at {q:?}: {d}");
    e
}

/// `b` with the edge at `q` rounded at `r`.
fn round(b: &Brep, q: [f64; 3], r: f64) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![edge_at(b, q)],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    blend(b, &[ask], &mut cx).unwrap().done.body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn full_clean(b: &Brep) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
}

const FLOOR_FRONT: [f64; 3] = [25.0, 0.0, 0.0];
const INNER: [f64; 3] = [10.0, 25.0, 15.0];

#[test]
fn a_notch_round_past_the_wall_beside_a_floor_round_at_the_height_builds_in_either_order() {
    // the pin's one after the other, either order (volumes to 1e-6)
    for (r, pin) in [(5.1, 43495.089917325), (6.0, 43579.612402965)] {
        let floor_first = round(&round(&notched(), FLOOR_FRONT, 20.0), INNER, r);
        let notch_first = round(&round(&notched(), INNER, r), FLOOR_FRONT, 20.0);
        for b in [&floor_first, &notch_first] {
            full_clean(b);
            assert_eq!(b.faces().count(), 8, "IN {r}");
            let v = vol(b);
            assert!((v - pin).abs() <= 1e-6, "IN {r}: {v} != the pin's {pin}");
        }
    }
}

/// Each edge `(q, r)` rounded in turn.
fn rounds(b: &Brep, seq: &[([f64; 3], f64)]) -> Brep {
    seq.iter().fold(b.clone(), |b, (q, r)| round(&b, *q, *r))
}

#[test]
fn a_deep_block_s_notch_round_beside_a_floor_round_builds_in_either_order() {
    // depth 80: the floor round's cylinder crosses the notch round's strip again at y about
    // 40, short of the middle of the strip's room (the old split station, 50); that crossing
    // ended the floor-first strip there and built 72104.394208. The pin's either way, and
    // the closed form's (72162.3957, composite Gauss quadrature)
    let (d, r, pin) = (80.0, 5.1, 72162.395677);
    let inner = [10.0, 0.5 * d, 15.0];
    let n = notched_at(d);
    for seq in [
        [(FLOOR_FRONT, 20.0), (inner, r)],
        [(inner, r), (FLOOR_FRONT, 20.0)],
    ] {
        let b = rounds(&n, &seq);
        full_clean(&b);
        assert_eq!(b.faces().count(), 8);
        let v = vol(&b);
        assert!((v - pin).abs() <= 1e-6, "{v} != the pin's {pin}");
    }
}

#[test]
fn a_notch_round_between_a_front_and_a_back_floor_round_builds_in_any_order() {
    // the floor's front and back edges rounded at the block's height: with both first, both
    // ends of the notch round's strip are cylinders whose surfaces cross the strip again off
    // their faces. Depth 90: two cut ends and an uncut middle (floor first built 77374.176952);
    // depth 50: the reaches 10 apart, the two ends meet half way. The closed form's (composite
    // Gauss quadrature, to about 2e-4)
    for (d, truth) in [(50.0, 39211.337029), (90.0, 77434.411371)] {
        let (front, back, inner) = (
            (FLOOR_FRONT, 20.0),
            ([25.0, d, 0.0], 20.0),
            ([10.0, 0.5 * d, 15.0], 5.1),
        );
        let n = notched_at(d);
        for seq in [
            [front, back, inner],
            [inner, front, back],
            [front, inner, back],
            [back, inner, front],
        ] {
            let b = rounds(&n, &seq);
            full_clean(&b);
            assert_eq!(b.faces().count(), 8, "depth {d}");
            let v = vol(&b);
            assert!(
                (v - truth).abs() <= 1e-3,
                "depth {d}: {v} != the closed form's {truth}"
            );
        }
    }
}

#[test]
fn a_turned_deep_block_s_notch_round_beside_a_floor_round_builds_as_unturned() {
    // the deep block above turned about z: the floor round's reach along the notch edge is
    // its face's own extent (20), whatever the turn. Read from the world box's corners it
    // grew with the turn (20 + 25 sin 2t less 0.64): at 18 degrees the strip's joint fell
    // past the cylinder's second crossing (y 40.0 to 40.64), and floor first cut a sliver
    // there (72161.238695, 11 faces, Full clean); at 45 degrees it refused. The unturned
    // body's volume either way
    let (d, r, pin) = (80.0, 5.1, 72162.395677);
    for t in [18.0, 45.0] {
        let inner = turn([10.0, 0.5 * d, 15.0], t);
        let front = turn(FLOOR_FRONT, t);
        let n = notched_turned(d, t);
        for seq in [[(front, 20.0), (inner, r)], [(inner, r), (front, 20.0)]] {
            let b = rounds(&n, &seq);
            full_clean(&b);
            assert_eq!(b.faces().count(), 8, "turn {t}");
            let v = vol(&b);
            assert!((v - pin).abs() <= 1e-6, "turn {t}: {v} != the pin's {pin}");
        }
    }
}

/// A rigid motion: `q` turned by `t` degrees about the unit axis `k`, then moved by `o`.
struct Moved {
    k: [f64; 3],
    t: f64,
    o: [f64; 3],
}

impl Moved {
    /// The direction `v` turned (Rodrigues).
    fn dir(&self, v: [f64; 3]) -> [f64; 3] {
        let (s, c) = scx_num::fmath::sin_cos(self.t.to_radians());
        let k = self.k;
        let kv = k[0] * v[0] + k[1] * v[1] + k[2] * v[2];
        let x = [
            k[1] * v[2] - k[2] * v[1],
            k[2] * v[0] - k[0] * v[2],
            k[0] * v[1] - k[1] * v[0],
        ];
        [0, 1, 2].map(|i| v[i] * c + x[i] * s + k[i] * kv * (1.0 - c))
    }

    /// The point `q` moved.
    fn at(&self, q: [f64; 3]) -> [f64; 3] {
        let r = self.dir(q);
        [r[0] + self.o[0], r[1] + self.o[1], r[2] + self.o[2]]
    }

    /// The block from `lo` of `size`, moved.
    fn block(&self, lo: [f64; 3], size: [f64; 3]) -> Brep {
        let (o, z, x) = (
            self.at(lo),
            self.dir([0.0, 0.0, 1.0]),
            self.dir([1.0, 0.0, 0.0]),
        );
        let frame = Frame::new(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(z[0], z[1], z[2]),
            Vec3::new(x[0], x[1], x[2]),
        )
        .unwrap();
        made::block(&frame, size.map(Length::from_mm), &Document::default())
            .unwrap()
            .body
    }

    /// A `50 x d x 20` block notched `x < 10, z > z0` through its depth, moved.
    fn notched(&self, d: f64, z0: f64) -> Brep {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let cut = self.block([-1.0, -1.0, z0], [11.0, d + 2.0, 21.0 - z0]);
        boolean(
            &self.block([0.0; 3], [50.0, d, 20.0]),
            &cut,
            BooleanOp::Subtract,
            &mut cx,
        )
        .unwrap()
        .body
    }
}

/// No motion.
const STILL: Moved = Moved {
    k: [0.0, 0.0, 1.0],
    t: 0.0,
    o: [0.0; 3],
};

/// `b` with the edge at `q` rounded at `r`, or the blend's refusal.
fn try_round(b: &Brep, q: [f64; 3], r: f64) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![edge_at(b, q)],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    blend(b, &[ask], &mut cx).map(|x| x.done.body)
}

#[test]
fn a_notch_round_past_a_low_floor_round_reaching_into_its_face_is_refused_floor_first() {
    // row PF3472 (order-review-3 (c)): the notch's floor at 7 and the floor round at 8, so
    // the notch round (13.1, past the wall's height 13) has its strip's front end on the
    // floor round's cylinder, and the strip's part on that end keeps a face on the cylinder
    // spanning y 44..60 against the end's window 52..67.87 at depth 80, a crossing with no
    // vertex at the edge's end: the end guard (`on_end_faces`, row PF3524) sends it to the
    // routed path, which refuses as the pin does
    // (`TooLarge` 0.99999; scx names 9.99, which it builds). Without the guard it built 51989.090767 / 69389.090767, 10
    // faces, Full clean, short of the notch-first body. Notch first builds the pin's
    // (53476.778016 / 71531.273461, 9 faces, valid)
    for (d, pin) in [(60.0, 53476.778016), (80.0, 71531.273461)] {
        let n = STILL.notched(d, 7.0);
        let (front, inner) = (FLOOR_FRONT, [10.0, 0.5 * d, 7.0]);
        let floor = round(&n, front, 8.0);
        let refused = try_round(&floor, inner, 13.1);
        let Err(InsertError::TooLarge { fits, .. }) = refused else {
            panic!("depth {d}: {:?}", refused.map(|b| vol(&b)));
        };
        assert!((fits - 9.99).abs() < 1e-6, "depth {d}: {fits}");
        // the floor is 10 wide, so a round up to 10 fits; its strip past height 1 ends on the
        // front face above the floor round (the pin names 0.99999, where it would first reach
        // that face). It adds its section `(1 - pi / 4) r^2` over the depth, less what the
        // floor round takes off its front below height 1
        for r in [0.9, 5.0, fits] {
            let b = try_round(&floor, inner, r).unwrap();
            full_clean(&b);
            let off = |h: f64| {
                let (x, y) = (r - h, h - 1.0);
                (r - (r * r - x * x).max(0.0).sqrt()) * (8.0 - (64.0 - y * y).sqrt())
            };
            // midpoints in `s`, `h = s^2`: smooth at the strip's foot, `h = 0`
            let (top, n) = (r.min(1.0).sqrt(), 20_000);
            let ds = top / f64::from(n);
            let front: f64 = (0..n)
                .map(|i| (f64::from(i) + 0.5) * ds)
                .map(|s| off(s * s) * 2.0 * s * ds)
                .sum();
            let want = (1.0 - core::f64::consts::PI / 4.0) * r * r * d - front;
            let added = vol(&b) - vol(&floor);
            assert!(
                (added - want).abs() < 1e-6,
                "depth {d}, {r}: {added}, not {want}"
            );
        }
        let b = round(&round(&n, inner, 13.1), front, 8.0);
        full_clean(&b);
        assert_eq!(b.faces().count(), 9, "depth {d}");
        let v = vol(&b);
        assert!((v - pin).abs() <= 1e-6, "depth {d}: {v} != the pin's {pin}");
    }
}

/// `floor` with its radius-20 round's cylinder written as its exact NURBS image over the
/// whole turn, the face's pcurves refitted.
fn written_as_nurbs(floor: Brep) -> Brep {
    let cyl: Vec<_> = floor
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 20.0).abs() < 1e-9))
        .map(|f| (f.id(), f.uv_box().unwrap()))
        .collect();
    assert_eq!(cyl.len(), 1);
    let mut draft = floor.into_draft();
    let doc = Document::default();
    for (id, uv) in &cyl {
        // the face's quarter turn (u is the arc length, radius 20) widened to the whole
        let tau = 20.0 * std::f64::consts::TAU;
        let whole = Extent2d::from_corners(
            Point2::new(uv.min().x - 0.125 * tau, uv.min().y),
            Point2::new(uv.max().x + 0.625 * tau, uv.max().y),
        )
        .unwrap();
        let face = draft.face_mut(*id).unwrap();
        let image = face.surface.to_nurbs(&whole).unwrap();
        face.surface = Surface::Nurbs(Arc::new(image));
        draft
            .write_pcurves_fitting(
                *id,
                &doc,
                Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
    }
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// PF4669: the faces of `b` (built on a floor round written as NURBS) and how many lie on
/// the floor round's radius-20 cylinder. The blend's Boolean reads the floor round's net as
/// its cylinder (as the pin's merge copy does) and frames it at the net's own seam; a piece
/// of the floor the notch round's work cuts from the net before that read is not on a surface
/// equal to it when the merge runs, so it stays a face of its own on the same cylinder: the
/// analytic twin's 8 faces and one more, the volume the pin's. Owed: row `PF4713` (the merge to
/// join a net with the analytic it reads as, back to the pin's 8 faces).
fn nurbs_floor_faces(b: &Brep) -> (usize, usize) {
    let on_floor = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 20.0).abs() < 1e-6))
        .count();
    (b.faces().count(), on_floor)
}

#[test]
fn a_notch_round_beside_a_floor_round_written_as_nurbs_builds_turned_as_unturned() {
    // row PF3472: the floor round's cylinder written as its exact NURBS image over the
    // whole turn, so the notch round's front end is a NURBS face (`Reach::Within`) whose
    // surface crosses the strip again behind the round, off the face, as the cylinder's
    // does. Its reach is read in a frame along the edge (`span_along`), the same whatever
    // the turn: on world coordinates, turned 18 degrees about z, it read too far and the
    // notch round refused `Unrolled`/`Concave`. Depth 80: the pin's volume for the
    // cylinder (72162.395677), 8 faces (9 since PF4669, [`nurbs_floor_faces`]), Full clean,
    // each turn
    let (d, r, pin) = (80.0, 5.1, 72162.395677);
    for (k, t) in [
        ([0.0, 0.0, 1.0], 0.0),
        ([0.0, 0.0, 1.0], 18.0),
        ([0.0, 0.0, 1.0], 45.0),
        ([0.6, 0.0, 0.8], 37.0),
    ] {
        let m = Moved { k, t, o: [0.0; 3] };
        let floor = written_as_nurbs(round(&m.notched(d, 15.0), m.at(FLOOR_FRONT), 20.0));
        let b = round(&floor, m.at([10.0, 0.5 * d, 15.0]), r);
        full_clean(&b);
        assert_eq!(nurbs_floor_faces(&b), (9, 2), "turn {t} about {k:?}");
        let v = vol(&b);
        assert!(
            (v - pin).abs() <= 1e-6,
            "turn {t} about {k:?}: {v} != the pin's {pin}"
        );
    }
}

#[test]
fn a_notch_round_between_two_floor_rounds_far_from_the_origin_is_full_clean() {
    // row PF3473 (order-review-3 (b)): the depth-60 block with both floor rounds turned 18
    // degrees about y and moved to (1e5, -3e4, 7e4). The back floor round's crossing with
    // the notch round, traced loose there, is refitted by Hermite spans (`Owed::TracedSpan`);
    // its guide closed on the back face's node with a speck span 6.4e-12 long whose
    // derivative was a coordinate rounding over that length (9.6 times the branch's speed),
    // and the last Hermite span overshot the end and came back along the crossing: the right
    // volume but a `CurveShape` (test 14, radius) finding. The refit now reads the end's
    // derivative where the guide leaves the speck. The pin's (48767.105488, valid) in every
    // order, as at the origin
    let m = Moved {
        k: [0.0, 1.0, 0.0],
        t: 18.0,
        o: [1e5, -3e4, 7e4],
    };
    let d = 60.0;
    let n = m.notched(d, 15.0);
    let (front, back, inner) = (
        (m.at(FLOOR_FRONT), 20.0),
        (m.at([25.0, d, 0.0]), 20.0),
        (m.at([10.0, 0.5 * d, 15.0]), 5.1),
    );
    for seq in [
        [front, inner, back],
        [back, inner, front],
        [inner, front, back],
    ] {
        let b = rounds(&n, &seq);
        full_clean(&b);
        assert_eq!(b.faces().count(), 8);
        let v = vol(&b);
        assert!((v - 48767.105488).abs() <= 2e-6, "{v}");
    }
}

/// The unit vector along `v`.
fn unit(v: [f64; 3]) -> [f64; 3] {
    let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    v.map(|x| x / n)
}

#[test]
fn a_notch_round_after_a_floor_round_far_from_the_origin_builds_as_at_the_origin() {
    // row PF3516 (order-far-1's sweep): floor round first, then the notch round, the block
    // turned and moved to (1e5, -3e4, 7e4). The notch round's rim leaves the notch's floor
    // tangent to it at its start vertex; there its height above the floor plane (1.1e-11 at
    // 1.17e-5 on) meets the rounding of its coordinates, and the curve-plane search read a
    // root there, a hair past the reach from the start, as a grazing crossing of its own
    // (PF1085). That point split the floor's edge but not the notch's, and the region's
    // union refused `Unsupported(Nurbs { site: AfterFoot })` (the blend `Off`/`Concave`).
    // A root past an end that lies on the surface to rounding is that end's now. Each
    // builds the pin's body (valid, the truth's volume to 1e-6), as at the origin.
    // (axis, angle, depth, notch floor, notch round, the order by index: the front floor
    // round 0, the notch round 1, the back floor round 2;
    // the truth's volume)
    struct Far(
        &'static str,
        [f64; 3],
        f64,
        f64,
        f64,
        f64,
        &'static [usize],
        f64,
    );
    let cases = [
        Far(
            "y",
            [0.0, 1.0, 0.0],
            18.0,
            80.0,
            14.0,
            6.1,
            &[0, 1],
            71560.013686,
        ),
        Far(
            "-2,1,5",
            [-2.0, 1.0, 5.0],
            18.0,
            80.0,
            12.0,
            8.1,
            &[0, 1],
            70462.969012,
        ),
        Far(
            "1,2,3",
            [1.0, 2.0, 3.0],
            120.0,
            90.0,
            15.0,
            6.5,
            &[0, 2, 1],
            77660.097253,
        ),
    ];
    for Far(name, k, t, d, z0, r, order, want) in cases {
        let m = Moved {
            k: unit(k),
            t,
            o: [1e5, -3e4, 7e4],
        };
        let n = m.notched(d, z0);
        let all = [
            (m.at(FLOOR_FRONT), 20.0),
            (m.at([10.0, 0.5 * d, z0]), r),
            (m.at([25.0, d, 0.0]), 20.0),
        ];
        let seq: Vec<_> = order.iter().map(|&i| all[i]).collect();
        let b = rounds(&n, &seq);
        full_clean(&b);
        assert_eq!(b.faces().count(), 8);
        let v = vol(&b);
        assert!((v - want).abs() <= 2e-6, "{name} {t}: {v} != {want}");
    }
}

#[test]
fn a_notch_round_beside_a_nurbs_floor_round_far_from_the_origin_builds_as_at_the_origin() {
    // row PF3547 (reach-safe-1's PF3525): the depth-50 block, its floor round's cylinder
    // written as its exact NURBS image, turned 120 degrees about (1, 2, 3) or (0.6, 0, 0.8)
    // and moved to (1e5, -3e4, 7e4). The notch round's strip is cut right (two parts, one
    // lump); its region's union refused `Unsupported(Nurbs { operand: Operand(1), at:
    // Edge(30), site: AfterFoot })`, behind it imprint's `Piece` defect on operand 0's edge
    // 46: the far-offset rounding root of PF3516 (a root past a curve's end on a plane to
    // rounding is the end's), which this shape reaches too. The analytic twin's body, the
    // pin's (43495.089917), 8 faces (9 since PF4669, [`nurbs_floor_faces`]), Full clean, as
    // at the origin
    let (d, r, pin) = (50.0, 5.1, 43495.089917);
    for k in [[1.0, 2.0, 3.0], [0.6, 0.0, 0.8]] {
        let m = Moved {
            k: unit(k),
            t: 120.0,
            o: [1e5, -3e4, 7e4],
        };
        let floor = written_as_nurbs(round(&m.notched(d, 15.0), m.at(FLOOR_FRONT), 20.0));
        let b = round(&floor, m.at([10.0, 0.5 * d, 15.0]), r);
        full_clean(&b);
        assert_eq!(nurbs_floor_faces(&b), (9, 2), "about {k:?}");
        let v = vol(&b);
        assert!(
            (v - pin).abs() <= 1e-6,
            "about {k:?}: {v} != the pin's {pin}"
        );
    }
}
