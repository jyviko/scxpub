// Written for solidcorex. Apache-2.0.
//! Two parallel rods sunk a hair into each other, a seam of one or both standing in the lens
//! they share (PF6253).
//!
//! The walls cross in two lines, at the zone's depth 1.4e-2 apart, and between them each wall is
//! within the resolution of the other. Where a cylinder's seam stands is the chart's choice:
//! every operation, in both orders, gives the lens its closed form gives (two circular segments
//! over the common height), whatever way either rod is turned about its own axis.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made;

/// A rod standing at `(x, 0)` from `z` up by `h`, its seam `turn` radians round from `+x`.
#[derive(Clone, Copy)]
struct Rod {
    x: f64,
    r: f64,
    z: f64,
    h: f64,
    turn: f64,
    /// Whether each cap's plane has its frame at a corner of the cap's box, x along +-y, as a
    /// flat cap laid over a rod's end gives it, not at the rod's axis.
    boxed: bool,
}

impl Rod {
    fn body(self, doc: Document) -> Brep {
        let frame = Frame::new(
            Point3::new(self.x, 0.0, self.z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(fmath::cos(self.turn), fmath::sin(self.turn), 0.0),
        )
        .unwrap();
        let rod = made::cylinder(
            &frame,
            Length::from_mm(self.r),
            Length::from_mm(self.h),
            &doc,
        )
        .unwrap();
        if !self.boxed {
            return rod.body;
        }
        // The corner of a square a tenth past the rim, its half side carried by sqrt 2; the
        // plane leans by a rounding, which a cap fitted through its corners has.
        let s = self.r * 1.1 * core::f64::consts::SQRT_2;
        let lean = 4.567_541_697_989_161e-16;
        let mut draft = rod.body.into_draft();
        for (id, z, up) in [
            (rod.faces.top, self.z + self.h, 1.0),
            (rod.faces.bottom, self.z, -1.0),
        ] {
            let plane = Frame::new(
                Point3::new(self.x + s, -s, z),
                Vec3::new(lean, -lean, up),
                if up > 0.0 {
                    Vec3::new(0.0, 1.0, lean)
                } else {
                    Vec3::new(-1.0, 0.0, -lean)
                },
            )
            .unwrap();
            let plane = Surface::Plane(Plane::new(plane));
            let rim: Vec<_> = draft
                .face(id)
                .unwrap()
                .uses()
                .map(|u| (u.edge().unwrap().id(), u.sense()))
                .collect();
            let loops = draft.exact_loops(&plane, &[rim], &doc).unwrap();
            let cap = draft.face_mut(id).unwrap();
            cap.surface = plane;
            cap.loops = loops;
        }
        draft.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    fn volume(self) -> f64 {
        core::f64::consts::PI * self.r * self.r * self.h
    }
}

/// The area the two rods' circles share: for each, the segment past the common chord, its
/// sagitta `s = (r + q - d)(q + d - r) / 2d` (`q` the other radius), so its half angle `t` has
/// `sin(t / 2)^2 = s / 2r`, and its area `r^2 (2t - sin 2t) / 2` summed as a series (`2t` is a
/// few thousandths: the difference taken directly would lose ten digits).
fn shared_area(p: Rod, q: Rod) -> f64 {
    let d = (q.x - p.x).abs();
    let depth = p.r + q.r - d;
    let segment = |r: f64, q: f64| {
        let s = depth * (q + d - r) / (2.0 * d);
        let t = 4.0 * fmath::asin((s / (2.0 * r)).sqrt());
        r * r / 2.0
            * (fmath::powi(t, 3) / 6.0 - fmath::powi(t, 5) / 120.0 + fmath::powi(t, 7) / 5040.0)
    };
    segment(p.r, q.r) + segment(q.r, p.r)
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-13).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// What is wrong with the operation on `p` and `q`, whose walls cross: nothing where it gives
/// one clean solid of the closed form's volume that names and records nothing lost.
fn wrong(p: Rod, q: Rod, op: BooleanOp) -> Option<String> {
    let doc = Document::default();
    let common = (p.z + p.h).min(q.z + q.h) - p.z.max(q.z);
    let lens = shared_area(p, q) * common;
    off_by(
        [(&p.body(doc), p.volume()), (&q.body(doc), q.volume())],
        lens,
        op,
    )
}

/// What is wrong with the operation on the two bodies, each with its volume, that share `lens`
/// ([`wrong`]).
fn off_by([(a, va), (b, vb)]: [(&Brep, f64); 2], lens: f64, op: BooleanOp) -> Option<String> {
    let doc = Document::default();
    let (want, tol) = match op {
        BooleanOp::Union => (va + vb - lens, 1e-8),
        BooleanOp::Subtract => (va - lens, 1e-8),
        BooleanOp::Intersect => (lens, lens * 1e-7),
    };
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = match boolean(a, b, op, &mut cx) {
        Ok(done) => done,
        Err(e) => return Some(format!("{e:?}").chars().take(160).collect()),
    };
    let body = &done.body;
    let solids = body.regions().filter(|r| r.is_solid()).count();
    if solids != 1 {
        return Some(format!("{solids} solids, removed {:?}", body.removed()));
    }
    let v = volume(body);
    if (v - want).abs() > tol {
        return Some(format!(
            "volume {v:.12} for {want:.12} (off {:e}), removed {:?}",
            v - want,
            body.removed()
        ));
    }
    let named = done
        .report
        .warnings
        .iter()
        .any(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }));
    if named || !body.removed().is_empty() {
        return Some(format!("a loss named: {:?}", body.removed()));
    }
    scx_check::contract(body, &mut cx, Contacts::Refused)
        .err()
        .map(|e| format!("{e:?}").chars().take(160).collect())
}

/// Every operation on the two rods in both orders, each failure on a line.
fn sweep(rods: impl IntoIterator<Item = (Rod, Rod)>) {
    let mut bad = Vec::new();
    let mut run = 0;
    for (p, q) in rods {
        for (name, op) in [
            ("union", BooleanOp::Union),
            ("intersect", BooleanOp::Intersect),
            ("subtract", BooleanOp::Subtract),
        ] {
            for (order, a, b) in [("ab", p, q), ("ba", q, p)] {
                run += 1;
                if let Some(why) = wrong(a, b, op) {
                    bad.push(format!(
                        "depth {:.3e} r {} {} z {} {} turns {:e} {:e} {name} {order}: {why}",
                        p.r + q.r - (q.x - p.x),
                        p.r,
                        q.r,
                        p.z,
                        q.z,
                        p.turn,
                        q.turn - core::f64::consts::PI
                    ));
                }
            }
        }
    }
    assert!(
        bad.is_empty(),
        "{} of {run} wrong:\n{}",
        bad.len(),
        bad.join("\n")
    );
}

/// The first rod at `x = 26`, the second sunk `depth` into it, each turned so its seam stands
/// `turns` radians round from the line of centres.
fn rods(depth: f64, r: [f64; 2], turns: [f64; 2], z: [f64; 2], h: [f64; 2]) -> (Rod, Rod) {
    let rod = |i: usize, x: f64, turn: f64| Rod {
        x,
        r: r[i],
        z: z[i],
        h: h[i],
        turn,
        boxed: false,
    };
    (
        rod(0, 26.0, turns[0]),
        rod(
            1,
            26.0 + r[0] + r[1] - depth,
            core::f64::consts::PI + turns[1],
        ),
    )
}

/// The half angle the lens spans on the first rod.
fn half_angle(depth: f64, r: [f64; 2]) -> f64 {
    let d = r[0] + r[1] - depth;
    2.0 * fmath::asin((depth * (r[1] + d - r[0]) / (4.0 * d * r[0])).sqrt())
}

#[test]
fn a_seam_in_the_lens_changes_nothing() {
    sweep(
        [1e-5, 1.05e-5, 1.2e-5, 1.5e-5]
            .into_iter()
            .flat_map(|depth| {
                [
                    [0.0, 1.0],
                    [5e-4, 1.0],
                    [-1e-3, 1.0],
                    [1.0, 1e-3],
                    [0.0, 0.0],
                    [1e-3, -5e-4],
                    [1e-3, 1e-3],
                    // The two seams nearer each other than the resolution, a hair of lens between.
                    [1e-3, -1e-3],
                    // Just outside the lens, within the resolution of the other wall.
                    [2e-3, 1.0],
                    [1.0, -2e-3],
                ]
                .map(|turns| rods(depth, [5.0; 2], turns, [-30.0; 2], [60.0; 2]))
            }),
    );
}

/// A seam a hair past the merge's reach of a crossing (2e-6 radians along the wall) is its own
/// line beside it, on either side of the crossing. Within the reach it is that crossing's, not
/// built yet (PF6253, second slice).
#[test]
fn a_seam_just_past_a_crossing_s_reach_stands_beside_it() {
    let depth = 1e-5;
    let at = half_angle(depth, [5.0; 2]);
    sweep(
        [2.1e-6, -2.1e-6, 1e-5, -1e-5]
            .into_iter()
            .flat_map(|off| [[at + off, 1.0], [1.0, -at + off], [at + off, at + off]])
            .map(|turns| rods(depth, [5.0; 2], turns, [-30.0; 2], [60.0; 2])),
    );
}

#[test]
fn a_seam_in_the_lens_of_unequal_and_staggered_rods_changes_nothing() {
    let depth = 1.1e-5;
    sweep(
        [[0.0, 1.0], [1.0, 1e-3], [5e-4, 5e-4]]
            .into_iter()
            .flat_map(|turns| {
                [
                    rods(depth, [5.0, 2.0], turns, [-30.0; 2], [60.0; 2]),
                    rods(depth, [5.0; 2], turns, [-30.0, -10.0], [60.0, 20.0]),
                    rods(depth, [5.0; 2], turns, [-30.0, 0.0], [60.0; 2]),
                ]
            }),
    );
}

/// Rods sunk by exactly the zone, one running past the other's ends, a seam of the longer in the
/// lens: the seam runs through the other rod's caps between the two lines, and each cap's own rim
/// there, inside the longer rod, lies on no wall of it.
#[test]
fn a_longer_rod_s_seam_in_the_lens_runs_through_the_shorter_one_s_caps() {
    let depth = 1e-5;
    let pairs = [
        // Three faces of each. Edges: the longer rod's two rims and its seam's two pieces, the
        // other's two rims, the two lines, and at each end the wall's arc in the seam's two pieces.
        (
            rods(depth, [5.0; 2], [0.0, 1.0], [-30.0, -10.0], [60.0, 20.0]),
            [6, 12],
        ),
        // Flush at the top, one face there. Edges: the longer rod's lower rim and its seam below
        // the lens, the other's lower rim, the two lines, that end's arc in the seam's two pieces,
        // and the top's two arcs. The short rod's seam parts one open wall and goes.
        // 0.2 of the lens's half angle.
        (
            rods(
                depth,
                [5.0; 2],
                [1.0, 2.828_427_360_332_161e-4],
                [-30.0, -50.0],
                [60.0, 80.0],
            ),
            [5, 9],
        ),
    ];
    sweep(pairs.map(|(rods, _)| rods));
    let doc = Document::default();
    for ((p, q), want) in pairs {
        let (a, b) = (p.body(doc), q.body(doc));
        for (x, y) in [(&a, &b), (&b, &a)] {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = boolean(x, y, BooleanOp::Union, &mut cx).unwrap().body;
            assert_eq!([got.faces().count(), got.edges().count()], want);
        }
    }
}

/// The two walls parted into strips by planes through their axes, the lens within one strip of
/// each and a seam in it or away: more edges on the same solids. A wall parted at its seam in the
/// lens has one line on each side of it, on a face that does not hold the middle of the lens.
///
/// Not asked: what the rods share where both have a seam in the lens. Two pieces of the parted walls
/// there are nowhere the resolution apart, and most such common parts are refused by name
/// (`ThinnerThanResolution`) though the lens as a whole is as deep as the resolution.
#[test]
fn walls_parted_into_many_faces_share_the_same_lens() {
    let doc = Document::default();
    let parted = |r: Rod| {
        let whole = r.body(doc);
        let wall = whole
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        let planes: Vec<Surface> = (0..8)
            .map(|k| {
                let turn = 0.05 + core::f64::consts::PI * f64::from(k) / 8.0;
                let frame = Frame::new(
                    Point3::new(r.x, 0.0, 0.0),
                    Vec3::new(-fmath::sin(turn), fmath::cos(turn), 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                )
                .unwrap();
                Surface::Plane(Plane::new(frame))
            })
            .collect();
        let tools: Vec<Tool<'_>> = planes.iter().map(Tool::Surface).collect();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        split_faces(&whole, &[wall], &tools, &mut cx).unwrap().body
    };
    let mut bad = Vec::new();
    for depth in [1e-5, 1.2e-5] {
        for turns in [
            [1.0, 1.0],
            [0.0, 1.0],
            [1e-3, -5e-4],
            [1e-3, 5e-4],
            [1e-3, -1e-3],
        ] {
            let both = turns.iter().all(|t| *t < 0.5);
            for (z, h) in [
                ([-30.0; 2], [60.0; 2]),
                ([-30.0, -10.0], [60.0, 20.0]),
                ([-30.0, -50.0], [60.0, 80.0]),
            ] {
                let (p, q) = rods(depth, [5.0; 2], turns, z, h);
                let lens = shared_area(p, q) * h[1].min(h[0]);
                let (a, b) = (parted(p), parted(q));
                let (a, b) = ((&a, p.volume()), (&b, q.volume()));
                for op in [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract] {
                    if both && op == BooleanOp::Intersect {
                        continue;
                    }
                    for (order, two) in [("ab", [a, b]), ("ba", [b, a])] {
                        if let Some(why) = off_by(two, lens, op) {
                            bad.push(format!("{depth:e} {turns:?} {h:?} {op:?} {order}: {why}"));
                        }
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
}

/// The same rods with their caps' planes framed at a corner of the cap's box: where a plane's
/// frame stands is the chart's choice as a seam's place is, and the flush caps share the lens's
/// ends whichever way it lies. (The pin's `two_cylinders_overlapping_by_up_to_the_tolerance_
/// unite_as_touching`, its rods both with their seams at +x, is one of these.)
#[test]
fn a_cap_s_frame_changes_nothing() {
    sweep(
        [1e-5, 1.2e-5]
            .into_iter()
            .flat_map(|depth| {
                [
                    [0.0, 0.0],
                    [0.0, core::f64::consts::PI],
                    [0.0, 1.0],
                    [1.0, 1.0],
                ]
                .map(|turns| rods(depth, [5.0; 2], turns, [-30.0; 2], [60.0; 2]))
            })
            .flat_map(|(p, q)| {
                [[true, true], [true, false], [false, true]]
                    .map(|[a, b]| (Rod { boxed: a, ..p }, Rod { boxed: b, ..q }))
            }),
    );
}

/// A rod with its top edge chamfered, sunk into a plain one by the zone, their seams away from
/// the lens: the chamfer starts at the lens's end, and every operation keeps the lens's volume.
#[test]
fn a_chamfered_rod_shares_the_same_lens() {
    let (p, q) = rods(1e-5, [5.0; 2], [1.0; 2], [-30.0; 2], [60.0; 2]);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let top = made::cone(
        &Frame::new(
            Point3::new(p.x, 0.0, p.z + p.h),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(fmath::cos(p.turn), fmath::sin(p.turn), 0.0),
        )
        .unwrap(),
        [p.r, 4.0].map(Length::from_mm),
        Length::from_mm(1.0),
        &doc,
    )
    .unwrap()
    .body;
    let a = boolean(&p.body(doc), &top, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let b = q.body(doc);
    // the frustum's volume: pi h (R^2 + R r + r^2) / 3
    let whole = p.volume() + core::f64::consts::PI * 61.0 / 3.0;
    let lens = shared_area(p, q) * p.h;
    for (x, y, op, want, tol) in [
        (&a, &b, BooleanOp::Union, whole + q.volume() - lens, 1e-8),
        (&b, &a, BooleanOp::Union, whole + q.volume() - lens, 1e-8),
        (&a, &b, BooleanOp::Intersect, lens, lens * 1e-7),
        (&b, &a, BooleanOp::Intersect, lens, lens * 1e-7),
        (&a, &b, BooleanOp::Subtract, whole - lens, 1e-8),
        (&b, &a, BooleanOp::Subtract, q.volume() - lens, 1e-8),
    ] {
        let got = boolean(x, y, op, &mut cx).unwrap();
        let v = volume(&got.body);
        assert!((v - want).abs() <= tol, "{op:?}: {v} for {want}");
        scx_check::contract(&got.body, &mut cx, Contacts::Refused).unwrap();
    }
}

/// What the rods share is their two walls between the two lines and the two flat ends, however
/// thin: four faces on six edges (two lines, two arcs at each end), with the caps framed either way.
/// Volume and contract alone also pass a lens whose ends were closed onto their rims.
#[test]
fn the_lens_keeps_its_two_flat_ends() {
    let doc = Document::default();
    for depth in [1e-5, 1.2e-5] {
        for boxed in [false, true] {
            let (p, q) = rods(depth, [5.0; 2], [1.0; 2], [-30.0; 2], [60.0; 2]);
            let [a, b] = [p, q].map(|r| Rod { boxed, ..r }.body(doc));
            for (x, y) in [(&a, &b), (&b, &a)] {
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let got = boolean(x, y, BooleanOp::Intersect, &mut cx).unwrap().body;
                let flat = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Plane(_));
                let count = [
                    got.faces().filter(|f| flat(f)).count(),
                    got.faces().filter(|f| !flat(f)).count(),
                    got.edges().count(),
                ];
                assert_eq!(count, [2, 2, 6], "depth {depth:e} boxed {boxed}");
            }
        }
    }
}

/// The first rod's top cut in two faces by the chord through one corner of the lens, square to the
/// line of centres' plane: the smaller face touches the lens at that corner alone, though its rim and
/// the other rod's cap's both run through it, and the larger holds the whole lens's end.
#[test]
fn a_cap_split_at_a_corner_of_the_lens_changes_nothing() {
    let doc = Document::default();
    let mut bad = Vec::new();
    for depth in [1e-5, 1.2e-5] {
        for turns in [[1.0, 1.0], [0.0, 1.0], [1e-3, -5e-4]] {
            let (p, q) = rods(depth, [5.0; 2], turns, [-30.0; 2], [60.0; 2]);
            let half = (q.x - p.x) / 2.0;
            let chord = Frame::new(
                Point3::new(p.x, ((p.r - half) * (p.r + half)).sqrt(), 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let chord = Surface::Plane(Plane::new(chord));
            let (whole, b) = (p.body(doc), q.body(doc));
            let top = whole
                .faces()
                .find(|f| {
                    f.uses().all(|u| {
                        u.edge()
                            .ends()
                            .iter()
                            .all(|&v| whole.vertex(v).unwrap().point().z > 0.0)
                    })
                })
                .unwrap()
                .id();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let a = split_faces(&whole, &[top], &[Tool::Surface(&chord)], &mut cx)
                .unwrap()
                .body;
            assert_eq!(a.faces().count(), whole.faces().count() + 1);
            let lens = shared_area(p, q) * p.h;
            let (a, b) = ((&a, p.volume()), (&b, q.volume()));
            for op in [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract] {
                for (order, two) in [("ab", [a, b]), ("ba", [b, a])] {
                    if let Some(why) = off_by(two, lens, op) {
                        bad.push(format!("{depth:e} {turns:?} {op:?} {order}: {why}"));
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
}
