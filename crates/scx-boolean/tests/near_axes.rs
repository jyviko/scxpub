// Written for solidcorex. Apache-2.0.
//! Two rods 20 long, of radius 3 and `3 + dr`, crossing at their middles on axes a hair of an
//! angle apart (PF7179): each axis leans `lean` from z, their leans turned 45 degrees.
//!
//! Where the radii differ the walls' two branches pass `2 sqrt(6 dr / s)` apart at the sides,
//! `s` the sine of the axes' angle: 0.08 mm for `dr` 1e-7 at a lean of 4.5e-4. Read as crossing
//! there, the pair was refused ("a component took two answers"). The volumes are an integral
//! outside the kernel (rays from the common centre, composite Gauss, good to `slack`). The pin
//! refuses the union from a lean of 4.5e-5 down at `dr` 1e-7 and 1e-5, and all of 1e-5.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::{FRAC_PI_4, PI};
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Finding, Undecided};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::cylinder;

/// `lean`, `dr`, the union's volume, the common part's, and how good the two are.
const TRUTH: [[f64; 5]; 23] = [
    [0.0045, 1e-9, 567.673_807_034, 563.299_548_635, 5e-7],
    [0.0045, 1e-7, 567.673_825_736, 563.299_567_256, 5e-7],
    [0.0045, 1e-5, 567.675_697_665, 563.301_427_545, 5e-7],
    [0.0045, 1e-3, 567.872_727_117, 563.477_682_125, 5e-7],
    [4.5e-4, 1e-9, 565.705_692_298, 565.267_663_371, 5e-8],
    [4.5e-4, 1e-7, 565.705_710_965, 565.267_682_027, 5e-8],
    [4.5e-4, 1e-5, 565.707_591_465, 565.269_533_744, 5e-8],
    [4.5e-4, 1e-3, 565.953_958_015, 565.396_451_227, 5e-8],
    [4.5e-4, 1e-10, 565.705_692_128, 565.267_663_202, 5e-8],
    // Within a point's rounding at x = 2000; from the two above, the volume's rate in `dr` 187 and 188.
    [4.5e-4, 1e-12, 565.705_692_110, 565.267_663_184, 5e-8],
    [4.5e-5, 1e-7, 565.508_600_978, 565.464_792_013, 5e-9],
    [4.5e-5, 1e-5, 565.510_566_973, 565.466_558_237, 5e-9],
    [4.5e-5, 1e-3, 565.864_971_323, 565.485_437_920, 5e-9],
    [1e-5, 1e-11, 565.491_545_365, 565.481_809_931, 5e-9],
    [1e-5, 1e-9, 565.491_545_551, 565.481_810_118, 5e-9],
    [1e-5, 1e-7, 565.491_564_282, 565.481_828_710, 5e-9],
    [1e-5, 1e-5, 565.493_761_750, 565.483_363_460, 5e-9],
    [1e-5, 1e-3, 565.864_007_120, 565.486_402_122, 5e-9],
    // Either side of two tolerances, where the trace takes over from the closed form. Not here, as it
    // is refused by either curve: a lean of 1e-5 with `dr` 1.95e-5 to 2.7e-5 (`pcurve_loop_winds`).
    [0.0045, 1.99e-5, 567.677_572_634, 563.303_284_806, 5e-7],
    [0.0045, 2.01e-5, 567.677_610_541, 563.303_322_298, 5e-7],
    [4.5e-4, 1.99e-5, 565.709_494_674, 565.271_362_766, 5e-8],
    [4.5e-4, 2.01e-5, 565.709_533_335, 565.271_399_504, 5e-8],
    [4.5e-5, 1.99e-5, 565.512_681_253, 565.468_176_188, 5e-9],
];

fn rod(lean: f64, turn: f64, r: f64, x: f64, doc: Document) -> Brep {
    let z = Vec3::new(lean.sin() * turn.cos(), lean.sin() * turn.sin(), lean.cos());
    let ex = Vec3::new(
        lean.cos() * turn.cos(),
        lean.cos() * turn.sin(),
        -lean.sin(),
    );
    let f = Frame::new(Point3::new(x, 0.0, 0.0) - z * 10.0, z, ex).unwrap();
    cylinder(&f, Length::from_mm(r), Length::from_mm(20.0), &doc)
        .unwrap()
        .body
}

/// `body` with its walls as their NURBS images, in the same uv (as `nurbs.rs`'s `twin`).
fn nets(body: &Brep) -> Brep {
    let snap = |x: f64, to: f64| if (x - to).abs() < 1e-12 { to } else { x };
    let swaps: Vec<(FaceId, Surface)> = body
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(|f| {
            let b = f.uv_box().unwrap();
            let over = Extent2d::from_bounds(
                snap(b.x_interval().min(), 0.0),
                snap(b.y_interval().min(), 0.0),
                snap(b.x_interval().max(), 1.0),
                snap(b.y_interval().max(), 1.0),
            )
            .unwrap();
            let image = f.surface().to_nurbs(&over).unwrap();
            (f.id(), Surface::Nurbs(Arc::new(image)))
        })
        .collect();
    let mut draft = body.clone().into_draft();
    for (id, s) in swaps {
        draft.face_mut(id).unwrap().surface = s;
    }
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// Whether `f` is a place where both walls and both rims' planes pass within the resolution of
/// one point: at the rods' ends on the axes' common normal, where the wall's crescent and the
/// end's, both left by a subtraction, meet in one vertex.
fn pinch(body: &Brep, f: &Finding, [lean, dr]: [f64; 2], x: f64) -> bool {
    let Finding::VertexNotManifold { vertex, .. } = f else {
        return false;
    };
    let p = body.vertex(*vertex).unwrap().point();
    [(0.0, 3.0), (FRAC_PI_4, 3.0 + dr)]
        .iter()
        .all(|&(turn, r)| {
            let z = Vec3::new(lean.sin() * turn.cos(), lean.sin() * turn.sin(), lean.cos());
            let v = p - Point3::new(x, 0.0, 0.0);
            let h = v.dot(z);
            ((v - z * h).length() - r).abs() <= 1e-5 && (h.abs() - 10.0).abs() <= 1e-5
        })
}

/// The pairs, lean and `dr`, whose union the full check leaves undecided while proving: whether
/// the wall of one rod and an end of the other cross (its search runs out), twice each. Both are past two
/// tolerances, so traced, and were open before the closed form too.
const CROSS_OPEN: [[f64; 2]; 2] = [[0.0045, 1e-3], [4.5e-4, 1e-3]];

/// A rod's wall, or its end below or above, the thicker rod's `big`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Part {
    Wall { big: bool },
    End { big: bool, up: bool },
}

/// Which part of the rods the face is, by its surface.
fn part(body: &Brep, f: FaceId, [lean, _]: [f64; 2], x: f64) -> Part {
    let face = body.face(f).unwrap();
    match face.surface() {
        Surface::Cylinder(c) => Part::Wall {
            big: c.radius().mm() > 3.0,
        },
        Surface::Plane(p) => {
            let (o, n) = (p.frame().origin() - Point3::new(x, 0.0, 0.0), p.frame().z());
            let near = |turn: f64| {
                let z = Vec3::new(lean.sin() * turn.cos(), lean.sin() * turn.sin(), lean.cos());
                (n.as_vec().cross(z)).length()
            };
            Part::End {
                big: near(FRAC_PI_4) < near(0.0),
                up: o.z > 0.0,
            }
        }
        other => panic!("no part of a rod: {other:?}"),
    }
}

/// The undecided `FacesCross` the body of `op` on the pair may have, by the parts of the two
/// faces: a rod's wall and an end of the other.
fn crosses_open(pair: [f64; 2], op: BooleanOp, proofs: Proofs) -> Vec<[Part; 2]> {
    let listed = CROSS_OPEN.contains(&pair) && op == BooleanOp::Union && proofs == Proofs::Prove;
    if listed {
        [false, true]
            .map(|up| [Part::Wall { big: true }, Part::End { big: false, up }])
            .into()
    } else {
        Vec::new()
    }
}

/// What the check leaves open on these bodies, none of it a fault found: a rim within exactly
/// the resolution of the other wall where `dr` is the resolution; the order round an edge of two
/// walls under 1e-4 rad apart; and, proving, its own search of the walls a hair apart.
/// `FacesCross` is named by [`crosses_open`].
fn open(undecided: &str, dr: f64, proofs: Proofs) -> bool {
    let is = |kind: &str| undecided.starts_with(&format!("undecided {kind} "));
    (is("EdgeOffFace") && dr == 1e-5 && undecided.contains("AtAllowance"))
        || is("RadialOrder")
        || (is("SsiRefused") && proofs == Proofs::Prove)
}

/// `op` on the rods of `truth`: a line for each way it is not the integral's solid.
fn wrong(
    [lean, dr, union, common, slack]: [f64; 5],
    x: f64,
    op: BooleanOp,
    proofs: Proofs,
    net: bool,
) -> Option<String> {
    let doc = Document::default();
    let mut a = rod(lean, 0.0, 3.0, x, doc);
    let mut b = rod(lean, FRAC_PI_4, 3.0 + dr, x, doc);
    if net {
        (a, b) = (nets(&a), nets(&b));
    }
    let settings = Settings::new().with_budget(1 << 22).with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(&a, &b, op, &mut cx);
    let tag = format!("x {x} lean {lean:e} dr {dr:e} {op:?} {proofs:?} net {net}");
    let short = |s: String| s.chars().take(260).collect::<String>();
    let body = match done {
        Ok(d) => d.body,
        Err(e) => return Some(format!("{tag}: {}", short(e.to_string()))),
    };
    let found = match scx_check::check(&body, &mut cx, scx_check::Scope::Full) {
        Ok(f) => f,
        Err(e) => return Some(format!("{tag}: check {}", short(format!("{e:?}")))),
    };
    // Each undecided crossing by its two parts, in order.
    let mut crossings: Vec<[Part; 2]> = found
        .undecided
        .iter()
        .filter_map(|u| match u {
            Undecided::FacesCross { a, b, .. } => {
                let mut two = [*a, *b].map(|f| part(&body, f, [lean, dr], x));
                two.sort();
                Some(two)
            }
            _ => None,
        })
        .collect();
    crossings.sort();
    let mut full: Vec<String> = found
        .list
        .iter()
        .filter(|f| !(op == BooleanOp::Subtract && pinch(&body, f, [lean, dr], x)))
        .map(|f| format!("{f:?}"))
        .chain(
            found
                .undecided
                .iter()
                .map(|f| format!("undecided {f:?}"))
                .filter(|f| !open(f, dr, proofs)),
        )
        .map(|f| f.chars().take(200).collect())
        .collect();
    // None missing either: a list that no longer holds is out of date.
    if crossings == crosses_open([lean, dr], op, proofs) {
        full.retain(|f| !f.starts_with("undecided FacesCross "));
    } else {
        full.push(format!("open crossings {crossings:?}"));
    }
    let v = scx_mass::volume(
        &body,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let want = match op {
        BooleanOp::Union => union,
        BooleanOp::Intersect => common,
        BooleanOp::Subtract => PI * 180.0 - common,
    };
    // The curves stand within a sixteenth of the zone of the section, and move the volume by
    // its square; the rounding of a point far out moves the walls.
    let limit = slack + v.error + 1e-13 * x * 400.0;
    let off = (v.value - want).abs() > limit;
    (off || !full.is_empty()).then(|| {
        let faces = body.faces().len();
        format!(
            "{tag}: {} volume off {:e} (limit {limit:e}, error {:e}), {faces} faces; {}",
            if off { "WRONG" } else { "good" },
            v.value - want,
            v.error,
            full.join(" | ")
        )
    })
}

fn all(x: f64, proofs: Proofs, net: bool) {
    let wrong: Vec<String> = TRUTH
        .iter()
        .flat_map(|t| {
            [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect]
                .into_iter()
                .filter_map(|op| wrong(*t, x, op, proofs, net))
        })
        .collect();
    assert!(
        wrong.is_empty(),
        "{} of 69:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

#[test]
fn rods_on_nearly_one_axis_join() {
    all(0.0, Proofs::Sample, false);
}

#[test]
fn rods_on_nearly_one_axis_join_proved() {
    all(0.0, Proofs::Prove, false);
}

#[test]
fn rods_on_nearly_one_axis_join_far_out() {
    all(2000.0, Proofs::Sample, false);
}

#[test]
fn rods_on_nearly_one_axis_join_far_out_proved() {
    all(2000.0, Proofs::Prove, false);
}

#[test]
fn rods_on_nearly_one_axis_join_as_nets() {
    all(0.0, Proofs::Sample, true);
}
