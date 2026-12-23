// Written for solidcorex. Apache-2.0.
//! Row `PF6026`: a round as wide as the face it rolls off, or wider, on a body all of whose
//! faces are nets (the case lab's `hole_rim_over_round` `rounded_nurbs`, geometry promotion
//! disabled). The round is cut where it meets the body's other faces: its band runs on past
//! the end faces, which are nets too and cut it themselves, as the pin's
//! `bound_open_fillet_ends` cuts its sheet by the end faces' surfaces.
//!
//! The block is 50 x 50 x 10, its top edge along `y` at `x = 0` rounded. The volume taken is
//! 50 times the section's area: for a radius `r >= 10` the corner square's part outside the
//! circle about `(r, 10 - r)`, `int_0^10 r - sqrt(r^2 - (z - 10 + r)^2) dz`.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::nurbs_twin;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const LONG: f64 = 50.0;
const HIGH: f64 = 10.0;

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

fn up(o: Point3) -> Frame {
    Frame::new(o, Vec3::Z, Vec3::X).unwrap()
}

/// The block, with a hole of radius 5 through it at (10, 25) where asked, every face a net.
fn nets(holed: bool) -> Brep {
    let doc = Document::default();
    let size = [mm(LONG), mm(LONG), mm(HIGH)];
    let mut body = made::block(&up(Point3::ORIGIN), size, &doc).unwrap().body;
    if holed {
        let at = up(Point3::new(10.0, 25.0, -1.0));
        let hole = made::cylinder(&at, mm(5.0), mm(HIGH + 2.0), &doc)
            .unwrap()
            .body;
        body = within(Proofs::Prove, |cx| {
            boolean(&body, &hole, BooleanOp::Subtract, cx)
        })
        .unwrap()
        .body;
    }
    let twin = nurbs_twin(&body, &[]).unwrap().body;
    assert!(
        twin.faces()
            .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
    );
    twin
}

/// The top edge along `y` at `x = 0`.
fn edge(body: &Brep) -> EdgeId {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                [interval.min(), interval.max()].into_iter().all(|t| {
                    let q = curve.point(t);
                    q.x.abs() < 1e-9 && (q.z - HIGH).abs() < 1e-9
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

/// Simpson's rule for `f` over `[a, b]`.
fn simpson(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 20_000;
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

/// The body rounded `r`, clean under a full check, its faces counted; its volume `want`.
fn rounds_to(body: &Brep, r: f64, faces: usize, want: f64) {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let name = format!("r {r} {proofs:?}");
        let ask = BlendAsk {
            edges: vec![edge(body)],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let got = within(proofs, |cx| blend(body, &[ask], cx))
            .unwrap_or_else(|e| panic!("{name}: {e:?}"))
            .done
            .body;
        let report = within(proofs, |cx| scx_check::check(&got, cx, Scope::Full)).unwrap();
        assert!(report.is_clean(), "{name}: {report:?}");
        assert_eq!(got.faces().count(), faces, "{name}");
        let v = volume(
            &got,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!((v - want).abs() <= 1e-4, "{name}: {v}, want {want}");
    }
}

/// The section's area taken at radius `r >= 10`, in closed form: the circle's part between the
/// heights `a = r - 10` and `r` off its centre.
fn taken(r: f64) -> f64 {
    let half = |y: f64| 0.5 * (y * (r * r - y * y).sqrt() + r * r * fmath::asin(y / r));
    r * HIGH - (half(r) - half(r - HIGH))
}

/// As wide as the wall: the wall is used up. Wider: the round ends on the bottom face.
#[test]
fn a_round_as_wide_as_its_wall_or_wider_ends_on_net_end_faces() {
    let body = nets(false);
    for r in [10.0, 12.0] {
        rounds_to(&body, r, 6, LONG * (LONG * HIGH - taken(r)));
    }
}

/// The lab's body: the round crosses the hole, whose centre lies under its tangent line. The
/// hole takes the half disc at `x >= 10` to the full height, and at `x < 10` the round's
/// height `sqrt(100 - (10 - x)^2)` over the chord there.
#[test]
fn a_round_as_wide_as_its_wall_crosses_a_net_hole() {
    // t = 5 sin a: the chord's half length is 5 cos a, and so is dt
    let under = simpson(0.0, 0.5 * core::f64::consts::PI, |a| {
        let (t, c) = (5.0 * fmath::sin(a), 5.0 * fmath::cos(a));
        2.0 * c * c * (100.0 - t * t).sqrt()
    });
    let hole = 0.5 * core::f64::consts::PI * 25.0 * HIGH + under;
    let want = LONG * (LONG * HIGH - taken(10.0)) - hole;
    assert!((want - 23_154.281_738_245).abs() < 1e-6, "{want}");
    rounds_to(&nets(true), 10.0, 7, want);
}
