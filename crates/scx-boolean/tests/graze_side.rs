// Written for solidcorex. Apache-2.0.
//! A curved face that meets a flat face at one point of the flat face's side, from outside
//! (solidcraft#33610, the pin's #33897): the surface's section with the flat face's plane is
//! tangent to the side there and stays off the face, while the face beyond the side cuts into
//! the curved body. The pin's clip of the section dropped the tangent point; here the point
//! ends no edge of the flat face and the four operations keep their closed-form volumes.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::{Span, cone, extrude, sphere};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The prism of `corners` in `frame`'s x, y plane, over `span` along its z axis.
fn prism(corners: &[[f64; 2]], frame: &Frame, span: [f64; 2], doc: Document) -> Brep {
    let at = |c: &[f64; 2]| Point2::new(c[0], c[1]);
    let sides = corners
        .iter()
        .zip(corners.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(at(a), at(b)))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    extrude(&region, frame, Span::new(mm(span[0]), mm(span[1])), &doc)
        .unwrap()
        .body
}

/// `a op b` is one Full-clean solid of `faces` faces and volume `want`.
fn holds(a: &Brep, b: &Brep, op: BooleanOp, faces: usize, want: f64, what: &str) {
    let doc = Document::default();
    let plain = &mut PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let body = boolean(a, b, op, cx)
        .unwrap_or_else(|e| panic!("{what} {op:?}: {e:?}"))
        .body;
    let report = scx_check::check(&body, cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{what} {op:?}: {report:?}");
    assert!(report.is_clean(), "{what} {op:?}: {report:?}");
    let solids = body.regions().filter(|r| r.is_solid()).count();
    assert_eq!(solids, 1, "{what} {op:?}: solid regions");
    assert_eq!(body.faces().count(), faces, "{what} {op:?}: faces");
    let got = scx_mass::volume(
        &body,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{what} {op:?}: volume {got} against {want}"
    );
}

/// The wedge with the section (10, 0), (50, 0), (50, -20), (0, -20) in x and z over
/// 0 <= y <= 100, volume 90000, and a ball of radius 10 about (0, 50, 0). The ball touches the
/// top z = 0 at (10, 50, 0) alone, on its side x = 10, and the slanted face `2x - z = 20`,
/// `20 / sqrt 5` from the ball's centre, takes a cap of height `h = 10 - 20 / sqrt 5` off it:
/// `pi h^2 (30 - h) / 3`. The ball is turned to put the touch on its seam, at a pole and at
/// neither.
#[test]
fn a_ball_touching_the_side_of_a_wedges_top_cuts_only_its_slanted_face() {
    let doc = Document::default();
    // x, y of the section are the world's x, z; the prism runs along -y
    let across = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let wedge = prism(
        &[[0.0, -20.0], [50.0, -20.0], [50.0, 0.0], [10.0, 0.0]],
        &across,
        [-100.0, 0.0],
        doc,
    );
    let h = 10.0 - 20.0 / 5.0_f64.sqrt();
    let cap = PI * h * h * (30.0 - h) / 3.0;
    let whole = 4000.0 * PI / 3.0;
    for (axis, x, turned) in [
        (Vec3::Z, Vec3::X, "seam at the touch"),
        (Vec3::Z, -Vec3::X, "seam opposite"),
        (Vec3::X, Vec3::Z, "pole at the touch"),
        (Vec3::Y, Vec3::Z, "axis along the side"),
        (
            Vec3::new(0.36, 0.48, 0.8),
            Vec3::new(0.8, -0.6, 0.0),
            "turned",
        ),
    ] {
        let at = Frame::new(Point3::new(0.0, 50.0, 0.0), axis, x).unwrap();
        let ball = sphere(&at, mm(10.0), &doc).unwrap().body;
        holds(
            &wedge,
            &ball,
            BooleanOp::Subtract,
            7,
            90_000.0 - cap,
            turned,
        );
        holds(&ball, &wedge, BooleanOp::Subtract, 2, whole - cap, turned);
        holds(&wedge, &ball, BooleanOp::Intersect, 2, cap, turned);
        holds(
            &wedge,
            &ball,
            BooleanOp::Union,
            7,
            90_000.0 + whole - cap,
            turned,
        );
        holds(
            &ball,
            &wedge,
            BooleanOp::Union,
            7,
            90_000.0 + whole - cap,
            turned,
        );
    }
}

/// The cone from radius 1 at z = 0 to radius 2 at z = 1 meets the plane x = 1, tangent to its
/// narrow rim, in the hyperbola `(1, sinh u, cosh u - 1)`. A prism's face lies in that plane on
/// the outer side of the hyperbola's tangent at `u = 1/2`, its side along the tangent, and the
/// next face leans into the cone, one along x for two away from the side. The prism takes the
/// cone's part beyond the leaning plane alone: at height z that is a circular segment of the
/// disc of radius `1 + z` past a line, whose area integrated over z (Simpson's rule in a script,
/// steady to 1e-14 from 2,000 to 20,000 steps) is `TAKEN`.
#[test]
fn a_cone_touching_the_side_of_a_flat_face_cuts_only_the_face_beyond() {
    const TAKEN: f64 = 0.346_996_532_339_003;
    let doc = Document::default();
    let (sh, ch) = (fmath::sinh(0.5), fmath::cosh(0.5));
    let n = (ch * ch + sh * sh).sqrt();
    let toward = Vec3::new(0.0, -sh / n, ch / n);
    let frame = Frame::new(
        Point3::new(1.0, sh, ch - 1.0),
        Vec3::X.cross(toward),
        Vec3::X,
    )
    .unwrap();
    let prism = prism(
        &[[0.0, 0.0], [0.0, -1.0], [6.0, -1.0], [6.0, 12.0]],
        &frame,
        [-6.0, 6.0],
        doc,
    );
    let cone = cone(&Frame::WORLD, [mm(1.0), mm(2.0)], mm(1.0), &doc)
        .unwrap()
        .body;
    let (block, whole) = (504.0, 7.0 * PI / 3.0);
    holds(&prism, &cone, BooleanOp::Subtract, 8, block - TAKEN, "cone");
    holds(&cone, &prism, BooleanOp::Subtract, 4, whole - TAKEN, "cone");
    holds(&prism, &cone, BooleanOp::Intersect, 3, TAKEN, "cone");
    holds(
        &prism,
        &cone,
        BooleanOp::Union,
        9,
        block + whole - TAKEN,
        "cone",
    );
}
