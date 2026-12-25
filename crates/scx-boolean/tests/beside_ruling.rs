// Written for solidcorex. Apache-2.0.
//! A block whose side lies along a cone's or a cylinder's generator, a hair inside the wall, and
//! whose corner stands beside that generator: the side crosses the wall on one flank only, and
//! the body is cut there (PF8112).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cone, cylinder};

fn volume_of(a: &Brep, b: &Brep, op: BooleanOp, tag: &str) -> f64 {
    let doc = Document::default();
    let (settings, mut scratch) = (Settings::new(), Scratch::new());
    let stop = scx_num::budget::Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
    scx_check::contract(&done.body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{tag}: contract {e:?}"));
    let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
    let mut budget = scx_num::budget::Budget::unlimited();
    scx_mass::volume(&done.body, acc, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// The wall `rho = 1 + k z` over the heights 0 to 8; the block's side 5e-6 inside its generator
/// at angle 0, its corner 0.001 beside it (the side crosses the wall 0.0032 to 0.0045 beside it).
/// Inward the block holds the half of the body past that corner; outward it holds a film of it
/// 5e-6 deep, which its volume cannot show: there the lost crossing left the union an edge of four
/// fins, which the contract refuses.
#[test]
fn a_block_beside_a_generator_takes_its_side_of_the_wall() {
    let mm = Length::from_mm;
    let doc = Document::default();
    let (inside, corner) = (5e-6, 1e-3);
    for k in [0.125, 0.0] {
        let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let body = if k == 0.0 {
            cylinder(&up, mm(1.0), mm(8.0), &doc).unwrap().body
        } else {
            cone(&up, [mm(1.0), mm(2.0)], mm(8.0), &doc).unwrap().body
        };
        let whole = PI * (1.0 + 8.0 * k + 64.0 * k * k / 3.0) * 8.0;
        // Half of it, less the slab from the axis to the corner, `2 rho` wide but for `y^2`.
        let strip = 2.0 * corner * (8.0 + 32.0 * k);
        for side in [1.0, -1.0] {
            // The frame's `x` away from the generator, its `z` out of the wall.
            let n = Vec3::new(1.0, 0.0, -k);
            let x = Vec3::Y * side;
            let up_side = *Vec3::new(k, 0.0, 1.0).normalized().unwrap();
            for inward in [true, false] {
                let z = if inward { -n } else { n };
                let y = *z.cross(x).normalized().unwrap();
                // The block from 6 below the body to 12 above it, along its side.
                let low = if y.dot(up_side) > 0.0 { -6.0 } else { -14.0 };
                let o = Point3::new(1.0 - inside, 0.0, 0.0) + x * corner + y * low;
                let size = [mm(4.0), mm(20.0), mm(9.0)];
                let tool = block(&Frame::new(o, z, x).unwrap(), size, &doc)
                    .unwrap()
                    .body;
                let shared = if inward { 0.5 * whole - strip } else { 0.0 };
                for (a, b, order) in [(&body, &tool, "body first"), (&tool, &body, "tool first")] {
                    let tag = format!("k {k} side {side} inward {inward} {order}");
                    let first = if order == "body first" { whole } else { 720.0 };
                    for (op, want) in [
                        (BooleanOp::Union, whole + 720.0 - shared),
                        (BooleanOp::Subtract, first - shared),
                    ] {
                        let got = volume_of(a, b, op, &tag);
                        assert!((got - want).abs() <= 1e-5, "{tag} {op:?}: {got} not {want}");
                    }
                    if inward {
                        let got = volume_of(a, b, BooleanOp::Intersect, &tag);
                        assert!((got - shared).abs() <= 1e-5, "{tag}: {got} not {shared}");
                    }
                }
            }
        }
    }
}

/// The same block whole, its side parted by a seam 0.001 beside the generator instead of ending
/// there: the touch line on one piece stands for the crossing on the other, as on a side in one
/// piece. Read as cut past the seam, the empty results were refused for a sliver between the two.
#[test]
fn a_seam_beside_a_generator_cuts_no_sliver() {
    let mm = Length::from_mm;
    let doc = Document::default();
    let (inside, seam) = (5e-6, 1e-3);
    for k in [0.125, 0.0] {
        let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let body = if k == 0.0 {
            cylinder(&up, mm(1.0), mm(8.0), &doc).unwrap().body
        } else {
            cone(&up, [mm(1.0), mm(2.0)], mm(8.0), &doc).unwrap().body
        };
        let whole = PI * (1.0 + 8.0 * k + 64.0 * k * k / 3.0) * 8.0;
        for inward in [true, false] {
            let n = Vec3::new(1.0, 0.0, -k);
            let z = if inward { -n } else { n };
            let y = *z.cross(Vec3::Y).normalized().unwrap();
            let low = if y.z > 0.0 { -6.0 } else { -14.0 };
            let o = Point3::new(1.0 - inside, -7.0, 0.0) + y * low;
            let size = [mm(15.0), mm(20.0), mm(9.0)];
            let tool = block(&Frame::new(o, z, Vec3::Y).unwrap(), size, &doc)
                .unwrap()
                .body;
            let by = Frame::new(Point3::new(0.0, seam, 0.0), Vec3::Y, Vec3::X).unwrap();
            let by = scx_surface::Surface::Plane(scx_surface::Plane::new(by));
            let (settings, mut scratch) = (Settings::new(), Scratch::new());
            let stop = scx_num::budget::Stop::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let faces: Vec<_> = tool.faces().map(scx_brep::Face::id).collect();
            let by = [scx_boolean::Tool::Surface(&by)];
            let tool = scx_boolean::split_faces(&tool, &faces, &by, &mut cx)
                .unwrap()
                .body;
            let tag = format!("k {k} inward {inward}");
            // The film outside the block is the touch's.
            let gone = if inward {
                BooleanOp::Subtract
            } else {
                BooleanOp::Intersect
            };
            let none =
                boolean(&body, &tool, gone, &mut cx).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            assert_eq!(none.body.faces().count(), 0, "{tag}");
            let less = boolean(&tool, &body, BooleanOp::Subtract, &mut cx)
                .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            let edges = if inward { 29 } else { 19 };
            assert_eq!(less.body.edges().count(), edges, "{tag}: a sliver");
            let left = if inward { 2700.0 - whole } else { 2700.0 };
            let got = volume_of(&tool, &body, BooleanOp::Subtract, &tag);
            assert!((got - left).abs() <= 1e-4, "{tag}: {got} not {left}");
        }
    }
}
