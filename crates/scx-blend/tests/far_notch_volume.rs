// Written for solidcorex. Apache-2.0.
//! The volume of a chamfered notch does not depend on where it stands. A block notched along a
//! leaning wall, the notch's bottom edge rounded, then the short arc where the round meets the
//! wall chamfered: the chamfer's rail on the round is a spline running into the round's seam,
//! and away from the world's origin its angle there rounded to either side of the seam from one
//! sample to the next, so the integral gave up.

#![allow(clippy::unwrap_used)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::BooleanOp;
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// A block 20 a side at `home`, notched from `(12, 12)` by a wall leaning by `lean`, the
/// notch's bottom edge rounded by `r` and the round's end arc chamfered by `d`.
fn notch(home: Point3, lean: f64, r: f64, d: f64) -> Brep {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let mm = Length::from_mm;
    let axes = Frame::new(home, Vec3::X, Vec3::Y).unwrap();
    let p = |x, y, z| axes.to_world(Point3::new(x, y, z));
    let v = |x, y, z| axes.dir_to_world(Vec3::new(x, y, z));
    let block = made::block(&axes, [mm(20.0); 3], &doc).unwrap().body;
    let wall = Frame::new(p(12.0, 12.0, -2.0), v(-lean, 0.0, 1.0), v(1.0, 0.0, lean)).unwrap();
    let tool = made::block(&wall, [mm(25.0); 3], &doc).unwrap().body;
    let cut = scx_boolean::boolean(&block, &tool, BooleanOp::Subtract, cx).unwrap();
    let ask = |edge, size, section| BlendAsk {
        edges: vec![edge],
        size,
        section,
    };
    let middle = p(16.0, 12.0, 0.0);
    let bottom = cut.body.edges().find(|e| {
        matches!(e.shape(), EdgeShape::Curve { curve, interval }
            if (curve.point(interval.mid()) - middle).length() < 0.2)
    });
    let round = ask(bottom.unwrap().id(), Size::Radius(mm(r)), Section::Circle);
    let rounded = blend(&cut.body, &[round], cx).unwrap().done.body;
    let corner = p(12.0, 12.0, 0.0);
    let arc = rounded.edges().find(|e| {
        let near = |q: Point3| (q - corner).length() < 2.5 * r + lean.abs();
        near(e.start().point()) && near(e.end().point())
    });
    let bevel = Size::Chamfer(Chamfer::Equal(mm(d)));
    let chamfer = ask(arc.unwrap().id(), bevel, Section::Chord);
    blend(&rounded, &[chamfer], cx).unwrap().done.body
}

#[test]
fn a_chamfered_notch_measures_wherever_it_stands() {
    for (home, lean, r, d) in [
        (Point3::new(100.0, -200.0, 50.0), -0.06, 0.15, 0.075),
        (Point3::new(1234.567, -987.654, 333.333), -0.06, 0.4, 0.2),
        (
            Point3::new(-262_144.0, 131_072.0, 65_536.0),
            0.06,
            0.05,
            0.025,
        ),
    ] {
        let (near, far) = (notch(Point3::ORIGIN, lean, r, d), notch(home, lean, r, d));
        for accuracy in [1e-8, 1e-10, 1e-12] {
            let measured = |b: &Brep| {
                let accuracy = RelAccuracy::new(accuracy).unwrap();
                let budget = &mut Budget::new(20_000_000);
                volume(b, accuracy, &mut Scratch::new(), budget, &Stop::new()).unwrap()
            };
            let (here, there) = (measured(&near), measured(&far));
            // each is built from its own rounded coordinates: a unit in the last place of the
            // farthest, over the 2,400 mm^2 of its faces, a few times over
            let built = 8.0 * 2400.0 * f64::EPSILON * 262_144.0;
            let miss = (here.value - there.value).abs();
            assert!(
                miss <= here.error + there.error + built,
                "{home:?} at {accuracy:e}: {here:?} and {there:?}"
            );
            assert!(there.error <= 1e-10 * there.value, "{home:?}: {there:?}");
        }
    }
}
