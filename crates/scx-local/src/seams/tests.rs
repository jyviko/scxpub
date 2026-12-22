// Written for solidcorex. Apache-2.0.
//! What of an edge counts as behind a replaced plane before it moves ([`stays_behind`]).

use super::*;
use core::f64::consts::PI;
use scx_curve::{Circle, Ellipse};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;

const ZONE: f64 = 1e-6;

/// [`super::stays_behind`] under no limit.
fn stays_behind(plane: &Plane, out: f64, curve: &Curve, over: Extent1d, zone: f64) -> bool {
    let mut budget = Budget::unlimited();
    super::stays_behind(plane, out, curve, over, zone, &mut budget, &Stop::new()).unwrap()
}

/// The circular rim `(sin t, 0, -cos t)` over the plane z = 0 (t2 1222iV): its middle is behind
/// the plane, its ends in front. No piece of it that reaches in front is taken as staying
/// behind, wherever the rim is split, nor is the whole. A piece wholly behind is.
#[test]
fn a_rim_on_both_sides_of_the_old_plane_does_not_stay_behind() {
    // x along -z, y along x: at t the point is -cos t in z, sin t in x.
    let on = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    let rim = Curve::Circle(Circle::new(on, Length::from_mm(1.0), Sense::Forward).unwrap());
    assert!((rim.point(0.0).z + 1.0).abs() < 1e-15);
    let plane = Plane::new(Frame::WORLD);
    let stays =
        |a: f64, b: f64| stays_behind(&plane, 1.0, &rim, Extent1d::new(a, b).unwrap(), ZONE);
    assert!(!stays(-PI, PI));
    for split in [-2.0, -1.0, 0.0, 0.3, 1.0, 2.0] {
        assert!(!stays(-PI, split) && !stays(split, PI), "{split}");
    }
    // Behind all along, and ending on the plane.
    assert!(stays(-1.5, 1.5) && stays(-0.5 * PI, 0.5 * PI));
    // The other side out: only the ends are behind.
    assert!(!stays_behind(
        &plane,
        -1.0,
        &rim,
        Extent1d::new(-PI, PI).unwrap(),
        ZONE
    ));
}

/// A floor stays behind; an edge on the plane, one in front and one that leans through do not.
#[test]
fn only_an_edge_behind_the_old_plane_stays_behind() {
    let at = |z: f64, lean: f64| {
        let on = Frame::new(
            Point3::new(3.0, 0.0, z),
            Vec3::new(-lean, 0.0, 1.0),
            Vec3::new(1.0, 0.0, lean),
        )
        .unwrap();
        Curve::Ellipse(
            Ellipse::new(
                on,
                Length::from_mm(2.0),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap(),
        )
    };
    let plane = Plane::new(Frame::WORLD);
    let turn = Extent1d::new(0.0, 2.0 * PI).unwrap();
    let stays = |c: &Curve| stays_behind(&plane, 1.0, c, turn, ZONE);
    assert!(stays(&at(-10.0, 0.0)) && stays(&at(-1.0, 0.4)));
    assert!(!stays(&at(0.0, 0.0)) && !stays(&at(1.0, 0.0)) && !stays(&at(-0.5, 0.4)));
}

/// The notch wall's seam at 195 degrees, clear of the wall's own loops: it is turned where the
/// raised top's rim is read, and left where the top leans and its section is no circle.
#[test]
fn a_rim_not_read_leaves_the_seam_where_it_was() {
    for (lean, turns) in [(0.0, true), (0.01, false)] {
        let (body, with) = crate::replace::retry_tests::cone_and_raised_top(lean);
        let asked: BTreeSet<FaceId> = with.iter().map(|(f, _)| *f).collect();
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let cleared = clear(&body, &with, &asked, &plain.cx(&doc)).unwrap();
        let turned = cleared.map_or(0, |c| c.turned.len());
        assert_eq!(turned > 0, turns, "lean {lean}: {turned}");
    }
}
