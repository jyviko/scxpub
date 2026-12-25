// Written for solidcorex. Apache-2.0.
//! How a body's edge runs beside a point: the pin's tests of `datum::edge_beside` (#37372).
#![allow(clippy::unwrap_used)]

use crate::along_common::doc;
use scx_bodyq::{EdgeBeside, edge_beside};
use scx_brep::Brep;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_testkit::bodies::made::{block, cylinder};

/// The edge at `on` beside `p`.
fn at(b: &Brep, on: Point3, p: Point3) -> EdgeBeside {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let near = b
        .edges()
        .map(scx_brep::Edge::id)
        .find(|&e| {
            scx_bodyq::edge_distance(b, e, on, &mut budget, &stop).is_ok_and(|d| d.mm() < 1e-9)
        })
        .unwrap();
    edge_beside(b, near, p, &mut budget, &stop)
        .unwrap()
        .unwrap()
}

/// The box edge along x at y 30, z 20 runs from x 0 to x 40. Beside (43, 30.5, 20) it runs along
/// x, 0.5 across and 3 past its end; the farther end is the root of 43^2 + 0.5^2 away. The rim of
/// a cylinder of radius 5 runs along y beside (6, 0, 10), 1 across, and is closed.
#[test]
fn an_edge_runs_beside_a_point_past_its_end() {
    let size = [40.0, 30.0, 20.0].map(Length::from_mm);
    let b = block(&Frame::WORLD, size, &doc()).unwrap().body;
    let on = Point3::new(20.0, 30.0, 20.0);
    let got = at(&b, on, Point3::new(43.0, 30.5, 20.0));
    assert!((got.direction.as_vec().x.abs() - 1.0).abs() < 1e-12);
    assert!((got.across.mm() - 0.5).abs() < 1e-9 && (got.past.mm() - 3.0).abs() < 1e-9);
    assert!((got.to_end.unwrap().mm() - 1849.25_f64.sqrt()).abs() < 1e-9);

    let rod = cylinder(
        &Frame::WORLD,
        Length::from_mm(5.0),
        Length::from_mm(10.0),
        &doc(),
    )
    .unwrap()
    .body;
    let got = at(
        &rod,
        Point3::new(0.0, 5.0, 10.0),
        Point3::new(6.0, 0.0, 10.0),
    );
    assert!((got.direction.as_vec().y.abs() - 1.0).abs() < 1e-9);
    assert!((got.across.mm() - 1.0).abs() < 1e-9 && got.past.mm() < 1e-4);
    assert_eq!(got.to_end, None);
}
