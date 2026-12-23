// Written for solidcorex. Apache-2.0.
//! A honeycomb of 6 x 4 separate hexagonal holes cut through a plate in one step, at the origin
//! and moved off it (the pin's `honeycomb_6_by_4_plate_cuts_at_and_away_from_origin`, #30548).
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean_all};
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
use scx_testkit::bodies::made::{Span, block, extrude};

/// The hexagons are apart and inside the 300 x 150 x 3 plate: each takes `3 sqrt(3) r^2 / 2`
/// through its thickness and leaves six walls.
#[test]
fn a_honeycomb_of_24_holes_cuts_the_plate_once_at_and_away_from_the_origin() {
    let doc = Document::default();
    let mm = Length::from_mm;
    let r = 4.041_451_884_327_381;
    for (ox, oy) in [(0.0, 0.0), (-150.0, -75.0)] {
        let at = Frame::new(Point3::new(ox, oy, 0.0), Vec3::Z, Vec3::X).unwrap();
        let plate = block(&at, [mm(300.0), mm(150.0), mm(3.0)], &doc)
            .unwrap()
            .body;
        let corner = |row: i32, column: i32, i: i32| {
            let (s, c) = fmath::sin_cos((30.0 + 60.0 * f64::from(i)).to_radians());
            Point2::new(
                ox + 7.625 + 8.5 * f64::from(column) + r * c,
                oy + 8.749_056_610_490_435 + 14.722_431_864_335_457 * f64::from(row) + r * s,
            )
        };
        let tools: Vec<Brep> = (0..4)
            .flat_map(|row| (0..6).map(move |column| (row, column)))
            .map(|(row, column)| {
                let sides = (0..6)
                    .map(|i| {
                        Segment::line(corner(row, column, i), corner(row, column, (i + 1) % 6))
                    })
                    .collect();
                let hexagon = Region::new(sides, vec![], doc.resolution()).unwrap();
                extrude(&hexagon, &Frame::WORLD, Span::new(mm(-1.0), mm(4.0)), &doc)
                    .unwrap()
                    .body
            })
            .collect();
        let tools: Vec<&Brep> = tools.iter().collect();
        let plain = &mut PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let cut = boolean_all(&plate, &tools, BooleanOp::Subtract, cx)
            .unwrap_or_else(|e| panic!("({ox}, {oy}): {e:?}"))
            .body;
        let report = scx_check::check(&cut, cx, Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "({ox}, {oy}): {report:?}");
        assert!(report.is_clean(), "({ox}, {oy}): {report:?}");
        let solids = cut.regions().filter(|r| r.is_solid()).count();
        assert_eq!(solids, 1, "({ox}, {oy}): solid regions");
        assert_eq!(cut.faces().count(), 6 + 24 * 6, "({ox}, {oy})");
        let want = 3.0 * (300.0 * 150.0 - 24.0 * 1.5 * 3.0_f64.sqrt() * r * r);
        let got = scx_mass::volume(
            &cut,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(
            (got - want).abs() <= 1e-10 * want,
            "({ox}, {oy}): volume {got} against {want}"
        );
    }
}
