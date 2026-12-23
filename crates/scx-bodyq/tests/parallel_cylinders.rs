// Written for solidcorex. Apache-2.0.
//! `faces_contact` where the nearest points fill a line or a surface, at a width near the
//! rounding of the coordinates: each gap is its closed form, in a bounded amount of work, however
//! the bodies are turned and however far off the origin they stand.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_bodyq::{ContactError, faces_contact};
use scx_brep::{Brep, Document, Face, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::hypot;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::{Aim, Short};
use scx_testkit::bodies::made::{block, cone, cylinder};

/// The faces of a body that a gap is asked of.
type Side = (Brep, Vec<FaceId>);

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// 730 off the origin along the world's axes and turned about z, turned off every axis near the
/// origin, and so turned 1e4 off it.
fn poses() -> [Frame; 4] {
    let at = |o, z, x| Frame::new(o, z, x).unwrap();
    let off = Point3::new(0.0, -730.0, 0.0);
    let (z, x) = (Vec3::new(2.0, 3.0, 6.0), Vec3::new(6.0, 2.0, -3.0));
    [
        at(off, Vec3::Z, Vec3::X),
        at(off, Vec3::Z, Vec3::new(0.6, 0.8, 0.0)),
        at(Point3::new(3.5, -7.25, 11.0), z, x),
        at(Point3::new(1e4, -1e4, 5e3), z, x),
    ]
}

/// `f` moved to its own `x`, `y`, `z`.
fn moved(f: &Frame, [x, y, z]: [f64; 3]) -> Frame {
    let [a, b, c] = [f.x(), f.y(), f.z()].map(UnitVec3::as_vec);
    Frame::new(f.origin() + a * x + b * y + c * z, c, a).unwrap()
}

/// The wall of a cylinder standing on `f`.
fn wall(f: &Frame, r: f64, h: f64) -> Side {
    let m = cylinder(f, mm(r), mm(h), &Document::default()).unwrap();
    (m.body, vec![m.faces.wall])
}

/// A cylinder standing on `f`, all its faces.
fn whole(f: &Frame, r: f64, h: f64) -> Side {
    let b = cylinder(f, mm(r), mm(h), &Document::default())
        .unwrap()
        .body;
    let all = b.faces().map(Face::id).collect();
    (b, all)
}

/// The slanted wall of a cone frustum standing on `f`.
fn frustum(f: &Frame, r: [f64; 2], h: f64) -> Side {
    let m = cone(f, r.map(mm), mm(h), &Document::default()).unwrap();
    (m.body, vec![m.faces.wall])
}

/// The side at `x = 0` (`first`) or at `x = 10` of a cube of 10 standing on `f`.
fn side(f: &Frame, first: bool) -> Side {
    let m = block(f, [mm(10.0); 3], &Document::default()).unwrap();
    // the sides run counter-clockwise from -y
    let [_, right, _, left] = m.faces.sides;
    (m.body, vec![if first { left } else { right }])
}

/// Each case's name, its two sides and their gap's closed form, at the pose `f`.
fn cases(f: &Frame) -> Vec<(&'static str, Side, Side, f64)> {
    let at = |x, y, z| moved(f, [x, y, z]);
    let post = |x, z| wall(&at(x, 0.0, z), 2.4, 7.0);
    vec![
        ("parallel", post(0.0, 0.0), post(19.0, 0.0), 14.2),
        ("parallel and close", post(0.0, 0.0), post(5.1, 0.0), 0.3),
        ("partly beside", post(0.0, 0.0), post(19.0, 5.0), 14.2),
        (
            "of two radii",
            wall(f, 3.0, 5.0),
            wall(&at(22.0, 0.0, 0.0), 4.0, 5.0),
            15.0,
        ),
        (
            "off both axes",
            post(0.0, 0.0),
            wall(&at(6.0, 9.0, 0.0), 2.4, 7.0),
            hypot(6.0, 9.0) - 4.8,
        ),
        (
            "whole cylinders",
            whole(f, 2.4, 7.0),
            whole(&at(19.0, 0.0, 0.0), 2.4, 7.0),
            14.2,
        ),
        (
            "beside a flat side",
            post(0.0, 0.0),
            side(&at(10.0, -5.0, 0.0), true),
            7.6,
        ),
        (
            "flat sides",
            side(f, false),
            side(&at(13.0, 6.0, 0.0), true),
            3.0,
        ),
        (
            "cones about one axis",
            frustum(f, [1.0, 2.0], 2.0),
            frustum(f, [2.0, 3.0], 2.0),
            2.0 / hypot(1.0, 2.0),
        ),
    ]
}

/// The width asked: some ulps of a coordinate of 730, and met near the origin.
const WIDTH: f64 = 2e-12;

/// The most work a case may take: a closed form gives its gap, so it is not cut to the end.
const UNITS: u64 = 1_000;

/// Every gap is its closed form in every pose, as narrow as asked or as the coordinates'
/// rounding allows (a search that stopped only under the rounding its bounds give up once cut
/// the nearest line until its budget was spent).
#[test]
fn a_gap_along_a_whole_line_is_its_closed_form_within_its_work() {
    let mut wrong = Vec::new();
    for (k, pose) in poses().iter().enumerate() {
        // the farthest coordinate of a case: its pose's origin and the longest offset
        let far = pose.origin().to_vec().max_dimension() + 40.0;
        for (name, (a, fa), (b, fb), exact) in cases(pose) {
            let (aim, stop) = (Aim::Width(WIDTH), Stop::new());
            let mut spent = Budget::new(UNITS);
            let (g, why) = match faces_contact(&a, &fa, &b, &fb, aim, &mut spent, &stop) {
                Ok(g) => (g.gap, None),
                Err(ContactError::Short { reached, why }) => (reached.gap, Some(why)),
                Err(e) => panic!("{e:?}"),
            };
            // the bodies' own points are rounded to an ulp of their coordinates
            let placed = 4.0 * f64::EPSILON * far;
            let holds = g.lower() <= exact + placed && exact - placed <= g.upper();
            // a bound gives up at most some hundred ulps of the coordinates it adds up
            let narrow = g.width() <= WIDTH.max(512.0 * f64::EPSILON * far);
            // near the origin the coordinates carry the width asked, so every gap is met
            let ended = why.is_none() || (k != 2 && why == Some(Short::Precision));
            if !(holds && narrow && ended) {
                wrong.push(format!(
                    "pose {k}, {name}: {exact} in [{}, {}], width {:.2e}, {} units, {why:?}",
                    g.lower(),
                    g.upper(),
                    g.width(),
                    spent.used()
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
