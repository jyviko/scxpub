// Written for solidcorex. Apache-2.0.
//! A mitred elbow is the same solid wherever the pipe's seam lies (PF7004).
//!
//! A disc is swept round a quarter bend of radius 50 and on along a line square to the bend's
//! plane: one sharp corner, mitred on the plane `y + z = 50`. The mitre's rim is one ellipse,
//! closed at the seam's vertex. With the seam in the bend's plane the two pieces' rims lie on
//! each other across that vertex, and a place found there was recorded whole turns past the end
//! of the edge: 40, 60, 64, 66 and 70 were refused (`CornerJoin`, `CurveSearch`), 62 and 68 built.
//!
//! The volumes are integrals made without the kernel: over the disc, the length of each point's
//! own path up to the mitre plane. A point `a` out from the bend's centre line and `b` toward
//! the line goes round at `rho = 50 + a` and reaches the plane `rho asin(b / rho)` early for
//! `b > 0`; past the corner (`b < 0`) it goes straight on by `|b|`. So the volume is
//! `pi r^2 (25 pi + 80)` and, over the half disc `b > 0`, the integral of
//! `b - rho asin(b / rho)`, taken by Gauss's rule of 60 points each way.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::FRAC_PI_2;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::{Class, Scope};
use scx_make::{Path, PathFrame, Piece, Shape, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};

/// By diameter, the elbow's volume.
const ELBOWS: [(f64, f64); 6] = [
    (40.0, 199_162.773_638),
    (60.0, 447_662.437_278),
    (62.0, 477_914.971_939),
    (64.0, 509_136.805_056),
    (66.0, 541_321.126_039),
    (70.0, 608_528.963_692),
];

#[test]
fn an_elbow_is_mitred_the_same_with_its_seam_in_the_bend_s_plane() {
    let doc = Document::default();
    let corner = Point3::new(150.0, 0.0, 50.0);
    let bend = Piece::Arc {
        centre: Point3::new(100.0, 0.0, 50.0),
        axis: -UnitVec3::Y,
        start: Point3::new(100.0, 0.0, 0.0),
        angle: FRAC_PI_2,
    };
    let line = Piece::Line {
        from: corner,
        to: corner + Vec3::Y * 80.0,
    };
    let path = Path::new(&[bend, line], doc.resolution()).unwrap();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut failed = Vec::new();
    for (d, want) in ELBOWS {
        for (seam, x) in [("side", Vec3::Y), ("in the bend's plane", -Vec3::Z)] {
            let what = format!("d {d}, seam {seam}");
            let plane = Frame::new(Point3::new(100.0, 0.0, 0.0), Vec3::X, x).unwrap();
            let circle = Segment::circle(Point2::new(0.0, 0.0), 0.5 * d, Sense::Forward);
            let disc = Region::new(vec![circle], vec![], doc.resolution()).unwrap();
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = match sweep(&disc, &plane, &path, &PathFrame::Shaped(Shape::PLAIN), cx) {
                Ok(made) => made,
                Err(e) => {
                    failed.push(format!("{what}: {e:?}"));
                    continue;
                }
            };
            let r = scx_check::check(&made.body, cx, Scope::Import).unwrap();
            if !r.list.is_empty() || r.class != Class::Solid {
                failed.push(format!("{what}: {:?} {:?}", r.class, r.list));
            }
            let volume = mass(
                &made.body,
                &MassSpec::new(RelAccuracy::new(1e-9).unwrap()),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap()
            .volume;
            if (volume - want).abs() > 1e-8 * want {
                failed.push(format!("{what}: {volume}, want {want}"));
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}
