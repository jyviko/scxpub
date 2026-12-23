// Written for solidcorex. Apache-2.0.
//! A frustum cut by a plane beside its axis, written to STEP and read back, judged by the body
//! the file was written from. The reader takes edges' NURBS forms to place seams and turn faces;
//! these bodies read back right before PF7103 mended the form of such an edge too, so this keeps
//! the import and does not show that fault (scx-make `cone_slit_edge` does).
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{block, cone};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ReadOptions, import};

fn frame(o: Point3) -> Frame {
    Frame::new(o, Vec3::Z, Vec3::X).unwrap()
}

/// The frustum of radius `200 - z`, `z` in 0..100, less one side of the plane `y = d`.
fn piece(d: f64, below: bool, cx: &mut Cx<'_>) -> Brep {
    let mm = Length::from_mm;
    let radii = [mm(200.0), mm(100.0)];
    let whole = cone(&frame(Point3::ORIGIN), radii, mm(100.0), cx)
        .unwrap()
        .body;
    let y = if below { d } else { d - 300.0 };
    let off = block(
        &frame(Point3::new(-300.0, y, -10.0)),
        [mm(600.0), mm(300.0), mm(120.0)],
        cx,
    )
    .unwrap()
    .body;
    boolean(&whole, &off, BooleanOp::Subtract, cx)
        .unwrap_or_else(|e| panic!("{d}: {e:?}"))
        .body
}

fn volume(b: &Brep, cx: &mut Cx<'_>) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    mass(b, &spec, cx.scratch, &mut cx.budget(), cx.stop)
        .unwrap()
        .volume
}

#[test]
fn a_frustum_cut_beside_its_axis_reads_back_as_it_was() {
    for d in [20.0, 1.0, 0.1, 0.01, 0.002] {
        for below in [true, false] {
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let body = piece(d, below, &mut cx);
            let file = write_bodies(
                "part",
                &[Body::new("piece", &body)],
                &WriteOptions::default(),
                &mut cx,
            )
            .unwrap();
            let ex = scx_p21::parse(&file.into_parts().0.text).unwrap().exchange;
            let read = import(&ex, &ReadOptions::default(), &mut cx).unwrap();
            assert!(read.unbuilt.is_empty(), "{d} {below}: {:?}", read.unbuilt);
            assert_eq!(read.built.len(), 1, "{d} {below}");
            let back = &read.built[0].body;
            let (was, is) = (volume(&body, &mut cx), volume(back, &mut cx));
            assert!((was - is).abs() <= 1e-9 * was, "{d} {below}: {was} {is}");
            assert_eq!(back.faces().len(), body.faces().len(), "{d} {below}");
            assert_eq!(back.edges().len(), body.edges().len(), "{d} {below}");
        }
    }
}
