// Written for solidcorex. Apache-2.0.
//! The oloid (`scx_make::hull_of_circles`, PF6392; brepbench's case) through a STEP file: the
//! file read back is one closed solid of four faces with the closed forms' volume and area.
#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_curve::Circle;
use scx_make::hull_of_circles;
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::parse;
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ReadOptions, import};

fn run<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (
        Document::default(),
        Settings::new().with_proofs(proofs),
        Stop::new(),
    );
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn measure(b: &Brep) -> Mass {
    mass(
        b,
        &MassSpec::new(RelAccuracy::new(1e-10).unwrap()),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

#[test]
fn the_oloid_keeps_its_volume_and_area_through_step() {
    let circle = |x: f64, z: Vec3| {
        let frame = Frame::new(Point3::new(x, 0.0, 0.0), z, Vec3::X).unwrap();
        Circle::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap()
    };
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let circles = [circle(0.0, Vec3::Z), circle(10.0, Vec3::Y)];
        let made = run(proofs, |cx| {
            hull_of_circles(&circles, Length::from_mm(1e-6), cx)
        })
        .unwrap();
        let written = run(proofs, |cx| {
            write_bodies(
                "oloid",
                &[Body::new("oloid", &made.body)],
                &WriteOptions::default(),
                cx,
            )
        })
        .unwrap();
        let ex = parse(&written.into_parts().0.text).unwrap().exchange;
        let mut read = run(proofs, |cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
        assert!(read.unbuilt.is_empty(), "{:?}", read.unbuilt);
        assert_eq!(read.built.len(), 1);
        let back = read.built.remove(0);
        assert!(back.findings.list.is_empty(), "{:?}", back.findings.list);
        let b = &back.body;
        let counts = (b.faces().count(), b.edges().count(), b.vertices().count());
        assert_eq!(counts, (4, 8, 6));
        let g = measure(b);
        let near = |got: f64, want: f64| (got - want).abs() <= 1e-9 * want;
        assert!(near(g.volume, 3_052.418_468_424_375), "{}", g.volume);
        assert!(near(g.area, 400.0 * core::f64::consts::PI), "{}", g.area);
    }
}
