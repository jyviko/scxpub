// Written for solidcorex. Apache-2.0.
//! Layers written beside an assembly: the parts and places stay, and the layers come back.

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_step::composite::{Basis, read};
use scx_step::write::composite::Composite;
use scx_step::write::{Body, Child, CompositeCause, Part, WriteError, WriteOptions, write};
use scx_step::{ImportWarning, Imported, ReadOptions};

use super::read::built_area;
use super::write::{UP, all_match, four, near, sheet, sheets, strict, written};

fn frame(o: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |[x, y, z]: [f64; 3]| Vec3::new(x, y, z);
    Frame::new(Point3::new(o[0], o[1], o[2]), v([0.0, 0.0, 1.0]), v(x)).unwrap()
}

/// An assembly with a plate in it twice, the plate a laminate of four plies whose basis is turned
/// by 30 degrees: beside the layers the file has the parts, bodies and places it has without them.
#[test]
fn a_laminate_placed_twice_comes_back_beside_its_assembly() {
    let doc = Document::default();
    let block = |size: [f64; 3]| {
        let size = size.map(Length::from_mm);
        let made = scx_make::block(&Frame::WORLD, size, &mut PlainCx::new().cx(&doc));
        made.unwrap().body
    };
    let (rib, plate) = (block([10.0, 10.0, 5.0]), block([200.0, 100.0, 0.5]));
    let child = |placement| Child {
        part: 1,
        placement,
        name: "",
    };
    let part = |name, body, children| Part {
        name,
        bodies: vec![Body::new(name, body)],
        children,
        ..Part::default()
    };
    let on = vec![
        child(frame([0.0, 0.0, 5.0], [1.0, 0.0, 0.0])),
        child(frame([0.0, 0.0, 50.0], [0.0, 1.0, 0.0])),
    ];
    let parts = [part("rib", &rib, on), part("plate", &plate, vec![])];
    let sheets = sheets();
    let mut c = four(&sheets);
    c.tables[0].part = 1;
    let turned = 30.0_f64.to_radians();
    let (sin, cos) = scx_num::fmath::sin_cos(turned);
    let mut at = UP;
    at.ref_direction = Some([cos, sin, 0.0]);
    c.rosettes[0].basis = Basis::Placement(at);

    let opts = WriteOptions::default();
    let plain = write(&parts, 0, &opts, &mut PlainCx::new().cx(&doc)).unwrap();
    let plain = scx_p21::parse(&plain.into_parts().0.text).unwrap().exchange;
    let ex = written(&parts, &c, &strict()).unwrap();
    let import = |ex| scx_step::read(ex, &ReadOptions::default()).unwrap();
    let (before, with) = (import(&plain), import(&ex));
    assert_eq!(before.report.warnings, []);
    let [ImportWarning::PliesNotParts { bodies, .. }] = &with.report.warnings[..] else {
        panic!("{:?}", with.report.warnings);
    };
    assert_eq!((bodies.len(), with.layers.len()), (4, 4));
    let of = |i: &Imported| {
        let bodies: Vec<_> = i.bodies.iter().map(|b| (b.name.clone(), b.kind)).collect();
        let parts: Vec<_> = i.products.parts.iter().map(|p| p.name.clone()).collect();
        let places: Vec<_> = i.products.placed.iter().map(|p| p.world).collect();
        (bodies, parts, places)
    };
    assert_eq!(of(&with), of(&before));
    assert_eq!(with.products.placed.len(), 3);
    let areas: Vec<f64> = with.bodies.iter().map(|b| built_area(&ex, b)).collect();
    // 2 (10 10 + 10 5 + 10 5) and 2 (200 100 + 200 0.5 + 100 0.5).
    for (area, truth) in areas.iter().zip([400.0, 40_300.0]) {
        assert!((area - truth).abs() < 1e-6 * truth, "{areas:?}");
    }
    let c = read(&ex, &ReadOptions::default());
    assert_eq!((&c.faults[..], &c.unread[..]), (&[][..], &[][..]));
    let t = &c.tables[0];
    let plate = with.products.parts.iter().find(|p| p.name == "plate");
    assert_eq!((c.tables.len(), t.part), (1, plate.map(|p| p.definition)));
    assert!(near(t.thickness.unwrap(), 0.5));
    for (p, angle) in c.entries(t).zip([0.0, 45.0, -45.0, 90.0]) {
        let f = c.fibre(t, p).unwrap();
        let truth = (30.0_f64 + angle).to_radians();
        assert!((scx_num::fmath::atan2(f.y, f.x) - truth).abs() < 1e-12);
    }
    assert!(all_match(&ex, &c) > 0);
}

/// What a reader would not give back is left out, each by its cause: a material in the category of
/// a part or ply, and a side of the base surface past the size of a coordinate.
#[test]
fn a_category_and_a_side_that_do_not_read_leave_the_table_out() {
    let sheets = sheets();
    let b = sheet(0.0);
    let cause = |change: &dyn Fn(&mut Composite<'_>)| {
        let mut c = four(&sheets);
        change(&mut c);
        written(&super::write::parts(&b), &c, &strict()).unwrap_err()
    };
    for category in ["part", "ply", " Ply "] {
        let e = cause(&|c| c.materials[0].category = category);
        let cause = CompositeCause::Category { material: 0 };
        assert_eq!(e, WriteError::Composite { cause }, "{category}");
    }
    let e = cause(&|c| c.tables[0].base.as_mut().unwrap().1 = [0.0, 0.0, 1e20]);
    let cause = CompositeCause::Base { table: 0 };
    assert_eq!(e, WriteError::Composite { cause });
    // Other categories, blank or not of the practice, come back as they are.
    for category in ["", "stock_core", "of our own"] {
        let mut c = four(&sheets);
        c.materials[0].category = category;
        let ex = written(&super::write::parts(&b), &c, &strict()).unwrap();
        let r = read(&ex, &ReadOptions::default());
        assert_eq!(r.materials[0].category, category);
    }
}
