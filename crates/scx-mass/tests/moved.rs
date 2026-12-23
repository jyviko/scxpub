// Written for solidcorex. Apache-2.0.
//! A rigidly moved copy's mass from its source's ([`Mass::moved`], PF7112) is the one the
//! copy measures itself, within the two stated errors; a mirror and a scaling are refused.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_mass::{Mass, MassSpec, Motion, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::torus_seat;
use scx_testkit::bodies::{Kind, generate};

fn measured(b: &Brep, about: Option<Point3>) -> Mass {
    let mut spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
    if let Some(p) = about {
        spec = spec.with_about(p);
    }
    let mut budget = Budget::new(1 << 32);
    mass(b, &spec, &mut Scratch::new(), &mut budget, &Stop::new()).unwrap()
}

fn placed(b: &Brep, a: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(a, &doc).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// Each integral of `m`: its name, value and stated error.
fn integrals(m: &Mass) -> Vec<(&'static str, f64, f64)> {
    let (f, s, a, e) = (m.first, m.second, m.area_first, &m.error);
    vec![
        ("volume", m.volume, e.volume),
        ("area", m.area, e.area),
        ("first x", f.x, e.first.x),
        ("first y", f.y, e.first.y),
        ("first z", f.z, e.first.z),
        ("second xx", s.xx, e.second.xx),
        ("second yy", s.yy, e.second.yy),
        ("second zz", s.zz, e.second.zz),
        ("second yz", s.yz, e.second.yz),
        ("second zx", s.zx, e.second.zx),
        ("second xy", s.xy, e.second.xy),
        ("area first x", a.x, e.area_first.x),
        ("area first y", a.y, e.area_first.y),
        ("area first z", a.z, e.area_first.z),
    ]
}

fn turn(at: Point3, axis: Vec3, angle: f64, shift: Vec3) -> Affine {
    Affine::translation(shift) * Affine::rotation(at, axis, angle).unwrap()
}

fn sources() -> Vec<(&'static str, Brep)> {
    let doc = Document::default();
    let mm = Length::from_mm;
    let block = generate(Kind::Block, 0, 1).unwrap().draft;
    let seat = torus_seat(&Frame::WORLD, mm(10.0), [mm(2.0), mm(3.0)], &doc).unwrap();
    vec![
        ("block", block.finish(&doc).map_err(|u| u.cause).unwrap().0),
        ("torus seat", seat.body),
    ]
}

#[test]
fn a_moved_copy_s_mass_is_the_one_it_measures_itself() {
    let far = Vec3::new(2000.0, 0.0, 0.0);
    let skew = Vec3::new(1.0, 2.0, 3.0);
    let near = Point3::new(1.0, -2.0, 0.5);
    let quarter = std::f64::consts::FRAC_PI_2;
    let moves = [
        ("shift", Affine::translation(Vec3::new(70.0, 50.0, 30.0))),
        ("quarter turn", turn(near, Vec3::Z, quarter, Vec3::ZERO)),
        ("turn", turn(near, skew, 0.7, Vec3::ZERO)),
        ("far turn", turn(near, skew, 0.7, far)),
        (
            "turn about far",
            turn(Point3::new(2000.0, 0.0, 0.0), skew, 2.1, far),
        ),
    ];
    for (body, b) in sources() {
        let own = measured(&b, None);
        for (how, a) in &moves {
            let from = own
                .moved(&Motion::from(*a))
                .unwrap_or_else(|| panic!("{body}, {how}: refused"));
            assert_eq!(from.volume.to_bits(), own.volume.to_bits());
            assert_eq!(from.area.to_bits(), own.area.to_bits());
            let direct = measured(&placed(&b, a), Some(from.about));
            // The bound stays of use: a millionth of what the body's size allows.
            let most = 1e-6 * (own.volume + own.area) * (1.0 + own.reach * own.reach);
            for ((what, x, ex), (_, y, ey)) in integrals(&from).into_iter().zip(integrals(&direct))
            {
                assert!(
                    (x - y).abs() <= ex + ey,
                    "{body}, {how}: {what} {x} +- {ex:e} against {y} +- {ey:e}"
                );
                assert!(ex <= most, "{body}, {how}: {what} +- {ex:e}");
            }
        }
    }
}

/// A copy of a copy of a copy: one product of the three moves, against the body moved three
/// times and integrated.
#[test]
fn a_copy_of_a_copy_is_one_motion() {
    let skew = Vec3::new(1.0, 2.0, 3.0);
    let far = Point3::new(2000.0, 0.0, 0.0);
    let steps = [
        turn(far, skew, 0.7, Vec3::new(0.0, 2000.0, 0.0)),
        Affine::translation(Vec3::new(-300.0, 7.0, 0.1)),
        turn(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::X,
            1.1,
            Vec3::new(2000.0, 0.0, 0.0),
        ),
    ];
    for (body, b) in sources() {
        let own = measured(&b, None);
        let mut copy = b;
        let mut motion = Motion::from(Affine::IDENTITY);
        for a in &steps {
            copy = placed(&copy, a);
            motion = motion.then(&Motion::from(*a));
        }
        let from = own.moved(&motion).unwrap();
        let direct = measured(&copy, Some(from.about));
        for ((what, x, ex), (_, y, ey)) in integrals(&from).into_iter().zip(integrals(&direct)) {
            assert!(
                (x - y).abs() <= ex + ey,
                "{body}: {what} {x} +- {ex:e} against {y} +- {ey:e}"
            );
        }
    }
}

/// A map a little off rigid: the errors hold the true image's volume and area.
#[test]
fn a_map_a_little_off_rigid_widens_the_errors() {
    let (_, b) = sources().remove(0);
    let own = measured(&b, None);
    let grow = 1.0 + 1e-8;
    let a = Affine::from_axes(
        Vec3::new(grow, 0.0, 0.0),
        Vec3::new(0.0, grow, 0.0),
        Vec3::new(0.0, 0.0, grow),
        Point3::new(5.0, 0.0, 0.0),
    );
    let m = own.moved(&Motion::from(a)).unwrap();
    assert!((m.volume - own.volume * grow * grow * grow).abs() <= m.error.volume);
    assert!((m.area - own.area * grow * grow).abs() <= m.error.area);
    assert!(m.error.volume > own.error.volume);
}

#[test]
fn a_mirror_a_scaling_and_a_shear_are_not_moves() {
    let (_, b) = sources().remove(0);
    let own = measured(&b, None);
    let o = Point3::new(0.0, 0.0, 0.0);
    let maps = [
        Affine::reflection(o, Vec3::X).unwrap(),
        Affine::uniform_scaling(o, 1.0001).unwrap(),
        Affine::from_axes(Vec3::X, Vec3::new(0.001, 1.0, 0.0), Vec3::Z, o),
        Affine::translation(Vec3::new(f64::NAN, 0.0, 0.0)),
    ];
    for a in &maps {
        assert!(own.moved(&Motion::from(*a)).is_none(), "{a:?}");
    }
}
