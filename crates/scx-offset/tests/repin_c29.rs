// Written for solidcorex. Apache-2.0.
//! Two cases of the re-pin to bce254529d, on which scx was right already.
//!
//! - The pin's #36891 (SolidCraft #36753): a pocket's floor turned past a closed hollow. Where
//!   a bore through the floor keeps it from closing, the pin dropped the block's open skin and
//!   gave the hollow, filled, as the part. The move is refused, hollow or not. Without the bore
//!   the floor keeps its height at its middle line, so the volume is a closed form.
//! - The pin's #36851 (SolidCraft #32234): a large block with every edge rounded, hollowed at
//!   and near the origin, where the pin read the rounding of a corner patch's pole as a fold.
#![allow(clippy::unwrap_used, clippy::panic)]
use std::f64::consts::PI;

use scx_blend::{BlendAsk, Size};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::{
    Brep, Document, FaceId,
    op::{Cx, NoTrace, Scratch, Settings},
};
use scx_local::Motion;
use scx_num::{
    budget::{Budget, Stop},
    frame::Frame,
    units::Length,
    vector3d::{Point3, Vec3},
};
use scx_offset::{Join, direct, shell};
use scx_surface::{Surface, blend::Section};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}
fn cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}
fn vol(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_or(f64::NAN, |v| v.value)
}
fn cube(at: [f64; 3], s: [f64; 3]) -> Brep {
    let f = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    cx(|c| scx_make::block(&f, s.map(mm), c).unwrap().body)
}
fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    cx(|c| boolean(a, b, o, c).unwrap().body)
}
fn cut(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Subtract)
}
/// Full clean, a solid, and the volume `want` to 1e-9 of itself.
fn holds(tag: &str, b: &Brep, want: f64) {
    let c = cx(|c| scx_check::check(b, c, scx_check::Scope::Full).unwrap());
    assert!(
        c.is_clean() && c.class == scx_check::Class::Solid,
        "{tag}: {c:?}"
    );
    let v = vol(b);
    assert!((v - want).abs() <= 1e-9 * want, "{tag}: {v} against {want}");
}

/// Name, body, the floor's middle, how far and how many degrees it moves, the volume if it closes.
type Case<'a> = (&'a str, Brep, Point3, f64, f64, Option<f64>);

#[test]
fn a_floor_turned_past_a_hollow_never_leaves_the_hollow_as_the_part() {
    let ball = |x: f64, y: f64, z: f64, r: f64| {
        let f = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        cx(|c| scx_make::sphere(&f, mm(r), c).unwrap().body)
    };
    let bore = |x: f64, z: f64, r: f64| {
        let f = Frame::new(Point3::new(x, -1.0, z), Vec3::Y, Vec3::X).unwrap();
        cx(|c| scx_make::cylinder(&f, mm(r), mm(52.0), c).unwrap().body)
    };
    let block = cube([0.0; 3], [60.0, 50.0, 20.0]);
    let one = cut(&block, &cube([16.44, 10.52, 4.36], [13.86, 11.39, 20.0]));
    let two = cut(&block, &cube([14.24, 13.15, 6.41], [11.63, 10.39, 20.0]));
    let hollow1 = ball(24.49, 16.685, 2.18, 0.45);
    let hollow2 = cube([18.995, 17.565, 1.7], [2.02, 2.84, 1.81]);
    let bored1 = cut(&one, &bore(29.79, 4.03, 0.91));
    let bored2 = cut(&two, &bore(19.14, 6.23, 0.59));
    let boxed = |b: &Brep| {
        op(
            &cut(b, &cube([40.0, 34.0, 4.0], [12.0; 3])),
            &cube([43.0, 37.0, 7.0], [5.0; 3]),
            BooleanOp::Union,
        )
    };
    let beside = |b: &Brep| op(b, &cube([80.0, 0.0, 0.0], [5.0; 3]), BooleanOp::Union);
    let m1 = Point3::new(23.37, 16.215, 4.36);
    let m2 = Point3::new(20.055, 18.345, 6.41);
    let sphere = 4.0 / 3.0 * PI * 0.45 * 0.45 * 0.45;
    let solid = 60_000.0 - 13.86 * 11.39 * 16.64;
    let cases: Vec<Case<'_>> = vec![
        ("bored", bored1.clone(), m1, -5.95, 8.64, None),
        (
            "bored hollow",
            cut(&bored1, &hollow1),
            m1,
            -5.95,
            8.64,
            None,
        ),
        ("bored beside", beside(&bored1), m1, -5.95, 8.64, None),
        (
            "bored hollow beside",
            beside(&cut(&bored1, &hollow1)),
            m1,
            -5.95,
            8.64,
            None,
        ),
        ("bored boxed", boxed(&bored1), m1, -5.95, 8.64, None),
        ("two bored", bored2.clone(), m2, -9.1, 11.23, None),
        (
            "two bored hollow",
            cut(&bored2, &hollow2),
            m2,
            -9.1,
            11.23,
            None,
        ),
        (
            "hollow",
            cut(&one, &hollow1),
            m1,
            -1.0,
            3.0,
            Some(solid - sphere),
        ),
        (
            "hollow beside",
            beside(&cut(&one, &hollow1)),
            m1,
            -1.0,
            3.0,
            Some(solid - sphere + 125.0),
        ),
        (
            "boxed",
            boxed(&one),
            m1,
            -1.0,
            3.0,
            Some(solid - 1728.0 + 125.0),
        ),
    ];
    for (tag, b, mid, by, deg, want) in &cases {
        let floor: FaceId = b
            .faces()
            .find(|f| {
                let Surface::Plane(p) = f.surface() else {
                    return false;
                };
                let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
                n.z.abs() > 0.5 && (o.z - mid.z).abs() < 1e-6
            })
            .unwrap()
            .id();
        let by = Motion::TurnThenShift {
            point: *mid,
            axis: Vec3::Y.normalized().unwrap(),
            angle: deg.to_radians(),
            shift: Vec3::new(0.0, 0.0, *by),
        };
        let made = [
            cx(|c| direct::move_faces(b, &[floor], by, c).ok().map(|d| d.body)),
            cx(|c| {
                scx_local::move_faces(b, &[floor], by, c)
                    .ok()
                    .map(|d| d.body)
            }),
        ];
        for got in &made {
            match (got, want) {
                (Some(got), Some(want)) => holds(tag, got, *want),
                (None, None) => {}
                (Some(got), None) => panic!("{tag}: built, {}", vol(got)),
                (None, Some(_)) => panic!("{tag}: refused"),
            }
        }
    }
}

#[test]
fn a_large_rounded_block_hollows_at_and_near_the_origin() {
    // The block swept by a ball: ABC + 2r(AB + BC + CA) + pi r^2 (A + B + C) + 4 pi r^3 / 3 over the
    // inner box, at r 5000 for the outside less r 2000 for the cavity.
    let want = 16_200_000_000_000.0 + 2_151_000_000_000.0 * PI;
    for o in [0.0, 10.0, 1000.0] {
        let b = cube([o; 3], [60_000.0, 40_000.0, 25_000.0]);
        let ask = BlendAsk {
            edges: b.edges().map(scx_brep::Edge::id).collect(),
            size: Size::Radius(mm(5000.0)),
            section: Section::Circle,
        };
        let rounded = cx(|c| scx_blend::blend(&b, &[ask], c).unwrap().done.body);
        let hollowed = cx(|c| {
            shell(&rounded, &[], mm(-3000.0), Join::Extend, c)
                .unwrap()
                .body
        });
        holds(&format!("corner at {o}"), &hollowed, want);
    }
}
