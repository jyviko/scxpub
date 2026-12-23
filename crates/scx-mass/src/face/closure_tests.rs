// Written for solidcorex. Apache-2.0.
//! A far face's closure (PF7347): the corner fans and the strips beside them are read about the
//! face's reference and state what they round, whichever rail is moved there.

use super::*;
use scx_brep::Document;
use scx_curve::{Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::UnitVec3;
use scx_surface::Plane;
use scx_testkit::bodies::{Kind, loose};

/// `2^30`, where the world's coordinates are `2^-22` apart, and `2^-24`.
const FAR: f64 = 1_073_741_824.0;
const D: f64 = 1.0 / 16_777_216.0;

/// The fan of a corner on the plane `z = 1` at `x = 2^30`, about a reference at that `x`: the
/// pcurve ends `d = 2^-24` off its edge's end `(0, 0, 1)`, which lies `w` short of the vertex
/// `(0, w, 1)`, and the use the other side of the vertex is exact. `first`: the strip's use
/// comes before the corner, otherwise after it; `reversed`: its pcurve is run backwards.
fn corner_flux(first: bool, reversed: bool, near: &Near) -> (f64, f64) {
    let (far, d, w) = (FAR, D, 1e-5);
    let frame = Frame::from_axes(
        Point3::new(far, 0.0, 1.0),
        UnitVec3::X.as_vec(),
        UnitVec3::Z.as_vec(),
    );
    let surface = Surface::Plane(Plane::new(frame.unwrap()));
    // The use runs along y between -1 and 0, towards the corner or away from it: its curves
    // the same way, or the other way and read backwards.
    let up = first != reversed;
    let (from, along) = if up { (-1.0, 1.0) } else { (0.0, -1.0) };
    let pcurve = Curve2::Line(Line2::new(Point2::new(d, from), Vec2::new(0.0, along)).unwrap());
    let line = Line::new(Point3::new(far, from, 1.0), Vec3::new(0.0, along, 0.0));
    let edge = Curve::Line(line.unwrap());
    let vertex = Point3::new(far, w, 1.0);
    let away = Point3::new(far, -1.0, 1.0);
    let (start, end) = if first {
        (away, vertex)
    } else {
        (vertex, away)
    };
    let loose = Piece {
        path: Path::Curve {
            curve: &pcurve,
            sign: if reversed { -1.0 } else { 1.0 },
        },
        lo: 0.0,
        hi: 1.0,
        strip: Some(Strip {
            edge: &edge,
            tol: d,
            start,
            end,
            terms: closure::EdgeTerms::of(&edge),
        }),
    };
    let exact = |a: Point2, d: Vec2| Piece {
        path: Path::Segment { a, d },
        lo: 0.0,
        hi: 1.0,
        strip: None,
    };
    let corner = if first {
        Corner {
            from: loose,
            to: exact(Point2::new(0.0, w), Vec2::new(-1.0, 0.0)),
        }
    } else {
        Corner {
            from: exact(Point2::new(0.0, w + 1.0), Vec2::new(0.0, -1.0)),
            to: loose,
        }
    };
    let shift = Vec3::new(far, 0.0, 0.0);
    let (mut value, mut error) = ([0.0; MAX_COMPONENTS], [0.0; MAX_COMPONENTS]);
    close_corner(
        Set::Volume,
        &corner,
        &near.rail(&surface, shift),
        (shift, near.edges),
        1.0,
        &mut value,
        &mut error,
    )
    .unwrap();
    // The flux of `(0, 0, z)` at `z = 1` is the polygon's area by the right-hand rule: from the
    // pcurve's end `(d, 0)` by `(0, 0)` to `(0, w)` it turns clockwise.
    let sign = if first { -1.0 } else { 1.0 };
    (value[1] - sign * 0.5 * d * w, error[1])
}

/// The world's reading of the triangle `d` by `w` is no triangle at all, its points rounding by
/// more than `d`: moved to the reference it is read, and unmoved its loss is stated.
#[test]
fn a_far_corners_fan_holds_its_stated_error() {
    let area = 0.5 * D * 1e-5;
    let frame = Frame::from_axes(
        Point3::new(FAR, 0.0, 1.0),
        UnitVec3::X.as_vec(),
        UnitVec3::Z.as_vec(),
    );
    let surface = Surface::Plane(Plane::new(frame.unwrap()));
    let moved = || closure::surface_about(&surface, Vec3::new(FAR, 0.0, 0.0));
    for first in [true, false] {
        for reversed in [false, true] {
            for (on_face, edges) in [(true, true), (true, false), (false, true), (false, false)] {
                let near = Near {
                    net: None,
                    surface: on_face.then(moved).flatten(),
                    edges,
                };
                let (off, stated) = corner_flux(first, reversed, &near);
                let case = format!("{first} {reversed}, moved {on_face} {edges}");
                assert!(
                    off.abs() <= stated,
                    "{case}: off {off:e}, stated {stated:e}"
                );
                if on_face && edges {
                    assert!(off.abs() <= 1e-6 * area, "{case}: off {off:e}");
                    // the closure's own model of the corner, a ball of `w`, is most of it
                    assert!(stated <= 0.02 * area, "{case}: stated {stated:e}");
                }
            }
        }
    }
}

/// One stored face reads the same, each time within what it states, whether its closure is
/// moved to its reference, left in the world, or only one of its rails is moved: so nothing
/// steps where [`LOCAL_REACH`] switches.
#[test]
fn a_faces_closure_reads_the_same_on_both_sides_of_the_switch() {
    let doc = Document::default();
    let mut moved = 0;
    for kind in Kind::ALL {
        for at in [1e3, 3e4, 1e7] {
            let mut d = loose(kind, 0, 2, 1e-3).unwrap();
            let map = Affine::translation(Vec3::new(at, -0.7 * at, 0.3 * at));
            d.transform(&map, &doc).unwrap();
            // a kind whose gaps the default resolution does not cover is not a case here
            let Ok((body, _)) = d.finish(&doc) else {
                continue;
            };
            for face in body.faces() {
                let b = face.bounding_box().unwrap();
                let shift = reference(b.mid(), b.max_length()) - Point3::new(0.0, 0.0, 0.0);
                let about = closure::surface_about(face.surface(), shift);
                moved += usize::from(about.is_some());
                let read = |on_face: bool, edges: bool| {
                    let near = Near {
                        net: None,
                        surface: about.clone().filter(|_| on_face),
                        edges,
                    };
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let meter = &mut Meter::new(&mut budget, &stop);
                    attempt(
                        face,
                        Set::Full,
                        1e-7,
                        0.0,
                        &near,
                        InnerError::Carried,
                        meter,
                    )
                };
                let Ok(world) = read(false, false) else {
                    continue;
                };
                for (on_face, edges) in [(true, true), (true, false), (false, true)] {
                    let here = read(on_face, edges).unwrap();
                    for i in 0..Set::Full.len() {
                        let apart = (here.value[i] - world.value[i]).abs();
                        let stated = here.error[i] + world.error[i];
                        assert!(
                            apart <= stated,
                            "{} at {at:e}, moved {on_face} {edges}, component {i}: {apart:e} \
                             apart, stated {stated:e}",
                            kind.name()
                        );
                    }
                }
            }
        }
    }
    assert!(moved > 100, "{moved}");
}

/// The stated error of a fan holds for any points within their own errors of the ones read,
/// also where those errors are wider than the fan.
#[test]
fn a_fans_rounding_covers_every_place_of_its_points() {
    // a fixed sequence in [-1, 1]
    let mut state = 7_u64;
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1_u64 << 52) as f64 - 1.0
    };
    let mut any = |scale: f64| Vec3::new(next() * scale, next() * scale, next() * scale);
    let mut tight = 0.0_f64;
    for set in [Set::Volume, Set::Full] {
        for (size, off) in [(1e-2, 1e-6), (1e-5, 1e-5), (1e-9, 1e-4), (0.0, 1e-3)] {
            for _ in 0..200 {
                let lever = any(2.0);
                let read: [Vec3; 5] = core::array::from_fn(|_| lever + any(size));
                let offs: [Vec3; 5] = core::array::from_fn(|_| abs3(any(off)));
                let exact: [Vec3; 5] = core::array::from_fn(|i| {
                    let (s, o) = (any(1.0), offs[i]);
                    read[i] + Vec3::new(s.x * o.x, s.y * o.y, s.z * o.z)
                });
                let mut at = [[0.0; MAX_COMPONENTS]; 3];
                closure::fan(set, &read, &mut at[0]);
                closure::fan(set, &exact, &mut at[1]);
                closure::fan_rounding(set, &read, &offs, &mut at[2]);
                for i in set.volume_start()..set.len() {
                    let apart = (at[0][i] - at[1][i]).abs();
                    assert!(
                        apart <= at[2][i],
                        "{size:e} {off:e} {i}: {apart:e} {:e}",
                        at[2][i]
                    );
                    tight = tight.max(apart / at[2][i]);
                }
            }
        }
    }
    // not so wide that it says nothing
    assert!(tight > 0.05, "{tight}");
    let mut none = [0.0; MAX_COMPONENTS];
    closure::fan_rounding(Set::Full, &[Vec3::ZERO; 5], &[Vec3::ZERO; 5], &mut none);
    assert_eq!(none, [0.0; MAX_COMPONENTS]);
}
