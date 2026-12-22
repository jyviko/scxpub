// Written for solidcorex. Apache-2.0.
//! Two convex ridges crossing over four concave valleys, all eight edges rounded, a ridge's
//! half or a valley bent (row `PF6121`): the corner is one construction at every bend, chosen
//! by its rounds alone (`mixed::convex_nxn::crossing_class`), so the body changes smoothly with
//! the bend.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::Brep;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_check::Scope;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

use crate::sc::{mm, vol};

/// Four ridges near `x`, `y`, `-x`, `-y` and four valleys on the diagonals between them from
/// the origin, on an eight-sided block. Ridge `k` falls by `fall[k]` and goes sideways by
/// `side[k]` per unit along its axis; valley `k` (after ridge `k`) falls by `h[k]` per unit
/// of its first coordinate.
fn roof(fall: [f64; 4], side: [f64; 4], h: [f64; 4]) -> Brep {
    let (l, m, floor) = (10.0, 5.0, -20.0);
    let turn = |k: usize, x: f64, y: f64| match k {
        0 => (x, y),
        1 => (-y, x),
        2 => (-x, -y),
        _ => (y, -x),
    };
    // the height at (x, y) of the plane through the origin, (1, s, -f) and (1, t, -g)
    let z = |[s, f]: [f64; 2], [t, g]: [f64; 2], x: f64, y: f64| {
        let b = (f - g) / (t - s);
        (-f - b * s) * x + b * y
    };
    let mut pts = vec![Point3::new(0.0, 0.0, 0.0)];
    let mut low = Vec::new();
    for k in 0..4 {
        let n = (k + 1) % 4;
        let d = f64::midpoint(l, m);
        for (x, y, z) in [
            (l, side[k] * l, -fall[k] * l),
            (l, m, z([side[k], fall[k]], [1.0, h[k]], l, m)),
            (d, d, -h[k] * d),
            // in ridge `n`'s own frame (l, -m)
            (m, l, z([side[n], fall[n]], [-1.0, h[k]], l, -m)),
        ] {
            let (x2, y2) = turn(k, x, y);
            pts.push(Point3::new(x2, y2, z));
            if low.len() < 2 * k + 2 && y > side[k].abs() * l && x != y {
                low.push(Point3::new(x2, y2, floor));
            }
        }
    }
    let at = |k: usize, i: usize| 1 + (4 * k + i) % 16;
    let mut rings: Vec<Vec<usize>> = Vec::new();
    for k in 0..4 {
        rings.push(vec![0, at(k, 0), at(k, 1), at(k, 2)]);
        rings.push(vec![0, at(k, 2), at(k, 3), at(k, 4)]);
        let b = |i: usize| 17 + (2 * k + i) % 8;
        rings.push(vec![b(0), b(1), at(k, 3), at(k, 2), at(k, 1)]);
        rings.push(vec![b(1), b(2), at(k, 5), at(k, 4), at(k, 3)]);
    }
    rings.push((17..25).rev().collect());
    pts.extend(low);
    crate::sc::with_cx(|cx| scx_make::polyhedron(&pts, &rings, cx).unwrap().body)
}

/// Every edge at the origin rounded at `r`: the body and by how much its volume differs from
/// the sharp one's. Where `full`, the body is a solid with no Full finding.
fn rounded(b: &Brep, r: f64, proofs: Proofs, full: bool) -> (Brep, f64) {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let edges: Vec<_> = b
        .edges()
        .filter(|e| {
            e.ends()
                .iter()
                .any(|v| b.vertex(*v).unwrap().point().distance(origin) < 1e-9)
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 8);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let (doc, settings) = (
        scx_brep::Document::default(),
        Settings::new().with_proofs(proofs),
    );
    let (mut scratch, stop) = (Scratch::new(), scx_num::budget::Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let x = blend(b, &[ask], &mut cx).unwrap().done.body;
    assert_eq!(x.faces().count(), b.faces().count() + 24);
    if full {
        let report = scx_check::check(&x, &mut cx, Scope::Full).unwrap();
        assert_eq!(report.class, scx_check::Class::Solid);
        assert!(report.list.is_empty(), "{:?}", report.list);
        assert!(report.undecided.is_empty(), "{:?}", report.undecided);
    }
    let change = vol(&x) - vol(b);
    (x, change)
}

/// What is bent from the straight crossing.
#[derive(Debug, Clone, Copy)]
enum Bent {
    /// One ridge's half, in the upright plane through the ridge.
    Down,
    /// One ridge's half, sideways.
    Sideways,
    /// One valley.
    Valley,
}

fn bent(what: Bent, deg: f64) -> Brep {
    let s = scx_num::fmath::tan(deg.to_radians());
    let (o, h) = ([0.0; 4], [0.7; 4]);
    match what {
        Bent::Down => roof([s, 0.0, 0.0, 0.0], o, h),
        Bent::Sideways => roof(o, [s, 0.0, 0.0, 0.0], h),
        Bent::Valley => roof(o, o, [0.7 + s, 0.7, 0.7, 0.7]),
    }
}

/// Across half a degree either way, where the corner once went from one construction to the
/// other (eight faces and 0.43 mm^3 apart at `r` 1), equal steps of the bend change the volume
/// alike, at two radii and in both proof modes; the body just past it is checked in full once
/// (some 25 s a check).
fn no_jump_at_half_a_degree(what: Bent) {
    for r in [1.0, 2.0] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for side in [-1.0, 1.0] {
                let c = [0.47, 0.49, 0.51, 0.53].map(|deg| {
                    let full = proofs == Proofs::Sample && (r, side * deg) == (1.0, 0.51);
                    rounded(&bent(what, side * deg), r, proofs, full).1
                });
                let [before, across, after] = [c[1] - c[0], c[2] - c[1], c[3] - c[2]];
                assert!(
                    (across - 0.5 * (before + after)).abs() < 1e-4,
                    "{what:?} {side} r {r} {proofs:?}: {c:?}"
                );
            }
        }
    }
}

#[test]
fn a_ridge_bent_down_rounds_without_a_jump() {
    no_jump_at_half_a_degree(Bent::Down);
}

#[test]
fn a_ridge_bent_sideways_rounds_without_a_jump() {
    no_jump_at_half_a_degree(Bent::Sideways);
}

#[test]
fn a_valley_bent_rounds_without_a_jump() {
    no_jump_at_half_a_degree(Bent::Valley);
}

/// Far bends take the same corner.
#[test]
fn far_bends_keep_the_corner() {
    for what in [Bent::Down, Bent::Sideways, Bent::Valley] {
        for deg in [-10.0, 20.0] {
            rounded(&bent(what, deg), 1.0, Proofs::Sample, deg > 0.0);
        }
    }
}

/// A ridge bent sideways one way and the other are mirror images, so the corner changes the
/// volume alike (row `PF6893`: 3.006134 against 3.008668 mm^3 at 10 degrees, `r` 1, its patch
/// made from one way round).
#[test]
fn mirrored_bends_take_the_same_corner() {
    for r in [1.0, 2.0] {
        let [a, b] = [-10.0, 10.0]
            .map(|deg| rounded(&bent(Bent::Sideways, deg), r, Proofs::Sample, false).1);
        assert!((a - b).abs() < 1e-8, "r {r}: {a} against {b}");
    }
}
