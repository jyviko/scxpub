// Written for solidcorex. Apache-2.0.
//! The viewer's display mesh, under both modes, of each bundled case at its defaults and of two
//! reported points (row PF7146), each body built once, under Sample: closed but for a sheet's
//! own free edges, and every drawn edge within the display chord of its curve, read off the
//! curve itself and not the mesher's own figures.

use std::collections::BTreeMap;

use scx_brep::{Brep, EdgeShape};
use scx_lab::{Mode, Point, Value, load};
use scx_lab_view::CASES;
use scx_lab_view::scene::{Scene, dot, norm, sub};
use scx_num::cert::Proofs;
use scx_tess::{MeshTolerance, extent};

/// The triangle sides with no opposite partner: none for a closed mesh wound one way.
fn open_sides(s: &Scene) -> usize {
    let mut uses: BTreeMap<(u32, u32), i64> = BTreeMap::new();
    for &[a, b, c] in &s.triangles {
        for (p, q) in [(a, b), (b, c), (c, a)] {
            *uses.entry((p.min(q), p.max(q))).or_default() += if p < q { 1 } else { -1 };
        }
    }
    uses.values().filter(|n| **n != 0).count()
}

/// How far `p` is from the segment `a`, `b`.
fn off(p: [f64; 3], a: [f64; 3], b: [f64; 3]) -> f64 {
    let (ab, ap) = (sub(b, a), sub(p, a));
    let len = dot(ab, ab);
    let t = if len > 0.0 {
        (dot(ap, ab) / len).clamp(0.0, 1.0)
    } else {
        0.0
    };
    norm([ap[0] - ab[0] * t, ap[1] - ab[1] * t, ap[2] - ab[2] * t])
}

/// The farthest any edge's curve, read at 401 places, lies from its drawn polyline: a reading,
/// not a bound, with no allowance for the edge's own recorded accuracy.
fn farthest(body: &Brep, s: &Scene) -> f64 {
    let mut far = 0.0_f64;
    for (e, drawn) in body.edges().zip(&s.edges) {
        let EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
            continue;
        };
        for k in 0..=400 {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 400.0;
            let p = curve.point(t);
            let d = drawn
                .points
                .windows(2)
                .map(|w| match w {
                    [a, b] => off([p.x, p.y, p.z], *a, *b),
                    _ => f64::INFINITY,
                })
                .fold(f64::INFINITY, f64::min);
            far = far.max(d);
        }
    }
    far
}

/// The sides a sheet's own free edges leave open: the segments of each edge with one use.
fn free_sides(body: &Brep, s: &Scene) -> usize {
    body.edges()
        .zip(&s.edges)
        .filter(|(e, _)| e.fins().count() == 1)
        .map(|(_, drawn)| drawn.points.len().saturating_sub(1))
        .sum()
}

/// Draws `source` at `point` under both modes and holds each mesh to the module docs.
fn drawn(name: &str, source: &str, point: &Point) {
    let case = load(source, point).unwrap_or_else(|e| unreachable!("{name}: {e:?}"));
    let body = scx_lab::run::shown_body(&case, Mode::Sample)
        .unwrap_or_else(|e| unreachable!("{name}: {e:?}"));
    let chord = MeshTolerance::display_of(extent(&body)).chord;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let s = Scene::of(&body, proofs).unwrap_or_else(|e| unreachable!("{name}: {e}"));
        let (open, far) = (open_sides(&s), farthest(&body, &s) / chord);
        println!(
            "MESH {name} {proofs:?} open {open} far/chord {far:.4} tris {}",
            s.triangles.len()
        );
        assert!(s.unmeshed.is_empty(), "{name} {proofs:?}: {:?}", s.unmeshed);
        assert_eq!(open, free_sides(&body, &s), "{name} {proofs:?}: open sides");
        assert!(far <= 1.0, "{name} {proofs:?}: an edge {far} chords off");
    }
}

#[test]
fn every_bundled_case_is_drawn_closed_and_within_the_chord_in_both_modes() {
    for (name, source) in CASES {
        drawn(name, source, &Point::new());
    }
}

/// The two reported points whose mesh took longest under proved edges (rows PF7146, PF7140):
/// every edge of a tapered corner rounded, and a leaning boss's round cut by the rod's end.
#[test]
fn the_reported_rounds_are_drawn_closed_and_within_the_chord_in_both_modes() {
    let nums = |list: &[(&str, f64)]| -> Point {
        list.iter()
            .map(|&(k, v)| (k.to_string(), Value::Num(v)))
            .collect()
    };
    let mut six = nums(&[
        ("r", 3.0),
        ("H", 20.0),
        ("h", 10.0),
        ("taper_tower", 10.0),
        ("taper_wing_x", -10.0),
        ("taper_wing_y", -10.0),
    ]);
    for (k, v) in [("edges", "all"), ("blend", "round")] {
        six.insert(k.to_string(), Value::Text(v.to_string()));
    }
    let two = nums(&[("lean", 29.0), ("rb", 0.49), ("size", 0.11)]);
    for (name, point) in [("six_edge_vertex", six), ("two_cylinders", two)] {
        let source = CASES.iter().find(|c| c.0 == name).map_or("", |c| c.1);
        drawn(name, source, &point);
    }
}
