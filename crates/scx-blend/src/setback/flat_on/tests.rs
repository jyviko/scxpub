// Written for solidcorex. Apache-2.0.
//! The flat spring's proof on nets that hold it, and on nets that only nearly do (t2 1222hN).

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use super::*;
use scx_nurbs_surface::Net;

/// `u` and `v` over `[-1/2, 3/2]²` as polynomials of the unit square.
fn uv() -> [Bernstein2; 2] {
    [
        Bernstein2::new(1, 0, vec![-0.5, 1.5]).unwrap(),
        Bernstein2::new(0, 1, vec![-0.5, 1.5]).unwrap(),
    ]
}

/// The graph `(u, v, height)` over `[-1/2, 3/2]²`, one Bezier patch in the height's degrees.
fn graph(height: &Bernstein2) -> NurbsSurface<3> {
    let [u, v] = uv();
    let (p, q) = height.degrees();
    let (p, q) = (p.max(1), q.max(1));
    let [x, y, z] = [&u, &v, height].map(|f| f.elevate(p, q).unwrap());
    let points = (0..(p + 1) * (q + 1))
        .map(|k| {
            [
                x.coefficients()[k],
                y.coefficients()[k],
                z.coefficients()[k],
            ]
        })
        .collect();
    let knots = |n: usize| {
        let mut k = vec![-0.5; n + 1];
        k.resize(2 * (n + 1), 1.5);
        KnotVector::new(n, k).unwrap()
    };
    NurbsSurface::new(
        knots(p),
        knots(q),
        Net::new(p + 1, q + 1, points).unwrap(),
        None,
    )
    .unwrap()
}

/// `v - u²`, zero along the edge.
fn off_edge() -> Bernstein2 {
    let [u, v] = uv();
    v.sub(&u.mul(&u).unwrap()).unwrap()
}

/// The edge's controls: over `(t, t²)`, in the plane `z = 0`.
fn edge() -> [Point3; 3] {
    [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.5, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
    ]
}

fn res() -> Resolution {
    scx_brep::Document::default().resolution()
}

fn on(net: NurbsSurface<3>, edge: [Point3; 3]) -> Result<FlatOn, FlatMiss> {
    let s = Surface::Nurbs(Arc::new(net));
    flat_on(&s, edge, res(), &mut Budget::unlimited(), &Stop::new())
}

/// The net `(u, v, c (v - u²)²)` is curved everywhere off the edge, and along it lies on it
/// with the normal `+z`: held for either sign and size of `c`, with a knot across the edge
/// and one along its middle too.
#[test]
fn a_curved_net_tangent_to_the_edge_s_plane_along_it_holds_it() {
    let d = off_edge();
    for c in [1.0, -2.0, 1e-3] {
        let net = graph(&d.mul(&d).unwrap().scale(c));
        let cut = net
            .insert_knot(ParamAxis::U, 0.4, 1)
            .unwrap()
            .insert_knot(ParamAxis::V, 0.25, 2)
            .unwrap();
        for net in [net, cut] {
            let got = on(net, edge()).unwrap_or_else(|e| panic!("c {c}: {e:?}"));
            let tol = res().approx().mm();
            assert!(got.off <= tol, "c {c}: off {}", got.off);
            assert!(got.turn <= tol, "c {c}: turned {}", got.turn);
            assert!((got.normal - Vec3::new(0.0, 0.0, 1.0)).length() < 1e-15);
        }
    }
}

/// `c u (1 - u) (v - u²)` holds the whole edge, and the plane's normal at both its ends, but
/// not between: refused for its normal.
#[test]
fn a_net_whose_normal_leaves_between_the_ends_is_refused() {
    let [u, _] = uv();
    let one = Bernstein2::constant(1.0);
    let bump = u.mul(&one.sub(&u).unwrap()).unwrap();
    let h = bump.mul(&off_edge()).unwrap();
    for c in [1.0, 1e-3] {
        assert_eq!(on(graph(&h.scale(c)), edge()).unwrap_err(), FlatMiss::Turns);
    }
}

/// The normal's departure is held to the resolution over the edge's size. `c u (1-u) (v - u²)`
/// turns it by `c/4 sqrt(1 + 4u²)` at `u = 1/2`, about `0.354 c`: a net a quarter of that
/// under the bound is taken, one a quarter over is refused.
#[test]
fn a_net_bent_just_past_the_resolution_is_refused() {
    let [u, _] = uv();
    let one = Bernstein2::constant(1.0);
    let h = u
        .mul(&one.sub(&u).unwrap())
        .unwrap()
        .mul(&off_edge())
        .unwrap();
    // the largest of u (1 - u) sqrt(1 + 4 u²) on [0, 1], on a fine grid
    let worst = (0..=10_000)
        .map(|k| f64::from(k) / 10_000.0)
        .map(|u| u * (1.0 - u) * scx_num::fmath::hypot(1.0, 2.0 * u))
        .fold(0.0_f64, f64::max);
    let [p, x, q] = edge();
    let most = res().approx().mm() / ((x - p).length() + (q - x).length());
    let c = most / worst;
    assert!(on(graph(&h.scale(0.75 * c)), edge()).is_ok());
    assert_eq!(
        on(graph(&h.scale(1.25 * c)), edge()).unwrap_err(),
        FlatMiss::Turns
    );
    // and off the edge itself: lifted by a quarter more than the resolution
    let lift = Bernstein2::constant(1.25 * res().approx().mm());
    assert_eq!(on(graph(&lift), edge()).unwrap_err(), FlatMiss::OffFace);
}

/// A cylinder's exact net holds no flat edge between two rails on it: refused, never flattened.
#[test]
fn a_cylinder_s_net_is_refused() {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let r = 10.0;
    let ring = [([r, 0.0], 1.0), ([r, r], w), ([0.0, r], 1.0)];
    let points = ring
        .iter()
        .flat_map(|&([x, y], _)| [[x, y, 0.0], [x, y, 20.0]])
        .collect();
    let weights = ring.iter().flat_map(|&(_, w)| [w, w]).collect();
    let net = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, points).unwrap(),
        Some(Net::new(3, 2, weights).unwrap()),
    )
    .unwrap();
    // from a generator at 20 degrees to the parallel at 40
    let at = |deg: f64, z: f64| {
        let (s, c) = scx_num::fmath::sin_cos(deg.to_radians());
        Point3::new(r * c, r * s, z)
    };
    let (p, q) = (at(20.0, 12.0), at(40.0, 8.0));
    let x = Point3::new(p.x, p.y, q.z);
    assert_eq!(on(net, [p, x, q]).unwrap_err(), FlatMiss::OffFace);
}

/// Handles in one line, reversed on each other, or of no length span no plane.
#[test]
fn handles_that_span_no_plane_are_refused() {
    let [p, x, q] = edge();
    for bad in [
        [p, x, Point3::new(2.0, 0.0, 0.0)],
        [p, x, p],
        [p, p, q],
        [p, q, q],
    ] {
        let net = graph(&Bernstein2::constant(0.0));
        assert_eq!(on(net, bad).unwrap_err(), FlatMiss::Handles, "{bad:?}");
    }
}

/// `net` cut into many cells by knots of multiplicity one, moved by `d`.
fn cut_and_moved(net: &NurbsSurface<3>, d: Vec3) -> Surface {
    let mut net = net.clone();
    for (axis, at) in [
        (ParamAxis::U, 0.15),
        (ParamAxis::U, 0.4),
        (ParamAxis::U, 0.85),
        (ParamAxis::V, 0.1),
        (ParamAxis::V, 0.6),
    ] {
        net = net.insert_knot(axis, at, 1).unwrap();
    }
    Surface::Nurbs(Arc::new(net))
        .transformed(&scx_num::math::Affine::translation(d))
        .unwrap()
        .0
}

/// The controls of a net far from the origin are cut out of ones thousands of times the edge's
/// size, the rounding counted at their size: the net that holds the edge still does, over the
/// several cells it crosses, and one bent a quarter past the resolution is still refused.
#[test]
fn a_net_of_many_cells_far_from_the_origin_is_decided_as_at_it() {
    let far = Vec3::new(1000.0, -2000.0, 500.0);
    let moved = edge().map(|p| p + far);
    let run = |s: &Surface| flat_on(s, moved, res(), &mut Budget::unlimited(), &Stop::new());
    let d = off_edge();
    let got = run(&cut_and_moved(&graph(&d.mul(&d).unwrap()), far)).unwrap();
    let tol = res().approx().mm();
    assert!(got.off <= tol && got.turn <= tol, "{got:?}");
    // the bound says what the rounding may be, not zero
    assert!(got.turn > 0.0);
    let [u, _] = uv();
    let one = Bernstein2::constant(1.0);
    let bump = u.mul(&one.sub(&u).unwrap()).unwrap().mul(&d).unwrap();
    // u (1 - u) sqrt(1 + 4 u²) at u = 1/2, under its largest
    let seen = 0.25 * core::f64::consts::SQRT_2;
    let [p, x, q] = edge();
    let most = tol / ((x - p).length() + (q - x).length());
    let bent = cut_and_moved(&graph(&bump.scale(1.25 * most / seen)), far);
    assert_eq!(run(&bent).unwrap_err(), FlatMiss::Turns);
}

/// The cells a piece meets, made one at a time, are those with a point of its hull: one either
/// side of a knot line it touches, and an end cell for a hull past the domain.
#[test]
fn a_piece_meets_the_cells_either_side_of_a_knot_line() {
    let net = graph(&Bernstein2::constant(0.0));
    let Surface::Nurbs(net) = cut_and_moved(&net, Vec3::new(0.0, 0.0, 0.0)) else {
        panic!("a net");
    };
    let cells = Cells::new(&net);
    let hull = |lo: f64, hi: f64| Bounded::exact(Bernstein2::new(0, 1, vec![lo, hi]).unwrap());
    // u is cut at -0.5, 0.15, 0.4, 0.85, 1.5 and v at -0.5, 0.1, 0.6, 1.5
    for (u, v, want) in [
        ([0.2, 0.3], [0.2, 0.3], vec![[0.15, 0.1]]),
        ([0.2, 0.5], [0.2, 0.3], vec![[0.15, 0.1], [0.4, 0.1]]),
        ([0.2, 0.4], [0.2, 0.3], vec![[0.15, 0.1], [0.4, 0.1]]),
        (
            [0.15, 0.3],
            [0.6, 0.6],
            vec![[-0.5, 0.1], [-0.5, 0.6], [0.15, 0.1], [0.15, 0.6]],
        ),
        ([-0.7, -0.6], [1.6, 1.7], vec![[-0.5, 0.6]]),
        ([1.5, 1.5], [-0.5, -0.5], vec![[0.85, -0.5]]),
    ] {
        let got: Vec<_> = cells
            .meeting(&[hull(u[0], u[1]), hull(v[0], v[1])])
            .map(|c| [c.x_min(), c.y_min()])
            .collect();
        assert_eq!(got, want, "{u:?} x {v:?}");
    }
}
