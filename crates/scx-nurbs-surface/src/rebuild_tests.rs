// Written for solidcorex. Apache-2.0.
//! The pin's `nurbs::srf_rebuild` tests (PF4576), on scx's surfaces.

use super::*;

/// A bicubic Bézier patch on `[0, 2] x [1, 4]`, bent both ways (the pin's `bent`).
fn bent() -> NurbsSurface<3> {
    let mut pts = Vec::new();
    for i in 0..4_u8 {
        for j in 0..4_u8 {
            let (x, y) = (f64::from(i), f64::from(j));
            let lift = if i == 1 && j == 2 { 0.5 } else { 0.0 };
            pts.push([x, y, (x - 1.5) * (y - 1.5) * 0.25 + lift]);
        }
    }
    NurbsSurface::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 2.0, 2.0, 2.0, 2.0]).unwrap(),
        KnotVector::new(3, vec![1.0, 1.0, 1.0, 1.0, 4.0, 4.0, 4.0, 4.0]).unwrap(),
        Net::new(4, 4, pts).unwrap(),
        None,
    )
    .unwrap()
}

fn knots(degree: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(degree, k.to_vec()).unwrap()
}

#[test]
fn counts_samples_and_knots_on_the_domain() {
    assert_eq!(refit_count(3, 4), Some(7));
    assert_eq!(
        refit_count(1, 1),
        Some(2),
        "one straight span is two points"
    );
    assert_eq!(refit_count(0, 4), None);
    assert_eq!(refit_count(MAX_DEGREE + 1, 1), None);
    assert_eq!(refit_count(3, 0), None);
    assert_eq!(refit_count(3, MAX_COUNT), None);
    assert_eq!(refit_samples(7), Some(29));
    assert_eq!(refit_samples(usize::MAX), None);
    assert_eq!(
        uniform_on(7, 3, [1.0, 5.0]).unwrap(),
        vec![1.0, 1.0, 1.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0, 5.0, 5.0]
    );
    assert!(uniform_on(7, 3, [1.0, 1.0]).is_none());
    assert!(uniform_on(7, 3, [f64::NAN, 1.0]).is_none());
    // a domain one step wide places the inner knots on the end
    let narrow = [1.0, 1.0_f64.next_up()];
    assert!(uniform_on(3, 1, narrow).is_none());
    assert!(
        uniform_on(2, 1, narrow).is_some(),
        "no inner knot to collapse"
    );
}

/// A patch refitted into a space that holds it (its own degrees, one span) is itself to
/// rounding, on the very same domain.
#[test]
fn a_patch_refitted_into_its_own_space_is_itself_on_its_domain() {
    let s = bent();
    let [u, v] = refit_knots(&s, [3, 3], [1, 1]).unwrap();
    let fit = refit(&s, [&knots(3, &u), &knots(3, &v)], 1 << 20)
        .unwrap()
        .unwrap();
    assert_eq!(fit.knot_vector(ParamAxis::U).ends(), (0.0, 2.0));
    assert_eq!(fit.knot_vector(ParamAxis::V).ends(), (1.0, 4.0));
    let d = fit.distance(&s).unwrap();
    assert!(d <= 1e-12, "{d}");
}

/// A side whose row is one point is that point in the refit, exactly.
#[test]
fn a_pole_stays_one_point() {
    let mut pts = Vec::new();
    for i in 0..4_u8 {
        for j in 0..3_u8 {
            let (x, y) = (f64::from(i), f64::from(j));
            pts.push(if i == 0 {
                [0.1, 0.2, 0.3]
            } else {
                [x, y, x * y * 0.1]
            });
        }
    }
    let s = NurbsSurface::new(
        knots(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]),
        knots(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        Net::new(4, 3, pts).unwrap(),
        None,
    )
    .unwrap();
    let [u, v] = refit_knots(&s, [2, 3], [3, 2]).unwrap();
    let fit = refit(&s, [&knots(2, &u), &knots(3, &v)], 1 << 20)
        .unwrap()
        .unwrap();
    assert!(
        row_of(fit.points(), Boundary::UMin)
            .iter()
            .all(|&p| p == [0.1, 0.2, 0.3])
    );
}

/// More samples than the budget is no fit.
#[test]
fn a_refit_past_its_samples_is_none() {
    let s = bent();
    let [u, v] = refit_knots(&s, [3, 3], [4, 4]).unwrap();
    // 7 points each way: 29 samples each way
    let (ku, kv) = (knots(3, &u), knots(3, &v));
    assert!(refit(&s, [&ku, &kv], 29 * 29 - 1).unwrap().is_none());
    assert!(refit(&s, [&ku, &kv], 29 * 29).unwrap().is_some());
}

#[test]
fn a_row_is_held_where_the_space_contains_it() {
    let s = bent();
    let space = uniform_on(5, 3, [1.0, 4.0]).unwrap();
    let held = held_row(&s, Boundary::UMin, 3, &space)
        .unwrap()
        .expect("a Bézier row in a cubic spline space");
    assert_eq!(held.points.len(), 5);
    // the row is the boundary: its ends are the corners
    assert_eq!(held.points.first(), s.points().get(0, 0));
    assert_eq!(held.points.last(), s.points().get(0, 3));
    // a Bézier row has no knot of its own: its knots are the space's
    assert_eq!(held.knots, space);
    let raised = uniform_on(7, 5, [1.0, 4.0]).unwrap();
    assert!(held_row(&s, Boundary::UMin, 5, &raised).unwrap().is_some());
    let quadratic = uniform_on(4, 2, [1.0, 4.0]).unwrap();
    assert!(
        held_row(&s, Boundary::UMin, 2, &quadratic)
            .unwrap()
            .is_none()
    );
    let along_u = uniform_on(4, 3, [0.0, 2.0]).unwrap();
    assert_eq!(
        held_row(&s, Boundary::VMin, 3, &along_u)
            .unwrap()
            .map(|r| r.points.len()),
        Some(4)
    );
}

/// A row whose own knot is the space's within the rounding of placing it comes back on its
/// own knot, not the space's: the row and the knots it is installed on are one curve.
#[test]
fn a_held_row_comes_with_the_knots_it_is_on() {
    let s = bent();
    let own = 2.5_f64.next_up();
    let with_knot = s.insert_knot(ParamAxis::V, own, 1).unwrap();
    let four = uniform_on(7, 3, [1.0, 4.0]).unwrap();
    assert_eq!(four[5], 2.5);
    let held = held_row(&with_knot, Boundary::UMin, 3, &four)
        .unwrap()
        .expect("a knot within rounding of the space's");
    let mut want = four.clone();
    want[5] = own;
    assert_eq!(held.knots, want);
    assert_eq!(held.points.len(), 7);
    // the row is the boundary refined on those knots
    let refined = with_knot
        .insert_knot(ParamAxis::V, 1.75, 1)
        .unwrap()
        .insert_knot(ParamAxis::V, 3.25, 1)
        .unwrap();
    assert_eq!(refined.knots(ParamAxis::V), held.knots.as_slice());
    assert_eq!(row_of(refined.points(), Boundary::UMin), held.points);
}

/// A row with a knot the space lacks is not held.
#[test]
fn a_row_with_a_knot_the_space_lacks_is_not_held() {
    let s = bent().insert_knot(ParamAxis::V, 2.0, 1).unwrap();
    let space = uniform_on(7, 3, [1.0, 4.0]).unwrap();
    assert!(held_row(&s, Boundary::UMin, 3, &space).unwrap().is_none());
    // its own knot is in the space of three spans of one length
    let thirds = uniform_on(6, 3, [1.0, 4.0]).unwrap();
    assert!(held_row(&s, Boundary::UMin, 3, &thirds).unwrap().is_some());
}

#[test]
fn knots_carried_onto_a_domain_keep_their_places() {
    let own = [0.0, 0.0, 0.0, 0.25, 0.5, 1.0, 1.0, 1.0];
    assert_eq!(knots_onto(&own, &own, false), Some(own.to_vec()));
    let onto = [2.0, 2.0, 2.0, 2.5, 3.0, 6.0, 6.0, 6.0];
    let carried = knots_onto(&own, &onto, false).unwrap();
    assert_eq!(carried.first(), Some(&2.0));
    assert_eq!(carried.last(), Some(&6.0));
    assert!((carried[3] - 3.0).abs() <= 1e-15 && (carried[4] - 4.0).abs() <= 1e-14);
    assert!(knots_match(&carried, &own, false));
    let back = knots_onto(&own, &onto, true).unwrap();
    assert!((back[3] - 4.0).abs() <= 1e-14 && (back[4] - 5.0).abs() <= 1e-14);
    assert!(back.windows(2).all(|w| w[0] <= w[1]));
    assert!(knots_match(&back, &own, true));
    let mut moved = carried;
    moved[3] += 1e-6;
    assert!(!knots_match(&moved, &own, false));
    assert!(knots_onto(&own, &onto[1..], false).is_none());
}

#[test]
fn knots_a_domain_cannot_hold_are_not_carried() {
    let own = [0.0, 0.0, 0.25, 1.0, 1.0];
    let tiny = 1.0_f64.next_up().next_up();
    let onto = [1.0, 1.0, 1.0_f64.next_up(), tiny, tiny];
    assert_eq!(knots_onto(&own, &onto, false), None);
    assert_eq!(knots_onto(&own, &onto, true), None);
    assert!(!knots_match(&onto, &own, false));
    let unit = [0.0, 0.0, 0.5, 1.0, 1.0];
    assert_eq!(knots_onto(&own, &unit, false), Some(own.to_vec()));
}

/// `bent()` with weight 3 at its four interior points and 1 round them (the pin's
/// `bent_weighted`): its boundary rows are the polynomial's.
fn bent_weighted(weight: impl Fn(usize, usize) -> f64) -> NurbsSurface<3> {
    let s = bent();
    let weights = (0..4)
        .flat_map(|i| (0..4).map(move |j| (i, j)))
        .map(|(i, j)| weight(i, j))
        .collect();
    NurbsSurface::new(
        s.knot_vector(ParamAxis::U).clone(),
        s.knot_vector(ParamAxis::V).clone(),
        s.points().clone(),
        Some(Net::new(4, 4, weights).unwrap()),
    )
    .unwrap()
}

fn interior(i: usize, j: usize) -> f64 {
    if (1..=2).contains(&i) && (1..=2).contains(&j) {
        3.0
    } else {
        1.0
    }
}

/// The pin's `a_rational_surface_is_refitted_to_a_polynomial_net` (#34756): on the surface's own
/// domain, every sampled gap within the certified bound.
#[test]
fn a_rational_surface_is_refitted_to_a_polynomial_net() {
    let s = bent_weighted(interior);
    let [u, v] = refit_knots(&s, [3, 3], [4, 4]).unwrap();
    let fit = refit(&s, [&knots(3, &u), &knots(3, &v)], 1 << 20)
        .unwrap()
        .unwrap();
    assert!(!fit.is_rational());
    assert_eq!(fit.knot_vector(ParamAxis::U).ends(), (0.0, 2.0));
    let d = fit.distance_within(&s, 0.0).unwrap();
    for i in 0..=20_u8 {
        for j in 0..=20_u8 {
            let uv = [0.1 * f64::from(i), 1.0 + 0.15 * f64::from(j)];
            let side = [i == 0, j == 0].map(|low| {
                if low {
                    Approach::Above
                } else {
                    Approach::Below
                }
            });
            let (p, q) = (s.point(uv, side).unwrap(), fit.point(uv, side).unwrap());
            let gap = (0..3)
                .map(|k| (p[k] - q[k]) * (p[k] - q[k]))
                .sum::<f64>()
                .sqrt();
            assert!(gap <= d, "at {uv:?}: {gap} past {d}");
        }
    }
}

/// The pin's `a_rational_pole_stays_its_point` (#34756): a rational side whose points are one
/// point, their weights 1, 2, 4, 1, is that point in the refit, exactly.
#[test]
fn a_rational_pole_stays_its_point() {
    let s = bent_weighted(|i, j| {
        if i == 0 {
            [1.0, 2.0, 4.0, 1.0][j]
        } else {
            interior(i, j)
        }
    });
    let apex = [0.1, 0.2, 0.3];
    let mut net = s.points().clone();
    net.row_mut(0).unwrap().fill(apex);
    let s = s.with_points(net).unwrap();
    assert!(s.is_rational());
    let [u, v] = refit_knots(&s, [2, 3], [3, 2]).unwrap();
    let fit = refit(&s, [&knots(2, &u), &knots(3, &v)], 1 << 20)
        .unwrap()
        .unwrap();
    assert!(
        row_of(fit.points(), Boundary::UMin)
            .iter()
            .all(|&p| p == apex)
    );
}

/// The pin's `a_rational_row_is_held_only_where_its_weights_are_one` (#34756): such a row is the
/// polynomial surface's own, bit for bit; one weight of 2 along it and no polynomial row is it.
#[test]
fn a_rational_row_is_held_only_where_its_weights_are_one() {
    let (s, plain) = (bent_weighted(interior), bent());
    let along_v = uniform_on(5, 3, [1.0, 4.0]).unwrap();
    let along_u = uniform_on(4, 3, [0.0, 2.0]).unwrap();
    for (side, space) in [(Boundary::UMin, &along_v), (Boundary::VMin, &along_u)] {
        let held = held_row(&s, side, 3, space).unwrap();
        assert!(held.is_some());
        assert_eq!(held, held_row(&plain, side, 3, space).unwrap());
    }
    let heavy = bent_weighted(|i, j| {
        if (i, j) == (0, 1) {
            2.0
        } else {
            interior(i, j)
        }
    });
    assert!(
        held_row(&heavy, Boundary::UMin, 3, &along_v)
            .unwrap()
            .is_none()
    );
    assert!(
        held_row(&heavy, Boundary::UMax, 3, &along_v)
            .unwrap()
            .is_some()
    );
}
