// Written for solidcorex. Apache-2.0.
//! Where a rolling circle cuts into the curve it traces (PF5074, research 107 slice S8):
//! SolidCraft's `cad_geom::rolling_circle` tests, on scx's types, and a cut between samples.

use scx_num::vector2d::{Point2, UnitVec2};
use scx_planar::rolling_circle::{Rolling, RollingError, rolling_circle_cut};

const TURN: f64 = 360.0;
const MARGIN: f64 = 1e-9;

/// The point at `rad` from the origin at `deg` degrees; a negative `rad` is on the far side.
fn polar(rad: f64, deg: f64) -> Option<Point2> {
    let way = UnitVec2::from_angle(deg.to_radians())?;
    Some(Point2::ORIGIN + *way * rad)
}

/// A sample every 5 degrees.
fn samples() -> Vec<f64> {
    (0..72).map(|k| f64::from(k) * 5.0).collect()
}

/// Rolled outside a circle of radius 20, every traced point is farther from every other centre
/// than from its own: nothing is cut, whatever the radius.
#[test]
fn a_circle_rolled_round_a_circle_cuts_nothing() {
    for radius in [0.5, 5.0, 50.0] {
        let rolling = Rolling {
            centre: |t| polar(20.0 + radius, t),
            contact: |t| polar(20.0, t),
            period: TURN,
            params: &samples(),
            radius,
        };
        assert_eq!(rolling_circle_cut(&rolling, MARGIN), Ok(None), "{radius}");
    }
}

/// A centre run round a circle of radius 2, touching toward the middle. A circle of radius 1.5
/// traces radius 0.5 on its own side and cuts nothing. One of radius 3 traces radius 1 on the
/// far side, 1 from the centre opposite: cut, with clearance 1.
#[test]
fn a_circle_wider_than_its_path_cuts_the_far_side() {
    let params = samples();
    let rolled = |radius: f64| {
        let rolling = Rolling {
            centre: |t| polar(2.0, t),
            contact: |t| polar(2.0 - radius, t),
            period: TURN,
            params: &params,
            radius,
        };
        rolling_circle_cut(&rolling, MARGIN)
    };
    assert_eq!(rolled(1.5), Ok(None));
    let cut = rolled(3.0).expect("an answer").expect("a cut");
    assert!((cut.clearance - 1.0).abs() < 1e-9, "{cut:?}");
    // The distance is flat at its least, so the angle is found to about the square root of a
    // double's resolution.
    let apart = (cut.centre_at - cut.contact_at).rem_euclid(TURN);
    assert!((apart - 180.0).abs() < 1e-4, "{cut:?}");
}

/// Input that gives no answer is refused, never read as "no cut": also a point missing only
/// between the samples, where the narrowing looks.
#[test]
fn input_that_gives_no_answer_is_refused() {
    let params = samples();
    let rolling = Rolling {
        centre: |t: f64| (t.rem_euclid(5.0) == 0.0).then(|| polar(2.0, t)).flatten(),
        contact: |t: f64| polar(-1.0, t),
        period: TURN,
        params: &params,
        radius: 3.0,
    };
    let cut = rolling_circle_cut(&rolling, MARGIN);
    assert!(matches!(cut, Err(RollingError::NoPoint { .. })), "{cut:?}");

    let line = |t: f64| Some(Point2::new(t, 0.0));
    let along = |params, radius, period| {
        let rolling = Rolling {
            centre: line,
            contact: line,
            period,
            params,
            radius,
        };
        rolling_circle_cut(&rolling, 0.0)
    };
    assert_eq!(
        along(&[0.0, 0.5], 1.0, 1.0),
        Err(RollingError::TooFewSamples)
    );
    let three = &[0.0, 0.3, 0.6];
    for (radius, period) in [
        (0.0, 1.0),
        (f64::NAN, 1.0),
        (1.0, 0.0),
        (1.0, f64::INFINITY),
    ] {
        assert_eq!(along(three, radius, period), Err(RollingError::BadSize));
    }
    let missing = Rolling {
        centre: |t: f64| (t < 0.5).then_some(Point2::new(t, 0.0)),
        contact: line,
        period: 1.0,
        params: three,
        radius: 1.0,
    };
    assert_eq!(
        rolling_circle_cut(&missing, 0.0),
        Err(RollingError::NoPoint { at: 0.6 })
    );
}
