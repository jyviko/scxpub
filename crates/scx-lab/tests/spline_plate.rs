// Written for solidcorex. Apache-2.0.
//! The plate with a spline side (PF7661): what `extruded`, the three rounds and `raised` build,
//! by the volumes the case's header derives from the outline alone.

use std::collections::BTreeMap;

use scx_lab::case::Value;
use scx_lab::run::{Mode, run};
use scx_lab::{Point, load};

const CASE: &str = include_str!("../cases/spline_plate.rhai");

/// The case at `at`, in both modes: a clean body of volume `want`. Every wall and round holds its
/// surface within the zone, 1e-5; the round and the walls over its contact line are under 45 long
/// and 14 across, 630 square mm, so a volume is within 6.3e-3 of the truth.
fn holds(at: &[(&str, &str)], want: f64) {
    let point: BTreeMap<String, Value> = at
        .iter()
        .map(|&(k, v)| (k.to_string(), Value::Text(v.to_string())))
        .collect();
    let case = load(CASE, &Point::from(point)).unwrap_or_default();
    assert!(!case.nodes.is_empty(), "the script makes no shape");
    let modes = run(&case, &Mode::BOTH).modes;
    assert_eq!(modes.len(), 2);
    for m in modes {
        assert!(m.not_made.is_none() && m.findings.is_empty(), "{m:?}");
        let got = m.volume.map_or(f64::NAN, |v| v.0);
        assert!((got - want).abs() <= 6.3e-3, "{at:?}: {got}, want {want}");
    }
}

#[test]
fn a_rounded_spline_side_takes_off_its_volume() {
    holds(&[("tool", "none")], 10935.084_632_829);
    holds(&[("tool", "none"), ("side", "s")], 7_949.080_748_620);
    holds(
        &[("tool", "none"), ("side", "s"), ("sides", "both")],
        7_898.161_497_239,
    );
}

#[test]
fn a_chord_is_the_ball_it_spans() {
    holds(
        &[("tool", "none"), ("side", "s"), ("round", "chord")],
        7_974.540_429_486,
    );
}

/// The outline read back from the body is the flat top's: ten times its area, and the
/// curvature round leaves the ball's flat top.
#[test]
fn the_flat_top_is_pulled_up() {
    holds(&[("tool", "alone")], 10_022.672_801_330);
    holds(
        &[("tool", "alone"), ("side", "s"), ("round", "curvature")],
        6_813.614_302_990,
    );
}

#[test]
fn the_flat_top_is_joined() {
    holds(&[("side", "s")], 14_762.695_051_609);
}
