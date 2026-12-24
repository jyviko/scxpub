// Written for solidcorex. Apache-2.0.
//! Solidcore's #36526: a mill whose rim is rounded by a round, not drawn round, is a tool to
//! sweep, and what it sweeps is what its sections' stadiums hold.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI, SQRT_2, TAU};

use scx_brep::Brep;
use scx_brep::op::PlainCx;
use scx_make::{Motion, sweep_solid};
use scx_num::vector3d::{Point3, Vec3};

use crate::sc::{area, chamfer, cut, cylinder, edge_at, round, sound, union, vol};

const UP: [f64; 3] = [0.0, 0.0, 1.0];

fn turn(y: f64, angle: f64) -> Motion {
    Motion::Turn {
        origin: Point3::new(0.0, y, 0.0),
        axis: Vec3::Z,
        angle,
    }
}

/// What `tool` sweeps, judged on its volume and area; what is wrong with it.
fn ask(what: &str, tool: &Brep, motion: &Motion, want: [f64; 2]) -> Option<String> {
    let made = sweep_solid(
        tool,
        motion,
        &mut PlainCx::new().cx(&scx_brep::Document::default()),
    );
    let made = match made {
        Ok(made) => made,
        Err(e) => return Some(format!("{what}: refused: {e:?}")),
    };
    sound(what, &made.body);
    let got = [vol(&made.body), area(&made.body)];
    let near = got.iter().zip(want).all(|(g, w)| (g - w).abs() <= 1e-7 * w);
    (!near).then(|| format!("{what}: {:?}, {got:?}, want {want:?}", made.route))
}

/// A drum of radius `R` = 3 and height `H` = 6 about the z axis, `n` of its rims rounded by `r`:
/// its volume `V` is `pi R^2 H` less, for each round, the corner `r^2 (1 - pi / 4)` turned about
/// the axis (Pappus). Its silhouette from the side has area `S = 2 R H - 2 n r^2 (1 - pi / 4)` and
/// outline `P = 4 R + 2 H - n r (4 - pi)`; its own area is `A`. Carried level by `L`, along a
/// line or an arc wider than itself, each slice is a disc of radius `q` and sweeps
/// `pi q^2 + 2 q L`: `V + L S`, and the walls `A + L P`. Lowered by `L`: `V + pi R^2 L`,
/// `A + 2 pi R L`.
#[test]
fn a_mill_with_filleted_rims_is_carried() {
    let (big, high, length) = (3.0, 6.0, 9.0);
    let mut wrong = Vec::new();
    for (r, rims) in [(1.0, &[0.0][..]), (0.4, &[0.0, 6.0])] {
        let drum = cylinder([0.0; 3], UP, big, high);
        let edges: Vec<_> = rims
            .iter()
            .map(|&z| edge_at(&drum, [-big, 0.0, z]))
            .collect();
        let mill = round(&drum, &edges, r).unwrap();
        let n = if rims.len() == 1 { 1.0 } else { 2.0 };
        let corner = r * r * (big - r / 2.0) - PI * r * r / 4.0 * (big - r + 4.0 * r / (3.0 * PI));
        let volume = PI * big * big * high - n * TAU * corner;
        let side = 2.0 * big * high - 2.0 * n * r * r * (1.0 - PI / 4.0);
        let round_area = TAU * ((big - r) * FRAC_PI_2 * r + r * r);
        let flat = PI * (big - r) * (big - r);
        let own = TAU * big * (high - n * r) + n * (round_area + flat) + (2.0 - n) * PI * big * big;
        let outline = 4.0 * big + 2.0 * high - n * r * (4.0 - PI);
        assert!((vol(&mill) - volume).abs() < 1e-7 * volume);
        assert!((area(&mill) - own).abs() < 1e-7 * own);
        let level = [volume + length * side, own + length * outline];
        let lowered = [volume + PI * big * big * length, own + TAU * big * length];
        let slid = Motion::Translate(Vec3::new(0.0, length, 0.0));
        let down = Motion::Translate(Vec3::new(0.0, 0.0, -length));
        let n = rims.len();
        wrong.extend(ask(&format!("{n} rims of {r}, slid"), &mill, &slid, level));
        wrong.extend(ask(
            &format!("{n} rims of {r}, lowered"),
            &mill,
            &down,
            lowered,
        ));
        let round_12 = turn(12.0, length / 12.0);
        wrong.extend(ask(
            &format!("{n} rims of {r}, turned"),
            &mill,
            &round_12,
            level,
        ));
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A stepped mill, its foot chamfered and both rims of its neck rounded, turned about an axis
/// along its own. Every slice square to the axis is a disc of radius `q`, its centre `d` from the
/// turn's axis and carried by `L = d t`, so it sweeps `pi q^2 + 2 q L`: with the integrals of `q`
/// and `q^2` over the chamfer (a cone from 3.2 to 4 over 0.8), the foot (4 by 3.5), the lower
/// round (`q = 2.9 - sqrt(r^2 - s^2)`, `s` from 0 to `r`), the neck (2.4 by 4.4) and the upper
/// round (`q = 1.9 + sqrt(r^2 - s^2)`). Its area is the tool's own, twice its profile's length
/// times `L` (the walls outside and inside), and `2 L` times the widths of its flats: 3.2, 1.9
/// and the step's 4 - 2.9.
#[test]
fn a_turned_stepped_mill_with_rounded_rims_is_its_slices() {
    let mill = union(
        &cylinder([0.0; 3], UP, 4.0, 4.3),
        &cylinder([0.0, 0.0, 4.3], UP, 2.4, 5.4),
    );
    let r = 0.5;
    let mill = chamfer(&mill, &[edge_at(&mill, [-4.0, 0.0, 0.0])], 0.8).unwrap();
    let mill = round(&mill, &[edge_at(&mill, [-2.4, 0.0, 4.3])], r).unwrap();
    let mill = round(&mill, &[edge_at(&mill, [-2.4, 0.0, 9.7])], r).unwrap();
    let quarter = PI * r * r / 4.0;
    let first = 0.8 * 3.6 + 4.0 * 3.5 + (2.9 * r - quarter) + 2.4 * 4.4 + (1.9 * r + quarter);
    let second = 0.8 * (3.2 * 3.2 + 3.2 * 4.0 + 16.0) / 3.0
        + 16.0 * 3.5
        + (2.9 * 2.9 * r - 5.8 * quarter)
        + 2.4 * 2.4 * 4.4
        + (1.9 * 1.9 * r + 3.8 * quarter)
        + 4.0 * r * r * r / 3.0;
    let slant = 0.8 * SQRT_2;
    let own = PI * (3.2 * 3.2 + 1.9 * 1.9 + 16.0 - 2.9 * 2.9)
        + PI * 7.2 * slant
        + TAU * (4.0 * 3.5 + 2.4 * 4.4 + (2.9 + 1.9) * r * FRAC_PI_2);
    let profile = slant + 3.5 + 4.4 + PI * r;
    assert!((vol(&mill) - PI * second).abs() < 1e-7 * PI * second);
    assert!((area(&mill) - own).abs() < 1e-7 * own);
    let angle = 50.3551_f64.to_radians();
    let length = 16.6 * angle;
    let want = [
        PI * second + 2.0 * length * first,
        own + 2.0 * length * (profile + 3.2 + 1.9 + 1.1),
    ];
    let wrong = ask("the stepped mill", &mill, &turn(16.6, angle), want);
    assert!(wrong.is_none(), "{wrong:?}");
}

/// A tube with its outer rim rounded, turned: its bore's track is kept. Radii 3 and 1, height 6,
/// the rim rounded by 0.5, turned a quarter about an axis 12 away: past the bore's own width the
/// filled tube's slices, but for the bore the move leaves none of.
#[test]
fn a_tube_with_a_filleted_rim_keeps_its_bore() {
    let tube = cut(
        &cylinder([0.0; 3], UP, 3.0, 6.0),
        &cylinder([0.0, 0.0, -1.0], UP, 1.0, 8.0),
    );
    let tube = round(&tube, &[edge_at(&tube, [-3.0, 0.0, 0.0])], 0.5).unwrap();
    let r: f64 = 0.5;
    let corner = r * r * (3.0 - r / 2.0) - PI * r * r / 4.0 * (3.0 - r + 4.0 * r / (3.0 * PI));
    let filled = 54.0 * PI - TAU * corner;
    let side = 36.0 - 2.0 * r * r * (1.0 - PI / 4.0);
    let made = sweep_solid(
        &tube,
        &turn(12.0, FRAC_PI_2),
        &mut PlainCx::new().cx(&scx_brep::Document::default()),
    )
    .unwrap();
    sound("the tube", &made.body);
    let (got, want) = (vol(&made.body), filled + 6.0 * PI * side);
    assert!((got - want).abs() < 1e-7 * want, "{got}, want {want}");
}
