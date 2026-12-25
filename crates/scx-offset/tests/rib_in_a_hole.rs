// Written for solidcorex. Apache-2.0.
//! What stands in a hole and touches its wall, where the face round the hole is moved in past its top
//! (row PF8789): it keeps its height, above the hole's floor and past it. A ledge of the hole goes
//! along with the face as before. The volumes are by hand, from the sections' areas.
#![allow(clippy::unwrap_used)]

use scx_brep::{Brep, Document};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

use crate::past_an_end::{block, builds, less, moved, plate, refused, top, with};

/// The block 40 x 40 x 60 with a hole 16 x 16 from its top down to 40.
fn holed() -> Brep {
    less(
        &block([0.; 3], [40., 40., 60.]),
        &[block([12., 12., 40.], [28., 28., 70.])],
    )
}

/// A bar over the rectangle `x` by `y`, from `z[0]` to `z[1]`.
fn bar(x: [f64; 2], y: [f64; 2], z: [f64; 2]) -> Brep {
    block([x[0], y[0], z[0]], [x[1], y[1], z[1]])
}

/// The top at 60 moved to 45, between the floor at 40 and the ribs' tops, and past the floor to 39
/// and 30. `parts` are what stands on the floor: area and top of each.
fn stand(b: &Brep, parts: &[(f64, f64)]) {
    for (to, hole) in [(45., 256. * 5.), (39., 0.), (30., 0.)] {
        let from = f64::min(to, 40.);
        let ribs: f64 = parts.iter().map(|(a, h)| a * (h - from)).sum();
        moved(b, 60., to - 60., 1600. * to - hole + ribs);
    }
}

fn pin() -> Brep {
    bar([17., 23.], [17., 23.], [40., 50.])
}

/// The rib from the pin to the hole's wall, `h` its top.
fn rib(h: f64) -> Brep {
    bar([23., 28.], [19., 21.], [40., h])
}

fn across() -> Brep {
    with(&holed(), &[bar([12., 28.], [19., 21.], [40., 50.])])
}

#[test]
fn a_rib_from_a_pin_to_the_wall_stays_with_it() {
    let b = with(&holed(), &[pin(), rib(50.)]);
    moved(&b, 60., -5., 1600. * 55. - 256. * 15. + 460.);
    stand(&b, &[(46., 50.)]);
    for low in [45., 47.] {
        stand(
            &with(&holed(), &[pin(), rib(low)]),
            &[(36., 50.), (10., low)],
        );
    }
}

#[test]
fn a_rib_across_the_hole_stays() {
    stand(&across(), &[(32., 50.)]);
    let wide = bar([12., 28.], [15., 25.], [40., 50.]);
    stand(&with(&holed(), &[wide]), &[(160., 50.)]);
}

#[test]
fn ribs_with_a_bend_or_a_branch_stay() {
    let z = [40., 50.];
    let stem = bar([19., 21.], [12., 19.], z);
    let arm = bar([12., 21.], [19., 21.], z);
    stand(&with(&holed(), &[arm.clone(), stem.clone()]), &[(32., 50.)]);
    let short = bar([19., 21.], [15., 19.], z);
    stand(&with(&holed(), &[arm, short]), &[(26., 50.)]);
    let branched = with(&across(), &[stem]);
    stand(&branched, &[(46., 50.)]);
    let crossed = with(&branched, &[bar([19., 21.], [21., 28.], z)]);
    stand(&crossed, &[(60., 50.)]);
}

/// A block on the floor against one wall, or two in a corner, stands. One that fills its wall from
/// neighbour to neighbour is the same shape as a step of the hole, and goes along.
#[test]
fn a_block_on_the_wall_stays_unless_it_fills_it() {
    let z = [40., 50.];
    for y in [[12., 22.], [15., 25.]] {
        let b = with(&holed(), &[bar([12., 18.], y, z)]);
        stand(&b, &[(60., 50.)]);
    }
    for wide in [2., 6.] {
        let b = with(&holed(), &[bar([12., 12. + wide], [12., 28.], z)]);
        moved(&b, 60., -15., 1600. * 45. - (256. - 16. * wide) * 5.);
        moved(&b, 60., -21., 1600. * 39.);
    }
}

/// Ledges, each a floor above the hole's own: the face takes them along, so what stays open at 45
/// is the lower hole alone.
#[test]
fn a_ledge_of_the_hole_goes_along() {
    let ledge = |b: &Brep, open: f64| {
        moved(b, 60., -15., 1600. * 45. - open * 5.);
        moved(b, 60., -21., 1600. * 39.);
    };
    let z = [40., 50.];
    let step = with(&holed(), &[bar([22., 28.], [12., 28.], z)]);
    ledge(&step, 160.);
    ledge(&with(&step, &[bar([20., 22.], [20., 28.], z)]), 144.);
    ledge(&with(&step, &[bar([12., 22.], [22., 28.], z)]), 100.);
    let deep = |x, y| bar(x, y, [40., 55.]);
    ledge(&less(&step, &[deep([24., 26.], [19., 21.])]), 164.);
    // A floor at 50 with holes let into it: one with a slot to the wall, and slots from two walls.
    let high = less(
        &block([0.; 3], [40., 40., 60.]),
        &[block([12., 12., 50.], [28., 28., 70.])],
    );
    let slot = deep([24., 28.], [19., 21.]);
    ledge(
        &less(&high, &[deep([16., 24.], [16., 24.]), slot.clone()]),
        72.,
    );
    ledge(&less(&high, &[deep([12., 16.], [19., 21.]), slot]), 16.);
}

/// A floor with a hole in each corner fills no wall of the hole, and is one shape with thick ribs that
/// cross: it stands.
#[test]
fn a_floor_open_in_its_corners_stands() {
    let high = less(
        &block([0.; 3], [40., 40., 60.]),
        &[block([12., 12., 50.], [28., 28., 70.])],
    );
    let at = |x: f64, y: f64| bar([x, x + 4.], [y, y + 4.], [40., 55.]);
    let b = less(
        &high,
        &[at(12., 12.), at(24., 12.), at(12., 24.), at(24., 24.)],
    );
    moved(&b, 60., -19., 1600. * 41. - 256. + 192. * 10.);
    moved(&b, 60., -21., 1600. * 39. + 192. * 11.);
    moved(&b, 60., -30., 1600. * 30. + 192. * 20.);
}

/// A bar from wall to wall over the floor, from 45 to 50: it stays while the walls hold some of it, and
/// would be loose from its underside on.
#[test]
fn a_hanging_bar_stays_as_long_as_the_walls_hold_it() {
    let b = with(&holed(), &[bar([12., 28.], [19., 21.], [45., 50.])]);
    for (to, over) in [(48., 160.), (46., 160.), (45., 0.), (43., 0.)] {
        moved(&b, 60., to - 60., 1600. * to - 256. * (to - 40.) + over);
    }
    // A leg as wide as the bar holds it; one set in from its sides is not read, and the move refused.
    let leg = with(&b, &[bar([19., 21.], [19., 21.], [40., 45.])]);
    moved(&leg, 60., -17., 1600. * 43. - 256. * 3. + 160. + 4. * 5.);
    let thin = with(&b, &[bar([19., 21.], [19.5, 20.5], [40., 45.])]);
    moved(&thin, 60., -12., 1600. * 48. - 256. * 8. + 160. + 2. * 5.);
    refused(&thin, 60., -17.);
}

/// The other way about: a plate raised past the floor of a slot in a boss on it, open to its side.
#[test]
fn a_slot_open_to_a_bosss_side_stays_open() {
    let boss = with(&plate(), &[block([12., 12., 20.], [28., 28., 40.])]);
    for (x, area) in [([20., 30.], 16.), ([10., 30.], 32.)] {
        let b = less(&boss, &[bar(x, [19., 21.], [30., 50.])]);
        moved(&b, 20., 15., 1600. * 35. + 256. * 5. - area * 10.);
        moved(&b, 20., 25., 1600. * 45. - area * 15.);
    }
}

#[test]
fn a_turned_body_keeps_its_rib() {
    let doc = Document::default();
    let turn = Affine::rotation(Point3::new(3., -7., 11.), Vec3::new(1., 2., 3.), 0.7).unwrap();
    for (b, area) in [(with(&holed(), &[pin(), rib(50.)]), 46.), (across(), 32.)] {
        let mut draft = b.edit();
        draft.transform(&turn, &doc).unwrap();
        let turned = draft.finish(&doc).unwrap().0;
        // Turning keeps the faces' ids.
        let f = top(&b, 60.);
        builds(&turned, &[(f, -15.)], 1600. * 45. - 256. * 5. + area * 10.);
        builds(&turned, &[(f, -21.)], 1600. * 39. + area * 11.);
    }
}
