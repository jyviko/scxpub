// Written for solidcorex. Apache-2.0.
//! SolidCraft's `weld_surfacing_tests.rs`: a layer is the picked faces copied out and thickened
//! away from the part, its outer edges square, rounded or chamfered as deep as the layer, the
//! next layer the thicker one less the first, or its top the union of a row of beads. The
//! region's snapping, its notices and the refused rows are the app's.

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_offset::Thicken;
use scx_planar::{Segment, Sense};

use super::line;
use crate::sc_b12::{
    block, chamfer, circle, common, copy_faces, cut, cylinder, extrude_in, extrude_xy, fillet,
    frame, inside, mm, near, p2, reach_box, sound, thick, union, vol,
};

const TOP: [f64; 3] = [20.0, 12.5, 10.0];
const L: f64 = 40.0;
const W: f64 = 25.0;

fn part() -> Brep {
    block([0.0; 3], [L, W, 10.0])
}

/// The faces of `part` at `picks` thickened by `t` towards `side`.
fn layer(part: &Brep, picks: &[[f64; 3]], side: [f64; 3], t: f64) -> Brep {
    let how = Thicken::Toward {
        point: Point3::from(side),
        thickness: mm(t),
    };
    thick(&copy_faces(part, picks), how).unwrap_or_else(|e| panic!("{t} thick: {e:?}"))
}

fn flat(t: f64) -> Brep {
    layer(&part(), &[TOP], [20.0, 12.5, 30.0], t)
}

fn is(case: &str, body: &Brep, want: f64) {
    sound(case, body);
    near(case, vol(body), want, 1e-9);
}

/// The middles of the flat layer's edges at height `z`.
fn rim(z: f64) -> [[f64; 3]; 4] {
    [
        [L / 2.0, 0.0, z],
        [L, W / 2.0, z],
        [L / 2.0, W, z],
        [0.0, W / 2.0, z],
    ]
}

/// `a_layer_on_a_flat_face_with_each_kind_of_edge`: the edges rounded or chamfered down to the
/// part. Each side's strip keeps a quarter circle or half a square, each corner what both of its
/// strips hold: `2 r^3 / 3` or `r^3 / 3`.
#[test]
fn a_layer_s_edges_are_rounded_or_run_out_over_its_whole_height() {
    let r = 3.0;
    let square = flat(r);
    is("square", &square, L * W * r);
    let (lo, hi) = reach_box(&square);
    assert!((lo[2] - 10.0).abs() < 1e-9 && (hi[2] - 13.0).abs() < 1e-9);
    let slab = |strip: f64, corner: f64| {
        (L - 2.0 * r) * (W - 2.0 * r) * r + 2.0 * (L - 2.0 * r + W - 2.0 * r) * strip + 4.0 * corner
    };
    let cube = r * r * r;
    is(
        "rounded",
        &fillet(&square, &rim(13.0), r),
        slab(PI * r * r / 4.0, 2.0 * cube / 3.0),
    );
    is(
        "run out",
        &chamfer(&square, &rim(13.0), r),
        slab(r * r / 2.0, cube / 3.0),
    );
}

/// `two_layers_are_two_bodies` and `the_top_of_two_layers_keeps_its_plan_corners_square`.
#[test]
fn a_second_layer_is_the_thicker_one_less_the_first() {
    let (first, both) = (flat(2.0), flat(4.0));
    let second = cut(&both, &first);
    is("second", &second, L * W * 2.0);
    let (lo, hi) = reach_box(&second);
    assert!((lo[2] - 12.0).abs() < 1e-9 && (hi[2] - 14.0).abs() < 1e-9);
    // the whole 4 thick rounded by 2 along its top
    let r = 2.0;
    let lost = 2.0 * (L - 2.0 * r + W - 2.0 * r) * (1.0 - PI / 4.0) * r * r + 4.0 * r * r * r / 3.0;
    let top = cut(&fillet(&both, &rim(14.0), r), &first);
    is("second, rounded", &top, L * W * 2.0 - lost);
    // just over the first layer the corner is still square
    assert!(inside(&top, [39.9, 24.8, 12.02]));
}

/// `a_round_region_of_the_face`: rounded over its whole height the disc is a cylinder of radius 5
/// with a quarter torus round it.
#[test]
fn a_round_region_s_layer_is_rounded_to_a_quarter_torus() {
    let column = extrude_xy(circle([20.0, 12.5], 8.0), 0.0, 40.0);
    let disc = common(&flat(3.0), &column);
    is("disc", &disc, PI * 64.0 * 3.0);
    let ring = 2.0 * PI * (5.0 + 4.0 / PI) * (PI * 9.0 / 4.0);
    is(
        "disc, rounded",
        &fillet(&disc, &[[28.0, 12.5, 13.0]], 3.0),
        PI * 75.0 + ring,
    );
}

/// `a_shaft_a_bore_and_a_bore_the_layer_closes`: SolidCraft halves its way to the thickest that
/// builds in a bore of 2.5, between 2.4 and 2.5.
#[test]
fn a_layer_on_a_shaft_or_in_a_bore_is_a_tube() {
    let up = [0.0, 0.0, 1.0];
    let shaft = cylinder([0.0; 3], up, 4.0, 20.0);
    let on = layer(&shaft, &[[4.0, 0.0, 10.0]], [12.0, 0.0, 10.0], 2.0);
    is("shaft", &on, PI * 20.0 * 20.0);
    let bored = |r: f64| {
        cut(
            &block([-10.0, -10.0, 0.0], [20.0, 20.0, 20.0]),
            &cylinder([0.0, 0.0, -1.0], up, r, 22.0),
        )
    };
    let lined = layer(&bored(5.0), &[[5.0, 0.0, 10.0]], [2.0, 0.0, 10.0], 2.0);
    is("bore", &lined, PI * 16.0 * 20.0);
    let small = bored(2.5);
    let tight = layer(&small, &[[2.5, 0.0, 10.0]], [1.0, 0.0, 10.0], 2.4);
    is("tight", &tight, PI * (6.25 - 0.01) * 20.0);
    let closed = thick(
        &copy_faces(&small, &[[2.5, 0.0, 10.0]]),
        Thicken::Toward {
            point: Point3::new(1.0, 0.0, 10.0),
            thickness: mm(3.0),
        },
    );
    assert!(closed.is_err(), "3 thick in a bore of 2.5: {closed:?}");
}

/// `two_faces_across_an_edge_take_one_layer`: the corner between them is square.
#[test]
fn a_layer_over_an_edge_fills_the_corner() {
    let picks = [TOP, [40.0, 12.5, 5.0]];
    let over = layer(&part(), &picks, [20.0, 12.5, 30.0], 3.0);
    is("two faces", &over, 3000.0 + 750.0 + 225.0);
}

/// `bead_rows_lie_within_the_layer`: beads 10 wide and 3 high, 5 apart along the longer edge,
/// united and cut to the face. The first and the last stand on its edges, so ten halves of the
/// pitch are under the arcs.
#[test]
fn a_row_of_beads_is_the_envelope_of_its_arcs() {
    let (half, h) = (5.0, 3.0);
    let r = (half * half + h * h) / (2.0 * h);
    let along = frame([0.0, 0.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let bead = |mid: f64| {
        let arc = Segment::arc(
            p2(mid, h - r),
            p2(mid + half, 0.0),
            p2(mid - half, 0.0),
            Sense::Forward,
        );
        let base = line([mid - half, 0.0], [mid + half, 0.0]);
        extrude_in(&along, vec![base, arc], Vec::new(), -1.0, L + 1.0)
    };
    let rows = (1..6).fold(bead(0.0), |b, i| union(&b, &bead(5.0 * f64::from(i))));
    let room = union(&flat(h), &block([0.0, 0.0, 10.0 + h], [L, W, h]));
    let laid = common(&rows, &room);
    // the integral of the arc's height from its middle to half the pitch
    let to = 2.5;
    let under = (h - r) * to + (to * (r * r - to * to).sqrt() + r * r * fmath::asin(to / r)) / 2.0;
    is("rows", &laid, 10.0 * under * L);
    let (lo, hi) = reach_box(&laid);
    for (got, want) in [(lo[2], 10.0), (hi[2], 13.0), (lo[1], 0.0), (hi[1], W)] {
        assert!((got - want).abs() < 1e-9, "{lo:?} to {hi:?}");
    }
}
