// Written for solidcorex. Apache-2.0.
//! Row PF7527: one outer face of a lofted tube split along its sides, thickened, then copied out
//! again. The tube is a sheet through three closed splines of four points each, 50 apart, its
//! lower part cut off by a plane 10 above the axis and parted by the sheet's seam.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_curve::Curve;
use scx_make::PatchSide;
use scx_make::loft::{Leave, loft_sheet};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_offset::{Join, Thicken, thicken};

use crate::sc_b12::{all_faces, mm, near, offset_copy_ids, plane, sound, thick, vol, with_cx};

/// The closed cubic through `pts` in the plane at `y`, twice continuously differentiable all
/// round, its knots the distances between the points to the power `power`, over `[0, 1]`.
fn ring(pts: [[f64; 2]; 4], y: f64, power: f64) -> PatchSide {
    let next = |i: usize| (i + 1) % 4;
    let prev = |i: usize| (i + 3) % 4;
    let mut h: [f64; 4] = core::array::from_fn(|i| {
        let (p, q) = (pts[i], pts[next(i)]);
        fmath::powf(fmath::hypot(q[0] - p[0], q[1] - p[1]), power)
    });
    let whole: f64 = h.iter().sum();
    h = h.map(|x| x / whole);
    let mut t = [0.0; 5];
    for i in 0..4 {
        t[i + 1] = t[i] + h[i];
    }
    t[4] = 1.0;
    // the second derivatives at the points: diagonally dominant, by Gauss-Seidel
    let mut m = [[0.0; 2]; 4];
    for _ in 0..200 {
        for i in 0..4 {
            for c in 0..2 {
                let slope = |i: usize| (pts[next(i)][c] - pts[i][c]) / h[i];
                let (a, d) = (h[prev(i)], h[i]);
                let rest = 6.0 * (slope(i) - slope(prev(i)));
                m[i][c] = (rest - a * m[prev(i)][c] - d * m[next(i)][c]) / (2.0 * (a + d));
            }
        }
    }
    // the piece from point `i`, polarised at three parameters
    let blossom = |i: usize, at: [f64; 3]| {
        let [a, b, c] = at.map(|x| x - t[i]);
        let of = |k: usize| {
            let (m0, m1) = (m[i][k], m[next(i)][k]);
            let c1 = (pts[next(i)][k] - pts[i][k]) / h[i] - h[i] * (2.0 * m0 + m1) / 6.0;
            let c3 = (m1 - m0) / (6.0 * h[i]);
            pts[i][k]
                + c1 * (a + b + c) / 3.0
                + 0.5 * m0 * (a * b + b * c + c * a) / 3.0
                + c3 * a * b * c
        };
        [of(0), y, of(1)]
    };
    let knots = vec![0.0, 0.0, 0.0, 0.0, t[1], t[2], t[3], 1.0, 1.0, 1.0, 1.0];
    let points = (0..7)
        .map(|j| blossom(j.min(3), [knots[j + 1], knots[j + 2], knots[j + 3]]))
        .collect();
    let c = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
    PatchSide::new(Curve::Nurbs(Arc::new(c)), Extent1d::new(0.0, 1.0).unwrap())
}

fn tube(power: f64) -> Brep {
    let sections = [
        ([[-30., 0.], [0., -20.], [30., 0.], [0., 20.]], -50.0),
        ([[-36., 2.], [0., -26.], [38., 0.], [2., 24.]], 0.0),
        ([[-25., 0.], [0., -22.], [28., 4.], [0., 18.]], 50.0),
    ]
    .map(|(pts, y)| vec![ring(pts, y, power)]);
    let sheet = with_cx(|cx| loft_sheet(&sections, 3, [Leave::default(); 2], cx))
        .unwrap()
        .body;
    let tool = plane([0.0, 0.0, 10.0], [0.0, 0.0, 1.0]);
    with_cx(|cx| split_faces(&sheet, &all_faces(&sheet), &[Tool::Surface(&tool)], cx))
        .unwrap()
        .body
}

/// The area to `accuracy` relative: the shared `area` asks 1e-12, which a fitted net's many
/// spans make slow.
fn area_to(b: &Brep, accuracy: f64) -> f64 {
    let accuracy = RelAccuracy::new(accuracy).unwrap();
    let mut budget = Budget::unlimited();
    let found = scx_mass::area(b, accuracy, &mut Scratch::new(), &mut budget, &Stop::new());
    found.unwrap().value
}

/// `sheet` thickened as `how` says, its proofs made as `proofs` says.
fn thick_by(sheet: &Brep, how: Thicken, proofs: Proofs) -> Brep {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = thicken(sheet, how, Join::Extend, &mut cx);
    made.unwrap_or_else(|e| panic!("{proofs:?}, {how:?}: {e:?}"))
        .body
}

/// The integrals over the saddle `z = x y / 40` on `[0, 20]^2` of the area and of the Gauss
/// curvature, by Simpson's rule: with `w = 1 + (x^2 + y^2) / 1600`, `sqrt w` and
/// `-w^(-3/2) / 1600`.
fn saddle() -> [f64; 2] {
    let n = 40;
    let weight = |i: i32| match i {
        0 => 1.0,
        i if i == n => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    let step = 20.0 / f64::from(n);
    let mut sums = [0.0; 2];
    for i in 0..=n {
        for j in 0..=n {
            let (x, y) = (step * f64::from(i), step * f64::from(j));
            let w = 1.0 + (x * x + y * y) / 1600.0;
            let k = weight(i) * weight(j) * step * step / 9.0;
            sums[0] += k * w.sqrt();
            sums[1] -= k / (w * w.sqrt() * 1600.0);
        }
    }
    sums
}

/// The saddle `z = x y / 40` over `[0, 20]^2` parted by two planes askew to its iso lines, in
/// three pieces, thickened by 1 either way: one solid of the saddle's own volume (Steiner's
/// `2 h A + 2/3 h^3 K` for the two together), its pieces' offsets meeting along the parting
/// edges. Each piece's far face then moves on by 0.7: the areas together are `2 A + 2 d^2 K` at
/// `d = 1.7`. In both proof modes.
#[test]
fn a_saddle_parted_askew_is_thickened_and_its_faces_moved_on() {
    use scx_num::extent2d::Extent2d;
    use scx_num::vector2d::Point2;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [0.0; 3],
        [0.0, 20.0, 0.0],
        [20.0, 0.0, 0.0],
        [20.0, 20.0, 10.0],
    ];
    let net = NurbsSurface::new(line(), line(), Net::new(2, 2, points).unwrap(), None).unwrap();
    let surface = scx_surface::Surface::Nurbs(Arc::new(net));
    let unit = Extent2d::from_corners(Point2::new(0.0, 0.0), Point2::new(1.0, 1.0)).unwrap();
    let whole = with_cx(|cx| scx_make::face(&surface, &scx_make::Bound::Box(unit), cx)).unwrap();
    let [one, two] = [
        plane([7.0, 0.0, 0.0], [1.0, -0.2, 0.0]),
        plane([14.0, 0.0, 0.0], [1.0, 0.1, 0.0]),
    ];
    let tools = [Tool::Surface(&one), Tool::Surface(&two)];
    let sheet = with_cx(|cx| split_faces(&whole.body, &[whole.faces], &tools, cx))
        .unwrap()
        .body;
    assert_eq!(all_faces(&sheet).len(), 3);
    let [a, k] = saddle();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (mut volume, mut moved) = (0.0, 0.0);
        for how in [Thicken::Out(mm(1.0)), Thicken::In(mm(1.0))] {
            let solid = thick_by(&sheet, how, proofs);
            // three pieces, their three offsets and the walls of the eight rim edges
            assert_eq!(all_faces(&solid).len(), 3 + 3 + 8, "{how:?}");
            sound("the solid", &solid);
            volume += vol(&solid);
            let mut far = 0;
            for f in all_faces(&solid) {
                // the offsets' faces are the splines off the saddle itself
                let b = solid.face(f).unwrap().uv_box().unwrap();
                let p = solid
                    .face(f)
                    .unwrap()
                    .surface()
                    .point(b.min().lerp(b.max(), 0.5));
                let area_here = area_to(&offset_copy_ids(&solid, &[f], 0.0), 1e-3);
                if area_here < 50.0 || (p.z - p.x * p.y / 40.0).abs() < 0.5 {
                    continue;
                }
                moved += area_to(&offset_copy_ids(&solid, &[f], 0.7), 1e-7);
                far += 1;
            }
            assert_eq!(far, 3, "{how:?}");
        }
        near("the two solids", volume, 2.0 * a + 2.0 / 3.0 * k, 1e-6);
        near(
            "the faces moved on",
            moved,
            2.0 * a + 2.0 * 1.7 * 1.7 * k,
            1e-5,
        );
    }
}

/// The tube split 10 above its axis, thickened outwards by 3.2: a solid of six faces and six
/// walls, Full clean, and its widest outer face moved out by 0.7. The area is the integral
/// `A + 3.9 H + 3.9^2 K` over the piece of the sheet the plane and the seam bound, found apart
/// from this program from the splines alone.
#[test]
fn a_split_lofted_tubes_face_is_thickened_and_moved_on() {
    let solid = thick(&tube(0.5), Thicken::In(mm(3.2))).unwrap();
    assert_eq!(crate::sc_b12::counts(&solid), [12, 24, 12]);
    sound("the tube", &solid);
    let sized = all_faces(&solid)
        .into_iter()
        .map(|f| (area_to(&offset_copy_ids(&solid, &[f], 0.0), 1e-3), f));
    let (_, outer) = sized.max_by(|a, b| a.0.total_cmp(&b.0)).unwrap();
    let out = offset_copy_ids(&solid, &[outer], 0.7);
    assert_eq!(all_faces(&out).len(), 1);
    near("moved on", area_to(&out, 1e-8), 12_154.547_635, 2e-6);
}
