// Written for solidcorex. Apache-2.0.
//! Row `PF6816`: a cylinder's seam that starts on a rim within coincidence and crosses it
//! again a little way on. Stage 2 reads that crossing as the touch of the seam's start on both
//! the rim's faces ([`crate::points::face_touch_of_vertex`]), whichever has the lower number,
//! and the sliver beside the seam is removed once. The bodies are the closed form's either
//! way; that either face's section may end at the seam's start is
//! [`crate::faceface`]'s `seam_corner_tests`.

use scx_brep::{Brep, Document, FaceId};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::{Span, extrude};

use super::face_face::cyl;
use super::whole::{INTERSECT, SUBTRACT, UNION, checked, volume};
use super::{pt, run};

/// The cylinder's tilt to the rim (radians), its seam start's height over the rim, its radius
/// and its height: the seam crosses the rim `D / sin(TILT)`, 5e-5, from its start.
const TILT: f64 = 0.02;
const D: f64 = 1e-6;
const R: f64 = 1.0;
const H: f64 = 4.0;

/// `y <= -|z|`, `y >= -1`, over `-1 <= x <= 6`, its volume 7: the rim on the x axis. The face of
/// `z > 0` first, or the other; the two faces in id order either way.
pub(crate) fn wedge(upper_first: bool, doc: Document) -> (Brep, [FaceId; 2]) {
    let p = Point2::new;
    let corners = if upper_first {
        [p(0.0, 0.0), p(-1.0, 1.0), p(-1.0, -1.0)]
    } else {
        [p(-1.0, -1.0), p(0.0, 0.0), p(-1.0, 1.0)]
    };
    let sides = (0..3).map(|i| Segment::line(corners[i], corners[(i + 1) % 3]));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let frame = Frame::new(pt([-1.0, 0.0, 0.0]), Vec3::X, Vec3::Y).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(7.0));
    let made = extrude(&region, &frame, span, &doc).unwrap();
    let walls = &made.faces.walls[0];
    let [upper, lower] = if upper_first {
        [walls[0], walls[2]]
    } else {
        [walls[1], walls[0]]
    };
    assert_eq!(upper < lower, upper_first, "the faces' order");
    let faces = [upper.min(lower), upper.max(lower)];
    (made.body, faces)
}

/// The cylinder on the rim's open side, its seam towards the rim, going down into the wedge.
pub(crate) fn tilted(doc: Document) -> Brep {
    let (s, c) = (fmath::sin(TILT), fmath::cos(TILT));
    cyl(
        [R * s, D + R * c, 0.0],
        [c, -s, 0.0],
        [-s, -c, 0.0],
        R,
        H,
        doc,
    )
}

/// The volume the two share, by Simpson's rule on slices square to the cylinder's axis. At `h`
/// from its base the rim stands `e = (h sin - D) / cos` inside the wall, and the wedge's slice
/// is `p <= e - |z| / cos`, `p` in from the wall's lowest line, itself at
/// `R - sqrt(R^2 - z^2)`.
fn shared() -> f64 {
    let (s, c) = (fmath::sin(TILT), fmath::cos(TILT));
    let simpson = |lo: f64, hi: f64, f: &dyn Fn(f64) -> f64| {
        let n = 400_u32;
        let w = (hi - lo) / f64::from(n);
        let sum: f64 = (0..=n)
            .map(|i| {
                let k = match i {
                    0 | 400 => 1.0,
                    i if i % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                k * f(lo + w * f64::from(i))
            })
            .sum();
        sum * w / 3.0
    };
    let slice = |h: f64| {
        let e = (h * s - D) / c;
        // where the wedge's side meets the wall: (R - e + z / c)^2 + z^2 = R^2
        let (qa, qb, qc) = (1.0 + 1.0 / (c * c), (R - e) / c, (R - e) * (R - e) - R * R);
        let z = (-qb + (qb * qb - qa * qc).sqrt()) / qa;
        2.0 * simpson(0.0, z, &|z| e - z / c - (R - (R * R - z * z).sqrt()))
    };
    simpson(D / s, H, &slice)
}

#[test]
fn a_seams_touch_on_a_rim_is_both_faces_and_removes_one_sliver() {
    let doc = Document::default();
    let cylinder = tilted(doc);
    let both = shared();
    let whole = core::f64::consts::PI * R * R * H;
    for upper_first in [true, false] {
        let (wedge, faces) = wedge(upper_first, doc);
        for wedge_first in [true, false] {
            let (a, b) = if wedge_first {
                (&wedge, &cylinder)
            } else {
                (&cylinder, &wedge)
            };
            let what = format!("upper first {upper_first}, wedge first {wedge_first}");
            let met = run(a, b).unwrap();
            // the one crossing, named by the rim and by each of its faces: always both faces'
            assert!(
                !met.touches.is_empty() && met.touches.iter().all(|t| t.faces == faces),
                "{what}: {:?}",
                met.touches
            );
            let less = if wedge_first { 7.0 } else { whole };
            for (which, want) in [
                (INTERSECT, both),
                (SUBTRACT, less - both),
                (UNION, 7.0 + whole - both),
            ] {
                let done = checked(a, b, which, doc);
                let v = volume(&done.body);
                // the sliver beside the seam, on the wall alone, and one beside the base's
                // circle, on the wall and the base: each once
                let areas: Vec<f64> = done.body.removed().iter().map(|r| r.area).collect();
                assert!(
                    matches!(areas.as_slice(), [p, q] if (p - q).abs() > 1.0),
                    "{what} {which:?}: {areas:?}"
                );
                assert!((v - want).abs() <= 1e-8, "{what} {which:?}: {v} {want}");
            }
        }
    }
}
