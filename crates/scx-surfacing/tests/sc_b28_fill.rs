// Written for solidcorex. Apache-2.0.
//! SolidCraft's fill of a rim with a spline side bulging off its plane (batch B28 of row
//! PF3018), restated on [`patch_edges`]. The test names its SolidCraft test and path.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::loft::{Loft, Section, loft};
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_repair::Fill;
use scx_surfacing::FeatureError;
use scx_surfacing::fill::{FillCause, PatchSpec, patch_edges};

/// A section in the plane `y = y0`, given as (x, z) points: its frame's x along z, its y along
/// x, so its normal is +y.
fn section(y0: f64, segs: Vec<Segment>) -> Section {
    let f = Frame::new(Point3::new(0.0, y0, 0.0), Vec3::Y, Vec3::Z).unwrap();
    Section::new(f, segs)
}

/// World (x, z) in a [`section`]'s coordinates.
fn xz(x: f64, z: f64) -> Point2 {
    Point2::new(z, x)
}

/// SolidCraft's `a_spline_edge_bulging_out_of_plane_is_never_given_a_flat_face`
/// (`crates/kernel-solidcore/src/fill.rs`), a 20 x 10 rim on z = 0 whose
/// side on y = 0 is a cubic with its second control point raised 1.5 (the walls below it 5
/// deep, here a loft from that side's section to a flat one at y = 10, its top taken off).
/// No plane holds the rim, so the patch is not a plane, and the patched body is a solid
/// clean under the Full check (its rim edges on the patch within tolerance, as SolidCraft
/// holds the peak and the edges to the face). The same with a side of 64 spans whose 31st control
/// point is raised 1.5, a bump a few spans wide: filled so too, or refused as not supported,
/// as SolidCraft allows; never a plane.
#[test]
fn a_spline_edge_bulging_out_of_plane_is_never_given_a_flat_face() {
    let bump = Segment::Cubic {
        start: xz(20.0, 0.0),
        c1: xz(40.0 / 3.0, 0.0),
        c2: xz(20.0 / 3.0, 1.5),
        end: xz(0.0, 0.0),
    };
    let flat = Segment::line(xz(20.0, 0.0), xz(0.0, 0.0));
    let one = filled(vec![bump], vec![flat], 0.5625);
    one.unwrap_or_else(|e| panic!("{e:?}"));
    if let Err(e) = filled(spans(1.5), spans(0.0), 0.0) {
        eprintln!("SPANS {e:?}");
        assert_eq!(e.kind(), ErrorKind::Unsupported, "{e:?}");
    }
}

/// The side of 64 cubic spans along y = 0 from x = 20 back to 0, its knots even and its 67
/// control points evenly along x, SolidCraft's point 30 from x = 0 raised by `z`: each span's
/// own control points are the spline's blossom at its two knots.
fn spans(z: f64) -> Vec<Segment> {
    let count = 67;
    let knot = |i: usize| (i.clamp(3, count) - 3) as f64 / 64.0;
    let control = |i: usize| {
        let from_zero = count - 1 - i;
        let x = 20.0 * from_zero as f64 / (count - 1) as f64;
        [x, if from_zero == 30 { z } else { 0.0 }]
    };
    // The blossom at `t` on the span whose first knot is `knot(k)`, by de Boor.
    let blossom = |k: usize, t: [f64; 3]| {
        let mut d: Vec<[f64; 2]> = (k - 3..=k).map(control).collect();
        for (r, t) in (1..=3).zip(t) {
            for j in (r..=3).rev() {
                let i = k - 3 + j;
                let (lo, hi) = (knot(i), knot(i + 4 - r));
                let a = (t - lo) / (hi - lo);
                for c in 0..2 {
                    d[j][c] = d[j - 1][c] * (1.0 - a) + d[j][c] * a;
                }
            }
        }
        xz(d[3][0], d[3][1])
    };
    (3..count)
        .map(|k| {
            let (a, b) = (knot(k), knot(k + 1));
            Segment::Cubic {
                start: blossom(k, [a, a, a]),
                c1: blossom(k, [a, a, b]),
                c2: blossom(k, [a, b, b]),
                end: blossom(k, [b, b, b]),
            }
        })
        .collect()
}

/// The rim whose side on y = 0 is `bulging` and on y = 10 `flat` (each one curve's spans),
/// filled, `middle` the height of the bulging side at x = 10. A fill is never a plane, and the
/// filled body is Full-clean.
fn filled(
    bulging: Vec<Segment>,
    flat: Vec<Segment>,
    middle: f64,
) -> Result<(), FeatureError<FillCause>> {
    let doc = Document::default();
    let joins: Vec<bool> = (0..bulging.len() + 3)
        .map(|i| i > 2 && i < bulging.len() + 2)
        .collect();
    let side = |y: f64, top: Vec<Segment>| {
        let mut segs = vec![
            Segment::line(xz(0.0, -5.0), xz(20.0, -5.0)),
            Segment::line(xz(20.0, -5.0), xz(20.0, 0.0)),
        ];
        segs.extend(top);
        segs.push(Segment::line(xz(0.0, 0.0), xz(0.0, -5.0)));
        section(y, segs).with_joins(joins.clone())
    };
    let sections = [side(0.0, bulging), side(10.0, flat)];
    let solid = loft(&sections, &Loft::new(), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let near = |p: Point3| Extent3d::from_corners(p, p).unwrap();
    let top: Vec<_> = solid
        .faces_meeting(near(Point3::new(10.0, 5.0, 0.5 * middle)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(top.len(), 1, "{top:?}");
    let open = scx_local::remove_faces(&solid, &top, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body;
    // Picks on the rim: the bump's middle and the other three sides'.
    let rim = [
        Point3::new(10.0, 0.0, middle),
        Point3::new(20.0, 5.0, 0.0),
        Point3::new(10.0, 10.0, 0.0),
        Point3::new(0.0, 5.0, 0.0),
    ];
    let patched = patch_edges(
        &open,
        &rim,
        &PatchSpec::default(),
        &mut PlainCx::new().cx(&doc),
    )?;
    assert_ne!(
        patched.hole.fill,
        Fill::Plane,
        "a plane would miss the bulge"
    );
    let body: &Brep = patched.body.solid().unwrap().body.body();
    let report = scx_check::check(body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(report.list.is_empty(), "{report:?}");
    Ok(())
}
