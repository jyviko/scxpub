// Written for solidcorex. Apache-2.0.
//! An imported face whose exact pcurve maps onto an edge curve standing off its surface
//! records that gap as the use's bound, so the volume closes the faces onto the edge: a tee of
//! two cylinders with a round between them (`tests/data/fillet_curved_curved.step`),
//! read, and read then nicked and healed, has one volume within the errors both state.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, UseGeom, UvSide};
use scx_make::cylinder;
use scx_mass::{Estimate, RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_p21::parse;
use scx_step::{ReadOptions, import};
use scx_surface::Surface;

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn read() -> Brep {
    let text = include_str!("data/fillet_curved_curved.step");
    let ex = parse(text).unwrap().exchange;
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let imp = run(|cx| import(&ex, &opts, cx)).unwrap();
    imp.built.into_iter().next().unwrap().body
}

fn volume_of(b: &Brep) -> Estimate {
    let mut s = Scratch::default();
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut s,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// The largest distance from a use's pcurve image to its edge's curve, over dense samples.
fn gap_seen(
    surface: &Surface,
    pc: &scx_curve::Curve2,
    curve: &scx_curve::Curve,
    from: f64,
    to: f64,
) -> f64 {
    (0..=997)
        .map(|k| {
            let t = from + (to - from) * f64::from(k) / 997.0;
            surface.point(pc.point(t)).distance(curve.point(t))
        })
        .fold(0.0, f64::max)
}

/// Every use of the read tee whose pcurve runs off its edge's curve past rounding records a
/// bound that covers what dense samples see.
#[test]
fn an_exact_pcurve_off_its_edge_records_its_gap() {
    let body = read();
    let fine = Document::default().resolution().zone().mm() / 1024.0;
    let mut off = 0;
    for f in body.faces() {
        for u in f.loops().flat_map(|l| l.uses()) {
            let (EdgeShape::Curve { curve, interval }, UseGeom::Pcurve { curve: pc, .. }) =
                (u.edge().shape(), u.geom())
            else {
                continue;
            };
            let seen = gap_seen(f.surface(), pc, curve, interval.min(), interval.max());
            if seen <= fine {
                continue;
            }
            off += 1;
            let bound = u.bound().map(|r| r.acc.length().mm());
            assert!(
                bound.is_some_and(|b| b >= seen),
                "face {:?} edge {:?}: {seen:e} off, bound {bound:?}",
                f.id(),
                u.edge().id()
            );
        }
    }
    assert!(
        off > 0,
        "no use runs off its edge: the case no longer reads such a pcurve"
    );
}

/// The read tee nicked on a cylinder wall and healed: the same faces, surfaces and edges, so
/// one volume, within the errors both bodies state.
#[test]
fn the_tee_s_volume_holds_through_a_nick_healed() {
    let body = read();
    let before = volume_of(&body);
    let wall = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .find_map(|f| {
            // the face's own point: its pcurves' uv mean, where that lies inside it
            let uv: Vec<Point2> = f
                .loops()
                .flat_map(|l| l.uses())
                .filter_map(|u| match u.geom() {
                    UseGeom::Pcurve { curve, interval } => Some((curve, *interval)),
                    UseGeom::Point(_) => None,
                })
                .flat_map(|(c, i)| {
                    (0..8).map(move |k| {
                        c.point(i.min() + (i.max() - i.min()) * (f64::from(k) + 0.5) / 8.0)
                    })
                })
                .collect();
            let n = uv.len() as f64;
            let mid = Point2::new(
                uv.iter().map(|q| q.x).sum::<f64>() / n,
                uv.iter().map(|q| q.y).sum::<f64>() / n,
            );
            let p = f.surface().point(mid);
            let foot = scx_bodyq::face_uv(&body, f.id(), p, &mut Budget::unlimited(), &Stop::new())
                .ok()?;
            (foot.side == Some(UvSide::Inside)).then(|| {
                let normal = f
                    .surface()
                    .normal(mid, [Approach::Above; 2])
                    .unwrap()
                    .as_vec();
                (p, normal)
            })
        })
        .unwrap();
    let (p, n) = wall;
    let side = if n.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    let side = (side - n * side.dot(n)) * (1.0 / (side - n * side.dot(n)).length());
    let frame = Frame::new(Point3::ORIGIN + (p.to_vec() + n * 0.5), -n, side).unwrap();
    let nick = run(|cx| cylinder(&frame, Length::from_mm(0.3), Length::from_mm(1.0), cx))
        .unwrap()
        .body;
    let cut = run(|cx| boolean(&body, &nick, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let had: Vec<Surface> = body.faces().map(|f| f.surface().clone()).collect();
    let new: Vec<_> = cut
        .faces()
        .filter(|f| !had.contains(f.surface()))
        .map(|f| f.id())
        .collect();
    assert!(!new.is_empty());
    let healed = run(|cx| scx_local::delete_faces(&cut, &new, cx))
        .unwrap()
        .body;
    let after = volume_of(&healed);
    assert!(
        (after.value - before.value).abs() <= before.error + after.error,
        "read {} ({:e}), healed {} ({:e})",
        before.value,
        before.error,
        after.value,
        after.error
    );
}
