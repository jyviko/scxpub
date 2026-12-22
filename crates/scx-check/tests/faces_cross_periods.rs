// Written for solidcorex. Apache-2.0.
//! A wall on a net closed round, its loop drawn in the net's domain or a whole turn past it
//! (row PF6160). The net is a square tube of side 2 about z, from `DIP` below the floor `z = 0`
//! up to 2; the wall is part of its side `x = 1`, `y` from -0.5 to 0.5, and stands across the
//! floor.
//!
//! **Truth.** The wall's lower edge is recorded `REC` wide and lies `off` below the tube's rim.
//! The wall meets the floor along `x = 1`, `z = 0`, `DIP + off` above that edge and half a
//! millimetre from its sides, well inside the floor: they cross as deep as `DIP + off`, where
//! that is past the allowance (the record), and not where it is within it. The turn the loop is
//! drawn on changes nothing.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_check::{Finding, Findings, faces_cross};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};

const DIP: f64 = 2.4e-3;
const REC: f64 = 5e-3;

fn recorded() -> Option<Arc<Recorded>> {
    Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(REC)).unwrap(),
        basis: Basis::Measured,
    }))
}

fn vertex(d: &mut Draft, x: f64, y: f64, z: f64) -> VertexId {
    d.add_vertex(VertexRecord::new(Point3::new(x, y, z)))
        .unwrap()
}

fn line(d: &mut Draft, a: VertexId, b: VertexId) -> EdgeId {
    let (p, q) = (d.vertex(a).unwrap().point(), d.vertex(b).unwrap().point());
    let shape = EdgeShape::Curve {
        curve: Curve::Line(Line::new(p, q - p).unwrap()),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
    };
    d.add_edge(EdgeGeom::new(shape, [a, b])).unwrap()
}

/// The floor and the wall, `off` as above, the wall's loop `turn` whole turns from the domain.
fn floor_and_wall(off: f64, turn: f64) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let [under, round] = [0; 2].map(|_| d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap());
    let floor = [(-3.0, -3.0), (3.0, -3.0), (3.0, 3.0), (-3.0, 3.0)]
        .map(|(x, y)| vertex(&mut d, x, y, 0.0));
    let uses = (0..4)
        .map(|i| (line(&mut d, floor[i], floor[(i + 1) % 4]), Sense::Forward))
        .collect();
    let plane = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let plane = Surface::Plane(Plane::new(plane));
    let loops = d.exact_loops(&plane, &[uses], &doc).unwrap();
    d.add_face(FaceRecord::new(plane, [under, under], loops))
        .unwrap();

    // u up the tube over [0, 1], v round it, one side a unit.
    let ring = [
        (1.0, -1.0),
        (1.0, 1.0),
        (-1.0, 1.0),
        (-1.0, -1.0),
        (1.0, -1.0),
    ];
    let points = [-DIP, 2.0]
        .iter()
        .flat_map(|&z| ring.map(|(x, y)| [x, y, z]))
        .collect();
    let tube = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap(),
        Net::new(2, 5, points).unwrap(),
        None,
    )
    .unwrap()
    .with_period(ParamAxis::V)
    .unwrap();
    let (low, v0, v1) = (-DIP - off, 0.25 + 4.0 * turn, 0.75 + 4.0 * turn);
    // Counter-clockwise in uv: each corner's uv and point.
    let corners = [
        ((0.0, v0), (-0.5, low)),
        ((1.0, v0), (-0.5, 2.0)),
        ((1.0, v1), (0.5, 2.0)),
        ((0.0, v1), (0.5, low)),
    ];
    let at = corners.map(|(_, (y, z))| vertex(&mut d, 1.0, y, z));
    let uses = (0..4)
        .map(|i| {
            let j = (i + 1) % 4;
            let edge = line(&mut d, at[i], at[j]);
            d.edge_mut(edge).unwrap().accuracy = recorded();
            let ((u, v), (u1, v1)) = (corners[i].0, corners[j].0);
            let curve = Line2::new(Point2::new(u, v), Vec2::new(u1 - u, v1 - v)).unwrap();
            let geom = UseGeom::Pcurve {
                curve: Curve2::Line(curve),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            let mut u = EdgeUse::new(edge, Sense::Forward, geom);
            u.bound = recorded();
            u
        })
        .collect();
    let tube = Surface::Nurbs(Arc::new(tube));
    d.add_face(FaceRecord::new(
        tube,
        [round, round],
        vec![LoopRecord::new(uses)],
    ))
    .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

fn found(b: &Brep) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    faces_cross(b, &mut cx).unwrap()
}

/// The net dips below the floor within the allowance of its rim, so its edge decides. Drawn a
/// turn past the domain (or before it), the edge's pcurve was not looked for beside the rim and
/// the crossing was called clean.
#[test]
fn a_wall_through_a_floor_is_found_on_every_turn() {
    let off = 4.9e-3;
    for turn in [0.0, 1.0, -1.0, 3.0] {
        let f = found(&floor_and_wall(off, turn));
        let [Finding::FacesCross { witness, depth, .. }] = &f.list[..] else {
            panic!("{turn}: {:?} {:?}", f.list, f.undecided);
        };
        assert!(
            depth.lower() > REC && depth.lower() <= (DIP + off) * (1.0 + 1e-6),
            "{turn}: {depth:?}"
        );
        assert!(
            (witness.x - 1.0).abs() < 1e-5 && witness.z.abs() < 1e-5,
            "{turn}: {witness:?}"
        );
    }
}

#[test]
fn a_wall_ending_within_its_record_of_a_floor_is_clean_on_every_turn() {
    for turn in [0.0, 1.0, -1.0, 3.0] {
        let f = found(&floor_and_wall(0.0, turn));
        assert!(f.is_clean(), "{turn}: {:?} {:?}", f.list, f.undecided);
    }
}
