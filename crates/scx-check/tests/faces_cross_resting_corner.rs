// Written for solidcorex. Apache-2.0.
//! Row `PF6737`: two ruled panels, mirror images in `z = 0`, that share a rim which comes to rest at
//! its end and the ruling there. The rim is `R(t) = (12 t^2, 4 t^4, 0)`, and the panels are
//! `(1 - s) R(t) + s (-10, 0, +-5 t)`, so `z = +-5 s t`: they meet where `s t = 0`, on the two
//! shared edges, and nowhere else. The answer is the same wherever the sheet lies, and so is the
//! work, about: it was swept along the joint box by box, and where the sweep ended was rounding's.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, FaceRecord, Given, RegionId, ShellRecord,
    VertexRecord,
};
use scx_check::{Undecided, Why, faces_cross};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

/// `R` as a quartic, and the other rim's `(-10, 0, 5 t)` with its `z` times `side`.
const RIM: [[f64; 3]; 5] = [
    [0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0],
    [2.0, 0.0, 0.0],
    [6.0, 0.0, 0.0],
    [12.0, 4.0, 0.0],
];

fn far_rim(side: f64) -> [[f64; 3]; 5] {
    [0.0, 1.25, 2.5, 3.75, 5.0].map(|z| [-10.0, 0.0, side * z])
}

/// The sheet of the two panels, its control points mapped by `a`.
fn sheet(a: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let put = |p: [f64; 3]| a.apply(Point3::from(p)).to_array();
    let unit = || Extent1d::new(0.0, 1.0).unwrap();
    let quartic = || KnotVector::new(4, [[0.0; 5], [1.0; 5]].concat()).unwrap();
    let curve = |points: [[f64; 3]; 5]| {
        let points = points.map(put).to_vec();
        Curve::Nurbs(Arc::new(NurbsCurve::new(quartic(), points, None).unwrap()))
    };
    let line = |p: [f64; 3], q: [f64; 3]| {
        let (p, q) = (Point3::from(put(p)), Point3::from(put(q)));
        Curve::Line(Line::new(p, q - p).unwrap())
    };
    let [rest, .., tip] = RIM;
    let [r0, r1, q0] = [rest, tip, far_rim(1.0)[0]]
        .map(|p| d.add_vertex(VertexRecord::new(put(p).into())).unwrap());
    let edge = |d: &mut Draft, curve: Curve, ends| {
        let interval = unit();
        let geom = EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends);
        d.add_edge(geom).unwrap()
    };
    let rim = edge(&mut d, curve(RIM), [r0, r1]);
    let ruling = edge(&mut d, line(rest, far_rim(1.0)[0]), [r0, q0]);
    for side in [1.0, -1.0] {
        let far = far_rim(side);
        let q1 = d.add_vertex(VertexRecord::new(put(far[4]).into())).unwrap();
        let end = edge(&mut d, line(tip, far[4]), [r1, q1]);
        let other = edge(&mut d, curve(far), [q0, q1]);
        // The panel above from the shared rim to its own, the mirror image the other way, so
        // that both loops run counter-clockwise and the shared edges once each way.
        let up = side > 0.0;
        let points = RIM.iter().zip(&far).flat_map(|(&r, &q)| {
            let (r, q) = (put(r), put(q));
            if up { [r, q] } else { [q, r] }
        });
        let net = Net::new(5, 2, points.collect()).unwrap();
        let linear = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let surface = NurbsSurface::new(quartic(), linear, net, None).unwrap();
        let surface = Surface::Nurbs(Arc::new(surface));
        // Each edge's sense in the loop, and its line in the chart: where from, and which way.
        let uses = if up {
            [
                (rim, Sense::Forward, [0.0, 0.0], [1.0, 0.0]),
                (end, Sense::Forward, [1.0, 0.0], [0.0, 1.0]),
                (other, Sense::Reversed, [0.0, 1.0], [1.0, 0.0]),
                (ruling, Sense::Reversed, [0.0, 0.0], [0.0, 1.0]),
            ]
        } else {
            [
                (other, Sense::Forward, [0.0, 0.0], [1.0, 0.0]),
                (end, Sense::Reversed, [1.0, 1.0], [0.0, -1.0]),
                (rim, Sense::Reversed, [0.0, 1.0], [1.0, 0.0]),
                (ruling, Sense::Forward, [0.0, 1.0], [0.0, -1.0]),
            ]
        };
        let given: Vec<Given> = uses
            .iter()
            .map(|&(edge, sense, [u, v], [du, dv])| Given {
                edge,
                sense,
                pcurve: Curve2::Line(Line2::new(Point2::new(u, v), Vec2::new(du, dv)).unwrap()),
                interval: unit(),
                bound: None,
            })
            .collect();
        let round = uses.iter().map(|u| (u.0, u.1)).collect();
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        let (loops, _) = d
            .fitted_loops(
                &surface,
                &[round],
                &given,
                &doc,
                Proofs::Prove,
                budget,
                &stop,
            )
            .unwrap();
        d.add_face(FaceRecord::new(surface, [shell, shell], loops))
            .unwrap();
    }
    d.finish(&doc).unwrap().0
}

#[test]
fn panels_resting_at_a_shared_corner_are_searched_in_bounded_work_wherever_they_lie() {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    for (name, a) in [
        ("in place", Affine::IDENTITY),
        ("turned", turn),
        (
            "scaled",
            Affine::uniform_scaling(Point3::ORIGIN, 25.4).unwrap(),
        ),
        (
            "moved",
            Affine::translation(Vec3::new(900.0, -4000.0, 70.0)),
        ),
        (
            "mirrored",
            Affine::reflection(Point3::ORIGIN, Vec3::new(1.0, 1.0, 0.5)).unwrap(),
        ),
    ] {
        let b = sheet(&a);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let doc = Document::with_resolution(b.resolution());
            let settings = Settings::new().with_proofs(proofs).with_budget(WORK);
            let (mut scratch, stop) = (Scratch::default(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let f = faces_cross(&b, &mut cx).unwrap();
            assert!(f.list.is_empty(), "{name} {proofs:?}: {:?}", f.list);
            let spent = |u: &Undecided| format!("{u:?}").contains(&format!("{:?}", Why::Exhausted));
            assert!(
                !f.undecided.iter().any(spent),
                "{name} {proofs:?}: {:?}",
                f.undecided
            );
        }
    }
}

/// Units of work: a few times what the search takes, and far under the sweep's.
const WORK: u64 = 2_000_000;
