// Written for solidcorex. Apache-2.0.
//! The normals an edge comes in to at a pole, against planes and closed forms.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use super::{End, end, normal};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_stitch::{Want, stitch};
use scx_surface::{Cone, Surface};

type P = [f64; 3];

/// The sheet of the bilinear net `[[S(0, 0), S(0, 1)], [S(1, 0), S(1, 1)]]`.
fn sheet(points: [P; 4]) -> Brep {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(2, 2, points.to_vec()).unwrap();
    let net = NurbsSurface::new(k(), k(), net, None).unwrap();
    let doc = Document::default();
    scx_make::nurbs_sheet(net, None, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The floor `z = 0` over `y <= 0` and a wall that rises from the x axis by `turn`, with a pole at
/// the origin whose other stored point is `off`; and the edge between them.
fn wedge(turn: f64, off: P) -> (Brep, EdgeId) {
    let floor = sheet([
        [0.0, -10.0, 0.0],
        [0.0, 0.0, 0.0],
        [10.0, -10.0, 0.0],
        [10.0, 0.0, 0.0],
    ]);
    let up = [0.0, 10.0 * fmath::cos(turn), 10.0 * fmath::sin(turn)];
    let wall = sheet([[0.0; 3], [10.0, 0.0, 0.0], off, up]);
    let doc = Document::default();
    let body = stitch(&[&floor, &wall], Want::Sheets, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body;
    let e = body.edges().find(|e| e.uses().len() == 2).unwrap().id();
    (body, e)
}

/// The end of the edge at the origin.
fn at_the_pole(body: &Brep, e: EdgeId, within: f64) -> End {
    let edge = body.edge(e).unwrap();
    let [t0, t1] = crate::chain::curve_of(body, e).unwrap().1;
    let first = edge.start().point().to_vec().length() < 1e-9;
    let t = if first { t0 } else { t1 };
    let tol = Document::default().resolution().approx().mm();
    end(
        body,
        e,
        t,
        (tol, within),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// A wall that stands off its floor by 2 degrees all along the edge does so at a pole too, stored
/// as one point or as two a rounding apart in any direction, those among them that give the pole
/// the floor's own normal; and one that lies on along the floor's plane is tangent there.
#[test]
fn a_rounding_at_a_pole_does_not_turn_its_faces() {
    let two = 2.0_f64.to_radians();
    let ulp = 10.0_f64.next_up() - 10.0;
    let offs = [
        [0.0; 3],
        [0.0, ulp, 0.0],
        [0.0, -ulp, 0.0],
        [0.0, 0.0, ulp],
        [ulp, 0.0, 0.0],
        [0.0, 1e-9, 0.0],
    ];
    for off in offs {
        let (body, e) = wedge(two, off);
        let got = at_the_pole(&body, e, 5e-6);
        assert_eq!((got.tangent, got.held), (false, true), "{off:?}");
        // the sine itself, from either side
        let sine = fmath::sin(two);
        for (within, tangent) in [(sine - 1e-6, false), (sine + 1e-6, true)] {
            let got = at_the_pole(&body, e, within);
            assert_eq!((got.tangent, got.held), (tangent, true), "{off:?} {within}");
        }
        let (body, e) = wedge(0.0, off);
        let got = at_the_pole(&body, e, 5e-6);
        assert_eq!((got.tangent, got.held), (true, true), "{off:?}");
    }
}

/// An edge that comes in to a cone's apex along a generator has the generator's normal there, on
/// a cone that opens up or down.
#[test]
fn an_edge_at_a_cones_apex_has_its_generators_normal() {
    for half in [0.3, -0.3] {
        let r = Length::from_mm(2.0);
        let cone = Surface::Cone(Cone::new(Frame::WORLD, r, half, Sense::Forward).unwrap());
        let pole = cone.pole_lines()[0].unwrap();
        for u in [0.0, 0.2, 0.7] {
            let on = cone.normal(Point2::new(u, 0.0), [Approach::Above; 2]);
            let want: Vec3 = on.unwrap().as_vec();
            let p: Point3 = pole.point;
            let at = (Point2::new(u, pole.v), [0.0, 1.0]);
            let (n, error) = normal(&cone, at, (p, 5e-6), None).unwrap();
            assert!(
                (n - want).length() < 1e-14 + error,
                "{half} {u}: {n:?} {want:?}"
            );
            assert!(error < 1e-12, "{error}");
        }
    }
}
