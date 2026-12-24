// Written for solidcorex. Apache-2.0.
//! Which piece of a surface a use is read on (row PF7701): past the end of a conic wall's
//! range, at a line the pcurve only ends at, and on a piece one unit in the last place wide.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_2;
use std::sync::Arc;

use scx_curve::{Curve, Curve2, Ellipse, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Definition, DraftWall, Procedural, Surface};

use super::{NetUse, reach};
use crate::along::Ask;
use crate::form::Form;

/// `2^-32`.
const HAIR: f64 = 1.0 / 4_294_967_296.0;

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn line(from: [f64; 2], along: [f64; 2]) -> Curve2 {
    let [x, y] = from;
    let [dx, dy] = along;
    Curve2::Line(Line2::new(Point2::new(x, y), Vec2::new(dx, dy)).unwrap())
}

/// The wall of slope 0.1 on the ellipse of semi-axes 4 and 2.5, from its `x` axis to the
/// angle `to`.
fn oval(to: f64) -> Surface {
    let g = Ellipse::new(
        Frame::WORLD,
        Length::from_mm(4.0),
        Length::from_mm(2.5),
        Sense::Forward,
    )
    .unwrap();
    let w = DraftWall::new(
        &Curve::Ellipse(g),
        ext(0.0, to),
        Vec3::new(0.0, 0.0, 1.0),
        0.1,
        ext(0.0, 1.0),
        Length::from_mm(1e-6),
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(w).unwrap()))
}

/// The end of the wall's range.
fn end(s: &Surface) -> f64 {
    let Surface::Procedural(p) = s else {
        panic!("not a procedural surface");
    };
    let Definition::DraftWall(w) = p.definition() else {
        panic!("not a drafted wall");
    };
    w.range().max()
}

/// The `x` of the wall's own `S_uu` at `(u, v)`, on `side` of a line.
fn bend_x(s: &Surface, u: f64, v: f64, side: Approach) -> f64 {
    let Surface::Procedural(p) = s else {
        panic!("not a procedural surface");
    };
    let jet = p.jet::<2>(Point2::new(u, v), [side, Approach::Above]);
    jet.get(2, 0).unwrap().x
}

fn holds(r: Ivl, x: f64) -> bool {
    let slack = 1e-9 * x.abs().max(1.0);
    r.lo - slack <= x && x <= r.hi + slack
}

/// An ellipse's wall that ends at a quarter turn, or a hair short of one, is the next
/// quarter's a hair past it: the angle's second rate changes sign there, and the use reads the
/// `S_uu` the wall has at the pcurve's point, at a parameter and along a piece.
#[test]
fn a_use_past_the_last_quarter_reads_the_next_ones_formula() {
    let u = 0.25 + HAIR;
    for (to, short) in [
        (FRAC_PI_2, 0.0..=0.0),
        (FRAC_PI_2 * (1.0 - 4.0 * HAIR), 0.5 * HAIR..=2.0 * HAIR),
    ] {
        let s = oval(to);
        assert!(short.contains(&(0.25 - end(&s))), "{}", end(&s));
        let (here, before) = (
            bend_x(&s, u, 0.0, Approach::Above),
            bend_x(&s, 0.25, 0.0, Approach::Below),
        );
        assert!(here * before < 0.0 && (here - before).abs() > 1.0);
        let p = line([u, 0.0], [0.0, 1.0]);
        for sense in [Sense::Forward, Sense::Reversed] {
            let net = Form::of(&s).unwrap();
            let using = NetUse::new(net, &p, ext(0.0, 1.0), sense, 1.0);
            let [suu, _, _] = using.read_at(0.0).unwrap().second.unwrap();
            assert!(holds(suu.x, here) && !holds(suu.x, before), "{suu:?}");
            let along = using.read_over(0.0, HAIR, Ask::Bend).unwrap();
            let r = along.second.unwrap()[0].x.range();
            assert!(holds(r, here) && !holds(r, before), "{r:?}");
        }
    }
}

/// A pcurve along the rim that ends at the quarter turn is read on its own quarter up to the
/// end, whatever its models' boxes spill; one that runs on past it keeps both formulas over a
/// piece across the line.
#[test]
fn a_rim_that_ends_at_a_quarter_keeps_its_formula_and_one_past_it_reads_both() {
    let s = oval(FRAC_PI_2);
    let (below, above) = (
        bend_x(&s, 0.25, 0.0, Approach::Below),
        bend_x(&s, 0.25, 0.0, Approach::Above),
    );
    let p = line([0.0, 0.0], [1.0, 0.0]);
    let within = NetUse::new(
        Form::of(&s).unwrap(),
        &p,
        ext(0.0, 0.25),
        Sense::Forward,
        1.0,
    );
    let [suu, _, _] = within.read_at(0.25).unwrap().second.unwrap();
    assert!(holds(suu.x, below) && !holds(suu.x, above), "{suu:?}");
    let last = within.read_over(0.25 - HAIR, 0.25, Ask::Bend).unwrap();
    let r = last.second.unwrap()[0].x.range();
    assert!(holds(r, below) && r.hi - r.lo < 1e-4, "{r:?} for {below}");

    let past = NetUse::new(
        Form::of(&s).unwrap(),
        &p,
        ext(0.0, 0.25 + HAIR),
        Sense::Forward,
        1.0,
    );
    let last = past.read_over(0.25 - HAIR, 0.25 + HAIR, Ask::Bend).unwrap();
    let r = last.second.unwrap()[0].x.range();
    assert!(holds(r, below) && holds(r, above), "{r:?}");
}

/// A range between two knots one unit in the last place apart lies in the piece between them,
/// though its middle rounds onto the upper knot: on either side the face lies, and for a part
/// past a line of the other axis. A single coordinate on a knot takes the face's side.
#[test]
fn a_range_on_a_piece_one_unit_wide_is_in_that_piece() {
    let (k1, k2) = (1.0 + f64::EPSILON, 1.0 + 2.0 * f64::EPSILON);
    assert_eq!(0.5 * (k1 + k2), k2);
    let ku = KnotVector::new(1, vec![0.0, 0.0, k1, k2, 3.0, 3.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let rows = [0.0, 1.0, 1.0, 2.0];
    let pts: Vec<[f64; 3]> = (rows.iter().zip([0.0, 0.0, 1.0, 1.0]))
        .flat_map(|(&x, z)| [[x, 0.0, z], [x, 1.0, z]])
        .collect();
    let s = Surface::Nurbs(Arc::new(
        NurbsSurface::new(ku, kv, Net::new(4, 2, pts).unwrap(), None).unwrap(),
    ));
    let p = line([k1, 0.0], [0.0, 1.0]);
    let thin = Ivl::new(k1, k2);
    let v = Ivl::new(0.25, 0.5);
    for (sense, on) in [(Sense::Forward, 1), (Sense::Reversed, 2)] {
        let using = NetUse::new(Form::of(&s).unwrap(), &p, ext(0.0, 1.0), sense, 1.0);
        assert_eq!(using.cell([thin, v]), Some([2, 1]));
        assert_eq!(using.part_cell([thin, v], [None, None]), Some([2, 1]));
        assert_eq!(using.cell([Ivl::from(k1), v]), Some([on, 1]));
    }
}

/// What a pcurve is proved to reach: a line's exact ends, a NURBS curve's control points (a
/// rational one's as stored), and nothing over a stretch past its own domain.
#[test]
fn the_reach_of_a_pcurve_is_its_own() {
    let exact = reach(&line([0.0, 0.5], [0.25, 0.0]), ext(0.0, 1.0));
    assert_eq!(exact, [Ivl::new(0.0, 0.25), Ivl::from(0.5)]);

    let bow = |w: Option<Vec<f64>>| {
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![[0.0, 0.0], [0.125, 0.3], [0.25, 0.1]];
        Curve2::Nurbs(Arc::new(NurbsCurve::new(k, pts, w).unwrap()))
    };
    for w in [None, Some(vec![1.0, 0.7, 1.0])] {
        let [u, v] = reach(&bow(w), ext(0.0, 1.0));
        assert_eq!(u, Ivl::new(0.0, 0.25));
        assert!(
            v.lo == 0.0 && v.hi >= 0.3 && v.hi <= 0.3_f64.next_up(),
            "{v:?}"
        );
    }
    assert_eq!(reach(&bow(None), ext(0.0, 1.5)), [Ivl::whole(); 2]);
}
