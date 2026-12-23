// Written for solidcorex. Apache-2.0.
//! Row PF6811 (Brett, D108): two picked edges of a bent sheet that end at the crease between their
//! faces each move the distance asked. An edge at an angle `a` to the crease carries it on by
//! `d / sin a`; the crease is shared to the shorter length and the rest is a free edge of the longer
//! face. Every truth is in closed form; [`stepped`] checks the corner itself.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanRefusal};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, EdgeId};
use scx_check::Class;
use scx_local::{Continuation, ExtendRefusal, LocalError, LocalRefusal, Measure, extend_sheet};
use scx_make::{Bound, face, sheet};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Cylinder, Surface};

use crate::common::{doc, edge_through, mm, one_area, plain, rel, stepped, total_area, with_cx};

/// A wall over the line from `p` to `q` in z = 0, `up[0]` high at `p` and `up[1]` at `q`.
type Wall = ([f64; 2], [f64; 2], [f64; 2]);

fn stitched(parts: &[Brep]) -> Brep {
    let parts: Vec<&Brep> = parts.iter().collect();
    with_cx(|cx| scx_stitch::stitch(&parts, scx_stitch::Want::Sheets, cx).unwrap())
        .done
        .body
}

fn outline(pts: &[[f64; 2]]) -> Vec<Segment> {
    let at = |i: usize| Point2::new(pts[i % pts.len()][0], pts[i % pts.len()][1]);
    (0..pts.len())
        .map(|i| Segment::line(at(i), at(i + 1)))
        .collect()
}

fn walls(of: &[Wall]) -> Brep {
    let each: Vec<Brep> = of
        .iter()
        .map(|&(p, q, up)| {
            let along = Vec3::new(q[0] - p[0], q[1] - p[1], 0.0);
            let long = along.length();
            let frame = Frame::new(
                Point3::new(p[0], p[1], 0.0),
                along.cross(Vec3::new(0.0, 0.0, 1.0)),
                along,
            )
            .unwrap();
            let pts = [[0.0, 0.0], [long, 0.0], [long, up[1]], [0.0, up[0]]];
            let r = Region::new(outline(&pts), vec![], doc().resolution()).unwrap();
            sheet(&[r], &frame, &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body
        })
        .collect();
    let out = stitched(&each);
    assert_eq!(out.faces().count(), of.len());
    out
}

/// The top edge of each wall.
fn tops(b: &Brep, of: &[Wall]) -> Vec<EdgeId> {
    of.iter()
        .map(|&(p, q, up)| {
            let mid = |a: f64, b: f64| 0.5 * (a + b);
            edge_through(b, [mid(p[0], q[0]), mid(p[1], q[1]), mid(up[0], up[1])])
        })
        .collect()
}

fn grown(b: &Brep, edges: &[EdgeId], d: f64) -> Brep {
    with_cx(|cx| {
        extend_sheet(
            b,
            edges,
            mm(d),
            Continuation::Natural,
            Measure::AllAlong,
            cx,
        )
    })
    .unwrap_or_else(|e| panic!("{e}"))
    .body
}

fn counts(b: &Brep) -> (usize, usize) {
    (b.edges().count(), b.vertices().count())
}

/// How far a wall's top, moved `d`, rises: `d` by the secant of its slope.
fn rise((p, q, up): Wall, d: f64) -> f64 {
    let run = (q[0] - p[0]) * (q[0] - p[0]) + (q[1] - p[1]) * (q[1] - p[1]);
    d * (1.0 + (up[1] - up[0]) * (up[1] - up[0]) / run).sqrt()
}

/// The case Brett was shown: one top at 30 degrees to the crease, the other square to it, both moved
/// 10. The crease grows 10 on both and 10 more on the slanted wall alone. Its area gains 20 · 20,
/// the level one's 20 · 10. The same for either order of the picks and of the walls, and for either
/// way round of each wall (which turns the crease's edge and the faces).
#[test]
fn a_top_at_30_degrees_to_the_crease_steps_beside_a_level_one() {
    let foot = 40.0 - 20.0 * 3f64.sqrt();
    let slant: Wall = ([0.0, 0.0], [0.0, 20.0], [40.0, foot]);
    let level: Wall = ([0.0, 0.0], [20.0, 0.0], [40.0, 40.0]);
    let turned = |(p, q, up): Wall| (q, p, [up[1], up[0]]);
    let want = 10.0 * (40.0 + foot) + 400.0 + 800.0 + 200.0;
    for of in [
        [slant, level],
        [level, slant],
        [turned(slant), level],
        [slant, turned(level)],
        [turned(level), turned(slant)],
    ] {
        let b = walls(&of);
        let picks = tops(&b, &of);
        for picks in [[picks[0], picks[1]], [picks[1], picks[0]]] {
            let out = grown(&b, &picks, 10.0);
            assert_eq!(counts(&out), (8, 7), "{of:?}");
            assert!(rel(total_area(&out), want) < 1e-9, "{of:?}");
            stepped(&out, [0.0, 0.0, 50.0], [0.0, 0.0, 60.0]);
        }
    }
}

/// A level top beside one whose slope carries the crease on by `f` times the tolerance (two zones)
/// more, moved 5. To the tolerance one vertex holds both ends (its reach and the edge's, a zone
/// each); past it the step is an edge longer than both. Either way both tops keep their distance,
/// no edge is as short as the tolerance and the sheet is Full clean at its own resolution. The same
/// 2^27 along x (review 1222qS), where 8 roundings of x are a hundredth of the tolerance and more, and
/// one vertex at 2^33 too. A step a hundredth over the tolerance is not built there: whether it runs into
/// another face is not decided that finely so far out (the Boolean's reach grows by x's rounding),
/// and it is refused naming the two vertices. Three times the tolerance it is built.
#[test]
fn a_step_shorter_than_the_tolerance_is_one_vertex() {
    let tol = doc().resolution().xsect().mm();
    for (f, steps) in [
        (0.0, false),
        (0.4, false),
        (0.99, false),
        (1.01, true),
        (3.0, true),
    ] {
        let sec: f64 = 1.0 + f * tol / 5.0;
        let slope = (sec * sec - 1.0).sqrt();
        let slant: Wall = ([0.0, 0.0], [0.0, 20.0], [8.0, 8.0 - 20.0 * slope]);
        let level: Wall = ([0.0, 0.0], [20.0, 0.0], [8.0, 8.0]);
        let along = |(p, q, up): Wall, x: f64| ([p[0] + x, p[1]], [q[0] + x, q[1]], up);
        let at = [0.0, 134_217_728.0, 8_589_934_592.0];
        for (of, x) in at
            .into_iter()
            .flat_map(|x| [([slant, level], x), ([level, slant], x)])
        {
            let of = of.map(|w| along(w, x));
            let b = walls(&of);
            if steps && x > 1e9 && f < 2.0 {
                let err = with_cx(|cx| {
                    let picks = tops(&b, &of);
                    let how = Continuation::Natural;
                    extend_sheet(&b, &picks, mm(5.0), how, Measure::AllAlong, cx)
                })
                .unwrap_err();
                assert!(
                    matches!(
                        err,
                        LocalError::Boolean(BooleanError::Refused(
                            BooleanRefusal::VerticesWithinCoincidence { .. }
                        ))
                    ),
                    "{err}"
                );
                continue;
            }
            let out = grown(&b, &tops(&b, &of), 5.0);
            let extra = usize::from(steps);
            assert_eq!(counts(&out), (7 + extra, 6 + extra), "{f} at {x}");
            let want = 520.0 - 200.0 * slope + 100.0 * (sec - 1.0);
            // a corner held by the vertex moves the slanted top's end by up to the tolerance
            assert!((total_area(&out) - want).abs() < 20.0 * tol, "{f}");
            let near = out
                .vertices()
                .map(scx_brep::Vertex::point)
                .filter(|p| (p.x - x).abs() < 1e-9 && p.y.abs() < 1e-9 && p.z > 1.0)
                .map(|p| p.z)
                .fold(f64::INFINITY, f64::min);
            assert!((near - 13.0).abs() < 1e-9, "{f}: the shorter end, {near}");
            for e in out.edges() {
                let [a, c] = e.ends().map(|v| out.vertex(v).unwrap().point());
                assert!(
                    a.distance(c) > tol,
                    "{f}: an edge shorter than the tolerance"
                );
            }
            assert_eq!(out.resolution(), b.resolution());
            let found = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full)).unwrap();
            assert!(
                found.is_clean() && found.class == Class::Sheet,
                "{f}: {:?}",
                found.list
            );
        }
    }
}

/// Three walls in a row: the middle one, falling 0.2 a unit, is the shorter beside the first (0.3)
/// and the longer beside the last (level). Each corner has its own step and no length runs down the
/// chain.
#[test]
fn a_middle_wall_is_the_shorter_at_one_end_and_the_longer_at_the_other() {
    let of: [Wall; 3] = [
        ([0.0, 0.0], [0.0, 20.0], [10.0, 4.0]),
        ([0.0, 0.0], [20.0, 0.0], [10.0, 6.0]),
        ([20.0, 0.0], [20.0, -20.0], [6.0, 6.0]),
    ];
    let b = walls(&of);
    let [r0, r1, r2] = of.map(|w| rise(w, 5.0));
    let out = grown(&b, &tops(&b, &of), 5.0);
    assert_eq!(counts(&out), (12, 10));
    let want = 140.0 + 160.0 + 120.0 + 20.0 * (r0 + r1 + r2);
    assert!(rel(total_area(&out), want) < 1e-9);
    stepped(&out, [0.0, 0.0, 10.0 + r1], [0.0, 0.0, 10.0 + r0]);
    stepped(&out, [20.0, 0.0, 6.0 + r2], [20.0, 0.0, 6.0 + r1]);
}

/// Four walls round a square, their tops from 10 to 16 to 18 to 14 and back: slopes 0.3, 0.1, 0.2
/// and 0.2, so three corners step and the last, between equal slopes, is one vertex. The same
/// sheet whichever wall is first.
#[test]
fn a_closed_ring_steps_at_each_corner_on_its_own() {
    let at = [[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]];
    let up = [10.0, 16.0, 18.0, 14.0];
    for first in 0..4 {
        let of: Vec<Wall> = (0..4)
            .map(|i| ((i + first) % 4, (i + first + 1) % 4))
            .map(|(i, j)| (at[i], at[j], [up[i], up[j]]))
            .collect();
        let b = walls(&of);
        assert_eq!(counts(&b), (12, 8));
        let out = grown(&b, &tops(&b, &of), 5.0);
        assert_eq!(counts(&out), (15, 11), "{first}");
        let r = [1.09f64, 1.01, 1.04, 1.04].map(|x| 5.0 * x.sqrt());
        let want = 20.0 * (up.iter().sum::<f64>() + r.iter().sum::<f64>());
        assert!(rel(total_area(&out), want) < 1e-9, "{first}");
        for (i, near, far) in [(0, r[2], r[0]), (1, r[1], r[0]), (2, r[1], r[2])] {
            let [x, y] = at[i];
            stepped(&out, [x, y, up[i] + near], [x, y, up[i] + far]);
        }
        let last = [0.0, 20.0, up[3] + r[3]];
        let top = out
            .vertices()
            .map(scx_brep::Vertex::point)
            .filter(|p| p.x.abs() < 1e-9 && (p.y - 20.0).abs() < 1e-9 && p.z > 1.0)
            .collect::<Vec<_>>();
        assert_eq!(top.len(), 1, "{first}: equal growths, one vertex");
        assert!((top[0].z - last[2]).abs() < 1e-9);
    }
}

/// A curved crease: a quarter disc of radius 10 in z = 0 and the quarter cylinder standing on its
/// rim, 15 high. The disc's side on y = 0 and the cylinder's ruling at (10, 0) meet at the rim's end
/// and both move 5. The ruling turns 5 / 10 of a radian; the side, moved to y = -5, meets the
/// rim's circle at 30 degrees, a little farther round. The rim is shared to 1/2 a radian and the
/// disc's alone from there. The cylinder is 15 (5π + 5); the disc gains what lies between y = -5 and
/// y = 0 inside the circle, (5 √75 + 100 π / 6) / 2.
#[test]
fn a_curved_crease_steps_along_its_own_curve() {
    let r = 10.0;
    let p = |x: f64, y: f64| Point2::new(x, y);
    let sector = vec![
        Segment::line(p(0.0, 0.0), p(r, 0.0)),
        Segment::arc(p(0.0, 0.0), p(r, 0.0), p(0.0, r), Sense::Forward),
        Segment::line(p(0.0, r), p(0.0, 0.0)),
    ];
    let region = Region::new(sector, vec![], doc().resolution()).unwrap();
    let floor = sheet(&[region], &plain(), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let cylinder = Surface::Cylinder(Cylinder::new(plain(), mm(r), Sense::Forward).unwrap());
    let round = 0.5 * PI * r;
    let rect = outline(&[[0.0, 0.0], [round, 0.0], [round, 15.0], [0.0, 15.0]]);
    let rect = Region::new(rect, vec![], doc().resolution()).unwrap();
    let wall = face(
        &cylinder,
        &Bound::Region(rect),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let b = stitched(&[floor, wall]);
    let was = counts(&b);
    let picks = [
        edge_through(&b, [5.0, 0.0, 0.0]),
        edge_through(&b, [10.0, 0.0, 7.0]),
    ];
    let out = grown(&b, &picks, 5.0);
    assert_eq!(counts(&out), (was.0 + 1, was.1 + 1));
    let disc = 25.0 * PI + 0.5 * (5.0 * 75f64.sqrt() + 100.0 * PI / 6.0);
    let areas: Vec<f64> = out.faces().map(|f| one_area(&out, f.id())).collect();
    for want in [disc, 15.0 * (5.0 * PI + 5.0)] {
        assert!(
            areas.iter().any(|&a| rel(a, want) < 1e-9),
            "no face of {want} in {areas:?}"
        );
    }
    let near = Point3::new(
        r * scx_num::fmath::cos(0.5),
        -r * scx_num::fmath::sin(0.5),
        0.0,
    );
    stepped(&out, [near.x, near.y, near.z], [75f64.sqrt(), -5.0, 0.0]);
}

/// The free stretch of the longer wall runs into a third face: a level lid over the crease that
/// shares no edge with either wall. The slanted wall's rest goes from 50 to 60 through a lid at 55: refused,
/// naming it. One at 61 is clear of both.
#[test]
fn a_step_that_runs_into_a_third_face_is_refused() {
    let slant: Wall = ([0.0, 0.0], [0.0, 20.0], [40.0, 40.0 - 20.0 * 3f64.sqrt()]);
    let level: Wall = ([0.0, 0.0], [20.0, 0.0], [40.0, 40.0]);
    let walls = walls(&[slant, level]);
    let lid = |z: f64| {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        let pts = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
        let r = Region::new(outline(&pts), vec![], doc().resolution()).unwrap();
        sheet(&[r], &frame.unwrap(), &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body
    };
    for (z, hit) in [(55.0, true), (61.0, false)] {
        let b = with_cx(|cx| scx_stitch::gather(&[&walls, &lid(z)], cx).unwrap()).body;
        let picks = tops(&b, &[slant, level]);
        let out = with_cx(|cx| {
            extend_sheet(
                &b,
                &picks,
                mm(10.0),
                Continuation::Natural,
                Measure::AllAlong,
                cx,
            )
        });
        if hit {
            let err = out.unwrap_err();
            assert!(
                matches!(
                    err,
                    LocalError::Refused(LocalRefusal::Extend(ExtendRefusal::CrossesFace(_)))
                ),
                "{err}"
            );
        } else {
            stepped(&out.unwrap().body, [0.0, 0.0, 50.0], [0.0, 0.0, 60.0]);
        }
    }
}
