// Written for solidcorex. Apache-2.0.
//! A round in the corner between two wings whose lower and upper edges slant (row `PF6385`):
//! its rails run to those edges, and its ends are the planes through them.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, CornerEvent, InsertError, SetbackWhy, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, VertexId};
use scx_check::{Class, Contacts, Scope};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::sc::{mm, vol};

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// The frustum on the rectangle about `c` of half sizes `half` along the unit `o[0]` and
/// `o[1]`, `len` long along `e = o[0] x o[1]`, its four walls drafted in by `deg` degrees
/// (out where negative): each wall's distance from the axis falls by `tan deg` per unit
/// along `e`, the case lab's `six_edge_vertex` walls.
fn frustum(c: Point3, o: [Vec3; 2], half: [f64; 2], len: f64, deg: f64) -> Brep {
    let e = o[0].cross(o[1]);
    let k = fmath::tan(deg.to_radians());
    let mut corners = Vec::with_capacity(8);
    for (l, shrink) in [(0.0, 0.0), (len, k * len)] {
        for (s0, s1) in [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)] {
            corners.push(
                c + e * l + o[0] * (s0 * (half[0] - shrink)) + o[1] * (s1 * (half[1] - shrink)),
            );
        }
    }
    let rings = [
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
        [4, 5, 6, 7],
        [3, 2, 1, 0],
    ];
    scx_make::polyhedron(
        &corners,
        &rings,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body
}

fn run_in(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, asks, opts, &mut cx).map(|b| b.done.body)
}

/// `b` is a solid with no Full finding and nothing undecided, and keeps its contract; under
/// Prove nothing is left unchecked either (a Sample build lists its sampled decisions there).
fn sound(b: &Brep, proofs: Proofs) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert!(report.undecided.is_empty(), "{:?}", report.undecided);
    if proofs == Proofs::Prove {
        assert!(report.unchecked.is_empty(), "{:?}", report.unchecked);
    }
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

/// The box `(-5..5)^2 x 0..10`, a wing on its face at `x = 5` and one on that at `y = 5`, each
/// 10 long and drafted by `deg` degrees (in where positive), and where `tower` a straight tower
/// 10 high on its top.
fn wings(deg: [f64; 2], tower: bool) -> Brep {
    let core = frustum(Point3::new(0.0, 0.0, 0.0), [X, Y], [5.0, 5.0], 10.0, 0.0);
    let wing_x = frustum(Point3::new(5.0, 0.0, 5.0), [Y, Z], [5.0, 5.0], 10.0, deg[0]);
    let wing_y = frustum(Point3::new(0.0, 5.0, 5.0), [Z, X], [5.0, 5.0], 10.0, deg[1]);
    let body = union(&union(&core, &wing_x), &wing_y);
    if tower {
        let top = frustum(Point3::new(0.0, 0.0, 10.0), [X, Y], [5.0, 5.0], 10.0, 0.0);
        union(&body, &top)
    } else {
        body
    }
}

fn vertex_at(b: &Brep, at: Point3) -> Option<VertexId> {
    b.vertices()
        .find(|v| v.point().distance(at) < 1e-8)
        .map(scx_brep::Vertex::id)
}

/// The wings' inner corner, the edge from `(5, 5, 0)` to `(5, 5, 10)`.
fn inner(b: &Brep) -> EdgeId {
    let ends = [0.0, 10.0].map(|h| vertex_at(b, Point3::new(5.0, 5.0, h)).unwrap());
    b.edges()
        .find(|e| ends.iter().all(|v| e.ends().contains(v)))
        .unwrap()
        .id()
}

fn ask(b: &Brep, r: f64) -> [BlendAsk; 1] {
    [BlendAsk {
        edges: vec![inner(b)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }]
}

/// What the round of radius `r` fills between square ends, what each slanting end adds, and
/// each rail's place in plan with how far it runs past the square end there.
///
/// In plan the first wing's wall leaves the corner along `(1, -tan a)` and the second's along
/// `(-tan b, 1)`; the lower edges rise by `tan a` and `tan b` per unit of `x` and of `y` (the
/// upper ones fall). The filled region is the kite of the corner, the two tangent points and
/// the centre less the sector at the centre, and an end plane's lift is linear over it, so what
/// an end adds is the area times the lift, downward, at the region's centroid.
fn closed_form(deg: [f64; 2], r: f64) -> (f64, f64, [(Vec3, f64); 2]) {
    let [ta, tb] = deg.map(|d| fmath::tan(d.to_radians()));
    let walls = [Vec3::new(1.0, -ta, 0.0), Vec3::new(-tb, 1.0, 0.0)];
    let [a, b] = walls.map(|w| w * (1.0 / w.length()));
    let half = 0.5 * fmath::acos(a.dot(b));
    let reach = r / fmath::tan(half);
    let centre = (a + b) * (r / fmath::sin(half) / (a + b).length());
    let (kite, turn) = (r * reach, core::f64::consts::FRAC_PI_2 - half);
    let sector = r * r * turn;
    let far = 2.0 * r * fmath::sin(turn) / (3.0 * turn);
    let moment = (a + b) * (reach / 6.0 * kite) + centre * (kite / 3.0)
        - centre * (sector * (1.0 - far / centre.length()));
    // the lift `g . p`: `ta` at (1, -ta) and `tb` at (-tb, 1)
    let g = Vec3::new(ta + ta * tb, tb + ta * tb, 0.0) * (1.0 / (1.0 - ta * tb));
    let rails = [a, b].map(|w| (w * reach, -g.dot(w * reach)));
    (10.0 * (kite - sector), -moment.dot(g), rails)
}

/// The round alone is the closed form, sound in both proof modes, each rail ending on its
/// wing's edges, on the planes and on their NURBS twin.
fn ends_on_the_wings_edges(deg: [f64; 2], r: f64) {
    let (square, end, rails) = closed_form(deg, r);
    for tower in [false, true] {
        let body = wings(deg, tower);
        let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        for (form, b) in [("planes", &body), ("twin", &twin)] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let name = format!("{deg:?} r {r} tower {tower} {form} {proofs:?}");
                let x = match run_in(b, &ask(b, r), &BlendOptions::default(), proofs) {
                    Ok(x) => x,
                    Err(e) => panic!("{name}: {e:?}"),
                };
                sound(&x, proofs);
                let fill = vol(&x) - vol(b);
                assert!(
                    (fill - square - 2.0 * end).abs() < 1e-6,
                    "{name}: {fill} for {square} and {end} at each end"
                );
                for (p, past) in rails {
                    for h in [-past, 10.0 + past] {
                        let at = Point3::new(5.0 + p.x, 5.0 + p.y, h);
                        assert!(vertex_at(&x, at).is_some(), "{name}: no rail end at {at:?}");
                    }
                }
            }
        }
    }
}

/// The closed form's own figures: a square end leaves 0.411 mm^3 at each end at 5 degrees out
/// and 1.485 at 10.
#[test]
fn the_square_ends_stub_is_no_rounding() {
    for (deg, square, stub) in [
        (-5.0, 28.718_007, 0.410_863),
        (-10.0, 42.139_523, 1.484_675),
    ] {
        let (s, e, _) = closed_form([deg; 2], 3.0);
        assert!(
            (s - square).abs() < 1e-6 && (e - stub).abs() < 1e-6,
            "{s} {e}"
        );
    }
}

#[test]
fn both_wings_out() {
    ends_on_the_wings_edges([-5.0, -5.0], 3.0);
    ends_on_the_wings_edges([-10.0, -10.0], 3.0);
    ends_on_the_wings_edges([-3.0, -10.0], 2.0);
}

#[test]
fn both_wings_in() {
    ends_on_the_wings_edges([5.0, 5.0], 3.0);
    ends_on_the_wings_edges([10.0, 3.0], 1.0);
}

#[test]
fn one_wing_in_and_one_out() {
    ends_on_the_wings_edges([-5.0, 5.0], 3.0);
    ends_on_the_wings_edges([10.0, -3.0], 2.0);
}

#[test]
fn one_wing_straight_and_one_out() {
    ends_on_the_wings_edges([0.0, -5.0], 3.0);
    ends_on_the_wings_edges([-10.0, 0.0], 2.0);
}

#[test]
fn one_wing_straight_and_one_in() {
    ends_on_the_wings_edges([0.0, 5.0], 3.0);
    ends_on_the_wings_edges([10.0, 0.0], 2.0);
}

/// Row `PF6926`: on the NURBS twins the round's ends on the slanting faces are decided beside the
/// edges they meet along, not swept along them. The search for crossing faces took 8 to 17 million
/// units there, one pair at its limit but for the last bits, and takes under a hundred
/// thousand; the bound lies between, well clear of both.
#[test]
fn a_round_s_slanting_ends_are_searched_in_bounded_work() {
    const WORK: u64 = 500_000;
    for (deg, r) in [([-10.0, 0.0], 2.0), ([-10.0, 0.0], 1.0), ([0.0, -5.0], 3.0)] {
        let twin = scx_bodyq::nurbs_twin(&wings(deg, false), &[]).unwrap().body;
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let x = run_in(&twin, &ask(&twin, r), &BlendOptions::default(), proofs).unwrap();
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let found = scx_check::faces_cross(&x, &mut cx).unwrap();
            let work = found.spent.work;
            assert!(work < WORK, "{deg:?} r {r} {proofs:?}: {work}");
            assert!(found.list.is_empty(), "{:?}", found.list);
            assert!(found.undecided.is_empty(), "{:?}", found.undecided);
        }
    }
}

/// The first wing's lower edge cut off at `x = 7`, short of the rail (at 8.56): the round is
/// refused at that end, no square end put there instead.
#[test]
fn a_rail_past_its_side_edge_is_refused() {
    let body = wings([-5.0, -5.0], false);
    let notch = frustum(Point3::new(17.0, 0.0, -5.0), [X, Y], [10.0, 20.0], 8.0, 0.0);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = boolean(&body, &notch, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let foot = vertex_at(&b, Point3::new(5.0, 5.0, 0.0)).unwrap();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        match run_in(&b, &ask(&b, 3.0), &BlendOptions::default(), proofs) {
            Err(InsertError::ViaSetback {
                vertex,
                event,
                why: SetbackWhy::Crowded,
            }) => {
                assert_eq!(vertex, foot);
                assert!(matches!(event, CornerEvent::End(_)), "{event:?}");
            }
            other => panic!("{other:?}"),
        }
    }
}
