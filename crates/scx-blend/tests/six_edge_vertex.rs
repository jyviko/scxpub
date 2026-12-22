// Written for solidcorex. Apache-2.0.
//! Six edges at one vertex, three concave and three convex, every one rounded (row `PF5933`,
//! the pin's convex N x N corner and its n-sided patch), against the closed form.
//!
//! A tower `(-5..5)^2 x 10..20` on an L of three squares `(-5..5)^2`, `(5..15) x (-5..5)`,
//! `(-5..5) x (5..15)`, all `0..10` high. At `V = (5, 5, 10)` six edges meet: the tower's
//! upright edge, each wing's top edge beside the other wing (convex), the tower's foot on each
//! wing and the wings' inner upright edge (concave). No face's corner at `V` is concave, so the
//! pin builds its convex N x N corner (`find_concave_edgeuses` finds none), its patch the
//! n-sided one of six sides. The body's volume is `100 * 10 * 3 + 100 * 10 = 4000`; near `V`
//! the solid is the point reflection through `V` of its complement (`H = 2 h`, wings and tower
//! of 10), so rounding all six with one radius `r < 5` adds as much as it removes: `4000`
//! exactly, as the pin builds it. That is the reflection's doing, not the patch's: any patch
//! through the same rims keeps it, so the patch's tangency to its rounds is asserted on its
//! own, along every join. `h = 15` (`H = 20`) is the control the reflection does not cancel:
//! only the concave run past the tower's reflection, 10 long, survives, so
//! `V = 5000 + 10 * r^2 (1 - pi / 4)`, `5019.31416529423` at `r = 3`.
//!
//! Drafted (row `PF6121`): a piece's walls tilted in or out (the case lab's `taper_tower`,
//! `taper_wing_x`, `taper_wing_y`), each two rounds' rails on a face cross at different
//! distances along each round, so a round ends on a rib between its two crossings that is no
//! section of it: its arc carried along its axis, leaving each end along the other round's
//! rail, so the patch is tangent to both rounds at each crossing (the pin's ellipse rib does
//! not leave so). No closed form: each body is asserted sound under both proof modes with its
//! patch proved G1, each rib on its round ending on its rails, and the one-twist condition at
//! each crossing; the volume is reported against the pin's, not asserted.
//!
//! The patch is an interpolation over sections of six centres, built in no rolling pass:
//! the rolling ball's corner refuses it (`RollingBallWhy::Shape`), blend-wide and picked at
//! the vertex; the setback corner refuses it as mixed.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::rolling_corner::RollingBallWhy;
use scx_blend::{
    BlendAsk, BlendOptions, CornerAt, CornerChoice, CornerRoute, FillError, InsertError, SetBack,
    SetbackStyleWhy, Size, blend_with, classify, plan,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, UseGeom, VertexId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// `scx_make::G1_ANGLE`, 0.5 degrees: the patch's joins are proved within it.
const G1: f64 = 0.5 * core::f64::consts::PI / 180.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn prism(pts: &[[f64; 2]], z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

/// The tower on its L of wings `h` high, the tower to 20.
fn tower(h: f64) -> Brep {
    let wings = prism(
        &[
            [-5.0, -5.0],
            [15.0, -5.0],
            [15.0, 5.0],
            [5.0, 5.0],
            [5.0, 15.0],
            [-5.0, 15.0],
        ],
        0.0,
        h,
    );
    let up = prism(
        &[[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]],
        h,
        20.0,
    );
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&wings, &up, BooleanOp::Union, &mut cx)
        .unwrap()
        .body
}

/// The six edges at `V = (5, 5, h)`, by their middles.
fn six(body: &Brep, h: f64) -> Vec<EdgeId> {
    let middles = [
        [5.0, 5.0, (h + 20.0) / 2.0],
        [10.0, 5.0, h],
        [5.0, 10.0, h],
        [5.0, 0.0, h],
        [0.0, 5.0, h],
        [5.0, 5.0, h / 2.0],
    ];
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                middles
                    .iter()
                    .any(|m| (p - Point3::new(m[0], m[1], m[2])).length() < 1e-9)
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 6, "{found:?}");
    found
}

fn asks(body: &Brep, h: f64, r: f64) -> [BlendAsk; 1] {
    [BlendAsk {
        edges: six(body, h),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }]
}

fn vertex_at(body: &Brep, at: Point3) -> VertexId {
    body.vertices()
        .find(|v| (v.point() - at).length() < 1e-9)
        .unwrap()
        .id()
}

fn run(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Brep, InsertError> {
    run_in(body, asks, opts, Proofs::Prove)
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

/// `b` is a solid with no Full finding, nothing undecided or unchecked, and keeps its
/// contract.
fn clean(b: &Brep) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert!(report.undecided.is_empty(), "{:?}", report.undecided);
    assert!(report.unchecked.is_empty(), "{:?}", report.unchecked);
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The largest angle between the normals of the two faces of edge `e` along it, at 33
/// points, each read on its face's surface at the use's pcurve.
fn crease(b: &Brep, e: EdgeId) -> f64 {
    let edge = b.edge(e).unwrap();
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        panic!("edge {e:?} is collapsed");
    };
    let n = 32;
    (0..=n)
        .map(|i| {
            let t = interval.min() + interval.length() * f64::from(i) / f64::from(n);
            let normals: Vec<Vec3> = edge
                .uses()
                .map(|u| {
                    let UseGeom::Pcurve { curve, .. } = u.geom() else {
                        panic!("edge {e:?} has a use with no pcurve");
                    };
                    u.face()
                        .surface()
                        .normal(curve.point(t), [Approach::Above; 2])
                        .unwrap()
                        .into()
                })
                .collect();
            let [a, b] = normals.as_slice() else {
                panic!("edge {e:?} is not between two faces");
            };
            fmath::atan2(a.cross(*b).length(), a.dot(*b).abs())
        })
        .fold(0.0, f64::max)
}

/// The largest crease of the patch: its joins to the rounds (outer) and between its own
/// faces (inner).
fn patch_creases(b: &Brep) -> [f64; 2] {
    let mut worst = [0.0_f64; 2];
    for e in b.edges() {
        let kinds: Vec<bool> = e
            .uses()
            .map(|u| matches!(u.face().surface(), Surface::Nurbs(_)))
            .collect();
        let k = match kinds.as_slice() {
            [true, true] => 1,
            [true, false] | [false, true] => 0,
            _ => continue,
        };
        worst[k] = worst[k].max(crease(b, e.id()));
    }
    worst
}

#[test]
fn six_rounds_at_one_vertex_keep_the_volume() {
    let body = tower(10.0);
    assert!((vol(&body) - 4000.0).abs() < 1e-7);
    for r in [1.0, 3.0] {
        let asks = asks(&body, 10.0, r);
        // the pin's convex N x N corner: no face's corner at V is concave
        let p = plan(
            &body,
            &asks,
            mm(1e-7),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let at_v = p.corners().iter().find(|c| c.blended().len() == 6).unwrap();
        assert_eq!(
            classify(&body, &p, &asks, at_v, &BlendOptions::default()),
            CornerRoute::ConvexNxN
        );
        let out = run(&body, &asks, &BlendOptions::default()).unwrap();
        clean(&out);
        // 12 planes, 6 cylinders, 6 patch faces: the pin's 24
        assert_eq!(out.faces().count(), 24, "r {r}");
        let v = vol(&out);
        assert!((v - 4000.0).abs() < 1e-7, "r {r}: {v}");
    }
}

#[test]
fn the_six_sided_patch_is_tangent_to_its_rounds_and_itself() {
    let body = tower(10.0);
    for r in [0.25, 3.0, 4.9] {
        let out = run(&body, &asks(&body, 10.0, r), &BlendOptions::default()).unwrap();
        let [outer, inner] = patch_creases(&out);
        assert!(
            outer < G1 && inner < G1,
            "r {r}: outer {outer}, inner {inner}"
        );
    }
}

#[test]
fn a_lower_pair_of_wings_is_the_closed_form_s() {
    let body = tower(15.0);
    let r = 3.0;
    let out = run(&body, &asks(&body, 15.0, r), &BlendOptions::default()).unwrap();
    clean(&out);
    assert_eq!(out.faces().count(), 24);
    let want = 5000.0 + 10.0 * r * r * (1.0 - core::f64::consts::FRAC_PI_4);
    let v = vol(&out);
    assert!((v - want).abs() < 1e-7, "{v} against {want}");
}

#[test]
fn no_ball_rolls_the_six_sided_corner_and_no_setback_takes_it() {
    let body = tower(10.0);
    let asks = asks(&body, 10.0, 3.0);
    let v = vertex_at(&body, Point3::new(5.0, 5.0, 10.0));
    let style = |corner| BlendOptions {
        corner,
        ..BlendOptions::default()
    };
    let picked = |corner| BlendOptions {
        corner_at: vec![CornerAt { vertex: v, corner }],
        ..BlendOptions::default()
    };
    for opts in [
        style(CornerChoice::RollingBall),
        picked(CornerChoice::RollingBall),
    ] {
        match run(&body, &asks, &opts) {
            Err(InsertError::Fill {
                vertex,
                cause: FillError::RollingBall { why, .. },
            }) => {
                assert_eq!(vertex, v);
                assert_eq!(why, RollingBallWhy::Shape);
            }
            other => panic!("{other:?}"),
        }
    }
    for opts in [style(CornerChoice::Setback), picked(CornerChoice::Setback)] {
        match run(&body, &asks, &opts) {
            Err(InsertError::Fill {
                vertex,
                cause: FillError::Setback { why, .. },
            }) => {
                assert_eq!(vertex, v);
                assert_eq!(why, SetbackStyleWhy::Mixed);
            }
            other => panic!("{other:?}"),
        }
    }
}

/// A setback asked along any one round of the six-edge corner, whose rounds end at their
/// rails' crossings, is refused naming the corner (row `PF5803`): of the corners of both
/// convexities only the crossing of two convex ridges takes one (row `PF5994`).
#[test]
fn a_setback_asked_at_the_six_sided_corner_is_refused() {
    let body = tower(10.0);
    let asks = asks(&body, 10.0, 1.0);
    let v = vertex_at(&body, Point3::new(5.0, 5.0, 10.0));
    for edge in six(&body, 10.0) {
        let opts = BlendOptions {
            setbacks: vec![SetBack {
                edge,
                vertex: Some(v),
                distance: mm(2.0),
            }],
            ..BlendOptions::default()
        };
        match run(&body, &asks, &opts) {
            Err(InsertError::MixedSetback { vertex, .. }) => assert_eq!(vertex, v),
            other => panic!("{other:?}"),
        }
    }
}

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

/// The case lab's `six_edge_vertex` at `h = 10`, `H = 20`, its tower and wings drafted by
/// `[tower, wing x, wing y]` degrees: the box `(-5..5)^2 x 0..10` and the three frustums on
/// its faces at `z = 10`, `x = 5` and `y = 5`.
fn drafted(deg: [f64; 3]) -> Brep {
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let core = frustum(Point3::new(0.0, 0.0, 0.0), [x, y], [5.0, 5.0], 10.0, 0.0);
    let tower = frustum(
        Point3::new(0.0, 0.0, 10.0),
        [x, y],
        [5.0, 5.0],
        10.0,
        deg[0],
    );
    let wing_x = frustum(Point3::new(5.0, 0.0, 5.0), [y, z], [5.0, 5.0], 10.0, deg[1]);
    let wing_y = frustum(Point3::new(0.0, 5.0, 5.0), [z, x], [5.0, 5.0], 10.0, deg[2]);
    union(&union(&union(&core, &tower), &wing_x), &wing_y)
}

/// The edges at `v`.
fn edges_at(body: &Brep, v: VertexId) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| e.ends().contains(&v))
        .map(scx_brep::Edge::id)
        .collect()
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

/// The distance of `p` from the plane `s`, or `None` for another surface.
fn off_plane(s: &Surface, p: Point3) -> Option<f64> {
    let Surface::Plane(pl) = s else { return None };
    let f = pl.frame();
    Some((p - f.origin()).dot(f.z().as_vec()).abs())
}

/// One piece of a rib of a rounded body (an edge between a round's cylinder and the patch):
/// its curve's degree, its cylinder's axis and radius, and each end with its unit tangent
/// leaving the piece there, where that end is on one of the body's planes (a crossing).
struct RibPiece {
    /// How far its points spread along its axis (zero for a section).
    rise: f64,
    origin: Point3,
    axis: Vec3,
    r: f64,
    feet: Vec<(Point3, Vec3)>,
}

/// Every rib piece of `b`, each point of it (33 along it) asserted on its cylinder within
/// `tol`.
fn rib_pieces(b: &Brep, tol: f64) -> Vec<RibPiece> {
    let mut out = Vec::new();
    for e in b.edges() {
        let faces: Vec<&Surface> = e.uses().map(|u| u.face().surface()).collect();
        let ([Surface::Cylinder(cyl), Surface::Nurbs(_)]
        | [Surface::Nurbs(_), Surface::Cylinder(cyl)]) = faces.as_slice()
        else {
            continue;
        };
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("a rib is collapsed");
        };
        let (f, r) = (cyl.frame(), cyl.radius().mm());
        let (o, z) = (f.origin(), f.z().as_vec());
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for i in 0..=32 {
            let p = curve.point(interval.min() + interval.length() * f64::from(i) / 32.0);
            let d = p - o;
            let gap = ((d - z * d.dot(z)).length() - r).abs();
            assert!(gap <= tol, "rib {:?} off its cylinder by {gap}", e.id());
            (lo, hi) = (lo.min(d.dot(z)), hi.max(d.dot(z)));
        }
        let mut feet = Vec::new();
        for (t, side, sign) in [
            (interval.min(), Approach::Above, 1.0),
            (interval.max(), Approach::Below, -1.0),
        ] {
            let p = curve.point(t);
            let planes = b
                .faces()
                .filter(|g| off_plane(g.surface(), p).is_some_and(|d| d <= tol))
                .count();
            if planes >= 1 {
                let dir: Vec3 = curve.tangent_dir(t, side).unwrap().into();
                feet.push((p, dir * sign));
            }
        }
        out.push(RibPiece {
            rise: hi - lo,
            origin: o,
            axis: z,
            r,
            feet,
        });
    }
    out
}

/// The shape operator of the cylinder of unit `axis` and radius `r` on the tangent `v`: its
/// part square to the axis over `r`.
fn shape(axis: Vec3, r: f64, v: Vec3) -> Vec3 {
    (v - axis * v.dot(axis)) * (1.0 / r)
}

/// Row `PF6121`: the six rounds of 3 at `V` on the body drafted by `deg`, built under
/// `proofs`, are a sound solid of `faces` faces (the pin's count) whose patch is proved G1 to its
/// rounds and itself (the fill refuses a patch not proved within `G1_ANGLE`,
/// `FillError::ConvexNxNNotG1`): each rib on its round's cylinder, some rising along it
/// (lifted), ending on a plane (on its rails, the round's feet), and at each of the six
/// crossings the two ribs meeting there satisfy the one-twist condition
/// `T_j . W_i(T_i) = s T_i . W_j(T_j)` a patch tangent to both rounds there needs (`W` each
/// cylinder's shape operator for its outward normal, `s` the normals' dot, `-1` where a
/// convex round meets a concave one), each leaving along the other round's axis. No volume
/// is asserted: there is no closed form, and the pin's patch (its ribs the ellipses through
/// the ends) is not this one and is creased against the rounds
/// (`bug:convex-nxn-patch-creased-at-its-rounds`); the case lab's points record both.
fn drafted_rounds_end_on_ribs_a_g1_patch_meets(deg: [f64; 3], proofs: Proofs, faces: usize) {
    let r = 3.0;
    let body = drafted(deg);
    let v = vertex_at(&body, Point3::new(5.0, 5.0, 10.0));
    let edges = edges_at(&body, v);
    assert_eq!(edges.len(), 6);
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let out = run_in(&body, &asks, &BlendOptions::default(), proofs).unwrap();
    sound(&out, proofs);
    assert_eq!(out.faces().count(), faces);
    let tol = out.resolution().approx().mm();
    let pieces = rib_pieces(&out, tol);
    assert!(pieces.iter().any(|p| p.rise > tol), "no rib is lifted");
    let feet: Vec<(Point3, Vec3, &RibPiece)> = pieces
        .iter()
        .flat_map(|p| p.feet.iter().map(move |&(x, t)| (x, t, p)))
        .collect();
    let normal = |p: &RibPiece, x: Point3| {
        let d = x - p.origin;
        (d - p.axis * d.dot(p.axis)) * (1.0 / p.r)
    };
    // six ribs, two feet each, every one at a crossing shared with another rib
    assert_eq!(feet.len(), 12);
    let mut pairs = std::collections::BTreeSet::new();
    for (i, &(x, ti, pi)) in feet.iter().enumerate() {
        let others: Vec<usize> = (0..feet.len())
            .filter(|&j| {
                let (y, _, p) = feet[j];
                (y - x).length() <= tol && !(p.axis == pi.axis && p.origin == pi.origin)
            })
            .collect();
        let &[j] = others.as_slice() else {
            panic!("the foot at {x:?} has the partners {others:?}");
        };
        pairs.insert([i.min(j), i.max(j)]);
        let (_, tj, pj) = feet[j];
        let along = ti.cross(pj.axis).length();
        assert!(along <= 1e-9, "a rib {along} off its partner's axis");
        let s = normal(pi, x).dot(normal(pj, x));
        assert!((s.abs() - 1.0).abs() <= 1e-9, "normals {s}");
        let lhs = tj.dot(shape(pi.axis, pi.r, ti));
        let rhs = s * ti.dot(shape(pj.axis, pj.r, tj));
        assert!((lhs - rhs).abs() <= 1e-9 / r, "twist {lhs} {rhs}");
    }
    // six pairs of twelve feet, no foot in two: each crossing its own
    assert_eq!(pairs.len(), 6, "{pairs:?}");
    let at: Vec<Point3> = pairs.iter().map(|p| feet[p[0]].0).collect();
    for (i, p) in at.iter().enumerate() {
        assert!(
            at[..i].iter().all(|q| p.distance(*q) > 0.1),
            "one crossing twice"
        );
    }
}

/// Brett's 12-21 report: the tower drafted in 10 degrees.
#[test]
fn a_tower_drafted_in_builds_sampled() {
    drafted_rounds_end_on_ribs_a_g1_patch_meets([10.0, 0.0, 0.0], Proofs::Sample, 26);
}

#[test]
fn a_tower_drafted_in_builds_proved() {
    drafted_rounds_end_on_ribs_a_g1_patch_meets([10.0, 0.0, 0.0], Proofs::Prove, 26);
}

#[test]
fn a_tower_drafted_out_builds() {
    drafted_rounds_end_on_ribs_a_g1_patch_meets([-5.0, 0.0, 0.0], Proofs::Prove, 26);
}

/// A wing drafted: other rounds of the six lifted than the tower's. The case lab runs every
/// piece drafted in and out.
#[test]
fn a_wing_drafted_in_builds() {
    drafted_rounds_end_on_ribs_a_g1_patch_meets([0.0, 5.0, 0.0], Proofs::Sample, 26);
}

/// Every piece drafted: every round of the six lifted, and the wings' round ends at its other
/// end on the plane through their lower edges (row `PF6385`), which both kernels build with
/// 33 faces.
#[test]
fn every_piece_drafted_builds() {
    drafted_rounds_end_on_ribs_a_g1_patch_meets([5.0, 5.0, 5.0], Proofs::Sample, 33);
}

#[test]
fn pieces_drafted_in_and_out_build() {
    drafted_rounds_end_on_ribs_a_g1_patch_meets([5.0, -5.0, 5.0], Proofs::Sample, 33);
}
