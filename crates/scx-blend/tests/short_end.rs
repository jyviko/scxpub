// Written for solidcorex. Apache-2.0.
//! PF820: a blend that ends on two faces whose shared edge passes beside it. A slab whose
//! side leans out stands under an upright flush with the slab's top edge; the slab's top ends
//! are chamfered, and the edge between the leaning side and a chamfer is blended. Its rail on
//! the side leaves onto the upright's front, its other rail onto the upright's end, but the
//! upright's corner edge meets the blend's plane only past the first rail. The blend ends on
//! the upright's end plane alone, and that rail ends there.
//!
//! **Truth.** The blend takes (or, in the mould of the body, fills) the prism along the edge
//! between the two parallel end planes: its section's area by the edge's length.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, Chamfer, EdgeLaw, GeomError, InsertError, PlanError, RollWhy, Size, SizeError,
    TraceError, blend,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Face, VertexId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::{LawRound, Measure, Section};
use scx_testkit::relations::{Map, moved};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The slab's top and bottom, and the upright's top.
const TOP: f64 = 29.0;
const LOW: f64 = 9.0;
/// The upright's sides: `x` both ways, `y` from front to back.
const X: f64 = 10.0;
const Y: [f64; 2] = [-7.9, 17.9];
/// How far the slab runs past the upright in `x`, and its top chamfers with it.
const OUT: f64 = 4.0;

/// Where the bodies stand, and how far the slab runs past the upright.
#[derive(Clone, Copy)]
struct At {
    frame: Frame,
    out: f64,
}

impl At {
    fn world() -> Self {
        Self {
            frame: Frame::WORLD,
            out: OUT,
        }
    }

    /// Turned about no axis of the world's.
    fn turned() -> Self {
        Self {
            frame: Frame::new(
                Point3::new(3.0, -7.0, 11.0),
                Vec3::new(0.3, -0.5, 0.8),
                Vec3::new(1.0, 0.4, 0.1),
            )
            .unwrap(),
            out: OUT,
        }
    }

    fn point(&self, [x, y, z]: [f64; 3]) -> Point3 {
        self.frame.origin() + self.frame.x() * x + self.frame.y() * y + self.frame.z() * z
    }

    /// The polygon `pts` in the axes `[i, i + 1]` (mod 3) extruded along the third.
    fn prism(&self, i: usize, pts: &[[f64; 2]], span: [f64; 2]) -> Brep {
        let axes = [self.frame.x(), self.frame.y(), self.frame.z()].map(Vec3::from);
        let frame = Frame::new(self.frame.origin(), axes[(i + 2) % 3], axes[i]).unwrap();
        let p = |k: usize| Point2::new(pts[k % pts.len()][0], pts[k % pts.len()][1]);
        let segs = (0..pts.len())
            .map(|k| Segment::line(p(k), p(k + 1)))
            .collect();
        with_cx(|cx| {
            let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
            scx_make::extrude(&region, &frame, Span::new(mm(span[0]), mm(span[1])), cx)
                .unwrap()
                .body
        })
    }

    fn block(&self, lo: [f64; 3], hi: [f64; 3]) -> Brep {
        self.prism(
            0,
            &[
                [lo[0], lo[1]],
                [hi[0], lo[1]],
                [hi[0], hi[1]],
                [lo[0], hi[1]],
            ],
            [lo[2], hi[2]],
        )
    }

    /// The slab and the upright: the back side leans out by `s[0]` and the front side in by
    /// `s[1]` for each 1 down (both at the upright's sides at the top), and the top ends are
    /// chamfered `drop` down.
    fn body(&self, s: [f64; 2], drop: f64) -> Brep {
        let h = TOP - LOW;
        let x = X + self.out;
        let slab = self.prism(
            1,
            &[
                [Y[0] - s[1] * h, LOW],
                [Y[1] - s[0] * h, LOW],
                [Y[1], TOP],
                [Y[0], TOP],
            ],
            [-x, x],
        );
        // In (z, x): past the slab's corner, on the chamfer's plane.
        let end = |k: f64| {
            let mut pts = [
                [TOP, k * X],
                [TOP + drop, k * X],
                [TOP + drop, k * (X + 2.0 * self.out)],
                [TOP - 2.0 * drop, k * (X + 2.0 * self.out)],
            ];
            if k < 0.0 {
                pts.reverse();
            }
            self.prism(2, &pts, [-40.0, 40.0])
        };
        let slab = cut(&cut(&slab, &end(1.0)), &end(-1.0));
        join(&slab, &self.block([-X, Y[0], TOP], [X, Y[1], 65.0]))
    }

    /// The edge between a side (`y` 1 the back) and a top chamfer (`k` the sign of `x`).
    fn edge(&self, b: &Brep, s: [f64; 2], drop: f64, y: usize, k: f64) -> EdgeId {
        let ends = [
            self.point([k * X, Y[y], TOP]),
            self.point([k * (X + self.out), Y[y] - s[1 - y] * drop, TOP - drop]),
        ];
        let near = |v: VertexId, q: Point3| (b.vertex(v).unwrap().point() - q).length() < 1e-9;
        b.edges()
            .find(|e| {
                let [u, v] = e.ends();
                (near(u, ends[0]) && near(v, ends[1])) || (near(u, ends[1]) && near(v, ends[0]))
            })
            .expect("edge")
            .id()
    }

    /// The outward normals of the back side of lean `s` and of the top chamfer.
    fn normals(&self, s: f64, drop: f64) -> [Vec3; 2] {
        [Vec3::new(0.0, 1.0, -s), Vec3::new(drop, 0.0, self.out)].map(|n| n * (1.0 / n.length()))
    }

    /// The section area a blend of the back edge takes: a chamfer set back `d`, a round of `d`.
    fn section(&self, s: f64, drop: f64, d: f64, round: bool) -> f64 {
        let [a, b] = self.normals(s, drop);
        let th = PI - a.dot(b).acos();
        if round {
            d * d * (1.0 / (th / 2.0).tan() - (PI - th) / 2.0)
        } else {
            0.5 * d * d * th.sin()
        }
    }

    /// The edge's length between the two end planes.
    fn length(&self, s: f64, drop: f64) -> f64 {
        Vec3::new(self.out, -s * drop, -drop).length()
    }

    /// The body with its slab cut square to the back edge of the top chamfer at `x > 0`, 0.6 of
    /// the way down it, and that edge: a blend then ends at a low angle at the upright alone.
    fn squared(&self, s: f64, drop: f64) -> (Brep, EdgeId) {
        let v = self.point([X, Y[1], TOP]);
        let [fx, fy, fz] = [self.frame.x(), self.frame.y(), self.frame.z()].map(Vec3::from);
        let u = (fx * self.out - fy * (s * drop) - fz * drop) * (1.0 / self.length(s, drop));
        let w = v + u * (0.6 * self.length(s, drop));
        let frame = Frame::new(w, u, fx).unwrap();
        let p = [[-80.0, -80.0], [80.0, -80.0], [80.0, 80.0], [-80.0, 80.0]]
            .map(|[x, y]| Point2::new(x, y));
        let segs = (0..4)
            .map(|k| Segment::line(p[k], p[(k + 1) % 4]))
            .collect();
        let below = with_cx(|cx| {
            let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
            scx_make::extrude(&region, &frame, Span::new(mm(0.0), mm(80.0)), cx)
                .unwrap()
                .body
        });
        let b = cut(&self.body([s, 0.25], drop), &below);
        let near = |x: VertexId, q: Point3| (b.vertex(x).unwrap().point() - q).length() < 1e-9;
        let e = b
            .edges()
            .find(|e| {
                let [a, c] = e.ends();
                (near(a, v) && near(c, w)) || (near(c, v) && near(a, w))
            })
            .expect("edge")
            .id();
        (b, e)
    }

    /// What a blend of [`At::squared`]'s edge takes: the prism of its section from the cut to
    /// the upright's end plane, or to its back plane, whose volume is the area by the length at
    /// the centroid.
    fn squared_take(&self, s: f64, drop: f64, d: f64, round: bool) -> [f64; 2] {
        let [a, b] = self.normals(s, drop);
        let len = self.length(s, drop);
        let u = Vec3::new(self.out, -s * drop, -drop) * (1.0 / len);
        let foot = |n: Vec3, other: Vec3| {
            let w = n.cross(u);
            if w.dot(other) > 0.0 { -w } else { w }
        };
        let (p, q) = (foot(a, b), foot(b, a));
        // the sum of each part's area by its centroid from the edge
        let moment = if round {
            let half = 0.5 * p.dot(q).acos();
            let set = d / half.tan();
            let axis = (p + q) * (1.0 / (p + q).length());
            let centre = axis * (d / half.sin());
            let kite = (p * set + q * set + centre * 2.0) * (set * d / 6.0);
            let turn = 0.5 * PI - half;
            let sector = centre - axis * (2.0 * d * turn.sin() / (3.0 * turn));
            kite - sector * (d * d * turn)
        } else {
            (p + q) * (d / 3.0 * self.section(s, drop, d, false))
        };
        let area = self.section(s, drop, d, round);
        let to_end = 0.6 * len * area + moment.x / u.x;
        let to_back = 0.6 * len * area + moment.y / u.y;
        [to_end, to_back]
    }

    /// What a chamfer that runs up to the upright's back takes of the upright beside its own
    /// prism: between the upright's end and back planes, the chamfer, and the top chamfer.
    fn beyond(&self, s: f64, drop: f64, d: f64) -> f64 {
        let [a, b] = self.normals(s, drop);
        let along = a.cross(b) * (1.0 / a.cross(b).length());
        let foot = |n: Vec3, other: Vec3| {
            let w = n.cross(along);
            if w.dot(other) > 0.0 { -w } else { w }
        };
        let (p, q) = (foot(a, b) * d, foot(b, a) * d);
        let n = (q - p).cross(along);
        // The tetrahedron's corners from `v`: the plane `n . u = n . p` met by the lines that are
        // the crossings of the other planes in pairs.
        let planes = [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0), b];
        let c: Vec<Vec3> = [(0, 1), (0, 2), (1, 2)]
            .iter()
            .map(|&(i, j): &(usize, usize)| {
                let l = planes[i].cross(planes[j]);
                l * (n.dot(p) / n.dot(l))
            })
            .collect();
        c[0].dot(c[1].cross(c[2])).abs() / 6.0
    }
}

fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, op, cx).unwrap().body)
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Subtract)
}

fn join(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Union)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Faces, edges and vertices.
fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The equal chamfer of `d`, or the round of `d`, of `edges`.
fn blended(b: &Brep, edges: &[EdgeId], d: f64, round: bool) -> Result<Brep, InsertError> {
    let (size, section) = if round {
        (Size::Radius(mm(d)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
    };
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size,
        section,
    };
    with_cx(|cx| blend(b, &[ask], cx)).map(|m| m.done.body)
}

/// Whether two edges of `face` cross: each edge as its chords, in the plane, or unrolled from
/// the cylinder.
fn crossed(face: Face<'_>) -> bool {
    let first = face
        .uses()
        .find_map(|u| match u.edge().shape() {
            EdgeShape::Curve { curve, interval } => Some(curve.point(interval.min())),
            EdgeShape::Collapsed => None,
        })
        .unwrap();
    let flat = |p: Point3| match face.surface() {
        Surface::Plane(_) => p,
        Surface::Cylinder(c) => {
            let f = c.frame();
            let turn = |p: Point3| {
                let d = p - f.origin();
                d.dot(f.y().into()).atan2(d.dot(f.x().into()))
            };
            let a = (turn(p) - turn(first) + PI).rem_euclid(2.0 * PI) - PI;
            let h = (p - f.origin()).dot(f.z().into());
            Point3::new(c.radius().mm() * a, h, 0.0)
        }
        other => panic!("a face on {other:?}"),
    };
    let mut chords: Vec<(EdgeId, [Point3; 2])> = Vec::new();
    for u in face.uses() {
        let e = u.edge();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let n = if matches!(curve, scx_curve::Curve::Line(_)) {
            1
        } else {
            64
        };
        let at = |i: u32| {
            flat(curve.point(interval.min() + interval.length() * f64::from(i) / f64::from(n)))
        };
        chords.extend((0..n).map(|i| (e.id(), [at(i), at(i + 1)])));
    }
    let n = {
        // any two chords not parallel give the normal
        let d = |i: usize| chords[i].1[1] - chords[i].1[0];
        (1..chords.len())
            .map(|i| d(0).cross(d(i)))
            .max_by(|a, b| a.length().total_cmp(&b.length()))
            .unwrap()
    };
    let n = n / n.length();
    // `p`'s side of the chord's line, in mm
    let side = |c: &[Point3; 2], p: Point3| {
        let d = c[1] - c[0];
        n.dot(d.cross(p - c[0])) / d.length()
    };
    chords.iter().enumerate().any(|(i, (e, a))| {
        chords[i + 1..].iter().any(|(f, b)| {
            let apart = |s: f64, t: f64| s * t < 0.0 && s.abs().min(t.abs()) > 1e-6;
            e != f && apart(side(a, b[0]), side(a, b[1])) && apart(side(b, a[0]), side(b, a[1]))
        })
    })
}

/// A valid solid of volume `want` with no face whose edges cross.
fn assert_solid(b: &Brep, want: f64, what: &str) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "{what}");
    let v = vol(b);
    assert!(
        (v - want).abs() <= 1e-11 * want,
        "{what}: volume {v} against {want}"
    );
    for f in b.faces() {
        assert!(!crossed(f), "{what}: the edges of {:?} cross", f.id());
    }
}

const LEANS: [f64; 4] = [0.02, 0.25, 0.6, 1.0];

/// The corpus body: the side leans out 1 in 4, the front the other way.
#[test]
fn a_chamfer_whose_rail_stops_at_the_upright_s_end() {
    let at = At::world();
    let b = at.body([0.25, 0.25], 4.0);
    assert_eq!(counts(&b), [12, 26, 16]);
    let e = at.edge(&b, [0.25, 0.25], 4.0, 1, 1.0);
    let out = blended(&b, &[e], 1.0, false).expect("chamfer");
    assert_eq!(counts(&out), [13, 30, 19]);
    assert_solid(
        &out,
        vol(&b) - at.section(0.25, 4.0, 1.0, false) * at.length(0.25, 4.0),
        "corpus",
    );
    // Where the rail on the leaning side meets the upright's end plane, on no other plane of
    // the body: the corner the bow-tie did not have.
    let [a, c] = at.normals(0.25, 4.0);
    let along = Vec3::new(4.0, -1.0, -4.0);
    let along = along * (1.0 / along.length());
    let mut across = a.cross(along);
    if across.dot(c) > 0.0 {
        across = -across;
    }
    let from = Point3::new(X, Y[1], TOP) + across;
    let c = from + along * ((X - from.x) / along.x);
    assert!(
        b.vertices().all(|v| (v.point() - c).length() > 0.1)
            && out.vertices().any(|v| (v.point() - c).length() < 1e-9),
        "no vertex at {c:?}"
    );
}

/// Every lean, size and depth of the top chamfer, both ends of the slab, the world's frame and
/// a turned one, chamfers and rounds.
#[test]
fn every_lean_size_and_side() {
    for at in [At::world(), At::turned()] {
        for s in LEANS {
            for drop in [2.0, 4.0, 7.0] {
                let b = at.body([s, 0.25], drop);
                for k in [1.0, -1.0] {
                    let e = at.edge(&b, [s, 0.25], drop, 1, k);
                    for d in [0.05, 1.0, 2.5] {
                        for rounded in [false, true] {
                            let what = format!("lean {s} drop {drop} side {k} size {d} {rounded}");
                            let out = blended(&b, &[e], d, rounded)
                                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                            assert_eq!(counts(&out), [13, 30, 19], "{what}");
                            let want =
                                vol(&b) - at.section(s, drop, d, rounded) * at.length(s, drop);
                            assert_solid(&out, want, &what);
                        }
                    }
                }
            }
        }
    }
}

/// The side leaning in instead: the upright's corner edge meets the blend within both rails.
/// It ends on the upright's end plane alone. Leaning in by more than 10 degrees, that is the
/// wall squarer to it (row PF922); by less, the side runs on smoothly into the upright's back,
/// and the end plane is the wall at the one cliff (row PF963). It takes what stands between the
/// planes `x = 10` and `x = 14`: parallel planes cut the prism along the edge in equal
/// sections, so its own section's area by the edge's length between them. The volume so runs
/// on across 10 degrees.
///
/// A body and its mirror images get the same solid, where the pin's differ
/// (`bug:blend-end-wall-by-order-round-the-vertex`).
#[test]
fn either_side_of_an_upright_side() {
    let at = At::world();
    let drop = 4.0;
    let o = Point3::new(0.0, 0.0, 0.0);
    let flip = |n| Affine::reflection(o, n).unwrap();
    let map = |name, affine| Map {
        name,
        affine,
        scale: 1.0,
    };
    let maps = [
        Map::IDENTITY,
        map("mirrored in x", flip(Vec3::new(1.0, 0.0, 0.0))),
        map("mirrored in y", flip(Vec3::new(0.0, 1.0, 0.0))),
    ];
    let [inside, outside] = [9.9f64, 10.1].map(|a| a.to_radians().tan());
    for lean in [0.25, outside, inside, 0.02, 1e-3] {
        for s in [lean, -lean] {
            let b = at.body([s, 0.25], drop);
            let e = at.edge(&b, [s, 0.25], drop, 1, 1.0);
            for (d, rounded) in [(0.5, false), (1.0, false), (2.0, false), (1.0, true)] {
                let want = vol(&b) - at.section(s, drop, d, rounded) * at.length(s, drop);
                for m in &maps {
                    let what = format!("lean {s} size {d} {rounded} {}", m.name);
                    let b = moved(&b, m).unwrap();
                    let out =
                        blended(&b, &[e], d, rounded).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    assert_solid(&out, want, &what);
                    // leaning in, the cap on the wall's plane is part of the wall (row PF934)
                    assert_eq!(counts(&out), [13, 30, 19], "{what}");
                }
            }
        }
    }
}

/// The edges of both ends in one call, and each after the other.
#[test]
fn both_ends_of_the_slab_at_once() {
    let at = At::turned();
    let b = at.body([0.25, 0.25], 4.0);
    let e = [1.0, -1.0].map(|k| at.edge(&b, [0.25, 0.25], 4.0, 1, k));
    let want = vol(&b) - 2.0 * at.section(0.25, 4.0, 1.0, false) * at.length(0.25, 4.0);
    let once = blended(&b, &e, 1.0, false).expect("both");
    let one = blended(&b, &e[..1], 1.0, false).expect("one");
    let other = at.edge(&one, [0.25, 0.25], 4.0, 1, -1.0);
    let twice = blended(&one, &[other], 1.0, false).expect("the other");
    for out in [once, twice] {
        assert_eq!(counts(&out), [14, 34, 22]);
        assert_solid(&out, want, "both");
    }
}

/// The mould of the body: the same edge is concave, and the blend fills what it took.
#[test]
fn the_mould_of_the_body_is_filled() {
    let at = At::turned();
    for s in LEANS.into_iter().chain([-1e-3, -0.02, -0.17, -0.25]) {
        let b = at.body([s, 0.25], 4.0);
        let mould = cut(&at.block([-50.0, -60.0, 0.0], [50.0, 60.0, 60.0]), &b);
        let e = at.edge(&mould, [s, 0.25], 4.0, 1, 1.0);
        for d in [0.5, 2.0] {
            for rounded in [false, true] {
                let what = format!("mould, lean {s} size {d} {rounded}");
                let out =
                    blended(&mould, &[e], d, rounded).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let want = vol(&mould) + at.section(s, 4.0, d, rounded) * at.length(s, 4.0);
                assert_solid(&out, want, &what);
            }
        }
    }
}

/// A rail leaving at a sine on each side of the least one it is cut short at (`STEEP`, 1e-3).
/// Above it the blend ends on the upright's end plane alone. Below it, it ends on both planes:
/// where the upright's corner edge meets it beside the rail on the chamfer, above the slab, a
/// chamfer runs up to the upright's back; else, and for a round, the end is refused. No face's
/// edges cross on either side.
#[test]
fn either_side_of_the_flattest_short_rail() {
    let drop = 9.0;
    let sines = [1e-4_f64, 0.5e-3, 0.99e-3, 1.01e-3, 2e-3, 1e-2];
    for (sine, at) in sines
        .into_iter()
        .flat_map(|x| [(x, At::world()), (x, At::turned())])
    {
        let steep = sine > 1e-3;
        for s in [1.0, 0.25, 0.02, 1e-3, 3e-4, 1e-4, 1e-5] {
            let out = sine * drop * ((1.0 + s * s) / (1.0 - sine * sine)).sqrt();
            let at = At { out, ..at };
            let (b, e) = at.squared(s, drop);
            for (part, rounded) in [0.02, 0.2, 0.5]
                .into_iter()
                .flat_map(|q| [(q, false), (q, true)])
            {
                let d = part * out;
                let what = format!("sine {sine} lean {s} size {d} {rounded}");
                let [to_end, to_back] = at.squared_take(s, drop, d, rounded);
                match blended(&b, &[e], d, rounded) {
                    Ok(o) => {
                        assert!(steep || (!rounded && s > 0.5 * sine), "{what}: built");
                        assert!(rounded || d >= 8.0 * 1e-5, "{what}: built below resolution");
                        let want = if steep {
                            to_end
                        } else {
                            to_back + at.beyond(s, drop, d)
                        };
                        assert_solid(&o, vol(&b) - want, &what);
                        let err = vol(&b) - vol(&o) - want;
                        assert!(err.abs() <= 1e-11 + 1e-9 * want, "{what}: {err} of {want}");
                    }
                    // a round too small to change the part or to build is refused before
                    // its end is reached (the pin's `round_too_small`), with a larger fit
                    Err(InsertError::TooSmall { fits, .. }) => {
                        assert!(rounded && fits > d, "{what}: too small, {fits}");
                    }
                    // a chamfer whose setback is below eight zones is refused before its
                    // end is reached (the pin's `setback_below_resolution`, #21004)
                    Err(InsertError::Plan(PlanError::Trace {
                        cause:
                            TraceError::Size {
                                cause: SizeError::BelowResolution { size, zone },
                                ..
                            },
                        ..
                    })) => {
                        assert!(!rounded && size.mm() < 8.0 * zone.mm(), "{what}: {size:?}");
                    }
                    Err(x) => {
                        let flat = if steep {
                            s < 1e-4
                        } else {
                            rounded || s < 20.0 * sine
                        };
                        assert!(flat, "{what}: {x:?}");
                        let InsertError::EndFaces { cause, .. } = x else {
                            panic!("{what}: {x:?}");
                        };
                        let InsertError::Geom { cause, .. } = *cause else {
                            panic!("{what}: {cause:?}");
                        };
                        assert!(
                            matches!(
                                cause,
                                GeomError::Crossing { .. } | GeomError::RibNeedsGeneral { .. }
                            ),
                            "{what}: {cause:?}"
                        );
                    }
                }
            }
        }
    }
}

/// PF7001: a round whose end face stands a hair off its rail's support (the slab leaning 1e-5,
/// the rail leaving the upright's end plane at a sine of 0.01). Its ends on that face lie on no
/// common cut within the tolerance, and joined by their chord, which ran back along the round's
/// own rail, the body had two edges in one place (`EdgesOverlap`). The smallest is refused by
/// name; the larger two end on the end plane alone, Full clean at the closed form's volume.
#[test]
fn a_chord_back_along_the_rail_is_not_taken() {
    let (sine, s, drop) = (1e-2_f64, 1e-5_f64, 9.0);
    for at in [At::world(), At::turned()] {
        let out = sine * drop * ((1.0 + s * s) / (1.0 - sine * sine)).sqrt();
        let at = At { out, ..at };
        let (b, e) = at.squared(s, drop);
        for (part, builds) in [(0.02, false), (0.2, true), (0.5, true)] {
            let d = part * out;
            let got = blended(&b, &[e], d, true);
            assert_eq!(got.is_ok(), builds, "size {part}: {:?}", got.err());
            match got {
                Ok(o) => {
                    let [take, _] = at.squared_take(s, drop, d, true);
                    assert_solid(&o, vol(&b) - take, "in step with the closed form");
                    let full = with_cx(|cx| scx_check::check(&o, cx, Scope::Full).unwrap());
                    assert!(
                        full.list.is_empty() && full.undecided.is_empty(),
                        "size {part}: {:?} {:?}",
                        full.list,
                        full.undecided
                    );
                }
                Err(InsertError::EndFaces { cause, .. }) => assert!(
                    matches!(
                        *cause,
                        InsertError::Geom {
                            cause: GeomError::Crossing { .. } | GeomError::RibNeedsGeneral { .. },
                            ..
                        }
                    ),
                    "size {part}: {cause:?}"
                ),
                Err(x) => panic!("size {part}: {x:?}"),
            }
        }
    }
}

/// PF7001: the edge two end faces share crosses a chamfer beside its rail's end. Farther off than
/// four of the blend's tolerances (5e-6), that crossing is its own vertex and the edge ends
/// there. Nearer, it is one vertex with the rail's end, also where the edge's own line passes
/// the rail's end by more than one tolerance (1.4e-5 at `eps` 1e-5, its crossing 1.7e-5 off):
/// the cut is one face's then, and every edge there ends within what the body records of its
/// vertex.
///
/// The block `x <= 0`, `y >= 0`, `z <= 0` is also cut by `x <= y + eps z`, which meets `x = 0`
/// along the line `y = -eps z` down from the corner, `eps` beside the upright edge at the
/// front. The chamfer of 1 of the top's front edge is the plane `y - z = 1`. The line crosses it at
/// `(0, eps, -1) / (1 + eps)`; the chamfer's rail on the front ends at `(-eps, 0, -1)`, `eps
/// sqrt(3)` from there to first order. It takes its section over 20 long, less
/// the pyramid past the second cut: on the triangle of the corner, the rail's `(0, -1)` and the
/// crossing, `eps / (1 + eps) / 2`, and `eps` high.
#[test]
fn an_end_edge_crossing_beside_a_rail_s_end_is_one_vertex_with_it_or_its_own() {
    for (at, eps) in [At::world(), At::turned()]
        .into_iter()
        .flat_map(|at| [(at, 1e-5_f64), (at, 1.1e-5), (at, 1.3e-5), (at, 1e-2)])
    {
        let what = format!("{eps}");
        // the second cut's plane, its frame's z out of the block, over the front corner
        let out = Vec3::new(1.0, -1.0, -eps);
        let along = Vec3::new(0.0, eps, -1.0);
        let axes = |v: Vec3| at.point([v.x, v.y, v.z]) - at.frame.origin();
        let side = At {
            frame: Frame::new(at.frame.origin(), axes(out), axes(along)).unwrap(),
            ..at
        };
        let block = at.block([-20.0, 0.0, -20.0], [0.0, 20.0, 0.0]);
        let b = cut(&block, &side.block([-60.0, -60.0, 0.0], [60.0, 60.0, 60.0]));
        assert_eq!(counts(&b), [7, 14, 9], "{what}");
        let on = |p: Point3, want: [f64; 3]| (p - at.point(want)).length();
        let edge = b
            .edges()
            .find(|e| {
                let mut p = [e.start().point(), e.end().point()];
                p.sort_by(|a, b| on(*a, [0.0; 3]).total_cmp(&on(*b, [0.0; 3])));
                on(p[0], [0.0; 3]) < 1e-9 && on(p[1], [-20.0, 0.0, 0.0]) < 1e-9
            })
            .unwrap()
            .id();
        let o = blended(&b, &[edge], 1.0, false).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let k = 1.0 / (1.0 + eps);
        assert_solid(&o, vol(&b) - 10.0 + eps * eps * k / 6.0, &what);
        let near = |want: [f64; 3]| {
            o.vertices()
                .map(|v| on(v.point(), want))
                .fold(f64::INFINITY, f64::min)
        };
        let (own, rail) = (near([0.0, eps * k, -k]), near([-eps, 0.0, -1.0]));
        assert!(rail < 1e-9, "{what}: no vertex at the rail's end, {rail}");
        assert_eq!(
            own < 1e-9,
            eps * 3f64.sqrt() > 2e-5,
            "{what}: nearest to the crossing {own}"
        );
        let full = with_cx(|cx| scx_check::check(&o, cx, Scope::Full).unwrap());
        assert!(
            full.list.is_empty() && full.undecided.is_empty(),
            "{what}: {:?} {:?}",
            full.list,
            full.undecided
        );
    }
}

/// A short rail at one end and a boss over the blend's corner at the other (PF819): the slab's
/// end face carries the boss `(y, z)` inward and down of the edge's lower end, `lo` to `hi`.
fn bossed(at: &At, s: f64, drop: f64, k: f64, lo: [f64; 2], hi: [f64; 2]) -> Brep {
    let v = [Y[1] - s * drop, TOP - drop];
    let x = [at.out, at.out + 3.0].map(|o| k * (X + o));
    let boss = at.prism(
        1,
        &[
            [v[0] - hi[0], v[1] - hi[1]],
            [v[0] - lo[0], v[1] - hi[1]],
            [v[0] - lo[0], v[1] - lo[1]],
            [v[0] - hi[0], v[1] - lo[1]],
        ],
        [x[0].min(x[1]), x[0].max(x[1])],
    );
    join(&at.body([s, 0.25], drop), &boss)
}

/// A short rail and a boss on one body: the blend ends on the upright's end plane alone at the
/// one end, and at the other runs up to a boss clear of it. Where the boss stands over the
/// end section, the crease trim caps the short end on the upright's end plane alone (row
/// PF1436) and the boss stays whole over the corner cut off: the blend takes its plain prism,
/// as the pin's does (each built valid at that volume). A boss wholly on the corner cut off
/// would be left loose, and is refused (the pin drops it, docs/12
/// `boss-on-chamfered-corner-dropped`).
#[test]
fn a_short_rail_at_one_end_and_a_boss_at_the_other() {
    for at in [At::world(), At::turned()] {
        for (s, k, rounded) in [0.02, 0.25, 0.6]
            .into_iter()
            .flat_map(|s| [(s, 1.0), (s, -1.0)])
            .flat_map(|(s, k)| [(s, k, false), (s, k, true)])
        {
            let d = if rounded { 2.5 } else { 2.0 };
            let [x, y] = [0.5 + 0.8 * s, 0.2 + 0.4 * s];
            for (name, lo, hi) in [
                ("past", [4.0, 4.0], [6.0, 6.0]),
                ("over", [2.0, 0.3], [4.0, 2.5]),
                ("across", [x, 0.2], [4.0, 0.8]),
                ("only", [y, 0.2], [y + 0.2, 0.4]),
            ] {
                let what = format!("{name} lean {s} side {k} {rounded}");
                let b = bossed(&at, s, 4.0, k, lo, hi);
                let e = at.edge(&b, [s, 0.25], 4.0, 1, k);
                match blended(&b, &[e], d, rounded) {
                    Ok(o) => {
                        assert_ne!(name, "only", "{what}: built");
                        let take = at.section(s, 4.0, d, rounded) * at.length(s, 4.0);
                        assert_solid(&o, vol(&b) - take, &what);
                    }
                    Err(x) => {
                        assert_eq!(name, "only", "{what}: {x:?}");
                        let InsertError::Unrolled { why, .. } = x else {
                            panic!("{what}: {x:?}");
                        };
                        assert!(matches!(why, RollWhy::Loose { .. }), "{what}: {why:?}");
                    }
                }
            }
        }
    }
}

/// The cap on the wall's plane is part of the wall (row PF934): after the chamfer no edge lies
/// between two faces on one plane, and a round of the wall's foot, the edge along `x = 10` on
/// the slab's top that ends at the cap's corner, sees one wall there. Before the merge the
/// cap's edge with the wall ran on from that corner, smooth, and the round left a face and
/// an edge more (16, 37, 23 leaning in; 15, 35, 22 leaning out).
#[test]
fn a_round_along_the_wall_ends_on_the_wall_alone() {
    let at = At::world();
    for s in [-0.25, -0.02, 0.25] {
        let b = at.body([s, 0.25], 4.0);
        let e = at.edge(&b, [s, 0.25], 4.0, 1, 1.0);
        let out = blended(&b, &[e], 1.0, false).unwrap();
        for g in out.edges() {
            let planes: Vec<(Vec3, f64)> = g
                .fins()
                .filter_map(|f| match out.face(f.face)?.surface() {
                    Surface::Plane(p) => {
                        let n = Vec3::from(p.normal(Point2::new(0.0, 0.0)));
                        let o = p.frame().origin();
                        Some((n, n.dot(o - Point3::new(0.0, 0.0, 0.0))))
                    }
                    _ => None,
                })
                .collect();
            if let [(n, d), (m, c)] = planes.as_slice() {
                let same = n.cross(*m).length() < 1e-9 && (d - c * n.dot(*m)).abs() < 1e-9;
                assert!(
                    !same,
                    "lean {s}: {:?} lies between two faces on one plane",
                    g.id()
                );
            }
        }
        // the wall's foot: the line edge on x = 10, z = 29 through y = 0
        let on = |p: Point3| (p.x - X).abs() < 1e-9 && (p.z - TOP).abs() < 1e-9;
        let foot = out
            .edges()
            .find(|g| {
                on(g.start().point()) && on(g.end().point()) && {
                    let [a, b] = [g.start().point().y, g.end().point().y];
                    a.min(b) < 0.0 && a.max(b) > 0.0
                }
            })
            .unwrap()
            .id();
        let r = 0.3;
        let rounded = blended(&out, &[foot], r, true).unwrap();
        let what = format!("lean {s}");
        assert_eq!(counts(&rounded), [14, 34, 22], "{what}");
        let class = with_cx(|cx| scx_check::check(&rounded, cx, Scope::Import).unwrap().class);
        assert_eq!(class, Class::Solid, "{what}");
        // a concave round fills at most its section along the edge
        let length = out
            .edge(foot)
            .map(|g| (g.end().point() - g.start().point()).length());
        let most = r * r * (1.0 - PI / 4.0) * length.unwrap();
        let added = vol(&rounded) - vol(&out);
        assert!(
            added > 0.0 && added < most,
            "{what}: {added} of at most {most}"
        );
    }
}

/// Row PF824: rounds of 2 and 2.5 at the steeper leans 1.2 and 1.5. The round's middle foot on
/// the top chamfer lies past the upright's end plane, so the plan reads the round as off its
/// face, and the round ends on that plane alone at the vertex where the upright's two faces
/// meet it (four edges). The crease trim caps it there (row PF1436); the routed path refused
/// it `Unrolled { Off, Crowded }`. The pin builds each of these at the closed form (pin probe,
/// 303f928276: 25793.975694675 and 25776.937022929 at lean 1.5, drop 2; 27465.934739977 at
/// lean 1.2, drop 2, size 2.5).
#[test]
fn larger_rounds_at_steeper_leans() {
    for at in [At::world(), At::turned()] {
        for s in [1.2, 1.5] {
            for drop in [2.0, 4.0, 7.0] {
                let b = at.body([s, 0.25], drop);
                for k in [1.0, -1.0] {
                    let e = at.edge(&b, [s, 0.25], drop, 1, k);
                    for d in [1.0, 2.0, 2.5] {
                        for rounded in [false, true] {
                            let what = format!("lean {s} drop {drop} side {k} size {d} {rounded}");
                            let out = blended(&b, &[e], d, rounded)
                                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                            assert_eq!(counts(&out), [13, 30, 19], "{what}");
                            let want =
                                vol(&b) - at.section(s, drop, d, rounded) * at.length(s, drop);
                            assert_solid(&out, want, &what);
                        }
                    }
                }
            }
        }
    }
    let at = At::world();
    for (s, d, pin) in [
        (1.5, 2.0, 25_793.975_694_675),
        (1.5, 2.5, 25_776.937_022_929),
        (1.2, 2.5, 27_465.934_739_977),
    ] {
        let b = at.body([s, 0.25], 2.0);
        let out = blended(&b, &[at.edge(&b, [s, 0.25], 2.0, 1, 1.0)], d, true).unwrap();
        assert!(
            (vol(&out) - pin).abs() < 1e-8,
            "lean {s} size {d}: {}",
            vol(&out)
        );
    }
}

/// Row PF823: PF820's end on a net. The corpus edge rounded by radius laws that grow from 1
/// to 1.5 (or to 1.5 and back) along it, rolling-ball and cross-section: curved laws and
/// cross-section laws are nets, whose ends were refused `Crossing` (the old two-cut end). The
/// rail on the leaning side now stops at the upright's end plane as a round's does. Truth:
/// a valid solid with no face whose edges cross, the faces a round's, and the volume taken
/// between the constant rounds' of the least and greatest radius (each their section's area
/// by the edge's length, as in [`every_lean_size_and_side`]); a constant law takes the round's.
#[test]
fn a_law_round_whose_rail_stops_at_the_upright_s_end() {
    let drop = 4.0;
    for at in [At::world(), At::turned()] {
        for s in [0.25, 0.6] {
            let b = at.body([s, 0.25], drop);
            for k in [1.0, -1.0] {
                let e = at.edge(&b, [s, 0.25], drop, 1, k);
                let foot = b.edge(e).unwrap().ends()[0];
                let taken = |r: f64| at.section(s, drop, r, true) * at.length(s, drop);
                for radii in [[1.0, 1.0].as_slice(), &[1.0, 1.5], &[1.0, 1.5, 1.0]] {
                    for kind in [LawRound::RollingBall, LawRound::CrossSection] {
                        let what = format!("lean {s} side {k} {radii:?} {kind:?}");
                        let rs: Vec<Length> = radii.iter().map(|&r| mm(r)).collect();
                        let law = EdgeLaw::new(Measure::Radius, kind, &rs, foot).unwrap();
                        let ask = BlendAsk {
                            edges: vec![e],
                            size: Size::law(law),
                            section: Section::Circle,
                        };
                        let out = with_cx(|cx| blend(&b, &[ask], cx))
                            .unwrap_or_else(|x| panic!("{what}: {x:?}"))
                            .done
                            .body;
                        assert_eq!(counts(&out), [13, 30, 19], "{what}");
                        let class =
                            with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
                        assert_eq!(class, Class::Solid, "{what}");
                        for f in out.faces() {
                            if matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_)) {
                                assert!(!crossed(f), "{what}: the edges of {:?} cross", f.id());
                            }
                        }
                        let gone = vol(&b) - vol(&out);
                        let (lo, hi) = (taken(1.0), taken(1.5));
                        if radii == [1.0, 1.0] {
                            assert!((gone - lo).abs() <= 1e-11 * vol(&b), "{what}: {gone}");
                        } else {
                            assert!(lo < gone && gone < hi, "{what}: {gone} not in {lo}..{hi}");
                        }
                    }
                }
            }
        }
    }
}

impl At {
    /// The polygon of lines and arcs `segs` in the axes `[i, i + 1]` (mod 3) extruded along the third.
    fn sweep(&self, i: usize, segs: Vec<Segment>, span: [f64; 2]) -> Brep {
        let axes = [self.frame.x(), self.frame.y(), self.frame.z()].map(Vec3::from);
        let frame = Frame::new(self.frame.origin(), axes[(i + 2) % 3], axes[i]).unwrap();
        with_cx(|cx| {
            let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
            scx_make::extrude(&region, &frame, Span::new(mm(span[0]), mm(span[1])), cx)
                .unwrap()
                .body
        })
    }

    /// [`At::body`]'s slab alone, its top ends chamfered.
    fn base(&self, s: [f64; 2], drop: f64) -> Brep {
        let h0 = TOP - LOW;
        let x = X + self.out;
        let slab = self.prism(
            1,
            &[
                [Y[0] - s[1] * h0, LOW],
                [Y[1] - s[0] * h0, LOW],
                [Y[1], TOP],
                [Y[0], TOP],
            ],
            [-x, x],
        );
        let end = |k: f64| {
            let mut pts = [
                [TOP, k * X],
                [TOP + drop, k * X],
                [TOP + drop, k * (X + 2.0 * self.out)],
                [TOP - 2.0 * drop, k * (X + 2.0 * self.out)],
            ];
            if k < 0.0 {
                pts.reverse();
            }
            self.prism(2, &pts, [-40.0, 40.0])
        };
        cut(&cut(&slab, &end(1.0)), &end(-1.0))
    }

    /// The direction `[x, y, z]` in the frame.
    fn dir(&self, [x, y, z]: [f64; 3]) -> Vec3 {
        Vec3::from(self.frame.x()) * x
            + Vec3::from(self.frame.y()) * y
            + Vec3::from(self.frame.z()) * z
    }

    /// [`At::base`] under an upright whose end face at the end vertex is `end`'s surface
    /// through the end's foot line (`x = X`, `z = TOP`, along `y`), so the vertex keeps its
    /// four edges and the end face's tangent plane there is `x = X`, as the plane upright's.
    fn ended(&self, s: [f64; 2], drop: f64, end: EndFace) -> Brep {
        let block = self.block([-X, Y[0], TOP], [X + 2.0 * self.out, Y[1], 65.0]);
        let fx = self.dir([1.0, 0.0, 0.0]);
        let up = match end {
            EndFace::Cone { convex } => {
                let (a, h) = (CONE_HALF, 200.0);
                let k = if convex { -1.0 } else { 1.0 };
                let apex = self.point([X, Y[1] + CONE_APEX, TOP]);
                let axis = self.dir([k * a.sin(), -a.cos(), 0.0]);
                let frame = Frame::toward_first(apex, axis, &[fx]).unwrap();
                let solid = with_cx(|cx| {
                    scx_make::cone(&frame, [mm(0.0), mm(h * a.tan())], mm(h), cx)
                        .unwrap()
                        .body
                });
                if convex {
                    op(&block, &solid, BooleanOp::Intersect)
                } else {
                    cut(&block, &solid)
                }
            }
            EndFace::Bore { r } => {
                let foot = self.point([X + r, Y[0] - 1.0, TOP]);
                let frame = Frame::toward_first(foot, self.dir([0.0, 1.0, 0.0]), &[fx]).unwrap();
                let solid = with_cx(|cx| {
                    scx_make::cylinder(&frame, mm(r), mm(Y[1] - Y[0] + 2.0), cx)
                        .unwrap()
                        .body
                });
                cut(&block, &solid)
            }
            EndFace::Torus { saddle, major } => {
                // the tube's section in the plane `y = Y[1]` the circle of radius `TUBE`
                // through the vertex, square to `x` there, its centre past the end (bore-like,
                // on the tube's outer side) or behind it (boss-like, on the inner side); the
                // upright reaches down to the chamfer under its foot curve, which bows out
                // past the chamfer's top line both ways, so the vertex keeps four edges
                let tube = if saddle { -TUBE } else { TUBE };
                let centre = self.point([X + tube + major, Y[1], TOP]);
                // its seam round the axis along `y`, away from the block
                let fy = self.dir([0.0, 1.0, 0.0]);
                let frame = Frame::toward_first(centre, self.dir([0.0, 0.0, 1.0]), &[fy]).unwrap();
                let solid = with_cx(|cx| {
                    scx_make::torus(&frame, mm(major), mm(TUBE), cx)
                        .unwrap()
                        .body
                });
                let wedge = self.prism(
                    2,
                    &[
                        [TOP, X],
                        [TOP, X + 2.0 * self.out],
                        [TOP - 2.0 * drop, X + 2.0 * self.out],
                    ],
                    [Y[0], Y[1]],
                );
                let block = join(&block, &wedge);
                if saddle {
                    op(&block, &solid, BooleanOp::Intersect)
                } else {
                    cut(&block, &solid)
                }
            }
        };
        join(&self.base(s, drop), &up)
    }

    /// [`At::body`] with one face of the upright at the end vertex a cylinder of radius `r`
    /// through the same vertex: 1 its back (axis along `x`, convex), 3 its back concave, 2 its
    /// end (axis along `y`, convex).
    fn curved(&self, s: [f64; 2], drop: f64, variant: u32, r: f64) -> Brep {
        use scx_planar::Sense;
        let q = Point2::new;
        let h = 65.0 - TOP;
        let base = self.base(s, drop);
        let w = (r * r - h * h).sqrt();
        let up = match variant {
            1 | 3 => {
                let (c, ye, sense) = if variant == 1 {
                    (q(Y[1] - r, TOP), Y[1] - r + w, Sense::Forward)
                } else {
                    (q(Y[1] + r, TOP), Y[1] + r - w, Sense::Reversed)
                };
                let segs = vec![
                    Segment::line(q(Y[0], TOP), q(Y[1], TOP)),
                    Segment::arc(c, q(Y[1], TOP), q(ye, 65.0), sense),
                    Segment::line(q(ye, 65.0), q(Y[0], 65.0)),
                    Segment::line(q(Y[0], 65.0), q(Y[0], TOP)),
                ];
                self.sweep(1, segs, [-X, X])
            }
            _ => {
                let xe = X - r + w;
                let segs = vec![
                    Segment::line(q(TOP, -X), q(TOP, X)),
                    Segment::arc(q(TOP, X - r), q(TOP, X), q(65.0, xe), Sense::Reversed),
                    Segment::line(q(65.0, xe), q(65.0, -X)),
                    Segment::line(q(65.0, -X), q(TOP, -X)),
                ];
                self.sweep(2, segs, [Y[0], Y[1]])
            }
        };
        join(&base, &up)
    }
}

/// Row LB54: PF1436's steeper leans with one of the upright's faces at the end vertex a
/// cylinder through the same vertex, the vertex still of four edges: the back face bowed out
/// (1) or in (3) about an axis along `x` through the back's top line, radius 50 or 200. The
/// back's tangent plane at the vertex is the plane back's, so the rails reach the end plane
/// first as before, and the round ends on the end plane alone: it takes the same prism as
/// the plane upright's (the closed form), and leaves the curved back whole. The routed crease
/// trim refused these `Crowded` (`short_face` read planes only). The pin builds each at the
/// same volume (pin probe, 303f928276, `fillet_edges`; to 1e-9).
#[test]
fn a_curved_back_beside_the_short_end() {
    for at in [At::world(), At::turned()] {
        for variant in [1, 3] {
            for r in [50.0, 200.0] {
                for (s, d) in [(1.5, 2.0), (1.5, 2.5), (1.2, 2.5)] {
                    let drop = 2.0;
                    let what = format!("variant {variant} radius {r} lean {s} size {d}");
                    let b = at.curved([s, 0.25], drop, variant, r);
                    let e = at.edge(&b, [s, 0.25], drop, 1, 1.0);
                    let out =
                        blended(&b, &[e], d, true).unwrap_or_else(|x| panic!("{what}: {x:?}"));
                    assert_eq!(counts(&out), [13, 30, 19], "{what}");
                    let want = vol(&b) - at.section(s, drop, d, true) * at.length(s, drop);
                    assert_solid(&out, want, &what);
                }
            }
        }
    }
    // the pin's volumes, world frame
    let at = At::world();
    for (variant, r, s, d, pin) in [
        (1, 50.0, 1.5, 2.0, 22_380.566_800_487),
        (1, 200.0, 1.2, 2.5, 26_684.511_172_178),
        (3, 50.0, 1.5, 2.5, 29_190.345_917_117),
        (3, 200.0, 1.5, 2.0, 26_575.399_262_474),
    ] {
        let b = at.curved([s, 0.25], 2.0, variant, r);
        let out = blended(&b, &[at.edge(&b, [s, 0.25], 2.0, 1, 1.0)], d, true).unwrap();
        assert!(
            (vol(&out) - pin).abs() < 1e-8,
            "variant {variant} radius {r} lean {s} size {d}: {}",
            vol(&out)
        );
    }
}

/// Row PF1997 (LB54's variant 2): the upright's end face a cylinder through the end vertex
/// (axis along `y` through the end's foot line). The rails reach it first, so the round ends
/// on the curved end face alone, cut by its surface continued (the pin's open end): the
/// region is cut past the vertex and less the solid cylinder (`crease::end_wall`). It was
/// refused `Crowded`. The pin builds it (pin probe, 303f928276, valid at Level2): radius 50,
/// lean 1.5, drop 2, size 2.
#[test]
fn a_curved_end_face_at_the_short_end() {
    for at in [At::world(), At::turned()] {
        let b = at.curved([1.5, 0.25], 2.0, 2, 50.0);
        let e = at.edge(&b, [1.5, 0.25], 2.0, 1, 1.0);
        let out = blended(&b, &[e], 2.0, true).unwrap();
        assert_eq!(counts(&out), [13, 30, 19]);
        assert!(
            (vol(&out) - 21_390.552_053_438).abs() < 1e-8,
            "{}",
            vol(&out)
        );
    }
}

/// Row PF1984: the back leaning in (lean -0.25, drop 4), its edge rounded 1. The round ends on
/// the upright's end plane `x = 10`, the wall squarer to the edge, and takes the prism between
/// `x = 10` and `x = 14` (0.814222323155). The pin ends it on the upright's back `y = 17.9`
/// instead, carried down below the top (`bug:blend-end-wall-by-order-round-the-vertex`): it
/// takes 0.714570823 (pin probe, 303f928276) and leaves the round's part across that plane
/// standing, a square edge along the chamfer from the corner to (13.416, 17.9, 25.584).
///
/// The upright's back bowed out or in (radius 50 or 200, row LB54) is the same body at and
/// below the top, and its tangent plane at the corner is `y = 17.9`: the round ends on
/// `x = 10` the same, beside the curved back (`free_cap::walls`). The free cap square to the
/// edge took 0.836426536 there before. The pin takes 0.721486513 bowed out at radius 50, and
/// refuses it bowed in (`ExecutiveStepFailed`).
#[test]
fn a_back_leaning_in_ends_its_round_on_the_squarer_wall() {
    for at in [At::world(), At::turned()] {
        for (variant, r) in [(0, 0.0), (1, 50.0), (1, 200.0), (3, 50.0), (3, 200.0)] {
            let what = format!("lean -0.25 variant {variant} radius {r}");
            let b = if variant == 0 {
                at.body([-0.25, 0.25], 4.0)
            } else {
                at.curved([-0.25, 0.25], 4.0, variant, r)
            };
            let e = at.edge(&b, [-0.25, 0.25], 4.0, 1, 1.0);
            let out = blended(&b, &[e], 1.0, true).unwrap_or_else(|x| panic!("{what}: {x:?}"));
            assert_eq!(counts(&out), [13, 30, 19], "{what}");
            let removed = at.section(-0.25, 4.0, 1.0, true) * at.length(-0.25, 4.0);
            assert!((removed - 0.814_222_323_155).abs() < 1e-9, "{removed}");
            assert_solid(&out, vol(&b) - removed, &what);
        }
    }
}

/// An end face's surface through the end's foot line ([`At::ended`]).
#[derive(Clone, Copy, Debug)]
enum EndFace {
    /// A cone whose ruling the foot line is, its apex behind the back: the upright is its
    /// solid (convex end face) or the block less it (concave).
    Cone { convex: bool },
    /// A cylinder of radius `r` along `y` past the end: the block less it (concave).
    Bore { r: f64 },
    /// A torus about an upright axis, of tube radius [`TUBE`] and core radius `major`, through
    /// the end vertex square to `x`: on its outer side, the block less it (concave), or on
    /// its inner, saddle-shaped side, the block in it (convex).
    Torus { saddle: bool, major: f64 },
}

/// The torus end face's tube radius ([`EndFace::Torus`]).
const TUBE: f64 = 50.0;

/// The cone's half-angle and its apex's distance behind the back ([`EndFace::Cone`]).
const CONE_HALF: f64 = PI / 6.0;
const CONE_APEX: f64 = 100.0;

/// Row PF2014: PF1997's end face as a cone (convex or concave) or a concave cylinder through
/// the end's foot line. The rails reach it first, so the round ends on its surface
/// continued: the region less the solid cone, or kept inside the solid cone or cylinder
/// (`crease_end`). They were refused `Crowded` (`end_wall` took a convex cylinder only). The
/// pin builds each, valid (pin probe, 303f928276, `fillet_edges`, Level2), removing the
/// volumes below; scx's agree to 1e-9 in the world frame and turned.
#[test]
fn a_cone_or_a_bore_as_the_end_face_at_the_short_end() {
    let cases = [
        (
            EndFace::Cone { convex: true },
            2.0,
            30.396_535_294_414,
            [13, 30, 19],
        ),
        (
            EndFace::Cone { convex: true },
            2.5,
            47.584_068_582_240,
            [13, 30, 19],
        ),
        (
            EndFace::Cone { convex: false },
            2.0,
            30.181_812_412_204,
            [14, 33, 21],
        ),
        (
            EndFace::Cone { convex: false },
            2.5,
            47.064_490_794_251,
            [14, 33, 21],
        ),
        (
            EndFace::Bore { r: 50.0 },
            2.0,
            30.159_514_053_943,
            [14, 33, 21],
        ),
        (
            EndFace::Bore { r: 50.0 },
            2.5,
            47.006_882_953_545,
            [14, 33, 21],
        ),
    ];
    for at in [At::world(), At::turned()] {
        for (end, d, pin, want) in cases {
            let what = format!("{end:?} size {d}");
            let b = at.ended([1.5, 0.25], 2.0, end);
            let e = at.edge(&b, [1.5, 0.25], 2.0, 1, 1.0);
            let out = blended(&b, &[e], d, true).unwrap_or_else(|x| panic!("{what}: {x:?}"));
            assert_eq!(counts(&out), want, "{what}");
            let removed = vol(&b) - vol(&out);
            assert!(
                (removed - pin).abs() < 1e-9,
                "{what}: {removed} against {pin}"
            );
            // a valid solid (`assert_solid`'s crossing read unrolls planes and cylinders only)
            let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
            assert_eq!(class, Class::Solid, "{what}");
        }
    }
}

/// Gauss-Legendre nodes and weights on `[0, 1]`, `n` of them (Newton on the Legendre
/// polynomial's roots).
fn gauss(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let k = k as f64;
                    (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
                }
                dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / dp;
                x -= dx;
                if dx.abs() < 1e-16 {
                    break;
                }
            }
            (0.5 * (1.0 - x), 1.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

impl At {
    /// What a round of `d` on the back edge takes when the end face at the end vertex is the
    /// zero set of `inside` (negative inside the solid the region is kept in, [`EndFace`]'s
    /// bore-like faces), in the world frame: the integral over the section of each line's
    /// length along the edge, from where it crosses the surface to the slab's end `x = X +
    /// out`. That is the prism's take (the section's area by the edge's length) plus the
    /// integral of each line's length from the plane `x = X` back to the surface (found by
    /// bisection, the surface square to `x` at the vertex). The section is integrated in polar
    /// form about the edge, out to the round's arc, by Gauss-Legendre in both.
    fn end_take(&self, s: f64, drop: f64, d: f64, inside: impl Fn(Point3) -> f64) -> f64 {
        let [a, b] = self.normals(s, drop);
        let len = self.length(s, drop);
        let u = Vec3::new(self.out, -s * drop, -drop) * (1.0 / len);
        let foot = |n: Vec3, other: Vec3| {
            let w = n.cross(u);
            if w.dot(other) > 0.0 { -w } else { w }
        };
        let (p, q) = (foot(a, b), foot(b, a));
        let open = p.dot(q).acos();
        let pq = q - p * p.dot(q);
        let pq = pq * (1.0 / pq.length());
        let axis = (p + q) * (1.0 / (p + q).length());
        let centre = axis * (d / (0.5 * open).sin());
        let v = Point3::new(X, Y[1], TOP);
        let nodes = gauss(40);
        let mut gap = 0.0;
        for &(sp, wp) in &nodes {
            // the arc meets each side at its tangent: the reach there goes as the root of the
            // angle, so the angle is taken flat at both ends
            let phi = open * 0.5 * (1.0 - (PI * sp).cos());
            let dphi = open * 0.5 * PI * (PI * sp).sin();
            let w = p * phi.cos() + pq * phi.sin();
            let wc = w.dot(centre);
            let reach = wc - (wc * wc - centre.dot(centre) + d * d).sqrt();
            for &(sr, wr) in &nodes {
                let o = v + w * (reach * sr);
                let tx = (X - o.x) / u.x;
                // the crossing: outside the solid before the plane by 3, inside after it by 3
                let (mut lo, mut hi) = (tx - 3.0, tx + 3.0);
                assert!(inside(o + u * lo) > 0.0 && inside(o + u * hi) < 0.0);
                for _ in 0..200 {
                    let mid = 0.5 * (lo + hi);
                    if inside(o + u * mid) > 0.0 {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                gap += wp * wr * (tx - 0.5 * (lo + hi)) * reach * sr * reach * dphi;
            }
        }
        self.section(s, drop, d, true) * len + gap
    }
}

/// Row PF2014, slice 2: PF1997's end face as a torus about an upright axis, the bore's tube
/// of radius 50 bent round a core circle of radius 100 or 200 ([`EndFace::Torus`]): on its
/// outer side the body less it (concave). The rails reach it first, so the round ends on its
/// surface continued: the region kept inside the torus, which over the region (on the tube's
/// outer half) is its convex hull (`crease_end`). It was refused `Crowded` (`end_wall` took
/// cylinders, cones and spheres only).
///
/// **Truth**: the integral of each section line's length from the torus to the slab's end
/// ([`At::end_take`]), checked on the bore against the pin's volumes. The pin's own bodies
/// here are wrong (its Boolean of the block with the torus is off by about 1000 of 22500,
/// pin probe 303f928276; docs/12 `torus-block-boolean-volume`), so its rounds on them are not
/// a check. Turned, scx's volume is the world frame's to 1e-9.
///
/// On the tube's inner (saddle) side the torus is not convex there, and the end stays
/// `Crowded`.
#[test]
fn a_torus_as_the_end_face_at_the_short_end() {
    let world = At::world();
    // the quadrature, against the pin's bore volumes
    let bore = |p: Point3| (p.x - X - 50.0).hypot(p.z - TOP) - 50.0;
    for (d, pin) in [(2.0, 30.159_514_053_943), (2.5, 47.006_882_953_545)] {
        let take = world.end_take(1.5, 2.0, d, bore);
        assert!((take - pin).abs() < 1e-9, "bore {d}: {take} against {pin}");
    }
    for major in [100.0, 200.0] {
        let torus = |p: Point3| {
            let rho = (p.x - X - TUBE - major).hypot(p.y - Y[1]);
            (rho - major).hypot(p.z - TOP) - TUBE
        };
        for d in [2.0, 2.5] {
            let what = format!("torus {major} size {d}");
            let want = world.end_take(1.5, 2.0, d, torus);
            let mut world_take = None;
            for at in [At::world(), At::turned()] {
                let end = EndFace::Torus {
                    saddle: false,
                    major,
                };
                let b = at.ended([1.5, 0.25], 2.0, end);
                let e = at.edge(&b, [1.5, 0.25], 2.0, 1, 1.0);
                let out = blended(&b, &[e], d, true).unwrap_or_else(|x| panic!("{what}: {x:?}"));
                assert_eq!(counts(&out), [14, 35, 23], "{what}");
                let removed = vol(&b) - vol(&out);
                assert!(
                    (removed - want).abs() < 1e-9,
                    "{what}: {removed} against {want}"
                );
                let first = *world_take.get_or_insert(removed);
                assert!((removed - first).abs() < 1e-9, "{what}: turned {removed}");
                let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
                assert_eq!(class, Class::Solid, "{what}");
            }
        }
    }
    let end = EndFace::Torus {
        saddle: true,
        major: 200.0,
    };
    let b = world.ended([1.5, 0.25], 2.0, end);
    let e = world.edge(&b, [1.5, 0.25], 2.0, 1, 1.0);
    assert!(matches!(
        blended(&b, &[e], 2.0, true),
        Err(InsertError::Unrolled {
            why: RollWhy::Crowded { .. },
            ..
        })
    ));
}
