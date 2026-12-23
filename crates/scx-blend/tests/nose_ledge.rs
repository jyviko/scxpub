// Written for solidcorex. Apache-2.0.
//! PF6133, PF6134: a round that ends on a half-round nose's top line ends on the nose's tangent
//! plane there, a flat ledge, not on the nose's cylinder carried on into the block.
//!
//! **The body.** A block `x` 0..100, `y` 0..40, `z` 0..40, less a notch `y` 0..10, `z` 20..40,
//! leaves a lip `y` 0..10, `z` 0..20 at the front. The first round, `r1`, rounds the lip's two
//! outer edges (`y` 0 at `z` 0 and at `z` 20). The second, `r2`, rounds the vertical edge
//! between the end cap `x = 100` and the notch wall `y = 10`, which ends at `z = 20` on the lip.
//!
//! **Truth.** The second round's section is the quarter-round corner of area `k r2²`
//! (`k = 1 - π/4`), swept along its edge from `z = 20` to `z = 40`, and its end is the plane
//! `z = 20`: the lip's top face with a strip left (`r1 < 10`), and the nose's tangent plane
//! along its top line where the first round uses the top up (`r1 = 10`). Below `z = 20`
//! there is no face of the body in the round's footprint (`y > 10`), so nothing ends the round
//! lower. Each first round takes `k r1²` from the lip's 100-long edges. So the volume is
//! `140000 - 200 k r1² - 20 k r2²` up to `r2 = 30`, the end cap's width past the wall.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, EdgeOverflow, InsertError, Size, blend, blend_with};
use scx_bodyq::PointClass;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, RegionId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    with_settings(Settings::new(), f)
}

fn with_settings<T>(settings: Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// `1 - π/4`: a quarter-round corner's section over the radius squared.
const K: f64 = 1.0 - PI / 4.0;

/// The notched block: its `(y, z)` outline swept along `x` from 0 to 100, the lip `t` thick
/// and `h` tall.
fn notched(t: f64, h: f64) -> Brep {
    let pts = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 40.0],
        [t, 40.0],
        [t, h],
        [0.0, h],
    ];
    let p = |k: usize| Point2::new(pts[k % pts.len()][0], pts[k % pts.len()][1]);
    swept(
        (0..pts.len())
            .map(|k| Segment::line(p(k), p(k + 1)))
            .collect(),
    )
}

/// The 10 by 20 lip drawn with its nose as one half-round arc about `(y, z) = (10, 10)`: the
/// same solid as [`notched`] with both outer edges rounded 10, its nose one face.
fn arc_nosed() -> Brep {
    let p = |y: f64, z: f64| Point2::new(y, z);
    swept(vec![
        Segment::line(p(10.0, 0.0), p(40.0, 0.0)),
        Segment::line(p(40.0, 0.0), p(40.0, 40.0)),
        Segment::line(p(40.0, 40.0), p(10.0, 40.0)),
        Segment::line(p(10.0, 40.0), p(10.0, 20.0)),
        Segment::arc(p(10.0, 10.0), p(10.0, 20.0), p(10.0, 0.0), Sense::Forward),
    ])
}

/// The nose of one face (a sketch arc, row PF6137's control) ends on the same ledge: the same
/// solid as the two-face nose, the same end, at every size: from about 9 the end's rails run
/// on to the nose, and the round was cut there across the whole cylinder (row PF6137).
#[test]
fn a_one_face_nose_ends_on_the_same_ledge() {
    for r2 in [3.0, 9.0, 12.0, 20.0, 30.0] {
        let out = end_round(&arc_nosed(), 10.0, 20.0, r2).unwrap();
        let what = format!("arc nose r2 {r2}");
        assert_solid(&out, ledge(10.0, 20.0, 10.0, r2), REL, &what);
    }
}

/// The `(y, z)` outline `segs` swept along `x` from 0 to 100.
fn swept(segs: Vec<Segment>) -> Brep {
    swept_by(segs, 100.0)
}

/// The `(y, z)` outline `segs` swept along `x` from 0 to `len`.
fn swept_by(segs: Vec<Segment>, len: f64) -> Brep {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| {
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        scx_make::extrude(&region, &frame, Span::new(mm(0.0), mm(len)), cx)
            .unwrap()
            .body
    })
}

/// The edge of `b` whose middle is nearest `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    b.edges()
        .map(|e| {
            let d = match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.min() + 0.5 * interval.length()) - p).length()
                }
                EdgeShape::Collapsed => f64::INFINITY,
            };
            (d, e.id())
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

fn round(b: &Brep, edges: &[EdgeId], r: f64) -> Result<Brep, InsertError> {
    round_with(Settings::new(), b, edges, r)
}

fn round_with(settings: Settings, b: &Brep, edges: &[EdgeId], r: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_settings(settings, |cx| blend(b, &[ask], cx)).map(|m| m.done.body)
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

/// The lip `t` by `h` with its outer edges rounded by `r1` (none at 0).
fn lip(t: f64, h: f64, r1: f64) -> Brep {
    let b = notched(t, h);
    if r1 == 0.0 {
        return b;
    }
    let edges = [edge_at(&b, [50.0, 0.0, 0.0]), edge_at(&b, [50.0, 0.0, h])];
    round(&b, &edges, r1).unwrap_or_else(|e| panic!("r1 {r1}: {e}"))
}

/// The second round, of the end cap's edge on the notch wall `y = t`.
fn end_round(b: &Brep, t: f64, h: f64, r2: f64) -> Result<Brep, InsertError> {
    let e = edge_at(b, [100.0, t, 0.5 * (h + 40.0)]);
    round(b, &[e], r2)
}

/// Asserts `b` a clean solid at `Scope::Full` whose volume is `want` within `rel`.
fn assert_solid(b: &Brep, want: f64, rel: f64, what: &str) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "{what}: {found:?}");
    assert_eq!(found.class, Class::Solid, "{what}");
    let v = vol(b);
    assert!(
        (v - want).abs() <= rel * want,
        "{what}: volume {v:.9} against {want:.9} ({:+.3e})",
        v - want
    );
}

/// The volume with a flat end at the lip's top: the notched block less `k r1²` along each of
/// the lip's two 100-long edges and `k r2²` along the end edge, `40 - h` long.
fn ledge(t: f64, h: f64, r1: f64, r2: f64) -> f64 {
    100.0 * (1600.0 - t * (40.0 - h)) - 200.0 * K * r1 * r1 - (40.0 - h) * K * r2 * r2
}

/// The relative volume tolerance: the bodies are analytic and their volume exact to rounding.
const REL: f64 = 1e-11;

/// The design, and sizes of the end round up to the end cap's width past the wall: the
/// ledge's volume, not the continued cylinder's (r2 9: 135353.911907, 6.396 mm³ less), and
/// built where the cylinder's end refused (r2 >= 10, row PF6134). The width itself and past it:
/// [`the_round_at_and_past_the_cap_s_width_ends_on_the_ledge`].
#[test]
fn the_round_on_a_full_nose_ends_on_its_tangent_plane() {
    let nose = lip(10.0, 20.0, 10.0);
    for r2 in [3.0, 9.0, 9.99, 10.0, 12.0, 20.0, 25.0, 29.99] {
        let out = end_round(&nose, 10.0, 20.0, r2).unwrap_or_else(|e| panic!("r2 {r2}: {e}"));
        assert_solid(&out, ledge(10.0, 20.0, 10.0, r2), REL, &format!("r2 {r2}"));
    }
    // t2 1220zzLT's numbers for the design and the row's two gates
    assert!((ledge(10.0, 20.0, 10.0, 9.0) - 135_360.308_292_653).abs() < 1e-6);
    assert!((ledge(10.0, 20.0, 10.0, 12.0) - 135_089.909_979).abs() < 1e-6);
    assert!((ledge(10.0, 20.0, 10.0, 20.0) - 133_991.148_575).abs() < 1e-6);
}

/// The local check the volume alone could miss: at `y = 14` the round reaches `x ≈ 98.48`,
/// and the cylinder run on would have dipped to `z ≈ 19.17` there. Just under the ledge is
/// stock, just over it the round took.
#[test]
fn stock_under_the_ledge_is_kept() {
    let out = end_round(&lip(10.0, 20.0, 10.0), 10.0, 20.0, 9.0).unwrap();
    let class = |p: Point3| {
        scx_bodyq::classify_point(&out, p, &mut Budget::unlimited(), &Stop::new()).unwrap()
    };
    let solid = |c: PointClass| matches!(c, PointClass::In(r) if r != RegionId::OUTSIDE);
    assert!(
        solid(class(Point3::new(99.0, 14.0, 19.5))),
        "under the ledge"
    );
    assert!(
        !solid(class(Point3::new(99.0, 14.0, 20.5))),
        "over the ledge"
    );
}

/// One law either side of the full round: a lip rounded 9.99 keeps a strip of its top on the
/// plane `z = 20` and the round ends on it (both kernels), the full round ends on the same
/// plane; a first round past `h/2` does not fit the lip.
#[test]
fn the_same_end_either_side_of_the_full_round() {
    for r1 in [9.99, 10.0] {
        let out = end_round(&lip(10.0, 20.0, r1), 10.0, 20.0, 9.0).unwrap();
        assert_solid(&out, ledge(10.0, 20.0, r1, 9.0), REL, &format!("r1 {r1}"));
    }
    let b = notched(10.0, 20.0);
    let edges = [
        edge_at(&b, [50.0, 0.0, 0.0]),
        edge_at(&b, [50.0, 0.0, 20.0]),
    ];
    assert!(round(&b, &edges, 10.001).is_err(), "r1 10.001 fits");
}

/// Controls, each the ledge's law. A lip whose top the first round uses up while a strip of its
/// front is left (`r1 = t < h/2`): the round ends on the top round's tangent plane `z = h`. A
/// full front round under a strip of the top (`r1 = h/2 < t`): the cut by that strip, as
/// before. No first round: the cut by the lip's top, as before.
#[test]
fn controls_end_on_the_lip_s_top_plane() {
    for (t, h, r1) in [(10.0, 30.0, 10.0), (15.0, 20.0, 10.0), (10.0, 20.0, 0.0)] {
        let base = lip(t, h, r1);
        let sizes: &[f64] = if r1 == 0.0 {
            &[3.0, 9.0, 12.0, 20.0, 30.0]
        } else {
            &[3.0, 9.0]
        };
        for &r2 in sizes {
            let out = end_round(&base, t, h, r2)
                .unwrap_or_else(|e| panic!("t {t} h {h} r1 {r1} r2 {r2}: {e}"));
            let what = format!("t {t} h {h} r1 {r1} r2 {r2}");
            assert_solid(&out, ledge(t, h, r1, r2), REL, &what);
        }
    }
}

/// The section the end round takes, per unit length along its edge, on an end cap `w` wide
/// past the wall (`40 - t`): the quarter-round corner `k r²` up to `r = w`, where the rail on
/// the cap lands on its far edge (`x = 100`, `y = 40`). Past it the round overflows the cap as
/// a box's round wider than its face does and keeps the cap's far edge (row `PF3892`): the ball
/// stays tangent to the wall and runs along that edge, its centre `a = sqrt(r² - (r - w)²)` from the cap and
/// `r` from the wall, so it takes the region between the wall, the cap and that arc,
/// `a r - a (r - w) / 2 - r² asin(a / r) / 2` (the strip under the arc from the wall's foot to
/// the edge). Both kernels' box at `t` 10, no first round, `r2` 35: 134969.586786.
fn end_section(w: f64, r: f64) -> f64 {
    if r <= w {
        return K * r * r;
    }
    let a = (r * r - (r - w) * (r - w)).sqrt();
    a * r - 0.5 * a * (r - w) - 0.5 * r * r * (a / r).asin()
}

/// The lip `t` by `h` rounded `r1` where the two rounds overlap on its front (`2 r1 > h`,
/// `r1 <= t`): each takes its corner `k r1²` and the two share the lens between their arcs over
/// `z` from `h - r1` to `r1`, `2 (r1 (r1 - h/2) - F(r1 - h/2))`, `F(u) = ∫₀ᵘ sqrt(r1² - s²) ds`.
fn crease_lip_area(h: f64, r1: f64) -> f64 {
    let u = r1 - 0.5 * h;
    let f = 0.5 * u * (r1 * r1 - u * u).sqrt() + 0.5 * r1 * r1 * (u / r1).asin();
    2.0 * K * r1 * r1 - 2.0 * (r1 * u - f)
}

/// The end round under `proofs`.
fn end_round_in(proofs: Proofs, b: &Brep, t: f64, h: f64, r2: f64) -> Result<Brep, InsertError> {
    let e = edge_at(b, [100.0, t, 0.5 * (h + 40.0)]);
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r2)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, &[ask], &mut cx).map(|m| m.done.body)
}

/// PF6378, PF6165: the round at the end cap's whole width past the wall and past it ends on
/// the same ledge, the one law at every size. At `r2 = 40 - t` the rail on the cap lands on its
/// far edge; past it the round keeps the cap's far edge as a box's round does ([`end_section`]). The
/// full nose (`t` 10, `h` 20, `r1` 10), Brett's lab report's lip (`t` 12, `h` 20, `r1` 12, the
/// two rounds of the lip meeting in a crease on its front: 27.99 built, 28 and past refused),
/// and the lip with no first round (the box's law, already built), each under Prove and Sample.
#[test]
fn the_round_at_and_past_the_cap_s_width_ends_on_the_ledge() {
    let cases: [(f64, f64, f64, &[f64]); 3] = [
        (10.0, 20.0, 10.0, &[29.99, 30.0, 31.0, 35.0]),
        (12.0, 20.0, 12.0, &[27.99, 28.0, 29.0, 30.0, 35.0]),
        (12.0, 20.0, 0.0, &[28.0, 29.0, 35.0]),
    ];
    for (t, h, r1, sizes) in cases {
        let base = lip(t, h, r1);
        let lip_area = if 2.0 * r1 > h {
            crease_lip_area(h, r1)
        } else {
            2.0 * K * r1 * r1
        };
        let v1 = 100.0 * (1600.0 - t * (40.0 - h)) - 100.0 * lip_area;
        assert_solid(&base, v1, REL, &format!("lip t {t} h {h} r1 {r1}"));
        for &r2 in sizes {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("t {t} h {h} r1 {r1} r2 {r2} {proofs:?}");
                let out =
                    end_round_in(proofs, &base, t, h, r2).unwrap_or_else(|e| panic!("{what}: {e}"));
                let want = v1 - (40.0 - h) * end_section(40.0 - t, r2);
                assert_solid(&out, want, REL, &what);
            }
        }
    }
    // the closed forms against both kernels' box (t 10, no first round, r2 35) and the
    // report's lip (t 12, h 20, r1 12: 129841.782851843, the closed form above checked by quadrature)
    assert!((140_000.0 - 20.0 * end_section(30.0, 35.0) - 134_969.586_786).abs() < 1e-6);
    let v1 = 136_000.0 - 100.0 * crease_lip_area(20.0, 12.0);
    assert!((v1 - 129_841.782_851_843).abs() < 1e-6);
}

/// Rolled past the cap's far edge ([`EdgeOverflow::RollPast`]) the ball keeps its quarter-round
/// corner on the cap continued, and the back face `y = 40` cuts it: the section taken is
/// `∫₀ʷ (r - sqrt(r² - (r - v)²)) dv`, on the same ledge.
#[test]
fn a_round_rolled_past_the_cap_ends_on_the_ledge_too() {
    let (t, h, r1, r2) = (10.0, 20.0, 10.0, 35.0_f64);
    let base = lip(t, h, r1);
    let ask = BlendAsk {
        edges: vec![edge_at(&base, [100.0, t, 0.5 * (h + 40.0)])],
        size: Size::Radius(mm(r2)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    };
    let out = with_cx(|cx| blend_with(&base, &[ask], &opts, cx))
        .unwrap()
        .done
        .body;
    let w = 40.0 - t;
    let under = |u: f64| 0.5 * u * (r2 * r2 - u * u).sqrt() + 0.5 * r2 * r2 * (u / r2).asin();
    let section = r2 * w - (under(r2) - under(r2 - w));
    let want = ledge(t, h, r1, 0.0) - (40.0 - h) * section;
    assert_solid(&out, want, REL, "rolled past, r2 35");
}

/// [`arc_nosed`] a thousand times the size, the nose's centre moved `dy` along `y` and its two
/// ends kept: the nose's tangent plane at its top line then climbs `dy / 10000` per unit of `y`.
/// One face, or two meeting along the nose's front line as [`lip`]'s two rounds do (`split`).
fn wide_nosed(dy: f64, split: bool) -> Brep {
    let p = |y: f64, z: f64| Point2::new(1000.0 * y, 1000.0 * z);
    let centre = Point2::new(10_000.0 + dy, 10_000.0);
    let front = Point2::new(centre.x - 10_000.0, 10_000.0);
    let mut segs = vec![
        Segment::line(p(10.0, 0.0), p(40.0, 0.0)),
        Segment::line(p(40.0, 0.0), p(40.0, 40.0)),
        Segment::line(p(40.0, 40.0), p(10.0, 40.0)),
        Segment::line(p(10.0, 40.0), p(10.0, 20.0)),
    ];
    if split {
        segs.push(Segment::arc(centre, p(10.0, 20.0), front, Sense::Forward));
        segs.push(Segment::arc(centre, front, p(10.0, 0.0), Sense::Forward));
    } else {
        segs.push(Segment::arc(
            centre,
            p(10.0, 20.0),
            p(10.0, 0.0),
            Sense::Forward,
        ));
    }
    swept_by(segs, 100_000.0)
}

/// PF6378 (t2 1221zzUT): the ledge is the nose's own tangent plane, not the plane square to the
/// edge. The nose's tangent plane at its top line is square to the edge to 8e-10 only, which
/// the end's class allows, and on a block 40 m wide it stands 2.4e-5 mm off the square one at
/// the round's far vertex, two and a half default zones: a round cut square there checks Full
/// clean and is wrong. The far vertex is on the tangent plane, `z = 20000 + slope (y - 10000)`,
/// on every route (short of the end cap's width, at it, past it with the far edge kept, and
/// rolled past), for both signs, and at `z = 20000` with no slope. The nose of one face is
/// t2's body; its round short of the cap's width is row PF6137's seam refusal, at any slope.
#[test]
fn a_wide_round_s_far_vertex_is_on_the_nose_s_own_tangent_plane() {
    let mut off = Vec::new();
    // the centre moved by a whole number of its spacing at 10000, so the slope is exact
    for (dy, split) in [8e-6, -8e-6, 0.0]
        .into_iter()
        .flat_map(|dy| [(dy, false), (dy, true)])
    {
        let moved = (10_000.0 + dy) - 10_000.0;
        let slope = moved / 10_000.0;
        let base = wide_nosed(dy, split);
        for (r2, law) in [
            (20_000.0, EdgeOverflow::KeepEdges),
            (30_000.0, EdgeOverflow::KeepEdges),
            (35_000.0, EdgeOverflow::KeepEdges),
            (35_000.0, EdgeOverflow::RollPast),
        ] {
            if !split && r2 < 30_000.0 {
                continue;
            }
            let what = format!("dy {dy} two faces {split} r2 {r2} {law:?}");
            let ask = BlendAsk {
                edges: vec![edge_at(&base, [100_000.0, 10_000.0, 30_000.0])],
                size: Size::Radius(mm(r2)),
                section: Section::Circle,
            };
            let opts = BlendOptions {
                edge_overflow: law,
                ..BlendOptions::default()
            };
            let out = match with_cx(|cx| blend_with(&base, &[ask], &opts, cx)) {
                Ok(m) => m.done.body,
                Err(e) => {
                    off.push(format!("{what}: refused, {e}"));
                    continue;
                }
            };
            let found = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
            if !found.is_clean() {
                off.push(format!("{what}: {found:?}"));
            }
            // the ledge's vertices: those about its height off the nose's top line
            let far = (10_000.0 + r2).min(40_000.0);
            let mut seen = 0;
            for p in out.vertices().map(scx_brep::Vertex::point) {
                if (p.z - 20_000.0).abs() > 1.0 || p.y < 10_001.0 {
                    continue;
                }
                let want = 20_000.0 + slope * (p.y - 10_000.0);
                if (p.y - far).abs() >= 1e-6 || (p.z - want).abs() >= 1e-6 {
                    off.push(format!(
                        "{what}: y {:.9} z {:.9}, want {far} {want:.9}",
                        p.y, p.z
                    ));
                }
                seen += 1;
            }
            // rolled past, the back face cuts the round before the cap's far edge: the ledge
            // keeps that corner and gains the cut's
            let most = if law == EdgeOverflow::RollPast { 2 } else { 1 };
            if seen != most {
                off.push(format!("{what}: {seen} far vertices"));
            }
        }
    }
    assert!(off.is_empty(), "off the ledge: {off:#?}");
}

/// Row PF6272 (the lab's `f2_10_nurbs`, `f2_12_nurbs`, `f2_20_nurbs`): the full nose as its exact
/// NURBS twin, every face its NURBS image, rounded with geometry promotion disabled so no face is
/// read as a plane or a cylinder. The twin is the same solid, so the round ends on the same ledge:
/// the nose's tangent plane is read from the NURBS surface itself (its normal along the top line
/// and its bend across it), not from a recognized cylinder.
#[test]
fn the_nurbs_nose_ends_on_the_same_ledge() {
    let nose = scx_bodyq::nurbs_twin(&lip(10.0, 20.0, 10.0), &[])
        .unwrap()
        .body;
    let settings = Settings::new().with_geometry_promotion_disabled(true);
    for r2 in [3.0, 10.0, 12.0, 20.0] {
        let e = edge_at(&nose, [100.0, 10.0, 30.0]);
        let out = round_with(settings, &nose, &[e], r2).unwrap_or_else(|e| panic!("r2 {r2}: {e}"));
        assert_solid(
            &out,
            ledge(10.0, 20.0, 10.0, r2),
            NURBS_REL,
            &format!("nurbs r2 {r2}"),
        );
    }
}

/// Row PF6272, the controls' NURBS twins (the lab's `ledge_9_99_nurbs`, `f1_5_f2_30_nurbs`,
/// `front_used_t15_h20_nurbs`, `none_f2_30_nurbs`): where the round ends on a strip of the
/// lip's top or front, that strip is a plane's exact NURBS image and the plan has no cap on it,
/// so the class is read over the whole face, which lies in the cap's plane to the resolution:
/// no ledge, the cut by the strip as on the analytic lip. A lip rounded 9.99 keeps a 0.02 strip
/// of its top. Sizes short of the end cap's width (r2 30 on the twin is row PF6166).
#[test]
fn the_nurbs_controls_end_on_the_lip_s_top_plane() {
    let settings = Settings::new().with_geometry_promotion_disabled(true);
    for (t, h, r1, r2) in [
        (10.0, 20.0, 9.99, 9.0),
        (10.0, 20.0, 5.0, 20.0),
        (15.0, 20.0, 10.0, 9.0),
        (10.0, 20.0, 0.0, 20.0),
    ] {
        let nose = scx_bodyq::nurbs_twin(&lip(t, h, r1), &[]).unwrap().body;
        let what = format!("nurbs t {t} h {h} r1 {r1} r2 {r2}");
        let e = edge_at(&nose, [100.0, t, 0.5 * (h + 40.0)]);
        let out = round_with(settings, &nose, &[e], r2).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_solid(&out, ledge(t, h, r1, r2), NURBS_REL, &what);
    }
}

/// Row PF6340 (Brett's lab report on `cylinder_out_of_nowhere`, the lab's `f2_8_nurbs`; the
/// design's `design_nurbs` at 9): the same NURBS nose and end round under both proof modes, at
/// the sizes below the nose radius where main 34cefa5645 refused `blend_finish` (the round ended
/// on the NURBS face itself, since the ledge class matched only a stored cylinder). Each builds
/// the analytic nose's ledge, `V0 - 200 k r1^2 - 20 k r2^2`.
#[test]
fn the_nurbs_nose_ends_on_the_ledge_in_both_modes() {
    let nose = scx_bodyq::nurbs_twin(&lip(10.0, 20.0, 10.0), &[])
        .unwrap()
        .body;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new()
            .with_geometry_promotion_disabled(true)
            .with_proofs(proofs);
        for r2 in [8.0, 9.0] {
            let e = edge_at(&nose, [100.0, 10.0, 30.0]);
            let what = format!("nurbs {proofs:?} r2 {r2}");
            let out =
                round_with(settings, &nose, &[e], r2).unwrap_or_else(|e| panic!("{what}: {e}"));
            assert_solid(&out, ledge(10.0, 20.0, 10.0, r2), NURBS_REL, &what);
        }
    }
    // the closed forms at 8 and 9 (the lab's f2_8 truth, t2 1220zzLT's design value)
    assert!((ledge(10.0, 20.0, 10.0, 8.0) - 135_433.272_917_098).abs() < 1e-6);
    assert!((ledge(10.0, 20.0, 10.0, 9.0) - 135_360.308_292_653).abs() < 1e-6);
}

/// The NURBS twin's relative volume tolerance: its faces are the exact rational images, and
/// its volume integral converges to the same value within this.
const NURBS_REL: f64 = 1e-9;
