// Written for solidcorex. Apache-2.0.
//! A plane cut that stops exactly where a cone's or a ball's rim reaches it (row PF8475): the
//! wall ends in two points that meet. Joined elsewhere, each is taken back to a vertex of its
//! own, recorded and warned; where the contact alone holds the two parts, it stays.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::panic
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Removal, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::{Finding, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_testkit::bodies::made;

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}

fn block(lo: [f64; 3], hi: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    made::block(&at(lo[0], lo[1], lo[2]), size, cx.doc)
        .unwrap()
        .body
}

/// The two holes about the upright line through `(22, 10)`: a cone of radius 1 at the plate's
/// bottom and 2 at its top, a ball of radius 3 at half its height.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Hole {
    Cone,
    Ball,
}

impl Hole {
    fn tool(self, cx: &mut Cx<'_>) -> Brep {
        let mm = Length::from_mm;
        match self {
            Self::Cone => {
                made::cone(&at(22., 10., -1.), [mm(0.8), mm(2.2)], mm(7.), cx.doc).map(|m| m.body)
            }
            Self::Ball => made::sphere(&at(22., 10., 2.5), mm(3.), cx.doc).map(|m| m.body),
        }
        .unwrap()
    }

    fn radius_squared(self, z: f64) -> f64 {
        match self {
            Self::Cone => (1. + 0.2 * z) * (1. + 0.2 * z),
            Self::Ball => 9. - (z - 2.5) * (z - 2.5),
        }
    }

    /// Its least radius in the plate, and at how many rims it is reached.
    fn rim(self) -> (f64, usize) {
        match self {
            Self::Cone => (1., 1),
            Self::Ball => (sqrt(2.75), 2),
        }
    }

    /// The hole's volume in the plate between the planes `u = a` and `u = b` off its axis: each
    /// level's strip of the disc in closed form, Simpson's rule over the height, taken in
    /// `z = 5 (3 w^2 - 2 w^3)` so the strip's ends at the rims are smooth.
    fn between(self, a: f64, b: f64) -> f64 {
        let strip = |r2: f64, u: f64| {
            let r = sqrt(r2);
            let u = u.clamp(-r, r);
            u * sqrt((r2 - u * u).max(0.)) + r2 * scx_num::fmath::asin((u / r).clamp(-1., 1.))
        };
        let n = 4000;
        let level = |i: i32| {
            let w = f64::from(i) / f64::from(n);
            let r2 = self.radius_squared(5. * w * w * (3. - 2. * w));
            (strip(r2, b) - strip(r2, a)) * 30. * w * (1. - w)
        };
        let sum: f64 = (0..=n)
            .map(|i| {
                level(i)
                    * if i == 0 || i == n {
                        1.
                    } else if i % 2 == 1 {
                        4.
                    } else {
                        2.
                    }
            })
            .sum();
        sum / (3. * f64::from(n))
    }
}

struct Cut {
    body: Brep,
    warned: usize,
}

fn cut(a: &Brep, b: &Brep, op: BooleanOp, cx: &mut Cx<'_>) -> Cut {
    let done = boolean(a, b, op, cx).unwrap();
    let opened = |w: &&Warning| {
        matches!(
            w.kind,
            WarningKind::FeatureRemoved {
                how: Removal::Opened
            }
        )
    };
    Cut {
        warned: done.report.warnings.iter().filter(opened).count(),
        body: done.body,
    }
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The vertices the full check finds pinched; nothing else may be found or left undecided.
fn pinches(b: &Brep, what: &str, cx: &mut Cx<'_>) -> usize {
    let c = scx_check::check(b, cx, Scope::Full).unwrap();
    assert!(c.undecided.is_empty(), "{what}: {c:?}");
    assert!(
        c.list
            .iter()
            .all(|f| matches!(f, Finding::VertexNotManifold { pieces: 2, .. })),
        "{what}: {c:?}"
    );
    c.list.len()
}

fn solids(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

fn each(ask: impl Fn(Hole, Proofs, &mut Cx<'_>)) {
    let doc = Document::default();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for hole in [Hole::Cone, Hole::Ball] {
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            ask(hole, proofs, &mut cx);
        }
    }
}

#[test]
fn a_wall_ending_in_two_points_at_a_rim_is_opened_in_every_order() {
    each(|hole, proofs, cx| {
        let (rim, rims) = hole.rim();
        let stock = block([0., 0., 0.], [30., 20., 5.], cx);
        let tool = hole.tool(cx);
        for off in [0., -1e-9] {
            let end = 22. - rim + off;
            let truth = 3000. - (end - 8.) * 30. - hole.between(off - rim, 4.);
            let pocket = block([8., 7., -1.], [end, 13., 6.], cx);
            let bored = cut(&stock, &tool, BooleanOp::Subtract, cx).body;
            let pocketed = cut(&stock, &pocket, BooleanOp::Subtract, cx).body;
            let around = block([-1., -1., -2.], [31., 21., 7.], cx);
            let around = cut(&around, &pocket, BooleanOp::Subtract, cx).body;
            for (name, a, b, op) in [
                ("hole first", &bored, &pocket, BooleanOp::Subtract),
                ("pocket first", &pocketed, &tool, BooleanOp::Subtract),
                ("intersected", &bored, &around, BooleanOp::Intersect),
                ("intersected, turned", &around, &bored, BooleanOp::Intersect),
            ] {
                let what = format!("{hole:?} {:?} {off:e} {name}", proofs);
                let out = cut(a, b, op, cx);
                assert_eq!(pinches(&out.body, &what, cx), 0, "{what}");
                scx_check::contract(&out.body, cx, scx_check::Contacts::Manifold).unwrap();
                assert_eq!((out.warned, solids(&out.body)), (rims, 1), "{what}");
                let v = volume(&out.body);
                assert!((v - truth).abs() < 1e-6, "{what}: {v} for {truth}");
                let removed: Vec<_> = out
                    .body
                    .removed()
                    .iter()
                    .filter(|r| r.how == Removal::Opened)
                    .collect();
                assert_eq!(removed.len(), rims, "{what}");
                // each end taken back by s, no wider or higher there than the zone
                let s = 2. * sqrt(1e-5 * rim);
                assert!(removed.iter().all(|r| r.bound < 8. * s * 1e-10), "{what}");
            }
        }
    });
}

#[test]
fn two_posts_held_by_the_contact_alone_keep_it() {
    each(|hole, proofs, cx| {
        let (rim, rims) = hole.rim();
        let (near, far) = (22. - rim, 22.5);
        let truth = (far - near) * 50. - hole.between(-rim, 0.5);
        let tool = hole.tool(cx);
        let slab = block([near, 5., 0.], [far, 15., 5.], cx);
        // The far side is cut first, so the contact comes when nothing else joins the posts.
        let wide = block([10., 5., 0.], [far, 15., 5.], cx);
        let wide = cut(&wide, &tool, BooleanOp::Subtract, cx).body;
        let rest = block([9., 4., -1.], [near, 16., 6.], cx);
        for (name, a, b, op) in [
            ("hole last", &slab, &tool, BooleanOp::Subtract),
            ("plane last", &wide, &rest, BooleanOp::Subtract),
            ("intersected", &wide, &slab, BooleanOp::Intersect),
            ("intersected, turned", &slab, &wide, BooleanOp::Intersect),
        ] {
            let what = format!("{hole:?} {:?} {name}", proofs);
            let out = cut(a, b, op, cx);
            assert_eq!(pinches(&out.body, &what, cx), rims, "{what}");
            assert_eq!((out.warned, solids(&out.body)), (0, 2), "{what}");
            let v = volume(&out.body);
            assert!((v - truth).abs() < 1e-6, "{what}: {v} for {truth}");
        }
    });
}

/// The posts as a hollow: two spaces that meet at a point inside material. Nothing there is thin
/// material, and nothing is taken away.
#[test]
fn two_hollows_that_meet_at_a_point_are_left() {
    each(|hole, proofs, cx| {
        let (rim, rims) = hole.rim();
        let (near, far) = (22. - rim, 22.5);
        let slab = block([near, 5., 0.], [far, 15., 5.], cx);
        let tool = hole.tool(cx);
        let posts = cut(&slab, &tool, BooleanOp::Subtract, cx).body;
        let around = block([15., 0., -5.], [30., 20., 10.], cx);
        let what = format!("{hole:?} {:?} hollow", proofs);
        let out = cut(&around, &posts, BooleanOp::Subtract, cx);
        assert_eq!(pinches(&out.body, &what, cx), rims, "{what}");
        assert_eq!(out.warned, 0, "{what}");
        let truth = 4500. - (far - near) * 50. + hole.between(-rim, 0.5);
        let v = volume(&out.body);
        assert!((v - truth).abs() < 1e-6, "{what}: {v} for {truth}");
    });
}
