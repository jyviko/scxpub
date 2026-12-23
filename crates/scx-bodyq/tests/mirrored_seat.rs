// Written for solidcorex. Apache-2.0.
//! The certified distance in a mirrored round cavity (row PF7298). A mirrored sphere's `v` runs
//! against its frame's axis; read along it, the cavity's wall was taken for the other half of its
//! ball. The distance here came out right even so, as the search met the nearest pair first; the
//! bound itself is tested in `contact/profile.rs`, and what it lost in scx-make's
//! `revolved_cup_contact`.
#![allow(clippy::unwrap_used, clippy::panic, missing_docs)]

use scx_bodyq::faces_contact;
use scx_brep::{Brep, Document, Face, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Aim;
use scx_testkit::bodies::made::{bowl, cylinder};

/// A half shell of inner radius 5 and outer 8, as made (open upward) and mirrored (open
/// downward), and a post of radius 3 through the opening along the same axis. Its rim is
/// `sqrt(3^2 + h^2)` from the ball's centre at the height `h` past it, so the post stands 5
/// less that off the wall: it touches at `h` 4.
#[test]
fn a_post_in_a_mirrored_bowl_is_as_near_its_wall_as_in_the_bowl() {
    let (doc, mm) = (Document::default(), Length::from_mm);
    let made = bowl(&Frame::WORLD, mm(5.0), mm(8.0), &doc).unwrap().body;
    let mut draft = made.edit();
    draft
        .transform(&Affine::reflection(Point3::ORIGIN, Vec3::Z).unwrap(), &doc)
        .unwrap();
    let mirrored = draft.finish(&doc).unwrap().0;
    let ids = |b: &Brep| -> Vec<FaceId> { b.faces().map(Face::id).collect() };
    for (what, bowl, into) in [("bowl", &made, -1.0), ("mirrored", &mirrored, 1.0)] {
        for h in [4.0, 3.5] {
            let want = 5.0 - (9.0_f64 + h * h).sqrt();
            let (z, x) = (Vec3::new(0.0, 0.0, -into), Vec3::X);
            let tip = Frame::new(Point3::new(0.0, 0.0, into * h), z, x).unwrap();
            let post = cylinder(&tip, mm(3.0), mm(20.0), &doc).unwrap().body;
            for (a, b) in [(bowl, &post), (&post, bowl)] {
                let mut budget = Budget::new(1 << 20);
                let aim = Aim::Width(1e-6);
                let g = faces_contact(a, &ids(a), b, &ids(b), aim, &mut budget, &Stop::new())
                    .unwrap_or_else(|e| panic!("{what} {h}: {e}"));
                assert!(
                    g.gap.lower() <= want + 1e-12 && want <= g.gap.upper() + 1e-12,
                    "{what} {h}: {want} against {:?}",
                    g.gap
                );
            }
        }
    }
}
