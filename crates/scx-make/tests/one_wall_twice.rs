// Written for solidcorex. Apache-2.0.
//! PF6896: a union of two solids that have a stretch of one round wall in common, each with
//! its own copy of it, analytic and as NURBS twins, whose copies share a band.
//!
//! The pin's tests of the same shapes: `a_ring_joined_on_a_disc_overlapping_it_by_a_hair` and
//! the taller boss of `tangent_rollover`. Volumes and areas are the closed forms.
#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp
)]

use std::f64::consts::PI;

use scx_bodyq::nurbs_twin;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// The outline `outer` less `holes`, extruded over `z`, `x` along the world's from `at`.
fn extruded(outer: Vec<Segment>, holes: Vec<Vec<Segment>>, at: f64, z: [f64; 2]) -> Brep {
    let d = Document::default();
    let r = Region::new(outer, holes, d.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(at, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let span = Span::new(Length::from_mm(z[0]), Length::from_mm(z[1]));
    extrude(&r, &frame, span, &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

/// The circle of radius `r` about the origin, its seam at the angle `seam`.
fn circle(r: f64, seam: f64, sense: Sense) -> Vec<Segment> {
    let at = Point2::new(r * fmath::cos(seam), r * fmath::sin(seam));
    vec![Segment::circle_seamed_at(Point2::new(0.0, 0.0), r, at, sense).unwrap()]
}

/// The union of `a` and `b` builds Full clean with the volume and the area `want`, on the
/// bodies as made and on their NURBS twins, under Prove and Sample.
fn joins(what: &str, a: &Brep, b: &Brep, want: [f64; 2]) {
    let twin = |x: &Brep| nurbs_twin(x, &[]).unwrap().body;
    for (form, a, b) in [("own", a.clone(), b.clone()), ("twin", twin(a), twin(b))] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = boolean(&a, &b, BooleanOp::Union, &mut cx)
                .unwrap_or_else(|e| panic!("{what}, {form}, {proofs:?}: {e:?}"))
                .body;
            let report = scx_check::check(&got, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(
                report.list.is_empty() && report.undecided.is_empty(),
                "{what}, {form}, {proofs:?}: {report:?}"
            );
            let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
            let m = mass(
                &got,
                &spec,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            for (name, got, want) in [("volume", m.volume, want[0]), ("area", m.area, want[1])] {
                assert!(
                    (got - want).abs() <= 1e-9 * want,
                    "{what}, {form}, {proofs:?}: {name} {got} vs {want}"
                );
            }
        }
    }
}

/// A ring on a disc of its outer radius, sunk into it by 0.02 (`pt-384cedd8ccd0cded`).
#[test]
fn a_ring_sunk_a_hair_into_a_disc_of_its_radius_joins_it() {
    let (r, ri, h, rh, sunk) = (10.0, 7.0, 8.0, 9.0, 0.02);
    let up = rh - sunk;
    let want = [
        PI * r * r * h + PI * (r * r - ri * ri) * up,
        2.0 * PI * r * r + 2.0 * PI * r * (h + up) + 2.0 * PI * ri * up,
    ];
    for at in [0.0, 2000.0] {
        for seam in [0.0, 0.5 * PI, 1.0] {
            let disc = extruded(circle(r, 0.0, Sense::Forward), vec![], at, [0.0, h]);
            let ring = extruded(
                circle(r, seam, Sense::Forward),
                vec![circle(ri, seam, Sense::Reversed)],
                at,
                [h - sunk, h + up],
            );
            joins(&format!("ring at {at}, seam {seam}"), &disc, &ring, want);
        }
    }
}

/// A boss of radius 18, 20 tall, on the round end of a plate 5 thick: the end's half cylinder
/// is the lower part of the boss's wall (`pt-08838a7e14f71445`, `pt-cfb58fcc71e16979`).
#[test]
fn a_boss_on_the_round_end_of_a_plate_joins_it() {
    let (r, long, thick, tall) = (18.0, 54.0, 5.0, 20.0);
    let p = Point2::new;
    let flat = 2.0 * r * long + 0.5 * PI * r * r;
    let want = [
        flat * thick + PI * r * r * (tall - thick),
        2.0 * flat + (2.0 * long + 2.0 * r + PI * r) * thick + 2.0 * PI * r * (tall - thick),
    ];
    for at in [0.0, 2000.0] {
        let plate = extruded(
            vec![
                Segment::arc(p(0.0, 0.0), p(0.0, r), p(0.0, -r), Sense::Forward),
                Segment::line(p(0.0, -r), p(long, -r)),
                Segment::line(p(long, -r), p(long, r)),
                Segment::line(p(long, r), p(0.0, r)),
            ],
            vec![],
            at,
            [0.0, thick],
        );
        for seam in [0.0, 0.5 * PI, PI] {
            let boss = extruded(circle(r, seam, Sense::Forward), vec![], at, [0.0, tall]);
            joins(&format!("boss at {at}, seam {seam}"), &plate, &boss, want);
        }
    }
}
