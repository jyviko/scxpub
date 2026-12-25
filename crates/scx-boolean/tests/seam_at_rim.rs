// Written for solidcorex. Apache-2.0.
//! A ball less one flat whose rim comes near the ball's seam and turns back there (PF8530). The
//! ball is smooth across its seam, so between the seam and the rim lies a piece of the ball as
//! wide as the rim runs past the seam: where that is over the resolution the seam crosses the
//! rim twice, or not at all where the rim stops short, though the seam comes no farther than the
//! resolution from the flat's plane.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, sphere};

/// The ball's radius, and how far from its centre the flat is.
const R: f64 = 11.0;
const FLAT: f64 = 9.5;

/// The ball about `o`, its seam at `+x`; as a net where `net`.
fn ball(o: Point3, net: bool) -> Brep {
    let doc = Document::default();
    let at = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
    let ball = sphere(&at, Length::from_mm(R), &doc).unwrap().body;
    if !net {
        return ball;
    }
    let f = ball.faces().next().unwrap();
    let whole = Extent2d::from_corners(Point2::ORIGIN, Point2::new(1.0, 1.0)).unwrap();
    let image = f.surface().to_nurbs(&whole).unwrap();
    let f = f.id();
    let mut d = ball.edit();
    d.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(image));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    d.write_pcurves_fitting(f, &doc, Proofs::Prove, &mut budget, &stop)
        .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// `ball` less what lies past the plane square to `n`, [`FLAT`] from its centre `o`: its volume
/// and how many edges it has, held to the contract and the Full check; a refusal as it is.
fn cut(
    ball: &Brep,
    o: Point3,
    n: Vec3,
    (proofs, promotes): (Proofs, bool),
    of: &str,
) -> Result<(f64, usize), BooleanError> {
    let mm = Length::from_mm;
    let doc = Document::default();
    let x = *n.cross(Vec3::Y).normalized().unwrap();
    let y = n.cross(x);
    let corner = o + n * FLAT - x * 20.0 - y * 20.0;
    let at = Frame::new(corner, n, x).unwrap();
    let tool = block(&at, [mm(40.0), mm(40.0), mm(20.0)], &doc)
        .unwrap()
        .body;
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promotes);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(ball, &tool, BooleanOp::Subtract, &mut cx)?;
    scx_check::contract(&done.body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{of}: contract {e:?}"));
    let full = scx_check::check(&done.body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(full.list.is_empty(), "{of}: {:?}", full.list);
    assert!(full.undecided.is_empty(), "{of}: {:?}", full.undecided);
    assert_eq!(done.body.faces().count(), 2, "{of}");
    let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
    let volume = scx_mass::volume(
        &done.body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    );
    Ok((volume.unwrap().value, done.body.edges().count()))
}

/// `k` is how far the rim runs past the seam, in half resolutions; below 0 it stops short of it.
/// From 2 on to 3.97 the seam dips through the flat's plane by less than the resolution, and the
/// one vertex made there stood farther than the resolution from the rim: the cut was refused.
#[test]
fn a_flat_whose_rim_passes_the_seam_a_little_cuts_it_twice_or_not_at_all() {
    // the angle at the centre from the flat's axis to its rim
    let half = (FLAT / R).acos();
    let depth = R - FLAT;
    let want = 4.0 / 3.0 * PI * R * R * R - PI * depth * depth * (3.0 * R - depth) / 3.0;
    let all = [
        -10.0, -3.0, -2.1, -2.0, 0.0, 2.0, 2.1, 3.0, 3.9, 4.0, 10.0_f64,
    ];
    let few = [-3.0, 0.0, 2.5];
    for (o, net, ks, tilts) in [
        (Point3::ORIGIN, false, &all[..], &[0.0, 0.6][..]),
        (Point3::new(300.0, -200.0, 100.0), false, &few, &[0.6]),
        (Point3::ORIGIN, true, &few, &[0.0]),
    ] {
        let whole = ball(o, net);
        for &k in ks {
            let (sn, cs) = (half - k * 1e-5 / (2.0 * R)).sin_cos();
            for side in [1.0, -1.0] {
                // turned about y, the place is higher up the seam
                for tilt in tilts {
                    let (st, ct) = f64::sin_cos(*tilt);
                    let n = Vec3::new(cs * ct, side * sn, cs * st);
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        let of = format!("{o:?} net {net} k {k} side {side} {tilt} {proofs:?}");
                        let (volume, edges) = cut(&whole, o, n, (proofs, true), &of)
                            .unwrap_or_else(|e| panic!("{of}: {e:?}"));
                        assert!((volume - want).abs() <= 1e-8, "{of}: {volume} not {want}");
                        // The seam's parts, the rim's, and a point at each pole.
                        let parts = if k > 2.0 {
                            6
                        } else if k < -2.0 {
                            4
                        } else {
                            5
                        };
                        assert_eq!(edges, parts, "{of}");
                    }
                }
            }
        }
    }
}

/// With geometry promotion off (PF6194) a net is not asked as the ball it is: the general
/// intersector's one touch stands, and the cut is right or refused by name. An analytic ball is no
/// promotion and is cut as ever.
#[test]
fn a_net_ball_is_not_read_as_a_ball_where_nothing_is_promoted() {
    let o = Point3::ORIGIN;
    let depth = R - FLAT;
    let want = 4.0 / 3.0 * PI * R * R * R - PI * depth * depth * (3.0 * R - depth) / 3.0;
    for k in [-3.0, 0.0, 2.5] {
        let (sn, cs) = ((FLAT / R).acos() - k * 1e-5 / (2.0 * R)).sin_cos();
        let n = Vec3::new(cs, sn, 0.0);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for net in [false, true] {
                let of = format!("net {net} k {k} {proofs:?}");
                match cut(&ball(o, net), o, n, (proofs, false), &of) {
                    Ok((volume, edges)) => {
                        assert!((volume - want).abs() <= 1e-8, "{of}: {volume}");
                        // short of the seam the touch is the general intersector's
                        let short = if net { 5 } else { 4 };
                        let parts = [short, 5, 6][usize::from(k >= 0.0) + usize::from(k > 2.0)];
                        assert!(k > 2.0 && net || edges == parts, "{of}: {edges}");
                    }
                    Err(BooleanError::Unsupported(_)) if net && k > 2.0 => {}
                    Err(e) => panic!("{of}: {e:?}"),
                }
            }
        }
    }
}
