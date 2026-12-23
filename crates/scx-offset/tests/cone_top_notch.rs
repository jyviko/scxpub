// Written for solidcorex. Apache-2.0.
//! A cone's top face raised while a notch cut down from the top into its rim still reaches it
//! (row PF5711): the cone r 25 to 10 over 50 mm about z, the notch a cylinder r 1.2 about the
//! line x = 0, y = 10, cut from z = 40 up through the top. The notch ends where the cone's side
//! has drawn in to its far wall, `25 - 0.3 z = 10 - 1.2`, at z = 54; below that the top rises
//! with the notch still opening in it, by an arc of its wall that narrows from both ends. The
//! wall's own seam ends on that arc: the answer may not depend on where.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::Vec3;
use scx_offset::{Join, OffsetError, offset_faces};
use scx_surface::{Cone, Plane, Surface};

use crate::sc_b11::{cut, face_at, frame, mm, polygon, sound, vol, with_cx};

/// The cone less the notch, the tool's seam at `seam` degrees round from x.
fn notched_cone(seam: f64) -> Brep {
    let cone = with_cx(|cx| {
        let profile = polygon(&[[0.0, 0.0], [25.0, 0.0], [10.0, 50.0], [0.0, 50.0]]);
        let region = scx_planar::Region::new(profile, Vec::new(), cx.doc.resolution()).unwrap();
        let on = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        scx_make::revolve(&region, &on, scx_make::Turn::Full, cx)
            .unwrap()
            .body
    });
    let a = seam.to_radians();
    let on = frame([0.0, 10.0, 40.0], [0.0, 0.0, 1.0], [cos(a), sin(a), 0.0]);
    let tool = with_cx(|cx| scx_make::cylinder(&on, mm(1.2), mm(10.0), cx).unwrap().body);
    cut(&cone, &tool)
}

/// `body`'s top face raised by `d`.
fn raised(body: &Brep, d: f64, proofs: Proofs) -> Result<Brep, OffsetError> {
    let top = face_at(body, [0.0, 0.0, 50.0]);
    let doc = scx_brep::Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    offset_faces(body, &[(top, mm(d))], Join::Extend, &mut cx).map(|done| done.body)
}

/// By hand: the cone, `r(z) = 25 - 0.3 z`, raised to `H = 50 + d` is the frustum
/// `pi H / 3 (25^2 + 25 R + R^2)`, `R = r(H)`, less `notch`: at each height from 40 up the
/// lens common to the two circles 10 apart, integrated to `H` (midpoint rule, 400000 panels, in
/// the root of the distance to z = 54).
fn truth(d: f64, notch: f64) -> f64 {
    let h = 50.0 + d;
    let r = 25.0 - 0.3 * h;
    PI * h / 3.0 * (625.0 + 25.0 * r + r * r) - notch
}

/// Every seam angle builds the same body, to the last thousandth before the notch closes, where
/// the arc left is 2.4 degrees wide. SolidCraft's own tool has its seam at 0.6131 rad.
#[test]
fn a_cone_top_rises_while_its_rim_notch_reaches_it() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for seam in (0..24)
            .map(|i| f64::from(i) * 15.0)
            .chain([0.6131_f64.to_degrees()])
        {
            let body = notched_cone(seam);
            sound(&format!("seam {seam}"), &body);
            for (d, notch) in [(3.9, 44.966_935_343_7), (3.999, 44.967_337_300_5)] {
                let case = format!("{proofs:?}, seam {seam}, raised {d}");
                let made = raised(&body, d, proofs).unwrap_or_else(|e| panic!("{case}: {e:?}"));
                sound(&case, &made);
                assert_eq!(made.faces().count(), body.faces().count(), "{case}");
                let (got, want) = (vol(&made), truth(d, notch));
                assert!((got - want).abs() < 1e-5, "{case}: {got}, want {want}");
            }
        }
    }
}

/// At 4 mm the notch ends in the raised top, and the refusal says so whatever the seam.
#[test]
fn a_cone_top_raised_to_its_notchs_end_is_refused_with_the_limit() {
    for seam in [0.0, 15.0, 195.0, 270.0] {
        for d in [4.0, 8.0] {
            let got = raised(&notched_cone(seam), d, Proofs::Sample);
            let Err(e @ OffsetError::PastSide { largest, .. }) = got else {
                panic!("seam {seam}, raised {d}: {got:?}");
            };
            assert!((largest.mm() - 4.0).abs() < 1e-9, "{largest:?}");
            // the limit itself is refused, so the text does not offer it
            let limit = format!(
                "a move of less than {} mm stays short of that",
                largest.mm()
            );
            assert!(e.to_string().ends_with(&limit), "{e}");
        }
    }
}

/// `body` with its top face's plane raised `d` and tilted by `lean` along y about x, and the
/// cone's surface with its radius grown by `grow`, each new surface's normal turned over where
/// `over` says; the cone asked first where `side_first`.
fn top_and_side(body: &Brep, [d, lean, grow]: [f64; 3], over: [bool; 2], side_first: bool) -> Brep {
    let top = face_at(body, [0.0, 0.0, 50.0]);
    let up = if over[0] { -1.0 } else { 1.0 };
    let o = scx_num::vector3d::Point3::new(0.0, 0.0, 50.0 + d);
    let on = Frame::new(o, Vec3::new(0.0, -lean, 1.0) * up, Vec3::X).unwrap();
    let mut with = vec![(top, Surface::Plane(Plane::new(on)))];
    if grow != 0.0 {
        let (side, c) = body
            .faces()
            .find_map(|f| match f.surface() {
                Surface::Cone(c) => Some((f.id(), *c)),
                _ => None,
            })
            .unwrap();
        // Turned over: the axis and the half-angle negated, the same points.
        let (sense, half) = match (c.sense(), over[1]) {
            (s, false) => (s, c.half_angle()),
            (Sense::Forward, true) => (Sense::Reversed, -c.half_angle()),
            (Sense::Reversed, true) => (Sense::Forward, -c.half_angle()),
        };
        let grown = Cone::new(*c.frame(), mm(c.radius().mm() + grow), half, sense);
        with.push((side, Surface::Cone(grown.unwrap())));
    }
    if side_first {
        with.reverse();
    }
    with_cx(|cx| scx_local::replace_faces(body, &with, cx).map(|done| done.body))
        .unwrap_or_else(|e| panic!("{d} {lean} {grow} {over:?} {side_first}: {e:?}"))
}

/// The cone's side moved with its top, the notch still reaching the raised rim: the arc's ends
/// are read on the side's new surface, whichever is asked first and whichever way either new
/// surface's normal points. The side in by 0.5 closes the notch at z = 52.333, out by 0.5 at
/// 55.667 (`24.5 - 0.3 z` and `25.5 - 0.3 z` at 8.8). The volumes are the frustum less the lens
/// integral, as [`truth`].
#[test]
fn a_cone_top_rises_with_its_side_whatever_the_order_and_the_normals() {
    for seam in [195.0, 240.0, 270.0, 345.0] {
        let body = notched_cone(seam);
        for (d, grow, want) in [
            (2.3, -0.5, 48_909.728_054_157_8),
            (5.6, 0.5, 55_432.368_720_880_9),
        ] {
            for side_first in [false, true] {
                for over in [[false, false], [false, true], [true, false], [true, true]] {
                    let case = format!("seam {seam}, top {d}, side {grow}, {side_first} {over:?}");
                    let made = top_and_side(&body, [d, 0.0, grow], over, side_first);
                    sound(&case, &made);
                    assert_eq!(made.faces().count(), body.faces().count(), "{case}");
                    let got = vol(&made);
                    assert!((got - want).abs() < 1e-5, "{case}: {got}, want {want}");
                }
            }
        }
    }
}

/// The top raised 2 and tilted 0.01 along y: it cuts the wall in an ellipse, which the rim's
/// reader does not take, and the old placement stands. A seam that stays on the arc left (from
/// 215 to 325 degrees) builds as it did. The volume is the height integral over the cone's disc
/// less that over the notch's.
#[test]
fn a_tilted_cone_top_keeps_the_seam_where_it_was() {
    for seam in [240.0, 270.0, 300.0] {
        let body = notched_cone(seam);
        let made = top_and_side(&body, [2.0, 0.01, 0.0], [false; 2], false);
        let case = format!("seam {seam}");
        sound(&case, &made);
        let (got, want) = (vol(&made), 51_597.863_020_2);
        assert!((got - want).abs() < 1e-5, "{case}: {got}, want {want}");
    }
}

/// Two cones r 25 to 10 over 50 base to base, a groove r 1.2 cut the whole way along the line
/// x = 0, y = 10: its wall's seam ends on an arc of either rim, and both ends are moved out 3.9.
/// The seam takes one place, clear of what both arcs lose. Twice the frustum less its lens
/// integral, as [`truth`].
#[test]
fn a_seam_on_two_moved_rims_goes_where_both_arcs_run() {
    for seam in [195.0, 225.0, 270.0, 345.0] {
        let spindle = with_cx(|cx| {
            let profile = polygon(&[
                [0.0, 0.0],
                [10.0, 0.0],
                [25.0, 50.0],
                [10.0, 100.0],
                [0.0, 100.0],
            ]);
            let region = scx_planar::Region::new(profile, Vec::new(), cx.doc.resolution()).unwrap();
            let on = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
            scx_make::revolve(&region, &on, scx_make::Turn::Full, cx)
                .unwrap()
                .body
        });
        let a = f64::to_radians(seam);
        let on = frame([0.0, 10.0, -1.0], [0.0, 0.0, 1.0], [cos(a), sin(a), 0.0]);
        let tool = with_cx(|cx| {
            scx_make::cylinder(&on, mm(1.2), mm(102.0), cx)
                .unwrap()
                .body
        });
        let body = cut(&spindle, &tool);
        let ends = [100.0, 0.0].map(|z| face_at(&body, [0.0, 0.0, z]));
        for asks in [ends, [ends[1], ends[0]]] {
            let asks = asks.map(|f| (f, mm(3.9)));
            let made = with_cx(|cx| offset_faces(&body, &asks, Join::Extend, cx).map(|d| d.body));
            let made = made.unwrap_or_else(|e| panic!("seam {seam}: {e:?}"));
            sound(&format!("seam {seam}"), &made);
            assert_eq!(made.faces().count(), body.faces().count());
            let (got, want) = (vol(&made), 103_824.837_789_597_8);
            assert!((got - want).abs() < 1e-5, "seam {seam}: {got}, want {want}");
        }
    }
}

/// The top and the side both offset by one distance, as SolidCraft asks it: in by 0.5 and 1 the
/// pin builds these volumes too; in by 1.5, the notch closing 0.28 above the top, and out by 1 it
/// refuses. The side's radius changes by `d sqrt(1.09)`. By the same integral.
#[test]
fn a_cones_top_and_side_offset_together_keep_the_notch() {
    for seam in [0.0, 195.0, 270.0] {
        let body = notched_cone(seam);
        let faces = [
            face_at(&body, [0.0, 0.0, 50.0]),
            face_at(&body, [0.0, -17.5, 25.0]),
        ];
        for (d, want) in [
            (-0.5, 48_044.822_457_794_4),
            (-1.0, 45_192.846_513_141_4),
            (-1.5, 42_451.581_717_145_4),
            (1.0, 57_285.449_093_906_2),
        ] {
            let asks = faces.map(|f| (f, mm(d)));
            let case = format!("seam {seam}, both {d}");
            let made = with_cx(|cx| offset_faces(&body, &asks, Join::Extend, cx).map(|d| d.body));
            let made = made.unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &made);
            assert!((vol(&made) - want).abs() < 1e-5, "{case}: {}", vol(&made));
        }
    }
}

/// The side alone offset in by 0.5 and 1: the top stands, and its rim's arc in the notch narrows
/// from both ends all the same. By the same integral.
#[test]
fn a_cones_side_moved_in_alone_keeps_the_notch() {
    for seam in [0.0, 195.0, 270.0, 345.0] {
        let body = notched_cone(seam);
        let side = face_at(&body, [0.0, -17.5, 25.0]);
        for (d, want) in [(-0.5, 48_187.591_149_843), (-1.0, 45_453.039_970_724)] {
            let case = format!("seam {seam}, side {d}");
            let made = with_cx(|cx| {
                offset_faces(&body, &[(side, mm(d))], Join::Extend, cx).map(|d| d.body)
            });
            let made = made.unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &made);
            assert!((vol(&made) - want).abs() < 1e-5, "{case}: {}", vol(&made));
        }
    }
}
