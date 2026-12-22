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
use scx_offset::{Join, OffsetError, offset_faces};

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
