// Written for solidcorex. Apache-2.0.
//! A script's tangency gate, `expect(shape, #{ smooth: .. })` (PF7097): it holds where the faces
//! at a corner run on, and fails on a sharp edge and where there is no edge to hold. What it holds
//! of each round, and of an edge however split, is tested beside it (`run/smooth.rs`).

use scx_lab::run::{Mode, run};
use scx_lab::{Point, load};

/// A rod of radius 5 and height 10, its top rim rounded 1, with the gate `smooth`.
fn rod(smooth: &str) -> String {
    format!(
        "describe(\"rod\", \"a rod with one rim rounded\");\n\
         let b = cylinder(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 5.0, 10.0);\n\
         let out = round(b, in_plane(b, [0.0, 0.0, 10.0], [0.0, 0.0, 1.0]), 1.0);\n\
         expect(out, #{{ smooth: {smooth} }});\n\
         show(out);\n"
    )
}

#[test]
fn the_tangency_gate_holds_on_a_round_and_fails_on_a_sharp_edge_or_none() {
    for (smooth, says) in [
        // the round's two rails, radius 4 at the top and 5 at z = 9
        ("#{ near: [0.0, 0.0, 10.0], within: 6.0, angle: 0.5 }", None),
        // the lower rim, a right angle
        (
            "#{ near: [0.0, 0.0, 0.0], within: 5.5, angle: 0.5 }",
            Some("part by 90.0000 degrees"),
        ),
        (
            "#{ near: [0.0, 0.0, 30.0], within: 1.0, angle: 0.5 }",
            Some("no edge within 1 mm"),
        ),
    ] {
        let case = load(&rod(smooth), &Point::new()).unwrap_or_else(|e| unreachable!("{e}"));
        let r = run(&case, &[Mode::Sample]);
        let [m] = r.modes.as_slice() else {
            unreachable!()
        };
        assert!(m.not_made.is_none(), "{m:?}");
        match (says, m.unmet.as_slice()) {
            (None, []) => assert_eq!(m.smooth, Some(true)),
            // beside it, that the round asked for is nowhere near
            (Some(w), [u, away]) => {
                assert!(u.contains(w) && m.outcome.rank == 2, "{u}");
                assert!(away.contains("no edge asked for within"), "{away}");
                assert_eq!(m.smooth, Some(false));
            }
            _ => unreachable!("{smooth}: {:?}", m.unmet),
        }
    }
    for bad in [
        "#{ near: [0.0, 0.0, 0.0], within: 5.5 }",
        "#{ near: [0.0, 0.0, 0.0], within: 0.0, angle: 0.5 }",
        "#{ near: [0.0, 0.0, 0.0], within: 1.0, angle: 0.5, tol: 1.0 }",
    ] {
        assert!(load(&rod(bad), &Point::new()).is_err(), "{bad}");
    }
}
