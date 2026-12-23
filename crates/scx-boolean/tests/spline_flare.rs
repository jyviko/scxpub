// Written for solidcorex. Apache-2.0.
//! A tool with spline walls whose rim lies in the plate's face, cut from the plate (PF7411,
//! the pin's #30405, tangency-labs/solidcraft#25632): the least form of the pin cases
//! `booleans/25632-square-spline-flare` and `-synthetic-spline-flare`.
//!
//! The tool is a prism along z: a bar 8 wide and 1 high standing on the plate's top `y = 0`,
//! and under it two walls `x = +-(4 - 3 v)`, `y(v) = 0.006 v - 3.012 v^2 + 1.006 v^3`, down to
//! `y = -2` at `v = 1`. Each wall leaves the rim upwards, 3.0e-6 at most above the plate (under
//! the resolution), and crosses the plate's top for good at `v = t`, 1.993e-3: the strip
//! between lies on the plate's top.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_testkit::bodies::made::Segment;

use crate::sc::{clean, cuboid, frame, near, p, prism, volume};

const LENGTH: f64 = 20.0;

/// The tool, past the plate's ends by 2.
fn flare() -> Brep {
    let cubic = |a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]| Segment::Cubic {
        start: p(a[0], a[1]),
        c1: p(b[0], b[1]),
        c2: p(c[0], c[1]),
        end: p(d[0], d[1]),
    };
    let line = |a: [f64; 2], b: [f64; 2]| Segment::line(p(a[0], a[1]), p(b[0], b[1]));
    let outer = vec![
        line([4.0, 0.0], [4.0, 1.0]),
        line([4.0, 1.0], [-4.0, 1.0]),
        line([-4.0, 1.0], [-4.0, 0.0]),
        cubic([-4.0, 0.0], [-3.0, 0.002], [-2.0, -1.0], [-1.0, -2.0]),
        line([-1.0, -2.0], [1.0, -2.0]),
        cubic([1.0, -2.0], [2.0, -1.0], [3.0, 0.002], [4.0, 0.0]),
    ];
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    prism(
        outer,
        Vec::new(),
        &f,
        -LENGTH / 2.0 - 2.0,
        LENGTH / 2.0 + 2.0,
    )
}

/// The volume the tool takes from the plate: its width `2 (4 - 3 v)` over `-y'(v) dv` from
/// `t`, the root of `y` past the rim, to 1.
fn taken() -> f64 {
    let t = (3.012 - f64::sqrt(3.012 * 3.012 - 4.0 * 1.006 * 0.006)) / 2.012;
    let whole = |v: f64| v * (-0.024 + v * (12.057 + v * (-10.048 + v * 2.2635)));
    2.0 * LENGTH * (whole(1.0) - whole(t))
}

#[test]
fn a_spline_flare_cuts_the_plate_at_its_rim() {
    let doc = Document::default();
    let plate = cuboid([-10.0, -3.0, -LENGTH / 2.0], [10.0, 0.0, LENGTH / 2.0]);
    let tool = flare();
    let twin = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    let (plate_net, tool_net) = (twin(&plate), twin(&tool));
    let mut failed = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (name, a, b) in [
            ("as drawn", &plate, &tool),
            ("plate a net", &plate_net, &tool),
            ("both nets", &plate_net, &tool_net),
        ] {
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let what = format!("{proofs:?}, {name}");
            match boolean(a, b, BooleanOp::Subtract, &mut cx) {
                Ok(done) => {
                    clean(&done.body, 1, &what);
                    // Each strip under the resolution holds 2.4e-7 mm3 over its length.
                    near(
                        volume(&done.body),
                        20.0 * 3.0 * LENGTH - taken(),
                        1e-8,
                        &what,
                    );
                    assert_eq!(done.body.faces().count(), 10, "{what}");
                }
                Err(e) => failed.push(format!("{what}: {e:?}")),
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
