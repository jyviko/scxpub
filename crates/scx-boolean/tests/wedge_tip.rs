// Written for solidcorex. Apache-2.0.
//! PF3718: a wedge's tip a hair past the line where its top crosses another body's end. The
//! wedge is a prism one high whose top corner `(0, tip, 1)` has edges of slopes 1/10 either
//! side; the other body starts at the plane `z = 1 + y / 20`, so the common part lies under the
//! top where `y < 0`, and the line `y = 0` cuts the tip off, crossing its two edges `10 tip`
//! either side. The tip stands off that line by more than the coincidence but within what a
//! point near two planes meeting at that angle can be (the coincidence over the sine), and was
//! taken for a point of it: the result kept the tip, its two faces crossing there.

#![allow(missing_docs, clippy::unwrap_used)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

/// The slope of the other body's end.
const LEAN: f64 = 0.05;
/// Where the other body's side cuts the wedge, just past the tip.
const SIDE: f64 = 1e-3;

/// The prism on the polygon `pts`, one high along `frame`'s z.
fn prism(pts: &[[f64; 2]], frame: &Frame, doc: Document) -> Brep {
    let sides = pts
        .iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::ZERO, Length::from_mm(1.0));
    extrude(&region, frame, span, &doc).unwrap().body
}

/// The integral of `-LEAN y (c + d y)` over `y` from `from` to `to`: the common part's height
/// over a stretch as wide as `c + d y`.
fn under(from: f64, to: f64, c: f64, d: f64) -> f64 {
    let (squares, cubes) = (to * to - from * from, to * to * to - from * from * from);
    -LEAN * (c * squares / 2.0 + d * cubes / 3.0)
}

/// The common part's volume: from the plane `z = 1 + LEAN y` up to the top `z = 1`, over the wedge
/// left of [`SIDE`]. The wedge's edges are `x = +-10 (tip - y)` down to `y = tip - 0.2`, and
/// `x = +-2` from there to `y = -2`; the right one is cut by the side below `y = tip - SIDE / 10`.
fn common(tip: f64) -> f64 {
    let (straight, side) = (tip - 0.2, tip - SIDE / 10.0);
    let left = 10.0 * tip;
    under(-2.0, straight, SIDE + 2.0, 0.0)
        + under(straight, side.min(0.0), left + SIDE, -10.0)
        + under(side.min(0.0), 0.0, 2.0 * left, -20.0)
}

#[test]
fn a_wedges_tip_past_the_line_its_top_crosses_is_cut_off() {
    let doc = Document::default();
    let mut failed = Vec::new();
    for tip in [2e-5, 5e-5] {
        let wedge = prism(
            &[
                [0.0, tip],
                [-2.0, tip - 0.2],
                [-2.0, -2.0],
                [2.0, -2.0],
                [2.0, tip - 0.2],
            ],
            &Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
            doc,
        );
        let leaning = prism(
            &[[-3.0, -3.0], [SIDE, -3.0], [SIDE, 3.0], [-3.0, 3.0]],
            &Frame::new(
                Point3::new(0.0, 0.0, 1.0),
                Vec3::new(0.0, -LEAN, 1.0),
                Vec3::X,
            )
            .unwrap(),
            doc,
        );
        let twin = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
        let (wedge_net, leaning_net) = (twin(&wedge), twin(&leaning));
        let want = common(tip);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (name, a, b) in [
                ("wedge first", &wedge, &leaning),
                ("wedge last", &leaning, &wedge),
                ("wedge a net", &wedge_net, &leaning),
                ("other a net", &wedge, &leaning_net),
            ] {
                let at = format!("tip {tip:e}, {proofs:?}, {name}");
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let body = match boolean(a, b, BooleanOp::Intersect, &mut cx) {
                    Ok(done) => done.body,
                    Err(e) => {
                        failed.push(format!("{at}: {e}"));
                        continue;
                    }
                };
                let volume = scx_mass::volume(
                    &body,
                    RelAccuracy::new(1e-12).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                if (volume - want).abs() > 1e-11 {
                    failed.push(format!("{at}: volume {volume}, want {want}"));
                }
                let proved = Settings::new();
                let mut cx = Cx::new(&doc, &proved, &mut scratch, &stop, &NoTrace);
                let report = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
                if !report.is_clean() || !report.undecided.is_empty() {
                    failed.push(format!("{at}: {report:?}").chars().take(600).collect());
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
