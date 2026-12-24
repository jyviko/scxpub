// Written for solidcorex. Apache-2.0.
//! Coils that touch a round wall, of the pin's repin-c30 range: #37001 (a coil on a rod, from
//! inside and from outside) and #38037 (a coil touching a ring's bore from inside the hole). A
//! section square to the axis keeps its area as it rises, so a coil's volume is that area times
//! its rise; one in a plane through the axis, by Pappus, its area times its middle's way round.

#![allow(clippy::unwrap_used, clippy::panic, clippy::print_stdout)]

use core::f64::consts::{PI, TAU};
use std::panic::{AssertUnwindSafe, catch_unwind};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{Helix, sweep_helix};
use scx_planar::{Region, Segment, Sense};

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn frame(o: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn rod(z: f64, r: f64, h: f64) -> Brep {
    let mm = Length::from_mm;
    under(Proofs::Prove, |cx| {
        scx_make::cylinder(&frame([0.0, 0.0, z], Vec3::Z, Vec3::X), mm(r), mm(h), cx)
            .unwrap()
            .body
    })
}

/// The coil of the circle of radius `wire` about `middle` in `plane`, about the z axis.
fn coil(plane: &Frame, middle: [f64; 2], wire: f64, pitch: f64, turns: f64) -> Brep {
    let helix = Helix {
        pitch,
        turns,
        law: &[],
    };
    under(Proofs::Prove, |cx| {
        let round = Segment::circle(Point2::new(middle[0], middle[1]), wire, Sense::Forward);
        let profile = Region::new(vec![round], Vec::new(), cx.doc.resolution()).unwrap();
        sweep_helix(&profile, plane, Point3::ORIGIN, Vec3::Z, &helix, cx)
            .unwrap()
            .body
    })
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `a op b` against the volume `want`, to `tol` of it or of `scale`, and the most faces.
fn case(
    wrong: &mut Vec<String>,
    name: &str,
    (a, b, how): (&Brep, &Brep, BooleanOp),
    (want, tol, most): (f64, f64, usize),
) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let from = std::time::Instant::now();
        let got = catch_unwind(AssertUnwindSafe(|| {
            let made = under(proofs, |cx| boolean(a, b, how, cx).map(|d| d.body))
                .map_err(|e| format!("refused {e:?}"))?;
            let faces = made.faces().count();
            if faces == 0 {
                return if want == 0.0 {
                    Ok("empty".to_owned())
                } else {
                    Err(format!("empty, want {want}"))
                };
            }
            let report = under(Proofs::Prove, |cx| {
                scx_check::check(&made, cx, Scope::Full).unwrap()
            });
            let v = vol(&made);
            let said = format!("volume {v} want {want}, {faces} faces");
            if report.is_clean() && (v - want).abs() <= tol && faces <= most {
                Ok(said)
            } else {
                Err(format!("{said}, clean {}: {report:?}", report.is_clean()))
            }
        }))
        .unwrap_or_else(|_| Err("PANIC".to_owned()));
        let s = from.elapsed().as_secs_f64();
        let (word, m) = match &got {
            Ok(m) => ("ok", m),
            Err(m) => ("WRONG", m),
        };
        let m: String = m.chars().take(600).collect();
        println!("S30 coil {word} {proofs:?} {name} {how:?}: {m} [{s:.2}s]");
        if got.is_err() {
            wrong.push(format!("{proofs:?} {name} {how:?}: {m}"));
        }
    }
}

/// The pin's `a_coil_that_touches_a_rod_joins_and_meets_it_by_closed_form`.
#[test]
fn c30_37001_a_coil_touches_a_rod() {
    let mut wrong = Vec::new();
    let (pitch, height) = (4.0, 6.0);
    let post = rod(-1.0, 11.0, height);
    let whole = PI * 121.0 * height;
    // the section square to the axis, and in the plane x = 0 through it
    let square = frame([0.0; 3], Vec3::Z, Vec3::X);
    let through = frame([0.0; 3], Vec3::X, Vec3::Y);
    for (turns, across) in [(0.2, true), (0.9, true), (0.2, false), (0.9, false)] {
        for middle in [10.0, 12.0] {
            let wire = if across {
                PI * pitch * turns
            } else {
                PI * TAU * middle * turns
            };
            let (plane, c) = if across {
                (&square, [0.0, middle])
            } else {
                (&through, [middle, 0.0])
            };
            let turned = coil(plane, c, 1.0, pitch, turns);
            let wants = if middle < 11.0 {
                [(whole, 4), (whole - wire, 7), (wire, 4)]
            } else {
                [(whole + wire, 7), (whole, 4), (0.0, 0)]
            };
            for (how, (want, most)) in [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect]
                .into_iter()
                .zip(wants)
            {
                case(
                    &mut wrong,
                    &format!("{turns} turns about {middle} across {across}"),
                    (&post, &turned, how),
                    (want, 1e-9 * whole, most),
                );
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

/// The pin's `whole_turns_of_a_coil_that_touches_a_rod_from_inside_are_cut_out_of_it`, and
/// #38037's flat coil in a ring, 1e-7 clear of its bore.
#[test]
fn c30_37001_whole_turns_and_38037_a_coil_in_a_ring() {
    let mut wrong = Vec::new();
    for (radius, height, middle, wire, pitch, turns) in [
        (
            7.255,
            5.033_135_220_057_119,
            5.581_910_736_216_77,
            1.673_089_263_783_229_5,
            3.804_976_417_991_938_3,
            1.0,
        ),
        (
            6.248,
            11.020_968_660_121_204,
            5.295_787_490_238_009,
            0.952_212_509_761_991_3,
            3.558_271_820_298_610_3,
            2.0,
        ),
    ] {
        let plane = frame([0.0, 0.0, 1.0], Vec3::Z, Vec3::X);
        let turned = coil(&plane, [0.0, middle], wire, pitch, turns);
        let want = PI * (radius * radius * height - wire * wire * pitch * turns);
        case(
            &mut wrong,
            &format!("{turns} whole turns"),
            (&rod(0.0, radius, height), &turned, BooleanOp::Subtract),
            (want, 1e-7 * want, 99),
        );
    }
    let (outer, bore, height) = (13.24, 5.24, 7.489_398_904_711_423);
    let (wire, pitch, turns) = (1.721_713_044_585_726_3, 0.589_957_559_267_580_8, 3.468);
    let ring = under(Proofs::Prove, |cx| {
        boolean(
            &rod(0.0, outer, height),
            &rod(-1.0, bore, height + 2.0),
            BooleanOp::Subtract,
            cx,
        )
        .unwrap()
        .body
    });
    let plane = frame([0.0, 0.0, 1.0], Vec3::Z, Vec3::X);
    let middle = [3.228_389_840_785_317_3, 6.167_896_638_515_584];
    let turned = coil(&plane, middle, wire, pitch, turns);
    let want = PI * ((outer * outer - bore * bore) * height - wire * wire * pitch * turns);
    case(
        &mut wrong,
        "flat coil in a ring",
        (&ring, &turned, BooleanOp::Subtract),
        (want, 1e-7 * want, 99),
    );
    assert!(
        wrong.is_empty(),
        "{} wrong:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}
