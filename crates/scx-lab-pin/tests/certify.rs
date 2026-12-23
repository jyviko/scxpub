// Written for solidcorex. Apache-2.0.
//! The pin runs as the mode does (row PF5984): Prove with "Certify geometry" on, Sample with it
//! off, as SolidCraft's fast mode runs the kernel; the comparison says which, and which faces
//! a run with it off left unproved.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::process::Command;

use scx_lab::json::Json;
use scx_lab::run::Scope;
use scx_lab::{Mode, Point};
use scx_lab_pin::compare_point;

fn script(name: &str) -> (String, String) {
    let path = format!(
        "{}/../scx-lab/cases/{name}.rhai",
        env!("CARGO_MANIFEST_DIR")
    );
    (std::fs::read_to_string(&path).unwrap(), path)
}

fn pin_part(line: &str) -> (bool, Vec<u64>) {
    let j = Json::parse(line).unwrap();
    let pin = j.get("pin").unwrap();
    let certified = pin.get("certified").unwrap().boolean().unwrap();
    let unchecked = pin
        .get("unchecked_faces")
        .unwrap()
        .items()
        .iter()
        .map(|f| f.count().unwrap() as u64)
        .collect();
    (certified, unchecked)
}

/// The library: Sample builds the case's blend uncertified and marks its face unproved; Prove
/// certifies and leaves nothing unproved. (Not every blend is left unproved with the setting
/// off: the sphere and box case's fillet is proved at build either way.)
#[test]
fn sample_runs_the_pin_uncertified_and_prove_certified() {
    let (source, _) = script("two_cylinders");
    for (mode, certified) in [(Mode::Sample, false), (Mode::Prove, true)] {
        let line = compare_point(&source, &Point::new(), mode, Scope::Feature, &|| 0.0)
            .unwrap()
            .json(false)
            .line();
        let (got, unchecked) = pin_part(&line);
        assert_eq!(got, certified, "{}", mode.name());
        assert_eq!(
            unchecked.is_empty(),
            certified,
            "{}: {unchecked:?}",
            mode.name()
        );
    }
}

/// The program (the server route and a private build run it): the same, by `--mode`.
#[test]
fn the_program_runs_the_pin_as_its_mode_does() {
    let (_, file) = script("sphere_box");
    for (mode, certified) in [("sample", false), ("prove", true)] {
        let out = Command::new(env!("CARGO_BIN_EXE_scx-lab-pin"))
            .args(["run", &file, "--mode", mode])
            .output()
            .unwrap();
        let line = String::from_utf8(out.stdout).unwrap();
        assert_eq!(
            pin_part(line.lines().next().unwrap()).0,
            certified,
            "{mode}"
        );
    }
}

/// `points refresh` takes each point's pin answer under its own mode (row PF5935): the
/// torus less a box with its corner rounded 1 builds on the pin with "Certify geometry" off
/// (Sample) and is refused with it on (Prove), at the one pin commit. Before, refresh ran the
/// pin certified for every point and recorded the Sample point refused.
#[test]
fn refresh_takes_each_points_pin_answer_under_its_mode() {
    let (source, _) = script("torus_box_corner");
    let point = |name: &str, mode: &str| {
        format!(
            "point {name}\n  note n\n  mode {mode}\n  param edges corner\n  param half 16.0\n  param nurbs off\n  param r 1.0\n  pin {{\"area\":null,\"kind\":\"pin\",\"name\":\"stale\",\"node\":0,\"outcome\":\"stale\",\"rank\":0,\"volume\":null}}\n  expect match\n"
        )
    };
    let text = format!(
        "points 1\npin 0000000000\n\n{}\n{}",
        point("fast", "sample"),
        point("proved", "prove")
    );
    let file = scx_lab::points::PointFile::parse(&text).unwrap();
    let (out, _, _) = scx_lab_pin::points::refresh(&source, &file, "040be9a512").unwrap();
    let pin = |name: &str| out.get(name).unwrap().pin.clone();
    let fast = pin("fast");
    assert_eq!(fast.outcome, "valid", "{fast:?}");
    assert!(
        (fast.volume.unwrap() - 7_545.050_634).abs() < 1e-5,
        "{fast:?}"
    );
    let proved = pin("proved");
    assert_eq!(proved.outcome, "NotSolidBecause", "{proved:?}");
}

/// A `pin_wrong` mark is of the body it was made for (PF7275): a refresh keeps it while the pin's
/// answer is unchanged, and stops, naming the point and its docs/12 entry, where the pin builds
/// another body or refuses.
#[test]
fn a_refresh_stops_where_a_wrong_pin_body_changed() {
    let (source, _) = script("torus_box_corner");
    let file = |mode: &str, pin: &str| {
        let text = format!(
            "points 1\npin 0000000000\n\npoint corner\n  note n\n  row PF1\n  mode {mode}\n  param edges corner\n  param half 16.0\n  param nurbs off\n  param r 1.0\n  pin {pin}\n  pin_wrong a-slug truth 7001\n  expect known\n  scx {{\"area\":null,\"kind\":\"refused\",\"name\":\"n\",\"node\":0,\"outcome\":\"n\",\"rank\":0,\"volume\":null}}\n"
        );
        scx_lab::points::PointFile::parse(&text).unwrap()
    };
    let refresh =
        |f: &scx_lab::points::PointFile| scx_lab_pin::points::refresh(&source, f, "040be9a512");
    let old = "{\"area\":1.0,\"edges\":1,\"faces\":1,\"outcome\":\"valid\",\"rank\":4,\"vertices\":1,\"volume\":7000.0}";

    // another body, and (Prove) a refusal
    for (mode, now) in [("sample", "\"valid\""), ("prove", "NotSolidBecause")] {
        let e = refresh(&file(mode, old)).unwrap_err();
        assert!(e.contains("corner (docs/12 a-slug)"), "{e}");
        assert!(e.contains("7000") && e.contains(now), "{e}");
    }

    // the body it was made for
    let mut same = file("sample", old);
    let mode = same.points[0].mode;
    same.points[0].pin =
        scx_lab_pin::points::pin_answer(&source, &same.points[0].values, mode).unwrap();
    let (out, lines, _) = refresh(&same).unwrap();
    assert_eq!(out.points, same.points);
    assert_eq!(lines, ["corner unchanged"]);
    let text = out.to_text();
    assert!(text.contains("  pin_wrong a-slug truth 7001\n"), "{text}");
    assert_eq!(scx_lab::points::PointFile::parse(&text), Ok(out));
}
