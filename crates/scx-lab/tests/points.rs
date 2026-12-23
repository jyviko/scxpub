// Written for solidcorex. Apache-2.0.
//! Test points (PF5896): the check CI runs over every point of every published case, and the
//! runner's pass, regress and fixed cases on a cube.

use std::path::PathBuf;
use std::sync::OnceLock;
use std::sync::atomic::{AtomicUsize, Ordering};

use scx_lab::Point;
use scx_lab::case::Value;
use scx_lab::points::{
    Agreement, Answer, Expect, PointFile, Status, TestPoint, adopt, check, report_line, twin_base,
};
use scx_lab::run::Mode;

fn cases_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("cases")
}

/// The names `published.txt` lists.
fn published() -> Vec<String> {
    let list = std::fs::read_to_string(cases_dir().join("published.txt"))
        .unwrap_or_else(|e| unreachable!("published.txt: {e}"));
    list.lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(str::to_string)
        .collect()
}

/// Every point of every published case, built on scx and judged against its recorded
/// expectation (module docs of `scx_lab::points`). A regression fails; so does a known
/// failure that now matches the pin, until the points file is updated.
/// The published cases whose points are owed their NURBS twins (PF5997): cases and points
/// published after the twins were first recorded. Every other case's points each have theirs;
/// remove a case from here once `scx-lab-pin points twins` has added them.
const TWINS_OWED: [&str; 6] = [
    "disc_rim_overflow",
    "flat_disc_corner",
    "tapered_stadium",
    "torus_box_corner",
    "torus_groove_rim",
    "wedge_dimple_notch",
];

/// PF7275: a point whose solidcore body is marked wrong names a docs/12 entry that holds both
/// figures, the true volume and solidcore's (its area where nothing is to be built), so nobody
/// has to judge the body again. Every points file, published or not.
#[test]
fn every_wrong_pin_body_is_on_record_with_its_truth() {
    let bugs = std::fs::read_to_string(cases_dir().join("../../../docs/12-solidcore-bugs.md"))
        .unwrap_or_else(|e| unreachable!("docs/12: {e}"));
    let entries: std::collections::BTreeMap<&str, Vec<f64>> = bugs
        .split("\n### `")
        .skip(1)
        .filter_map(|e| e.split_once("`\n"))
        .map(|(slug, body)| {
            let digits = body.split(|c: char| !c.is_ascii_digit() && c != '.');
            let numbers = digits.filter_map(|w| w.trim_matches('.').parse().ok());
            (slug, numbers.collect())
        })
        .collect();
    let mut seen = 0;
    for file in std::fs::read_dir(cases_dir()).unwrap_or_else(|e| unreachable!("cases: {e}")) {
        let path = file.unwrap_or_else(|e| unreachable!("cases: {e}")).path();
        if path.extension().is_none_or(|x| x != "points") {
            continue;
        }
        let at = path.display();
        let text = std::fs::read_to_string(&path).unwrap_or_else(|e| unreachable!("{at}: {e}"));
        let points = PointFile::parse(&text).unwrap_or_else(|e| unreachable!("{at}: {e}"));
        for p in &points.points {
            let Some(w) = &p.pin_wrong else { continue };
            let Some(numbers) = entries.get(w.bug.as_str()) else {
                panic!("{at} {}: docs/12 has no entry {}", p.name, w.bug)
            };
            let made = match w.truth {
                Some(_) => p.pin.volume,
                None => p.pin.area,
            };
            // the entries write six decimals, some five
            for v in [w.truth, made].into_iter().flatten() {
                assert!(
                    numbers.iter().any(|n| (n - v).abs() <= 1.1e-5),
                    "{at} {}: docs/12 {} does not state {v}",
                    p.name,
                    w.bug
                );
            }
            seen += 1;
        }
    }
    assert!(seen > 0, "no wrong pin body is marked");
}

#[test]
fn every_point_of_every_published_case_holds() {
    let mut cases = Vec::new();
    let mut jobs: Vec<(usize, PointFile)> = Vec::new();
    for name in published() {
        let source = std::fs::read_to_string(cases_dir().join(format!("{name}.rhai")))
            .unwrap_or_else(|e| unreachable!("{name}.rhai: {e}"));
        let path = cases_dir().join(format!("{name}.points"));
        let text = std::fs::read_to_string(&path).unwrap_or_else(|e| {
            unreachable!("a published case has a points file: {name}.points: {e}")
        });
        let file = PointFile::parse(&text).unwrap_or_else(|e| unreachable!("{name}.points: {e}"));
        assert!(!file.points.is_empty(), "{name}.points holds no point");
        // the file is the writer's canonical text, so a diff of it is a diff of the points
        assert_eq!(
            file.to_text(),
            text,
            "{name}.points is not canonical: scx-lab points adopt rewrites it"
        );
        // every point has its NURBS twin (PF5997): `scx-lab-pin points add` adds it, `points
        // twins` adds those missing; the cases in TWINS_OWED are owed theirs
        let owed = TWINS_OWED.contains(&name.as_str());
        for p in file.points.iter().filter(|_| !owed) {
            if let Some(v) = scx_lab::points::twin_values(&p.values) {
                assert!(
                    file.points
                        .iter()
                        .any(|t| t.mode == p.mode && t.values == v),
                    "{name}: point {} has no NURBS twin: scx-lab-pin points twins adds it",
                    p.name
                );
            }
        }
        // a job is a point with its NURBS twin (the twin gate compares the two)
        for p in file.points.iter().filter(|p| twin_base(&file, p).is_none()) {
            let mut g: Vec<TestPoint> = vec![p.clone()];
            g.extend(
                file.points
                    .iter()
                    .filter(|t| twin_base(&file, t).is_some_and(|b| b.name == p.name))
                    .cloned(),
            );
            jobs.push((
                cases.len(),
                PointFile {
                    pin_commit: file.pin_commit.clone(),
                    points: g,
                },
            ));
        }
        cases.push((name, source, file.points.len()));
    }
    // the jobs are independent builds, so every core takes the next one, whatever its case: a
    // case at a time left most of a CI runner's cores idle behind its slowest point
    let next = AtomicUsize::new(0);
    let done: Vec<OnceLock<_>> = jobs.iter().map(|_| OnceLock::new()).collect();
    let workers = std::thread::available_parallelism().map_or(4, std::num::NonZero::get);
    std::thread::scope(|scope| {
        let handles: Vec<_> = (0..workers.min(jobs.len()))
            .map(|_| {
                scope.spawn(|| {
                    loop {
                        let k = next.fetch_add(1, Ordering::Relaxed);
                        let Some((case, one)) = jobs.get(k) else {
                            break;
                        };
                        let _ = done[k].set(check(&cases[*case].1, one));
                    }
                })
            })
            .collect();
        for h in handles {
            // a point that panicked fails the test with its own message
            if let Err(why) = h.join() {
                std::panic::resume_unwind(why);
            }
        }
    });
    let mut bad = Vec::new();
    let mut total = 0;
    for (i, (name, _, points)) in cases.iter().enumerate() {
        let results: Vec<_> = jobs
            .iter()
            .zip(&done)
            .filter(|((case, _), _)| *case == i)
            .filter_map(|(_, d)| d.get())
            .flatten()
            .collect();
        assert_eq!(results.len(), *points, "{name}: a point's thread died");
        for c in results {
            total += 1;
            if !c.status.passes() {
                bad.push(format!("{name}: {}", report_line(c)));
            }
        }
    }
    assert!(total > 0);
    assert!(
        bad.is_empty(),
        "{} of {total} test points do not hold:\n{}",
        bad.len(),
        bad.join("\n")
    );
}

const CUBE: &str = "describe(\"cube\", \"a cube\");\n\
    let s = param(\"s\", 2.0, #{ min: 0.5, max: 4.0, unit: \"mm\" });\n\
    let k = choice(\"k\", \"a\", [\"a\", \"b\"]);\n\
    show(box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), s, s, s));";

fn cube_pin(s: f64) -> Answer {
    Answer {
        rank: 4,
        outcome: "clean".to_string(),
        not_made: None,
        volume: Some(s * s * s),
        area: Some(6.0 * s * s),
        counts: Some([6, 12, 8]),
    }
}

fn cube(name: &str, s: f64, pin: Answer, expect: Expect) -> TestPoint {
    let values: Point = [
        ("s".to_string(), Value::Num(s)),
        ("k".to_string(), Value::Text("a".to_string())),
        // the standard switch (PF5895) every case has
        ("nurbs".to_string(), Value::Text("off".to_string())),
    ]
    .into();
    TestPoint {
        name: name.to_string(),
        note: "a cube".to_string(),
        row: Some("PF5896".to_string()),
        signature: None,
        mode: Mode::Sample,
        values,
        pin,
        pin_wrong: None,
        expect,
        twin_known: Vec::new(),
        equivalence: None,
    }
}

fn file(points: Vec<TestPoint>) -> PointFile {
    PointFile {
        pin_commit: "6b3886e7c2".to_string(),
        points,
    }
}

fn statuses(f: &PointFile) -> Vec<(String, Status)> {
    check(CUBE, f)
        .into_iter()
        .map(|c| (c.name, c.status))
        .collect()
}

#[test]
fn the_runner_passes_a_point_that_matches_and_regresses_one_that_does_not() {
    // the cube at s = 2 has volume 8: the pin's answer 8 matches; a pin answer of 9 is one
    // scx has regressed from
    let f = file(vec![
        cube("same", 2.0, cube_pin(2.0), Expect::Match),
        cube(
            "off",
            2.0,
            Answer {
                volume: Some(9.0),
                ..cube_pin(2.0)
            },
            Expect::Match,
        ),
    ]);
    let s = statuses(&f);
    assert_eq!(s.first().map(|x| &x.1), Some(&Status::Holds), "{s:?}");
    assert!(
        matches!(s.get(1).map(|x| &x.1), Some(Status::Regressed(_))),
        "{s:?}"
    );
}

/// A point where nothing is to be built (PF6665) holds while scx stops at the node given by the
/// error given, whatever the pin built; a body, or an error of another name, of another kind or
/// at another node (PF6902), regresses it. Its line reads back, and a lab refusal is no kernel's.
#[test]
fn a_refused_point_holds_only_by_its_refusal() {
    let refused = |(node, kind, name): (usize, &str, &str)| {
        Expect::Refused(scx_lab::points::Refused {
            kind: kind.to_string(),
            name: name.to_string(),
            node,
            bug: "a-slug".to_string(),
        })
    };
    // the cube of side 0 is refused; the pin "built" one of 8
    let source = CUBE.replace("min: 0.5", "min: 0.0");
    let empty = |name: &str, r: (usize, &str, &str)| cube(name, 0.0, cube_pin(2.0), refused(r));
    let made = cube("made", 2.0, cube_pin(2.0), refused((0, "refused", "any")));
    let probe = check(&source, &file(vec![empty("probe", (0, "refused", "any"))]));
    let (node, kind, name) = probe
        .first()
        .and_then(|c| c.answer.as_ref())
        .and_then(|a| a.not_made.as_ref())
        .map_or_else(
            || unreachable!("a cube of side 0 is refused: {probe:?}"),
            Clone::clone,
        );
    let f = file(vec![
        empty("holds", (node, &kind, &name)),
        empty("other", (node, &kind, "any")),
        empty("other_kind", (node, "any", &name)),
        empty("other_node", (node + 1, &kind, &name)),
        made,
    ]);
    let s = check(&source, &f);
    assert_eq!(s.first().map(|c| &c.status), Some(&Status::Holds), "{s:?}");
    for x in s.iter().skip(1) {
        assert!(matches!(x.status, Status::Regressed(_)), "{s:?}");
    }
    let text = f.to_text();
    assert_eq!(PointFile::parse(&text).as_ref(), Ok(&f));
    let line = "expect refused refused any at 0 bug a-slug";
    for bad in [
        "expect refused refused lab_no_edges at 0 bug a-slug",
        "expect refused any bug a-slug",
        "expect refused refused any at 00 bug a-slug",
        "expect refused refused any at -1 bug a-slug",
    ] {
        let bad = text.replace(line, bad);
        assert!(bad != text && PointFile::parse(&bad).is_err());
    }
}

#[test]
fn a_known_failure_holds_until_it_matches_the_pin_and_then_fails_until_adopted() {
    // The pin builds the cube; the point records a failure scx no longer has (scx now builds
    // it and matches): fixed, which fails until the expectation is updated.
    let failure = Answer {
        rank: 0,
        outcome: "blend_trim".to_string(),
        not_made: Some((1, "refused".to_string(), "blend_trim".to_string())),
        volume: None,
        area: None,
        counts: None,
    };
    let f = file(vec![cube(
        "was_refused",
        2.0,
        cube_pin(2.0),
        Expect::Known(failure),
    )]);
    let checked = check(CUBE, &f);
    let Some(c) = checked.first() else {
        unreachable!()
    };
    assert_eq!(c.status, Status::Fixed(Agreement::Match));
    assert!(!c.status.passes());
    assert!(
        report_line(c).starts_with("fixed was_refused"),
        "{}",
        report_line(c)
    );
    // adopting it records the fix: the point now expects a match, keeps its row, and holds
    let after = adopt(&f, &checked);
    let Some(p) = after.points.first() else {
        unreachable!()
    };
    assert_eq!(
        (&p.expect, p.row.as_deref()),
        (&Expect::Match, Some("PF5896"))
    );
    assert!(statuses(&after).iter().all(|(_, s)| s.passes()));
    // and the adopted file reads back as written
    assert_eq!(PointFile::parse(&after.to_text()).as_ref(), Ok(&after));
}

#[test]
fn a_point_ahead_of_the_pin_holds_and_a_stale_point_is_named() {
    let pin_refuses = Answer {
        rank: 0,
        outcome: "NoRoom".to_string(),
        not_made: Some((1, "pin".to_string(), "NoRoom".to_string())),
        volume: None,
        area: None,
        counts: None,
    };
    // scx is ahead of a pin that refuses: an `ahead` point holds, a `match` point regresses
    let f = file(vec![
        cube("ahead", 2.0, pin_refuses.clone(), Expect::Ahead),
        cube("not_ahead", 2.0, pin_refuses, Expect::Match),
    ]);
    let s = statuses(&f);
    assert_eq!(s.first().map(|x| &x.1), Some(&Status::Holds), "{s:?}");
    assert!(
        matches!(s.get(1).map(|x| &x.1), Some(Status::Regressed(_))),
        "{s:?}"
    );
    // a parameter outside its range, one missing, one extra: stale, by name
    let mut out = cube("out", 2.0, cube_pin(2.0), Expect::Match);
    out.values.insert("s".to_string(), Value::Num(9.0));
    let mut missing = cube("missing", 2.0, cube_pin(2.0), Expect::Match);
    missing.values.remove("k");
    let mut extra = cube("extra", 2.0, cube_pin(2.0), Expect::Match);
    extra.values.insert("z".to_string(), Value::Num(1.0));
    let s = statuses(&file(vec![out, missing, extra]));
    for (i, what) in ["outside its range", "k is not given", "no parameter z"]
        .iter()
        .enumerate()
    {
        assert!(
            matches!(s.get(i).map(|x| &x.1), Some(Status::Stale(w)) if w.contains(what)),
            "{what}: {s:?}"
        );
    }
}

/// A NURBS twin (PF5997): the cube with the switch on is the same cube (a primitive shown has
/// no final operation to convert), so its twin gate holds; a recorded mismatch that no longer
/// happens fails until its line is dropped, and a point that is no twin is not gated.
#[test]
fn a_nurbs_twin_is_gated_against_its_point() {
    use scx_lab::points::{Kernel, TwinKnown, twin_values};
    let base = cube("c", 2.0, cube_pin(2.0), Expect::Match);
    let twin = |known: Vec<TwinKnown>| TestPoint {
        name: "c_nurbs".to_string(),
        values: twin_values(&base.values).unwrap_or_else(|| unreachable!("switch off")),
        equivalence: (!known.is_empty()).then(|| scx_lab::points::Equivalence {
            required: true,
            why: "a cube".to_string(),
        }),
        twin_known: known,
        ..base.clone()
    };
    let f = file(vec![base.clone(), twin(Vec::new())]);
    assert_eq!(
        twin_base(&f, &f.points[1]).map(|b| b.name.as_str()),
        Some("c")
    );
    assert_eq!(twin_base(&f, &f.points[0]), None);
    let s = statuses(&f);
    assert!(s.iter().all(|(_, st)| *st == Status::Holds), "{s:?}");
    let stale = file(vec![
        base.clone(),
        twin(vec![TwinKnown {
            kernel: Kernel::Scx,
            owner: "PF5997".to_string(),
            dims: [scx_lab::points::Dim::Verdict].into(),
            right: scx_lab::points::Right::Undecided,
        }]),
    ]);
    let s = statuses(&stale);
    assert!(
        matches!(&s[1].1, Status::Twin(w) if w.contains("now agrees")),
        "{s:?}"
    );
    // the pin's own recorded mismatch is not scx's gate
    let pin_known = file(vec![
        base.clone(),
        twin(vec![TwinKnown {
            kernel: Kernel::Pin,
            owner: "PF5997".to_string(),
            dims: [scx_lab::points::Dim::Verdict].into(),
            right: scx_lab::points::Right::Undecided,
        }]),
    ]);
    assert!(
        statuses(&pin_known)
            .iter()
            .all(|(_, st)| *st == Status::Holds)
    );
}

/// t2's substitution tests (1220zzKW): the shipped pin pairs of two twins with recorded
/// shape uncertainty, with evidence taken away. The pin's `post_cross_cut_seam/chamfer_1_nurbs`
/// pair (both valid) with both bodies lost, at combined reach 2e-5, must not stand against its
/// `volume,undecided-shape` line; `groove_tip_in_sphere/chamfer_both_nurbs` with bodies and
/// volumes lost must not stand against `undecided-shape`. Each lost piece is named as new.
#[test]
fn a_recorded_shape_uncertainty_does_not_waive_lost_bodies_or_measurements() {
    use scx_lab::points::{Kernel, twin_compare, twin_stands};
    let pair = |case: &str, name: &str| {
        let path = cases_dir().join(format!("{case}.points"));
        let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{case}: {e}"));
        let f = PointFile::parse(&text).unwrap_or_else(|e| panic!("{case}: {e}"));
        let twin = f
            .points
            .iter()
            .find(|p| p.name == name)
            .unwrap_or_else(|| panic!("{case}/{name}"))
            .clone();
        let base = twin_base(&f, &twin)
            .unwrap_or_else(|| panic!("{case}/{name}: no base"))
            .clone();
        assert!(base.pin.valid() && twin.pin.valid(), "{case}/{name}");
        (base, twin)
    };
    let (base, twin) = pair("post_cross_cut_seam", "chamfer_1_nurbs");
    let diffs = twin_compare((&base.pin, None), (&twin.pin, None), 2e-5);
    let stands = twin_stands(&twin, Kernel::Pin, &diffs);
    assert!(
        stands
            .as_ref()
            .is_err_and(|w| w.contains("new: readback,undecided-patches")),
        "{stands:?}"
    );
    let (mut base, mut twin) = pair("groove_tip_in_sphere", "chamfer_both_nurbs");
    base.pin.volume = None;
    twin.pin.volume = None;
    let diffs = twin_compare((&base.pin, None), (&twin.pin, None), 2e-5);
    let stands = twin_stands(&twin, Kernel::Pin, &diffs);
    assert!(
        stands
            .as_ref()
            .is_err_and(|w| w.contains("new: readback,undecided-patches,undecided-volume")),
        "{stands:?}"
    );
}
