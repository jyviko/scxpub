// Written for solidcorex. Apache-2.0.
//! Cones whose face has a loop through the cone's tip, beside a rim or alone, with their loops
//! written the right way round or the wrong way, one of them or both, in either order: each read
//! whole or refused by name, and never turned over and back without end. Every volume and area is a closed form.

use super::*;

/// The cone `r = z` up to 10, less the quarter of it below 2 between the x and the y axis: its
/// round face has a rim and, touching its tip, the edge of the notch. Or, `pit`, a post of radius
/// 12 from -3 to 10 with that shape sunk in it, the round face looking to the axis.
#[derive(Clone, Copy, Debug)]
struct Notched {
    pit: bool,
    /// Whether the rim's loop, and the notch's, is the wrong way round.
    against: [bool; 2],
    /// Whether the notch's loop is listed before the rim's.
    notch_first: bool,
    /// Which bound is marked the outer one: the rim, the notch, or none.
    marked: Option<usize>,
}

impl Notched {
    fn step(&self) -> File {
        let mut w = Lines::default();
        let (up, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let mut at = |p: V| {
            let c = w.point(p);
            w.add(format!("VERTEX_POINT('',#{c})"))
        };
        let (tip, top) = (at([0.0; 3]), at([0.0, 0.0, 2.0]));
        let corners = [at([2.0, 0.0, 2.0]), at([0.0, 2.0, 2.0])];
        let rim = at([-10.0, 0.0, 10.0]);
        let axis = line(&mut w, [tip, top], [0.0; 3], up);
        let rulings = [0, 1].map(|k| line(&mut w, [tip, corners[k]], [0.0; 3], WAYS[k]));
        let across = [0, 1].map(|k| line(&mut w, [top, corners[k]], [0.0, 0.0, 2.0], FLAT[k]));
        let f = w.frame([0.0, 0.0, 2.0], up, x);
        let arc = w.circle(f, 2.0, corners);
        let f = w.frame([0.0, 0.0, 10.0], up, [-1.0, 0.0, 0.0]);
        let ring = w.circle(f, 10.0, [rim, rim]);
        // As the cone's faces look out of it: counter-clockwise about their normals.
        let f = w.frame([0.0, 0.0, 10.0], up, x);
        let cone = w.add(format!("CONICAL_SURFACE('',#{f},10.,{:.16})", PI / 4.0));
        let sign = if self.pit { -1.0 } else { 1.0 };
        let mut plane = |o: V, n: V, x: V| {
            let f = w.frame(o, off([0.0; 3], n, sign), x);
            w.add(format!("PLANE('',#{f})"))
        };
        let flats = [
            (
                plane([0.0; 3], FLAT[1], up),
                vec![(axis, true), (across[0], true), (rulings[0], false)],
            ),
            (
                plane([0.0; 3], FLAT[0], up),
                vec![(rulings[1], true), (across[1], false), (axis, false)],
            ),
            (
                plane([0.0, 0.0, 2.0], [0.0, 0.0, -1.0], x),
                vec![(across[1], true), (arc, false), (across[0], false)],
            ),
        ];
        let mut loops = [
            vec![(ring, false)],
            vec![(rulings[0], true), (arc, true), (rulings[1], false)],
        ];
        for (l, wrong) in loops.iter_mut().zip(self.against) {
            if self.pit != wrong {
                turned(l);
            }
        }
        let mut bounds: Vec<_> = loops
            .into_iter()
            .enumerate()
            .map(|(k, l)| {
                (
                    ["FACE_BOUND", "FACE_OUTER_BOUND"][usize::from(self.marked == Some(k))],
                    l,
                )
            })
            .collect();
        if self.notch_first {
            bounds.reverse();
        }
        let mut faces: Vec<Face> = vec![(bounds, cone, !self.pit)];
        for (surface, mut uses) in flats {
            if self.pit {
                turned(&mut uses);
            }
            faces.push((vec![("FACE_OUTER_BOUND", uses)], surface, true));
        }
        let (mut volume, mut area) = (998.0 * PI / 3.0, 99.0 * 2.0_f64.sqrt() * PI + 4.0 + PI);
        let f = w.frame([0.0, 0.0, 10.0], up, x);
        let lid = w.add(format!("PLANE('',#{f})"));
        if self.pit {
            let ends = [-3.0, 10.0].map(|z| {
                let p = w.point([12.0, 0.0, z]);
                w.add(format!("VERTEX_POINT('',#{p})"))
            });
            let rings = [0, 1].map(|k| {
                let f = w.frame([0.0, 0.0, [-3.0, 10.0][k]], up, x);
                w.circle(f, 12.0, [ends[k]; 2])
            });
            let seam = line(&mut w, ends, [12.0, 0.0, -3.0], up);
            let f = w.frame([0.0; 3], up, x);
            let wall = w.add(format!("CYLINDRICAL_SURFACE('',#{f},12.)"));
            let uses = vec![
                (rings[0], true),
                (seam, true),
                (rings[1], false),
                (seam, false),
            ];
            faces.push((vec![("FACE_OUTER_BOUND", uses)], wall, true));
            let f = w.frame([0.0, 0.0, -3.0], [0.0, 0.0, -1.0], x);
            let foot = w.add(format!("PLANE('',#{f})"));
            faces.push((
                vec![("FACE_OUTER_BOUND", vec![(rings[0], false)])],
                foot,
                true,
            ));
            let both = vec![
                ("FACE_OUTER_BOUND", vec![(rings[1], true)]),
                ("FACE_BOUND", vec![(ring, false)]),
            ];
            faces.push((both, lid, true));
            volume = 13.0 * 144.0 * PI - volume;
            area += 24.0 * 13.0 * PI + 188.0 * PI;
        } else {
            faces.push((vec![("FACE_OUTER_BOUND", vec![(ring, true)])], lid, true));
            area += 100.0 * PI;
        }
        let order: Vec<usize> = (0..faces.len()).collect();
        let wrongs = self.against.contains(&true).then_some(0);
        w.solid(&faces, &order, &wrongs.into_iter().collect(), volume, area)
    }
}

/// Along the cone, and along the flat, over the x axis and over the y axis.
const WAYS: [V; 2] = [[1.0, 0.0, 1.0], [0.0, 1.0, 1.0]];
const FLAT: [V; 2] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];

fn line(w: &mut Lines, [from, to]: [usize; 2], at: V, way: V) -> usize {
    let p = w.point(at);
    let d = w.add(format!(
        "DIRECTION('',({:.16},{:.16},{:.16}))",
        way[0], way[1], way[2]
    ));
    let v = w.add(format!("VECTOR('',#{d},1.)"));
    let l = w.add(format!("LINE('',#{p},#{v})"));
    w.add(format!("EDGE_CURVE('',#{from},#{to},#{l},.T.)"))
}

/// What `file` comes to: why it is not built, or how the body differs from what the file holds.
fn outcome(file: &File) -> Result<Option<String>, String> {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let exchange = parse(&file.text).unwrap().exchange;
    let read = import(&exchange, &ReadOptions::default(), &mut cx).unwrap();
    match read.built.first() {
        Some(b) => Ok(differs(&b.body, file)),
        None => Err(format!("{:?}", read.unbuilt)),
    }
}

/// The rim and the notch each say which way round the face is. Where they agree the face is turned
/// or not, and is then refused for the notch's corner at the tip, which the reader does not take
/// yet, however it is written. Where the rim alone is wrong they contradict each other, and it is
/// refused as that; asked in turn they would turn the face over and back for ever. Where the notch
/// alone is wrong it is turned if a bound is marked the outer one, and the body is right.
#[test]
fn a_cone_notched_at_its_tip_is_read_to_an_end_whichever_loops_disagree() {
    for pit in [false, true] {
        for against in [[false, false], [true, true], [true, false], [false, true]] {
            for notch_first in [false, true] {
                for marked in [None, Some(0), Some(1)] {
                    let body = Notched {
                        pit,
                        against,
                        notch_first,
                        marked,
                    };
                    let refused = match (against, marked) {
                        ([true, false], _) => "waits: Seamless",
                        ([false, true], None) => "LoopOrientation",
                        ([false, true], Some(_)) => "",
                        _ => "PoleEdgeOffPole",
                    };
                    match outcome(&body.step()) {
                        Ok(differs) => {
                            assert!(
                                refused.is_empty() && differs.is_none(),
                                "{body:?}: {differs:?}"
                            );
                        }
                        Err(why) => assert!(
                            !refused.is_empty() && why.contains(refused),
                            "{body:?}: {why}"
                        ),
                    }
                }
            }
        }
    }
}

/// A quarter of the flat cone 10 wide and 0.001 high, its round face bounded by one loop
/// through the tip; `against` where that loop is the wrong way round.
fn squat(against: bool) -> File {
    const H: f64 = 1e-3;
    let mut w = Lines::default();
    let (up, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let points = [[0.0; 3], [0.0, 0.0, H], [10.0, 0.0, H], [0.0, 10.0, H]];
    let ends = points.map(|p| {
        let c = w.point(p);
        w.add(format!("VERTEX_POINT('',#{c})"))
    });
    let mut edge = |[a, b]: [usize; 2]| {
        let way = off(points[b], points[a], -1.0);
        line(&mut w, [ends[a], ends[b]], points[a], way)
    };
    let axis = edge([0, 1]);
    let rulings = [edge([0, 2]), edge([0, 3])];
    let across = [edge([1, 2]), edge([1, 3])];
    let f = w.frame(points[1], up, x);
    let arc = w.circle(f, 10.0, [ends[2], ends[3]]);
    let f = w.frame(points[1], up, x);
    let angle = fmath::atan2(10.0, H);
    let cone = w.add(format!("CONICAL_SURFACE('',#{f},10.,{angle:.16})"));
    let mut round = vec![(rulings[1], true), (arc, false), (rulings[0], false)];
    if against {
        turned(&mut round);
    }
    let mut faces: Vec<Face> = vec![(vec![("FACE_BOUND", round)], cone, true)];
    for (o, n, ax, uses) in [
        (
            [0.0; 3],
            [0.0, -1.0, 0.0],
            up,
            vec![(rulings[0], true), (across[0], false), (axis, false)],
        ),
        (
            [0.0; 3],
            [-1.0, 0.0, 0.0],
            up,
            vec![(axis, true), (across[1], true), (rulings[1], false)],
        ),
        (
            points[1],
            up,
            x,
            vec![(across[0], true), (arc, true), (across[1], false)],
        ),
    ] {
        let f = w.frame(o, n, ax);
        let plane = w.add(format!("PLANE('',#{f})"));
        faces.push((vec![("FACE_OUTER_BOUND", uses)], plane, true));
    }
    let slant = (100.0 + H * H).sqrt();
    let (volume, area) = (
        100.0 * PI * H / 12.0,
        2.5 * PI * slant + 10.0 * H + 25.0 * PI,
    );
    let wrongs = against.then_some(0);
    w.solid(
        &faces,
        &[0, 1, 2, 3],
        &wrongs.into_iter().collect(),
        volume,
        area,
    )
}

#[test]
fn a_quarter_of_a_flat_cone_imports_whole_whichever_way_its_loop_runs() {
    for against in [false, true] {
        assert_eq!(fault(&squat(against), true, true), None, "{against}");
    }
}
