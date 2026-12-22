// Written for solidcorex. Apache-2.0.
//! SolidCraft's `weld_fusion_tests.rs`: a fusion weld's cap on the first sheet, its straight or
//! tapered zone through it into the second, and, melted through, its root. Each is turned whole
//! about the line at every joint of the path and run along it, all united. Sizes, tight arcs and
//! the site are the app's.

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean_all};
use scx_brep::Brep;
use scx_make::{Turn, revolve};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_planar::{Region, Segment, Sense};

use super::{cap, line};
use crate::sc_b12::{extrude_in, frame, near, p2, reach_box, sound, vol, with_cx};

/// The sheets, meeting at z = 0, and the weld's width.
const T1: f64 = 1.0;
const T2: f64 = 1.5;
const W: f64 = 3.0;

/// One body's section across the path.
#[derive(Clone, Copy, Debug)]
enum Piece {
    /// A circle's segment `2 r` across on the face at `z`, `h` high along `side`.
    Dome { r: f64, h: f64, z: f64, side: f64 },
    /// Half widths `top` at the first face and `bottom` at the height `z`.
    Zone { top: f64, bottom: f64, z: f64 },
}

impl Piece {
    /// The section about `x`, or the half of it from the axis `x = 0` out.
    fn section(self, x: f64, whole: bool) -> Vec<Segment> {
        match self {
            Self::Zone { top, bottom, z } => {
                let [a, b] = if whole {
                    [x - top, x - bottom]
                } else {
                    [0.0; 2]
                };
                vec![
                    line([a, -T1], [x + top, -T1]),
                    line([x + top, -T1], [x + bottom, z]),
                    line([x + bottom, z], [b, z]),
                    line([b, z], [a, -T1]),
                ]
            }
            Self::Dome { r, h, z, side } => {
                let big = (r * r + h * h) / (2.0 * h);
                let tip = [0.0, z + side * h];
                let from = if whole { [x - r, z] } else { tip };
                let mut sides = vec![
                    line([if whole { x - r } else { 0.0 }, z], [x + r, z]),
                    Segment::arc(
                        p2(x, z + side * (h - big)),
                        p2(x + r, z),
                        p2(from[0], from[1]),
                        if side > 0.0 {
                            Sense::Forward
                        } else {
                            Sense::Reversed
                        },
                    ),
                ];
                if !whole {
                    sides.push(line(tip, [0.0, z]));
                }
                if side < 0.0 {
                    // the same outline the other way round
                    sides = sides.iter().rev().map(Segment::reversed).collect();
                }
                sides
            }
        }
    }

    /// The section's area times `along`, and the body turned once about the line.
    fn volume(self, along: f64) -> f64 {
        match self {
            Self::Zone { top, bottom, z } => {
                let l = T1 + z;
                (top + bottom) * l * along
                    + PI * l * (top * top + top * bottom + bottom * bottom) / 3.0
            }
            Self::Dome { r, h, .. } => {
                let big = (r * r + h * h) / (2.0 * h);
                let area = big * big * fmath::acos((big - h) / big)
                    - (big - h) * (2.0 * big * h - h * h).sqrt();
                area * along + cap(r, h)
            }
        }
    }

    /// The least and the greatest height.
    fn span(self) -> [f64; 2] {
        match self {
            Self::Zone { z, .. } => [-T1, z],
            Self::Dome { h, z, side, .. } if side > 0.0 => [z, z + h],
            Self::Dome { h, z, .. } => [z - h, z],
        }
    }
}

/// The bodies of a weld reaching `depth` of the way through the second sheet.
fn pieces(tapered: bool, depth: f64) -> Vec<Piece> {
    let [top, bottom] = if tapered {
        [0.5 * W, 0.175 * W]
    } else {
        [0.35 * W; 2]
    };
    let mut made = vec![
        Piece::Dome {
            r: 0.5 * W,
            h: 0.08 * W,
            z: -T1,
            side: -1.0,
        },
        Piece::Zone {
            top,
            bottom,
            z: depth * T2,
        },
    ];
    if depth >= 1.0 {
        made.push(Piece::Dome {
            r: 1.2 * bottom,
            h: 0.05 * W,
            z: T2,
            side: 1.0,
        });
    }
    made
}

/// A path: its joints, its straight legs, and an arc left about a centre from the unit direction
/// there, of a radius and an angle.
#[derive(Default)]
struct Path {
    joints: Vec<[f64; 2]>,
    legs: Vec<[[f64; 2]; 2]>,
    arc: Option<([f64; 2], [f64; 2], f64, f64)>,
}

/// The section in `f` revolved about its y axis.
fn swung(f: &Frame, section: Vec<Segment>, turn: Turn) -> Brep {
    with_cx(|cx| {
        let region = Region::new(section, Vec::new(), cx.doc.resolution()).unwrap();
        revolve(&region, f, turn, cx).unwrap().body
    })
}

/// The body `piece` makes along `path`, its joints turned from +x, as SolidCraft turns them.
fn drawn(piece: Piece, path: &Path) -> Brep {
    turned_from([1.0, 0.0], piece, path)
}

/// [`drawn`], each joint's section turned from the direction `[x, y]`: where its seam lies.
fn turned_from([x, y]: [f64; 2], piece: Piece, path: &Path) -> Brep {
    let mut bodies: Vec<Brep> = path
        .joints
        .iter()
        .map(|&[a, b]| {
            let f = frame([a, b, 0.0], [y, -x, 0.0], [x, y, 0.0]);
            swung(&f, piece.section(0.0, false), Turn::Full)
        })
        .collect();
    for &[a, b] in &path.legs {
        let d = [b[0] - a[0], b[1] - a[1]];
        let l = fmath::hypot(d[0], d[1]);
        let t = d.map(|v| v / l);
        // x across the path and y up, so z runs along it
        let f = frame([a[0], a[1], 0.0], [t[0], t[1], 0.0], [-t[1], t[0], 0.0]);
        bodies.push(extrude_in(&f, piece.section(0.0, true), Vec::new(), 0.0, l));
    }
    if let Some((c, x, radius, to)) = path.arc {
        let f = frame([c[0], c[1], 0.0], [x[1], -x[0], 0.0], [x[0], x[1], 0.0]);
        let partial = Turn::Partial { from: 0.0, to };
        bodies.push(swung(&f, piece.section(radius, true), partial));
    }
    let (first, rest) = bodies.split_first().unwrap();
    let rest: Vec<&Brep> = rest.iter().collect();
    if rest.is_empty() {
        return first.clone();
    }
    with_cx(|cx| boolean_all(first, &rest, BooleanOp::Union, cx))
        .unwrap_or_else(|e| panic!("union of {piece:?}: {e:?}"))
        .body
}

/// Every body of the weld along `path` is one sound solid of its section along `long` and one
/// whole turn at the ends.
fn runs(case: &str, path: &Path, long: f64) {
    for tapered in [false, true] {
        for depth in [0.5, 1.0] {
            for piece in pieces(tapered, depth) {
                let case = format!("{case}, {depth} deep, {piece:?}");
                let body = drawn(piece, path);
                sound(&case, &body);
                near(&case, vol(&body), piece.volume(long), 1e-9);
                let (lo, hi) = reach_box(&body);
                let [low, high] = piece.span();
                assert!(
                    (lo[2] - low).abs() < 1e-9 && (hi[2] - high).abs() < 1e-9,
                    "{case}: {lo:?} to {hi:?}"
                );
            }
        }
    }
}

/// `a_fusion_spot_has_its_cap_its_zone_and_a_root_only_when_melted_through`.
#[test]
fn a_fusion_spot_is_its_cap_its_zone_and_its_root() {
    let path = Path {
        joints: vec![[0.0; 2]],
        ..Path::default()
    };
    runs("spot", &path, 0.0);
}

/// Half a circle of 1.55 about the origin, from +x.
fn half_circle() -> Path {
    Path {
        joints: vec![[1.55, 0.0], [-1.55, 0.0]],
        legs: Vec::new(),
        arc: Some(([0.0; 2], [1.0, 0.0], 1.55, PI)),
    }
}

/// `a_fusion_seam_is_the_spot_drawn_along_its_path`: a line, a line and a quarter turn, and the
/// half circle of 1.55 that `a_fusion_seam_site_takes_the_arcs_the_weld_builds` builds, 0.05
/// wider than the cap's half width.
#[test]
fn a_fusion_seam_runs_its_spot_along_lines_and_arcs() {
    let straight = Path {
        joints: vec![[0.0; 2], [20.0, 0.0]],
        legs: vec![[[0.0; 2], [20.0, 0.0]]],
        arc: None,
    };
    runs("line", &straight, 20.0);
    let bent = Path {
        joints: vec![[0.0; 2], [10.0, 0.0], [20.0, 10.0]],
        legs: vec![[[0.0; 2], [10.0, 0.0]]],
        arc: Some(([10.0; 2], [0.0, -1.0], 10.0, FRAC_PI_2)),
    };
    runs("line and arc", &bent, 10.0 + 10.0 * FRAC_PI_2);
    runs("tight arc", &half_circle(), 1.55 * PI);
}

/// The straight seam's bodies with their ends turned from +y or -y: each cap's seam runs from the
/// pole down the plane the straight run ends in, along that run's end face.
#[test]
fn a_fusion_seam_s_cap_may_have_its_seam_across_the_path() {
    let path = Path {
        joints: vec![[0.0; 2], [20.0, 0.0]],
        legs: vec![[[0.0; 2], [20.0, 0.0]]],
        arc: None,
    };
    for from in [[0.0, 1.0], [0.0, -1.0]] {
        for piece in pieces(false, 1.0) {
            let case = format!("from {from:?}, {piece:?}");
            let body = turned_from(from, piece, &path);
            sound(&case, &body);
            near(&case, vol(&body), piece.volume(20.0), 1e-9);
        }
    }
}

/// The half circle of [`a_fusion_seam_runs_its_spot_along_lines_and_arcs`], its end caps' seams
/// turned out of the arc's radius: from +y the seam runs from the pole square to the arc's end face.
#[test]
#[ignore = "PF6581: from +y refused PoleEdgeAlong; from (0.6, 0.8) a face pair undecided"]
fn a_tight_fusion_arc_s_caps_may_have_their_seams_anywhere() {
    let path = half_circle();
    for from in [[0.0, 1.0], [0.6, 0.8], [0.0, -1.0], [-1.0, 0.0]] {
        for piece in pieces(false, 1.0) {
            let case = format!("from {from:?}, {piece:?}");
            let body = turned_from(from, piece, &path);
            sound(&case, &body);
            near(&case, vol(&body), piece.volume(1.55 * PI), 1e-9);
        }
    }
}

/// `a_sharp_corner_builds_with_a_notice`: at a half width `p` the path 10 and 10 long covers
/// `40 p` less the square both legs hold, and `5/4` of a disc at the ends and outside the corner.
#[test]
fn a_fusion_seam_s_zone_turns_a_sharp_corner() {
    let path = Path {
        joints: vec![[0.0; 2], [10.0, 0.0], [10.0, 10.0]],
        legs: vec![[[0.0; 2], [10.0, 0.0]], [[10.0, 0.0], [10.0, 10.0]]],
        arc: None,
    };
    for piece in pieces(true, 0.5) {
        let body = drawn(piece, &path);
        sound("corner", &body);
        if let Piece::Zone { top, bottom, z } = piece {
            let l = T1 + z;
            let square = l * (top * top + top * bottom + bottom * bottom) / 3.0;
            let want = 20.0 * (top + bottom) * l + (1.25 * PI - 1.0) * square;
            near("corner", vol(&body), want, 1e-9);
        }
    }
}
