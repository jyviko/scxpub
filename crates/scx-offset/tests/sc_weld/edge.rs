// Written for solidcorex. Apache-2.0.
//! SolidCraft's `weld_edge_tests.rs`: an edge weld's cap lies on the ends of plates standing side
//! by side, its section run along straight pieces and turned about an arc's centre. At a corner
//! the pieces' inner sides meet at its mitre, and the section is turned about the corner on the
//! outer side, or the outer sides run on to the mitre too. Over a fold of the parts the section
//! is turned about the fold's edge; into one the legs stop at its mitre. Reading the plates and
//! refusing sizes are the app's.

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4};

use scx_boolean::{BooleanOp, boolean_all};
use scx_brep::Brep;
use scx_make::{Turn, revolve};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_planar::{Region, Segment, Sense};

use super::{apart, line, moved, moving};
use crate::sc_b12::{
    block, cut, extrude_in, frame, near, p2, polygon, reach_box, sound, vol, with_cx,
};

pub(super) type P2 = [f64; 2];
const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// A cap's section `w` across, its middle on the path: `side` high at its toes and `crown` more
/// (or less) in the middle, on a circle's arc.
#[derive(Clone, Copy)]
pub(super) struct Cap {
    pub(super) w: f64,
    pub(super) side: f64,
    pub(super) crown: f64,
}

/// How thick a flush weld's mark is.
pub(super) const MARK: f64 = 0.2;

pub(super) fn convex(w: f64, h: f64) -> Cap {
    Cap {
        w,
        side: 0.0,
        crown: h,
    }
}

pub(super) fn flush(w: f64) -> Cap {
    Cap {
        w,
        side: MARK,
        crown: 0.0,
    }
}

fn concave(w: f64, d: f64) -> Cap {
    Cap {
        w,
        side: MARK + d,
        crown: -d,
    }
}

impl Cap {
    /// The arc's centre over the path, signed below or above, and its radius.
    fn bow(self) -> (f64, f64) {
        let (a, c) = (0.5 * self.w, self.crown.abs());
        let r = (a * a + c * c) / (2.0 * c);
        (self.side + self.crown - r * self.crown.signum(), r)
    }

    /// How high the section stands `o` off the path.
    fn top(self, o: f64) -> f64 {
        if self.crown == 0.0 {
            return self.side;
        }
        let (z, r) = self.bow();
        z + (r * r - o * o).max(0.0).sqrt() * self.crown.signum()
    }

    fn height(self) -> f64 {
        self.side + self.crown.max(0.0)
    }

    /// The outline of the section's part between the offsets `from` and `to`, each a toe's or
    /// between the toes, its points `(offset, height)` put at `place`. `turns_over` says that
    /// `place` swaps the sides: the outline then runs backward, so it still goes round the same
    /// way.
    pub(super) fn outline(
        self,
        [from, to]: P2,
        place: impl Fn(f64, f64) -> P2,
        turns_over: bool,
    ) -> Vec<Segment> {
        let top = |o: f64| {
            // at a toe the side itself, not the arc's rounding of it
            if o.abs() < 0.5 * self.w {
                self.top(o)
            } else {
                self.side
            }
        };
        let at = |o: f64, z: f64| {
            let [x, y] = place(o, z);
            p2(x, y)
        };
        let ends = |a, b| if turns_over { (b, a) } else { (a, b) };
        let straight = |a: P2, b: P2| {
            let (a, b) = ends(at(a[0], a[1]), at(b[0], b[1]));
            Segment::line(a, b)
        };
        let (a, b) = ([to, top(to)], [from, top(from)]);
        let mut lines = vec![straight([from, 0.0], [to, 0.0])];
        if a[1] > 0.0 {
            lines.push(straight([to, 0.0], a));
        }
        lines.push(if self.crown == 0.0 {
            straight(a, b)
        } else {
            let sense = if self.crown > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            let (a, b) = ends(at(a[0], a[1]), at(b[0], b[1]));
            Segment::arc(at(0.0, self.bow().0), a, b, sense)
        });
        if b[1] > 0.0 {
            lines.push(straight(b, [from, 0.0]));
        }
        if turns_over {
            lines.reverse();
        }
        lines
    }

    fn toes(self) -> P2 {
        [-0.5 * self.w, 0.5 * self.w]
    }

    fn whole(self) -> Vec<Segment> {
        self.outline(self.toes(), |o, z| [o, z], false)
    }

    /// The section's area: its sides' rectangle and a circle's segment on or in it.
    fn area(self) -> f64 {
        if self.crown == 0.0 {
            return self.w * self.side;
        }
        let r = self.bow().1;
        // past a half circle no cap goes, so the half angle is at most a right one
        let half = fmath::asin((0.5 * self.w / r).min(1.0));
        let segment = r * r * (half - fmath::sin(half) * fmath::cos(half));
        self.w * self.side + segment * self.crown.signum()
    }

    /// The integral over the offsets from `from` to `to` of `f` of the offset and the height
    /// there.
    pub(super) fn over(self, [from, to]: P2, f: impl Fn(f64, f64) -> f64) -> f64 {
        let n = 2000;
        let step = (to - from) / f64::from(n);
        let at = |i: i32| {
            let o = from + step * f64::from(i);
            f(o, self.top(o))
        };
        let inner: f64 = (1..n)
            .map(|i| at(i) * if i % 2 == 1 { 4.0 } else { 2.0 })
            .sum();
        (at(0) + inner + at(n)) * step / 3.0
    }

    /// The first moment about the path of the half on one side of it.
    fn moment(self) -> f64 {
        self.over([0.0, 0.5 * self.w], |o, z| o * z)
    }

    /// The integral of the height squared over the whole section.
    fn squared(self) -> f64 {
        self.over(self.toes(), |_, z| z * z)
    }
}

/// The unit way from `a` to `b` and the distance.
pub(super) fn way(a: P2, b: P2) -> (P2, f64) {
    let d = [b[0] - a[0], b[1] - a[1]];
    let l = fmath::hypot(d[0], d[1]);
    (d.map(|v| v / l), l)
}

pub(super) fn left(t: P2) -> P2 {
    [-t[1], t[0]]
}

pub(super) fn flat(p: P2) -> [f64; 3] {
    [p[0], p[1], 0.0]
}

/// `cap` along the straight from `a` to `b`, on z = 0.
fn along_line(cap: Cap, a: P2, b: P2) -> Brep {
    let (t, l) = way(a, b);
    let f = frame(flat(a), flat(t), flat(left(t)));
    extrude_in(&f, cap.whole(), Vec::new(), 0.0, l)
}

/// `outline` turned by `angle` about `f`'s y axis, from its x axis.
pub(super) fn turned(f: &Frame, outline: Vec<Segment>, angle: f64) -> Brep {
    with_cx(|cx| {
        let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
        let turn = Turn::Partial {
            from: 0.0,
            to: angle,
        };
        revolve(&region, f, turn, cx).unwrap().body
    })
}

/// The frame that stands on `at` with x along the level unit `x` and y up.
pub(super) fn standing(at: P2, x: P2) -> Frame {
    // its z is x cross y
    frame(flat(at), [x[1], -x[0], 0.0], flat(x))
}

pub(super) fn unite(bodies: &[Brep]) -> Brep {
    let (first, rest) = bodies.split_first().unwrap();
    if rest.is_empty() {
        return first.clone();
    }
    let rest: Vec<&Brep> = rest.iter().collect();
    with_cx(|cx| boolean_all(first, &rest, BooleanOp::Union, cx))
        .unwrap_or_else(|e| panic!("union: {e:?}"))
        .body
}

/// A block past the plane through `at` square to the unit `way`, on the side `way` points to;
/// `side` is square to `way`.
pub(super) fn past(at: [f64; 3], way: [f64; 3], side: [f64; 3]) -> Brep {
    let r = 15.0;
    let square = polygon(&[[-r, -r], [r, -r], [r, r], [-r, r]]);
    extrude_in(&frame(at, way, side), square, Vec::new(), 0.0, r)
}

/// `cap` along each straight piece through `points`.
fn runs(cap: Cap, points: &[P2]) -> Vec<Brep> {
    points
        .windows(2)
        .map(|p| along_line(cap, p[0], p[1]))
        .collect()
}

/// `pieces`, the runs of `cap` through `points`, joined, each corner a turn to the right: its
/// outer side turned about the corner, or (`sharp`) run on to its mitre.
fn chain(cap: Cap, mut pieces: Vec<Brep>, points: &[P2], sharp: bool) -> Brep {
    let as_is = |o: f64, z: f64| [o, z];
    let [lo, hi] = cap.toes();
    let mut outer = Vec::new();
    for k in 1..points.len() - 1 {
        let b = points[k];
        let (t1, t2) = (way(points[k - 1], b).0, way(b, points[k + 1]).0);
        let (middle, _) = way([0.0; 2], [t1[0] + t2[0], t1[1] + t2[1]]);
        let back = middle.map(|v| -v);
        let mitre = |body: &Brep, w: P2| cut(body, &past(flat(b), flat(w), flat(left(w))));
        pieces[k - 1] = mitre(&pieces[k - 1], middle);
        pieces[k] = mitre(&pieces[k], back);
        if sharp {
            // the outer half run on 5 past the corner each way, and cut at the mitre
            for (t, half, w) in [(t1, [0.0, hi], middle), (t2.map(|v| -v), [lo, 0.0], back)] {
                let f = frame(flat(b), flat(t), flat(left(t)));
                let half = cap.outline(half, as_is, false);
                outer.push(mitre(&extrude_in(&f, half, Vec::new(), 0.0, 5.0), w));
            }
        } else {
            let angle = fmath::acos(t1[0] * t2[0] + t1[1] * t2[1]);
            let half = cap.outline([0.0, hi], as_is, false);
            outer.push(turned(&standing(b, left(t2)), half, angle));
        }
    }
    outer.append(&mut pieces);
    unite(&outer)
}

pub(super) fn one_lump(case: &str, b: &Brep) {
    assert_eq!(b.lumps().count(), 1, "{case}: in pieces");
}

/// `a_convex_cap_along_a_line_is_a_circular_segment_extruded`,
/// `a_flush_edge_weld_is_a_mark_flush_mark_thick`, `a_crowned_face_takes_its_height_...`, the straight caps of `a_concave_cap_dips_its_depth_in_the_middle` and
/// `a_concave_face_deeper_than_half_the_width_is_refused` (a half circle), and the bodies of
/// `the_weld_on_two_plates...`, `three_plates_take_one_cap` and `a_width_asked_narrows_the_cap...`:
/// each section along 30, then turned a quarter about an axis 10 to its left
/// (`a_cap_along_a_line_then_an_arc_follows_the_path`): as its centroid is on the path, the arc
/// adds its length there.
#[test]
fn a_cap_is_its_section_run_along_its_path() {
    let crowned = |side: f64, crown: f64| Cap {
        w: 6.0,
        side,
        crown,
    };
    for (what, cap) in [
        ("convex 6 by 1.5", convex(6.0, 1.5)),
        ("convex 2 by 0.5", convex(2.0, 0.5)),
        ("a half round", convex(6.0, 3.0)),
        ("convex 3 by 0.75", convex(3.0, 0.75)),
        ("flush", flush(6.0)),
        ("sides 1, crown 1", crowned(1.0, 1.0)),
        ("sides 1.5, dip 1", crowned(1.5, -1.0)),
        ("concave", concave(6.0, 1.0)),
        ("a half round dip", concave(2.0, 1.0)),
    ] {
        let run = along_line(cap, [0.0, 0.0], [0.0, 30.0]);
        sound(what, &run);
        near(what, vol(&run), cap.area() * 30.0, 1e-9);
        let (lo, hi) = reach_box(&run);
        assert!(
            (hi[0] - lo[0] - cap.w).abs() < 1e-9 && (hi[2] - cap.height()).abs() < 1e-9,
            "{what}: {lo:?} {hi:?}"
        );

        // the arc turns left about (-10, 30): the section's offsets run in to its axis
        let what = format!("{what}, then an arc");
        let outline = cap.outline(cap.toes(), |o, z| [10.0 + o, z], false);
        let round = turned(&standing([-10.0, 30.0], [1.0, 0.0]), outline, FRAC_PI_2);
        let both = unite(&[run, round]);
        sound(&what, &both);
        one_lump(&what, &both);
        let want = cap.area() * (30.0 + 10.0 * FRAC_PI_2);
        near(&what, vol(&both), want, 1e-9);
    }
}

/// `a_cap_wraps_round_a_corner_with_a_notice`, `a_sharp_corner_runs_the_cap_on_to_its_mitre`, the
/// corner of `a_concave_cap_dips_its_depth_in_the_middle`, and `the_weld_on_a_found_joint_follows_
/// the_plates_turned_and_read_back`: two pieces 30 long turning right by a quarter and an eighth.
/// Each half's first moment `m` about the path gives what the corner takes and adds: at offset
/// `o` each inner side stops `o tan(turn / 2)` short, the wrap adds `turn m`, and running on to
/// the mitre gives back all that the inner sides lost.
#[test]
fn a_cap_round_a_corner_is_turned_about_it_or_runs_on_to_its_mitre() {
    for (what, cap) in [
        ("flush", flush(6.0)),
        ("convex", convex(6.0, 1.5)),
        ("concave", concave(6.0, 1.5)),
    ] {
        for turn in [FRAC_PI_2, FRAC_PI_4] {
            let end = [30.0 * fmath::sin(turn), 30.0 + 30.0 * fmath::cos(turn)];
            let points = [[0.0, 0.0], [0.0, 30.0], end];
            let lost = 2.0 * fmath::tan(0.5 * turn) * cap.moment();
            for (sharp, added) in [(false, turn * cap.moment()), (true, lost)] {
                let case = format!("{what}, turning {turn}, sharp {sharp}");
                let body = chain(cap, runs(cap, &points), &points, sharp);
                sound(&case, &body);
                one_lump(&case, &body);
                near(&case, vol(&body), 60.0 * cap.area() - lost + added, 1e-9);
                if turn == FRAC_PI_2 {
                    // the plates' square corner: covered where the cap runs on, bare where wrapped
                    let post = block([-3.0, 32.8, -1.0], [0.2, 0.2, 6.0]);
                    assert_eq!(apart(&body, &post), !sharp, "{case}: the square corner");
                }
                let body = moved(&body, &moving());
                sound(&format!("{case}, moved"), &body);
                near(&case, vol(&body), 60.0 * cap.area() - lost + added, 1e-9);
            }
        }
    }
}

/// `legs_over_a_fold_flow_round_it_or_stop_at_its_mitre`: two legs 40 long, 12 wide, down over a
/// block's edge and up a wall from its floor. Turned about the edge by `a`, each offset's height
/// `z` sweeps `a z^2 / 2`; at the mitre of a square inside fold both legs together lose `z^2`.
#[test]
fn a_cap_over_a_fold_flows_round_it_and_stops_at_its_mitre_in_one() {
    let leg = |cap: Cap, at: [f64; 3], t: [f64; 3], s: [f64; 3]| {
        extrude_in(&frame(at, t, s), cap.whole(), Vec::new(), 0.0, 40.0)
    };
    let half = FRAC_1_SQRT_2;
    for (what, cap) in [("flush", flush(12.0)), ("convex", convex(12.0, 1.5))] {
        let legs = 80.0 * cap.area();
        // along the top to its edge at x = 0, then down the side that faces -x
        let edge = [0.0, 6.0, 0.0];
        let along = leg(cap, [40.0, 6.0, 0.0], [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]);
        let down = leg(cap, edge, [0.0, 0.0, -1.0], [0.0, -1.0, 0.0]);
        // the section lying down, turned from -x up to z about the edge
        let f = frame(edge, [0.0, 0.0, -1.0], [-1.0, 0.0, 0.0]);
        let lying = cap.outline(cap.toes(), |o, z| [z, o], true);
        let round = turned(&f, lying, FRAC_PI_2);
        let case = format!("{what}, over a fold");
        let body = unite(&[along, down, round]);
        sound(&case, &body);
        one_lump(&case, &body);
        near(
            &case,
            vol(&body),
            legs + 0.5 * FRAC_PI_2 * cap.squared(),
            1e-9,
        );

        // along a floor to a wall at x = 40, then up it
        let foot = [40.0, 6.0, 0.0];
        let across = leg(cap, [0.0, 6.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let up = leg(cap, foot, UP, [0.0, 1.0, 0.0]);
        let y = [0.0, 1.0, 0.0];
        let across = cut(&across, &past(foot, [half, 0.0, half], y));
        let up = cut(&up, &past(foot, [-half, 0.0, -half], y));
        let case = format!("{what}, into a fold");
        let body = unite(&[across, up]);
        sound(&case, &body);
        one_lump(&case, &body);
        near(&case, vol(&body), legs - cap.squared(), 1e-9);
    }
}

/// What falls at the piece's start at (0, 0) along y: over a ramp as long as `h` is high, or over
/// a quarter round.
fn shaped(body: &Brep, h: f64, ramp: bool, w: f64) -> Brep {
    let fall = if ramp {
        line([0.0, 0.0], [h, h])
    } else {
        // about the base `h` in from the end, over from the end's foot to its full height
        Segment::arc(p2(h, 0.0), p2(0.0, 0.0), p2(h, h), Sense::Reversed)
    };
    let m = h + 1.0;
    let outline = vec![
        fall,
        line([h, h], [h, h + m]),
        line([h, h + m], [-m, h + m]),
        line([-m, h + m], [-m, 0.0]),
        line([-m, 0.0], [0.0, 0.0]),
    ];
    // x into the piece, y up
    let f = frame([-0.5 * w - m, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    cut(body, &extrude_in(&f, outline, Vec::new(), 0.0, w + 2.0 * m))
}

/// `tapered_and_rounded_ends_shape_the_cap_within_its_path` and `a_shaped_end_never_cuts_another_
/// piece_of_the_path`: at height `z` a ramp takes `z` off the end, a quarter round as high as the
/// cap `h - sqrt(h^2 - z^2)`. Shaped before the pieces are joined, a mark 0.4 wide that runs back
/// 0.6 beside its own start loses its start's fall only.
#[test]
fn a_cap_s_shaped_end_falls_over_a_ramp_or_a_quarter_round() {
    for (what, cap) in [("flush", flush(6.0)), ("convex", convex(6.0, 1.5))] {
        let h = cap.height();
        let square = along_line(cap, [0.0, 0.0], [0.0, 30.0]);
        let ramp = 0.5 * cap.squared();
        let round = cap.over(cap.toes(), |_, z| {
            let u = (z / h).min(1.0);
            h * z - 0.5 * h * h * (u * (1.0 - u * u).sqrt() + fmath::asin(u))
        });
        for (end, is_ramp, off) in [("a ramp", true, ramp), ("a quarter round", false, round)] {
            let case = format!("{what}, {end}");
            let body = shaped(&square, h, is_ramp, cap.w);
            sound(&case, &body);
            // the round's fall has a root's end where it meets the crest
            near(&case, vol(&body), 30.0 * cap.area() - off, 1e-7);
            assert!(
                reach_box(&body).0[1].abs() < 1e-9,
                "{case}: short of its end"
            );
        }
    }

    let cap = flush(0.4);
    let points = [[0.0, 0.0], [0.0, 30.0], [1.0, 30.0], [1.0, 0.0]];
    let mut pieces = runs(cap, &points);
    pieces[0] = shaped(&pieces[0], MARK, false, cap.w);
    let body = chain(cap, pieces, &points, false);
    let case = "a mark there and back";
    sound(case, &body);
    let corners = 2.0 * (FRAC_PI_2 - 2.0) * cap.moment();
    let fall = cap.w * MARK * MARK * (1.0 - FRAC_PI_4);
    near(case, vol(&body), 61.0 * cap.area() + corners - fall, 1e-9);
}

/// The plate from `x0` to `x1`, its end at `top`.
fn plate(x0: f64, x1: f64, top: f64) -> Brep {
    block([x0, 0.0, top - 15.0], [x1 - x0, 30.0, 15.0])
}

/// A cap on plates whose ends do not lie in one plane: `a_step_less_than_the_cap_is_filled_with_a_
/// notice` (the second end 0.8 under the first: the cap stands on the lower and is cut away in
/// the higher), `a_leaning_end_gives_a_notice` (the second plate turned 2 degrees), and
/// `a_stack_that_widens_along_the_path_takes_each_width_with_a_notice` (two sections end to end).
#[test]
fn a_cap_on_uneven_ends_fills_down_to_the_lowest() {
    let cap = convex(6.0, 1.5);
    let run = |foot: f64| {
        let f = frame([3.0, 0.0, foot], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]);
        extrude_in(&f, cap.whole(), Vec::new(), 0.0, 30.0)
    };
    let step = 0.8;
    let body = cut(&run(-step), &plate(0.0, 3.0, 0.0));
    sound("a step", &body);
    // over the higher plate the half segment above a chord 0.8 up its own circle
    let r = cap.bow().1;
    let rise = 1.5 - step;
    let half = fmath::acos((r - rise) / r);
    let above = 0.5 * r * r * (half - fmath::sin(half) * fmath::cos(half));
    let want = 30.0 * (0.5 * cap.area() + above);
    near("a step", vol(&body), want, 1e-9);
    assert!(apart(&body, &plate(0.0, 3.0, 0.0)), "in the higher plate");

    let lean = 2.0_f64.to_radians();
    let (s, c) = (fmath::sin(lean), fmath::cos(lean));
    // the second plate's end runs from (4.5 - 1.5 c, 1.5 s) down to (4.5 + 1.5 c, -1.5 s)
    let corners = [[-1.5, -15.0], [1.5, -15.0], [1.5, 0.0], [-1.5, 0.0]];
    let f = frame([4.5, 0.0, 0.0], [0.0, -1.0, 0.0], [c, 0.0, -s]);
    let leaning = extrude_in(&f, polygon(&corners), Vec::new(), -30.0, 0.0);
    let foot = -1.5 * s;
    let body = cut(&cut(&run(foot), &plate(0.0, 3.0, 0.0)), &leaning);
    sound("a leaning end", &body);
    let (x1, x2) = (4.5 - 1.5 * c, 4.5 + 1.5 * c);
    // the end, and the plate's side under its high corner, which reaches in over the first plate
    let end = |x: f64| -(x - 4.5) * s / c;
    let side = |x: f64| 1.5 * s - (x1 - x) * c / s;
    // the part of the cap over `floor`, between `from` and `to`
    let over = |from: f64, to: f64, floor: &dyn Fn(f64) -> f64| {
        cap.over([from - 3.0, to - 3.0], |o, z| {
            (foot + z - floor(o + 3.0)).max(0.0)
        })
    };
    // where the cap's top crosses the first plate's end
    let meets = 3.0 - (r * r - fmath::powi(r - 1.5 - foot, 2)).sqrt();
    // where that side comes up through the first plate's end, a hair short of its edge
    let x0 = x1 - 1.5 * s * s / c;
    let want = 30.0
        * (over(meets, x0, &|_| 0.0)
            + over(x0, x1, &side)
            + over(x1, x2, &end)
            + over(x2, 6.0, &|_| foot));
    near("a leaning end", vol(&body), want, 1e-6);

    let widths = [([-3.0, 3.0], 0.0), ([-3.5, 3.0], 15.0)].map(|(toes, from): (P2, f64)| {
        let (w, middle) = (toes[1] - toes[0], 0.5 * (toes[0] + toes[1]));
        let f = frame([3.0 - middle, from, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]);
        extrude_in(&f, convex(w, 1.5).whole(), Vec::new(), 0.0, 15.0)
    });
    let body = unite(&widths);
    sound("widening", &body);
    one_lump("widening", &body);
    let want = 15.0 * (convex(6.0, 1.5).area() + convex(6.5, 1.5).area());
    near("widening", vol(&body), want, 1e-9);
}
