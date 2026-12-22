// Written for solidcorex. Apache-2.0.
//! SolidCraft's `weld_tab_slot_tests.rs`: a tab stands through a slot in a plate, its top flush
//! with the plate's. The butt weld is the clearance round it filled; the edge weld is a cap over
//! the clearance, its section laid along the tab's sides and closed round it, each side's cap as
//! far onto the tab as onto the plate past the gap there. The caps' inner sides meet at the
//! corners' mitres; the outer ones are turned about the tab's corners, or run on to the mitres.
//! Finding the tab, the slot and the gaps is the app's.

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::Brep;

use super::edge::{
    Cap, MARK, P2, convex, flat, flush, left, one_lump, past, standing, turned, unite, way,
};
use super::{apart, moved, moving};
use crate::sc_b12::{
    at, block, cut, extrude_in, extrude_xy, frame, near, polygon, reach_box, sound, union, vol,
};

/// The cap along one side of the tab: its section and how far the slot stands off that side.
#[derive(Clone, Copy)]
struct Along {
    cap: Cap,
    gap: f64,
}

impl Along {
    /// How far the cap reaches out over the plate and in over the tab, from the tab's side.
    fn reach(self) -> P2 {
        let (w, gap) = (self.cap.w, self.gap);
        [0.5 * (w + gap), 0.5 * (w - gap)]
    }

    /// The integral, from `from` to `to` off the tab's side (negative over the tab), of `f` of
    /// the distance off it and the cap's height there.
    fn over(self, [from, to]: P2, f: impl Fn(f64, f64) -> f64) -> f64 {
        let middle = 0.5 * self.gap;
        self.cap
            .over([from - middle, to - middle], |o, z| f(o + middle, z))
    }
}

/// A tab `size` across x and y about the origin, its top on z = 0, and the caps along its sides
/// facing -x, +y, +x and -y.
struct Tab {
    size: P2,
    sides: [Along; 4],
}

impl Tab {
    fn even(size: P2, cap: Cap, gap: f64) -> Self {
        let sides = [Along { cap, gap }; 4];
        Tab { size, sides }
    }

    /// The tab's corners, clockwise from above, so that the plate is to the left of each side:
    /// side `k` runs from corner `k`.
    fn corners(&self) -> [P2; 4] {
        let [x, y] = self.size.map(|v| 0.5 * v);
        [[-x, -y], [-x, y], [x, y], [x, -y]]
    }

    fn length(&self, k: usize) -> f64 {
        self.size[(k + 1) % 2]
    }

    /// The caps along the four sides and round the four corners, joined. A wrapped corner is
    /// the section of the side before it turned.
    fn body(&self, sharp: bool) -> Brep {
        let corners = self.corners();
        let ways: Vec<P2> = (0..4)
            .map(|k| way(corners[k], corners[(k + 1) % 4]).0)
            .collect();
        // the way straight through corner `k`, square to its mitre
        let through = |k: usize| {
            let (a, b) = (ways[(k + 3) % 4], ways[k]);
            way([0.0; 2], [a[0] + b[0], a[1] + b[1]]).0
        };
        // `body` less what lies past corner `k`'s mitre along `w`
        let less = |body: &Brep, k: usize, w: P2| {
            cut(body, &past(flat(corners[k]), flat(w), flat(left(w))))
        };
        let back = |v: P2| v.map(|c| -c);
        let mut pieces = Vec::new();
        for k in 0..4 {
            let Along { cap, gap } = self.sides[k];
            let place = |o: f64, z: f64| [o + 0.5 * gap, z];
            let (toe, edge) = (0.5 * cap.w, -0.5 * gap);
            let (t, next) = (ways[k], (k + 1) % 4);
            // the section's part from `from` out, along the side's line from `a` to `b` off
            // corner `corner`
            let run = |from: f64, corner: usize, [a, b]: P2| {
                let f = frame(flat(corners[corner]), flat(t), flat(left(t)));
                let section = cap.outline([from, toe], place, false);
                extrude_in(&f, section, Vec::new(), a, b)
            };
            let side = less(&run(-toe, k, [0.0, self.length(k)]), k, back(through(k)));
            pieces.push(less(&side, next, through(next)));
            if sharp {
                // the outer part run on 5 past the side's ends, and cut at their mitres
                let before = run(edge, k, [-5.0, 0.0]);
                pieces.push(less(&before, k, back(through(k))));
                let after = run(edge, next, [0.0, 5.0]);
                pieces.push(less(&after, next, through(next)));
            } else {
                let outer = cap.outline([edge, toe], place, false);
                let f = standing(corners[next], left(ways[next]));
                pieces.push(turned(&f, outer, FRAC_PI_2));
            }
        }
        unite(&pieces)
    }

    /// The volume of the caps, where no two of them share more than a mitre. A strip of a cap
    /// over the tab is shorter by its distance in at either end, till the mitres meet; one over
    /// the plate is as long as the side, and (`sharp`) longer by its distance out at either end,
    /// or each corner turns it through a right angle.
    fn volume(&self, sharp: bool) -> f64 {
        let more = if sharp { 2.0 } else { FRAC_PI_2 };
        (0..4)
            .map(|k| {
                let (side, length) = (self.sides[k], self.length(k));
                let [out, on_tab] = side.reach();
                let inner = side.over([-on_tab.min(0.5 * length), 0.0], |u, z| {
                    z * (length + 2.0 * u)
                });
                inner + side.over([0.0, out], |u, z| z * (length + more * u))
            })
            .sum()
    }

    /// The bounds in x, y and z round a tab whose sides are alike.
    fn bounds(&self) -> [P2; 3] {
        let Along { cap, .. } = self.sides[0];
        let out = self.sides[0].reach()[0];
        let [x, y] = self.size.map(|v| 0.5 * v + out);
        [[-x, x], [-y, y], [0.0, cap.side + cap.crown]]
    }
}

/// SolidCraft's tab, and the slot 0.3 wider all round.
const TAB: P2 = [20.0, 6.0];
const SLOT: P2 = [20.6, 6.6];

/// The rectangle `size` about the origin, counter-clockwise.
fn about([x, y]: P2) -> [P2; 4] {
    let (x, y) = (0.5 * x, 0.5 * y);
    [[-x, -y], [x, -y], [x, y], [-x, y]]
}

/// The caps round `tab`, sound, in one piece and of the volume they should have.
fn held(case: &str, tab: &Tab, sharp: bool) -> Brep {
    let body = tab.body(sharp);
    sound(case, &body);
    one_lump(case, &body);
    near(case, vol(&body), tab.volume(sharp), 1e-9);
    body
}

/// `body`'s bounds in x, y and z, each a low and a high.
fn bounded(case: &str, body: &Brep, want: [P2; 3]) {
    let (lo, hi) = reach_box(body);
    for (k, [a, b]) in want.into_iter().enumerate() {
        assert!(
            (lo[k] - a).abs() < 1e-6 && (hi[k] - b).abs() < 1e-6,
            "{case}, axis {k}: {} .. {} for {a} .. {b}",
            lo[k],
            hi[k]
        );
    }
}

/// `the_butt_weld_fills_the_clearance_round_the_tab_through_the_plate`, and the butt welds of
/// `a_butt_or_an_edge_weld_on_a_flush_tab_runs_round_its_slot_from_its_settings`: the ring
/// between the slot and the tab, through the plate or 2 deep. Joined to the plate, it leaves the
/// tab's own hole that far down.
#[test]
fn the_clearance_round_a_flush_tab_is_filled_through_the_plate_or_part_way() {
    let slot = extrude_xy(polygon(&about(SLOT)), -7.0, 1.0);
    let plate = cut(&block([-30.0, -30.0, -6.0], [60.0, 60.0, 6.0]), &slot);
    let mut tab = about(TAB);
    tab.reverse();
    let ring = 20.6 * 6.6 - 20.0 * 6.0;
    for deep in [6.0, 2.0] {
        let case = format!("{deep} deep");
        let (slot, hole) = (polygon(&about(SLOT)), polygon(&tab));
        let fill = extrude_in(&at([0.0; 3]), slot, vec![hole], -deep, 0.0);
        sound(&case, &fill);
        one_lump(&case, &fill);
        near(&case, vol(&fill), ring * deep, 1e-12);
        bounded(&case, &fill, [[-10.3, 10.3], [-3.3, 3.3], [-deep, 0.0]]);
        assert!(apart(&plate, &fill), "{case}: in the plate");
        let welded = union(&plate, &fill);
        let case = format!("{case}, joined");
        sound(&case, &welded);
        one_lump(&case, &welded);
        let want = (3600.0 - 20.6 * 6.6) * 6.0 + ring * deep;
        near(&case, vol(&welded), want, 1e-12);
    }
}

/// `the_edge_weld_caps_the_clearance_round_the_tab_in_one_piece` 2 wide, and the edge weld 3 wide
/// of `a_butt_or_an_edge_weld_on_a_flush_tab_runs_round_its_slot_from_its_settings`: a ring, the
/// tab's middle bare.
#[test]
fn a_cap_round_a_flush_tab_closes_in_one_ring() {
    for w in [2.0, 3.0] {
        let tab = Tab::even(TAB, convex(w, 0.25 * w), 0.3);
        for sharp in [false, true] {
            let case = format!("{w} wide, sharp {sharp}");
            let body = held(&case, &tab, sharp);
            bounded(&case, &body, tab.bounds());
            let middle = block([-1.0, -1.0, -1.0], [2.0, 2.0, 5.0]);
            assert!(apart(&body, &middle), "{case}: over the tab's middle");
            let body = moved(&body, &moving());
            let case = format!("{case}, moved");
            sound(&case, &body);
            near(&case, vol(&body), tab.volume(sharp), 1e-9);
        }
    }
}

/// `the_edge_weld_caps_the_clearance_round_the_tab_in_one_piece` as wide as the clearance and the
/// plate's thickness, 6.3: the toes on the tab's long sides meet on its middle line. With sides
/// 1 high under a crown of 1 the caps meet there in a valley.
#[test]
fn a_crowned_cap_round_a_flush_tab_closes_over_its_middle() {
    let cap = Cap {
        w: 6.3,
        side: 1.0,
        crown: 1.0,
    };
    let tab = Tab::even(TAB, cap, 0.3);
    for sharp in [false, true] {
        let case = format!("crowned, sharp {sharp}");
        let body = held(&case, &tab, sharp);
        bounded(&case, &body, tab.bounds());
    }
}

/// The same with no sides, as SolidCraft builds it unless told otherwise: along the tab's middle
/// line, from (-7, 0) to (7, 0), the caps meet at no height.
#[test]
fn a_convex_cap_round_a_flush_tab_comes_to_nothing_on_its_middle_line() {
    let tab = Tab::even(TAB, convex(6.3, 0.25 * 6.3), 0.3);
    let body = held("convex", &tab, false);
    bounded("convex", &body, tab.bounds());
}

/// `with_no_clearance_the_butt_weld_is_a_flat_mark_round_the_tab` and
/// `a_cap_round_the_tab_asked_sharp_meets_at_mitres`: 6 wide on the tab's sides, the mark covers
/// the whole tab and 3 more all round, its corners round, or square and `(1 - pi/4) 3^2` more.
#[test]
fn a_flat_mark_round_a_tab_with_no_clearance_covers_it() {
    let tab = Tab::even(TAB, flush(6.0), 0.0);
    // over the plate's square corner, clear of the wrapped mark
    let post = block([12.8, 5.8, -1.0], [0.1, 0.1, 3.0]);
    let straight = 20.0 * 6.0 + 2.0 * 3.0 * 26.0;
    for (sharp, corners) in [(false, 9.0 * PI), (true, 36.0)] {
        let case = format!("flat, sharp {sharp}");
        let body = held(&case, &tab, sharp);
        near(&case, vol(&body), MARK * (straight + corners), 1e-9);
        bounded(&case, &body, tab.bounds());
        assert_eq!(apart(&body, &post), !sharp, "{case}: the square corner");
    }
}

/// `the_cap_round_a_thin_tab_lies_over_its_clearance`: a tab 100 by 0.05, the slot 0.3 wider all
/// round, the cap 0.32 wide: its toes on the tab, 0.01 in from each side, stay 0.03 apart.
#[test]
fn a_cap_round_a_thin_tab_lies_over_its_clearance() {
    let tab = Tab::even([100.0, 0.05], convex(0.32, 0.08), 0.3);
    for sharp in [false, true] {
        let case = format!("thin, sharp {sharp}");
        let body = held(&case, &tab, sharp);
        bounded(&case, &body, tab.bounds());
        let middle = block([-49.0, -0.01, -1.0], [98.0, 0.02, 2.0]);
        assert!(apart(&body, &middle), "{case}: over the tab's middle");
    }
}

/// `the_cap_bridges_the_widest_gap_along_a_side`: the slot stands 1.3 off the side facing +y and
/// 0.3 off the others, so the caps, 7.3 wide, reach 3 and 3.5 in over the tab. The long sides'
/// caps overlap over `0 < y < 1/2`, a strip `2 (7 - y)` long at `y`, and share what lies under
/// the lower of them. Both sections are the same, their toes at the strip's edges: the lower is
/// the nearer toe's, `z(s)` high `s` in from it up to `s = 1/4`, so they share the integral of
/// `(2 (7 - s) + 2 (6.5 + s)) z(s)`.
#[test]
fn a_cap_bridges_the_widest_gap_along_a_side() {
    let cap = convex(7.3, 0.25 * 7.3);
    let sides = [0.3, 1.3, 0.3, 0.3].map(|gap| Along { cap, gap });
    let tab = Tab { size: TAB, sides };
    let case = "a stepped slot";
    let body = tab.body(false);
    sound(case, &body);
    one_lump(case, &body);
    let toe = -0.5 * cap.w;
    let shared = 27.0 * cap.over([toe, toe + 0.25], |_, z| z);
    near(case, vol(&body), tab.volume(false) - shared, 1e-9);
    // the corner after a side is turned with its reach, 4.3 after the one facing +y
    let want = [[-13.8, 14.3], [-6.8, 7.3], [0.0, 0.25 * 7.3]];
    bounded(case, &body, want);
}
