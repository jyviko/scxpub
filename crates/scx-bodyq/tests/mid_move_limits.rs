// Written for solidcorex. Apache-2.0.
//! Moving a sheet's edge onto a line under the caller's limits (PF6522): an edge drafted by a
//! fraction of a degree along the joint is moved for a caller that allows the drift, one 3
//! degrees off is not, no corner goes farther than the caller lets it, and a move that is not
//! made names the corner that keeps it from being made. Every expected place and distance is
//! worked out beside its case.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use crate::along_common::doc;
use scx_bodyq::{
    BodyqError, BodyqRefusal, Line3, MoveLimits, MoveWithin, Moved, Near, move_edge_onto_line,
    move_edge_onto_line_within,
};
use scx_num::fmath;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64) -> Point3 {
    Point3::new(x, y, 0.0)
}

fn coin() -> Length {
    let none = Accuracy::ZERO;
    Near::of(doc().resolution(), none, none, mm(1.0))
        .unwrap()
        .coincidence()
}

/// The line along x at `y`.
fn at(y: f64) -> Line3 {
    Line3 {
        point: p(0.0, y),
        direction: Vec3::new(1.0, 0.0, 0.0),
    }
}

fn limits(drift: f64, travel: f64) -> MoveLimits {
    MoveLimits {
        drift: mm(drift),
        travel: mm(travel),
    }
}

fn within(sheet: &[Point3], edge: usize, line: &Line3, l: MoveLimits) -> MoveWithin {
    move_edge_onto_line_within(sheet, edge, line, coin(), &l).unwrap()
}

fn strict(sheet: &[Point3], edge: usize, line: &Line3) -> Moved {
    move_edge_onto_line(sheet, edge, line, coin()).unwrap()
}

/// How far the two corners slide, to 1e-12 of `want`.
fn slides(got: &MoveWithin, want: [f64; 2]) {
    let [a, b] = got.travel.expect("both corners meet the line");
    assert!((a.mm() - want[0]).abs() < 1e-12, "{a:?} {want:?}");
    assert!((b.mm() - want[1]).abs() < 1e-12, "{b:?} {want:?}");
}

/// A sheet `size` square whose bottom is turned by `deg` about its middle, on y = 0; its sides
/// stand square to that line. Each end lies `size / 2 tan(deg)` off it, given second.
fn drafted(size: f64, deg: f64) -> ([Point3; 4], f64) {
    let off = size / 2.0 * fmath::tan(deg.to_radians());
    (
        [p(0.0, -off), p(size, off), p(size, size), p(0.0, size)],
        off,
    )
}

/// The drift half a degree makes over the first edge of `sheet` (the pin's angular tolerance).
fn half_degree(sheet: &[Point3]) -> f64 {
    sheet[0].distance(sheet[1]) * fmath::sin(0.5_f64.to_radians())
}

#[test]
fn an_edge_drafted_by_less_than_the_drift_allowed_is_moved_at_either_size() {
    for size in [1.0, 100.0] {
        let (sheet, off) = drafted(size, 0.4);
        assert_eq!(strict(&sheet, 0, &at(0.0)), Moved::EdgeNotParallel);
        let drift = half_degree(&sheet);
        let got = within(&sheet, 0, &at(0.0), limits(drift, off));
        let Moved::Polygon(moved) = &got.moved else {
            panic!("{size}: {got:?}")
        };
        assert!(moved[0].distance(p(0.0, 0.0)) < 1e-12);
        assert!(moved[1].distance(p(size, 0.0)) < 1e-12);
        assert_eq!(moved[2..], sheet[2..]);
        slides(&got, [off, off]);
        assert_eq!(got.limiting, None);
        // Allowed half that travel, it stays: the drift alone does not let it go.
        let short = within(&sheet, 0, &at(0.0), limits(drift, off / 2.0));
        assert_eq!(short.moved, Moved::TooFar);
        slides(&short, [off, off]);
        assert!(short.limiting.is_some());
    }
}

/// SolidCraft's drafted isogrid keeps an edge 3 degrees off its joint line unjoined.
#[test]
fn an_edge_three_degrees_off_is_not_moved_however_far_it_may_travel() {
    for size in [1.0, 100.0] {
        let (sheet, off) = drafted(size, 3.0);
        let got = within(&sheet, 0, &at(0.0), limits(half_degree(&sheet), 1e3));
        let want = MoveWithin {
            moved: Moved::EdgeNotParallel,
            travel: None,
            limiting: None,
        };
        assert_eq!(got, want);
        // It is the drift that keeps it: the ends are only `off` from the line (0.026 at 1).
        let drift = sheet[0].distance(sheet[1]) * fmath::sin(3.1_f64.to_radians());
        let got = within(&sheet, 0, &at(0.0), limits(drift, off));
        assert!(matches!(got.moved, Moved::Polygon(_)), "{got:?}");
    }
}

#[test]
fn an_edge_parallel_to_the_line_goes_as_far_as_it_may_and_no_farther() {
    let sheet = [p(0.0, 0.0), p(40.0, 0.0), p(40.0, 20.0), p(0.0, 20.0)];
    let got = within(&sheet, 0, &at(-5.0), limits(0.0, 5.0));
    // The same polygon as the caller who gives no limits has.
    assert_eq!(got.moved, strict(&sheet, 0, &at(-5.0)));
    assert!(matches!(got.moved, Moved::Polygon(_)));
    slides(&got, [5.0, 5.0]);
    let short = within(&sheet, 0, &at(-5.0), limits(0.0, 4.9));
    assert_eq!(short.moved, Moved::TooFar);
    slides(&short, [5.0, 5.0]);
    assert_eq!(short.limiting, Some(0));
}

#[test]
fn a_shallow_edge_beside_it_carries_its_corner_far_and_is_named() {
    // The edge after the bottom rises 1 in 100, so the bottom moved down by 0.01 takes its
    // second corner back to (9, -0.01): sqrt(1 + 0.01^2) along that edge.
    let sheet = [p(0.0, 0.0), p(10.0, 0.0), p(110.0, 1.0), p(0.0, 10.0)];
    let far = fmath::hypot(1.0, 0.01);
    let got = within(&sheet, 0, &at(-0.01), limits(0.0, 1.1));
    let Moved::Polygon(moved) = &got.moved else {
        panic!("{got:?}")
    };
    assert!(moved[1].distance(p(9.0, -0.01)) < 1e-9);
    let [a, b] = got.travel.unwrap();
    assert!((a.mm() - 0.01).abs() < 1e-12 && (b.mm() - far).abs() < 1e-9);
    let short = within(&sheet, 0, &at(-0.01), limits(0.0, 0.5));
    assert_eq!((short.moved, short.limiting), (Moved::TooFar, Some(1)));
    // Beside an edge along the line itself the corner meets the line nowhere.
    let flat = [p(0.0, 0.0), p(10.0, 0.0), p(20.0, 0.0), p(0.0, 10.0)];
    let got = within(&flat, 0, &at(-0.01), limits(0.0, 1e3));
    assert_eq!(got.moved, Moved::NeighbourParallel { edge: 1 });
    assert_eq!((got.travel, got.limiting), (None, Some(1)));
}

#[test]
fn a_move_that_folds_crosses_or_starts_closed_up_names_its_corner() {
    // The right side is 2 high and the left 10: the bottom moved up 5 turns the right one round.
    // Said so with no travel allowed too, as no travel would make it.
    let sheet = [p(0.0, 0.0), p(10.0, 0.0), p(10.0, 2.0), p(0.0, 10.0)];
    for travel in [0.0, 1e3] {
        let got = within(&sheet, 0, &at(5.0), limits(0.0, travel));
        assert_eq!(
            (&got.moved, got.limiting),
            (&Moved::Folds { edge: 1 }, Some(1))
        );
        slides(&got, [5.0, 5.0]);
    }
    // The sides beside the top (4, 10) to (5, 10) meet over it at (40/9, 100/9): moved up past
    // there the top itself turns round. The side at 1 in 2 carries its corner the farther.
    let peak = [p(0.0, 0.0), p(4.0, 10.0), p(5.0, 10.0), p(10.0, 0.0)];
    let got = within(&peak, 1, &at(12.0), limits(0.0, 1e3));
    assert_eq!(
        (got.moved, got.limiting),
        (Moved::Folds { edge: 1 }, Some(2))
    );
    // A notch from the top down to y = 3: the bottom moved to y = 5 crosses its side.
    let notched = [
        p(0.0, 0.0),
        p(10.0, 0.0),
        p(10.0, 10.0),
        p(7.0, 10.0),
        p(7.0, 3.0),
        p(3.0, 3.0),
        p(3.0, 10.0),
        p(0.0, 10.0),
    ];
    let got = within(&notched, 0, &at(5.0), limits(0.0, 1e3));
    assert_eq!(
        (got.moved, got.limiting),
        (Moved::Crosses { edge: 3 }, Some(0))
    );
    // The left side closed up at (0, 20): the top's second corner has nothing to slide along,
    // and that side has no one corner at fault.
    let c = [p(0.0, 0.0), p(40.0, 0.0), p(40.0, 20.0), p(0.0, 20.0)];
    let closed = [c[0], c[1], c[2], c[3], c[3]];
    let got = within(&closed, 2, &at(25.0), limits(0.0, 1e3));
    assert_eq!(
        (got.moved, got.travel, got.limiting),
        (Moved::Collapsed { edge: 3 }, None, Some(3))
    );
    let got = within(&closed, 3, &at(25.0), limits(0.0, 1e3));
    assert_eq!(
        (got.moved, got.limiting),
        (Moved::Collapsed { edge: 3 }, None)
    );
}

fn refused<T: std::fmt::Debug>(got: Result<T, BodyqError>, why: BodyqRefusal) {
    match got {
        Err(BodyqError::Refused(got)) => assert_eq!(got, why),
        other => panic!("{other:?}"),
    }
}

/// A corner whose place on the line overflows is refused, not let past the travel allowed.
#[test]
fn a_corner_sent_past_what_a_coordinate_holds_is_refused() {
    // Beside the bottom, sides at 45 degrees: on y = -1.6e308 a corner has slid sqrt(2) times
    // that, 2.26e308, past the largest double.
    let far = at(-1.6e308);
    let both = [p(0.0, 0.0), p(10.0, 0.0), p(11.0, 1.0), p(1.0, 1.0)];
    // One side upright, whose corner alone comes to lie at a finite place: the second corner
    // overflows, then the first.
    let second = [p(0.0, 0.0), p(10.0, 0.0), p(11.0, 1.0), p(0.0, 1.0)];
    let first = [p(0.0, 0.0), p(10.0, 0.0), p(10.0, 1.0), p(1.0, 1.0)];
    for sheet in [both, second, first] {
        let got = move_edge_onto_line_within(&sheet, 0, &far, coin(), &limits(0.0, 1.0));
        refused(got, BodyqRefusal::NotFinite);
        let got = move_edge_onto_line(&sheet, 0, &far, coin());
        refused(got, BodyqRefusal::NotFinite);
    }
    // Onto y = -10 both corners slide 10 sqrt(2).
    let got = within(&both, 0, &at(-10.0), limits(0.0, 1.0));
    assert_eq!(got.moved, Moved::TooFar);
    assert!(got.limiting.is_some());
    slides(&got, [10.0 * fmath::hypot(1.0, 1.0); 2]);
}

/// A slide whose square overflows is still a length, and too far.
#[test]
fn a_long_slide_that_a_length_holds_is_too_far() {
    let sheet = [p(0.0, 0.0), p(40.0, 0.0), p(40.0, 20.0), p(0.0, 20.0)];
    let got = within(&sheet, 0, &at(-1e200), limits(0.0, 1.0));
    assert_eq!((&got.moved, got.limiting), (&Moved::TooFar, Some(0)));
    for slid in got.travel.unwrap() {
        assert!((slid.mm() / 1e200 - 1.0).abs() < 1e-12, "{slid:?}");
    }
}

/// A sheet notched from the top down to y = 4, its bottom moved through the notch (y = 6) or under
/// it (y = 2), as drawn and 2^515 times as large, where a product of two of its lengths is past the
/// largest double. A power of two scales every step exactly, so the answers are the same.
#[test]
fn a_crossing_is_seen_on_a_sheet_of_any_size() {
    let drawn = [
        (0.0, 0.0),
        (10.0, 0.0),
        (10.0, 10.0),
        (6.0, 10.0),
        (4.0, 4.0),
        (3.0, 10.0),
        (0.0, 10.0),
    ];
    for s in [1.0, fmath::powi(2.0, 515)] {
        let sheet = drawn.map(|(x, y)| p(x * s, y * s));
        let through = within(&sheet, 0, &at(6.0 * s), limits(0.0, 7.0 * s));
        assert_eq!(through.moved, Moved::Crosses { edge: 3 }, "{s}");
        assert_eq!(through.travel, Some([mm(6.0 * s); 2]));
        assert_eq!(
            strict(&sheet, 0, &at(6.0 * s)),
            Moved::Crosses { edge: 3 },
            "{s}"
        );

        let mut under = sheet.to_vec();
        under[0] = p(0.0, 2.0 * s);
        under[1] = p(10.0 * s, 2.0 * s);
        let got = within(&sheet, 0, &at(2.0 * s), limits(0.0, 7.0 * s));
        assert_eq!(got.moved, Moved::Polygon(under.clone()), "{s}");
        assert_eq!(strict(&sheet, 0, &at(2.0 * s)), Moved::Polygon(under));
    }
}

/// A sheet `far` long, all of it left of x = 0, with a notch 2 wide at its right end from the top
/// down to (-3, `tip`). Its bottom, edge 0, is on y = -2.
fn notched(far: f64, tip: f64) -> [Point3; 7] {
    [
        p(-far, -2.0),
        p(0.0, -2.0),
        p(0.0, 10.0),
        p(-2.0, 10.0),
        p(-3.0, tip),
        p(-4.0, 10.0),
        p(-far, 10.0),
    ]
}

/// On a sheet 2^57 long a coordinate counted from its far end steps by 32: the notch's corners all
/// came to lie at one place there, and the bottom moved through the notch crossed nothing.
#[test]
fn a_notch_is_crossed_at_the_far_end_of_a_long_sheet() {
    for far in [16.0, fmath::powi(2.0, 57)] {
        let sheet = notched(far, -1.0);
        let l = limits(0.0, 3.0);
        let got = within(&sheet, 0, &at(0.0), l);
        assert_eq!(got.moved, Moved::Crosses { edge: 3 }, "{far}");
        assert_eq!(got.travel, Some([mm(2.0); 2]));
        assert_eq!(got.limiting, Some(0));
        assert_eq!(strict(&sheet, 0, &at(0.0)), Moved::Crosses { edge: 3 });

        // Half a millimetre under the notch it is clear.
        let mut under = sheet.to_vec();
        (under[0], under[1]) = (p(-far, -1.5), p(0.0, -1.5));
        let got = within(&sheet, 0, &at(-1.5), l);
        assert_eq!(got.moved, Moved::Polygon(under.clone()), "{far}");
        assert_eq!(strict(&sheet, 0, &at(-1.5)), Moved::Polygon(under));
    }
}

/// A notch that reaches past the line by the coincidence and no more is touched, not crossed: told
/// to the last digit at either size.
#[test]
fn a_notch_within_the_coincidence_is_touched_at_any_size() {
    let hair = fmath::powi(2.0, -40);
    for far in [16.0, fmath::powi(2.0, 57)] {
        for (tip, crossed) in [(-0.25, false), (-0.25 - hair, true)] {
            let sheet = notched(far, tip);
            let got = move_edge_onto_line(&sheet, 0, &at(0.0), mm(0.25)).unwrap();
            assert_eq!(
                got == Moved::Crosses { edge: 3 },
                crossed,
                "{far} {tip}: {got:?}"
            );
            assert_eq!(matches!(got, Moved::Polygon(_)), !crossed);
        }
    }
}

/// The side beside the bottom comes down at 45 degrees from `far` away. Moved down to y = -2 the
/// bottom draws it out to (2, -2), through a spike of the sheet whose tip is at (-1, -1.2); at
/// y = -1 it stops short of it.
#[test]
fn a_long_side_drawn_out_through_a_spike_crosses_it() {
    for far in [16.0, fmath::powi(2.0, 57)] {
        let sheet = [
            p(0.0, 0.0),
            p(10.0, 0.0),
            p(10.0, 20.0),
            p(20.0, 20.0),
            p(20.0, -1.2),
            p(-1.0, -1.2),
            p(-1.0, -1.4),
            p(20.0, -1.4),
            p(20.0, -10.0),
            p(-far, -10.0),
            p(-far, far),
        ];
        let l = limits(0.0, 3.0);
        let got = within(&sheet, 0, &at(-2.0), l);
        assert_eq!(got.moved, Moved::Crosses { edge: 4 }, "{far}");
        assert_eq!(got.limiting, Some(0));
        assert_eq!(strict(&sheet, 0, &at(-2.0)), Moved::Crosses { edge: 4 });
        let got = within(&sheet, 0, &at(-1.0), l);
        let Moved::Polygon(moved) = &got.moved else {
            panic!("{far}: {got:?}")
        };
        assert!(moved[0].distance(p(1.0, -1.0)) < 1e-12, "{far}: {moved:?}");
        assert_eq!(moved[1], p(10.0, -1.0));
    }
}

/// Beside the bottom a side rises 3 in 1, and the bottom goes down by 2^55: the corner belongs at a
/// third of that in x, where coordinates step by 2, and no double is within the coincidence of it.
/// It is refused, not placed beside its line.
#[test]
fn a_corner_that_no_coordinate_can_place_is_refused() {
    let far = fmath::powi(2.0, 57);
    let steep = [
        p(0.0, 0.0),
        p(far, 0.0),
        p(3.0 * far, 3.0 * far),
        p(far, 3.0 * far),
    ];
    for down in [1.0, 5.0, 7.0] {
        let line = at(-down * fmath::powi(2.0, 55));
        let l = limits(0.0, 16.0 * far);
        for got in [
            move_edge_onto_line(&steep, 0, &line, coin()),
            move_edge_onto_line_within(&steep, 0, &line, coin(), &l).map(|m| m.moved),
        ] {
            // Told by the two lines' own places for the corner, or by the corner's from them.
            assert!(
                matches!(
                    got,
                    Err(BodyqError::Refused(
                        BodyqRefusal::Unplaced | BodyqRefusal::OffPlane
                    ))
                ),
                "{down}: {got:?}"
            );
        }
    }
    // As small as a wall it is placed.
    let small = steep.map(|c| p(c.x / far, c.y / far));
    let got = strict(&small, 0, &at(-0.25));
    let Moved::Polygon(moved) = &got else {
        panic!("{got:?}")
    };
    assert!(moved[0].distance(p(-0.25 / 3.0, -0.25)) < 1e-15);
}

/// Two corners farther apart than the largest double: which side of an edge the far one lies on
/// cannot be read, so the move is refused, not made.
#[test]
fn a_crossing_that_cannot_be_read_is_refused() {
    let sheet = [
        p(-1.5e308, 0.0),
        p(-1.4e308, 0.0),
        p(-1.4e308, 0.5e308),
        p(1.5e308, 1.0e308),
        p(-1.5e308, 1.2e308),
    ];
    // A power of two, so that no corner's place on the line is rounded.
    let line = at(-fmath::powi(2.0, 1000));
    let got = move_edge_onto_line_within(&sheet, 0, &line, coin(), &limits(0.0, 1e302));
    refused(got, BodyqRefusal::NotFinite);
    refused(
        move_edge_onto_line(&sheet, 0, &line, coin()),
        BodyqRefusal::NotFinite,
    );
}

/// An edge 2^600 long that rises by 2^20 (1 km) over its length drifts from the line by that,
/// though the square of its angle's sine, 2^-1160, is no double above 0.
#[test]
fn a_drift_is_read_on_an_edge_of_any_length() {
    let (far, rise) = (fmath::powi(2.0, 600), fmath::powi(2.0, 20));
    let sheet = [p(0.0, 0.0), p(far, rise), p(far, far), p(0.0, far)];
    let got = within(&sheet, 0, &at(-1.0), limits(rise / 2.0, far));
    assert_eq!(got.moved, Moved::EdgeNotParallel);
    assert_eq!(strict(&sheet, 0, &at(-1.0)), Moved::EdgeNotParallel);

    // The same edge beside the one moved: it does meet the line, 2^580 away, 1 up of 2^20.
    let beside = [p(0.0, 0.0), p(10.0, 0.0), p(10.0, rise), p(-far, rise)];
    let got = within(&beside, 0, &at(1.0), limits(0.0, 1.0));
    assert_eq!((&got.moved, got.limiting), (&Moved::TooFar, Some(0)));
    slides(&got, [far / rise, 1.0]);
}

#[test]
fn a_coincidence_below_zero_or_not_finite_is_refused() {
    let sheet = [p(0.0, 0.0), p(40.0, 0.0), p(40.0, 20.0), p(0.0, 20.0)];
    for (c, why) in [
        (-1e-5, BodyqRefusal::NotPositive),
        (f64::NAN, BodyqRefusal::NotFinite),
        (f64::INFINITY, BodyqRefusal::NotFinite),
    ] {
        let l = limits(0.0, 9.0);
        refused(
            move_edge_onto_line_within(&sheet, 0, &at(-5.0), mm(c), &l),
            why,
        );
        refused(move_edge_onto_line(&sheet, 0, &at(-5.0), mm(c)), why);
    }
}

#[test]
fn a_limit_below_zero_or_not_finite_is_refused() {
    let sheet = [p(0.0, 0.0), p(40.0, 0.0), p(40.0, 20.0), p(0.0, 20.0)];
    for (l, why) in [
        (limits(-1.0, 1.0), BodyqRefusal::NotPositive),
        (limits(1.0, -1.0), BodyqRefusal::NotPositive),
        (limits(f64::NAN, 1.0), BodyqRefusal::NotFinite),
        (limits(1.0, f64::INFINITY), BodyqRefusal::NotFinite),
    ] {
        refused(
            move_edge_onto_line_within(&sheet, 0, &at(-5.0), coin(), &l),
            why,
        );
    }
}
