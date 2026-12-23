// Written for solidcorex. Apache-2.0.
//! Row `PF5554`: one behaviour for a convex round that would open a closed hollow, whether or
//! not the round is wider than the face it rolls on. The block `40 x 30 x 15` holds a closed
//! hollow `5 <= x <= 35`, `1 <= y <= 2.5`, `10 <= z <= 14.5` behind its front (`y = 0`, a wall
//! 1 thick) under its top (`z = 15`, a roof 0.5 thick). The top front edge's round of radius
//! `r` has its centre at `(y, z) = (r, 15 - r)` and takes the material between its arc and the
//! edge; it reaches the hollow's corner `q = (1, 14.5)` at `|C(r) - q| = r`, the larger root
//! of `r^2 - 3 r + 1.25 = 0`: `r = 2.5`. Every larger round opens the hollow into its face
//! (row `PF7217`): it takes what it takes with no hollow, less the hollow's own share
//! ([`shared`]). Asked to keep cavities ([`Voids::Keep`]) it is refused as
//! `blend_breaks_through`, naming 2.5 less the pin's fit margin (a thousand zones, 0.01).
//!
//! With a trench `3 <= y <= 4`, `z >= 10` along the whole top, the strip in front of it is
//! 3 wide, and R4 and R7 are wider than the strip: built whole by one Boolean (the kept
//! outline by default, the crease trim rolled past), they opened the hollow and built (R7:
//! 175.570452 removed, the hollow's 30 mm of roof and wall gone) while the block with no trench
//! was refused. Alike now: opened, or refused under `Voids::Keep`. Without the hollow the trench's
//! rounds build as before: the ball tangent to the front through the strip's rim `(3, 15)`,
//! its section's area `3 h - (F(r) - F(r - 3))`, `h = sqrt(6 r - 9)`, `F(u) = u/2 sqrt(r^2 -
//! u^2) + r^2/2 asin(u / r)`, along 40 (the pin's volumes).
//!
//! What `Voids::Keep` refuses is joining the round's own air to other air. The same lip inside a sealed
//! cavity (review 1218zz20) rounds into its own cavity and builds as the vented and outer lips
//! do; with the hollow behind its roof (a second cavity) it opens it or is refused, alike. A
//! hollow run out to the outside is no closed cavity: refused under either setting.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{
    BlendAsk, BlendOptions, Breaker, EdgeOverflow, InsertError, Size, Voids, blend_with,
};
use scx_brep::Brep;
use scx_surface::blend::Section;

use crate::probe3_support::{block, cut, edge_at, inside, mm, round, sound, union, vol, with_cx};

/// The block, with the closed hollow and the trench as asked.
fn plate(hollow: bool, trench: bool) -> Brep {
    let mut b = block([0.0, 0.0, 0.0], [40.0, 30.0, 15.0]);
    if hollow {
        b = cut(&b, &block([5.0, 1.0, 10.0], [30.0, 1.5, 4.5]));
    }
    if trench {
        b = cut(&b, &block([-1.0, 3.0, 10.0], [42.0, 1.0, 6.0]));
    }
    b
}

const TOP: [f64; 3] = [20.0, 0.0, 15.0];

/// The top front edge's round of `r` under `overflow` and `voids`.
fn rounded(b: &Brep, r: f64, overflow: EdgeOverflow, voids: Voids) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: vec![edge_at(b, TOP)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        edge_overflow: overflow,
        voids,
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(b, &[ask], &opts, cx)).map(|d| d.done.body)
}

/// A refusal for breaking through, by the top edge's round, naming 2.5 less the margin.
fn breaks_through(b: &Brep, r: f64, overflow: EdgeOverflow, voids: Voids) {
    let e = rounded(b, r, overflow, voids).expect_err("built");
    let InsertError::BreaksThrough(t) = e else {
        panic!("r {r} {overflow:?}: {e}")
    };
    let Breaker::Round { edge, .. } = t.by() else {
        panic!("{t:?}")
    };
    assert_eq!(edge, edge_at(b, TOP));
    let opens = t.opens().expect("a closed form").mm();
    assert!((opens - 2.5).abs() < 1e-12, "r {r} {overflow:?}: {opens}");
    let fit = t.fit().expect("a fit").mm();
    assert!((opens - fit - 1000.0 * 1e-5).abs() < 1e-12, "{fit}");
}

/// The quarter of `r` the plain round takes, along 40.
fn plain(r: f64) -> f64 {
    (1.0 - std::f64::consts::FRAC_PI_4) * r * r * 40.0
}

/// `F(u) = u/2 sqrt(r^2 - u^2) + r^2/2 asin(u / r)` (module docs).
fn under(r: f64, u: f64) -> f64 {
    u / 2.0 * (r * r - u * u).sqrt() + r * r / 2.0 * scx_num::fmath::asin(u / r)
}

/// The hollow's share of what a round of `r` takes, along the hollow's 30: over `1 <= y <= 2.5`
/// the part of its section above the arc about `(r, 15 - drop)` and under its roof `z = 14.5`,
/// up to where the arc reaches the roof. The arc is over the hollow's floor there.
fn shared(r: f64, drop: f64) -> f64 {
    let roof = drop - 0.5;
    let to = if roof < r {
        2.5_f64.min(r - (r * r - roof * roof).sqrt())
    } else {
        2.5
    };
    30.0 * (roof * (to - 1.0) - (under(r, r - 1.0) - under(r, r - to)))
}

/// What the strip's round of `r` takes with no hollow, along 40, and how far under the top its
/// centre lies: the plain quarter up to the strip's 3; wider, the ball through the strip's rim,
/// or rolled past it.
fn strip_takes(r: f64, overflow: EdgeOverflow) -> (f64, f64) {
    if r <= 3.0 {
        return (plain(r), r);
    }
    let drop = match overflow {
        EdgeOverflow::RollPast => r,
        _ => (6.0 * r - 9.0).sqrt(),
    };
    (
        40.0 * (3.0 * drop - (under(r, r) - under(r, r - 3.0))),
        drop,
    )
}

/// The round of `r` opens the hollow: sound, `takes` less the hollow's share removed, and one
/// region of `b`'s gone.
fn opens(b: &Brep, r: f64, overflow: EdgeOverflow, (takes, drop): (f64, f64)) {
    let case = format!("R{r} {overflow:?}");
    let out = rounded(b, r, overflow, Voids::Open).unwrap_or_else(|e| panic!("{case}: {e}"));
    sound(&case, &out);
    let (got, want) = (vol(b) - vol(&out), takes - shared(r, drop));
    assert!((got - want).abs() < 1e-6, "{case}: {got} vs {want}");
    assert_eq!(out.regions().count() + 1, b.regions().count(), "{case}");
}

/// Row `PF7217`: it opens the hollow; keeping cavities, it is refused with its fit.
#[test]
fn a_round_that_reaches_the_hollow_opens_it_or_is_refused_with_its_fit() {
    let b = plate(true, false);
    for overflow in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
        for r in [2.8, 4.0, 7.0] {
            opens(&b, r, overflow, (plain(r), r));
            breaks_through(&b, r, overflow, Voids::Keep);
        }
    }
    let out = round(&b, &[edge_at(&b, TOP)], 2.0).unwrap();
    sound("hollow R2", &out);
    assert!((vol(&b) - vol(&out) - plain(2.0)).abs() < 1e-6);
}

/// The same hollow behind a strip the round is wider than: opened or refused alike, by either
/// overflow (rows `PF5554`, `PF7217`).
#[test]
fn a_round_wider_than_its_strip_opens_the_hollow_or_is_refused_alike() {
    let b = plate(true, true);
    for overflow in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
        for r in [2.8, 4.0, 7.0] {
            opens(&b, r, overflow, strip_takes(r, overflow));
            breaks_through(&b, r, overflow, Voids::Keep);
        }
    }
    let out = round(&b, &[edge_at(&b, TOP)], 2.0).unwrap();
    sound("trench and hollow R2", &out);
    assert!((vol(&b) - vol(&out) - plain(2.0)).abs() < 1e-6);
}

/// Without the hollow the trench's wide rounds build, kept on the strip's rim (the pin's
/// volumes), Full clean.
#[test]
fn a_round_wider_than_its_strip_with_no_hollow_builds() {
    let b = plate(false, true);
    for r in [4.0, 7.0] {
        let out = round(&b, &[edge_at(&b, TOP)], r).unwrap();
        sound(&format!("trench R{r}"), &out);
        let (want, _) = strip_takes(r, EdgeOverflow::KeepEdges);
        let got = vol(&b) - vol(&out);
        assert!((got - want).abs() < 1e-6, "R{r}: {got} vs {want}");
    }
}

/// t2's sealed-lip fixture (review 1218zz20): the same lip and 3-wide strip as [`plate`]'s
/// trench, with no material in front of or above it, inside a cavity sealed in a stock block.
/// `vent` opens the cavity to the outside up a chimney far from the lip; `hollow` cuts the
/// hollow behind the lip's roof, `5 <= x <= to` (past the stock's side `x = 50`: open to the
/// outside).
fn lip(vent: bool, hollow: Option<f64>) -> Brep {
    let stock = block([-10.0, -20.0, -10.0], [60.0, 60.0, 50.0]);
    let blank = block([0.0, -10.0, 0.0], [40.0, 35.0, 30.0]);
    let ledge = block([-1.0, 0.0, -1.0], [42.0, 30.0, 16.0]);
    let trench = block([-2.0, 3.0, 10.0], [44.0, 1.0, 6.0]);
    let mut cavity = cut(&blank, &cut(&ledge, &trench));
    if vent {
        cavity = union(&cavity, &block([10.0, 10.0, 25.0], [8.0, 8.0, 20.0]));
    }
    let mut b = cut(&stock, &cavity);
    if let Some(to) = hollow {
        b = cut(&b, &block([5.0, 1.0, 10.0], [to - 5.0, 1.5, 4.5]));
    }
    b
}

/// The removals of the lip's rounds, R2 to R7, by either overflow, Full clean: the same as
/// the outer strip's and the pin's (R2 the plain quarter; R2.8 the pin's; R4 and R7 under
/// `KeepEdges` the trench-only rounds of [`a_round_wider_than_its_strip_with_no_hollow_builds`],
/// the pin's too).
fn lip_rounds_build(b: &Brep, case: &str) {
    for (r, overflow, want) in [
        (2.0, EdgeOverflow::KeepEdges, plain(2.0)),
        (2.0, EdgeOverflow::RollPast, plain(2.0)),
        (2.8, EdgeOverflow::KeepEdges, 67.299_135_959),
        (2.8, EdgeOverflow::RollPast, 67.299_135_959),
        (4.0, EdgeOverflow::KeepEdges, 120.420_525_540),
        (7.0, EdgeOverflow::KeepEdges, 205.612_796_381),
        (4.0, EdgeOverflow::RollPast, 135.662_523_995),
        (7.0, EdgeOverflow::RollPast, 356.265_278_796),
    ] {
        let out = rounded(b, r, overflow, Voids::Open)
            .unwrap_or_else(|e| panic!("{case} R{r} {overflow:?}: {e}"));
        sound(&format!("{case} R{r} {overflow:?}"), &out);
        let got = vol(b) - vol(&out);
        assert!(
            (got - want).abs() < 1e-6,
            "{case} R{r} {overflow:?}: {got} vs {want}"
        );
    }
}

/// A lip inside a sealed cavity: its faces already border the cavity, so the region a wide
/// round takes past the strip joins only the cavity's own air (the trench is part of it) and
/// builds, as the vented control and the outer strip do (row PF5554, review 1218zz20: the
/// changed-face test refused R4 and R7 here).
#[test]
fn a_wide_round_of_a_lip_inside_a_sealed_cavity_builds_as_a_vented_one() {
    lip_rounds_build(&lip(false, None), "sealed lip");
    lip_rounds_build(&lip(true, None), "vented lip");
}

/// The sealed lip with a closed hollow behind its roof (a second cavity), or with that hollow
/// run out through the stock's side (the outside). The round joins the lip's cavity to the
/// second one, as the outer lip's opens it (row `PF7217`), or keeping cavities is refused,
/// naming the same 2.5. Joining the lip's cavity to the outside is refused under either.
#[test]
fn a_round_inside_a_sealed_cavity_opens_a_second_one_but_not_the_outside() {
    for (to, case) in [(35.0, "second cavity"), (65.0, "outside")] {
        let b = lip(false, Some(to));
        for overflow in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
            for r in [2.8, 4.0, 7.0] {
                breaks_through(&b, r, overflow, Voids::Keep);
                if to < 50.0 {
                    opens(&b, r, overflow, strip_takes(r, overflow));
                } else {
                    breaks_through(&b, r, overflow, Voids::Open);
                }
            }
        }
        let out = round(&b, &[edge_at(&b, TOP)], 2.0).unwrap();
        sound(case, &out);
        assert!((vol(&b) - vol(&out) - plain(2.0)).abs() < 1e-6, "{case}");
    }
}

/// Two rounds of one ask, built by successive Booleans (review 1218zz33): R4 on the strip's
/// side top edge and the top front edge, rolled past, in either order. The second Boolean
/// changes faces the first made (the first round's own); its opening check reads them on its
/// own input. With no hollow both orders build, Full clean, the same; with the hollow both
/// open it (row `PF7217`; the side round ends short of it), and keeping cavities both are
/// refused.
///
/// Row `PF5597`: the removal with no hollow is the union of the two single rounds (their
/// mitred meeting at the strip's corner `(0, 0, 15)`), derived, not read off a body. The front
/// round rolled past takes `3 r - (F(r) - F(r - 3))` of the strip's section along 40; the side
/// round `(1 - pi/4) r^2` along the strip's 3. Both take the corner box where, at height
/// `h = z - (15 - r)`, `x < w` and `y < min(w, 3)`, `w = r - sqrt(r^2 - h^2)` (`w <= 3` up to
/// `h = sqrt(6 r - 9)`): `I = 2 r^2 a - a^3/3 - 2 r F(a) + 3 (r (r - a) - (F(r) - F(a)))`,
/// `a = sqrt(6 r - 9)`. R4: 135.662524 + 10.300888 - 5.988537 = 139.974875. The pin
/// (6ead6f50ca) gives 135.662524 for both orders: the front round alone, the side edge left
/// sharp (docs/12 `two-edge-round-drops-side-edge`).
#[test]
fn two_rounds_of_one_ask_read_each_step_on_its_own_input() {
    let both = |b: &Brep, picks: [[f64; 3]; 2], voids: Voids| {
        let opts = BlendOptions {
            edge_overflow: EdgeOverflow::RollPast,
            voids,
            ..BlendOptions::default()
        };
        let ask = BlendAsk {
            edges: picks.iter().map(|p| edge_at(b, *p)).collect(),
            size: Size::Radius(mm(4.0)),
            section: Section::Circle,
        };
        with_cx(|cx| blend_with(b, &[ask], &opts, cx)).map(|d| d.done.body)
    };
    let side = [0.0, 1.0, 15.0];
    let b = plate(false, true);
    let mut taken = Vec::new();
    for picks in [[side, TOP], [TOP, side]] {
        let out = both(&b, picks, Voids::Open).unwrap_or_else(|e| panic!("{picks:?}: {e}"));
        sound(&format!("{picks:?}"), &out);
        // In the front round's kept material, past the side round's arc: air (the pin keeps it).
        assert!(!inside(&out, [0.5, 2.5, 14.0]), "{picks:?}");
        taken.push(vol(&b) - vol(&out));
    }
    assert!((taken[0] - taken[1]).abs() < 1e-6, "{taken:?}");
    let r: f64 = 4.0;
    let f = |u: f64| under(r, u);
    let a = (6.0 * r - 9.0).sqrt();
    let front = 40.0 * (3.0 * r - (f(r) - f(r - 3.0)));
    let edge = 3.0 * (1.0 - std::f64::consts::FRAC_PI_4) * r * r;
    let corner =
        2.0 * r * r * a - a * a * a / 3.0 - 2.0 * r * f(a) + 3.0 * (r * (r - a) - (f(r) - f(a)));
    let want = front + edge - corner;
    assert!((want - 139.974_875_034).abs() < 1e-8, "{want}");
    for got in &taken {
        assert!((got - want).abs() < 1e-6, "{got} vs {want}");
    }
    let b = plate(true, true);
    for picks in [[side, TOP], [TOP, side]] {
        let out = both(&b, picks, Voids::Open).unwrap_or_else(|e| panic!("{picks:?}: {e}"));
        sound(&format!("hollow {picks:?}"), &out);
        let got = vol(&b) - vol(&out) + shared(r, r);
        assert!((got - want).abs() < 1e-6, "{picks:?}: {got} vs {want}");
        let e = both(&b, picks, Voids::Keep).expect_err("built");
        assert!(matches!(e, InsertError::BreaksThrough(_)), "{picks:?}: {e}");
    }
}
