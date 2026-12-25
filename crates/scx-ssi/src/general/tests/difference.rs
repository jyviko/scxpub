// Written for solidcorex. Apache-2.0.
//! The difference of two spindle tori's forms (rows PF7135, PF8449): the cubic against the two
//! quartics exactly.

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]
#![allow(clippy::disallowed_methods)]

use scx_algo::bernstein::Bernstein2;
use scx_num::vector3d::Point3;

use super::*;

/// The user's spindle: an arc of radius 109/6 about a centre 91/6 off its chord, 20 long.
const BIG: f64 = 91.0 / 6.0;
const SMALL: f64 = 109.0 / 6.0;

fn torus(o: [f64; 3], a: [f64; 3], major: f64, minor: f64) -> SpindleTorus {
    SpindleTorus {
        origin: Point3::new(o[0], o[1], o[2]),
        axis: Vec3::new(a[0], a[1], a[2]),
        major,
        minor,
        part: TorusPart::Lemon,
        within: 0.0,
    }
}

/// The two spindles of the saved file (its solved values, 0.45 um off z, 45 degrees turned).
fn saved() -> SpindlePair {
    SpindlePair::new([
        torus(
            [-1.196988471882654e-13, 0.0, -6.217248937900877e-14],
            [-4.4999999957578967e-5, 0.0, 0.9999999989875],
            15.166666682021013,
            18.16666667948539,
        ),
        torus(
            [
                -8.463986889833963e-14,
                -8.463986889833963e-14,
                -6.217248937900877e-14,
            ],
            [
                -3.181980512339844e-5,
                -3.181980512339843e-5,
                0.9999999989875,
            ],
            15.166666682021015,
            18.16666667948539,
        ),
    ])
    .unwrap()
}

/// `N F` of `t` at the exact point `x`, `N` its axis's squared length, exactly.
fn quartic(t: &SpindleTorus, x: [f64; 3]) -> Expansion {
    let ex = Expansion::of;
    let w = [
        Expansion::difference(x[0], t.origin.x),
        Expansion::difference(x[1], t.origin.y),
        Expansion::difference(x[2], t.origin.z),
    ];
    let a = [ex(t.axis.x), ex(t.axis.y), ex(t.axis.z)];
    let (ww, h, aa) = (dot(&w, &w), dot(&a, &w), dot(&a, &a));
    let r2 = ex(t.major).mul(&ex(t.major));
    let s = ww.add(&r2).sub(&ex(t.minor).mul(&ex(t.minor)));
    let rho = ww.mul(&aa).sub(&h.mul(&h));
    s.mul(&s).mul(&aa).sub(&ex(4.0).mul(&r2).mul(&rho))
}

/// A few points of all sizes about the pair, reproducible.
fn points() -> Vec<[f64; 3]> {
    let mut seed = 0x9e37_79b9_u32;
    let mut next = || {
        seed ^= seed << 13;
        seed ^= seed >> 17;
        seed ^= seed << 5;
        f64::from(seed) / f64::from(u32::MAX) * 2.0 - 1.0
    };
    (0..60)
        .map(|k| {
            let s = [3.0, 10.0, 40.0][k % 3];
            [s * next(), s * next(), s * next()]
        })
        .collect()
}

/// Pairs that differ in all seven numbers, from square axes to a hair, with the saved one.
fn pairs() -> Vec<SpindlePair> {
    let a = torus([1.3, -0.7, 2.1], [0.6, 0.0, 0.8], BIG, SMALL);
    let mut out = vec![saved()];
    for e in [1.0, 0.1, 1e-3, 1e-6, 1e-9, 1e-12] {
        let b = torus(
            [1.3 + 0.7 * e, -0.7 - 0.4 * e, 2.1 + 0.3 * e],
            [0.6 + 0.08 * e, 0.09 * e, 0.8 - 0.06 * e],
            BIG + 0.3 * e,
            SMALL - 0.2 * e,
        );
        let n = b.axis.length();
        let b = SpindleTorus {
            axis: b.axis / n,
            ..b
        };
        out.push(SpindlePair::new([a, b]).unwrap());
    }
    out
}

/// `D` is `|a|^2 |b|^2 (F_B - F_A)` times its power of two, exactly, at any point and for any
/// pair.
#[test]
fn the_cubic_is_the_two_quartics_difference_exactly() {
    for pair in pairs() {
        let d = Difference::of(&pair).unwrap();
        let [ta, tb] = pair.tori();
        let len = |t: &SpindleTorus| {
            let a = [t.axis.x, t.axis.y, t.axis.z].map(Expansion::of);
            dot(&a, &a)
        };
        let n = len(ta).mul(&len(tb));
        // The power of two, read off the unit.
        let one = Expansion::of(2.0_f64.powf((d.unit.mid() / n.enclosure().mid()).log2().round()));
        for x in points() {
            let y = [
                Expansion::difference(x[0], ta.origin.x),
                Expansion::difference(x[1], ta.origin.y),
                Expansion::difference(x[2], ta.origin.z),
            ];
            // `N_A F_A |b|^2` and `N_B F_B |a|^2`.
            let want = quartic(tb, x)
                .mul(&len(ta))
                .sub(&quartic(ta, x).mul(&len(tb)))
                .mul(&one);
            let one_ = Bounded::exact(Bernstein2::constant(1.0));
            let zero = Bounded::exact(Bernstein2::constant(0.0));
            let got = d
                .about(&[zero.clone(), zero.clone(), zero], &one_, &y)
                .unwrap();
            let v = got.f.eval(0.5, 0.5);
            let off = Expansion::of(v).sub(&want).enclosure().mag();
            assert!(off <= got.err, "{off} {}", got.err);
            // `about` a point with no step is the exact value rounded once.
            assert!(off <= 1e-15 * v.abs() + 1e-300, "{off} {v}");
        }
    }
}

/// One torus twice has no difference, also where the axis is written the other way; one last
/// place in one radius has.
#[test]
fn one_torus_has_no_difference() {
    let a = torus([1.3, -0.7, 2.1], [0.6, 0.0, 0.8], BIG, SMALL);
    let back = SpindleTorus { axis: -a.axis, ..a };
    let none = |b| Difference::of(&SpindlePair::new([a, b]).unwrap()).is_none();
    assert!(none(a) && none(back));
    let ulp = SpindleTorus {
        minor: SMALL.next_up(),
        ..a
    };
    assert!(!none(ulp));
}

/// Beside a tip a form's slope grows from nothing, so what a step off it changes the form by is told
/// by the slopes along the step, not by the one at the tip.
#[test]
fn a_step_off_a_tip_is_within_the_bound() {
    let up = [0.0, 0.0, 1.0];
    let (a, b) = (
        torus([0.0; 3], up, 0.5 * BIG, 0.5 * SMALL),
        torus([0.0; 3], up, BIG, SMALL),
    );
    let d = Difference::of(&SpindlePair::new([a, b]).unwrap()).unwrap();
    // the second's tip: `sqrt(minor^2 - major^2)` up, 10 to rounding
    let tip = [Ivl::from(0.0), Ivl::from(0.0), Ivl::from(10.0)];
    let step = 1e-3;
    let bound = d.past(tip, step, 0.0);
    for by in [[step, 0.0, 0.0], [0.0, 0.0, step], [0.0, 0.0, -step]] {
        let form = quartic(&b, [by[0], by[1], 10.0 + by[2]]);
        let moved = (Ivl::from(form.enclosure().mag()) * d.unit).lo;
        assert!(0.0 < moved && moved <= bound, "{by:?}: {moved} {bound}");
    }
}
