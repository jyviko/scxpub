// Written for solidcorex. Apache-2.0.
//! The numbers a law-extension strip is checked by (the pin's `ruled_strip`, #22629), held to
//! closed forms: the ruling angle is measured from the normal, a quarter arc leaning in folds
//! past its axis at `l = r / sin 60`, a far edge strays where it passes beyond the tolerance, and
//! what was not measured is never accepted.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_6};

use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::ruled_strip::{
    FAR_TOLERANCE, FOLD_BISECTIONS, Reach, Refused, StripError, Toward, cut_away, doubled_length,
    far_tolerance, first_length, folds, halved_length, length_between, reach_to, ruling_angle,
    strays, strip_folds, up_to_target,
};

#[test]
fn the_ruling_angle_is_measured_from_the_normal() {
    assert_eq!(ruling_angle(0.0), Ok(FRAC_PI_2));
    assert_eq!(ruling_angle(FRAC_PI_6), Ok(FRAC_PI_2 - FRAC_PI_6));
    assert_eq!(ruling_angle(-FRAC_PI_3), Ok(FRAC_PI_2 + FRAC_PI_3));
    // A right angle stands along the normal, either way: perpendicular to the surface (#31971).
    assert_eq!(ruling_angle(FRAC_PI_2), Ok(0.0));
    assert_eq!(ruling_angle(-FRAC_PI_2), Ok(core::f64::consts::PI));
    assert_eq!(ruling_angle(90f64.to_radians() + 1e-15), Ok(0.0));
    for a in [
        FRAC_PI_2 + 1e-6,
        -FRAC_PI_2 - 1e-6,
        2.0,
        f64::NAN,
        f64::INFINITY,
    ] {
        assert_eq!(ruling_angle(a), Err(StripError::AngleOutOfRange), "{a}");
    }
}

#[test]
fn the_far_tolerance_grows_with_size_and_length() {
    assert_eq!(far_tolerance(10.0, 5.0), FAR_TOLERANCE * 15.0);
}

#[test]
fn a_far_edge_running_against_its_edge_folds() {
    let x = Vec3::new(1.0, 0.0, 0.0);
    assert!(!folds(x, x));
    assert!(!folds(x, Vec3::new(0.5, 3.0, 0.0)));
    assert!(folds(x, Vec3::new(-0.5, 3.0, 0.0)));
    assert!(folds(x, Vec3::new(0.0, 0.0, 0.0)));
    assert!(folds(x, Vec3::new(f64::NAN, 0.0, 0.0)));
}

/// A quarter arc of radius 10 (tangent `10 (-sin phi, cos phi)` per unit of `phi = f pi/2`), its
/// rulings leaning in 60 degrees over a length `l`: the far edge is the arc of radius
/// `10 - l sin 60`, which runs backward past `l = 10 / sin 60 = 11.547` (its rulings cross on the
/// axis).
#[test]
fn an_arc_leaning_in_folds_past_its_axis() {
    let strip = |l: f64| {
        let r = 10.0 - l * fmath::sin(FRAC_PI_3);
        strip_folds(|f| {
            let phi = f * FRAC_PI_2;
            let t = Vec3::new(-fmath::sin(phi), fmath::cos(phi), 0.0);
            Some((t * 10.0, t * r))
        })
    };
    assert_eq!(strip(5.0), Ok(false));
    assert_eq!(strip(11.5), Ok(false));
    assert_eq!(strip(11.6), Ok(true));
    assert_eq!(strip(15.0), Ok(true));
    assert_eq!(strip_folds(|_| None), Err(StripError::NotEvaluated));
}

/// A far edge 1e-4 off its rulings' ends in the middle only (`f = 1/2`): it strays past 5e-5,
/// not past 2e-4. A distance that is not a number, or a tolerance that is not a finite,
/// non-negative number, is no measurement; a tolerance of 0 still accepts a far edge exactly on
/// its rulings' ends.
#[test]
fn a_far_edge_strays_where_it_passes_beyond_the_tolerance_and_is_never_accepted_unmeasured() {
    let at = |f: f64| {
        let off = if f == 0.5 { 1e-4 } else { 0.0 };
        Some((Vec3::new(f, off, 0.0), Vec3::new(f, 0.0, 0.0)))
    };
    assert_eq!(strays(5e-5, at), Ok(true));
    assert_eq!(strays(2e-4, at), Ok(false));
    assert_eq!(strays(1.0, |_| None), Err(StripError::NotEvaluated));
    let on = |f: f64| Some((Vec3::new(f, 0.0, 0.0), Vec3::new(f, 0.0, 0.0)));
    let nan = |f: f64| Some((Vec3::new(f64::NAN, 0.0, 0.0), Vec3::new(f, 0.0, 0.0)));
    assert_eq!(strays(1.0, nan), Err(StripError::NotANumber));
    for tol in [f64::NAN, f64::INFINITY, -1.0] {
        assert_eq!(strays(tol, on), Err(StripError::NotANumber), "{tol}");
    }
    assert_eq!(strays(0.0, on), Ok(false));
}

/// Doubled: 2000 -> 4000. Halved: 2000 -> 1000; between 7.8125 and 15.625: 11.71875 (all exact in binary); between 1e308
/// and 1.6e308, whose sum overflows: 1.3e308. Corners meeting past each other cut a strip away.
#[test]
fn lengths_are_halved_and_bisected_and_corners_cut_a_strip_away() {
    assert_eq!(doubled_length(2000.0), 4000.0);
    assert_eq!(halved_length(2000.0), 1000.0);
    assert_eq!(length_between(7.8125, 15.625), 11.71875);
    assert!((length_between(1e308, 1.6e308) / 1.3e308 - 1.0).abs() < 1e-15);
    let x = Vec3::new(1.0, 0.0, 0.0);
    assert!(!cut_away(Vec3::new(2.0, 1.0, 0.0), x, 1e-9));
    assert!(cut_away(Vec3::new(0.0, 1.0, 0.0), x, 1e-9));
    assert!(cut_away(Vec3::new(-2.0, 0.0, 0.0), x, 1e-9));
}

#[derive(Debug, PartialEq)]
enum Fail {
    Fold,
    Other,
}

/// A strip that folds from `fold` long on, and a target `target` out along it: the cut is the
/// target's distance.
fn strip(fold: f64, target: f64) -> impl FnMut(f64) -> Result<Option<f64>, Fail> {
    move |l| {
        if l >= fold {
            Err(Fail::Fold)
        } else {
            Ok((l >= target).then_some(target))
        }
    }
}

fn fail_folds(e: &Fail) -> Refused {
    match e {
        Fail::Fold => Refused::TooLong { largest: None },
        Fail::Other => Refused::Other,
    }
}

/// A strip refused from `past` long on, naming `past` as the longest that builds (a pole, a
/// turn), and a target `target` out along it.
fn named(past: f64, target: f64) -> impl FnMut(f64) -> Result<Option<f64>, Option<f64>> {
    move |l| {
        if l > past {
            Err(Some(past))
        } else {
            Ok((l >= target).then_some(target))
        }
    }
}

fn too_long(e: &Option<f64>) -> Refused {
    Refused::TooLong { largest: *e }
}

/// What the search finds with `attempt`, and how many strips it tried.
fn searched<E>(
    first: f64,
    longest: f64,
    mut attempt: impl FnMut(f64) -> Result<Option<f64>, E>,
    classify: impl Fn(&E) -> Refused,
) -> (Result<Reach<f64>, E>, usize) {
    let mut tries = 0;
    let got = up_to_target(
        first,
        longest,
        |l| {
            tries += 1;
            attempt(l)
        },
        classify,
    );
    (got, tries)
}

/// The pin's ops `a_target_short_of_the_fold_is_reached_and_one_past_it_folds`: the cylinder
/// strip's arc leaning 60 degrees in folds `10 / sin 60` out. From 2000 long, halved to
/// 7.8125, it reaches a target 4 out; a target 10 out (past 7.8125, short of the fold) is found
/// by bisection toward 15.625; one 14 out (past the fold) is a fold. A strip that never folds
/// and never reaches: missed. Always folding: a fold.
#[test]
fn a_target_short_of_the_fold_is_reached_and_one_past_it_folds() {
    let fold = 10.0 / fmath::sin(FRAC_PI_3);
    assert_eq!(
        up_to_target(2000.0, 2000.0, strip(fold, 4.0), fail_folds),
        Ok(Reach::Cut(4.0))
    );
    assert_eq!(
        up_to_target(2000.0, 2000.0, strip(fold, 10.0), fail_folds),
        Ok(Reach::Cut(10.0))
    );
    assert_eq!(
        up_to_target(2000.0, 2000.0, strip(fold, 14.0), fail_folds),
        Ok(Reach::Folded)
    );
    assert_eq!(
        up_to_target(2000.0, 2000.0, strip(f64::INFINITY, 5000.0), fail_folds),
        Ok(Reach::Missed)
    );
    assert_eq!(
        up_to_target(2000.0, 2000.0, strip(0.0, 1.0), fail_folds),
        Ok(Reach::<f64>::Folded)
    );
}

/// The pin's ops `an_error_that_is_not_a_fold_is_passed_on`, from the longest and from a first
/// length short of it. Folding from 12 on, missed short of 10 and failing otherwise between: the
/// first bisection (from 7.8125 toward 15.625) tries 11.71875. A failure that is not a fold is
/// nearly one there, as the pin takes it (10 to 12 never builds: folded); one that ends the
/// search is passed on.
#[test]
fn an_error_that_is_not_a_fold_is_passed_on() {
    let failing = |_: f64| -> Result<Option<f64>, Fail> { Err(Fail::Other) };
    assert_eq!(
        up_to_target(10.0, 10.0, failing, fail_folds),
        Err(Fail::Other)
    );
    assert_eq!(
        up_to_target(1.0, 10.0, failing, fail_folds),
        Err(Fail::Other)
    );
    let between = |l: f64| -> Result<Option<f64>, Fail> {
        if l >= 12.0 {
            Err(Fail::Fold)
        } else if l < 10.0 {
            Ok(None)
        } else {
            Err(Fail::Other)
        }
    };
    assert_eq!(
        up_to_target(2000.0, 2000.0, between, fail_folds),
        Ok(Reach::Folded)
    );
    let ends = |e: &Fail| match e {
        Fail::Fold => Refused::TooLong { largest: None },
        Fail::Other => Refused::Ends,
    };
    let mut tried = Vec::new();
    let got = up_to_target(
        2000.0,
        2000.0,
        |l| {
            tried.push(l);
            between(l)
        },
        ends,
    );
    assert_eq!(got, Err(Fail::Other));
    assert_eq!(tried.last(), Some(&11.718_75));
}

/// The pin's ops test of the same name. From 1 long the target 10 out is reached by doubling: 1,
/// 2, 4, 8 miss, 16 cuts (5 tries). One past the longest, 2000, is missed after 1, 2, ..., 1024
/// and 2000 (12 tries), never built longer. A first length past the longest, or not positive,
/// starts at the longest.
#[test]
fn a_target_past_the_first_length_is_reached_by_lengthening() {
    let never = f64::INFINITY;
    assert_eq!(
        searched(1.0, 2000.0, strip(never, 10.0), fail_folds),
        (Ok(Reach::Cut(10.0)), 5)
    );
    let mut longest = 0.0_f64;
    let mut far = strip(never, 5000.0);
    let got = searched(
        1.0,
        2000.0,
        |l| {
            longest = longest.max(l);
            far(l)
        },
        fail_folds,
    );
    assert_eq!((got, longest), ((Ok(Reach::Missed), 12), 2000.0));
    for first in [5000.0, 0.0, -1.0, f64::NAN] {
        assert_eq!(
            searched(first, 2000.0, strip(never, 10.0), fail_folds),
            (Ok(Reach::Cut(10.0)), 1),
            "{first}"
        );
    }
}

/// The pin's ops test of the same name. Lengthened past the fold at 11.547 (naming no length):
/// 1, 2, 4, 8 miss, 16 folds, and the target 10 out is found by bisection between 8 and 16 (12
/// folds, 10 cuts); one 14 out is past the fold.
#[test]
fn a_target_lengthened_past_a_fold_is_found_between() {
    let fold = 10.0 / fmath::sin(FRAC_PI_3);
    assert_eq!(
        searched(1.0, 2000.0, strip(fold, 10.0), fail_folds),
        (Ok(Reach::Cut(10.0)), 7)
    );
    assert_eq!(
        up_to_target(1.0, 2000.0, strip(fold, 14.0), fail_folds),
        Ok(Reach::Folded)
    );
}

/// The pin's ops `a_length_the_kernel_names_is_tried_once`: a strip refused past 11.5 that names
/// 11.5. From 2000 the target 10 out is cut at the length named (2 tries); one 14 out, missed
/// there, is bisected for between 11.5 and 2000, every length refused (2 + 24). From 1 long,
/// lengthened to 16 and refused, the length named is tried before any bisection (6). A named
/// length past the strip refused is not tried: halved, as for a fold.
#[test]
fn a_length_the_refusal_names_is_tried_once() {
    assert_eq!(
        searched(2000.0, 2000.0, named(11.5, 10.0), too_long),
        (Ok(Reach::Cut(10.0)), 2)
    );
    assert_eq!(
        searched(2000.0, 2000.0, named(11.5, 14.0), too_long),
        (Ok(Reach::Folded), 2 + FOLD_BISECTIONS)
    );
    assert_eq!(
        searched(1.0, 2000.0, named(11.5, 10.0), too_long),
        (Ok(Reach::Cut(10.0)), 6)
    );
    let past = |l: f64| -> Result<Option<f64>, Option<f64>> {
        if l > 11.5 {
            Err(Some(3000.0))
        } else {
            Ok((l >= 10.0).then_some(10.0))
        }
    };
    assert_eq!(
        up_to_target(2000.0, 2000.0, past, too_long),
        Ok(Reach::Cut(10.0))
    );
}

/// The pin's ops `a_target_past_the_length_the_kernel_names_is_bisected_for`: a strip refused
/// past 13 that names 11.5 reaches a target 12 out by bisection between 11.5 (missed) and the
/// length refused: from 2000, 2000 and 11.5 then 1005.75, ... 12.4709 (13 tries); from 1, 1 ...
/// 16 then 11.5, 13.75, 12.625 (8).
#[test]
fn a_target_past_the_length_the_refusal_names_is_bisected_for() {
    let under = |l: f64| -> Result<Option<f64>, Option<f64>> {
        if l > 13.0 {
            Err(Some(11.5))
        } else {
            Ok((l >= 12.0).then_some(12.0))
        }
    };
    assert_eq!(
        searched(2000.0, 2000.0, under, too_long),
        (Ok(Reach::Cut(12.0)), 13)
    );
    assert_eq!(
        searched(1.0, 2000.0, under, too_long),
        (Ok(Reach::Cut(12.0)), 8)
    );
}

/// The pin's ops `a_failure_at_the_length_the_kernel_names_is_taken_as_too_long`: refused past
/// 11.5, naming 11.5, and failing at 11.5 itself (a sheet closing on itself at a full turn): the
/// target 11 out is bisected for below it. From 1: 1, 2, 4, 8, 16, 11.5, then 9.75, 10.625,
/// 11.0625 (9 tries); from 2000: 2000, 11.5, halved to 5.75, then 8.625, 10.0625, 10.78125,
/// 11.140625 (7). Any other failure at a length no refusal named is the answer (1 try).
#[test]
fn a_failure_at_the_length_the_refusal_names_is_taken_as_too_long() {
    // Err(Some(named)): too long; Err(None): any other failure.
    let edge = |l: f64| -> Result<Option<f64>, Option<f64>> {
        if l > 11.5 {
            Err(Some(11.5))
        } else if l == 11.5 {
            Err(None)
        } else {
            Ok((l >= 11.0).then_some(11.0))
        }
    };
    let classify = |e: &Option<f64>| match e {
        Some(l) => Refused::TooLong { largest: Some(*l) },
        None => Refused::Other,
    };
    assert_eq!(
        searched(1.0, 2000.0, edge, classify),
        (Ok(Reach::Cut(11.0)), 9)
    );
    assert_eq!(
        searched(2000.0, 2000.0, edge, classify),
        (Ok(Reach::Cut(11.0)), 7)
    );
    let other = |_: f64| -> Result<Option<f64>, Option<f64>> { Err(None) };
    assert_eq!(searched(1.0, 2000.0, other, classify), (Err(None), 1));
}

/// The pin's ops test of the same name: a longest length that is not a positive finite length
/// builds nothing, and no strip is tried.
#[test]
fn no_strip_is_tried_without_a_longest_length() {
    for longest in [f64::NAN, 0.0, -1.0, f64::INFINITY] {
        assert_eq!(
            searched(1.0, longest, named(11.5, 10.0), too_long),
            (Ok(Reach::Missed), 0),
            "{longest}"
        );
    }
}

/// The pin's ops `reach_to_a_plane_or_a_box_is_the_farthest_point`: 5 to the plane x = 2 (its
/// normal 3 long) from x = 0, 7 and 3, and 5 (a 3-4-5 triangle) to the unit cube from (4, 5, 1);
/// 0 within the box and for no points; none for a normal of no length or a point not finite.
/// The first length of a body of size 10 is 1.25 of that, at least 1, at most the longest, which
/// it is with nothing to measure to.
#[test]
fn the_first_length_is_a_little_past_the_farthest_point_from_the_target() {
    let p = Point3::new;
    let from = [p(0.0, 0.0, 0.0), p(7.0, 1.0, 1.0), p(3.0, 9.0, -9.0)];
    let plane = |x: f64| Toward::Plane {
        origin: p(2.0, 4.0, 4.0),
        normal: Vec3::new(x, 0.0, 0.0),
    };
    let cube = Toward::Box(Extent3d::from_corners(p(0.0, 0.0, 0.0), p(1.0, 1.0, 1.0)).unwrap());
    assert_eq!(reach_to(&from, plane(3.0)), Some(5.0));
    assert_eq!(
        reach_to(&[p(0.5, 0.5, 0.5), p(4.0, 5.0, 1.0)], cube),
        Some(5.0)
    );
    assert_eq!(reach_to(&[p(0.5, 0.5, 0.5)], cube), Some(0.0));
    assert_eq!(reach_to(&[], cube), Some(0.0));
    assert_eq!(reach_to(&from, plane(0.0)), None);
    assert_eq!(reach_to(&[p(f64::NAN, 0.0, 0.0)], cube), None);

    assert_eq!(first_length(&from, Some(plane(3.0)), 10.0, 500.0), 6.25);
    assert_eq!(
        first_length(&[p(0.5, 0.5, 0.5)], Some(cube), 10.0, 500.0),
        1.0
    );
    assert_eq!(first_length(&from, Some(plane(3.0)), 10.0, 6.0), 6.0);
    assert_eq!(first_length(&from, None, 10.0, 500.0), 500.0);
    assert_eq!(first_length(&from, Some(plane(0.0)), 10.0, 500.0), 500.0);
}
