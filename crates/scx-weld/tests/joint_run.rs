// Written for solidcorex. Apache-2.0.
//! A joint's straight run and where an inside corner's stands off its faces (PF5072, research
//! 107 slice S6): SolidCraft's `cad_geom::run` tests, on scx's types, and closed forms for the
//! cut, the piece and the places beside a run, which that module does not test.

#![allow(clippy::unwrap_used)]

use scx_num::fmath;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_weld::{JointRun, RunPart};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    Vec3::new(x, y, z).normalized().unwrap()
}

/// Ten long along x, with `gap` at its ends.
fn run(gap: [f64; 2]) -> JointRun {
    JointRun {
        path: [p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0)],
        gap,
    }
}

fn close(got: f64, want: f64) {
    assert!((got - want).abs() < 1e-9, "{got} against {want}");
}

/// The face the run lies over is z = 0; the corner opens by an angle between it and a face
/// rising from the run, `air` halving it: the standoff puts the moved run `reach` (and any
/// overlap) off the face, and as far off the rising one.
#[test]
fn the_standoff_follows_the_corner_s_angle_and_its_overlap() {
    for degrees in [90.0_f64, 60.0, 120.0] {
        let half = (degrees / 2.0).to_radians();
        let (cos, sin) = (fmath::cos(half), fmath::sin(half));
        let air = unit(0.0, -cos, sin);
        // The rising face runs along x and up at the whole angle to the base.
        let rising = unit(0.0, fmath::sin(2.0 * half), fmath::cos(2.0 * half));
        for gap in [0.0, 0.5, -4.0] {
            let run = run([gap, gap]);
            let d = run.corner_standoff(air, UnitVec3::Z, Some(rising), 5.0);
            let d = d.unwrap();
            let rise = d * sin;
            close(rise, 5.0 + (-gap).max(0.0));
            let moved = run.moved(air, d);
            for end in moved.path {
                assert!(gap + end.z >= 5.0 - 1e-9, "{degrees} gap {gap}: {d}");
                let off = (end - run.path[0]).dot(*rising).abs();
                assert!(off >= 5.0 - 1e-9, "{degrees} gap {gap}: {off}");
            }
        }
    }
    let square = unit(0.0, -1.0, 1.0);
    let rising = Some(UnitVec3::Y);
    let d = run([0.0; 2]).corner_standoff(square, UnitVec3::Z, rising, 5.0);
    close(d.unwrap(), 5.0 * core::f64::consts::SQRT_2);
    let low = unit(0.0, -3.0_f64.sqrt(), 1.0);
    let d = run([-4.0; 2]).corner_standoff(low, UnitVec3::Z, None, 5.0);
    close(d.unwrap(), 18.0);
    let flat = run([0.0; 2]).corner_standoff(-UnitVec3::Y, UnitVec3::Z, None, 5.0);
    assert_eq!(flat, None, "no angle to look into");
}

#[test]
fn a_run_moved_off_a_corner_comes_back() {
    let run = run([1.0, 2.0]);
    let out = run.moved(UnitVec3::Z, 3.0);
    assert_eq!(out.path, [p(0.0, 0.0, 3.0), p(10.0, 0.0, 3.0)]);
    assert_eq!(out.moved(UnitVec3::Z, -3.0), run);
}

/// A tapered run: `air` does not halve the corner. With `|air . n|` 0.795768 off the base and
/// 0.766811 off the rising face, `reach` 1 and gaps 0 and 0.1, the base alone asks 1.256648,
/// which leaves the rising face only 0.963611 away; the standoff is the rising face's
/// 1 / 0.766811, so the moved run lies at least `reach` off both.
#[test]
fn a_tapered_run_s_standoff_clears_both_faces() {
    let (q, t) = (0.795768_f64, 0.766811_f64);
    let across = (1.0 - q * q).sqrt();
    let air = unit(0.0, -across, q);
    // The rising face's normal: `t` along `air`, the rest along x.
    let w = (1.0 - t * t).sqrt();
    let rising = unit(w, -t * across, t * q);
    let run = run([0.0, 0.1]);
    let base = run.corner_standoff(air, UnitVec3::Z, None, 1.0);
    close(base.unwrap(), 1.0 / q);
    let d = run.corner_standoff(air, UnitVec3::Z, Some(rising), 1.0);
    let d = d.unwrap();
    close(d, 1.0 / t);
    assert!(d * q >= 1.0 - 1e-9 && d * t >= 1.0 - 1e-9, "{d}");
}

/// A piece is told as all of the run, some of it or none of it, whichever way it points and
/// however far its ends lie off the run. A piece of no length is none of it, where SolidCraft
/// answers as for the whole run.
#[test]
fn a_piece_is_all_some_or_none_of_the_run() {
    let run = run([0.0; 2]);
    let part = |a: f64, b: f64| run.part([p(a, 1.0, 0.0), p(b, 1.0, 0.0)], 1e-3);
    assert_eq!(part(0.0, 10.0), RunPart::Whole);
    assert_eq!(part(9.9995, 0.0005), RunPart::Whole);
    assert_eq!(part(-5.0, 20.0), RunPart::Whole);
    assert_eq!(part(2.5, 7.5), RunPart::Between([0.25, 0.75]));
    assert_eq!(part(7.5, 2.5), RunPart::Between([0.25, 0.75]));
    assert_eq!(part(5.0, 20.0), RunPart::Between([0.5, 1.0]));
    assert_eq!(part(5.0, 5.0), RunPart::Nothing);
    assert_eq!(part(12.0, 20.0), RunPart::Nothing);
    // A run shorter than twice the tolerance: every place on it is within that of both its ends,
    // and still a piece of no length is none of it.
    let short = JointRun {
        path: [p(0.0, 0.0, 0.0), p(1.5e-6, 0.0, 0.0)],
        ..run
    };
    let middle = p(0.75e-6, 0.0, 0.0);
    assert_eq!(short.part([middle; 2], 1e-6), RunPart::Nothing);
    assert_eq!(short.part(short.path, 1e-6), RunPart::Whole);
    let point = JointRun {
        path: [Point3::ORIGIN; 2],
        gap: [0.0; 2],
    };
    assert_eq!(point.part(run.path, 1e-3), RunPart::Nothing);
}

#[test]
fn a_cut_run_reads_its_gap_along_it() {
    let cut = run([1.0, 3.0]).cut([0.25, 0.5]);
    assert_eq!(cut.path, [p(2.5, 0.0, 0.0), p(5.0, 0.0, 0.0)]);
    assert_eq!(cut.gap, [1.5, 2.0]);
}

/// Beside a run along x with `air` up, the way across is y: the middle, then the mean gap to
/// either side. Along `air` itself there is no way across, and only the middle is left.
#[test]
fn a_face_is_looked_for_at_the_middle_and_to_either_side() {
    let run = run([1.0, 3.0]);
    assert_eq!(run.across(UnitVec3::Z), Some(-UnitVec3::Y));
    let beside = run.beside(UnitVec3::Z);
    assert_eq!(beside.off, 2.0);
    let (middle, sides) = (p(5.0, 0.0, 0.0), [p(5.0, -2.0, 0.0), p(5.0, 2.0, 0.0)]);
    assert_eq!(beside.tries, [middle, sides[0], sides[1]]);
    assert_eq!(run.across(UnitVec3::X), None);
    assert_eq!(run.beside(UnitVec3::X).tries, [middle]);
}
