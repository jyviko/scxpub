// Written for solidcorex. Apache-2.0.
//! [`rechart`], the body-level rechart of a singular tensor chart (row PF2543, SolidCraft's
//! kernel crate `fill.rs` `rechart_tensor` and its tests in `tspline.rs`):
//!
//! - a bicubic Bézier patch whose corner tangents are parallel takes two exact Duffy pole
//!   charts: Full-clean, its area the source's, each chart's pole a collapsed edge;
//! - a diamond trim of the same patch takes one fitted chart on its exact rim, within the
//!   tolerance at the sampled stations (Sampled, [`Owed::GuidedFit`]), every rim edge on the
//!   source and on the trim's lines;
//! - an error budget out of `[0, 1]`, 0 for a fitted trim, and a trim of two points are
//!   refused by name;
//! - the singular patches SolidCraft fits from its cages (recorded from the pin's
//!   `fit_patches`, `tests/data/rechart`) take exact pole charts on their own rims, and one
//!   patch's half and diamond trims keep its curves; every chart on the source, with no
//!   finding (the dissolved cube's equal-length corners too, row PF2551), though the Full check
//!   leaves the pole charts' meetings with their neighbours undecided;
//! - [`nurbs_sheet_recharted`] (SolidCraft's `fitted_nurbs_sheet`, `fitted_nurbs_region_sheet`):
//!   the recorded patches' sheets sew and close as the pin's do (20 faces of the raised face,
//!   a closed 38-face cube, a thickened face from z 0 to 2), a planar patch is a plane face,
//!   a five-sided face is a disc of 25 faces (row PF6470), a net raised a hair keeps its net, and a pole corner takes four exact quarters.
//!
//! [`Owed::GuidedFit`]: scx_num::cert::Owed::GuidedFit

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope, Undecided};
use scx_forms::fill::rechart::chart::singular_corner;
use scx_make::{Bound, Chart, RechartError, nurbs_sheet, nurbs_sheet_recharted, rechart};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_planar::{Region, Segment};
use scx_stitch::Want;
use scx_surface::Surface;

fn doc() -> Document {
    Document::default()
}

fn area_of(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .area
}

/// Clean under the Full check, of class `class`.
#[track_caller]
fn full_clean(body: &Brep, class: Class) {
    full_clean_under(body, class, Proofs::Prove);
}

/// [`full_clean`] under `proofs`.
#[track_caller]
fn full_clean_under(body: &Brep, class: Class, proofs: Proofs) {
    let doc = doc();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(body, &mut cx, Scope::Full).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
    assert_eq!(found.class, class);
}

/// Flawless under the Full check, of class `class`, where the check leaves some face pairs
/// undecided: no finding, and every undecided item an unresolved face-pair search
/// (`SsiRefused`) at a pole chart's meeting with its neighbour cell. The recorded subdivision
/// sheets stop here: the pin's SMLib check passes them, scx's leaves these pairs open (coord
/// test gap, forms-rechart-1).
#[track_caller]
fn flawless(body: &Brep, class: Class) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(body, &mut cx, Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    assert!(
        found
            .undecided
            .iter()
            .all(|u| matches!(u, Undecided::SsiRefused { .. })),
        "{found:?}"
    );
    assert_eq!(found.class, class);
}

fn collapsed(b: &Brep) -> usize {
    b.edges()
        .filter(|e| matches!(e.shape(), EdgeShape::Collapsed))
        .count()
}

/// The pin test's bicubic Bézier (`planar_support_never_flattens…`): a 4 x 4 grid, its middle
/// four points raised 1, and the control beside corner `00` along `v` moved onto the line along
/// `u`, to `(along, 0, 0)`, so the corner's two tangents are parallel while the interior is not
/// planar. The pin moves it onto the `u` control itself (`along` 1): the two tangents then
/// match in length too (row PF2551).
fn cusped_by(along: f64) -> NurbsSurface<3> {
    let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut points = Vec::new();
    for i in 0..4 {
        for j in 0..4 {
            let z = if (1..3).contains(&i) && (1..3).contains(&j) {
                1.0
            } else {
                0.0
            };
            points.push([f64::from(i), f64::from(j), z]);
        }
    }
    // Net order is u outer: (i, j) at 4 i + j. The pin's `points[4] = points[1]` (u fastest)
    // is (0, 1) <- (1, 0); here (0, 1) <- (along, 0).
    points[1] = [along, 0.0, 0.0];
    NurbsSurface::new(k(), k(), Net::new(4, 4, points).unwrap(), None).unwrap()
}

/// [`cusped_by`] halfway: the corner's tangents parallel, one half the other's length.
fn cusped() -> NurbsSurface<3> {
    cusped_by(0.5)
}

/// [`cusped_by`]`(0.25)` made rational (review 1218zv): the moved control `(0, 1)` weighs 2,
/// the other fifteen 1. Its homogeneous control `(0.5, 0, 0, 2)` makes the first row of the
/// Duffy triangle `[00, 10, 11]` (the cut through the corner) exactly one point: with radial
/// degree 6 its x numerator is `0.5 + 0.25 t` and its weight `1 + 0.5 t`, so all seven
/// Euclidean controls are `(0.5, 0, 0)`. The pin's cut keeps its rows resolved (its first row
/// runs from x 0.5 to 1/6).
fn cusped_rational() -> NurbsSurface<3> {
    let s = cusped_by(0.25);
    let mut weights = vec![1.0; 16];
    weights[1] = 2.0;
    NurbsSurface::new(
        s.knot_vector(ParamAxis::U).clone(),
        s.knot_vector(ParamAxis::V).clone(),
        s.points().clone(),
        Some(Net::new(4, 4, weights).unwrap()),
    )
    .unwrap()
}

fn run(
    source: &NurbsSurface<3>,
    wire: &[[f64; 2]],
    tol: f64,
) -> Result<scx_make::Made<Chart>, RechartError> {
    rechart(source, wire, tol, &mut PlainCx::new().cx(&doc()))
}

/// The distance from `p` to the closed polygon `wire`'s sides.
fn off_wire(p: [f64; 2], wire: &[[f64; 2]]) -> f64 {
    (0..wire.len())
        .map(|i| {
            let (a, b) = (wire[i], wire[(i + 1) % wire.len()]);
            let d = [b[0] - a[0], b[1] - a[1]];
            let t = (((p[0] - a[0]) * d[0] + (p[1] - a[1]) * d[1]) / (d[0] * d[0] + d[1] * d[1]))
                .clamp(0.0, 1.0);
            scx_num::fmath::hypot(p[0] - a[0] - t * d[0], p[1] - a[1] - t * d[1])
        })
        .fold(f64::INFINITY, f64::min)
}

/// Every open edge of `body` lies on `source` (its certified foot within 1e-9) over the sides of
/// `wire` (the foot's parameters within 1e-7 of them): the rim is the source's own. The count of
/// open curve edges.
#[track_caller]
fn rim_kept(source: &NurbsSurface<3>, body: &Brep, wire: &[[f64; 2]]) -> usize {
    let surface = Surface::Nurbs(std::sync::Arc::new(source.clone()));
    let mut open = 0;
    for e in body.edges().filter(|e| e.fins().len() == 1) {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        open += 1;
        for f in [0.0, 0.13, 0.57, 0.91, 1.0] {
            let p = curve.point(interval.min() + (interval.max() - interval.min()) * f);
            let foot = surface
                .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .into_foot();
            assert!(foot.distance <= 1e-9, "{} off the source", foot.distance);
            let uv = [foot.at.x, foot.at.y];
            assert!(off_wire(uv, wire) <= 1e-7, "{uv:?} off the trim");
        }
    }
    open
}

const BOX: [[f64; 2]; 4] = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
const DIAMOND: [[f64; 2]; 4] = [[0.5, 0.0], [1.0, 0.5], [0.5, 1.0], [0.0, 0.5]];

/// A singular corner takes two exact Duffy charts, on the source and its rim, with its area.
/// The cut is chosen from the corner's first control rows (row PF2551): where the pin's rows
/// are resolved (tangents half as long, opposite, or the rational corner whose corner cut
/// would collapse a row, review 1218zv) the pin's cut, Full clean; where the pin's first row is
/// one point (the pin's own patch, tangents parallel and of equal length) the cut through the
/// corner, both poles at the corner, Full clean under both proof modes: the two charts cusped
/// at the corner are decided there by the check's cusp proof (row PF5556), their cores alone and
/// the transition out past the joint's dropped run on the sign of the first partials.
#[test]
fn a_singular_corner_takes_two_exact_pole_charts() {
    for (name, s, pin_cut) in [
        ("half", cusped_by(0.5), true),
        ("opposite", cusped_by(-1.0), true),
        ("rational", cusped_rational(), true),
        ("equal", cusped_by(1.0), false),
    ] {
        let made = run(&s, &BOX, 0.05).unwrap();
        assert_eq!(made.faces, Chart::Exact);
        assert_eq!(made.faces.distance(), 0.0);
        assert_eq!(made.body.faces().len(), 2);
        // Each Duffy chart's pole side is a collapsed edge.
        assert_eq!(collapsed(&made.body), 2);
        assert_eq!(rim_kept(&s, &made.body, &BOX), 4, "{name}");
        on_source(&s, &made.body);
        let exact = nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc())).unwrap();
        let (a, b) = (area_of(&made.body), area_of(&exact.body));
        assert!((a - b).abs() <= 1e-9 * b, "{name}: {a} vs {b}");
        let at_corner = made
            .body
            .edges()
            .filter(|e| matches!(e.shape(), EdgeShape::Collapsed))
            .filter(|e| {
                let p = e.start().point();
                [p.x, p.y, p.z] == [0.0; 3]
            })
            .count();
        if pin_cut {
            // The pin's second triangle has its pole on the opposite corner.
            assert_eq!(at_corner, 1, "{name}");
            full_clean(&made.body, Class::Sheet);
        } else {
            assert_eq!(at_corner, 2, "{name}");
            for proofs in [Proofs::Prove, Proofs::Sample] {
                full_clean_under(&made.body, Class::Sheet, proofs);
            }
        }
    }
}

const ABOVE: [Approach; 2] = [Approach::Above; 2];

/// Every face of `body` is the source `source` itself: points across each face's domain have
/// their certified foot on `source` within 1e-9, and where the source's normal there is
/// defined the face's normal is defined too and points the source's way (within 1e-7 of it),
/// so faces meeting along an inner edge are tangent (G1) as the source is, and oriented alike.
#[track_caller]
fn on_source(source: &NurbsSurface<3>, body: &Brep) {
    let surface = Surface::Nurbs(std::sync::Arc::new(source.clone()));
    for f in body.faces() {
        let Surface::Nurbs(chart) = f.surface() else {
            panic!("{:?}", f.surface())
        };
        let (lo, hi) = (chart.domain().min(), chart.domain().max());
        for i in 1..8 {
            for j in 0..=8 {
                let uv = Point2::new(
                    lo.x + (hi.x - lo.x) * f64::from(i) / 8.0,
                    lo.y + (hi.y - lo.y) * f64::from(j) / 8.0,
                );
                let p = f.surface().point(uv);
                let foot = surface
                    .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                    .unwrap()
                    .into_foot();
                assert!(foot.distance <= 1e-9, "{} off the source", foot.distance);
                let Some(m) = surface.normal(foot.at, ABOVE) else {
                    continue;
                };
                let n = f
                    .surface()
                    .normal(uv, ABOVE)
                    .unwrap_or_else(|| panic!("no chart normal at {uv:?}, source {m:?}"));
                let off = (n.as_vec() - m.as_vec()).length();
                assert!(off <= 1e-7, "{off} at {uv:?}");
            }
        }
    }
}

#[test]
fn a_diamond_trim_takes_one_fitted_chart_on_its_exact_rim() {
    let s = cusped();
    let tol = 0.04;
    let made = run(&s, &DIAMOND, tol).unwrap();
    let Chart::Fitted { distance, basis } = made.faces else {
        panic!("{:?}", made.faces)
    };
    assert!(distance <= tol, "{distance}");
    assert_eq!(
        basis,
        Basis::Sampled {
            owed: Owed::GuidedFit
        }
    );
    full_clean(&made.body, Class::Sheet);
    assert!(rim_kept(&s, &made.body, &DIAMOND) >= 4);
}

#[test]
fn an_error_budget_out_of_range_and_a_two_point_trim_are_refused() {
    let s = cusped();
    for tol in [-0.1, 1.5, f64::NAN, f64::INFINITY] {
        assert_eq!(run(&s, &BOX, tol).unwrap_err(), RechartError::Tolerance);
    }
    // The exact charts take no share of the budget; a fitted chart needs one.
    assert_eq!(run(&s, &BOX, 0.0).unwrap().faces, Chart::Exact);
    assert_eq!(run(&s, &DIAMOND, 0.0).unwrap_err(), RechartError::Tolerance);
    assert!(matches!(
        run(&s, &BOX[..2], 0.05).unwrap_err(),
        RechartError::Forms(_)
    ));
}

/// The recorded fit `name` (`tests/data/rechart/<name>.txt`): its sampled deviation (0 where
/// none is recorded) and its patches. Each patch is its degrees and counts, its two knot
/// vectors, then its homogeneous controls `x y z w`, u fastest (the pin's order).
fn recorded(name: &str) -> (f64, Vec<NurbsSurface<3>>) {
    let path = format!(
        "{}/tests/data/rechart/{name}.txt",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let nums = |l: &str| {
        l.split_whitespace()
            .map(|x| x.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    let (mut deviation, mut patches) = (0.0, Vec::new());
    while let Some(line) = lines.next() {
        if let Some(d) = line.strip_prefix("deviation ") {
            deviation = d.parse().unwrap();
            continue;
        }
        let head: Vec<usize> = line
            .strip_prefix("patch ")
            .unwrap()
            .split_whitespace()
            .map(|x| x.parse().unwrap())
            .collect();
        let [p, q, nu, nv] = [head[0], head[1], head[2], head[3]];
        let ku = KnotVector::new(p, nums(lines.next().unwrap())).unwrap();
        let kv = KnotVector::new(q, nums(lines.next().unwrap())).unwrap();
        let h: Vec<Vec<f64>> = (0..nu * nv).map(|_| nums(lines.next().unwrap())).collect();
        // Net order is u outer: (i, j) from the pin's j * nu + i.
        let at = |i: usize, j: usize| &h[j * nu + i];
        let points = (0..nu)
            .flat_map(|i| (0..nv).map(move |j| (i, j)))
            .map(|(i, j)| {
                let c = at(i, j);
                [c[0] / c[3], c[1] / c[3], c[2] / c[3]]
            });
        let weights = (0..nu)
            .flat_map(|i| (0..nv).map(move |j| (i, j)))
            .map(|(i, j)| at(i, j)[3]);
        let points = Net::new(nu, nv, points.collect()).unwrap();
        let weights = Net::new(nu, nv, weights.collect()).unwrap();
        patches.push(NurbsSurface::new(ku, kv, points, Some(weights)).unwrap());
    }
    (deviation, patches)
}

/// The corners of `s`'s domain, `00, 10, 11, 01`.
fn domain_box(s: &NurbsSurface<3>) -> [[f64; 2]; 4] {
    let (lo, hi) = (s.domain().min(), s.domain().max());
    [[lo.x, lo.y], [hi.x, lo.y], [hi.x, hi.y], [lo.x, hi.y]]
}

/// The singular patches of the pin's subdivision fit `name` whose index is in `range` (each
/// one's `fit_patches` patches of an open face with one point raised, a cube with an edge
/// dissolved, a face thickened sharp; the patches of the pin's
/// `sculpted_open_subdivision_charts_retain_their_rim_and_pass_native_checks`,
/// `dissolved_subdivision_cusps_use_exact_pole_charts_and_close_as_cad` and
/// `sharp_thickened_subdivision_sheet_sews_without_singular_planar_supports`): each takes
/// exact pole charts (no added error) on the source ([`on_source`]), its rim the source's own,
/// with no finding (Full clean where `clean`); `count` of them are singular. Every singular
/// corner of these fits has its two tangents parallel and of equal length; the pin's cut gave
/// a dissolved-cube chart a point-sized first row (`DegenerateRow`), this cut gives none (row
/// PF2551).
#[track_caller]
fn singular_patches_take_pole_charts(
    name: &str,
    tol: f64,
    range: core::ops::Range<usize>,
    count: usize,
    clean: bool,
) {
    let (deviation, patches) = recorded(name);
    let mut singular = 0;
    for (i, p) in patches
        .iter()
        .enumerate()
        .filter(|(i, _)| range.contains(i))
    {
        if singular_corner(p).unwrap().is_none() {
            continue;
        }
        singular += 1;
        let wire = domain_box(p);
        let made = run(p, &wire, tol - deviation).unwrap();
        assert_eq!(made.faces, Chart::Exact, "{name} {i}");
        assert!(made.body.faces().len() >= 2, "{name} {i}");
        if clean {
            full_clean(&made.body, Class::Sheet);
        } else {
            flawless(&made.body, Class::Sheet);
        }
        on_source(p, &made.body);
        assert!(rim_kept(p, &made.body, &wire) >= 4, "{name} {i}");
    }
    assert_eq!(singular, count, "{name}");
}

#[test]
fn singular_subdivision_patches_take_exact_pole_charts_on_their_rim_raised_2() {
    singular_patches_take_pole_charts("sculpted2", 0.05, 0..usize::MAX, 4, true);
}

#[test]
fn singular_subdivision_patches_take_exact_pole_charts_on_their_rim_raised_4() {
    singular_patches_take_pole_charts("sculpted4", 0.05, 0..usize::MAX, 4, true);
}

/// The dissolved cube's four singular patches (7, 13, 16, 19), two per test (each patch's
/// Full check takes some 25 s).
#[test]
fn singular_subdivision_patches_take_exact_pole_charts_on_their_rim_dissolved_a() {
    singular_patches_take_pole_charts("dissolved", 0.05, 0..14, 2, false);
}

#[test]
fn singular_subdivision_patches_take_exact_pole_charts_on_their_rim_dissolved_b() {
    singular_patches_take_pole_charts("dissolved", 0.05, 14..usize::MAX, 2, false);
}

#[test]
fn singular_subdivision_patches_take_exact_pole_charts_on_their_rim_thickened() {
    singular_patches_take_pole_charts("thickened", 0.02, 0..usize::MAX, 8, true);
}

/// The pin's `recharted_leaf_trims_keep_original_curves_and_exact_native_pcurves`: the first
/// patch of the raised face, trimmed to its two halves and to a diamond at 0.04; each sheet is
/// flawless, within the tolerance, and its rim on the source's own curves.
#[test]
fn leaf_trims_of_a_singular_patch_keep_its_curves() {
    let (_, patches) = recorded("sculpted2");
    let source = &patches[0];
    assert!(singular_corner(source).unwrap().is_some());
    let halves = [
        [[0.0, 0.0], [0.5, 0.0], [0.5, 1.0], [0.0, 1.0]],
        [[0.5, 0.0], [1.0, 0.0], [1.0, 1.0], [0.5, 1.0]],
    ];
    for wire in halves.iter().chain([&DIAMOND]) {
        let made = run(source, wire, 0.04).unwrap();
        assert!(made.faces.distance() <= 0.04, "{wire:?}");
        full_clean(&made.body, Class::Sheet);
        assert!(rim_kept(source, &made.body, wire) >= 4, "{wire:?}");
    }
}

fn fitted(s: &NurbsSurface<3>, trim: Option<&Bound>, tol: f64) -> scx_make::Made<Chart> {
    nurbs_sheet_recharted(s.clone(), trim, tol, &mut PlainCx::new().cx(&doc())).unwrap()
}

fn stitched(sheets: &[Brep], want: Want) -> Brep {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let refs: Vec<&Brep> = sheets.iter().collect();
    let out = scx_stitch::stitch(&refs, want, &mut cx).unwrap();
    assert!(out.report.left.is_empty(), "{:?}", out.report.left);
    out.done.body
}

/// The pin's `sculpted_open_subdivision_charts_retain_their_rim_and_pass_native_checks`, on
/// [`nurbs_sheet_recharted`]: every patch of the raised face (point 2 or 4) keeps its exact
/// charts (no added error to the fit's own) and keeps its rim; the four sew into 20 faces and
/// 44 curve edges, the pin's counts (scx also writes each pole as a collapsed edge), with no
/// finding. (Each patch's own atlas is checked by
/// `singular_subdivision_patches_take_exact_pole_charts_on_their_rim_raised_*`.)
#[test]
fn sculpted_subdivision_sheets_keep_their_rim_and_sew_as_the_pins() {
    for name in ["sculpted2", "sculpted4"] {
        let (deviation, patches) = recorded(name);
        let mut sheets = Vec::new();
        for p in &patches {
            let made = fitted(p, None, 0.05 - deviation);
            assert_eq!(made.faces, Chart::Exact, "{name}");
            assert!(rim_kept(p, &made.body, &domain_box(p)) >= 4, "{name}");
            sheets.push(made.body);
        }
        let sewn = stitched(&sheets, Want::Sheets);
        assert_eq!(sewn.faces().len(), 20, "{name}");
        assert_eq!(sewn.edges().len() - collapsed(&sewn), 44, "{name}");
        full_clean(&sewn, Class::Sheet);
    }
}

/// The pin's `dissolved_subdivision_cusps_use_exact_pole_charts_and_close_as_cad`: a cube cage
/// with one edge dissolved (a five-sided face), fitted to 0.05; every sheet exact, and the
/// sheets close into one solid of 38 faces with no finding (the four singular patches' pole
/// charts included, row PF2551; each patch's own atlas is held by
/// `singular_subdivision_patches_take_exact_pole_charts_on_their_rim_dissolved_*`).
#[test]
fn dissolved_cube_sheets_take_exact_pole_charts_and_close() {
    let (deviation, patches) = recorded("dissolved");
    let sheets: Vec<Brep> = patches
        .iter()
        .map(|p| {
            let made = fitted(p, None, 0.05 - deviation);
            assert_eq!(made.faces, Chart::Exact);
            made.body
        })
        .collect();
    let solid = stitched(&sheets, Want::Solid);
    assert_eq!(solid.faces().len(), 38);
    flawless(&solid, Class::Solid);
}

/// SolidCraft's five-sided Form face (its `ngon_source_edge_curves_retain_original_ids_over_first_step_quad_charts`,
/// row PF6470), under both proof modes. Its five patches meet at a middle point, and each runs
/// smoothly through a corner of the face, where its two sides' tangents are opposite.
///
/// - Each patch's `00` corner and the ends of its two rim sides are the limit points of the
///   cubic B-spline the rim is: `(a + 4b + c) / 6` at cage point `b`, and
///   `(a + 23b + 23c + d) / 48` halfway from `b` to `c`.
/// - Each patch is cut at its middle knots into four cells, the corner's into two pole charts:
///   five faces, all on the patch.
/// - Sewn, the sheet is a disc of 25 faces. The face split twice in quads has 31 vertices and 50
///   edges, and the five cuts add 5, so 55 curves (31 - 55 + 25 = 1, Euler's formula), 20 of them on the rim with one face and 35 inside with two. The ten poles are edges too, each a
///   point of one face (row PF6471: they are no open rim).
#[test]
fn a_five_sided_face_takes_pole_charts_at_its_corners_and_sews() {
    const CAGE: [[f64; 3]; 5] = [
        [0.0, 0.0, 0.0],
        [3.0, 0.0, 0.2],
        [4.0, 2.0, 0.0],
        [1.0, 4.0, 0.5],
        [-1.0, 2.0, -0.3],
    ];
    let mean = |from: usize, weights: [f64; 4], over: f64| {
        let sum = |k: usize| -> f64 { (0..4).map(|j| weights[j] * CAGE[(from + j) % 5][k]).sum() };
        Point3::new(sum(0) / over, sum(1) / over, sum(2) / over)
    };
    let (deviation, patches) = recorded("pentagon");
    assert_eq!(patches.len(), 5);
    for (i, s) in patches.iter().enumerate() {
        let surface = Surface::Nurbs(std::sync::Arc::new(s.clone()));
        let corner = mean(i + 4, [1.0, 4.0, 1.0, 0.0], 6.0);
        let after = mean(i + 4, [1.0, 23.0, 23.0, 1.0], 48.0);
        let before = mean(i + 3, [1.0, 23.0, 23.0, 1.0], 48.0);
        for (uv, limit) in [
            ([0.0, 0.0], corner),
            ([1.0, 0.0], after),
            ([0.0, 1.0], before),
        ] {
            let p = surface.point(Point2::new(uv[0], uv[1]));
            assert!((p - limit).length() <= 1e-14, "{i} {uv:?}: {p:?} {limit:?}");
        }
    }
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let doc = doc();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let settings = Settings::new().with_proofs(proofs);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut sheets = Vec::new();
        for s in &patches {
            let made = nurbs_sheet_recharted(s.clone(), None, 0.05 - deviation, &mut cx).unwrap();
            assert_eq!(made.faces, Chart::Exact);
            assert_eq!([made.body.faces().len(), collapsed(&made.body)], [5, 2]);
            on_source(s, &made.body);
            rim_kept(s, &made.body, &domain_box(s));
            sheets.push(made.body);
        }
        let refs: Vec<&Brep> = sheets.iter().collect();
        let sewn = scx_stitch::stitch(&refs, Want::Sheets, &mut cx).unwrap();
        assert!(sewn.report.left.is_empty(), "{:?}", sewn.report.left);
        let sewn = sewn.done.body;
        assert_eq!([sewn.faces().len(), sewn.vertices().len()], [25, 31]);
        let with = |fins: usize, pole: bool| {
            sewn.edges()
                .filter(|e| matches!(e.shape(), EdgeShape::Collapsed) == pole)
                .filter(|e| e.fins().len() == fins)
                .count()
        };
        assert_eq!(
            [with(1, false), with(2, false), with(1, true)],
            [20, 35, 10]
        );
        assert_eq!(sewn.edges().len(), 65);
        full_clean_under(&sewn, Class::Sheet, proofs);
    }
}

/// The pin's `sharp_thickened_subdivision_sheet_sews_without_singular_planar_supports`: a face
/// cage thickened by 2 (sharp), fitted to 0.02, its sheets at no added error close into one
/// solid from z = 0 to z = 2.
#[test]
fn a_sharp_thickened_subdivision_sheet_closes_with_its_height() {
    let (_, patches) = recorded("thickened");
    let sheets: Vec<Brep> = patches.iter().map(|p| fitted(p, None, 0.0).body).collect();
    let solid = stitched(&sheets, Want::Solid);
    full_clean(&solid, Class::Solid);
    let zs = solid.vertices().map(|v| v.point().z);
    let (lo, hi) = zs.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), z| {
        (a.min(z), b.max(z))
    });
    assert!(lo.abs() < 1e-10 && (hi - 2.0).abs() < 1e-10, "{lo} {hi}");
}

/// The pin's `fitted_planar_tensor_sheets_use_regular_supports_with_exact_rational_trims`, on
/// [`nurbs_sheet_recharted`]: a fitted planar patch moved by an affine map with weights, whole
/// and inside a diamond at no error budget, is a plane face, exact, and Full-clean.
#[test]
fn a_planar_subdivision_patch_is_a_plane_face() {
    let (_, patches) = recorded("planar_tilted");
    let diamond = Bound::Region(diamond_region());
    for trim in [None, Some(&diamond)] {
        let made = fitted(&patches[0], trim, 0.0);
        assert_eq!(made.faces, Chart::Exact);
        assert!(
            made.body
                .faces()
                .all(|f| matches!(f.surface(), Surface::Plane(_)))
        );
        full_clean(&made.body, Class::Sheet);
    }
}

/// The pin's `planar_support_never_flattens_a_nonplanar_tensor_interior`, on
/// [`nurbs_sheet_recharted`]: a net raised 1e-8 keeps its net (no plane, no added error), its
/// centre at 5.625e-9; and an error budget out of `[0, 1]` is refused.
#[test]
fn a_hair_raised_net_keeps_its_net_and_bad_budgets_are_refused() {
    let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut points = Vec::new();
    for i in 0..4 {
        for j in 0..4 {
            let z = if (1..3).contains(&i) && (1..3).contains(&j) {
                1e-8
            } else {
                0.0
            };
            points.push([f64::from(i), f64::from(j), z]);
        }
    }
    let s = NurbsSurface::new(k(), k(), Net::new(4, 4, points).unwrap(), None).unwrap();
    let made = fitted(&s, None, 0.0);
    assert_eq!(made.faces, Chart::Exact);
    let face = made.body.faces().next().unwrap();
    assert!(matches!(face.surface(), Surface::Nurbs(_)));
    let centre = face.surface().point(Point2::new(0.5, 0.5));
    assert!((centre.z - 5.625e-9).abs() < 1e-20, "{}", centre.z);
    let mut cx = PlainCx::new();
    for tol in [-0.1, 1.5, f64::NAN] {
        let refused = nurbs_sheet_recharted(s.clone(), None, tol, &mut cx.cx(&doc()));
        assert_eq!(refused.unwrap_err(), RechartError::Tolerance);
    }
}

/// The diamond `DIAMOND` as a region.
fn diamond_region() -> Region {
    let p = |i: usize| Point2::new(DIAMOND[i][0], DIAMOND[i][1]);
    let segments = (0..4)
        .map(|i| Segment::line(p(i), p((i + 1) % 4)))
        .collect();
    Region::new(segments, vec![], doc().resolution()).unwrap()
}

/// A bicubic whose side `u = 0` is one point (a pole: the `v` partial vanishes at the two
/// corners there), its middle raised as [`cusped`]'s.
fn poled() -> NurbsSurface<3> {
    let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut points = Vec::new();
    for i in 0..4 {
        for j in 0..4 {
            let z = if (1..3).contains(&i) && (1..3).contains(&j) {
                1.0
            } else {
                0.0
            };
            let y = if i == 0 { 1.5 } else { f64::from(j) };
            points.push([f64::from(i), y, z]);
        }
    }
    NurbsSurface::new(k(), k(), Net::new(4, 4, points).unwrap(), None).unwrap()
}

/// The pin's `recharted` on a pole: a corner partial with no direction is not regular, so the
/// fitted maker recharts; no corner is singular in [`singular_corner`]'s sense (its partials
/// have no direction to compare), so the pin's `rechart_tensor` finds no pole atlas and
/// quarters the domain (`partition_tensor`), each quarter its exact restriction. Exact, four
/// faces, the two quarters on the pole each with its collapsed side, its area the net sheet's,
/// and no finding; the Full check leaves the two pole quarters' meeting at the pole undecided,
/// as it leaves the pole charts' (coord test gap (c), forms-rechart-1).
#[test]
fn a_pole_corner_takes_four_exact_quarters() {
    let s = poled();
    assert_eq!(singular_corner(&s).unwrap(), None);
    let made = fitted(&s, None, 0.05);
    assert_eq!(made.faces, Chart::Exact);
    assert_eq!(made.body.faces().len(), 4);
    assert_eq!(collapsed(&made.body), 2);
    flawless(&made.body, Class::Sheet);
    let exact = nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc())).unwrap();
    let (a, b) = (area_of(&made.body), area_of(&exact.body));
    assert!((a - b).abs() <= 1e-9 * b, "{a} vs {b}");
}
