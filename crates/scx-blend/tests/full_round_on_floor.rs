// Written for solidcorex. Apache-2.0.
//! Row `PF5201` (user case `two_pillars`, 12-17): the full round of a pillar standing on a
//! floor. A pillar 20 wide stands on a bar; its two inner upright edges, the two parallel edges
//! of its inner face `x = 20`, are rounded `r` with one ask, and both rounds run out on the bar's
//! top (a concave edge between them). At `r = 10`, half the face's width, the two rounds are one
//! half-cylinder: the face between is taken whole, and the two ends on the floor touch at the
//! concave edge's middle `(20, 10, 20)`. scx sent those touching ends to the crease trim, which
//! takes only regions proved apart, and refused (`Interacts`, then `TooLarge` naming no size);
//! the pin builds it as just below `r = 10`, each end capped on the floor as a run-out alone.
//!
//! - `U`: the bar `[0, 80] x [0, 20] x [0, 20]` with pillars `[0, 20]` and `[60, 80]` on it to
//!   `z = 40`, all four inner uprights rounded; 48000 less four corner sections over 20.
//! - `A`: the bar `[0, 40]` with the pillar `[0, 20]`, its two inner uprights rounded; 24000
//!   less two.
//!
//! Each round removes its corner section `(1 - pi/4) r^2` along the pillar's 20 of height,
//! for the circle and for the equal-area G2 round alike (`Fullness::EqualArea`); at `r <= 10`
//! the sections do not overlap, so the volume is the closed form exactly. The pin's: U 12 faces
//! 46283.185307 and A 9 faces 23141.592654 at 10, both sections (its probe, 12-17). The free
//! block's full round (no floor) is `full_round_past::both_sections_build_the_full_round_at_half_the_width`.
//!
//! Just short of the full round (rows `PF5241`, `PF7192`) the strip left of the inner face goes
//! where the round holds the edge left in its place: always for the circle, for the G2 round only
//! within the resolution.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::{Fullness, Section, SmoothOrder};

const G2: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::EqualArea,
};

/// The pillar's width (its inner face's), its height above the floor and the part's depth.
const T: f64 = 20.0;

/// The two shapes: the bar's length and the pillars' `x` ranges.
#[derive(Clone, Copy, Debug)]
enum Shape {
    U,
    A,
}

impl Shape {
    /// The part's outline in `x, z`, drawn on the plane `y = 0` and pushed 20 along `+y`.
    fn outline(self) -> Vec<(f64, f64)> {
        match self {
            Self::U => vec![
                (0.0, 0.0),
                (80.0, 0.0),
                (80.0, 40.0),
                (60.0, 40.0),
                (60.0, 20.0),
                (20.0, 20.0),
                (20.0, 40.0),
                (0.0, 40.0),
            ],
            Self::A => vec![
                (0.0, 0.0),
                (40.0, 0.0),
                (40.0, 20.0),
                (20.0, 20.0),
                (20.0, 40.0),
                (0.0, 40.0),
            ],
        }
    }

    /// The middles of the inner upright edges rounded.
    fn uprights(self) -> Vec<Point3> {
        let mut m = vec![Point3::new(20.0, 0.0, 30.0), Point3::new(20.0, T, 30.0)];
        if matches!(self, Self::U) {
            m.extend([Point3::new(60.0, 0.0, 30.0), Point3::new(60.0, T, 30.0)]);
        }
        m
    }

    /// The part's volume before the rounds.
    fn whole(self) -> f64 {
        match self {
            Self::U => 48_000.0,
            Self::A => 24_000.0,
        }
    }

    /// The closed form at `r <= 10`: each upright less its corner section along `T`.
    fn want(self, r: f64) -> f64 {
        let n = match self {
            Self::U => 4.0,
            Self::A => 2.0,
        };
        self.whole() - n * T * (1.0 - PI / 4.0) * r * r
    }
}

fn part(shape: Shape) -> Brep {
    let doc = Document::default();
    let outline = shape.outline();
    let segments = outline
        .iter()
        .zip(outline.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1)))
        .collect();
    let region = Region::new(segments, vec![], doc.resolution()).unwrap();
    // the sketch's x along x and its y along z, pushed from y = 0 to y = 20
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let span = Span::new(Length::from_mm(-T), Length::from_mm(0.0));
    scx_make::prism(&[region], &frame, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-9, "no edge at {q:?}");
    best.1.unwrap()
}

/// The shape's inner uprights rounded `r` in one ask.
fn round(shape: Shape, r: f64, section: Section) -> Result<Blended, InsertError> {
    let b = part(shape);
    let asks = vec![BlendAsk {
        edges: shape.uprights().iter().map(|&q| edge_at(&b, q)).collect(),
        size: Size::Radius(Length::from_mm(r)),
        section,
    }];
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(&b, &asks, &BlendOptions::default(), &mut cx)
}

/// The result's volume, after a Full check finds it a clean solid.
fn sound_volume(got: &Blended) -> f64 {
    let b = &got.done.body;
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap());
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// Row `PF5201`: at half the pillar's width both sections build the full round on the floor,
/// U and A, at the closed form and the pin's counts (the inner face gone, two quarter faces on
/// one axis per pillar: U 12 faces, A 9).
#[test]
fn both_sections_build_the_full_round_on_the_floor() {
    for (shape, faces, pin) in [
        (Shape::U, 12, 46_283.185_307),
        (Shape::A, 9, 23_141.592_654),
    ] {
        let want = shape.want(10.0);
        assert!(
            (want - pin).abs() < 1e-6,
            "{shape:?}: {want} vs the pin's {pin}"
        );
        for s in [Section::Circle, G2] {
            let got = round(shape, 10.0, s).unwrap_or_else(|e| panic!("{shape:?} {s:?}: {e:?}"));
            assert_eq!(got.done.body.faces().count(), faces, "{shape:?} {s:?}");
            let v = sound_volume(&got);
            assert!((v - want).abs() < 1e-8, "{shape:?} {s:?}: {v} vs {want}");
        }
    }
}

/// Row `PF5201`: the same route on both sides of the full round: below it (the inner face a
/// strip, 14 faces at 9.999, the pin's 46283.528653) and within a millionth of it either way
/// (the strip below the resolution, the ends touching), each at the closed form.
#[test]
fn the_full_round_on_the_floor_is_continuous() {
    let got = round(Shape::U, 9.999, Section::Circle).unwrap();
    assert_eq!(got.done.body.faces().count(), 14);
    let v = sound_volume(&got);
    assert!((v - Shape::U.want(9.999)).abs() < 1e-8, "{v}");
    assert!((v - 46_283.528_653).abs() < 1e-6, "{v}");
    for r in [10.0 - 1e-6, 10.0 + 1e-6] {
        for s in [Section::Circle, G2] {
            let got = round(Shape::U, r, s).unwrap_or_else(|e| panic!("{r} {s:?}: {e:?}"));
            assert_eq!(got.done.body.faces().count(), 12, "{r} {s:?}");
            let v = sound_volume(&got);
            assert!((v - Shape::U.want(r)).abs() < 1e-8, "{r} {s:?}: {v}");
        }
    }
}

/// Row `PF5201`: past the full round (the two rounds' regions overlapping on the floor, which
/// the pin refuses too, `BandsOverlap`) the refusal names a size, never 0, and that size builds.
#[test]
fn past_the_full_round_on_the_floor_names_a_size_that_builds() {
    let Err(InsertError::TooLarge { fits, .. }) = round(Shape::A, 10.001, Section::Circle) else {
        panic!("not refused as too large");
    };
    assert!(fits > 9.99 && fits <= 10.0, "{fits}");
    let got = round(Shape::A, fits, Section::Circle).unwrap_or_else(|e| panic!("{fits}: {e:?}"));
    let v = sound_volume(&got);
    assert!((v - Shape::A.want(fits)).abs() < 1e-8, "{v}");
}

/// Rows `PF5241`, `PF7192`: just short of the full round the inner face is a strip narrower than the
/// insert's reach (`2 (10 - r)`: 2e-5 at 9.99999, 1e-5 at 9.999995), and both sections build at the
/// closed form (the pin's A at 9.99999: 23141.594370). The circle's cylinder runs on past its rail
/// and holds the other round's edge, so the strip goes and the two rails are one edge (A 9 faces, U
/// 12, the pin's). A G2 round's sheet ends at its own rail: that edge would be off it by the strip's
/// width, 2e-5 where 1e-5 is allowed, so the strip stays, a face for each pillar.
#[test]
fn a_strip_narrower_than_the_reach_goes_only_where_the_round_holds_its_edge() {
    assert!((Shape::A.want(9.999_99) - 23_141.594_370).abs() < 1e-6);
    for (shape, one, pillars) in [(Shape::A, 9, 1), (Shape::U, 12, 2)] {
        for r in [9.999_99, 9.999_995] {
            for s in [Section::Circle, G2] {
                let got =
                    round(shape, r, s).unwrap_or_else(|e| panic!("{shape:?} {r} {s:?}: {e:?}"));
                let b = &got.done.body;
                let faces = if s == G2 { one + pillars } else { one };
                assert_eq!(b.faces().count(), faces, "{shape:?} {r} {s:?}");
                let doc = Document::with_resolution(b.resolution());
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let found = scx_check::check(b, &mut cx, Scope::Full).unwrap().list;
                assert!(found.is_empty(), "{shape:?} {r} {s:?}: {found:?}");
                let v = sound_volume(&got);
                // the mass's relative accuracy, and each consumed strip's region (one per
                // pillar): at most its width square over its length, as the rounds leave the
                // plane by w^2 / 2r there
                let want = shape.want(r);
                let w = 2.0 * (10.0 - r);
                let strips = match shape {
                    Shape::U => 2.0,
                    Shape::A => 1.0,
                };
                let tol = 1e-12 * want + strips * T * w * w;
                assert!((v - want).abs() < tol, "{shape:?} {r} {s:?}: {v} vs {want}");
            }
        }
    }
}

/// Row `PF7192`: one pillar's G2 rounds with the strip 2e-5 and 1.4e-5 wide: it stays, and the full
/// check finds nothing and leaves nothing open. At 6e-6, within the resolution, it goes.
#[test]
fn a_g2_strip_over_the_resolution_stays_and_one_under_it_goes() {
    for (r, faces) in [(9.999_99, 10), (9.999_993, 10), (9.999_997, 9)] {
        let got = round(Shape::A, r, G2).unwrap_or_else(|e| panic!("{r}: {e:?}"));
        let b = &got.done.body;
        assert_eq!(b.faces().count(), faces, "{r}");
        let doc = Document::with_resolution(b.resolution());
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let found = scx_check::check(b, &mut cx, Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{r}: {:?}", found.list);
        if faces == 10 {
            assert!(found.undecided.is_empty(), "{r}: {:?}", found.undecided);
        }
        let v = sound_volume(&got);
        assert!((v - Shape::A.want(r)).abs() < 1e-7, "{r}: {v}");
    }
}
