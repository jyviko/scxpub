// Written for solidcorex. Apache-2.0.
//! SH3 and SH4: the development, judged against closed forms: the L bracket's bend deduction
//! (each flange `θ (R + K T)` past the other's tangent line, `2 x setback` less than the outside
//! lengths add to), the hem's anchors (a zone at its tangent lines), the roll at its neutral
//! radius, the cone's sector, the ring of bends' mismatch, and SH4's rips, torn and followed
//! ends, slots and corner reliefs. The pin's `develop/tests.rs` cases are the fixtures; each
//! number is recomputed from the closed form in its test's doc.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::cast_precision_loss,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_PI_2, PI, SQRT_2, TAU};

use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_planar::Segment;
use scx_sheetmetal::{
    Aim, Anchor, Bend, BendMap, BendRule, BendSide, Corner, CornerRelief, Cut, Datum, Development,
    EdgeFrom, FitBound, Fitted, Joint, JointFrame, JointId, JointKind, JointRefusal, Lap, Material,
    Outline, Panel, PanelId, PanelRefusal, Refusal, Relief, Rigid2, Rip, RollNeutral, SegMeasure,
    Sheet, SheetError, SheetParts, Side, Surface, Tail, ZoneEnds, develop,
};

const T: f64 = 2.0;
const R: f64 = 2.0;
const K: f64 = 0.5;

fn len(mm: f64) -> Length {
    Length::from_mm(mm)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-9
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Outline {
    let c = [p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)];
    let segs = (0..4)
        .map(|i| Segment::Line {
            start: c[i],
            end: c[(i + 1) % 4],
        })
        .collect();
    Outline::of_segments(segs, Vec::new()).unwrap()
}

fn plane(name: &str, region: Outline) -> Panel {
    Panel {
        name: name.into(),
        surface: Surface::Plane,
        region: Some(region),
    }
}

fn anchor(panel: u32, origin: Point2, dir: Vec2) -> Anchor {
    Anchor {
        panel: PanelId::new(panel),
        origin,
        dir,
    }
}

/// A bend of radius `R` toward the material, its zone's ends `span` along both edges.
fn bend(angle: f64, datum: Datum, span: (f64, f64)) -> Bend {
    Bend {
        angle,
        radius: len(R),
        side: BendSide::TowardMaterial,
        datum,
        ends: ZoneEnds {
            length: len(span.1),
            near: span,
            far: span,
        },
        tails: (Tail::Keep, Tail::Trim),
        relief: (Relief::None, Relief::None),
    }
}

fn sheet(parts: SheetParts) -> Sheet {
    Sheet::new(
        len(T),
        BendRule::new(K).unwrap(),
        RollNeutral::default(),
        parts,
    )
    .unwrap()
}

fn at_origin(panel: u32) -> Vec<(PanelId, Rigid2)> {
    vec![(PanelId::new(panel), Rigid2::IDENTITY)]
}

fn laid(sheet: &Sheet, anchors: &[(PanelId, Rigid2)]) -> Development {
    develop(sheet, anchors, Aim::default()).expect("laid out")
}

fn bounds(o: &Outline) -> Extent2d {
    o.outer()
        .iter()
        .map(|s| s.bounds().unwrap())
        .reduce(Extent2d::union)
        .unwrap()
}

/// The flange's own chart: turned and shifted off the base's, so that nothing lines up by luck.
fn flange_chart() -> Rigid2 {
    let (s, c) = (1.1_f64.sin(), 1.1_f64.cos());
    Rigid2::onto(
        p(0.0, 0.0),
        Vec2::new(1.0, 0.0),
        p(7.0, -3.0),
        Vec2::new(c, s),
    )
    .unwrap()
}

/// A base 100 x 60 and a flange 100 x 20 drawn in its own chart, joined along the base's x axis.
fn bracket_parts(b: Bend) -> SheetParts {
    let chart = flange_chart();
    SheetParts {
        panels: vec![
            plane("base", rect(0.0, 0.0, 100.0, 60.0)),
            plane("flange", rect(0.0, -20.0, 100.0, 0.0).moved(&chart)),
        ],
        joints: vec![Joint {
            a: anchor(0, p(0.0, 0.0), Vec2::new(1.0, 0.0)),
            b: anchor(
                1,
                chart.point(p(0.0, 0.0)),
                chart.vector(Vec2::new(1.0, 0.0)),
            ),
            kind: JointKind::Bend(b),
        }],
        ..SheetParts::default()
    }
}

fn bracket(b: Bend) -> Sheet {
    sheet(bracket_parts(b))
}

/// The neutral arc of a quarter turn at radius `R`: `π/2 (R + K T)`.
fn ba() -> f64 {
    FRAC_PI_2 * (R + K * T)
}

#[test]
fn a_rigid_motion_moves_every_kind_exactly_and_undoes() {
    let m = Rigid2::new(0.7, Vec2::new(3.0, -2.0)).unwrap();
    let segs = [
        Segment::Line {
            start: p(1.0, 2.0),
            end: p(4.0, -1.0),
        },
        Segment::Arc {
            centre: p(0.0, 0.0),
            start: p(1.0, 0.0),
            end: p(0.0, 1.0),
            sense: Sense::Reversed,
        },
        Segment::conic(p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0), 0.3).unwrap(),
        Segment::conic(p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0), 3.0).unwrap(),
        Segment::cubic(p(0.0, 0.0), p(1.0, 2.0), p(2.0, -1.0), p(3.0, 0.0)),
        Segment::bezier(&[
            p(0.0, 0.0),
            p(1.0, 1.0),
            p(2.0, 0.0),
            p(3.0, 1.0),
            p(4.0, 0.0),
        ])
        .unwrap(),
    ];
    for s in &segs {
        let moved = s.moved(&m);
        // Each control point moves as the point does (an ellipse's box corners, worked out from
        // its moved axes, within rounding); an arc's sense, an ellipse's ratio and a
        // hyperbola's weight stay.
        let exact = if matches!(s, Segment::Ellipse { .. }) {
            4.0 * f64::EPSILON
        } else {
            0.0
        };
        for (a, b) in s.control_points().iter().zip(moved.control_points().iter()) {
            assert!(m.point(*a).distance(*b) <= exact, "{s:?}");
        }
        assert_eq!(
            (m.point(s.start()), m.point(s.end())),
            (moved.start(), moved.end())
        );
        match (s, &moved) {
            (Segment::Arc { sense: a, .. }, Segment::Arc { sense: b, .. }) => assert_eq!(a, b),
            (Segment::Ellipse { ratio: a, .. }, Segment::Ellipse { ratio: b, .. })
            | (Segment::Conic { weight: a, .. }, Segment::Conic { weight: b, .. }) => {
                assert_eq!(a, b);
            }
            (Segment::Line { .. }, Segment::Line { .. })
            | (Segment::Cubic { .. }, Segment::Cubic { .. })
            | (Segment::Bezier { .. }, Segment::Bezier { .. }) => {}
            _ => panic!("kind changed: {s:?} {moved:?}"),
        }
    }
    let round = m.then(&m.inverse());
    assert!(round.angle().abs() < 1e-15 && round.shift().length() < 1e-15);
    assert!(close(m.angle(), 0.7));
    let onto = Rigid2::onto(
        p(1.0, 1.0),
        Vec2::new(0.0, 2.0),
        p(5.0, 5.0),
        Vec2::new(-3.0, 0.0),
    )
    .unwrap();
    assert!(onto.point(p(1.0, 1.0)).distance(p(5.0, 5.0)) < 1e-15);
    assert!(close(onto.angle(), FRAC_PI_2));
    assert!(Rigid2::new(f64::NAN, Vec2::ZERO).is_none());
    assert!(Rigid2::onto(p(0.0, 0.0), Vec2::ZERO, p(0.0, 0.0), Vec2::new(1.0, 0.0)).is_none());
}

/// The L bracket at its sharp, a quarter turn at `R` 2, `T` 2, K ½: the setback is
/// `(R + T) tan(π/4)` = 4 and the zone `π/2 x 3` wide, so the flange starts `4 − BA + 4` past
/// the base's line: the bend deduction is `2 x 4 − BA`. The zone runs from the base's tangent
/// line (4 inside it) a whole `BA` across, 100 long. The base keeps its tail, so its trim runs
/// from its tangent line past the sharp; the flange trims its own, past both of its ends.
#[test]
fn the_l_bracket_lays_out_by_its_bend_deduction() {
    let dev = laid(
        &bracket(bend(FRAC_PI_2, Datum::Sharp, (0.0, 100.0))),
        &at_origin(0),
    );
    let ba = ba();
    assert_eq!(dev.pieces(), [vec![PanelId::new(0), PanelId::new(1)]]);
    assert_eq!(dev.anchored(), 1);
    let flange = bounds(&dev.panel(PanelId::new(1)).unwrap().outline);
    assert!(close(flange.y_max(), 8.0 - ba), "{flange:?}");
    assert!(close(flange.y_min(), 8.0 - ba - 20.0), "{flange:?}");
    assert!(
        close(flange.x_min(), 0.0) && close(flange.x_max(), 100.0),
        "{flange:?}"
    );

    let [zone] = dev.zones() else {
        panic!("{:?}", dev.zones())
    };
    assert_eq!(zone.joint, JointId::new(0));
    assert_eq!(zone.panels, [PanelId::new(0), PanelId::new(1)]);
    let z = bounds(&zone.region);
    assert!(close(z.y_max(), 4.0) && close(z.y_min(), 4.0 - ba), "{z:?}");
    assert!(close(zone.region.area().value, 100.0 * ba));

    let base: Vec<_> = dev
        .trims()
        .iter()
        .filter(|t| t.panel.index() == 0)
        .collect();
    let flange_trims: Vec<_> = dev
        .trims()
        .iter()
        .filter(|t| t.panel.index() == 1)
        .collect();
    let ([base], [flange_trim]) = (base.as_slice(), flange_trims.as_slice()) else {
        panic!("{:?}", dev.trims())
    };
    let b = bounds(&base.region);
    assert!(close(b.y_max(), 4.0) && b.y_min() < 0.0, "{b:?}");
    let f = bounds(&flange_trim.region);
    assert!(
        f.x_min() < 0.0 && f.x_max() > 100.0 && close(f.y_min(), 4.0 - ba),
        "{f:?}"
    );
    assert!(dev.loops().is_empty());
    assert_eq!(dev.deviation(), 0.0);
}

/// Laid out from either panel, the bracket is the same flat: the base placed from the flange is
/// the flange placed from the base, undone.
#[test]
fn a_bracket_lays_out_the_same_from_either_panel() {
    let s = bracket(bend(1.2, Datum::Sharp, (10.0, 90.0)));
    let from_base = laid(&s, &at_origin(0));
    let from_flange = laid(&s, &at_origin(1));
    let f = from_base.placement(PanelId::new(1)).unwrap();
    let b = from_flange.placement(PanelId::new(0)).unwrap();
    let round = f.then(&b);
    assert!(
        round.angle().abs() < 1e-12 && round.shift().length() < 1e-12,
        "{round:?}"
    );
    assert_eq!(
        from_flange.placement(PanelId::new(1)),
        Some(Rigid2::IDENTITY)
    );
}

/// A hem anchored at its tangent lines: the zone starts on the base's line and the flange's
/// starts `π (R + K T)` past it, `R` 0.01.
#[test]
fn a_hem_starts_its_flange_one_neutral_half_turn_on() {
    let mut b = bend(PI, Datum::Tangent, (0.0, 100.0));
    b.radius = len(0.01);
    let dev = laid(&bracket(b.clone()), &at_origin(0));
    let flange = bounds(&dev.panel(PanelId::new(1)).unwrap().outline);
    assert!(close(flange.y_max(), -PI * (0.01 + K * T)), "{flange:?}");
    let z = bounds(&dev.zones()[0].region);
    assert!(
        close(z.y_max(), 0.0) && close(z.y_min(), -PI * (0.01 + K * T)),
        "{z:?}"
    );
    // The same half turn at its sharp has no sharp to hold.
    b.datum = Datum::Sharp;
    let rule = BendRule::new(K).unwrap();
    assert!(Sheet::new(len(T), rule, RollNeutral::default(), bracket_parts(b)).is_err());
}

/// A zone whose far edge runs from 0 and its near one from 5, both to 95: a trapezium `BA`
/// high, its sides 90 and 95.
#[test]
fn a_slanted_zone_end_makes_a_trapezium() {
    let mut b = bend(FRAC_PI_2, Datum::Sharp, (5.0, 95.0));
    b.ends.far = (0.0, 95.0);
    let dev = laid(&bracket(b), &at_origin(0));
    assert!(close(
        dev.zones()[0].region.area().value,
        ba() * (90.0 + 95.0) / 2.0
    ));
}

/// The base keeps its tail past a zone 5 to 95 along. With no relief its trim stops at the
/// zone's ends; notched at the start, it runs on past the panel's own start, there being no
/// metal to tear.
#[test]
fn a_notched_end_trims_past_the_panel() {
    let b = bend(FRAC_PI_2, Datum::Sharp, (5.0, 95.0));
    let base_trim = |b: Bend| {
        let dev = laid(&bracket(b), &at_origin(0));
        let t = dev.trims().iter().find(|t| t.panel.index() == 0).unwrap();
        bounds(&t.region)
    };
    let plain = base_trim(b.clone());
    assert!(
        close(plain.x_min(), 5.0) && close(plain.x_max(), 95.0),
        "{plain:?}"
    );
    let mut notched = b;
    notched.relief = (Relief::Notch, Relief::None);
    let n = base_trim(notched);
    assert!(n.x_min() < 0.0 && close(n.x_max(), 95.0), "{n:?}");
}

/// Four walls 100 x 40 joined end to end by quarter bends at their sharps. Laid out from the
/// first, the chain opens flat: the last joint closes it and is reported, its far panel laid
/// four walls on, `4 (40 + BA − 2 x 4)` from where the bend would put it, square to it.
#[test]
fn a_ring_of_bends_reports_its_closing_mismatch() {
    let ring = |n: usize| {
        let joint = |a: u32, b: u32| Joint {
            a: anchor(a, p(100.0, 40.0), Vec2::new(-1.0, 0.0)),
            b: anchor(b, p(100.0, 0.0), Vec2::new(-1.0, 0.0)),
            kind: JointKind::Bend(bend(FRAC_PI_2, Datum::Sharp, (0.0, 100.0))),
        };
        sheet(SheetParts {
            panels: (0..4)
                .map(|_| plane("", rect(0.0, 0.0, 100.0, 40.0)))
                .collect(),
            joints: [(0, 1), (1, 2), (2, 3), (3, 0)]
                .into_iter()
                .take(n)
                .map(|(a, b)| joint(a, b))
                .collect(),
            ..SheetParts::default()
        })
    };
    let dev = laid(&ring(4), &at_origin(0));
    let [m] = dev.loops() else {
        panic!("{:?}", dev.loops())
    };
    assert_eq!(m.joint, JointId::new(2));
    assert!(close(m.distance, 4.0 * (40.0 + ba() - 8.0)), "{m:?}");
    assert!(m.angle < 1e-12, "{m:?}");
    assert_eq!(dev.zones().len(), 4);
    assert!(laid(&ring(3), &at_origin(0)).loops().is_empty());
}

fn roll(radius: f64, material: Material, length: f64, angle: f64) -> Panel {
    Panel {
        name: "roll".into(),
        surface: Surface::Cylinder {
            radius: len(radius),
            material,
        },
        region: Some(rect(0.0, 0.0, length, angle)),
    }
}

/// Panels 100 long whose seam runs along x: `a`'s at `ya` with its material below, `b`'s at `yb`
/// with its material above.
fn seam(a: u32, ya: f64, b: u32, yb: f64) -> Joint {
    Joint {
        a: anchor(a, p(100.0, ya), Vec2::new(-1.0, 0.0)),
        b: anchor(b, p(100.0, yb), Vec2::new(-1.0, 0.0)),
        kind: JointKind::Seam,
    }
}

/// A floor 40 wide, a quarter roll of radius 30 and a wall 30 wide joined by seams: the roll
/// lays out its neutral arc's length, `π/2` times `r + K T` with the material outside the
/// surface, `r − (1 − K) T` inside it.
#[test]
fn a_roll_lays_out_at_its_neutral_radius() {
    let r = 30.0;
    for (material, neutral) in [
        (Material::Outside, r + K * T),
        (Material::Inside, r - (1.0 - K) * T),
    ] {
        let dev = laid(
            &sheet(SheetParts {
                panels: vec![
                    plane("floor", rect(0.0, 0.0, 100.0, 40.0)),
                    roll(r, material, 100.0, FRAC_PI_2),
                    plane("wall", rect(0.0, 0.0, 100.0, 30.0)),
                ],
                joints: vec![seam(0, 40.0, 1, 0.0), seam(1, FRAC_PI_2, 2, 0.0)],
                ..SheetParts::default()
            }),
            &at_origin(0),
        );
        assert!(dev.loops().is_empty() && dev.zones().is_empty() && dev.trims().is_empty());
        assert_eq!(dev.pieces().len(), 1);
        let wall = bounds(&dev.panel(PanelId::new(2)).unwrap().outline);
        assert!(
            close(wall.y_max(), 40.0 + FRAC_PI_2 * neutral + 30.0),
            "{material:?} {wall:?}"
        );
    }
}

/// A cone of half angle ½ opened along a ruling: a sector of a ring, its arcs about the apex
/// sweeping a whole turn times `sin ½`, at 40 and 90 along the rulings moved out by the neutral
/// surface's `K T / tan ½`. Its rulings stay single lines.
#[test]
fn a_cone_lays_out_as_a_sector_at_its_neutral_radii() {
    let half: f64 = 0.5;
    let sweep = TAU * half.sin();
    let dev = laid(
        &sheet(SheetParts {
            panels: vec![Panel {
                name: "hopper".into(),
                surface: Surface::Cone {
                    half_angle: half,
                    material: Material::Outside,
                },
                region: Some(rect(40.0, 0.0, 90.0, TAU)),
            }],
            ..SheetParts::default()
        }),
        &at_origin(0),
    );
    let flat = &dev.panel(PanelId::new(0)).unwrap().outline;
    let d = K * T / half.tan();
    let arcs: Vec<(f64, f64)> = flat
        .outer()
        .iter()
        .filter_map(|s| match *s {
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let (u, v) = (start - centre, end - centre);
                let turn = (u.x * v.y - u.y * v.x).atan2(u.dot(v));
                let turn = match sense {
                    Sense::Forward => turn.rem_euclid(TAU),
                    Sense::Reversed => -(-turn).rem_euclid(TAU),
                };
                Some((u.length(), turn))
            }
            _ => None,
        })
        .collect();
    assert_eq!(
        flat.outer().len(),
        4,
        "the rulings stay single lines: {flat:?}"
    );
    assert!(
        arcs.iter()
            .any(|&(r, s)| (r - (90.0 + d)).abs() < 1e-12 && (s - sweep).abs() < 1e-12),
        "{arcs:?}"
    );
    assert!(
        arcs.iter()
            .any(|&(r, s)| (r - (40.0 + d)).abs() < 1e-12 && (s + sweep).abs() < 1e-12),
        "{arcs:?}"
    );
}

/// Two half rolls seamed along both edges close a tube, reported as a ring. Ripped along one
/// seam instead, the tube opens: no ring, and each roll is cut back by its share of the lap
/// measured on its own surface, square to the edge. With the material inside a roll of radius
/// 25 the neutral radius is `25 − (1 − K) T` = 24, so a cut of `c` along the surface moves the
/// edge `c / 25` round the axis, `24 c / 25` in the flat: the panel whose edge is at `π` ends at
/// `24 (π − 0.5 / 25)`, the one at 0 starts at `24 · 0.25 / 25`. The new edges are the rip's,
/// and exact: lines in the roll's chart, no fit recorded.
#[test]
fn a_tube_of_rolls_opens_where_it_is_ripped() {
    let mut parts = SheetParts {
        panels: vec![
            roll(25.0, Material::Inside, 100.0, PI),
            roll(25.0, Material::Inside, 100.0, PI),
        ],
        joints: vec![seam(0, PI, 1, 0.0), seam(1, PI, 0, 0.0)],
        ..SheetParts::default()
    };
    let dev = laid(&sheet(parts.clone()), &at_origin(0));
    assert_eq!(dev.loops().len(), 1);
    parts.joints[1].kind = JointKind::Rip(Rip {
        edges: (
            vec![p(100.0, PI), p(0.0, PI)],
            vec![p(100.0, 0.0), p(0.0, 0.0)],
        ),
        curves: (Vec::new(), Vec::new()),
        turns: vec![0.0; 2],
        lap: Lap::Cut(len(0.5), len(0.25)),
    });
    let dev = laid(&sheet(parts), &at_origin(0));
    assert!(dev.loops().is_empty());
    assert!(dev.fits().is_empty(), "{:?}", dev.fits());
    let neutral = 25.0 - (1.0 - K) * T;
    let first = dev.panel(PanelId::new(0)).unwrap();
    let b0 = bounds(&first.outline);
    assert!(close(b0.y_min(), neutral * 0.25 / 25.0), "{b0:?}");
    assert!(close(b0.y_max(), neutral * PI), "{b0:?}");
    assert!(first.from[0].contains(&EdgeFrom::Rip(JointId::new(1))));
    let b1 = bounds(&dev.panel(PanelId::new(1)).unwrap().outline);
    assert!(close(b1.size().y, neutral * (PI - 0.5 / 25.0)), "{b1:?}");
    assert!(close(b1.size().x, 100.0) && close(b0.size().x, 100.0));
}

/// A half disc of radius 25 parted from the ring round it along its arc, the disc cut back 0.5:
/// its new edge is the arc about the same centre at 24.5, half a turn, and its straight side is
/// shortened to meet it, so its area is `π 24.5² / 2` exactly. The ring is not cut.
#[test]
fn a_rip_along_an_arc_cuts_the_arc() {
    let arc = |r: f64, sense| Segment::Arc {
        centre: p(0.0, 0.0),
        start: p(r, 0.0),
        end: p(-r, 0.0),
        sense,
    };
    let disc = Outline::of_segments(
        vec![
            arc(25.0, Sense::Forward),
            Segment::Line {
                start: p(-25.0, 0.0),
                end: p(25.0, 0.0),
            },
        ],
        Vec::new(),
    )
    .unwrap();
    let ring = Outline::of_segments(
        vec![
            Segment::Line {
                start: p(25.0, 0.0),
                end: p(40.0, 0.0),
            },
            arc(40.0, Sense::Forward),
            Segment::Line {
                start: p(-40.0, 0.0),
                end: p(-25.0, 0.0),
            },
            arc(25.0, Sense::Forward).reversed(),
        ],
        Vec::new(),
    )
    .unwrap();
    let edge = vec![p(25.0, 0.0), p(0.0, 25.0), p(-25.0, 0.0)];
    let s = sheet(SheetParts {
        panels: vec![plane("disc", disc), plane("ring", ring)],
        joints: vec![Joint {
            a: anchor(0, p(25.0, 0.0), Vec2::new(0.0, 1.0)),
            b: anchor(1, p(25.0, 0.0), Vec2::new(0.0, 1.0)),
            kind: JointKind::Rip(Rip {
                edges: (edge.clone(), edge),
                curves: (
                    vec![arc(25.0, Sense::Forward)],
                    vec![arc(25.0, Sense::Forward)],
                ),
                turns: vec![0.0; 3],
                lap: Lap::Cut(len(0.5), len(0.0)),
            }),
        }],
        ..SheetParts::default()
    });
    let dev = laid(&s, &at_origin(0));
    let disc = dev.panel(PanelId::new(0)).unwrap();
    let r = 24.5;
    assert!(
        (disc.outline.area().value - PI * r * r / 2.0).abs() < 1e-9,
        "{:?}",
        disc.outline
    );
    let arcs: Vec<_> = disc
        .outline
        .outer()
        .iter()
        .zip(&disc.from[0])
        .filter_map(|(s, from)| match *s {
            Segment::Arc {
                centre, start, end, ..
            } => Some((centre, start, end, *from)),
            _ => None,
        })
        .collect();
    let [(centre, start, end, from)] = arcs.as_slice() else {
        panic!("{:?}", disc.outline)
    };
    let place = dev.placement(PanelId::new(0)).unwrap();
    assert!(centre.distance(place.point(p(0.0, 0.0))) < 1e-9);
    assert!(close(start.distance(*centre), r) && close(end.distance(*centre), r));
    assert!(close(start.distance(*end), 2.0 * r));
    assert_eq!(*from, EdgeFrom::Rip(JointId::new(0)));
    let ring = dev.panel(PanelId::new(1)).unwrap();
    assert!(close(
        ring.outline.area().value,
        PI * (40.0 * 40.0 - 25.0 * 25.0) / 2.0
    ));
}

/// A bend's end torn along the plane `n · p = 0`, `n` ∝ (1, ½, ½), in the bend's frame. The
/// face nearer the plane keeps the metal off it: the two faces ask alike where
/// `n_y cos φ − n_z sin φ` is zero, at `φ* = atan2(n_y, n_z)` = `π/4`, the one corner of the end,
/// which the zone's outline has at `φ* (R + K T)` round the bend. Every point of the cubic pieces
/// lies within the recorded bound of the closed-form curve `A(φ)` along the joint: each face
/// `d` asks `from + (c(φ) − off(from, φ, d)) / n_x`, `c` running from the least distance off the
/// plane at one end to the other's, and the end takes the further along.
#[test]
fn a_torn_end_breaks_at_its_closed_form_corner() {
    let n = Vec3::new(1.0, 0.5, 0.5).normalized().unwrap();
    let n = Vec3::new(n.x, n.y, n.z);
    let mut b = bend(FRAC_PI_2, Datum::Sharp, (0.0, 100.0));
    b.relief = (
        Relief::None,
        Relief::Tear {
            normal: n,
            offset: len(0.0),
        },
    );
    let dev = laid(&bracket(b), &at_origin(0));
    let [zone] = dev.zones() else {
        panic!("{:?}", dev.zones())
    };
    let [fit] = dev.fits() else {
        panic!("{:?}", dev.fits())
    };
    assert_eq!(fit.what, Fitted::ZoneEnd(1));
    let FitBound::Proven(bound) = fit.bound else {
        panic!("{fit:?}")
    };
    assert!(bound <= 1e-3, "{bound}");
    let (setback, neutral, sheet_r, theta) = (4.0, R + K * T, R + T, FRAC_PI_2);
    // The bend's frame: x along the joint, y toward the material, z toward the `b` panel.
    let off = |along: f64, phi: f64, d: f64| {
        let rho = sheet_r - d;
        n.x * along + n.y * (sheet_r - rho * phi.cos()) + n.z * (rho * phi.sin() - setback)
    };
    let least = |along: f64, phi: f64| off(along, phi, 0.0).min(off(along, phi, T));
    let (c0, c1) = (least(100.0, 0.0), least(100.0, theta));
    let want = |phi: f64| {
        let need = |d: f64| 100.0 + (c0 + (c1 - c0) * phi / theta - off(100.0, phi, d)) / n.x;
        need(0.0).max(need(T))
    };
    // Flat: x along the joint, the zone running toward −y from the base's tangent line at 4.
    let truth: Vec<Point2> = (0..=20_000)
        .map(|i| {
            let phi = theta * f64::from(i) / 20_000.0;
            p(want(phi), setback - phi * neutral)
        })
        .collect();
    let star = 0.5_f64.atan2(0.5);
    let corner = p(want(star), setback - star * neutral);
    let end: Vec<&Segment> = zone
        .region
        .outer()
        .iter()
        .filter(|s| matches!(s, Segment::Cubic { .. }))
        .collect();
    assert!(end.len() >= 2, "{:?}", zone.region);
    assert!(
        end.iter()
            .any(|s| s.start().distance(corner) < 1e-9 || s.end().distance(corner) < 1e-9),
        "no piece ends at the corner {corner:?}"
    );
    for s in &end {
        for i in 0..=16 {
            let q = s.at(f64::from(i) / 16.0);
            let d = truth
                .iter()
                .map(|t| t.distance(q))
                .fold(f64::INFINITY, f64::min);
            assert!(d <= bound + 1e-6, "{q:?} is {d} off");
        }
    }
}

/// An end following the outlines where the base's side runs on slanted, `x = 100 + y / 6`, down
/// through its band: the side from the tangent line (y 4) to the sharp (y 0) is carried into the
/// zone by the bend's map, as cubic pieces, and every point of them lies within the recorded
/// bound of the side's image, [`BendMap::carry`] of its points. The flange's side is square
/// across and stays a line; the two meet the sharp apart, joined along its line.
#[test]
fn an_outline_end_follows_the_sides_image() {
    let mut parts = bracket_parts(bend(FRAC_PI_2, Datum::Sharp, (0.0, 100.0)));
    let c = [p(0.0, 0.0), p(100.0, 0.0), p(110.0, 60.0), p(0.0, 60.0)];
    parts.panels[0].region = Some(
        Outline::of_segments(
            (0..4)
                .map(|i| Segment::Line {
                    start: c[i],
                    end: c[(i + 1) % 4],
                })
                .collect(),
            Vec::new(),
        )
        .unwrap(),
    );
    let JointKind::Bend(b) = &mut parts.joints[0].kind else {
        panic!()
    };
    b.relief = (Relief::None, Relief::Outline);
    b.ends.near = (0.0, 100.0 + 4.0 / 6.0);
    let map = BendMap::of(b, len(T), BendRule::new(K).unwrap()).unwrap();
    let joint = parts.joints[0].clone();
    let dev = laid(&sheet(parts), &at_origin(0));
    let [fit] = dev.fits() else {
        panic!("{:?}", dev.fits())
    };
    assert_eq!(fit.what, Fitted::ZoneEnd(1));
    let FitBound::Proven(bound) = fit.bound else {
        panic!("{fit:?}")
    };
    assert!(bound <= 1e-3, "{bound}");
    let frame = JointFrame::from_a(&joint, &Rigid2::IDENTITY).unwrap();
    let image: Vec<Point2> = (0..=20_000)
        .map(|i| {
            let y = 4.0 * f64::from(i) / 20_000.0;
            map.carry(&frame, Side::A, p(100.0 + y / 6.0, y))
        })
        .collect();
    let [zone] = dev.zones() else {
        panic!("{:?}", dev.zones())
    };
    let pieces: Vec<&Segment> = zone
        .region
        .outer()
        .iter()
        .filter(|s| matches!(s, Segment::Cubic { .. }))
        .collect();
    assert!(!pieces.is_empty(), "{:?}", zone.region);
    for s in pieces {
        for i in 0..=16 {
            let q = s.at(f64::from(i) / 16.0);
            let d = image
                .iter()
                .map(|t| t.distance(q))
                .fold(f64::INFINITY, f64::min);
            assert!(d <= bound + 1e-6, "{q:?} is {d} off");
        }
    }
}

/// A bend of the base that stops at 80 of its 100: a slot 2 wide past the end, from 1 inside the
/// base's tangent line (y 4, so from y 5) out through the band, on beside the zone and the
/// flange's 20 across, and its width further: down to `−(BA − 4 + 20 − 4 + 2)`. An obround's end
/// is a half round as wide as the slot, so its area is `w (l − w/2) + π (w/2)² / 2`. A slot no
/// wider than 0 that the base runs on past is refused.
#[test]
fn a_slot_and_an_obround_are_cut_past_the_end() {
    let ba = ba();
    let with = |relief: Relief| {
        let mut b = bend(FRAC_PI_2, Datum::Sharp, (0.0, 80.0));
        b.relief = (Relief::None, relief);
        bracket(b)
    };
    let slot_of = |dev: &Development| -> Outline {
        let slots: Vec<_> = dev
            .trims()
            .iter()
            .filter(|t| t.panel.index() == 0 && bounds(&t.region).x_min() > 79.0)
            .collect();
        let [slot] = slots.as_slice() else {
            panic!("{:?}", dev.trims())
        };
        slot.region.clone()
    };
    let slot = slot_of(&laid(
        &with(Relief::Slot {
            width: len(2.0),
            depth: len(1.0),
        }),
        &at_origin(0),
    ));
    let b = bounds(&slot);
    let deep = -(ba - 4.0 + 20.0 - 4.0 + 2.0);
    assert!(close(b.x_min(), 80.0) && close(b.x_max(), 82.0), "{b:?}");
    assert!(close(b.y_max(), 5.0) && close(b.y_min(), deep), "{b:?}");
    let ob = slot_of(&laid(
        &with(Relief::Obround {
            width: len(2.0),
            depth: len(1.0),
        }),
        &at_origin(0),
    ));
    let long = 5.0 - deep;
    assert!(
        (ob.area().value - (2.0 * (long - 1.0) + PI / 2.0)).abs() < 1e-9,
        "{ob:?}"
    );
    assert!(close(bounds(&ob).y_max(), 5.0));
    assert_eq!(
        develop(
            &with(Relief::Slot {
                width: len(0.0),
                depth: len(1.0),
            }),
            &at_origin(0),
            Aim::default()
        ),
        Err(SheetError::Refused(Refusal::Joint {
            joint: JointId::new(0),
            why: JointRefusal::ReliefWidth,
        }))
    );
}

/// The pin's #24302 (`a_bend_relief_is_cut_where_the_base_runs_on_past_the_end`): a bend of the
/// base from 20 to 80. Where the base runs on past the end at 80, a slot 2 wide past it, from 1
/// inside the base's tangent line (y 4) out through the band. At the end at 20 the base runs on
/// less far than a slot 30 wide: no slot is cut, and the base's band goes from its tangent line
/// out, past its edge at x 0, so nothing of it lies against the zone's end.
#[test]
fn a_bend_relief_narrower_than_the_run_on_is_cut_and_a_wider_one_cuts_the_band_back() {
    let mut b = bend(FRAC_PI_2, Datum::Sharp, (20.0, 80.0));
    b.relief = (
        Relief::Slot {
            width: len(30.0),
            depth: len(1.0),
        },
        Relief::Slot {
            width: len(2.0),
            depth: len(1.0),
        },
    );
    let dev = laid(&bracket(b), &at_origin(0));
    let base: Vec<_> = dev
        .trims()
        .iter()
        .filter(|t| t.panel.index() == 0)
        .map(|t| bounds(&t.region))
        .collect();
    let slots: Vec<_> = base.iter().filter(|b| b.x_min() > 79.0).collect();
    let [slot] = slots.as_slice() else {
        panic!("one relief: {:?}", dev.trims())
    };
    assert!(
        close(slot.x_min(), 80.0) && close(slot.x_max(), 82.0) && close(slot.y_max(), 5.0),
        "{slot:?}"
    );
    assert!(slot.y_min() < 0.0, "{slot:?}");
    let band = base.first().unwrap_or_else(|| panic!("{:?}", dev.trims()));
    assert!(band.x_min() < 0.0 && close(band.y_max(), 4.0), "{band:?}");
}

/// A base with flanges along its bottom (y 0) and its right side (x 100): the zones' centre
/// lines run at `y = 4 − BA/2` and `x = 96 + BA/2`, so a corner relief is centred where they
/// cross; a round one of size 8 is its circle of radius 4, area `16 π`, and a square one has its
/// sides along the bends, area 64. A corner whose two bends run alike is refused.
#[test]
fn a_corner_relief_is_centred_where_the_zones_cross() {
    let ba = ba();
    let parts = |relief: CornerRelief, joints: [u32; 2]| {
        let mut side = bend(FRAC_PI_2, Datum::Sharp, (0.0, 60.0));
        side.tails = (Tail::Keep, Tail::Trim);
        SheetParts {
            panels: vec![
                plane("base", rect(0.0, 0.0, 100.0, 60.0)),
                plane("bottom", rect(0.0, -20.0, 100.0, 0.0)),
                plane("side", rect(0.0, 0.0, 20.0, 60.0)),
            ],
            joints: vec![
                Joint {
                    a: anchor(0, p(0.0, 0.0), Vec2::new(1.0, 0.0)),
                    b: anchor(1, p(0.0, 0.0), Vec2::new(1.0, 0.0)),
                    kind: JointKind::Bend(bend(FRAC_PI_2, Datum::Sharp, (0.0, 100.0))),
                },
                Joint {
                    a: anchor(0, p(100.0, 0.0), Vec2::new(0.0, 1.0)),
                    b: anchor(2, p(0.0, 0.0), Vec2::new(0.0, 1.0)),
                    kind: JointKind::Bend(side),
                },
            ],
            corners: vec![Corner {
                joints: joints.map(JointId::new),
                relief,
                size: len(8.0),
            }],
            ..SheetParts::default()
        }
    };
    let centre = p(96.0 + ba / 2.0, 4.0 - ba / 2.0);
    for (relief, area) in [
        (CornerRelief::Round, 16.0 * PI),
        (CornerRelief::Square, 64.0),
    ] {
        let dev = laid(&sheet(parts(relief, [0, 1])), &at_origin(0));
        let [cut] = dev.cuts() else {
            panic!("{:?}", dev.cuts())
        };
        assert!((cut.area().value - area).abs() < 1e-9, "{cut:?}");
        let b = bounds(cut);
        let mid = p((b.x_min() + b.x_max()) / 2.0, (b.y_min() + b.y_max()) / 2.0);
        assert!(mid.distance(centre) < 1e-9, "{b:?}");
    }
    assert_eq!(
        develop(
            &sheet(parts(CornerRelief::Round, [0, 0])),
            &at_origin(0),
            Aim::default()
        ),
        Err(SheetError::Refused(Refusal::Corner(0)))
    );
    let dev = laid(&sheet(parts(CornerRelief::Notch, [0, 1])), &at_origin(0));
    assert!(dev.cuts().is_empty());
}

/// A cone flattened past a full turn round its apex would lie over itself: its angles round the
/// axis span `2π / sin ½` and a hundredth more.
#[test]
fn a_cone_past_a_full_turn_is_refused() {
    let half: f64 = 0.5;
    let s = sheet(SheetParts {
        panels: vec![Panel {
            name: "hopper".into(),
            surface: Surface::Cone {
                half_angle: half,
                material: Material::Outside,
            },
            region: Some(rect(40.0, 0.0, 90.0, TAU / half.sin() + 0.01)),
        }],
        ..SheetParts::default()
    });
    assert_eq!(
        develop(&s, &at_origin(0), Aim::default()),
        Err(SheetError::Refused(Refusal::Panel {
            panel: PanelId::new(0),
            why: PanelRefusal::ConeOverlap,
        }))
    );
}

/// A piece no anchor holds lies beside the held one, `max(10 T, 5)` on, their lowest edges level;
/// with no anchors at all, the piece with the most material keeps the flat frame.
#[test]
fn free_pieces_lie_beside_the_held_ones() {
    let s = sheet(SheetParts {
        panels: vec![
            plane("tab", rect(-3.0, 7.0, 7.0, 17.0)),
            plane("base", rect(0.0, 0.0, 100.0, 60.0)),
        ],
        ..SheetParts::default()
    });
    let dev = laid(&s, &at_origin(1));
    assert_eq!(dev.anchored(), 1);
    assert_eq!(dev.pieces(), [vec![PanelId::new(1)], vec![PanelId::new(0)]]);
    let tab = bounds(&dev.panel(PanelId::new(0)).unwrap().outline);
    assert!(
        close(tab.x_min(), 100.0 + 10.0 * T) && close(tab.y_min(), 0.0),
        "{tab:?}"
    );
    let free = laid(&s, &[]);
    assert_eq!(free.placement(PanelId::new(1)), Some(Rigid2::IDENTITY));
    assert_eq!(free.pieces()[0], [PanelId::new(1)]);
}

/// A cut through the flange is laid out where the flange is.
#[test]
fn a_cut_moves_with_its_panel() {
    let mut parts = bracket_parts(bend(FRAC_PI_2, Datum::Sharp, (0.0, 100.0)));
    let hole = rect(40.0, -15.0, 60.0, -5.0).moved(&flange_chart());
    parts.cuts = vec![Cut {
        panel: PanelId::new(1),
        region: hole.clone(),
    }];
    let dev = laid(&sheet(parts), &at_origin(0));
    let place = dev.placement(PanelId::new(1)).unwrap();
    assert_eq!(dev.cuts(), [hole.moved(&place)]);
    let b = bounds(&dev.cuts()[0]);
    assert!(
        close(b.y_max(), 8.0 - ba() - 5.0) && close(b.x_min(), 40.0),
        "{b:?}"
    );
}

/// The map under a quarter bend at its sharp, `R` 2, `T` 2, K ½: the panel's surface radius is
/// `R + T` = 4 and the setback 4, so the sharp lands `3 atan(1)` = `3π/4` past the tangent line,
/// half the zone's `3π/2`; each tangent line lands on itself.
#[test]
fn the_bend_map_carries_the_sharp_to_the_zone_middle() {
    let b = bend(FRAC_PI_2, Datum::Sharp, (0.0, 100.0));
    let rule = BendRule::new(K).unwrap();
    let map = BendMap::of(&b, len(T), rule).unwrap();
    assert!(close(map.in_zone(4.0), ba() / 2.0));
    assert_eq!(map.in_zone(0.0), 0.0);
    let joint = &bracket_parts(b.clone()).joints[0];
    let frame = JointFrame::from_a(joint, &Rigid2::IDENTITY).unwrap();
    let across = |q: Point2| frame.read(q).1;
    // Each panel's tangent line stays; its sharp, laid flat the setback past that line (on the
    // flange, `BA - 8` across), goes to the zone's middle.
    assert!(close(across(map.carry(&frame, Side::A, p(3.0, 4.0))), -4.0));
    let mid = map.carry(&frame, Side::A, p(3.0, 0.0));
    assert!(close(across(mid), ba() / 2.0 - 4.0) && close(frame.read(mid).0, 3.0));
    assert!(close(
        across(map.carry(&frame, Side::B, frame.at(3.0, ba() - 8.0))),
        ba() / 2.0 - 4.0
    ));
    assert!(close(
        across(map.carry(&frame, Side::B, frame.at(3.0, ba() - 4.0))),
        ba() - 4.0
    ));
    // Along the joint a rate stays; across it at the tangent line it is stretched by 3/4.
    let (_, d) = map.carry_rate(&frame, Side::A, p(3.0, 4.0), Vec2::new(1.0, -1.0));
    assert!(close(d.x, 1.0) && close(d.y, -0.75), "{d:?}");
    let mut hem = b;
    hem.datum = Datum::Tangent;
    assert!(BendMap::of(&hem, len(T), rule).is_none());
}

/// A mitre's cut: at a quarter turn toward the material the panels' metal meets `T + gap/√2`
/// back, away from it `gap/√2`, through a flat panel `gap/2`; back to back (a half turn) the
/// lean is nothing and so is the cut. A plain cut is what it says.
#[test]
fn a_laps_cuts_are_its_closed_forms() {
    let gap = 0.6;
    let miter = Lap::Miter { gap: len(gap) };
    for (turn, want) in [
        (FRAC_PI_2, T + gap / SQRT_2),
        (-FRAC_PI_2, gap / SQRT_2),
        (0.0, gap / 2.0),
        (PI, 0.0),
    ] {
        let (a, b) = miter.cuts(turn, len(T));
        assert!(close(a.mm(), want) && a == b, "{turn}: {a:?} {b:?}");
    }
    assert_eq!(
        Lap::Cut(len(1.0), len(2.0)).cuts(1.0, len(T)),
        (len(1.0), len(2.0))
    );
}

#[test]
fn what_the_layout_cannot_take_is_refused_by_name() {
    let s = bracket(bend(FRAC_PI_2, Datum::Sharp, (0.0, 100.0)));
    let at = |i| (PanelId::new(i), Rigid2::IDENTITY);
    assert_eq!(
        develop(&s, &[at(5)], Aim::default()),
        Err(SheetError::Refused(Refusal::NoPanel(PanelId::new(5))))
    );
    assert_eq!(
        develop(&s, &[at(1), at(0), at(1)], Aim::default()),
        Err(SheetError::Refused(Refusal::AnchoredTwice(PanelId::new(1))))
    );

    let mut parts = bracket_parts(bend(FRAC_PI_2, Datum::Sharp, (0.0, 100.0)));
    parts.corners = vec![Corner {
        joints: [JointId::new(0), JointId::new(0)],
        relief: CornerRelief::Round,
        size: len(1.0),
    }];
    assert_eq!(
        develop(&sheet(parts), &at_origin(0), Aim::default()),
        Err(SheetError::Refused(Refusal::Corner(0)))
    );
}

/// The base's side a cubic (straight, but a cubic) reaching into the band of its kept tail: its
/// crossings with the band's lines and its ends there are where the line's would be, so the
/// trims are the plain bracket's. So is a free end where both panels end square: it runs
/// straight across, as a notch's does, and nothing is followed.
#[test]
fn a_curve_in_a_band_is_read_by_its_crossings() {
    let plain = laid(
        &bracket(bend(FRAC_PI_2, Datum::Sharp, (0.0, 100.0))),
        &at_origin(0),
    );
    let mut parts = bracket_parts(bend(FRAC_PI_2, Datum::Sharp, (0.0, 100.0)));
    let mut outer = rect(0.0, 0.0, 100.0, 60.0).outer().to_vec();
    outer[3] = Segment::cubic(p(0.0, 60.0), p(0.0, 40.0), p(0.0, 20.0), p(0.0, 0.0));
    parts.panels[0].region = Some(Outline::of_segments(outer, Vec::new()).unwrap());
    let curved = laid(&sheet(parts), &at_origin(0));
    assert_eq!(curved.trims(), plain.trims());

    let mut b = bend(FRAC_PI_2, Datum::Sharp, (0.0, 100.0));
    b.relief = (Relief::None, Relief::Outline);
    let free = laid(&bracket(b), &at_origin(0));
    assert!(free.fits().is_empty(), "{:?}", free.fits());
    assert_eq!(free.zones()[0].region.outer().len(), 4);
    assert!(close(free.zones()[0].region.area().value, 100.0 * ba()));
}

/// Two squares of side 10 side by side, rip along the line `x = 10` with `lap` and the sheet
/// turning `turn` across it: the areas of the panel on the left (`a`) and of the one on the right.
fn lapped_areas(lap: Lap, turn: f64) -> (f64, f64) {
    let edge = vec![p(10.0, 0.0), p(10.0, 10.0)];
    let s = sheet(SheetParts {
        panels: vec![
            plane("a", rect(0.0, 0.0, 10.0, 10.0)),
            plane("b", rect(10.0, 0.0, 20.0, 10.0)),
        ],
        joints: vec![Joint {
            a: anchor(0, p(10.0, 0.0), Vec2::new(0.0, 1.0)),
            b: anchor(1, p(10.0, 0.0), Vec2::new(0.0, 1.0)),
            kind: JointKind::Rip(Rip {
                edges: (edge.clone(), edge),
                curves: (Vec::new(), Vec::new()),
                turns: vec![turn; 2],
                lap,
            }),
        }],
        ..SheetParts::default()
    });
    let dev = laid(&s, &at_origin(0));
    let area = |n: u32| dev.panel(PanelId::new(n)).unwrap().outline.area().value;
    (area(0), area(1))
}

/// A lapped corner at a quarter turn (the sheet of thickness `T = 2` turning toward its
/// material), gap 0.1: the covering panel keeps its whole edge (a full overlap) or is cut back
/// by the thickness it leaves uncovered (a partial one), and the covered one is cut back by the
/// covering panel's thickness and the gap. The areas follow from the squares' sides: truth, no
/// pin number.
#[test]
fn a_lapped_corner_cuts_the_covered_panel_by_the_covering_thickness_and_the_gap() {
    let lap = |covering_a, amount: Option<f64>| Lap::Overlap {
        covering_a,
        amount: amount.map(len),
        gap: len(0.1),
    };
    let (a, b) = lapped_areas(lap(true, None), FRAC_PI_2);
    assert!(
        close(a, 100.0) && close(b, (10.0 - (T + 0.1)) * 10.0),
        "{a} {b}"
    );
    let (a, b) = lapped_areas(lap(false, None), FRAC_PI_2);
    assert!(
        close(a, (10.0 - (T + 0.1)) * 10.0) && close(b, 100.0),
        "{a} {b}"
    );
    let (a, b) = lapped_areas(lap(true, Some(T / 2.0)), FRAC_PI_2);
    assert!(
        close(a, (10.0 - T / 2.0) * 10.0) && close(b, (10.0 - (T + 0.1)) * 10.0),
        "{a} {b}"
    );
}

/// A corner that turns away from the material by 60 degrees: the covering panel's cut is below
/// 0, so it runs on past the edge by `T (1 - cos) / sin`, the cut a rip with every cut at 0 or
/// more could not make.
#[test]
fn a_cut_below_zero_runs_the_covering_panel_on_past_its_edge() {
    let turn = -PI / 3.0;
    let (a, _) = lapped_areas(
        Lap::Overlap {
            covering_a: true,
            amount: None,
            gap: len(0.1),
        },
        turn,
    );
    let beyond = T * (1.0 - turn.cos()) / turn.sin().abs();
    assert!(close(a, (10.0 + beyond) * 10.0), "{a} {beyond}");
}

/// A full overlap in a plane that would carry a circular edge through its centre is refused by
/// name; the same cut as a partial overlap is not refused for it.
#[test]
fn a_full_overlap_that_would_invert_an_arc_is_refused() {
    let arc = |r: f64| Segment::Arc {
        centre: p(0.0, 0.0),
        start: p(r, 0.0),
        end: p(-r, 0.0),
        sense: Sense::Forward,
    };
    let disc = Outline::of_segments(
        vec![
            arc(1.0),
            Segment::Line {
                start: p(-1.0, 0.0),
                end: p(1.0, 0.0),
            },
        ],
        Vec::new(),
    )
    .unwrap();
    let ring = Outline::of_segments(
        vec![
            Segment::Line {
                start: p(1.0, 0.0),
                end: p(40.0, 0.0),
            },
            arc(40.0),
            Segment::Line {
                start: p(-40.0, 0.0),
                end: p(-1.0, 0.0),
            },
            arc(1.0).reversed(),
        ],
        Vec::new(),
    )
    .unwrap();
    let edge = vec![p(1.0, 0.0), p(0.0, 1.0), p(-1.0, 0.0)];
    let run = |amount: Option<f64>| {
        let s = sheet(SheetParts {
            panels: vec![plane("disc", disc.clone()), plane("ring", ring.clone())],
            joints: vec![Joint {
                a: anchor(0, p(1.0, 0.0), Vec2::new(0.0, 1.0)),
                b: anchor(1, p(1.0, 0.0), Vec2::new(0.0, 1.0)),
                kind: JointKind::Rip(Rip {
                    edges: (edge.clone(), edge.clone()),
                    curves: (vec![arc(1.0)], vec![arc(1.0)]),
                    turns: vec![FRAC_PI_2; 3],
                    lap: Lap::Overlap {
                        covering_a: false,
                        amount: amount.map(len),
                        gap: len(0.1),
                    },
                }),
            }],
            ..SheetParts::default()
        });
        develop(&s, &at_origin(0), Aim::default())
    };
    assert_eq!(
        run(None).err(),
        Some(SheetError::Refused(Refusal::Joint {
            joint: JointId::new(0),
            why: JointRefusal::OverlapArcRadius,
        }))
    );
    assert!(!matches!(
        run(Some(T)).err(),
        Some(SheetError::Refused(Refusal::Joint {
            why: JointRefusal::OverlapArcRadius,
            ..
        }))
    ));
}

/// The pin's slanted bracket with its plate's slanted side made a slit's, as where a flange
/// stands on a hole's edge between slits (#24071, #11903): the plate runs on round a hole whose
/// top edge lies on the band's far line (y = −2, T past the sharp), and the slit's side runs from
/// the hole's corner at (1.5, −2) up through (−3, 4) on the plate's tangent line to its tip at
/// (−13.5, 18), the plate past it. `split` puts a vertex in that side at (−1.5, 2), halfway
/// across the band. The flange is drawn in its own chart, its side slanted from (0, 0) to
/// (15, −20).
fn slit_bracket(split: bool) -> Sheet {
    let chart = flange_chart();
    let ring = |pts: &[(f64, f64)]| -> Vec<Segment> {
        let c: Vec<Point2> = pts.iter().map(|&(x, y)| p(x, y)).collect();
        (0..c.len())
            .map(|i| Segment::Line {
                start: c[i],
                end: c[(i + 1) % c.len()],
            })
            .collect()
    };
    let mut hole = vec![(1.5, -2.0)];
    if split {
        hole.push((-1.5, 2.0));
    }
    hole.extend([
        (-13.5, 18.0),
        (-15.0, 18.0),
        (0.0, -2.0),
        (0.0, -60.0),
        (100.0, -60.0),
        (100.0, -2.0),
    ]);
    let plate = Outline::of_segments(
        ring(&[(-60.0, -80.0), (140.0, -80.0), (140.0, 60.0), (-60.0, 60.0)]),
        vec![ring(&hole)],
    )
    .unwrap();
    let flange = Outline::of_segments(
        ring(&[(0.0, 0.0), (15.0, -20.0), (100.0, -20.0), (100.0, 0.0)]),
        Vec::new(),
    )
    .unwrap();
    let mut b = bend(FRAC_PI_2, Datum::Sharp, (0.0, 100.0));
    b.ends.near = (-3.0, 100.0);
    b.ends.far = (3.0, 100.0);
    b.tails = (Tail::Keep, Tail::Keep);
    b.relief = (Relief::Outline, Relief::Notch);
    sheet(SheetParts {
        panels: vec![plane("plate", plate), plane("flange", flange.moved(&chart))],
        joints: vec![Joint {
            a: anchor(0, p(0.0, 0.0), Vec2::new(1.0, 0.0)),
            b: anchor(
                1,
                chart.point(p(0.0, 0.0)),
                chart.vector(Vec2::new(1.0, 0.0)),
            ),
            kind: JointKind::Bend(b),
        }],
        ..SheetParts::default()
    })
}

/// A bend's end on a hole's edge walks the hole's loop, and a straight side split at a vertex
/// of its loop bounds the band as the side whole does (the pin's
/// `a_straight_side_split_at_a_vertex_bounds_the_band_as_one_side`). The slit's side of
/// [`slit_bracket`] runs straight across the plate's band, so the band's end follows it, from
/// (−3, 4) on the plate's tangent line to (1.5, −2) on its far line, and the plate past the slit
/// keeps its band. Split halfway across the band, the side still does: a square end at −3 would
/// cross the slit and take a triangle of the plate past it.
#[test]
fn a_straight_side_split_at_a_vertex_bounds_the_band_as_one_side() {
    let trim = |split: bool| -> Vec<Point2> {
        let dev = laid(&slit_bracket(split), &at_origin(0));
        dev.trims()
            .iter()
            .find(|t| t.panel == PanelId::new(0))
            .map_or_else(Vec::new, |t| {
                t.region.outer().iter().map(Segment::start).collect()
            })
    };
    let (whole, split) = (trim(false), trim(true));
    let has = |pts: &[Point2], q: Point2| pts.iter().any(|x| x.distance(q) < 2e-3);
    assert!(
        has(&whole, p(-3.0, 4.0)) && has(&whole, p(1.5, -2.0)),
        "the side whole: the band's end follows it across: {whole:?}"
    );
    assert!(
        whole.len() == split.len() && whole.iter().zip(&split).all(|(a, b)| a.distance(*b) < 1e-9),
        "the side split cuts the same band: {whole:?} vs {split:?}"
    );
}

/// A panel with a thin ellipse arc of more than a half turn, ripped along the side before it and
/// cut back there by 2.5e-7. That is near enough for the two to meet, so the arc's start is moved
/// to the new edge's end, for which it is split. Both pieces are the arc's, and each line keeps
/// the number it had, whichever way the rip runs along the side. A region made of the outline
/// holds it piece for piece.
#[test]
fn a_rip_keeps_the_numbers_past_an_arc_it_splits() {
    let (a, b, from, sweep) = (10.0, 0.2, 0.8, 4.0);
    let at = |t: f64| p(a * f64::cos(t), b * f64::sin(t));
    let ends = [at(from), at(from + sweep)];
    let top = p(12.0, 6.0);
    let major = Vec2::new(a, 0.0);
    let mut outer = vec![Segment::ellipse(
        p(0.0, 0.0),
        major,
        b / a,
        ends,
        Sense::Forward,
    )];
    let corners = [ends[1], p(1.0, -5.0), p(12.0, -5.0), top, ends[0]];
    outer.extend(corners.windows(2).map(|w| Segment::Line {
        start: w[0],
        end: w[1],
    }));
    let profile = Outline::of_segments(outer, Vec::new()).unwrap();
    let long = top.distance(ends[0]);
    let beside = rect(0.0, 0.0, long, 3.0);
    // the ripped side on each panel, the profile on the left of its way, the other on the right
    let sides = [[top, ends[0]], [p(0.0, 3.0), p(long, 3.0)]];
    for back in [false, true] {
        let mut on = sides;
        let mut panels = vec![
            plane("profile", profile.clone()),
            plane("beside", beside.clone()),
        ];
        let mut cuts = [len(2.5e-7), len(0.0)];
        if back {
            on = [[sides[1][1], sides[1][0]], [sides[0][1], sides[0][0]]];
            panels.reverse();
            cuts.reverse();
        }
        let way = |s: [Point2; 2]| *(s[1] - s[0]).normalized().unwrap();
        let s = sheet(SheetParts {
            panels,
            joints: vec![Joint {
                a: anchor(0, on[0][0], way(on[0])),
                b: anchor(1, on[1][0], way(on[1])),
                kind: JointKind::Rip(Rip {
                    edges: (on[0].to_vec(), on[1].to_vec()),
                    curves: (Vec::new(), Vec::new()),
                    turns: vec![0.0; 2],
                    lap: Lap::Cut(cuts[0], cuts[1]),
                }),
            }],
            ..SheetParts::default()
        });
        let id = u32::from(back);
        let dev = laid(&s, &at_origin(id));
        let flat = dev.panel(PanelId::new(id)).unwrap();
        let count = |e: EdgeFrom| flat.from[0].iter().filter(|&&f| f == e).count();
        assert_eq!(count(EdgeFrom::Own(0)), 2, "{:?}", flat.from);
        for k in 1..4 {
            assert_eq!(count(EdgeFrom::Own(k)), 1, "{:?}", flat.from);
        }
        assert_eq!(count(EdgeFrom::Rip(JointId::new(0))), 1);
        assert_eq!(flat.from[0].len(), 6);
        let region = scx_planar::Region::new(
            flat.outline.outer().to_vec(),
            Vec::new(),
            scx_num::units::Resolution::default(),
        )
        .unwrap();
        assert!(!region.outer().sources().is_split());
        assert_eq!(region.outer().sources().given_len(), 6);
    }
}
