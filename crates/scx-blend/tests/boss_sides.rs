// Written for solidcorex. Apache-2.0.
//! A free boss's curved sides carried on below its foot (rows `PF6778`, `PF7036`).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_brep::Brep;

use crate::sc::{
    arc, block, chamfer, circle, common, cut, cylinder, edge_at, extrude_in, frame, kept_below,
    line, polygon, rect, revolve_in, round, union, vol, with_cx,
};

fn show(what: &str, b: &Brep, at: [f64; 3], d: f64, within: impl Fn(f64, f64) -> f64 + Copy) {
    let e = edge_at(b, at);
    let len = 40.0;
    let was = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full).unwrap());
    eprintln!("P {what} before: clean {}", was.is_clean());
    for f in b.faces() {
        let segs = f.loops().map(|l| l.uses().count()).collect::<Vec<_>>();
        if segs.len() > 1 {
            for u in f.loops().flat_map(|l| l.uses().collect::<Vec<_>>()) {
                if let scx_brep::EdgeShape::Curve { curve, .. } = u.edge().shape() {
                    eprintln!("P {what} rim {segs:?} {:.300}", format!("{curve:?}"));
                }
            }
        }
    }
    for (how, got, whole, rolled) in [
        ("chamfer", chamfer(b, &[e], d), len / 2.0 * d * d, false),
        (
            "round",
            round(b, &[e], d),
            len * d * d * (1.0 - PI / 4.0),
            true,
        ),
    ] {
        match got {
            Err(why) => eprintln!("P {what} {how} {d}: REFUSED {}", {
                let s = format!("{why:?}");
                s.chars().take(260).collect::<String>()
            }),
            Ok(got) => {
                let r = with_cx(|cx| scx_check::check(&got, cx, scx_check::Scope::Full).unwrap());
                if !r.is_clean() {
                    eprintln!(
                        "P {what} {how} {d} finds {:.700}",
                        format!("{:?} {:?}", r.list, r.undecided)
                    );
                }
                let left = whole - (vol(b) - vol(&got));
                let solids = got.regions().filter(|r| r.is_solid()).count();
                eprintln!(
                    "P {what} {how} {d}: left {left:.6} want {:.6} clean {} solids {solids} faces {}",
                    kept_below(rolled, d, within),
                    r.is_clean(),
                    got.faces().count()
                );
            }
        }
    }
}

/// Area over x of the strips `y0..y1` of `span(x)`, y cut to `0..to`.
fn strips(xs: [f64; 2], to: f64, span: impl Fn(f64) -> [f64; 2]) -> f64 {
    let n = 400;
    let (c, h) = ((xs[0] + xs[1]) / 2.0, (xs[1] - xs[0]) / 2.0);
    let w = PI / f64::from(n);
    (0..n)
        .map(|i| {
            let s = w * (f64::from(i) + 0.5);
            let [a, b] = span(c - h * s.cos());
            (b.min(to) - a.max(0.0)).max(0.0) * h * s.sin() * w
        })
        .sum()
}

#[test]
fn probe_meet() {
    let base = block([0.0; 3], [40.0, 30.0, 14.0]);
    let s = 0.5_f64;
    // a lens between two cylinders whose sides close 3 below the foot
    let l = (1.0 + s * s).sqrt();
    let a = cylinder(
        [20.0, 7.5 + 4.0 * s, 10.0],
        [0.0, -s / l, 1.0 / l],
        5.0,
        16.0 * l,
    );
    let b = cylinder(
        [20.0, 0.5 - 4.0 * s, 10.0],
        [0.0, s / l, 1.0 / l],
        5.0,
        16.0 * l,
    );
    let slab = block([0.0, -20.0, 14.0], [40.0, 60.0, 4.0]);
    let boss = common(&common(&a, &b), &slab);
    let body = union(&base, &boss);
    let lens = move |t: f64, y: f64| {
        strips([15.0, 25.0], y, |x| {
            let h = (25.0 - (x - 20.0) * (x - 20.0)).max(0.0).sqrt() * l;
            [7.5 + s * t - h, 0.5 - s * t + h]
        })
    };
    // the foot's half width is 5 l - 3.5
    for d in [5.0, 6.0, 7.0, 8.0, 9.0, 10.0] {
        show("lens", &body, [2.0, 0.0, 14.0], d, lens);
    }
    // a D: the front cylinder with an upright flat back at 5.5
    let boss = common(&a, &block([0.0, -20.0, 14.0], [40.0, 25.5, 4.0]));
    let body = union(&base, &boss);
    let dee = move |t: f64, y: f64| {
        strips([15.0, 25.0], y, |x| {
            let h = (25.0 - (x - 20.0) * (x - 20.0)).max(0.0).sqrt() * l;
            [7.5 + s * t - h, 5.5]
        })
    };
    for d in [5.0, 7.0, 9.0, 10.0] {
        show("dee", &body, [2.0, 0.0, 14.0], d, dee);
    }
    // a waist between two leaning cylinders taken out of a box
    let front = cylinder(
        [20.0, 0.5 + 6.0 * s, 8.0],
        [0.0, -s / l, 1.0 / l],
        2.5,
        16.0,
    );
    let back = cylinder([20.0, 9.5 - 6.0 * s, 8.0], [0.0, s / l, 1.0 / l], 2.5, 16.0);
    let boss = cut(
        &cut(&block([14.0, 2.0, 14.0], [12.0, 6.0, 4.0]), &front),
        &back,
    );
    let body = union(&base, &boss);
    let waist = move |t: f64, y: f64| {
        strips([14.0, 26.0], y, |_| [2.0, 8.0])
            - strips([17.5, 22.5], y, |x| {
                let h = (6.25 - (x - 20.0) * (x - 20.0)).max(0.0).sqrt() * l;
                [
                    (0.5 + s * t - h).max(2.0),
                    (0.5 + s * t + h).clamp(2.0, 8.0),
                ]
            })
            - strips([17.5, 22.5], y, |x| {
                let h = (6.25 - (x - 20.0) * (x - 20.0)).max(0.0).sqrt() * l;
                [
                    (9.5 - s * t - h).clamp(2.0, 8.0),
                    (9.5 - s * t + h).min(8.0),
                ]
            })
    };
    for d in [5.0, 6.0, 7.0, 8.0, 10.0] {
        show("waist", &body, [2.0, 0.0, 14.0], d, waist);
    }
    // the same by two leaning notches of planes, their tips 3 apart at the foot
    let notch = |y: f64, back: f64| {
        let f = frame(
            [20.0, y - 6.0 * s * back, 8.0],
            [0.0, s * back / l, 1.0 / l],
            [1.0, 0.0, 0.0],
        );
        // x is x; y is across, one over l of it seen square
        extrude_in(
            &f,
            polygon(&if back > 0.0 {
                vec![[0.0, 0.0], [6.0, 6.0], [-6.0, 6.0]]
            } else {
                vec![[0.0, 0.0], [-6.0, -6.0], [6.0, -6.0]]
            }),
            vec![],
            0.0,
            18.0,
        )
    };
    let boss = cut(
        &cut(
            &block([14.0, 2.0, 14.0], [12.0, 6.0, 4.0]),
            &notch(3.5, -1.0),
        ),
        &notch(6.5, 1.0),
    );
    let body = union(&base, &boss);
    let vees = move |t: f64, y: f64| {
        strips([14.0, 20.0], y, |x| {
            let g = (20.0 - x).abs() * l;
            [(3.5 + s * t - g).max(2.0), (6.5 - s * t + g).min(8.0)]
        }) * 2.0
    };
    for d in [5.0, 6.0, 7.0, 8.0, 10.0] {
        show("vees", &body, [2.0, 0.0, 14.0], d, vees);
    }
}

#[test]
fn probe_gap() {
    let base = block([0.0; 3], [40.0, 30.0, 14.0]);
    for (slot, name) in [
        ([10.0, 3.0, 9.0, 20.0, 5.0, 2.0], "wide 9..11"),
        ([10.0, 3.0, 9.0, 20.0, 1.0, 2.0], "narrow 9..11"),
    ] {
        let part = cut(
            &base,
            &block([slot[0], slot[1], slot[2]], [slot[3], slot[4], slot[5]]),
        );
        for lean in [0.0, 0.01, 0.1] {
            let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
            let side = polygon(&[
                [2.5, 14.0],
                [6.5, 14.0],
                [6.5 + 4.0 * lean, 18.0],
                [2.5 + 4.0 * lean, 18.0],
            ]);
            let body = union(&part, &extrude_in(&f, side, vec![], 15.0, 25.0));
            let inside = move |t: f64, y: f64| {
                let near: f64 = 2.5 - lean * t;
                10.0 * (y.min(6.5 - lean * t) - near.max(0.0)).max(0.0)
            };
            for d in [7.0, 10.0, 12.0] {
                show(
                    &format!("slot {name} lean {lean}"),
                    &body,
                    [2.0, 0.0, 14.0],
                    d,
                    inside,
                );
            }
        }
    }
    // a tube whose bore's floor lies at the foot
    for lean in [0.0, 0.1] {
        let l = (1.0_f64 + lean * lean).sqrt();
        let whole = |r: f64, z: f64| {
            let c = cylinder(
                [20.0, 5.0 - 6.0 * lean, 8.0],
                [0.0, lean / l, 1.0 / l],
                r,
                16.0,
            );
            common(&c, &block([0.0, -20.0, z], [40.0, 60.0, 4.0]))
        };
        let body = union(&base, &cut(&whole(3.0, 14.0), &whole(2.0, 14.0)));
        let inside = move |t: f64, y: f64| {
            strips([17.0, 23.0], y, |x| {
                let h = (9.0 - (x - 20.0) * (x - 20.0)).max(0.0).sqrt() * l;
                [5.0 - lean * t - h, 5.0 - lean * t + h]
            })
        };
        for d in [5.0, 9.0] {
            show(&format!("tube {lean}"), &body, [2.0, 0.0, 14.0], d, inside);
        }
    }
}

#[test]
fn probe_round_sides() {
    let base = block([0.0; 3], [40.0, 30.0, 14.0]);
    let keep = block([0.0, -20.0, 14.0], [40.0, 60.0, 20.0]);
    // a ball with its centre `h` above the top
    for h in [2.0, -2.0] {
        let f = frame([20.0, 6.0, 14.0 + h], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        let ball = revolve_in(
            &f,
            vec![
                arc([0.0, 0.0], 4.0, -PI / 2.0, PI),
                line([0.0, 4.0], [0.0, -4.0]),
            ],
        );
        let body = union(&base, &common(&ball, &keep));
        let inside = move |t: f64, y: f64| {
            let r2 = 16.0 - (h + t) * (h + t);
            if r2 <= 0.0 {
                return 0.0;
            }
            crate::sc::ellipse_within(6.0, [r2.sqrt(); 2], y)
        };
        for d in [5.0, 8.0, 10.0] {
            show(&format!("ball {h}"), &body, [2.0, 0.0, 14.0], d, inside);
        }
    }
    // a torus side: bulging (tube centre 2 out, r 2.5, h above) and a waist
    for h in [1.5, -1.5] {
        let f = frame([20.0, 6.0, 14.0 + h], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        let ring = revolve_in(
            &f,
            vec![
                line([0.0, -2.5], [3.0, -2.5]),
                arc([3.0, 0.0], 2.5, -PI / 2.0, PI),
                line([3.0, 2.5], [0.0, 2.5]),
                line([0.0, 2.5], [0.0, -2.5]),
            ],
        );
        let body = union(&base, &common(&ring, &keep));
        let inside = move |t: f64, y: f64| {
            let r2 = 6.25 - (h + t) * (h + t);
            if r2 <= 0.0 {
                return 0.0;
            }
            crate::sc::ellipse_within(6.0, [3.0 + r2.sqrt(); 2], y)
        };
        for d in [4.0, 8.0, 10.0] {
            show(&format!("torus {h}"), &body, [2.0, 0.0, 14.0], d, inside);
        }
        let waist = revolve_in(
            &f,
            vec![
                line([0.0, -2.5], [5.0, -2.5]),
                arc([5.0, 0.0], 2.5, -PI / 2.0, -PI),
                line([5.0, 2.5], [0.0, 2.5]),
                line([0.0, 2.5], [0.0, -2.5]),
            ],
        );
        let body = union(&base, &common(&waist, &keep));
        let inside = move |t: f64, y: f64| {
            let r2 = 6.25 - (h + t) * (h + t);
            if r2 <= 0.0 {
                return 0.0;
            }
            crate::sc::ellipse_within(6.0, [5.0 - r2.sqrt(); 2], y)
        };
        for d in [5.0, 8.0] {
            show(&format!("neck {h}"), &body, [2.0, 0.0, 14.0], d, inside);
        }
    }
    let _ = (circle, rect);
}

#[test]
fn probe_round_nurbs() {
    let base = block([0.0; 3], [40.0, 30.0, 14.0]);
    let above = block([0.0, -20.0, 14.0], [40.0, 60.0, 4.0]);
    // a wavy profile swept straight along a leaning axis
    for lean in [0.0, 0.3, -0.3] {
        let l = (1.0_f64 + lean * lean).sqrt();
        let from = [20.0, 5.5 - 6.0 * lean, 8.0];
        let f = frame(from, [0.0, lean / l, 1.0 / l], [1.0, 0.0, 0.0]);
        let p = scx_num::vector2d::Point2::new;
        let bulge =
            scx_planar::Segment::cubic(p(-4.0, -2.0), p(-2.0, -5.0), p(2.0, 0.0), p(4.0, -2.0));
        let outline = vec![
            bulge,
            line([4.0, -2.0], [4.0, 2.5]),
            line([4.0, 2.5], [-4.0, 2.5]),
            line([-4.0, 2.5], [-4.0, -2.0]),
        ];
        let boss = common(&extrude_in(&f, outline, vec![], 0.0, 20.0), &above);
        for face in boss.faces() {
            eprintln!("P face {:.60}", format!("{:?}", face.surface()));
        }
        let body = union(&base, &boss);
        let inside = move |t: f64, y: f64| {
            let n = 400;
            (0..n)
                .map(|i| {
                    let u = (f64::from(i) + 0.5) / f64::from(n);
                    let (a, b, c, d) = (
                        (1.0 - u).powi(3),
                        3.0 * u * (1.0 - u).powi(2),
                        3.0 * u * u * (1.0 - u),
                        u.powi(3),
                    );
                    let dx =
                        3.0 * ((1.0 - u).powi(2) * 2.0 + 2.0 * u * (1.0 - u) * 4.0 + u * u * 2.0);
                    let v = (-2.0 * a - 5.0 * b - 2.0 * d + 0.0 * c) * l;
                    let mid = 5.5 - lean * t;
                    (y.min(mid + 2.5 * l) - (mid + v).max(0.0)).max(0.0) * dx / f64::from(n)
                })
                .sum()
        };
        for d in [5.0, 9.0] {
            show(&format!("wavy {lean}"), &body, [2.0, 0.0, 14.0], d, inside);
        }
    }
}

/// `b`'s front top edge blended with Stop asked, under `proofs`.
fn stopped(
    b: &Brep,
    d: f64,
    rolled: bool,
    scale: f64,
    proofs: scx_brep::op::Proofs,
    promotes: bool,
) -> Result<Brep, scx_blend::InsertError> {
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    let e = edge_at(b, [2.0 * scale, 0.0, 14.0 * scale]);
    let (size, section) = if rolled {
        (
            scx_blend::Size::Radius(crate::sc::mm(d * scale)),
            scx_surface::blend::Section::Circle,
        )
    } else {
        (
            scx_blend::Size::Chamfer(scx_blend::Chamfer::Equal(crate::sc::mm(d * scale))),
            scx_surface::blend::Section::Chord,
        )
    };
    let ask = scx_blend::BlendAsk {
        edges: vec![e],
        size,
        section,
    };
    let opts = scx_blend::BlendOptions {
        wall_foot: scx_blend::WallFoot::Stop,
        ..scx_blend::BlendOptions::default()
    };
    let doc = scx_brep::Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promotes);
    let (mut scratch, stop) = (Scratch::new(), scx_num::budget::Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_blend::blend_with(b, &[ask], &opts, &mut cx).map(|x| x.done.body)
}

fn both(what: &str, b: &Brep, d: f64, within: impl Fn(f64, f64) -> f64 + Copy) {
    use scx_brep::op::Proofs;
    for rolled in [false, true] {
        let whole = if rolled {
            40.0 * d * d * (1.0 - PI / 4.0)
        } else {
            20.0 * d * d
        };
        let want = kept_below(rolled, d, within);
        for (proofs, promotes) in [
            (Proofs::Sample, true),
            (Proofs::Prove, true),
            (Proofs::Sample, false),
        ] {
            let name = format!("{what} rolled {rolled} {d} {proofs:?} promotes {promotes}");
            match stopped(b, d, rolled, 1.0, proofs, promotes) {
                Err(why) => {
                    let s: String = format!("{why:?}").chars().take(200).collect();
                    eprintln!("Q {name}: REFUSED {s}");
                }
                Ok(got) => {
                    let r =
                        with_cx(|cx| scx_check::check(&got, cx, scx_check::Scope::Full).unwrap());
                    let left = whole - (vol(b) - vol(&got));
                    let why: String = if r.is_clean() {
                        "clean".into()
                    } else {
                        format!("{:?} {:?}", r.list, r.undecided)
                            .chars()
                            .take(500)
                            .collect()
                    };
                    eprintln!("Q {name}: left {left:.7} want {want:.7} {why}");
                }
            }
        }
    }
}

/// A profile of `y` and height drawn 15..25 along the edge.
fn lug(outline: Vec<scx_planar::Segment>) -> Brep {
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    extrude_in(&f, outline, vec![], 15.0, 25.0)
}

#[test]
fn probe_more_bowed() {
    let base = block([0.0; 3], [40.0, 30.0, 14.0]);
    let p = scx_num::vector2d::Point2::new;
    let slab = block([0.0, -20.0, 14.0], [40.0, 60.0, 4.0]);
    // the front bows, its net ending at the foot; heights even, so y is a cubic of the height
    let c = [3.0, 3.5, 3.2, 2.5];
    let boss = lug(vec![
        scx_planar::Segment::cubic(
            p(c[0], 14.0),
            p(c[1], 14.0 + 4.0 / 3.0),
            p(c[2], 14.0 + 8.0 / 3.0),
            p(c[3], 18.0),
        ),
        line([2.5, 18.0], [7.0, 18.0]),
        line([7.0, 18.0], [7.0, 14.0]),
        line([7.0, 14.0], [3.0, 14.0]),
    ]);
    let body = union(&base, &boss);
    let slope = 3.0 * (c[1] - c[0]) / 4.0;
    let inside = move |t: f64, y: f64| 10.0 * (y.min(7.0) - (3.0 - slope * t).max(0.0)).max(0.0);
    for d in [5.0, 9.0] {
        both("bowed end", &body, d, inside);
    }
    // the same kind of front drawn from 6 under the foot
    let c = [1.0, 2.0, 4.0, 3.0];
    let tall = lug(vec![
        scx_planar::Segment::cubic(
            p(c[0], 8.0),
            p(c[1], 8.0 + 10.0 / 3.0),
            p(c[2], 8.0 + 20.0 / 3.0),
            p(c[3], 18.0),
        ),
        line([3.0, 18.0], [7.0, 18.0]),
        line([7.0, 18.0], [7.0, 8.0]),
        line([7.0, 8.0], [1.0, 8.0]),
    ]);
    let body = union(&base, &common(&tall, &slab));
    let at = move |z: f64| {
        let u = (z - 8.0) / 10.0;
        if u < 0.0 {
            return c[0] + 3.0 * (c[1] - c[0]) * u;
        }
        let w = 1.0 - u;
        c[0] * w * w * w + 3.0 * c[1] * u * w * w + 3.0 * c[2] * u * u * w + c[3] * u * u * u
    };
    let inside = move |t: f64, y: f64| 10.0 * (y.min(7.0) - at(14.0 - t).max(0.0)).max(0.0);
    for d in [5.0, 9.0] {
        both("bowed cut", &body, d, inside);
    }
}

#[test]
fn probe_more_fan() {
    use scx_make::loft::{Loft, Section, loft};
    let base = block([0.0; 3], [40.0, 30.0, 14.0]);
    let p = scx_num::vector2d::Point2::new;
    // a closed spline outline about (20, 5) grown by `g` over the boss's 4
    let ring = |k: f64| {
        let q = |x: f64, y: f64| p(20.0 + k * x, 5.0 + k * y);
        vec![
            scx_planar::Segment::cubic(q(3.0, 0.0), q(3.0, 2.5), q(-3.0, 3.5), q(-3.0, 0.0)),
            scx_planar::Segment::cubic(q(-3.0, 0.0), q(-3.0, -3.0), q(3.0, -2.0), q(3.0, 0.0)),
        ]
    };
    for g in [0.6, 1.2] {
        let at = |z: f64| frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let boss = with_cx(|cx| {
            loft(
                &[
                    Section::new(at(14.0), ring(1.0)),
                    Section::new(at(18.0), ring(1.0 + g)),
                ],
                &Loft::new(),
                cx,
            )
            .unwrap()
            .body
        });
        for f in boss.faces() {
            eprintln!("Q fan {g} face {:.60}", format!("{:?}", f.surface()));
        }
        let body = union(&base, &boss);
        let inside = move |t: f64, y: f64| {
            let k = 1.0 - g * t / 4.0;
            if k <= 0.0 {
                return 0.0;
            }
            // Green's theorem over the outline cut at y, by its pieces between crossings
            let top = (y - 5.0) / k;
            let bez = |a: [f64; 4], u: f64| {
                let w = 1.0 - u;
                a[0] * w * w * w
                    + 3.0 * a[1] * u * w * w
                    + 3.0 * a[2] * u * u * w
                    + a[3] * u * u * u
            };
            let n = 1500;
            let mut area = 0.0;
            for (xs, ys) in [
                ([3.0, 3.0, -3.0, -3.0], [0.0, 2.5, 3.5, 0.0]),
                ([-3.0, -3.0, 3.0, 3.0], [0.0, -3.0, -2.0, 0.0]),
            ] {
                for i in 0..n {
                    let (u0, u1) = (f64::from(i) / f64::from(n), f64::from(i + 1) / f64::from(n));
                    let (y0, y1) = (bez(ys, u0).min(top), bez(ys, u1).min(top));
                    area -= 0.5 * (y0 + y1) * (bez(xs, u1) - bez(xs, u0));
                }
            }
            (area * k * k).max(0.0)
        };
        for d in [3.0, 5.0, 6.0] {
            both(&format!("fan {g}"), &body, d, inside);
        }
    }
    // a vase: a spline turned about an upright axis, going on as the cone its end tangent turns
    let f = frame([20.0, 5.0, 14.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let q = |r: f64, z: f64| [r, z];
    let c = [3.0, 3.4, 2.6, 2.0];
    for up in [1.0, -1.0] {
        let boss = revolve_in(
            &f,
            vec![
                line(q(0.0, 0.0), q(c[0], 0.0)),
                scx_planar::Segment::cubic(
                    p(c[0], 0.0),
                    p(c[1], up * 4.0 / 3.0),
                    p(c[2], up * 8.0 / 3.0),
                    p(c[3], up * 4.0),
                ),
                line(q(c[3], up * 4.0), q(0.0, up * 4.0)),
                line(q(0.0, up * 4.0), q(0.0, 0.0)),
            ],
        );
        if !boss.bounding_box().is_some_and(|b| b.max().z > 15.0) {
            continue;
        }
        for f in boss.faces() {
            eprintln!("Q vase face {:.60}", format!("{:?}", f.surface()));
        }
        let body = union(&base, &boss);
        let slope = 3.0 * (c[1] - c[0]) / 4.0;
        let inside = move |t: f64, y: f64| {
            crate::sc::ellipse_within(5.0, [(3.0 - slope * t).max(1e-9); 2], y)
        };
        for d in [5.0, 8.0] {
            both("vase", &body, d, inside);
        }
    }
}

#[test]
fn probe_more_acute() {
    // two walls 0.01 to each side of a line, leaning 2e-7 for each 1 up, over a tall post
    let base = block([-20.0, 0.0, 0.0], [40.0, 30.0, 14.0]);
    let _ = &base;
    let wedge = |z: f64| {
        let tip = -2e-7 * z / 0.01;
        [
            [tip, 0.0],
            [10.0, 0.01 * 10.0 + 2e-7 * z],
            [10.0, -0.01 * 10.0 - 2e-7 * z],
        ]
    };
    eprintln!("Q acute tips {:?} {:?}", wedge(0.0), wedge(40.0));
}

#[test]
fn probe_more_known() {
    let base = block([0.0; 3], [40.0, 30.0, 14.0]);
    let s = 0.5_f64;
    let l = (1.0 + s * s).sqrt();
    let slab = block([0.0, -20.0, 14.0], [40.0, 60.0, 4.0]);
    let a = cylinder(
        [20.0, 7.5 + 4.0 * s, 10.0],
        [0.0, -s / l, 1.0 / l],
        5.0,
        16.0 * l,
    );
    let b = cylinder(
        [20.0, 0.5 - 4.0 * s, 10.0],
        [0.0, s / l, 1.0 / l],
        5.0,
        16.0 * l,
    );
    let body = union(&base, &common(&common(&a, &b), &slab));
    let lens = move |t: f64, y: f64| {
        strips([15.0, 25.0], y, |x| {
            let h = (25.0 - (x - 20.0) * (x - 20.0)).max(0.0).sqrt() * l;
            [7.5 + s * t - h, 0.5 - s * t + h]
        })
    };
    for d in [5.0, 6.0, 7.0] {
        both("lens", &body, d, lens);
    }
}
