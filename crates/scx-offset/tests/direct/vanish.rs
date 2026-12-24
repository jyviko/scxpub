// Written for solidcorex. Apache-2.0.
use super::*;

fn sloped(face: &scx_brep::Face<'_>) -> bool {
    let Surface::Plane(plane) = face.surface() else {
        return false;
    };
    let vertical = plane.frame().z().as_vec().z.abs();
    vertical > 0.1 && vertical < 0.99
}

/// `out`, a move of `lost` alone by `asked`, says one thing: the walls met at `at` after
/// `after`. On the plane asked for the face is used up, short of it the part ends there.
fn says(out: &Done<Moved>, lost: FaceId, at: [f64; 3], after: f64, asked: f64) {
    let near = |x: Option<Mm>, want: f64| (x.unwrap().mm() - want).abs() < 1e-8;
    let said = |w: &Warning| match w.kind {
        WarningKind::FaceUsedUp {
            at: p,
            after: a,
            clear,
            others: 0,
        } if asked - after < 1e-8 => {
            assert_eq!(w.entity, Entity::Face(lost));
            assert!(near(a, after) && near(clear, 0.), "{w:?}");
            p
        }
        WarningKind::EndedShort {
            at: p,
            reached,
            asked: a,
            lost: l,
            what: Ended::Part,
        } if asked - after > 1e-8 => {
            assert_eq!(l, Some(lost));
            assert!(near(reached, after) && near(Some(a), asked), "{w:?}");
            p
        }
        _ => panic!("{w:?}"),
    };
    let places: Vec<_> = out.report.warnings.iter().map(said).collect();
    let [p] = places[..] else {
        panic!("{:?}", out.report.warnings)
    };
    for (got, want) in p.iter().zip(at) {
        assert!((got.mm() - want).abs() < 1e-7, "{p:?} is not {at:?}");
    }
    assert_eq!(out.report.closed, []);
}

#[test]
fn parallel_motion_reaches_the_sharp_edge_and_stops_there() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let lid = top(&b);
    for (second, both) in [(2., false), (4., false), (2., true)] {
        let edges = b
            .face(lid)
            .unwrap()
            .uses()
            .map(scx_brep::Use::edge)
            .filter(|e| {
                let y = e.start().point().y;
                (e.end().point().y - y).abs() < 1e-8 && (both || y < 0.)
            })
            .map(scx_brep::Edge::id)
            .collect();
        let size = if second == 2. {
            scx_blend::Chamfer::Equal(mm(2.))
        } else {
            scx_blend::Chamfer::Distances {
                along: lid,
                first: mm(2.),
                second: mm(second),
            }
        };
        let cut = scx_blend::blend(
            &b,
            &[BlendAsk {
                edges,
                size: Size::Chamfer(size),
                section: Section::Chord,
            }],
            cx,
        )
        .unwrap()
        .done
        .body
        .compact()
        .0;
        let ids: Vec<_> = cut.faces().filter(sloped).map(scx_brep::Face::id).collect();
        assert_eq!(ids.len(), if both { 2 } else { 1 });
        let h = 2. * second / (4. + second * second).sqrt();
        let plan = direct::prepare(&cut, &ids, cx).unwrap();
        if both {
            let movement = Motion::Offset(mm(h));
            let mut short = PlainCx::with_budget(3);
            assert!(matches!(
                plan.apply(movement, &mut short.cx(&d)),
                Err(scx_offset::OffsetError::Exhausted)
            ));
            let mut full = PlainCx::new();
            let out = plan.apply(movement, &mut full.cx(&d)).unwrap();
            assert_eq!(out.report.work, full.charged());
            // Crossing work is divided among the remaining face pairs.
            // Its minimum allowance may exceed the final spend.
            let mut roomy = PlainCx::with_budget(full.charged() * 32);
            let repeated = plan.apply(movement, &mut roomy.cx(&d)).unwrap();
            assert_eq!(out.report.work, repeated.report.work);
            let mut short = PlainCx::with_budget(full.charged() - 1);
            assert!(plan.apply(movement, &mut short.cx(&d)).is_err());
        }
        for factor in [-0.5, 0.5, 1., 1.001, 2., 0.25] {
            let by = Motion::Offset(mm(factor * h));
            let out = plan
                .apply(by, cx)
                .unwrap_or_else(|e| panic!("{second} {both} {factor} {e:?}"));
            let remaining = (1. - factor).max(0.);
            let want = 8000. - 20. * second * (if both { 2. } else { 1. }) * remaining * remaining;
            assert!((valid(&out.body, cx) - want).abs() < 1e-7);
            assert_eq!(
                out.body.faces().len(),
                if factor >= 1. { 6 } else { cut.faces().len() }
            );
            for &id in &ids {
                assert_eq!(out.changes.faces.kept(id).is_empty(), factor >= 1.);
            }
            // each bevel is said once, on the middle of its sharp edge (row PF7500)
            if factor < 1. {
                assert_eq!(out.report.warnings, []);
            } else if let [id] = ids[..] {
                says(&out, id, [0., -10., 10.], h, factor * h);
            } else {
                assert_eq!(out.report.warnings.len(), 2, "{:?}", out.report.warnings);
            }
        }
    }
}

#[test]
fn the_end_of_a_triangular_frustum_can_reach_its_apex() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let p = Point3::new;
    let b = scx_make::polyhedron(
        &[
            p(0., 0., 0.),
            p(10., 0., 0.),
            p(0., 10., 0.),
            p(0., 0., 6.),
            p(4., 0., 6.),
            p(0., 4., 6.),
        ],
        &[
            vec![0, 2, 1],
            vec![3, 4, 5],
            vec![0, 1, 4, 3],
            vec![1, 2, 5, 4],
            vec![2, 0, 3, 5],
        ],
        cx,
    )
    .unwrap()
    .body;
    let lid = b
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z > 5.))
        .unwrap()
        .id();
    for dz in [4., 5.] {
        let target = b
            .face(lid)
            .unwrap()
            .surface()
            .transformed(&Affine::translation(Vec3::Z * dz))
            .unwrap()
            .0;
        for out in [
            direct::move_faces(&b, &[lid], Motion::Offset(mm(dz)), cx).unwrap(),
            direct::replace_faces(&b, &[(lid, target)], cx).unwrap(),
        ] {
            assert_eq!(out.body.faces().len(), 4);
            assert!((valid(&out.body, cx) - 500. / 3.).abs() < 1e-7);
            says(&out, lid, [0., 0., 10.], 4., dz);
        }
    }
}

/// A 6 x 6 boss 5 high on a 20 cube, its top pulled down onto the cube and 2 past it, a pocket: its four
/// sides go at one distance and touch, so one warning, after 5, names the first of them.
#[test]
fn the_sides_of_a_boss_pulled_into_its_stock_are_said_once() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let boss = scx_make::block(&frame(-3., -3., 5.), [mm(6.), mm(6.), mm(10.)], cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&cube(cx), &boss, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let all = |f: &scx_brep::Face<'_>, z: fn(f64) -> bool| f.uses().all(|u| z(u.start().point().z));
    let top = b.faces().find(|f| all(f, |z| z > 14.9)).unwrap().id();
    let sides = b
        .faces()
        .filter(|f| {
            f.id() != top && all(f, |z| z > 9.9) && f.uses().any(|u| u.start().point().z > 14.9)
        })
        .map(scx_brep::Face::id)
        .min()
        .unwrap();
    for (down, want) in [(4., 8036.), (5., 8000.), (7., 7928.)] {
        let out = direct::move_faces(&b, &[top], Motion::Offset(mm(-down)), cx).unwrap();
        assert!((valid(&out.body, cx) - want).abs() < 1e-7, "{down}");
        if down < 5. {
            assert_eq!(out.report.warnings, []);
            continue;
        }
        let [w] = &out.report.warnings[..] else {
            panic!("{down}: {:?}", out.report.warnings)
        };
        let WarningKind::FaceUsedUp {
            at,
            after: Some(after),
            others: 3,
            ..
        } = w.kind
        else {
            panic!("{down}: {w:?}")
        };
        assert_eq!(w.entity, Entity::Face(sides));
        assert!((after.mm() - 5.).abs() < 1e-8 && (at[2].mm() - 10.).abs() < 1e-8);
    }
}

/// Two 10 cubes 10 apart, the top of one pushed 15 down: that cube is gone and the other is the
/// result, with one warning at the middle of what is gone (row PF7500).
#[test]
fn a_piece_pushed_away_whole_is_said() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let [one, two] = [0., 20.].map(|x| {
        scx_make::block(&frame(x, 0., 0.), [mm(10.); 3], cx)
            .unwrap()
            .body
    });
    let b = scx_boolean::boolean(&one, &two, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let top = b
        .faces()
        .find(|f| {
            f.uses().all(|u| {
                let p = u.start().point();
                p.z > 9.9 && p.x < 11.
            })
        })
        .unwrap()
        .id();
    let by = Motion::Offset(mm(-15.));
    let outs = [
        direct::move_faces(&b, &[top], by, cx).unwrap(),
        scx_local::move_faces(&b, &[top], by, cx).unwrap(),
    ];
    for out in outs {
        assert!((valid(&out.body, cx) - 1000.).abs() < 1e-7);
        let [w] = &out.report.warnings[..] else {
            panic!("{:?}", out.report.warnings)
        };
        assert_eq!(w.entity, Entity::Face(top));
        let WarningKind::PieceGone { at, faces: 6 } = w.kind else {
            panic!("{w:?}")
        };
        assert!(at.iter().all(|x| (x.mm() - 5.).abs() < 1e-9), "{at:?}");
    }
}

/// The frustum beside a post 20 high, by a move and by a prepared one: its top asked to 11 ends at
/// 10, and as the post goes on what ends is an arm (row PF7500).
#[test]
fn a_top_beside_a_higher_post_ends_an_arm() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let p = Point3::new;
    let boss = scx_make::polyhedron(
        &[
            p(0., 0., 0.),
            p(10., 0., 0.),
            p(0., 10., 0.),
            p(0., 0., 6.),
            p(4., 0., 6.),
            p(0., 4., 6.),
        ],
        &[
            vec![0, 2, 1],
            vec![3, 4, 5],
            vec![0, 1, 4, 3],
            vec![1, 2, 5, 4],
            vec![2, 0, 3, 5],
        ],
        cx,
    )
    .unwrap()
    .body;
    let mut b = scx_make::block(&frame(-5., -5., -5.), [mm(30.), mm(20.), mm(5.)], cx)
        .unwrap()
        .body;
    let post = scx_make::block(&frame(15., 0., 0.), [mm(5.), mm(5.), mm(20.)], cx)
        .unwrap()
        .body;
    for part in [boss, post] {
        b = scx_boolean::boolean(&b, &part, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body;
    }
    let top = b
        .faces()
        .find(|f| f.uses().all(|u| (u.start().point().z - 6.).abs() < 1e-8))
        .unwrap()
        .id();
    let by = Motion::Offset(mm(5.));
    let outs = [
        direct::move_faces(&b, &[top], by, cx).unwrap(),
        direct::prepare(&b, &[top], cx)
            .unwrap()
            .apply(by, cx)
            .unwrap(),
    ];
    for out in outs {
        assert!((valid(&out.body, cx) - (3500. + 500. / 3.)).abs() < 1e-7);
        let [w] = &out.report.warnings[..] else {
            panic!("{:?}", out.report.warnings)
        };
        let WarningKind::EndedShort {
            at,
            reached: Some(reached),
            asked,
            lost,
            what: Ended::Arm,
        } = w.kind
        else {
            panic!("{w:?}")
        };
        assert_eq!(lost, Some(top));
        assert!((reached.mm() - 4.).abs() < 1e-8 && (asked.mm() - 5.).abs() < 1e-12);
        for (got, want) in at.iter().zip([0., 0., 10.]) {
            assert!((got.mm() - want).abs() < 1e-7, "{at:?}");
        }
    }
}

/// The same frustum upside down as a pocket in a block, its walls meeting 10 deep: the floor, 6
/// deep, pushed 5 deeper ends 1 short, and what ends is the opening (row PF7500).
#[test]
fn a_pocket_floor_pushed_past_its_point_ends_the_opening() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let p = Point3::new;
    let tool = scx_make::polyhedron(
        &[
            p(0., 0., 0.),
            p(10., 0., 0.),
            p(0., 10., 0.),
            p(0., 0., -6.),
            p(4., 0., -6.),
            p(0., 4., -6.),
        ],
        &[
            vec![0, 1, 2],
            vec![3, 5, 4],
            vec![0, 3, 4, 1],
            vec![1, 4, 5, 2],
            vec![2, 5, 3, 0],
        ],
        cx,
    )
    .unwrap()
    .body;
    let block = scx_make::block(&frame(-5., -5., -20.), [mm(20.); 3], cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&block, &tool, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let floor = b
        .faces()
        .find(|f| f.uses().all(|u| (u.start().point().z + 6.).abs() < 1e-8))
        .unwrap()
        .id();
    let out = direct::move_faces(&b, &[floor], Motion::Offset(mm(-5.)), cx).unwrap();
    assert!((valid(&out.body, cx) - (8000. - 500. / 3.)).abs() < 1e-7);
    let [w] = &out.report.warnings[..] else {
        panic!("{:?}", out.report.warnings)
    };
    let WarningKind::EndedShort {
        at,
        reached: Some(reached),
        asked,
        lost,
        what: Ended::Opening,
    } = w.kind
    else {
        panic!("{w:?}")
    };
    assert_eq!(lost, Some(floor));
    assert!((reached.mm() - 4.).abs() < 1e-8 && (asked.mm() - 5.).abs() < 1e-12);
    for (got, want) in at.iter().zip([0., 0., -10.]) {
        assert!((got.mm() - want).abs() < 1e-7, "{at:?}");
    }
}

/// A slab with a post in its side, before and after a chamfer that ends on the post.
fn beside_a_post(cx: &mut Cx<'_>) -> (Brep, Brep, FaceId) {
    let slab = scx_make::block(&frame(-10., -11., -9.), [mm(20.), mm(22.), mm(18.)], cx)
        .unwrap()
        .body;
    let post = scx_make::cylinder(&frame(-11., 3., -1.5), mm(7.), mm(13.), cx)
        .unwrap()
        .body;
    let stock = scx_boolean::boolean(&slab, &post, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let edge = stock
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                (p.x + 10.).abs() < 1e-8 && (p.z - 9.).abs() < 1e-8 && p.y > 9.
            })
        })
        .unwrap()
        .id();
    let b = scx_blend::blend(
        &stock,
        &[BlendAsk {
            edges: vec![edge],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body
    .compact()
    .0;
    let id = b.faces().find(sloped).unwrap().id();
    (stock, b, id)
}

#[test]
fn the_rail_can_end_on_a_cylinder() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let (stock, b, id) = beside_a_post(cx);
    for delta in [0.5, std::f64::consts::FRAC_1_SQRT_2, 0.9] {
        for route in 0..3 {
            let out = advance(&b, id, delta, route, cx);
            let volume = valid(&out.body, cx);
            if delta < 0.7 {
                assert!(volume < valid(&stock, cx));
            } else {
                assert_eq!(out.body.faces().len(), stock.faces().len());
                assert!((volume - valid(&stock, cx)).abs() < 1e-7);
            }
        }
    }
}

#[test]
fn polygonal_caps_converge_without_a_diagonal() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    for sides in [4usize, 5, 6, 9, 16] {
        let n = f64::from(u32::try_from(sides).unwrap());
        let tau = std::f64::consts::TAU;
        let mut pts = vec![];
        for z in [0., 6.] {
            for i in 0..sides {
                let t = tau * f64::from(u32::try_from(i).unwrap()) / n;
                let w = 10. - z;
                pts.push(Point3::new(
                    0.25 * z + w * scx_num::fmath::cos(t),
                    w * scx_num::fmath::sin(t),
                    z,
                ));
            }
        }
        let mut rings: Vec<Vec<_>> = vec![(0..sides).rev().collect(), (sides..2 * sides).collect()];
        for i in 0..sides {
            let j = (i + 1) % sides;
            rings.push(vec![i, j, j + sides, i + sides]);
        }
        let b = scx_make::polyhedron(&pts, &rings, cx).unwrap().body;
        let lid = b
            .faces()
            .find(|f| f.uses().all(|u| u.start().point().z > 5.))
            .unwrap()
            .id();
        let area = 50. * n * scx_num::fmath::sin(tau / n);
        for dz in [3., 4., 5.] {
            let out = direct::move_faces(&b, &[lid], Motion::Offset(mm(dz)), cx)
                .unwrap_or_else(|e| panic!("{sides} {dz} {e:?}"));
            let h = (4. - dz).max(0.);
            let want = area * (10. - h * h * h / 100.) / 3.;
            assert_eq!(out.body.faces().len(), sides + 1 + usize::from(h > 0.));
            assert!((valid(&out.body, cx) - want).abs() < 1e-7);
        }
    }
}

#[test]
fn the_rail_can_run_along_a_cylinder() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let slab = scx_make::block(&frame(-11., -11.5, -9.5), [mm(22.), mm(23.), mm(19.)], cx)
        .unwrap()
        .body;
    let post = scx_make::cylinder(&frame(-1., 1., -8.1), mm(11.), mm(17.), cx)
        .unwrap()
        .body;
    let stock = scx_boolean::boolean(&slab, &post, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let volume = valid(&stock, cx);
    for sign in [-1., 1.] {
        let edge = stock
            .edges()
            .find(|e| {
                [e.start(), e.end()].iter().all(|v| {
                    let p = v.point();
                    (p.y - 11.5).abs() < 1e-8 && sign * (p.x + 1.) > 0.
                })
            })
            .unwrap();
        let corner = edge.start().point();
        let b = scx_blend::blend(
            &stock,
            &[BlendAsk {
                edges: vec![edge.id()],
                size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
                section: Section::Chord,
            }],
            cx,
        )
        .unwrap()
        .done
        .body
        .compact()
        .0;
        let (id, distance) = b
            .faces()
            .find_map(|f| {
                let Surface::Plane(p) = f.surface() else {
                    return None;
                };
                let n = p.frame().z().as_vec();
                (n.x.abs() > 0.1 && n.y.abs() > 0.1)
                    .then(|| (f.id(), (corner - p.frame().origin()).dot(n).abs()))
            })
            .unwrap();
        // A reflection flips both the face side and cylinder sense.
        // The physical radial normal must still point out of the stock.
        let mut draft = b.edit();
        draft
            .transform(&Affine::reflection(Point3::ORIGIN, Vec3::Z).unwrap(), &d)
            .unwrap();
        let reflected = draft.finish(&d).unwrap().0;
        for b in [&b, &reflected] {
            let plan = direct::prepare(b, &[id], cx).unwrap();
            for route in 0..3 {
                for factor in [-1., 0.5, 1., 1.001, 5.] {
                    let out = if route == 1 {
                        plan.apply(Motion::Offset(mm(factor * distance)), cx)
                            .unwrap_or_else(|e| panic!("{sign} {factor} {e:?}"))
                    } else {
                        advance(b, id, factor * distance, route, cx)
                    };
                    let v = valid(&out.body, cx);
                    if factor < 1. {
                        assert!(v < volume - 1e-4);
                        assert_eq!(out.body.faces().len(), b.faces().len());
                    } else {
                        assert!((v - volume).abs() < 1e-7);
                        assert_eq!(out.body.faces().len(), stock.faces().len());
                        assert!(
                            out.body
                                .edges()
                                .any(|e| [e.start(), e.end()].iter().all(|v| {
                                    let p = v.point();
                                    (p.x - corner.x).abs() < 1e-8 && (p.y - corner.y).abs() < 1e-8
                                }))
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn the_end_of_a_bevel_can_retract_into_a_notch() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    for angle in [0_f64, 0.06] {
        let (s, c) = scx_num::fmath::sin_cos(angle);
        let x = Vec3::new(c, 0., s);
        let z = Vec3::new(-s, 0., c);
        let base = Point3::new(9., 2., 0.) - x * 6.5 - z * 12.;
        let cutter = Frame::new(base, z, x).unwrap();
        let tool = scx_make::block(&cutter, [mm(13.), mm(12.), mm(24.)], cx)
            .unwrap()
            .body;
        let stock = scx_boolean::boolean(&b, &tool, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let v = valid(&stock, cx);
        let edge = stock
            .edges()
            .find(|e| {
                [e.start(), e.end()].iter().all(|v| {
                    let p = v.point();
                    (p.z + 10.).abs() < 1e-8 && p.y > 1.99 && p.x > 1. && p.x < 4.
                })
            })
            .unwrap();
        let cut = scx_blend::blend(
            &stock,
            &[BlendAsk {
                edges: vec![edge.id()],
                size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
                section: Section::Chord,
            }],
            cx,
        )
        .unwrap()
        .done
        .body
        .compact()
        .0;
        let id = cut.faces().find(sloped).unwrap().id();
        for by in [0.5, 0.9] {
            let out = direct::move_faces(&cut, &[id], Motion::Offset(mm(by)), cx).unwrap();
            let got = valid(&out.body, cx);
            if by < 0.7 {
                assert!(got < v - 1e-3);
            } else {
                assert!((got - v).abs() < 1e-7);
                assert_eq!(out.body.faces().len(), stock.faces().len());
            }
        }
    }
}

#[test]
fn closing_a_bevel_preserves_an_oblique_sphere_trim() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = scx_make::block(&frame(-11., -12., -10.25), [mm(22.), mm(24.), mm(20.5)], cx)
        .unwrap()
        .body;
    let (s, c) = scx_num::fmath::sin_cos(0.04);
    let frame = Frame::new(
        Point3::new(6., 5., 8.),
        Vec3::new(-s, 0., c),
        Vec3::new(c, 0., s),
    )
    .unwrap();
    let ball = scx_make::sphere(&frame, mm(7.), cx).unwrap().body;
    let stock = scx_boolean::boolean(&b, &ball, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let volume = valid(&stock, cx);
    let edge = stock
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                (p.z - 10.25).abs() < 1e-8 && (p.x + 11.).abs() < 1e-8
            })
        })
        .unwrap();
    let cut = scx_blend::blend(
        &stock,
        &[BlendAsk {
            edges: vec![edge.id()],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body
    .compact()
    .0;
    let id = cut.faces().find(sloped).unwrap().id();
    let mut low = PlainCx::with_budget(10);
    assert!(matches!(
        direct::move_faces(&cut, &[id], Motion::Offset(mm(0.9)), &mut low.cx(&d)),
        Err(scx_offset::OffsetError::Exhausted)
    ));

    let out = direct::move_faces(&cut, &[id], Motion::Offset(mm(0.9)), cx).unwrap();
    assert!((valid(&out.body, cx) - volume).abs() < 1e-6);
    assert_eq!(out.body.faces().len(), stock.faces().len());
}

#[test]
fn a_bevel_ending_on_a_sphere_keeps_the_other_planar_component() {
    check_sphere_end(6.);
}

#[test]
fn the_reach_can_lie_in_the_concavity_of_another_planar_component() {
    // At the sharp edge the ball cuts a chord of length 2h. As the
    // chord shrinks, the bounding boxes on the top plane overlap.
    for h in [0.6, 0.3, 0.01] {
        check_sphere_end(11.5 - (49_f64 - 1.75 * 1.75 - h * h).sqrt());
    }
}

/// The block with a ball cut out of its side, whole and with its top edge past the ball
/// chamfered by 1 mm.
fn sphere_end(center_x: f64, cx: &mut Cx<'_>) -> (Brep, Brep) {
    let b = scx_make::block(
        &frame(-11.5, -11.125, -9.75),
        [mm(23.), mm(22.25), mm(19.5)],
        cx,
    )
    .unwrap()
    .body;
    let ball = scx_make::sphere(&frame(center_x, 5., 8.), mm(7.), cx)
        .unwrap()
        .body;
    let stock = scx_boolean::boolean(&b, &ball, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let edge = stock
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                (p.z - 9.75).abs() < 1e-8 && (p.x - 11.5).abs() < 1e-8 && p.y > 5.
            })
        })
        .unwrap();
    let cut = scx_blend::blend(
        &stock,
        &[BlendAsk {
            edges: vec![edge.id()],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body
    .compact()
    .0;
    (stock, cut)
}

/// The deleted bevel's reach stands in the concavity of the ball's other planar neighbour, so
/// the last clearance test is the scan of that trim. Whatever unit of work the limit falls
/// on, the edit is exhausted: never refused as geometry, never a different body.
#[test]
fn a_limit_inside_the_concave_trim_scan_is_exhaustion() {
    let d = Document::default();
    let h = 0.3_f64;
    let (stock, cut) = sphere_end(
        11.5 - (49. - 1.75 * 1.75 - h * h).sqrt(),
        &mut PlainCx::new().cx(&d),
    );
    let id = cut.faces().find(sloped).unwrap().id();
    let run =
        |pc: &mut PlainCx| direct::move_faces(&cut, &[id], Motion::Offset(mm(0.9)), &mut pc.cx(&d));
    let mut full = PlainCx::new();
    let out = run(&mut full).unwrap();
    assert_eq!(out.body.faces().len(), stock.faces().len());
    let total = full.charged();
    for limit in 0..total {
        let out = run(&mut PlainCx::with_budget(limit));
        // A limit in the last crossing check names the pair of faces it left open.
        assert_eq!(
            out.as_ref().err().map(scx_offset::OffsetError::kind),
            Some(scx_num::error::ErrorKind::Exhausted),
            "limit {limit} of {total}: {:?}",
            out.err()
        );
    }
}

fn check_sphere_end(center_x: f64) {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let (stock, cut) = sphere_end(center_x, cx);
    let volume = valid(&stock, cx);
    let id = cut.faces().find(sloped).unwrap().id();
    // Just before contact a curved end can move much farther than
    // the straight end. A bevel may remain, or the edit can decline,
    // but no result may fold two rails onto a single vertex.
    let at = std::f64::consts::FRAC_1_SQRT_2;
    let zone = d.resolution().zone().mm();
    for left in [10. * zone, zone, zone / 10.] {
        let out = direct::move_faces(&cut, &[id], Motion::Offset(mm(at - left)), cx);
        if left > zone {
            assert!(out.is_ok(), "{:?}", out.as_ref().err());
        }
        if let Ok(out) = out {
            valid(&out.body, cx);
            assert_eq!(out.body.faces().len(), cut.faces().len());
        }
    }
    for by in [0.5, std::f64::consts::FRAC_1_SQRT_2, 0.9] {
        let out = direct::move_faces(&cut, &[id], Motion::Offset(mm(by)), cx).unwrap();
        let v = valid(&out.body, cx);
        if by < 0.7 {
            assert!(v < volume - 1e-3);
            assert_eq!(out.body.faces().len(), cut.faces().len());
        } else {
            assert!((v - volume).abs() < 1e-6);
            assert_eq!(out.body.faces().len(), stock.faces().len());
            assert_eq!(out.body.faces().filter(|f|matches!(f.surface(),Surface::Plane(p) if p.frame().z().as_vec().z.abs()>0.999 && (p.frame().origin().z-9.75).abs()<1e-8)).count(),2);
        }
    }
}

#[test]
fn a_five_sided_cap_must_not_lose_a_finite_ridge() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for shear in [0., 12.] {
        for d in [0., 11e-6, 13e-6, 15e-6, 19e-6, 21e-6, 30e-6] {
            let mut pts = Vec::new();
            for z in [0., 3.] {
                let w = 5. - z;
                for (x, y) in [(-w, -w), (d + w, -w), (d + 2. * w, 0.), (d + w, w), (-w, w)] {
                    pts.push(Point3::new(x + shear * z, y, z));
                }
            }
            for start in 0..5 {
                let mut rings = vec![
                    vec![4, 3, 2, 1, 0],
                    (0..5).map(|i| 5 + (i + start) % 5).collect(),
                ];
                for i in 0..5 {
                    let j = (i + 1) % 5;
                    rings.push(vec![i, j, j + 5, i + 5]);
                }
                let b = scx_make::polyhedron(&pts, &rings, cx).unwrap().body;
                valid(&b, cx);
                let id = b
                    .faces()
                    .find(|f| f.uses().all(|u| u.start().point().z > 2.))
                    .unwrap()
                    .id();
                for out in [
                    scx_local::delete_faces(&b, &[id], cx).ok().map(|m| m.body),
                    direct::move_faces(&b, &[id], Motion::Offset(mm(2.)), cx)
                        .ok()
                        .map(|m| m.body),
                ] {
                    let Some(out) = out else {
                        assert!(d > 0., "apex refused, shear {shear}, start {start}");
                        continue;
                    };
                    valid(&out, cx);
                    let mut ends = out
                        .vertices()
                        .filter(|v| v.point().z > 4.)
                        .collect::<Vec<_>>();
                    ends.sort_by(|a, b| a.point().x.total_cmp(&b.point().x));
                    assert_eq!(
                        ends.len(),
                        if d == 0. { 1 } else { 2 },
                        "shear {shear}, d {d}, start {start}"
                    );
                    for (v, x) in ends.iter().zip([0., d]) {
                        assert!(v.point().distance(Point3::new(5. * shear + x, 0., 5.)) < 1e-8);
                    }
                    if let [a, b] = ends.as_slice() {
                        assert!(
                            a.edges()
                                .any(|e| e.ends().contains(&b.id()) && e.fins().len() == 2)
                        );
                    }
                }
            }
        }
    }
}

// Shift the first corner as well as turning the ridge through 90 degrees.
fn two_rings(cx: &mut Cx<'_>, slope: f64, shear: f64, e: f64, start: usize) -> (Brep, FaceId) {
    let mut pts = Vec::new();
    for z in [0., 3.] {
        for (x, y) in [(-1., -1.), (1., -1.), (1., 1.), (-1., 1.)] {
            pts.push(Point3::new(
                shear * z + slope * x * (5. - z),
                slope * y * (5. - (1. + e * 0.5) * z),
                z,
            ));
        }
    }
    let mut rings = vec![
        vec![3, 2, 1, 0],
        (0..4).map(|i| 4 + (i + start) % 4).collect(),
    ];
    for i in 0..4 {
        let j = (i + 1) % 4;
        rings.push(vec![i, j, j + 4, i + 4]);
    }
    let b = scx_make::polyhedron(&pts, &rings, cx).unwrap().body;
    let lid = b
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z > 2.))
        .unwrap()
        .id();
    (b, lid)
}

fn advance(b: &Brep, id: FaceId, d: f64, route: u8, cx: &mut Cx<'_>) -> Done<Moved> {
    let by = Motion::Offset(mm(d));
    match route {
        0 => direct::move_faces(b, &[id], by, cx).unwrap(),
        1 => direct::prepare(b, &[id], cx)
            .unwrap()
            .apply(by, cx)
            .unwrap(),
        _ => {
            let face = b.face(id).unwrap();
            let Surface::Plane(plane) = face.surface() else {
                panic!()
            };
            let n = plane.frame().z().as_vec()
                * if face.shell(scx_brep::FaceSide::Front).region().is_solid() {
                    -1.
                } else {
                    1.
                };
            let (target, _) = b
                .face(id)
                .unwrap()
                .surface()
                .transformed(&Affine::translation(n * d))
                .unwrap();
            direct::replace_faces(b, &[(id, target)], cx).unwrap()
        }
    }
}

#[test]
fn normal_travel_does_not_bound_a_fast_spoke() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, id) = two_rings(cx, 12., 24., 0., 0);
    for route in 0..3 {
        for d in [1.999_990_1, 2., 2.1] {
            let out = advance(&b, id, d, route, cx);
            let max_x = out
                .body
                .vertices()
                .map(|v| v.point().x)
                .fold(f64::NEG_INFINITY, f64::max);
            assert!(
                (max_x - (120. - 12. * (2. - d).max(0.))).abs() < 1e-8,
                "{route} {d} {max_x}"
            );
            assert_eq!(out.body.vertices().len(), if d < 2. { 8 } else { 5 });
            valid(&out.body, cx);
        }
    }
}

#[test]
fn the_first_pair_of_spokes_sets_the_finite_ridge() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for e in [2e-6, 3e-6, 4e-6, 5e-6, -2e-6, -3e-6, -4e-6, -5e-6] {
        for start in 0..4 {
            let (b, id) = two_rings(cx, 1., 0., e, start);
            let z = 5. / (1. + e.max(0.) * 0.5);
            let half = if e > 0. { 5. - z } else { -2.5 * e };
            let axis = if e > 0. { Vec3::X } else { Vec3::Y };
            let centre = Point3::new(0., 0., z);
            let deleted = scx_local::delete_faces(&b, &[id], cx).unwrap().body;
            for out in [deleted, advance(&b, id, 2., 0, cx).body] {
                valid(&out, cx);
                let mut ends = out
                    .vertices()
                    .filter(|v| v.point().z > 4.)
                    .collect::<Vec<_>>();
                ends.sort_by(|a, b| {
                    (a.point() - centre)
                        .dot(axis)
                        .total_cmp(&(b.point() - centre).dot(axis))
                });
                if 2. * half <= b.resolution().zone().mm() {
                    assert_eq!(ends.len(), 1);
                    continue;
                }
                let [a, b] = ends.as_slice() else {
                    panic!("e={e} start={start}, got {} ends", ends.len())
                };
                assert!(
                    a.point().distance(centre - axis * half) < 1e-9,
                    "{e} {start} {:?}",
                    a.point()
                );
                assert!(b.point().distance(centre + axis * half) < 1e-9);
                assert!(
                    a.edges()
                        .any(|edge| edge.fins().len() == 2 && edge.ends().contains(&b.id()))
                );
            }
        }
    }
}

#[test]
fn a_sampled_heal_records_the_gate_on_every_route() {
    use scx_brep::op::{NoTrace, Settings, WarningKind};
    use scx_num::cert::{Owed, Proofs};
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let (stock, id) = two_rings(&mut pc.cx(&doc), 1., 0., 0., 0);
    let bottom = stock
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z < 1.))
        .unwrap();
    let n = bottom
        .surface()
        .to_nurbs(&bottom.uv_box().unwrap())
        .unwrap();
    let mut draft = stock.edit();
    draft.face_mut(bottom.id()).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(n));
    draft
        .write_pcurves_fitting(
            bottom.id(),
            &doc,
            Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let b = draft.finish(&doc).unwrap().0;
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        for route in 0..3 {
            let mut scratch = Scratch::new();
            let stop = Stop::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let out = advance(&b, id, 2., route, &mut cx);
            assert_eq!(
                out.report.work,
                cx.scratch.charged(),
                "route {route}, {proofs:?}"
            );
            let owed = Owed::GateLiftSampled;
            let sample = proofs == Proofs::Sample;
            assert_eq!(
                scx_brep::op::decided(&out.body)
                    .iter()
                    .any(|&(_, o)| o == owed),
                sample
            );
            assert_eq!(
                out.report
                    .warnings
                    .iter()
                    .any(|w| matches!(w.kind, WarningKind::Decided { owed: o } if o == owed)),
                sample
            );
        }
    }
}

/// The plane through `at` with normal `n` turned by `2^-47` towards the unit vector `side`,
/// written through an origin `out` along `side`: the same plane for every `out`.
fn leaning(at: Point3, n: Vec3, side: Vec3, out: f64) -> Surface {
    let lean = scx_num::fmath::powi(2., -47);
    let o = at + side * out - n * (lean * out);
    let to = Frame::new(o, n + side * lean, side.cross(n)).unwrap();
    Surface::Plane(scx_surface::Plane::new(to))
}

/// A frustum whose sides meet at height 10, its lid at 6. The travel is read over the lid,
/// so a plane that stops 6e-5 short of the tip leaves the lid wherever its origin is.
#[test]
fn a_replaced_end_closes_the_same_through_any_origin() {
    let two = |n: i32| scx_num::fmath::powi(2., n);
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let p = Point3::new;
    let b = scx_make::polyhedron(
        &[
            p(0., 0., 0.),
            p(10., 0., 0.),
            p(0., 10., 0.),
            p(0., 0., 6.),
            p(4., 0., 6.),
            p(0., 4., 6.),
        ],
        &[
            vec![0, 2, 1],
            vec![3, 4, 5],
            vec![0, 1, 4, 3],
            vec![1, 2, 5, 4],
            vec![2, 0, 3, 5],
        ],
        cx,
    )
    .unwrap()
    .body;
    let lid = b
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z > 5.))
        .unwrap()
        .id();
    for (short, faces) in [(two(-14), 5), (0., 4), (-0.25, 4)] {
        for out in [0., two(33), -two(33)] {
            let asked = leaning(p(0., 0., 10. - short), Vec3::Z, Vec3::X, out);
            let made = direct::replace_faces(&b, &[(lid, asked)], cx).unwrap();
            assert_eq!(made.body.faces().len(), faces, "{short:e} from {out:e}");
            assert!((valid(&made.body, cx) - 500. / 3.).abs() < 1e-7);
        }
    }
}

/// A chamfer ending on a cylinder, replaced by a plane that stops 2e-6 short of the edge it
/// was cut from, reaches it at its far end (`y = 11`) and so is past the rest, or passes it.
/// Only the first may not close.
#[test]
fn a_replaced_bevel_reaches_its_edge_the_same_through_any_origin() {
    let two = |n: i32| scx_num::fmath::powi(2., n);
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let (stock, b, id) = beside_a_post(cx);
    let n = Vec3::new(-1., 0., 1.) * core::f64::consts::FRAC_1_SQRT_2;
    let whole = valid(&stock, cx);
    for (short, closes) in [(two(-19), false), (0., true), (-two(-19), true)] {
        for out in [0., two(28), -two(28)] {
            let at = Point3::new(-10., 11., 9.) - n * short;
            let made = direct::replace_faces(&b, &[(id, leaning(at, n, Vec3::Y, out))], cx);
            let closed = made.as_ref().is_ok_and(|m| m.body.face(id).is_none());
            assert_eq!(closed, closes, "{short:e} from {out:e}: {:?}", made.err());
            if let (true, Ok(made)) = (closes, made) {
                assert_eq!(made.body.faces().len(), stock.faces().len());
                assert!((valid(&made.body, cx) - whole).abs() < 1e-7);
            }
        }
    }
}

/// A bar over 900 long with a round end, its sharp edge along `x = -100, z = 50`, and a bevel on it
/// 128 wide and `h` high at `y = 0`, higher by `lean` for each unit of `y`.
fn shallow(bevel: Option<[f64; 2]>, cx: &mut Cx<'_>) -> Brep {
    let points: Vec<_> = [0., 1100.]
        .into_iter()
        .flat_map(|y| {
            let mut side = vec![[-100., 0.], [100., 0.], [100., 50.]];
            match bevel {
                Some([h, lean]) => {
                    side.extend([
                        [28. + 128. * y * lean / h, 50.],
                        [-100., 50. - h - y * lean],
                    ]);
                }
                None => side.push([-100., 50.]),
            }
            side.into_iter().map(move |[x, z]| Point3::new(x, y, z))
        })
        .collect();
    let k = points.len() / 2;
    let mut faces = vec![(0..k).collect::<Vec<_>>(), (k..2 * k).rev().collect()];
    faces.extend((0..k).map(|i| {
        let j = (i + 1) % k;
        vec![j, i, i + k, j + k]
    }));
    let bar = scx_make::polyhedron(&points, &faces, cx).unwrap().body;
    let bit = scx_make::cylinder(&frame(0., 1324., -10.), mm(400.), mm(70.), cx)
        .unwrap()
        .body;
    scx_boolean::boolean(&bar, &bit, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

/// The plane asked for reaches the sharp edge at one end, `y = 0`. The bevel, 2^-15 high, or the
/// plane leans by 2^-47. Leaning back the plane stops 7e-12 short at the other end, which is 3e-5
/// along the wide rail: the bevel is still there. Leaning on, it is past the edge everywhere.
#[test]
fn a_shallow_bevel_reached_at_one_end_only_stays() {
    let two = |n: i32| scx_num::fmath::powi(2., n);
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let sharp = shallow(None, cx);
    let whole = valid(&sharp, cx);
    let (h, l) = (two(-15), two(-47));
    // The bevel's lean, the plane's own beside it, and whether all of the edge is reached.
    for (lean, turn, closes) in [
        (0., Some(Vec3::Y), false),
        (0., Some(-Vec3::Y), true),
        (l, None, false),
        (-l, None, true),
    ] {
        let b = shallow(Some([h, lean]), cx);
        let bevel = b
            .faces()
            .find(|f| {
                let Surface::Plane(p) = f.surface() else {
                    return false;
                };
                let z = p.frame().z().as_vec();
                z.x != 0. && z.z.abs() > 0.5
            })
            .unwrap();
        let Surface::Plane(plane) = bevel.surface() else {
            unreachable!()
        };
        let n = plane.frame().z().as_vec();
        let n = if n.z < 0. { -n } else { n };
        let at = Point3::new(-100., 0., 50.);
        let asked = match turn {
            Some(side) => leaning(at, n, side, 0.),
            None => Surface::Plane(scx_surface::Plane::new(Frame::new(at, n, Vec3::Y).unwrap())),
        };
        let mut all = vec![direct::replace_faces(&b, &[(bevel.id(), asked)], cx)];
        if turn.is_none() && !closes {
            let by = Motion::Offset(mm(h * n.z));
            all.push(direct::move_faces(&b, &[bevel.id()], by, cx));
        }
        for made in all {
            let closed = made
                .as_ref()
                .is_ok_and(|m| m.body.face(bevel.id()).is_none());
            assert_eq!(closed, closes, "{lean:e} {turn:?}: {:?}", made.err());
            if let (true, Ok(made)) = (closes, made) {
                assert_eq!(made.body.faces().len(), sharp.faces().len());
                assert!((valid(&made.body, cx) - whole).abs() < 1e-5);
            }
        }
    }
}

/// The shallow bar turned by 45 degrees about the y axis, its wall on `x = z` and its top on
/// `x + z = 19 * 2^-20`, 860 wide where the bevel through the origin has not cut it yet. The top
/// is written through a point `out` from its edge; the whole stands `far` from the origin.
fn turned_bar(bevelled: bool, out: f64, far: f64, cx: &mut Cx<'_>) -> Brep {
    let t = 19. * scx_num::fmath::powi(2., -20);
    let k = scx_num::fmath::powi(2., -26);
    let c = core::f64::consts::FRAC_1_SQRT_2;
    let top = t * c;
    let at = |u: f64, v: f64, y: f64| Point3::new(far + (u + v) * c, y, far + (v - u) * c);
    let mut side = vec![[0., -50.], [900., -50.], [900., top]];
    if bevelled {
        side.extend([[top / k, top], [0., 0.]]);
    } else {
        side.push([0., top]);
    }
    let n = side.len();
    let points: Vec<_> = [0., 1500.]
        .into_iter()
        .flat_map(|y| side.iter().map(move |&[u, v]| at(u, v, y)))
        .collect();
    let mut faces = vec![(0..n).collect::<Vec<_>>(), (n..2 * n).rev().collect()];
    faces.extend((0..n).map(|i| {
        let j = (i + 1) % n;
        vec![j, i, i + n, j + n]
    }));
    let bar = scx_make::polyhedron(&points, &faces, cx).unwrap().body;
    // The supports as they are meant, not as the rounded corners give them.
    let mut d = bar.edit();
    for f in bar.faces() {
        let Surface::Plane(plane) = f.surface() else {
            unreachable!()
        };
        let z = plane.frame().z().as_vec();
        let on = |p: Point3| {
            f.uses()
                .all(|u| (u.start().point() - p).dot(z).abs() < 1e-9)
        };
        let (o, m) = if z.y.abs() > 0.5 {
            continue;
        } else if on(at(0., 0., 0.)) && on(at(0., -50., 0.)) {
            (Point3::new(far, 0., far), Vec3::new(1., 0., -1.))
        } else if on(at(0., top, 0.)) && on(at(900., top, 0.)) {
            let o = Point3::new(far + (t / 2. + out), 0., far + (t / 2. - out));
            (o, Vec3::new(1., 0., 1.))
        } else if on(at(0., 0., 0.)) {
            (Point3::new(far, 0., far), Vec3::new(1. - k, 0., 1. + k))
        } else {
            continue;
        };
        let m = if m.dot(z) < 0. { -m } else { m };
        d.face_mut(f.id()).unwrap().surface =
            Surface::Plane(scx_surface::Plane::new(Frame::new(o, m, Vec3::Y).unwrap()));
    }
    for f in bar.faces() {
        d.write_pcurves(f.id(), cx.doc).unwrap();
    }
    let bar = d.finish(cx.doc).unwrap().0;
    let base = at(450., -60., 2000.);
    let bit = Frame::new(base, Vec3::new(1., 0., 1.), Vec3::Y).unwrap();
    let bit = scx_make::cylinder(&bit, mm(1000.), mm(80.), cx)
        .unwrap()
        .body;
    scx_boolean::boolean(&bar, &bit, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

/// A bevel moved to within `2^-41` of its sharp edge, which leaves `2^-15` of it along the top.
/// The top written through a point 16384 out gives the edge's height only to 7e-13, by plain
/// rounding on the far side of the stop. The bevel stays however the top is written. A move to
/// the edge, or `2^-28` past it, closes it.
#[test]
fn a_shallow_bevel_stays_however_the_stationary_top_is_written() {
    let two = |n: i32| scx_num::fmath::powi(2., n);
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let t = 19. * two(-20);
    for far in [0., 4096.] {
        let sharp = turned_bar(false, 0., far, cx);
        let whole = valid(&sharp, cx);
        for out in [0., 16384. - t / 2.] {
            let b = turned_bar(true, out, far, cx);
            let bevel = b
                .faces()
                .find(|f| {
                    let Surface::Plane(p) = f.surface() else {
                        return false;
                    };
                    let z = p.frame().z().as_vec();
                    (z.x - z.z).abs() > 1e-9 && (z.x + z.z).abs() > 1.
                })
                .unwrap();
            let Surface::Plane(plane) = bevel.surface() else {
                unreachable!()
            };
            let n = plane.frame().z().as_vec();
            let n = if n.z < 0. { -n } else { n };
            for (past, closes) in [(-two(-41), false), (0., true), (two(-28), true)] {
                let by = (n.x + n.z) * t / 2. + past;
                let to = bevel
                    .surface()
                    .transformed(&Affine::translation(n * by))
                    .unwrap()
                    .0;
                let by = Motion::Offset(mm(by));
                let mut all = vec![direct::move_faces(&b, &[bevel.id()], by, cx)];
                if far == 0. {
                    // Far out the stop is less than the asked plane's origin can hold.
                    all.push(direct::replace_faces(&b, &[(bevel.id(), to)], cx));
                }
                for made in all {
                    let closed = made
                        .as_ref()
                        .is_ok_and(|m| m.body.face(bevel.id()).is_none());
                    assert_eq!(
                        closed,
                        closes,
                        "{past:e}, {out} out, {far}: {:?}",
                        made.err()
                    );
                    if let (true, Ok(made)) = (closes, made) {
                        assert_eq!(made.body.faces().len(), sharp.faces().len());
                        assert!((valid(&made.body, cx) - whole).abs() < 1e-4);
                    }
                }
            }
        }
    }
}
