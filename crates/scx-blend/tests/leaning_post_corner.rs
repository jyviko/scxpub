// Written for solidcorex. Apache-2.0.
//! Row `PF8440`: the corner where a block's straight round meets the round about a post that
//! leans.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Edge};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn vol(b: &Brep) -> f64 {
    let mut budget = Budget::unlimited();
    let rel = RelAccuracy::new(1e-10).unwrap();
    volume(b, rel, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// A block 20 by 30 by 10 with a post of radius 7 up the middle of its side `x = 0`, leaning
/// `lean` along that side, its seam `seam` round from x.
fn sharp(lean: f64, seam: f64, cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::new(0., -15., 0.), Vec3::Z, Vec3::X).unwrap();
    let block = scx_make::block(&at, [mm(20.), mm(30.), mm(10.)], cx)
        .unwrap()
        .body;
    let way = Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.);
    let foot = Point3::new(0., -7. * lean, 3.);
    let axis = Frame::new(foot, Vec3::new(0., lean, 1.), way).unwrap();
    let post = scx_make::cylinder(&axis, mm(7.), mm(11.), cx).unwrap().body;
    boolean(&block, &post, BooleanOp::Union, cx).unwrap().body
}

/// The foot of the post on the top, and the top's edge along the side at the least y.
fn picked(e: &Edge) -> bool {
    let b = e.bounding_box().unwrap();
    let top = b.min().z > 9.99 && b.max().z < 10.01;
    let foot = b.max().x > 0.1 && b.min().y > -7.5 && b.max().y < 7.5;
    top && (foot || (b.max().x < 0.01 && b.max().y < 0.))
}

#[test]
fn a_round_about_a_leaning_post_meets_the_side_s_round() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    for lean in [0., 0.05, -0.05, 0.2] {
        for seam in [core::f64::consts::PI, 0., 0.4] {
            let body = sharp(lean, seam, cx);
            let ask = BlendAsk {
                edges: body.edges().filter(|e| picked(e)).map(Edge::id).collect(),
                size: Size::Radius(mm(0.5)),
                section: Section::Circle,
            };
            let options = BlendOptions {
                turn: TurnChoice::Mitre,
                ..BlendOptions::default()
            };
            match blend_with(&body, &[ask], &options, cx) {
                Ok(m) => {
                    let b = m.done.body;
                    let full = scx_check::check(&b, cx, Scope::Full).unwrap();
                    println!(
                        "LEAN {lean} seam {seam}: {:.9} of {:.9}, {} faces {} edges clean {} {}",
                        vol(&b),
                        vol(&body),
                        b.faces().len(),
                        b.edges().len(),
                        full.is_clean(),
                        if full.is_clean() {
                            String::new()
                        } else {
                            format!("{full:?}").chars().take(600).collect()
                        }
                    );
                }
                Err(e) => println!(
                    "LEAN {lean} seam {seam}: {}",
                    format!("{e:?}").chars().take(500).collect::<String>()
                ),
            }
        }
    }
}
