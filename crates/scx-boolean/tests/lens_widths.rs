// Written for solidcorex. Apache-2.0.
//! The pin's #33442: two balls of radius 5 overlapping by `h` share a lens of volume
//! `pi (4 r + d) h^2 / 12`, `d = 2 r - h` between their centres. The pin refused the overlaps
//! under its tolerance. A union and a cut are held to 1e-9 of a ball, which does not see the lens;
//! the common part is held to 1e-6 of the lens, and is empty under the resolution (1e-5). At the
//! resolution itself the pin's is empty and scx keeps the lens (D103): clean where no
//! seam of a ball crosses it. Where a ball's seam does, its volume is held and the Full check
//! finds nothing wrong, but leaves the seam's two pieces inside the lens undecided (PF6889).
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Findings, Scope, Undecided, Why};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::sphere;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap()
}

/// What `op` gave.
#[derive(Debug)]
struct Got {
    /// Faces, edges and vertices.
    counts: [usize; 3],
    volume: f64,
    report: Findings,
    /// The edges on the first ball's seam, in the plane `y = 0`.
    seam: Vec<EdgeId>,
}

impl Got {
    fn is_sound(&self) -> bool {
        self.report.class == Class::Solid && self.report.is_clean()
    }

    /// A solid with nothing found wrong, and nothing undecided but the seam's pieces in the
    /// lens (PF6889): their gap to the other ball, the allowance itself, and the order of the
    /// faces round them. An upper bound: a body with none of these passes too.
    fn is_sound_but_for_the_seam(&self) -> bool {
        self.report.class == Class::Solid
            && self.report.list.is_empty()
            && self.seam.len() <= 2
            && self.report.undecided.iter().all(|u| match u {
                Undecided::EdgeOffFace {
                    edge,
                    gap,
                    allowed,
                    why: Why::AtAllowance,
                    ..
                } => {
                    self.seam.contains(edge)
                        && gap.lower() <= allowed.mm()
                        && gap.upper() <= 1.001 * allowed.mm()
                }
                Undecided::RadialOrder {
                    edge,
                    why: Why::Tangent,
                    ..
                } => self.seam.contains(edge),
                _ => false,
            })
    }
}

/// `op` on `a` and `b`.
fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Got, String> {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .map_err(|e| format!("{e:?}"))?
        .body;
    let counts = [
        body.faces().count(),
        body.edges().count(),
        body.vertices().count(),
    ];
    let report = scx_check::check(&body, &mut cx, Scope::Full).map_err(|e| format!("{e:?}"))?;
    let seam = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=8).all(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 8.0;
                curve.point(t).y.abs() <= 1e-9
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let volume = if counts == [0; 3] {
        0.0
    } else {
        scx_mass::volume(
            &body,
            scx_mass::RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .map_err(|e| format!("volume: {e:?}"))?
        .value
    };
    Ok(Got {
        counts,
        volume,
        report,
        seam,
    })
}

#[test]
fn balls_overlapping_by_less_than_the_tolerance_are_joined_cut_and_met() {
    let r = 5.0;
    let ball = 4.0 / 3.0 * PI * r * r * r;
    let doc = Document::default();
    let mut failures = Vec::new();
    // along x the first ball's seam points at the other ball; turned, no seam crosses the lens
    for (x, y) in [(1.0, 0.0), (0.6, 0.8)] {
        for h in [8e-6, 1e-5, 1.2e-5, 1.5e-5, 2e-5, 5e-5, 1e-4, 1e-3] {
            let d = 2.0 * r - h;
            let lens = PI * (4.0 * r + d) * h * h / 12.0;
            let a = sphere(&at([0.0; 3]), mm(r), &doc).unwrap().body;
            let b = sphere(&at([x * d, y * d, 0.0]), mm(r), &doc).unwrap().body;
            for (op, want, tol) in [
                (BooleanOp::Intersect, lens, 1e-6 * lens),
                (BooleanOp::Union, 2.0 * ball - lens, 1e-9 * ball),
                (BooleanOp::Subtract, ball - lens, 1e-9 * ball),
            ] {
                let got = run(&a, &b, op);
                let ok = got.as_ref().is_ok_and(|g| {
                    let measured = g.volume > 0.0 && (g.volume - want).abs() <= tol;
                    match op {
                        // under the resolution the lens is nothing: no face, edge or vertex
                        BooleanOp::Intersect if h < 1e-5 => {
                            g.counts == [0; 3] && g.report.class == Class::Empty
                        }
                        // at the resolution itself it is kept (D103)
                        BooleanOp::Intersect if h == 1e-5 && y == 0.0 => {
                            measured && g.is_sound_but_for_the_seam()
                        }
                        BooleanOp::Intersect => measured && g.is_sound() && g.counts == [2, 1, 1],
                        _ => measured && g.is_sound(),
                    }
                });
                if !ok {
                    let got: String = format!("{got:?}").chars().take(1500).collect();
                    failures.push(format!("({x}, {y}) {h:e} {op:?}: {got}, want {want:e}"));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
