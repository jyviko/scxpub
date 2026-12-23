// Written for solidcorex. Apache-2.0.
//! A flank of a screw moved (row PF3146, a modelled thread's flank offset in SolidCraft): the
//! flank's edges with the screw's inner and outer walls are helices of several turns, and the
//! moved flank's section with each wall is traced one turn at a time, split where the helix
//! crosses the cylinder's seam. The edge's new curve is those turns joined end to end.
//!
//! The truth is independent of the kernel: a screw sweep's volume over a turn angle `Θ` is
//! `Θ ∫∫ ρ dA` over its meridian section (Pappus), and a screw sweep moved along its normals is
//! a screw sweep again, so the moved body's volume is `Θ` times the moment of the section with
//! the moved flank's meridian curve in place of the old one, worked out here by quadrature.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings, decided};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_make::{Screw, ScrewAxis, screw};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_offset::{Join, offset_faces};
use scx_planar::{Region, Segment};

/// The rectangle `[R1, R2] x [0, H]` beside the axis, turned `TURNS` turns at pitch `PITCH`.
const R1: f64 = 2.0;
const R2: f64 = 3.0;
const H: f64 = 1.0;
const PITCH: f64 = 2.0;
const TURNS: f64 = 3.0;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The screw, and its top flank (the wall of the segment at `y = H`).
fn screwed() -> (Brep, FaceId) {
    let doc = Document::default();
    let p = |x: f64, y: f64| Point2::new(x, y);
    let corners = [p(R1, 0.0), p(R2, 0.0), p(R2, H), p(R1, H)];
    let outer = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let region = Region::new(outer, vec![], doc.resolution()).unwrap();
    let motion = Screw {
        pitch: PITCH,
        turns: TURNS,
        law: vec![],
    };
    let made = screw(
        &region,
        &Frame::WORLD,
        ScrewAxis::of(&Frame::WORLD),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let top = made.faces.walls[0][2].clone();
    assert_eq!(top.len(), 1, "the flank is one face over every turn");
    (made.body, top[0])
}

/// `Θ ∫∫ ρ dA` of the section with the top flank moved by `d` along its outward normal. A point
/// at radius `r` of the flank (a right helicoid, `c = pitch / 2π`) moves to radius
/// `ρ(r) = sqrt(r² + d²c²/(c² + r²))` and, read back to the section's half-plane, height
/// `z(r) = H + d r / L + c atan(d c / (L r))` with `L = sqrt(c² + r²)`; `ρ ρ' = r - d²c² r / L⁴`.
fn truth(d: f64) -> f64 {
    let c = PITCH / (2.0 * PI);
    let rho = |r: f64| (r * r + d * d * c * c / (c * c + r * r)).sqrt();
    let z = |r: f64| {
        let l = (c * c + r * r).sqrt();
        H + d * r / l + c * fmath::atan(d * c / (l * r))
    };
    let moment = |r: f64| {
        let l2 = c * c + r * r;
        z(r) * (r - d * d * c * c * r / (l2 * l2))
    };
    // The radii whose moved points lie on the walls ρ = R1 and ρ = R2 (Newton; ρ' > 0).
    let at = |target: f64| {
        let mut r = target;
        for _ in 0..50 {
            let h = 1e-6;
            r -= (rho(r) - target) / ((rho(r + h) - rho(r - h)) / (2.0 * h));
        }
        r
    };
    let (a, b) = (at(R1), at(R2));
    // Composite 5-point Gauss-Legendre.
    let xs = [
        0.0,
        -0.538_469_310_105_683_1,
        0.538_469_310_105_683_1,
        -0.906_179_845_938_664,
        0.906_179_845_938_664,
    ];
    let ws = [
        0.568_888_888_888_888_9,
        0.478_628_670_499_366_5,
        0.478_628_670_499_366_5,
        0.236_926_885_056_189_1,
        0.236_926_885_056_189_1,
    ];
    let n = 200;
    let h = (b - a) / f64::from(n);
    let mut s = 0.0;
    for i in 0..n {
        let m = a + (f64::from(i) + 0.5) * h;
        for (x, w) in xs.iter().zip(ws) {
            s += w * moment(m + 0.5 * h * x) * 0.5 * h;
        }
    }
    2.0 * PI * TURNS * s
}

/// The top flank's area: a right helicoid, `Θ ∫ sqrt(r² + c²) dr` over `[R1, R2]`.
fn flank_area() -> f64 {
    let c = PITCH / (2.0 * PI);
    let f = |r: f64| {
        let l = (r * r + c * c).sqrt();
        0.5 * (r * l + c * c * fmath::ln(r + l))
    };
    2.0 * PI * TURNS * (f(R2) - f(R1))
}

/// The top flank of a three-turn screw moved in and out by 0.05 builds a solid of the truth's
/// volume, clean under the full check, with its faces and edges as they were, and reads back
/// from its record with the same volume (SolidCraft's flank offset that reopens).
#[test]
fn a_screws_flank_moves_over_every_turn() {
    let (body, top) = screwed();
    assert!((vol(&body) - 2.0 * PI * TURNS * 2.5).abs() < 1e-9);
    for d in [-0.05, 0.05] {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let moved = offset_faces(&body, &[(top, Length::from_mm(d))], Join::Extend, &mut cx)
            .unwrap_or_else(|e| panic!("d {d}: {e:?}"))
            .body;
        // The moved flank is a fitted net, within the approximation tolerance of the exact
        // offset: the volume within that times the flank's area.
        let (got, want) = (vol(&moved), truth(d));
        let off = flank_area() * doc.resolution().approx().mm() + 1e-9 * want;
        assert!((got - want).abs() <= off, "d {d}: {got} vs {want}");
        assert_eq!(
            (moved.faces().len(), moved.edges().len()),
            (body.faces().len(), body.edges().len()),
            "d {d}"
        );
        let checked = scx_check::check(&moved, &mut cx, scx_check::Scope::Full).unwrap();
        assert_eq!(checked.class, scx_check::Class::Solid, "d {d}");
        assert!(checked.list.is_empty(), "d {d}: {:?}", checked.list);
        assert!(
            checked.undecided.is_empty(),
            "d {d}: {:?}",
            checked.undecided
        );
        let text = scx_record::write_text(&moved).unwrap();
        let read = scx_record::read_text(&text, &doc, scx_record::Limits::DEFAULT).unwrap();
        assert!((vol(&read) - got).abs() <= 1e-12 * got, "d {d}");
    }
}

/// The flank's section with each wall under each proofs mode (row PF3762, the decision site
/// `DecisionSite::MarchCert`): under Prove and Defer every span of the moved flank's helices
/// is proved and nothing is decided; under Sample the march takes its spans by the pin's span
/// test (`SurfaceIntersector::test_span_accuracy`) and each edge built on a section records
/// `Basis::Decided` owing `Owed::MarchCert`. Every mode builds the same faces and edges at the
/// truth's volume; the Sample answer is Full-check clean (the check proves what was decided).
#[test]
fn the_flanks_sections_are_decided_under_sample_only() {
    let (body, top) = screwed();
    let d = -0.05;
    let want = truth(d);
    let off = flank_area() * Document::default().resolution().approx().mm() + 1e-9 * want;
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let moved = offset_faces(&body, &[(top, Length::from_mm(d))], Join::Extend, &mut cx)
            .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"))
            .body;
        let got = vol(&moved);
        assert!((got - want).abs() <= off, "{proofs:?}: {got} vs {want}");
        assert_eq!(
            (moved.faces().len(), moved.edges().len()),
            (body.faces().len(), body.edges().len()),
            "{proofs:?}"
        );
        let marches: Vec<_> = decided(&moved)
            .into_iter()
            .filter(|(_, o)| *o == Owed::MarchCert)
            .collect();
        if proofs != Proofs::Sample {
            assert!(marches.is_empty(), "{proofs:?}: {marches:?}");
            continue;
        }
        assert!(!marches.is_empty(), "no section decided under Sample");
        for (entity, _) in &marches {
            let Entity::Edge(e) = *entity else {
                panic!("a vertex decided {entity:?}");
            };
            let r = moved.edge(e).unwrap().accuracy().unwrap();
            assert_eq!(r.basis.decided(), Some(Owed::MarchCert), "{:?}", r.basis);
        }
        let checked = scx_check::check(&moved, &mut cx, scx_check::Scope::Full).unwrap();
        assert_eq!(checked.class, scx_check::Class::Solid);
        assert!(checked.list.is_empty(), "{:?}", checked.list);
        assert!(checked.undecided.is_empty(), "{:?}", checked.undecided);
    }
}

/// A flank of a screw about z in the plane of the axis, `t` from the outer wall (0) to the inner
/// (1): `r = R2 - t`, `z` the quadratic of control heights `z`; and its exact offset.
#[derive(Clone, Copy)]
struct Flank {
    z: [f64; 3],
}

impl Flank {
    /// The slope `dz / dt` at `t`.
    fn slope(self, t: f64) -> f64 {
        let [z0, z1, z2] = self.z;
        2.0 * ((z1 - z0) * (1.0 - t) + (z2 - z1) * t)
    }

    /// The offset by `d` (out of the material below it) of the point at `t`, read back along the
    /// screw to the half-plane: its radius and height.
    fn moved(self, t: f64, d: f64) -> (f64, f64) {
        let c = PITCH / (2.0 * PI);
        let [z0, z1, z2] = self.z;
        let r = R2 - t;
        let z = z0 * (1.0 - t) * (1.0 - t) + 2.0 * z1 * t * (1.0 - t) + z2 * t * t;
        let dz = self.slope(t);
        // (c k + k x G) x G', with G = (r, 0, z) and G' = (-1, 0, dz)
        let n = [r * dz, -c, r];
        let k = d / (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        let (x, y) = (r + k * n[0], k * n[1]);
        (fmath::hypot(x, y), z + k * n[2] - c * fmath::atan2(y, x))
    }

    /// The `t` whose moved point is at radius `rho`, by the secant rule.
    fn at(self, rho: f64, d: f64) -> f64 {
        let f = |t: f64| self.moved(t, d).0 - rho;
        let (mut a, mut b) = (R2 - rho - 0.01, R2 - rho);
        for _ in 0..60 {
            let (fa, fb) = (f(a), f(b));
            if fa == fb {
                break;
            }
            (a, b) = (b, b - fb * (b - a) / (fb - fa));
        }
        assert!(f(b).abs() < 1e-12, "{rho} {d}: {}", f(b));
        b
    }

    /// The volume of the body under the flank moved by `d`, over one turn: Simpson's rule on the
    /// radius.
    fn volume(self, d: f64) -> f64 {
        let n = 400;
        let h = (R2 - R1) / f64::from(n);
        let sum: f64 = (0..=n)
            .map(|i| {
                let rho = R1 + h * f64::from(i);
                let w = match i {
                    0 => 1.0,
                    i if i == n => 1.0,
                    i if i % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                w * rho * self.moved(self.at(rho, d), d).1
            })
            .sum();
        2.0 * PI * sum * h / 3.0
    }

    /// The farthest the moved flank of `body` stands from the exact offset by `d`, between the
    /// walls: over the old range of `t` and past it. Read as the height off it at the same
    /// radius, along the normal. The flank is the face every point of which is near the offset.
    fn stands(self, body: &Brep, d: f64, what: &str) -> (f64, f64) {
        let c = PITCH / (2.0 * PI);
        let mut found = None;
        for f in body.faces() {
            let Some(b) = f.uv_box() else { continue };
            let (us, vs) = (b.x_interval(), b.y_interval());
            let (mut worst, mut seen, mut far) = ([0.0_f64; 2], [0_u32; 2], 0.0_f64);
            for i in 0..=16 {
                for j in 0..=100 {
                    let q = f.surface().point(Point2::new(
                        us.min() + us.length() * f64::from(i) / 16.0,
                        vs.min() + vs.length() * f64::from(j) / 100.0,
                    ));
                    // the axis is y, a right-handed turn about it from x towards -z
                    let rho = fmath::hypot(q.x, q.z);
                    if !(R1 - 1e-3..=R2 + 1e-3).contains(&rho) {
                        continue;
                    }
                    let t = self.at(rho, d);
                    let up = q.y - c * fmath::atan2(-q.z, q.x) - self.moved(t, d).1;
                    let up = (up - PITCH * (up / PITCH).round()).abs();
                    far = far.max(up);
                    let (r, dz) = (R2 - t, self.slope(t));
                    let off = up * r / (r * r * (1.0 + dz * dz) + c * c).sqrt();
                    let k = usize::from(!(0.0..=1.0).contains(&t));
                    worst[k] = worst[k].max(off);
                    seen[k] += 1;
                }
            }
            if far < 0.02 && seen[0] > 100 {
                assert!(found.is_none(), "{what}: two flanks");
                assert!(seen[1] > 10, "{what}: nothing past the end");
                found = Some((worst[0], worst[1]));
            }
        }
        found.unwrap_or_else(|| panic!("{what}: no flank"))
    }
}

/// Row PF6863: a slanted flank, straight or bent, moved into the material runs on past its old
/// outer end to the wall, and moved out of it past its inner one. The moved face stands within
/// the zone of the exact offset over all of the face, past the old range as inside it, and the
/// body has the volume of the exact offset: `2 pi` times the integral of `z(rho) rho` over the
/// section, one turn (Pappus).
#[test]
fn a_slanted_flank_moved_stands_the_distance_off_past_its_end() {
    let doc = Document::default();
    let zone = doc.resolution().zone().mm();
    let axis = ScrewAxis::of(&Frame::WORLD);
    for z in [[0.6, 0.9, 1.2], [0.6, 1.0, 1.2], [0.6, 0.75, 1.2]] {
        let flank = Flank { z };
        let p = |x: f64, y: f64| Point2::new(x, y);
        let top = if z[1] == 0.9 {
            Segment::line(p(R2, z[0]), p(R1, z[2]))
        } else {
            Segment::conic(p(R2, z[0]), p(2.5, z[1]), p(R1, z[2]), 1.0).unwrap()
        };
        let segs = vec![
            Segment::line(p(R1, 0.0), p(R2, 0.0)),
            Segment::line(p(R2, 0.0), p(R2, z[0])),
            top,
            Segment::line(p(R1, z[2]), p(R1, 0.0)),
        ];
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let motion = Screw {
            pitch: PITCH,
            turns: 1.0,
            law: vec![],
        };
        let cx = &mut PlainCx::new();
        let made = screw(&region, &Frame::WORLD, axis, &motion, &mut cx.cx(&doc)).unwrap();
        let wall = made.faces.walls[0][2].clone();
        assert_eq!(wall.len(), 1);
        for d in [0.1, -0.1, -0.2, -0.3] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{z:?} {d} {proofs:?}");
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let by = [(wall[0], Length::from_mm(d))];
                let body = offset_faces(&made.body, &by, Join::Extend, &mut cx)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .body;
                let (inside, past) = flank.stands(&body, d, &what);
                assert!(inside <= zone && past <= zone, "{what}: {inside} {past}");
                let (got, want) = (vol(&body), flank.volume(d));
                // the flank is no longer than sqrt(1 + 2^2) in the section, nor wider than a turn
                // at the outer wall
                let off = zone * 2.0 * PI * R2 * 3.0;
                assert!((got - want).abs() <= off, "{what}: {got} for {want}");
                if d == -0.3 {
                    let checked = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
                    assert_eq!(checked.class, scx_check::Class::Solid, "{what}");
                    assert!(checked.list.is_empty(), "{what}: {:?}", checked.list);
                }
            }
        }
    }
}
