// Written for solidcorex. Apache-2.0.
//! The blend definition's record (research 80, BL20): a written blend reads back the same
//! definition to the bit, in binary and in text, across every section, size, side and
//! support kind the record holds. The pin's blend-definition truths carry over as: the round
//! on a bore's rim is the same round after save and reopen (its exact class, its stations and
//! its offset unchanged), the face's definition is its own number for number, and a
//! definition that does not build is refused with the constructor's cause.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::unwrap_used
)]

use std::sync::Arc;

use scx_brep::{Brep, Document, UseGeom};
use scx_curve::{Circle, Circle2, Curve, Curve2, Line, Line2};
use scx_num::Length;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::hash::Rng;
use scx_num::math::Affine;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_record::{
    Limits, ReadCause, ReadError, Reader, Record, Sink, Source, TextReader, TextWriter, WriteCause,
    WriteError, Writer, WrittenBy,
};
use scx_surface::blend::{
    Blend, BlendNet, Fullness, Law, LawRound, Measure, NetError, NetFit, NetParts, PartsCause, Rho,
    RolledOff, SeamVertex, Section, Side, Size, SmoothOrder, SpanClaim, SpanProof, StationCache,
    Support, Undecided,
};
use scx_surface::{
    BlendSurface, Cone, Cylinder, Definition, Plane, Procedural, ProceduralError, Sphere, Surface,
    SurfaceError, Torus,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn bin<T: Record>(v: &T) -> Vec<u8> {
    let mut w = Writer::new();
    v.put(&mut w).unwrap();
    w.finish()
}

fn txt<T: Record>(v: &T) -> String {
    let mut w = TextWriter::new();
    v.put(&mut w).unwrap();
    w.finish()
}

/// [`txt`]'s words without the new line that ends a record, as they stand inside another one.
fn words<T: Record>(v: &T) -> String {
    txt(v).trim_end().to_owned()
}

fn from_bin<T: Record>(bytes: &[u8]) -> Result<T, ReadError> {
    let mut r = Reader::new(bytes);
    let v = T::take(&mut r)?;
    r.finish()?;
    Ok(v)
}

fn from_txt<T: Record>(text: &str) -> Result<T, ReadError> {
    let mut r = TextReader::new(text);
    let v = T::take(&mut r)?;
    r.finish()?;
    Ok(v)
}

/// Equal `Debug` text is equal bits (every number here is finite); `PartialEq` alone would
/// let `-0 == 0` through.
fn same(a: &Blend, b: &Blend) -> bool {
    a == b && format!("{a:?}") == format!("{b:?}")
}

/// The blend back to the bit in both encodings, binary -> text -> binary the same bytes.
fn round_trip(v: &Blend) -> Vec<u8> {
    let b = bin(v);
    let back: Blend = from_bin(&b).unwrap_or_else(|e| panic!("binary {e:?} for {v:?}"));
    assert!(same(&back, v), "binary changed {v:?} into {back:?}");
    assert_eq!(bin(&back), b);
    let t = txt(v);
    let back: Blend = from_txt(&t).unwrap_or_else(|e| panic!("text {e:?} for {v:?}\n{t}"));
    assert!(same(&back, v), "text changed {v:?} into {back:?}");
    assert_eq!(txt(&back), t);
    let via: Blend = from_txt(&txt(&from_bin::<Blend>(&b).unwrap())).unwrap();
    assert_eq!(bin(&via), b);
    b
}

fn frame(origin: Point3, z: Vec3) -> Frame {
    let hint = if z.x.abs() > 0.9 {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    Frame::new(origin, z, hint).unwrap()
}

fn plane(o: Point3, z: Vec3) -> Surface {
    Surface::Plane(Plane::new(frame(o, z)))
}

fn line_rail(o: Point2, d: Vec2) -> Curve2 {
    Curve2::Line(Line2::new(o, d).unwrap())
}

fn circle_rail(r: f64) -> Curve2 {
    Curve2::Circle(Circle2::new(Frame2::WORLD, mm(r), Sense::Forward).unwrap())
}

fn support(s: Surface, side: Side, rail: Curve2) -> Support {
    Support::new(Arc::new(s), side, rail)
}

fn x_line(o: Point3) -> Curve {
    Curve::Line(Line::new(o, Vec3::new(1.0, 0.0, 0.0)).unwrap())
}

/// The round of the edge between the planes `z = 0` and `y = 0`.
fn square(size: Size, section: Section) -> Blend {
    let o = Point3::ORIGIN;
    let rail = || line_rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0));
    Blend::new(
        [
            support(plane(o, Vec3::new(0.0, 0.0, 1.0)), Side::Front, rail()),
            support(plane(o, Vec3::new(0.0, 1.0, 0.0)), Side::Front, rail()),
        ],
        x_line(o),
        size,
        section,
    )
    .unwrap()
}

/// The round on a bore's rim (the pin's `rounded_bore`): the top plane `z = 10` and a bore
/// of radius 5 about the axis through `(15, 15)`, rounded by 0.3, the spine the circle the
/// ball's centre runs on.
fn bore_rim() -> Blend {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let axis = Point3::new(15.0, 15.0, 0.0);
    let bore = Surface::Cylinder(Cylinder::new(frame(axis, z), mm(5.0), Sense::Reversed).unwrap());
    let top = plane(Point3::new(15.0, 15.0, 10.0), z);
    let spine = Curve::Circle(
        Circle::new(
            frame(Point3::new(15.0, 15.0, 9.7), z),
            mm(5.3),
            Sense::Forward,
        )
        .unwrap(),
    );
    Blend::new(
        [
            // the ball sits below the top; the reversed bore's height runs down its axis
            // and its u is arc length round it
            support(top, Side::Back, circle_rail(5.0)),
            support(
                bore,
                Side::Back,
                line_rail(Point2::new(0.0, -9.7), Vec2::new(5.0, 0.0)),
            ),
        ],
        spine,
        Size::Constant(mm(0.3)),
        Section::Circle,
    )
    .unwrap()
}

fn sections() -> Vec<Section> {
    let rho = |x: f64| Section::Conic(Rho::new(x).unwrap());
    vec![
        Section::Chord,
        Section::Circle,
        Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::EqualArea,
        },
        Section::Smooth {
            order: SmoothOrder::G3,
            fullness: Fullness::EqualArea,
        },
        Section::Smooth {
            order: SmoothOrder::G4,
            fullness: Fullness::EqualArea,
        },
        Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::Unimodal,
        },
        Section::Smooth {
            order: SmoothOrder::G3,
            fullness: Fullness::Unimodal,
        },
        rho(0.5),
        rho(std::f64::consts::SQRT_2 - 1.0),
        rho(1e-300),
        rho(1.0 - f64::EPSILON / 2.0),
    ]
}

fn sizes() -> Vec<Size> {
    let mut out = Vec::new();
    for l in [0.3, 1.0, 2.5e-9, 1e12, f64::MIN_POSITIVE, 0.1 + 0.2] {
        out.push(Size::Constant(mm(l)));
        out.push(Size::ChordWidth(mm(l)));
    }
    out
}

#[test]
fn every_section_and_size_round_trips() {
    for section in sections() {
        for size in sizes() {
            round_trip(&square(size, section));
        }
    }
}

fn laws() -> Vec<Size> {
    let mut out = Vec::new();
    for (measure, values, origin, scale) in [
        (Measure::Radius, &[1.0, 2.0][..], 0.0, 0.1),
        (
            Measure::ChordWidth,
            &[0.3, 0.1 + 0.2, 4.0][..],
            -2.5,
            -1.0 / 3.0,
        ),
        (
            Measure::Radius,
            &[2.5e-9, 1e12, 1.0, f64::MIN_POSITIVE][..],
            1e6,
            7.0,
        ),
    ] {
        out.push(Size::Law(
            Law::new(measure, LawRound::CrossSection, values, origin, scale).unwrap(),
        ));
    }
    // a rolling-ball law builds only while its value holds (row BL56b); its own size tag
    // reads back as that round
    out.push(Size::Law(
        Law::new(
            Measure::Radius,
            LawRound::RollingBall,
            &[0.7, 0.7, 0.7],
            2.0,
            0.5,
        )
        .unwrap(),
    ));
    out
}

#[test]
fn every_section_and_size_law_round_trips() {
    for section in sections() {
        for size in laws() {
            round_trip(&square(size, section));
        }
    }
}

#[test]
fn a_law_that_does_not_build_is_refused_with_its_cause() {
    let good = square(laws()[0], Section::Circle);
    let b = bin(&good);
    // the last value is the 8 bytes before the section tag (one byte)
    let at = b.len() - 1 - 8;
    let mut m = b.clone();
    m[at..at + 8].copy_from_slice(&(-1.0f64).to_le_bytes());
    let e = from_bin::<Blend>(&m).unwrap_err();
    let ReadCause::Law(c) = &e.cause else {
        panic!("{e:?}")
    };
    assert_eq!(c.name(), "law_value");
    assert_eq!(e.name(), "bad_law");
}

#[test]
fn a_chamfer_of_two_offsets_round_trips() {
    for (a, b) in [(0.3, 1.0), (2.0, 1.0), (2.5e-9, 1e12), (0.1 + 0.2, 0.3)] {
        round_trip(&square(Size::Offsets([mm(a), mm(b)]), Section::Chord));
    }
}

/// The pin's #25564 record tests (`a_chamfer_with_a_zero_normal_offset_round_trips`,
/// `a_stored_chamfer_distinguishes_centres_on_opposite_sides_of_a_support`): a chord's
/// offsets keep their signs, so cuts whose centres lie on opposite sides of a support but
/// stand as far from it read back apart, and a zero offset (the centre on a support) reads
/// back zero. The pin also refuses a record whose stored distances disagree with the signs;
/// scx stores the signed offsets alone (nothing derived beside them), so there is no second
/// copy to disagree.
#[test]
fn a_chamfer_of_signed_offsets_keeps_its_signs() {
    let w = 35_f64.to_radians();
    let (sin, cos) = (scx_num::fmath::sin(w), scx_num::fmath::cos(w));
    for (a, b) in [
        (0.0, 0.5 * sin),
        (-0.5 * sin, 0.2),
        (0.5 * sin, 0.2),
        (1.0, -0.5 * cos),
        (-0.0, 1.0),
    ] {
        let blend = square(Size::Offsets([mm(a), mm(b)]), Section::Chord);
        round_trip(&blend);
        let back: Blend = from_bin(&bin(&blend)).unwrap();
        let Size::Offsets([ra, rb]) = back.size() else {
            panic!("{:?}", back.size());
        };
        assert_eq!(
            [ra.mm().to_bits(), rb.mm().to_bits()],
            [a.to_bits(), b.to_bits()]
        );
    }
}

#[test]
fn a_chamfer_of_two_held_setbacks_round_trips() {
    for (a, b) in [(0.3, 1.0), (2.0, 1.0), (2.5e-9, 1e12), (0.1 + 0.2, 0.3)] {
        round_trip(&square(Size::Setbacks([mm(a), mm(b)]), Section::Chord));
    }
}

/// Row `PF5703`: the ends a held chamfer narrows to come back, and one that narrows to none is
/// written as before.
#[test]
fn a_held_chamfer_keeps_the_ends_it_narrows_to() {
    let plain = held(None);
    assert_eq!(plain.narrows(), [false; 2]);
    let was = round_trip(&plain);
    for ends in [[true, false], [false, true], [true, true]] {
        let b = plain.clone().narrowing_to(ends);
        let bytes = round_trip(&b);
        assert_ne!(bytes, was, "{ends:?}");
        assert_eq!(from_bin::<Blend>(&bytes).unwrap().narrows(), ends);
        assert_eq!(from_txt::<Blend>(&txt(&b)).unwrap().narrows(), ends);
    }
}

/// The square's chamfer held from the edge (`Size::Chords`) of 1 on each face, its first
/// support led by a face rolled off where `lead` is given: a plane through the edge, tilted, its seam the
/// edge's line, rolled off past spine parameter 5 where `past`. A record's case: whether the
/// lead's stations solve is no matter here (the bodies of `scx-blend`'s `roll_on` tests carry
/// real ones through a record).
fn held(lead: Option<bool>) -> Blend {
    // each rail on its foot, 1 from the edge (`(t, 1, 0)` and `(t, 0, 1)`): a held station's
    // Newton seed at the spine's point has no gradient
    let o = Point3::ORIGIN;
    let rail = |v: f64| line_rail(Point2::new(0.0, v), Vec2::new(1.0, 0.0));
    let plain = Blend::new(
        [
            support(plane(o, Vec3::new(0.0, 0.0, 1.0)), Side::Front, rail(1.0)),
            support(plane(o, Vec3::new(0.0, 1.0, 0.0)), Side::Front, rail(-1.0)),
        ],
        x_line(o),
        Size::Chords([mm(1.0), mm(1.0)]),
        Section::Chord,
    )
    .unwrap();
    let Some(past) = lead else {
        return plain;
    };
    let [a, b] = plain.supports().clone();
    let off = RolledOff {
        surface: Arc::new(plane(Point3::ORIGIN, Vec3::new(0.0, 1.0, 1.0))),
        seam: x_line(Point3::ORIGIN),
        span: [-2.0, 12.0],
        fin: Sense::Forward,
        seed: Point2::new(0.25, -0.5),
        on: [past.then_some(5.0), None],
        vertex: None,
        before: None,
    };
    Blend::new(
        [a.led_by(off), b],
        plain.spine().clone(),
        plain.size(),
        plain.section(),
    )
    .unwrap()
}

/// The face of `blend`'s net over `[0, 1.2]` to 1e-6, built as [`Blend::to_nurbs`] builds
/// it, and that face written and read back in both encodings, each the face written.
fn face_round_trip(blend: &Blend) -> (Surface, BlendNet) {
    let along = Extent1d::new(0.0, 1.2).unwrap();
    let net = blend
        .to_nurbs(
            along,
            1e-6,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let face = BlendSurface::placed(net.clone(), &Affine::IDENTITY, [false, false]).unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(face).unwrap()));
    let b = bin(&s);
    let back: Surface = from_bin(&b).unwrap();
    assert!(s == back && format!("{s:?}") == format!("{back:?}"));
    assert_eq!(bin(&back), b);
    let t = txt(&s);
    let back: Surface = from_txt(&t).unwrap();
    assert!(s == back && format!("{s:?}") == format!("{back:?}"));
    assert_eq!(txt(&back), t);
    (s, net)
}

/// Row `PF5550`: a support led across a seam ([`Support::lead`]: the face a chamfer held
/// from the edge rolled off) keeps its lead through a record (format version 21), so the
/// blend read is the blend built: its stations, and whether a net of it may be certified
/// ([`Blend::held_along`]), are the same. Before, the lead was dropped: a leaning wall's top
/// link between two planes read back as a straight chamfer and was re-proved against that
/// other definition. The plain two-plane chamfer, no lead, is the control: certified both
/// before and after its round trip.
#[test]
fn a_held_chamfers_lead_round_trips_and_the_plain_one_stays_certified() {
    let plain = held(None);
    round_trip(&plain);
    assert!(!plain.held_along());
    let (_, net) = face_round_trip(&plain);
    assert!(
        net.spans()
            .iter()
            .all(|s| matches!(s.proof(), SpanProof::Certified { .. })),
        "{:?}",
        net.bound()
    );
    for past in [false, true] {
        let led = held(Some(past));
        round_trip(&led);
        let back: Blend = from_bin(&bin(&led)).unwrap();
        assert_eq!(back.supports()[0].lead(), led.supports()[0].lead());
        assert!(
            back.supports()[0].lead().is_some() && back.held_along(),
            "{past}"
        );
    }
}

/// [`held`]'s chamfer with its first support led past both its ends, as a round's link of a
/// rim run on past both its joints (row `PF6113`): rolled off below spine parameter 1 over
/// one tilted plane and past 5 over another, each its own seam's span.
fn held_past_both_ends() -> Blend {
    let plain = held(None);
    let [a, b] = plain.supports().clone();
    let off = |normal: Vec3, span: [f64; 2], seed: Point2, on: [Option<f64>; 2]| RolledOff {
        surface: Arc::new(plane(Point3::ORIGIN, normal)),
        seam: x_line(Point3::ORIGIN),
        span,
        fin: Sense::Forward,
        seed,
        on,
        vertex: None,
        before: None,
    };
    Blend::new(
        [
            a.led_by(off(
                Vec3::new(0.0, 1.0, 1.0),
                [-2.0, 1.5],
                Point2::new(0.25, -0.5),
                [None, Some(1.0)],
            ))
            .led_by(off(
                Vec3::new(0.0, 1.0, 2.0),
                [4.5, 12.0],
                Point2::new(6.0, -0.25),
                [Some(5.0), None],
            )),
            b,
        ],
        plain.spine().clone(),
        plain.size(),
        plain.section(),
    )
    .unwrap()
}

/// Row `PF1992`: a lead with both its bounds ([`RolledOff::on`]: a link of a joined run led
/// between two that are not) keeps them through a record, in both encodings; bounds the wrong
/// way round are refused, not read as a lead that holds nowhere.
#[test]
fn a_lead_between_two_joints_keeps_both_bounds() {
    let between = |on: [Option<f64>; 2]| {
        let led = held(Some(false));
        let [a, b] = led.supports().clone();
        let lead = RolledOff {
            on,
            ..a.lead().unwrap().clone()
        };
        let supports = [a.led_only_by(vec![lead]), b];
        Blend::new(supports, led.spine().clone(), led.size(), led.section()).unwrap()
    };
    let led = between([Some(1.0), Some(5.0)]);
    round_trip(&led);
    for back in [
        from_bin::<Blend>(&bin(&led)).unwrap(),
        from_txt::<Blend>(&txt(&led)).unwrap(),
    ] {
        let holds = [0.5, 3.0, 5.5].map(|t| back.supports()[0].lead_at(t).is_some());
        assert_eq!(holds, [false, true, false]);
    }
    let turned = between([Some(5.0), Some(1.0)]);
    let e = from_bin::<Blend>(&bin(&turned)).unwrap_err();
    assert!(matches!(e.cause, ReadCause::BadInterval), "{e:?}");
    let e = from_txt::<Blend>(&txt(&turned)).unwrap_err();
    assert!(matches!(e.cause, ReadCause::BadInterval), "{e:?}");
}

/// Row `PF6336`: a support led past both its ends ([`Support::leads`], row `PF6113`) keeps
/// both leads, in order, through a record (since format version 24), in both encodings, so the
/// blend read is the blend built. Before, only the first lead was written, silently: the
/// support read back led past its start alone, another definition (past 5 its stations
/// were the plain chamfer's).
#[test]
fn a_support_led_past_both_ends_keeps_both_leads() {
    let led = held_past_both_ends();
    assert_eq!(led.supports()[0].leads().len(), 2);
    round_trip(&led);
    for back in [
        from_bin::<Blend>(&bin(&led)).unwrap(),
        from_txt::<Blend>(&txt(&led)).unwrap(),
    ] {
        assert_eq!(back.supports()[0].leads(), led.supports()[0].leads());
        assert!(back.supports()[1].leads().is_empty());
        for t in [0.0, 3.0, 6.0] {
            assert_eq!(
                back.supports()[0].lead_at(t),
                led.supports()[0].lead_at(t),
                "{t}"
            );
        }
        assert!(same(&back, &led));
    }
}

/// A lead as format versions 21 to 24 wrote it: no side of its seam, no vertex, no chain.
fn put_unsided<S: Sink>(w: &mut S, lead: &RolledOff) -> Result<(), WriteError> {
    lead.surface.put(w)?;
    lead.seam.put(w)?;
    for x in [lead.span[0], lead.span[1], lead.seed.x, lead.seed.y] {
        w.f64(x)?;
    }
    // one bound at most: the spine parameter, and whether the lead holds above it
    let past = lead.on[0]
        .map(|t| (t, true))
        .or_else(|| lead.on[1].map(|t| (t, false)));
    w.bool(past.is_some());
    if let Some((joint, after)) = past {
        w.f64(joint)?;
        w.bool(after);
    }
    Ok(())
}

/// The bytes and words of a led support spelled with the side tag `tag` (`word`) and its
/// leads unsided: all of them behind their count where `counted` (format version 24), else
/// the first alone (versions 21 to 23, row `PF6336`).
fn unsided(s: &Support, tag: u8, word: &str, counted: bool) -> (Vec<u8>, String) {
    fn leads<S: Sink>(w: &mut S, s: &Support, counted: bool) {
        if counted {
            w.list(s.leads(), |w, l| put_unsided(w, l)).unwrap();
        } else {
            put_unsided(w, s.lead().unwrap()).unwrap();
        }
    }
    let mut w = Writer::new();
    leads(&mut w, s, counted);
    let bytes = [bin(s.surface()), vec![tag], bin(s.rail()), w.finish()].concat();
    let mut w = TextWriter::new();
    leads(&mut w, s, counted);
    let tail = w.finish();
    let text = [&words(s.surface()), word, &words(s.rail()), tail.trim_end()].join(" ");
    (bytes, text)
}

/// The bytes and words format versions 21 to 23 wrote for a led support (row `PF6336`): its
/// first lead alone, behind the side tags 2 and 3 (`front_led`, `back_led`), with no count.
fn first_lead_only(s: &Support) -> (Vec<u8>, String) {
    match s.side() {
        Side::Front => unsided(s, 2, "front_led", false),
        Side::Back => unsided(s, 3, "back_led", false),
    }
}

/// Rows `PF5695` and `PF6768`: format version 24 wrote every lead but not the side of its seam
/// each face lies on ([`RolledOff::fin`]), behind the side tags 4 and 5: away from the spine's
/// point, so a blend's leads, past either end, read with it, on either side of the surface, in
/// both encodings. A support read alone, with no spine, is refused by name.
#[test]
fn a_support_of_version_24_reads_its_leads_sides_from_the_spine() {
    for led in [held_past_both_ends(), on_the_back(&held_past_both_ends())] {
        let led = apart(&led);
        let s = &led.supports()[0];
        let (tag, word) = match s.side() {
            Side::Front => (4, "front_leads"),
            Side::Back => (5, "back_leads"),
        };
        let (bytes, old) = unsided(s, tag, word, true);
        let at = [bin(s.surface()).len(), words(s.surface()).len() + 1];
        for (e, at) in [
            (from_bin::<Support>(&bytes).unwrap_err(), at[0]),
            (from_txt::<Support>(&format!("{old}\n")).unwrap_err(), at[1]),
        ] {
            assert!(matches!(e.cause, ReadCause::UnsidedLead), "{e:?}");
            assert_eq!((e.name(), e.at), ("unsided_lead", at));
        }
        let (whole, text) = (bin(&led), txt(&led).replacen(&words(s), &old, 1));
        let whole = [&bytes, &whole[bin(s).len()..]].concat();
        for back in [
            from_bin::<Blend>(&whole).unwrap(),
            from_txt::<Blend>(&text).unwrap(),
        ] {
            assert!(same(&back, &led), "{back:?}");
        }
    }
}

/// Row `PF6768`: every seam an old record can hold is read, none refused, at and beside the edge.
/// Off it by more than the two are read to (1e-9), on either side, the way on is away from the
/// edge; nearer, or on it, the foot tells it: it lies past the seam, on the side it does for a
/// seam 1e-8 toward the foot. A seam crossing the edge had one way on before the crossing and the
/// other after it: the side of the station farthest from the seam is taken.
#[test]
fn a_seam_on_or_across_the_edge_still_reads() {
    let led = apart(&held(Some(false)));
    let [a, b] = led.supports().clone();
    let with = |seam: Curve, fin: Sense| {
        let lead = RolledOff {
            seam,
            fin,
            ..a.lead().unwrap().clone()
        };
        Blend::new(
            [a.clone().led_only_by(vec![lead]), b.clone()],
            led.spine().clone(),
            led.size(),
            led.section(),
        )
        .unwrap()
    };
    // along the lead's plane, normal (0, 1, 1), away from the edge
    let off = |by: f64| Point3::ORIGIN + Vec3::new(0.0, -1.0, 1.0) * by;
    for (by, fin) in [
        (0.5, Sense::Forward),
        (1e-8, Sense::Forward),
        (-1e-8, Sense::Reversed),
        (-0.5, Sense::Reversed),
    ] {
        let led = with(x_line(off(by)), fin);
        for back in headed(&old_blend(&led, 22)) {
            assert!(same(&back.unwrap(), &led), "{by}");
        }
    }
    // the foot (t, 1, 0) lies on the side of `-off`
    for by in [1e-10, -1e-10, 0.0] {
        let led = with(x_line(off(by)), Sense::Reversed);
        for back in headed(&old_blend(&led, 22)) {
            assert!(same(&back.unwrap(), &led), "{by}");
        }
    }
    // at x from -0.6 to 0.8 `off` as x runs from -2 to 12, and the other way
    for (way, fin) in [(1.0, Sense::Forward), (-1.0, Sense::Reversed)] {
        let line = Line::new(off(-0.4 * way), Vec3::new(1.0, -0.1 * way, 0.1 * way)).unwrap();
        let led = with(Curve::Line(line), fin);
        for back in headed(&old_blend(&led, 22)) {
            assert!(same(&back.unwrap(), &led), "{way}");
        }
    }
}

/// Row `PF6336`: format versions 21 to 23 wrote a led support's first lead alone, so a support
/// led past both its ends and one led past its first alone have the same bytes. Those bytes are
/// refused by name, in both encodings, whichever support was written, on either side: the
/// support alone and its blend. The support with one lead has one spelling, a list of one,
/// which reads back to the bit; a list of none is no writer's spelling and is refused.
#[test]
fn a_support_that_recorded_its_first_lead_alone_is_refused() {
    let refused = |e: ReadError, at: usize| {
        assert!(matches!(e.cause, ReadCause::FirstLeadOnly), "{e:?}");
        assert_eq!((e.name(), e.at), ("first_lead_only", at));
    };
    let back = {
        let led = held(Some(true));
        let s = &led.supports()[0];
        Support::new(s.shared().clone(), Side::Back, s.rail().clone())
            .led_by(s.lead().unwrap().clone())
    };
    let (one, two) = (held(Some(true)), held_past_both_ends());
    for s in [&one.supports()[0], &two.supports()[0], &back] {
        let (bytes, old) = first_lead_only(s);
        refused(
            from_bin::<Support>(&bytes).unwrap_err(),
            bin(s.surface()).len(),
        );
        refused(
            from_txt::<Support>(&format!("{old}\n")).unwrap_err(),
            words(s.surface()).len() + 1,
        );
    }
    for blend in [&one, &two] {
        let s = &blend.supports()[0];
        let (bytes, old) = first_lead_only(s);
        // the blend's first support is its record's first field
        let rest = &bin(blend)[bin(s).len()..];
        let e = from_bin::<Blend>(&[&bytes[..], rest].concat()).unwrap_err();
        refused(e, bin(s.surface()).len());
        let e = from_txt::<Blend>(&txt(blend).replacen(&words(s), &old, 1)).unwrap_err();
        refused(e, words(s.surface()).len() + 1);
    }
    for s in [&one.supports()[0], &back] {
        assert_eq!(s.leads().len(), 1);
        assert_eq!(&from_bin::<Support>(&bin(s)).unwrap(), s);
        assert_eq!(&from_txt::<Support>(&txt(s)).unwrap(), s);
        let (now, rail) = (words(s), words(s.rail()));
        let cut = now.find(&format!("_leads_sided {rail} 1 ")).unwrap() + "_leads_sided ".len();
        let none = format!("{}{rail} 0\n", &now[..cut]);
        let e = from_txt::<Support>(&none).unwrap_err();
        assert!(
            matches!(
                e.cause,
                ReadCause::NonCanonical {
                    record: "blend_side"
                }
            ),
            "{e:?}"
        );
    }
}

/// Row `PF5695`: a lead keeps the side of its seam its face lies on ([`RolledOff::fin`]: the
/// length along a led section is signed by it) through a record, in both encodings, either
/// sense (format version 28, side tags 10 and 11).
#[test]
fn a_lead_keeps_its_side_of_the_seam() {
    for fin in [Sense::Forward, Sense::Reversed] {
        let led = held(Some(false));
        // the unled supports: `led_by` adds a lead (row PF6113)
        let [a, b] = held(None).supports().clone();
        let mut lead = led.supports()[0].lead().unwrap().clone();
        lead.fin = fin;
        let blend = Blend::new(
            [a.led_by(lead), b],
            led.spine().clone(),
            led.size(),
            led.section(),
        )
        .unwrap();
        round_trip(&blend);
        let t = txt(&blend);
        assert_eq!(t.matches("front_leads_sided").count(), 1, "{t}");
        for back in [
            from_bin::<Blend>(&bin(&blend)).unwrap(),
            from_txt::<Blend>(&t).unwrap(),
        ] {
            assert_eq!(back.supports()[0].lead().map(|l| l.fin), Some(fin));
        }
    }
}

/// Bodies of the leaning wall's held chamfer (lean -3, row PF5550: the top link's foot rolled
/// off the round, its support led with no side recorded), each written in text and binary by the
/// main that wrote its format version, before the side was recorded.
const LED_BODIES: [(u16, &str, &str); 3] = [
    (
        21,
        include_str!("data/body_v21_held_lead.txt"),
        include_str!("data/body_v21_held_lead.hex"),
    ),
    (
        22,
        include_str!("data/body_v22_held_lead.txt"),
        include_str!("data/body_v22_held_lead.hex"),
    ),
    (
        24,
        include_str!("data/body_v24_held_lead.txt"),
        include_str!("data/body_v24_held_lead.hex"),
    ),
];

/// Rows `PF5695` and `PF6768` (t2 1221zzOP: real historical headers): a body main wrote at an
/// earlier format version with a lead reads from its own text and bytes, headers and all. That
/// definition stood the lead's face toward the edge, so the side is told
/// ([`Blend::with_lead_sides`]) though the record does not have it. Written now, it reads back
/// the same.
#[test]
fn an_earlier_versions_body_with_a_lead_reads() {
    for (version, text, hex) in LED_BODIES {
        let hex = hex.trim();
        let bytes: Vec<u8> = (0..hex.len())
            .step_by(2)
            .map(|i| u8::from_str_radix(&hex[i..i + 2], 16).unwrap())
            .collect();
        let header = format!("SCXB {version} ");
        assert!(text.starts_with(&header), "{version}: {}", &text[..12]);
        assert_eq!(&bytes[4..6], &version.to_le_bytes());
        assert!(
            text.contains(if version < 24 {
                "back_led"
            } else {
                "back_leads"
            }),
            "{version}: no lead in the record"
        );
        assert!(
            !text.contains("leads_sided"),
            "{version}: a side is recorded"
        );
        let doc = Document::default();
        let read = [
            scx_record::read_text(text, &doc, Limits::default()).unwrap(),
            scx_record::decode(&bytes, &doc, Limits::default()).unwrap(),
        ];
        let now = scx_record::write_text(&read[0]).unwrap();
        assert_eq!(now, scx_record::write_text(&read[1]).unwrap(), "{version}");
        assert!(now.contains("leads_sided"), "{version}");
        let back = scx_record::read_text(&now, &doc, Limits::default()).unwrap();
        assert_eq!(now, scx_record::write_text(&back).unwrap(), "{version}");
    }
}

/// Row `PF5629`: a lead whose seam ends at a vertex a station passes through
/// ([`SeamVertex`]: the roll-on piece's End plane at an open end on the seam's vertex, where the
/// section has nothing on the face rolled off) keeps that vertex through a record (format
/// version 28), in both encodings: dropped, the station there would read
/// the seam again and refuse, another definition. Either end of the span, either side.
#[test]
fn a_lead_ending_at_a_seam_vertex_round_trips() {
    for at_end in [false, true] {
        let led = held(Some(false));
        // the unled supports: `led_by` adds a lead (row PF6113)
        let [a, b] = held(None).supports().clone();
        let mut lead = led.supports()[0].lead().unwrap().clone();
        lead.vertex = Some(SeamVertex { t: 12.0, at_end });
        let blend = Blend::new(
            [a.led_by(lead), b],
            led.spine().clone(),
            led.size(),
            led.section(),
        )
        .unwrap();
        round_trip(&blend);
        let t = txt(&blend);
        for back in [
            from_bin::<Blend>(&bin(&blend)).unwrap(),
            from_txt::<Blend>(&t).unwrap(),
        ] {
            assert_eq!(back.supports()[0].lead(), blend.supports()[0].lead());
            assert_eq!(
                back.supports()[0].lead().and_then(|l| l.vertex),
                Some(SeamVertex { t: 12.0, at_end })
            );
        }
    }
}

/// Row `PF1992`: a lead rolled off a face that was itself rolled off another
/// ([`RolledOff::before`]: a roll-on piece that rolls on again) keeps its whole chain through
/// a record (format version 28), in both encodings, each lead's vertex
/// with it: dropped, the station would measure from the face rolled off alone, another
/// definition.
#[test]
fn a_chain_of_leads_round_trips() {
    let led = held(Some(false));
    // the unled supports: `led_by` adds a lead (row PF6113)
    let [a, b] = held(None).supports().clone();
    let first = led.supports()[0].lead().unwrap().clone();
    let mut earliest = first.clone();
    earliest.vertex = Some(SeamVertex {
        t: -2.0,
        at_end: false,
    });
    let middle = RolledOff {
        span: [0.0, 10.0],
        before: Some(Arc::new(earliest)),
        ..first.clone()
    };
    let outer = RolledOff {
        seed: Point2::new(0.5, -1.0),
        before: Some(Arc::new(middle)),
        ..first
    };
    let blend = Blend::new(
        [a.led_by(outer), b],
        led.spine().clone(),
        led.size(),
        led.section(),
    )
    .unwrap();
    round_trip(&blend);
    let t = txt(&blend);
    for back in [
        from_bin::<Blend>(&bin(&blend)).unwrap(),
        from_txt::<Blend>(&t).unwrap(),
    ] {
        assert_eq!(back.supports()[0].lead(), blend.supports()[0].lead());
        let depth = core::iter::successors(back.supports()[0].lead(), |l| l.before.as_deref());
        assert_eq!(depth.count(), 3);
    }
}

/// t2 1218zzBX: a chain of leads is written only where it reads back. Sixteen leads (the
/// reader's cap, a roll-on of eight pieces each one lead more) round-trip in both encodings;
/// seventeen are refused by both writers (`WriteCause::TooMany`), not written into a record
/// whose readers refuse it (`ReadCause::TooMany`).
#[test]
fn a_chain_of_leads_past_the_cap_is_not_written() {
    let led = held(Some(false));
    // the unled supports: `led_by` adds a lead (row PF6113)
    let [a, b] = held(None).supports().clone();
    let first = led.supports()[0].lead().unwrap().clone();
    let chain = |n: usize| {
        let mut lead = first.clone();
        for _ in 1..n {
            lead = RolledOff {
                before: Some(Arc::new(lead)),
                ..first.clone()
            };
        }
        Blend::new(
            [a.clone().led_by(lead), b.clone()],
            led.spine().clone(),
            led.size(),
            led.section(),
        )
        .unwrap()
    };
    let at_cap = chain(16);
    round_trip(&at_cap);
    for back in [
        from_bin::<Blend>(&bin(&at_cap)).unwrap(),
        from_txt::<Blend>(&txt(&at_cap)).unwrap(),
    ] {
        let depth = core::iter::successors(back.supports()[0].lead(), |l| l.before.as_deref());
        assert_eq!(depth.count(), 16);
    }
    let past = chain(17);
    let mut w = Writer::new();
    let e = past.put(&mut w).unwrap_err();
    assert_eq!(
        e.cause,
        WriteCause::TooMany {
            count: 17,
            limit: 16
        }
    );
    let mut w = TextWriter::new();
    let e = past.put(&mut w).unwrap_err();
    assert_eq!(
        e.cause,
        WriteCause::TooMany {
            count: 17,
            limit: 16
        }
    );
}

/// `led`, its first support spelled as format versions 21 to 23 spelled it
/// ([`first_lead_only`]), behind a body record's header of `version`, in both encodings.
fn old_blend(led: &Blend, version: u16) -> (Vec<u8>, String) {
    let s = &led.supports()[0];
    let (bytes, old) = first_lead_only(s);
    let mut b = b"SCXB".to_vec();
    b.extend(version.to_le_bytes());
    b.extend(bytes);
    b.extend(&bin(led)[bin(s).len()..]);
    let t = txt(led).replacen(&words(s), &old, 1);
    (b, format!("SCXB {version} {t}"))
}

/// The blend behind a body record's header, read from both encodings.
fn headed((bytes, text): &(Vec<u8>, String)) -> [Result<Blend, ReadError>; 2] {
    let body = scx_record::Magic::new(*b"SCXB").unwrap();
    let mut b = Reader::new(bytes);
    b.header(body).unwrap();
    let mut t = TextReader::new(text);
    t.header(body).unwrap();
    [Blend::take(&mut b), Blend::take(&mut t)]
}

/// `blend` with its first support on the back of its surface.
fn on_the_back(blend: &Blend) -> Blend {
    let [a, b] = blend.supports().clone();
    let a = Support::new(a.shared().clone(), Side::Back, a.rail().clone())
        .led_by_all(a.leads().to_vec());
    let spine = blend.spine().clone();
    Blend::new([a, b], spine, blend.size(), blend.section()).unwrap()
}

/// `blend`, one of [`held`]'s, with each lead's seam 0.5 from the edge on the lead's plane (which
/// holds the edge, the x axis) and the side that stands the lead toward the edge, the rails
/// NURBS lines over `t` in `[-2, 12]`: what format versions 21 to 24 defined, the way on across
/// a seam away from the edge. `[-2, 12]` bounds a blend read alone, as a line's rail does not.
fn apart(blend: &Blend) -> Blend {
    let supports = blend.supports().clone().map(|s| {
        let leads = s.leads().iter().map(|lead| {
            let n = lead
                .surface
                .normal(Point2::new(0.0, 0.0), [Approach::Above; 2])
                .unwrap()
                .as_vec();
            // n (0, y, z): the line stands from the edge along x cross n, (0, -z, y)
            let off = Vec3::new(1.0, 0.0, 0.0).cross(n) * 0.5;
            RolledOff {
                seam: x_line(Point3::ORIGIN + off),
                // `n x x` turns from the seam back to the edge: the face is on that side
                fin: Sense::Forward,
                ..lead.clone()
            }
        });
        let at = |t: f64| {
            let p = s.rail().point(t);
            [p.x, p.y]
        };
        let u = KnotVector::new(1, vec![-2.0, -2.0, 12.0, 12.0]).unwrap();
        let line = NurbsCurve::new(u, vec![at(-2.0), at(12.0)], None).unwrap();
        Support::new(s.shared().clone(), s.side(), Curve2::Nurbs(Arc::new(line)))
            .led_by_all(leads.collect())
    });
    Blend::new(
        supports,
        blend.spine().clone(),
        blend.size(),
        blend.section(),
    )
    .unwrap()
}

/// [`held_past_both_ends`]'s chamfer with only its first lead: led past its start alone.
fn held_past_its_start() -> Blend {
    let both = held_past_both_ends();
    let [a, b] = both.supports().clone();
    let one =
        Support::new(a.shared().clone(), a.side(), a.rail().clone()).led_by(a.leads()[0].clone());
    Blend::new([one, b], both.spine().clone(), both.size(), both.section()).unwrap()
}

/// Row `PF6768`: a support of format versions 21 and 22 held at most one lead, so the one it
/// recorded is read, on either side, past either end or at every
/// station, and written again as a list of one
/// that reads back the same. In a record of any other version the same spelling is refused at
/// its tag.
#[test]
fn a_support_of_version_21_or_22_reads_its_one_lead() {
    for led in [held(Some(false)), held(Some(true)), held_past_its_start()].map(|b| apart(&b)) {
        for led in [on_the_back(&led), led] {
            for v in [21, 22] {
                for back in headed(&old_blend(&led, v)) {
                    let back = back.unwrap();
                    assert!(same(&back, &led), "{v}");
                    round_trip(&back);
                }
            }
            let surface = led.supports()[0].surface();
            for v in [1, 20, 23, scx_record::FORMAT_VERSION] {
                let [b, t] = headed(&old_blend(&led, v)).map(Result::unwrap_err);
                assert!(matches!(b.cause, ReadCause::FirstLeadOnly), "{v} {b:?}");
                assert!(matches!(t.cause, ReadCause::FirstLeadOnly), "{v} {t:?}");
                assert_eq!(b.at, 6 + bin(surface).len(), "{v}");
            }
        }
    }
}

/// [`headed`], of a record written by scx's main branch.
fn from_main((bytes, text): &(Vec<u8>, String)) -> [Result<Blend, ReadError>; 2] {
    let body = scx_record::Magic::new(*b"SCXB").unwrap();
    let mut b = Reader::new(bytes).written_by(WrittenBy::ScxMain);
    b.header(body).unwrap();
    let mut t = TextReader::new(text).written_by(WrittenBy::ScxMain);
    t.header(body).unwrap();
    [Blend::take(&mut b), Blend::take(&mut t)]
}

/// Row `PF6768`: scx's main branch gave a support led past both its spine's ends the lead past
/// the start first, and version 23 recorded the first alone. So where the caller states that
/// writer, a version 23 support's lead at every station or past the far end is the only one
/// and is read, on either side, and written again in the current format. A lead past the start
/// is refused at its tag: a support with that one lead and one that lost its second are the
/// same bytes. No version but 21 to 23 wrote the spelling, whoever is named.
#[test]
fn a_support_of_version_23_reads_a_lead_that_no_other_followed() {
    for led in [held(Some(false)), held(Some(true))].map(|b| apart(&b)) {
        for led in [on_the_back(&led), led] {
            for back in from_main(&old_blend(&led, 23)) {
                let back = back.unwrap();
                assert!(same(&back, &led));
                round_trip(&back);
            }
            // a record with no header: its version is not stated, the writer is
            let (bytes, text) = old_blend(&led, 23);
            let mut b = Reader::new(&bytes[6..]).written_by(WrittenBy::ScxMain);
            assert!(same(&Blend::take(&mut b).unwrap(), &led));
            let text = text.strip_prefix("SCXB 23 ").unwrap();
            let mut t = TextReader::new(text).written_by(WrittenBy::ScxMain);
            assert!(same(&Blend::take(&mut t).unwrap(), &led));
            for v in [1, 20, 24] {
                for e in from_main(&old_blend(&led, v)) {
                    let e = e.unwrap_err();
                    assert!(matches!(e.cause, ReadCause::FirstLeadOnly), "{v} {e:?}");
                }
            }
        }
    }
    let (one, two) = (apart(&held_past_its_start()), apart(&held_past_both_ends()));
    assert_eq!(old_blend(&one, 23), old_blend(&two, 23));
    for led in [on_the_back(&one), one] {
        let [b, t] = from_main(&old_blend(&led, 23)).map(Result::unwrap_err);
        assert!(matches!(b.cause, ReadCause::FirstLeadOnly), "{b:?}");
        assert!(matches!(t.cause, ReadCause::FirstLeadOnly), "{t:?}");
        assert_eq!(b.at, 6 + bin(led.supports()[0].surface()).len());
        for v in [21, 22] {
            assert!(from_main(&old_blend(&led, v)).iter().all(Result::is_ok));
        }
    }
}

/// Row `PF6768`: naming the writer decides a one-lead support of version 23 and nothing else.
/// Each byte of a led blend's record is changed in turn, and version 23 read with the writer
/// named answers as version 22 read with none does, value or refusal, but where the change
/// makes the lead one past the start: that is refused. The edit the other way, a lead past the
/// start made one past the far end, is read as such: the caller vouches for the record.
#[test]
fn naming_the_writer_skips_no_other_check() {
    let led = apart(&held(Some(true)));
    let read = |bytes: &[u8], v: u16, by: WrittenBy| -> Result<Blend, ReadError> {
        let mut b = bytes.to_vec();
        b[4..6].copy_from_slice(&v.to_le_bytes());
        let mut r = Reader::new(&b).written_by(by);
        r.header(scx_record::Magic::new(*b"SCXB").unwrap())?;
        let blend = Blend::take(&mut r)?;
        r.finish()?;
        Ok(blend)
    };
    let (bytes, _) = old_blend(&led, 23);
    let (mut refused, mut start) = (0, 0);
    for at in 6..bytes.len() {
        for flip in [0x01, 0x40, 0xff] {
            let mut b = bytes.clone();
            b[at] ^= flip;
            let old = read(&b, 22, WrittenBy::Unstated);
            let new = read(&b, 23, WrittenBy::ScxMain);
            let past_start = old.as_ref().is_ok_and(|o| {
                let lead = o.supports()[0].lead().map(|l| l.on);
                matches!(lead, Some([None, Some(_)]))
            });
            if past_start {
                let e = new.unwrap_err();
                assert!(matches!(e.cause, ReadCause::FirstLeadOnly), "{at} {e:?}");
                start += 1;
            } else {
                refused += usize::from(old.is_err());
                assert_eq!(format!("{old:?}"), format!("{new:?}"), "{at} {flip}");
            }
        }
    }
    assert!(refused > 0 && start == 1, "{refused} {start}");
    // the one edit that is not found out
    let one = apart(&held_past_its_start());
    let lead = one.supports()[0].lead().unwrap().clone();
    let edited = RolledOff {
        on: [lead.on[1], None],
        ..lead
    };
    let [a, b] = one.supports().clone();
    let a = Support::new(a.shared().clone(), a.side(), a.rail().clone()).led_by(edited);
    let edited = Blend::new([a, b], one.spine().clone(), one.size(), one.section()).unwrap();
    for back in from_main(&old_blend(&edited, 23)) {
        assert!(same(&back.unwrap(), &edited));
    }
}

/// A sampled face of `blend`, one of [`held`]'s led chamfers: the plain chamfer's sampled net
/// over `[0, 1.2]` with `blend` for its definition, as a record holds it.
fn led_face(blend: &Blend) -> Surface {
    let net = held(None)
        .to_nurbs_sampled(
            Extent1d::new(0.0, 1.2).unwrap(),
            &[],
            &[],
            1e-6,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let net = BlendNet::from_parts(NetParts {
        blend: blend.clone(),
        tolerance: net.tolerance(),
        fit: net.fit(),
        joints: Vec::new(),
        claims: net.spans().iter().map(|s| s.proof().into()).collect(),
        net: net.hermite().clone(),
        revolved: net.revolved_run(),
        reserve: net.reserve(),
    })
    .unwrap();
    let face = BlendSurface::placed(net, &Affine::IDENTITY, [false, false]).unwrap();
    Surface::Procedural(Arc::new(Procedural::new(face).unwrap()))
}

/// Row `PF6768`: who wrote the record holds for a definition inside another. A chamfer held on
/// a led chamfer's own face, each support led past its far end or its start, in version 23's
/// spelling: read whole where neither lead is past the start, else refused at the tag of the
/// support whose lead is, the inner or the outer one, whatever the other says. With no writer
/// stated the inner one, read first, is refused.
#[test]
fn a_lead_inside_another_supports_surface_is_read_by_the_same_rule() {
    for (inner_start, outer_start) in [(false, false), (true, false), (false, true), (true, true)] {
        let of = |start| {
            apart(&if start {
                held_past_its_start()
            } else {
                held(Some(true))
            })
        };
        let (inner, outer) = (of(inner_start), of(outer_start));
        let [a, b] = outer.supports().clone();
        // a rail of its own, so the two supports' spellings differ whatever their leads
        let u = KnotVector::new(1, vec![-2.0, -2.0, 12.0, 12.0]).unwrap();
        let ends = vec![[-2.0, 0.5], [12.0, 0.5]];
        let rail = Curve2::Nurbs(Arc::new(NurbsCurve::new(u, ends, None).unwrap()));
        let on = Support::new(Arc::new(led_face(&inner)), a.side(), rail)
            .led_by(a.lead().unwrap().clone());
        let blend = Blend::new(
            [on, b],
            outer.spine().clone(),
            outer.size(),
            outer.section(),
        );
        let blend = blend.unwrap();
        // the outer support's spelling, then the inner one's inside it
        let (mut bytes, mut text) = old_blend(&blend, 23);
        let s = &inner.supports()[0];
        let (now, (old, old_words)) = (bin(s), first_lead_only(s));
        let at = bytes.windows(now.len()).position(|w| w == now).unwrap();
        bytes.splice(at..at + now.len(), old.iter().copied());
        assert_eq!(text.matches(&words(s)).count(), 1);
        text = text.replacen(&words(s), &old_words, 1);
        let record = (bytes, text);

        let inner_tag = at + bin(s.surface()).len();
        let shorter = now.len() - old.len();
        let outer_tag = 6 + bin(blend.supports()[0].surface()).len() - shorter;
        let refused = |read: [Result<Blend, ReadError>; 2], tag: usize| {
            let [b, t] = read.map(Result::unwrap_err);
            assert!(matches!(b.cause, ReadCause::FirstLeadOnly), "{b:?}");
            assert!(matches!(t.cause, ReadCause::FirstLeadOnly), "{t:?}");
            assert_eq!(b.at, tag, "{inner_start} {outer_start}");
        };
        refused(headed(&record), inner_tag);
        if inner_start || outer_start {
            refused(
                from_main(&record),
                if inner_start { inner_tag } else { outer_tag },
            );
        } else {
            for back in from_main(&record) {
                let back = back.unwrap();
                assert!(same(&back, &blend));
                round_trip(&back);
            }
        }
    }
}

/// Row `PF5550`: format version 20 wrote a held chamfer (`Size::Chords`, size tag 6) with no
/// support's lead, so its bytes do not tell a led support from a plain one, nor the
/// definition its net was built from. Its blend and its face are refused, the net sampled or
/// certified, rather than read as another definition or relabelled.
#[test]
fn a_held_chamfer_of_version_20_is_refused() {
    let unled = |t: String| {
        assert_eq!(t.matches("chords_led").count(), 1, "{t}");
        t.replace("chords_led", "chords")
    };
    for blend in [held(None), held(Some(true))] {
        let e = from_txt::<Blend>(&unled(txt(&blend))).unwrap_err();
        assert!(matches!(e.cause, ReadCause::UnledChords), "{e:?}");
        assert_eq!(e.name(), "unled_chords");
    }
    // the plain chamfer's face, its net certified, and the same net claimed sampled
    let (face, net) = face_round_trip(&held(None));
    let e = from_txt::<Surface>(&unled(txt(&face))).unwrap_err();
    assert!(matches!(e.cause, ReadCause::UnledChords), "{e:?}");
    let sampled = net
        .blend()
        .to_nurbs_sampled(
            net.along(),
            &[],
            &[],
            1e-6,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    assert!(
        sampled
            .spans()
            .iter()
            .all(|s| !matches!(s.proof(), SpanProof::Certified { .. }))
    );
    let face = BlendSurface::placed(sampled, &Affine::IDENTITY, [false, false]).unwrap();
    let face = Surface::Procedural(Arc::new(Procedural::new(face).unwrap()));
    let e = from_txt::<Surface>(&unled(txt(&face))).unwrap_err();
    assert!(matches!(e.cause, ReadCause::UnledChords), "{e:?}");
}

/// A small bilinear patch with weights: a NURBS support.
fn nurbs() -> Surface {
    let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = Net::new(
        2,
        2,
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.1],
            [0.0, 1.0, 0.2],
            [1.0, 1.0, 0.0],
        ],
    )
    .unwrap();
    let weights = Net::new(2, 2, vec![1.0, 2.0, 0.625, 4.0]).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(u.clone(), u, points, Some(weights)).unwrap(),
    ))
}

fn supports_of_every_kind(rng: &mut Rng) -> Vec<Surface> {
    let mut f = || {
        let v = |rng: &mut Rng| rng.next_signed_unit() * 30.0;
        loop {
            let z = Vec3::new(v(rng), v(rng), v(rng));
            if let Some(f) = Frame::new(
                Point3::new(v(rng), v(rng), v(rng)),
                z,
                Vec3::new(v(rng), v(rng), v(rng)),
            ) {
                return f;
            }
        }
    };
    let f1 = f();
    let f2 = f();
    let f3 = f();
    let f4 = f();
    let f5 = f();
    vec![
        Surface::Plane(Plane::new(f1)),
        Surface::Cylinder(Cylinder::new(f2, mm(3.7), Sense::Reversed).unwrap()),
        Surface::Cone(Cone::new(f3, mm(2.0), 0.4, Sense::Forward).unwrap()),
        Surface::Sphere(Sphere::new(f4, mm(7.5), Sense::Forward).unwrap()),
        Surface::Torus(Torus::new(f5, mm(9.0), mm(1.5), Sense::Reversed).unwrap()),
        nurbs(),
    ]
}

#[test]
fn every_support_kind_side_and_rail_round_trips() {
    let mut rng = Rng::new(0xB1E9D);
    let surfaces = supports_of_every_kind(&mut rng);
    let rails = [
        line_rail(Point2::new(0.1, -0.7), Vec2::new(0.3, 1.0)),
        circle_rail(2.25),
    ];
    let spines = [
        x_line(Point3::new(1.0, 2.0, 3.0)),
        Curve::Circle(
            Circle::new(
                frame(Point3::new(1.0, 2.0, 3.0), Vec3::new(1.0, 1.0, 0.0)),
                mm(4.0),
                Sense::Forward,
            )
            .unwrap(),
        ),
    ];
    let mut n = 0;
    for (i, a) in surfaces.iter().enumerate() {
        for (j, b) in surfaces.iter().enumerate() {
            for (sa, sb) in [
                (Side::Front, Side::Front),
                (Side::Front, Side::Back),
                (Side::Back, Side::Back),
            ] {
                let blend = Blend::new(
                    [
                        support(a.clone(), sa, rails[(i + j) % 2].clone()),
                        support(b.clone(), sb, rails[(i + j + 1) % 2].clone()),
                    ],
                    spines[(i + j) % 2].clone(),
                    sizes()[(i * 6 + j) % 12],
                    sections()[(i + j) % 9],
                )
                .unwrap();
                round_trip(&blend);
                n += 1;
            }
        }
    }
    assert_eq!(n, 6 * 6 * 3);
}

/// The pin's `a_rounds_definition_survives_save_reopen_and_rebuild`: the rim's round is the
/// same definition after reopening, its exact class and the stations it builds the same to
/// the bit, and the offset of the reopened round is the offset of the original.
#[test]
fn a_rims_round_survives_save_and_reopen() {
    let rim = bore_rim();
    let bytes = round_trip(&rim);
    let back: Blend = from_bin(&bytes).unwrap();
    assert!(same(&back, &rim));
    assert_eq!(back.exact(), rim.exact());
    assert!(rim.exact().is_some(), "the rim's round is an exact class");
    let (mut c0, mut c1) = (StationCache::new(), StationCache::new());
    for k in 0..16 {
        let t = f64::from(k) * 0.37;
        let a = rim.station_in(t, &mut c0);
        let b = back.station_in(t, &mut c1);
        match (a, b) {
            (Ok(a), Ok(b)) => {
                assert_eq!(a.centre(), b.centre());
                assert_eq!(a.feet(), b.feet());
                assert_eq!(a.uv(), b.uv());
                assert_eq!(a.radius().to_bits(), b.radius().to_bits());
            }
            (a, b) => assert_eq!(format!("{a:?}"), format!("{b:?}")),
        }
    }
    for d in [-0.1, 0.05] {
        let off = |b: &Blend| b.offset(mm(d), 1e-3, &mut Budget::new(50_000_000), &Stop::new());
        let (a, b) = (off(&rim), off(&back));
        assert_eq!(a.is_ok(), b.is_ok());
        if let (Ok(a), Ok(b)) = (a, b) {
            assert!(same(&a, &b));
            round_trip(&a);
        }
    }
}

#[test]
fn a_definition_that_does_not_build_is_refused_with_its_cause() {
    let good = square(Size::Constant(mm(1.0)), Section::Circle);
    let b = bin(&good);
    // The size is the last 8 bytes before the section tag (one byte) and the size tag
    // sits in front of it.
    let at = b.len() - 1 - 8;
    for bad in [0.0f64, -1.0] {
        let mut m = b.clone();
        m[at..at + 8].copy_from_slice(&bad.to_le_bytes());
        let e = from_bin::<Blend>(&m).unwrap_err();
        let ReadCause::Blend(c) = &e.cause else {
            panic!("{e:?}")
        };
        assert_eq!(c.name(), "blend_size_not_positive");
        assert_eq!(e.name(), "bad_blend");
    }
    // A conic whose rho is out of range.
    let conic = square(
        Size::Constant(mm(1.0)),
        Section::Conic(Rho::new(0.5).unwrap()),
    );
    let b = bin(&conic);
    let at = b.len() - 8;
    for bad in [0.0f64, 1.0, 1.5, -0.5] {
        let mut m = b.clone();
        m[at..at + 8].copy_from_slice(&bad.to_le_bytes());
        let e = from_bin::<Blend>(&m).unwrap_err();
        let ReadCause::Section(c) = &e.cause else {
            panic!("{e:?}")
        };
        assert_eq!(c.name(), "section_rho_out_of_range");
        assert_eq!(e.at, at);
    }
}

#[test]
fn non_finite_numbers_are_refused_on_both_sides() {
    let good = square(Size::Constant(mm(1.0)), Section::Circle);
    let b = bin(&good);
    let at = b.len() - 1 - 8;
    let mut m = b.clone();
    m[at..at + 8].copy_from_slice(&f64::NAN.to_le_bytes());
    assert_eq!(
        from_bin::<Blend>(&m).unwrap_err().cause,
        ReadCause::NonFinite
    );
}

/// Every truncation and every single-byte change of a blend record is a value or a
/// `ReadError`, never a panic, and a value only when the changed input is that value's own
/// spelling.
#[test]
fn corrupt_input_never_panics_and_each_value_has_one_spelling() {
    let blends = [
        bore_rim(),
        square(
            Size::ChordWidth(mm(0.7)),
            Section::Conic(Rho::new(0.3).unwrap()),
        ),
        square(
            Size::Constant(mm(2.0)),
            Section::Smooth {
                order: SmoothOrder::G3,
                fullness: Fullness::EqualArea,
            },
        ),
    ];
    for blend in &blends {
        let b = bin(blend);
        for n in 0..b.len() {
            assert!(from_bin::<Blend>(&b[..n]).is_err(), "truncated to {n}");
        }
        for i in 0..b.len() {
            for flip in [0x01u8, 0x80, 0xFF] {
                let mut m = b.clone();
                m[i] ^= flip;
                if let Ok(v) = from_bin::<Blend>(&m) {
                    assert_eq!(bin(&v), m, "byte {i} changed to another spelling");
                }
            }
        }
        let t = txt(blend);
        for n in 0..t.len() {
            if t.is_char_boundary(n)
                && let Ok(v) = from_txt::<Blend>(&t[..n])
            {
                assert_eq!(txt(&v), t[..n]);
            }
        }
    }
}

/// The rim's record in bytes (research 80 BL20): one `u8` tag per enum, 8 bytes per number.
#[test]
fn the_rims_record_is_its_size() {
    let rim = bore_rim();
    assert_eq!(bin(&rim).len(), 324);
    assert_eq!(txt(&rim).len(), 179);
}

/// A blend's face (rows BL3 and PF729) is written as its definition and its net: the same
/// surface to the bit in both encodings, placed and flipped as written.
#[test]
fn a_blend_face_round_trips_as_its_net() {
    let rim = bore_rim();
    // the same round with its size a law (BL17b), so a face records a law and a fit together
    let law = Blend::new(
        rim.supports().clone(),
        rim.spine().clone(),
        Size::Law(
            Law::new(
                Measure::Radius,
                LawRound::CrossSection,
                &[0.3, 0.3],
                0.0,
                1.0,
            )
            .unwrap(),
        ),
        Section::Circle,
    )
    .unwrap();
    let along = Extent1d::new(0.0, 1.2).unwrap();
    // the fit travels with the face (row BL26): a reopened face is the net it was saved as
    let nets: Vec<_> = [&rim, &law]
        .into_iter()
        .flat_map(|b| {
            [
                NetFit::Exact,
                NetFit::Reduce { bound: 1e-3 },
                NetFit::Taper { bound: 1e-3 },
            ]
            .map(|fit| {
                b.to_nurbs(along, 1e-6, fit, &mut Budget::unlimited(), &Stop::new())
                    .unwrap()
            })
        })
        .collect();
    // the rim's exact net is its revolution net (ruled 12-06), written as its own kind
    assert!(nets[0].revolved_run().is_some() && nets[1].revolved_run().is_none());
    let turn = Affine::from_axes(
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::new(1.0, 2.0, 3.0),
    );
    for (place, flip) in [
        (Affine::IDENTITY, [false, false]),
        (turn, [true, false]),
        (turn, [false, true]),
    ] {
        for net in &nets {
            let face = BlendSurface::placed(net.clone(), &place, flip).unwrap();
            let s = Surface::Procedural(Arc::new(Procedural::new(face).unwrap()));
            let b = bin(&s);
            let back: Surface = from_bin(&b).unwrap();
            assert!(s == back && format!("{s:?}") == format!("{back:?}"));
            assert_eq!(bin(&back), b);
            let t = txt(&s);
            let back: Surface = from_txt(&t).unwrap();
            assert!(s == back && format!("{s:?}") == format!("{back:?}"));
            assert_eq!(txt(&back), t);
        }
    }
}

/// A blend face whose spine is joined (row PF2406): the square round's line spine run on at
/// `t = 10` along a second line at half its speed, so the piece's scale is 2. Its face is
/// the `blend_spined` kind (format version 14), the pieces read back to the bit; the blend
/// alone has no record (its pieces belong to the face).
#[test]
fn a_blend_face_on_a_joined_spine_round_trips_with_its_pieces() {
    let one = square(Size::Constant(mm(1.0)), Section::Circle);
    let next =
        Curve::Line(Line::new(Point3::new(10.0, 0.0, 0.0), Vec3::new(0.5, 0.0, 0.0)).unwrap());
    let spine = scx_surface::blend::Spine::from(one.spine().own().clone())
        .joined(true, 10.0, next, 0.0, true, 1e-9)
        .unwrap();
    assert_eq!(spine.after()[0].scale, 2.0);
    let joined = Blend::new(one.supports().clone(), spine, one.size(), one.section()).unwrap();
    let e = joined.put(&mut Writer::new()).unwrap_err();
    assert!(format!("{e:?}").contains("blend_spine"), "{e:?}");
    let along = Extent1d::new(0.0, 5.0).unwrap();
    let net = joined
        .to_nurbs(
            along,
            1e-6,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let s = face_of(net, &Affine::IDENTITY);
    face_round_trips(&s);
    assert!(txt(&s).contains("blend_spined"));
    let back: Surface = from_bin(&bin(&s)).unwrap();
    let Surface::Procedural(p) = back else {
        unreachable!()
    };
    let Definition::Blend(b) = p.definition() else {
        unreachable!()
    };
    assert_eq!(b.base().blend(), &joined);
}

/// `s` through both encodings: the face read is the face written to the bit, and writes the
/// same record again.
fn face_round_trips(s: &Surface) {
    let b = bin(s);
    let back: Surface = from_bin(&b).unwrap();
    assert!(*s == back && format!("{s:?}") == format!("{back:?}"));
    assert_eq!(bin(&back), b);
    let t = txt(s);
    let back: Surface = from_txt(&t).unwrap();
    assert!(*s == back && format!("{s:?}") == format!("{back:?}"));
    assert_eq!(txt(&back), t);
}

fn face_of(net: BlendNet, place: &Affine) -> Surface {
    let face = BlendSurface::placed(net, place, [false, true]).unwrap();
    Surface::Procedural(Arc::new(Procedural::new(face).unwrap()))
}

/// The rim's chord: the rim's supports and spine with a chord section, which is no revolution
/// net's class (its net is the Hermite net, led by the spine).
fn chord_rim() -> Blend {
    let rim = bore_rim();
    Blend::new(
        rim.supports().clone(),
        rim.spine().clone(),
        rim.size(),
        Section::Chord,
    )
    .unwrap()
}

/// The rim chord's Hermite net over its first turn and a bit, with what a record stores of
/// it (the rim's own round is its revolution net, ruled 12-06).
fn rim_parts() -> NetParts {
    let net = chord_rim()
        .to_nurbs(
            Extent1d::new(0.0, 1.2).unwrap(),
            1e-6,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    assert!(net.spans().len() >= 3, "{}", net.spans().len());
    NetParts {
        blend: net.blend().clone(),
        tolerance: net.tolerance(),
        fit: net.fit(),
        joints: Vec::new(),
        claims: net.spans().iter().map(|s| s.proof().into()).collect(),
        net: net.hermite().clone(),
        revolved: net.revolved_run(),
        reserve: net.reserve(),
    }
}

/// The nets no second build gives back (row PF729): sampled, deferred (row PF2482),
/// widened, closed at a tangent end, and with spans no certificate or distance was found for,
/// each as built and then moved twice.
#[test]
fn a_net_no_rebuild_gives_back_round_trips() {
    let rim = bore_rim();
    let (along, stop) = (Extent1d::new(0.0, 1.2).unwrap(), Stop::new());
    let sampled = rim
        .to_nurbs_sampled(
            along,
            &[],
            &[],
            1e-6,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap();
    let wide = Extent1d::new(-0.1, 1.3).unwrap();
    let parts = rim_parts();
    let widened = BlendNet::from_parts(parts.clone())
        .unwrap()
        .edited(wide, &mut Budget::unlimited(), &stop)
        .unwrap();
    let with = |change: &dyn Fn(&mut NetParts)| {
        let mut p = parts.clone();
        change(&mut p);
        BlendNet::from_parts(p).unwrap()
    };
    let last = parts.claims.len() - 1;
    let closed = with(&|p| {
        p.claims[last] = SpanClaim::Closing {
            gap: 1e-9,
            sampled: 2e-9,
        };
        p.claims[0] = SpanClaim::Closing {
            gap: 0.0,
            sampled: f64::INFINITY,
        };
    });
    // a net built under `Proofs::Defer` (row PF2482): the sampled fit, its spans Deferred
    // (the rim itself is revolved under Defer, as under Prove)
    let deferred = BlendNet::from_parts(NetParts {
        blend: sampled.blend().clone(),
        tolerance: sampled.tolerance(),
        fit: sampled.fit(),
        joints: Vec::new(),
        claims: sampled
            .spans()
            .iter()
            .map(|s| match s.proof() {
                SpanProof::Unproven { sampled, .. } => SpanClaim::Unproven {
                    sampled,
                    why: Undecided::Deferred,
                },
                other => other.into(),
            })
            .collect(),
        net: sampled.hermite().clone(),
        revolved: None,
        reserve: sampled.reserve(),
    })
    .unwrap();
    assert!(deferred.deferred().is_some() && deferred.sampled().is_none());
    let mut nets = vec![sampled, widened, closed, deferred];
    for why in [
        Undecided::NoSeries,
        Undecided::Break,
        Undecided::Floor,
        Undecided::Budget,
    ] {
        for sampled in [1e-5, f64::INFINITY] {
            nets.push(with(&|p| {
                p.claims[1] = SpanClaim::Unproven { sampled, why }
            }));
        }
    }
    let (s, c) = scx_num::fmath::sin_cos(0.3);
    let turn = Affine::from_axes(
        Vec3::new(c, s, 0.0),
        Vec3::new(-s, c, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::new(1.0, 2.0, 3.0),
    );
    for net in nets {
        let face = face_of(net, &Affine::IDENTITY);
        face_round_trips(&face);
        let (once, _) = face.transformed(&turn).unwrap();
        face_round_trips(&once.transformed(&turn).unwrap().0);
    }
}

/// A blend face as versions 1 and 2 wrote it, its definition without the net, reads back as
/// the net its definition builds, and is written with it from then on.
#[test]
fn a_blend_face_without_its_net_is_rebuilt() {
    // the rim's round is in the revolution class: its net built again is its revolution net
    let net = bore_rim()
        .to_nurbs(
            Extent1d::new(0.0, 1.2).unwrap(),
            1e-6,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    assert!(net.revolved_run().is_some());
    let face = face_of(net, &Affine::IDENTITY);
    // the definition, then the run, the tolerance, the fit and its bound
    let blend = txt(&bore_rim());
    let text = format!(
        "blend\n{}\n0 1.2 0.000001 0 0\n1 0 0 0 1 0 0 0 1 0 0 0 false true\n",
        blend.trim_end()
    );
    let back: Surface = from_txt(text.trim_end())
        .or_else(|_| from_txt(&text))
        .unwrap();
    assert!(back == face);
    assert!(txt(&back).starts_with("blend_revolved"));
    // a fit no version wrote
    let bad = text.replacen("0.000001 0 0", "0.000001 3 0", 1);
    let e = from_txt::<Surface>(&bad).unwrap_err();
    assert!(
        matches!(e.cause, ReadCause::BadTag { found: 3, .. }),
        "{e:?}"
    );
}

/// A stored net that is not the blend's form, or whose certificates do not fit it, is refused
/// with the net's own cause; corrupt bytes never panic, and what is read writes itself back.
#[test]
fn a_corrupt_net_is_refused_by_name() {
    let good = txt(&face_of(
        BlendNet::from_parts(rim_parts()).unwrap(),
        &Affine::IDENTITY,
    ));
    let cause = |t: &str| from_txt::<Surface>(t).unwrap_err().cause;
    let parts = |c: &ReadCause| match c {
        ReadCause::Surface(e) => match &**e {
            SurfaceError::Procedural(ProceduralError::BlendNet(NetError::Parts(p))) => *p,
            e => panic!("{e:?}"),
        },
        c => panic!("{c:?}"),
    };
    // certified among sampled, then one certificate short
    let one = good.replacen("certified", "sampled true 0.125", 1);
    assert_eq!(parts(&cause(&one)), PartsCause::Proof);
    let n = rim_parts().claims.len();
    let i = good.find("certified").unwrap();
    let j = i + good[i + 1..].find("certified").unwrap() + 1;
    let head = good[..i].trim_end();
    let head = head.strip_suffix(&n.to_string()).unwrap();
    let short = format!("{head}{} {}", n - 1, &good[j..]);
    assert_eq!(parts(&cause(&short)), PartsCause::ProofCount);

    let bytes = bin(&face_of(
        BlendNet::from_parts(rim_parts()).unwrap(),
        &Affine::IDENTITY,
    ));
    let mut rng = Rng::new(0x729);
    let mut read = 0;
    // each read proves the whole net again
    for _ in 0..250 {
        let mut x = bytes.clone();
        let at = (rng.next_u64() % x.len() as u64) as usize;
        x[at] ^= 1 << (rng.next_u64() % 8);
        // a flip to the old kind's tag is read by that kind's layout, so not itself again
        if at == 0 {
            continue;
        }
        if let Ok(s) = from_bin::<Surface>(&x) {
            assert_eq!(bin(&s), x, "byte {at}");
            read += 1;
        }
    }
    assert!(read > 0);
    for n in (0..bytes.len()).step_by(97) {
        assert!(from_bin::<Surface>(&bytes[..n]).is_err());
    }
}

/// The same body with a rolled round's net, as versions 1 and 2 wrote it: the definition, the
/// run and the tolerance, and no net.
const OLD: [&str; 2] = [
    include_str!("data/blend_body_1.txt"),
    include_str!("data/blend_body_2.txt"),
];

fn blend_body(text: &str) -> Brep {
    scx_record::read_text(text, &Document::default(), Limits::default()).unwrap()
}

fn blend_faces(b: &Brep) -> Vec<Surface> {
    let mut s: Vec<Surface> = b.faces().map(|f| f.surface().clone()).collect();
    s.retain(
        |s| matches!(s, Surface::Procedural(p) if matches!(p.definition(), Definition::Blend(_))),
    );
    s
}

/// A body of version 1 or 2 reads with its net built again, and is written with the net in it.
#[test]
fn a_body_of_an_older_version_reads_with_its_net_rebuilt() {
    let [one, two] = OLD.map(blend_body);
    assert!(OLD[0].starts_with("SCXB 1 ") && OLD[1].starts_with("SCXB 2 "));
    let now = scx_record::write_text(&two).unwrap();
    assert_eq!(scx_record::write_text(&one).unwrap(), now);
    assert!(now.starts_with(&format!("SCXB {} ", scx_record::FORMAT_VERSION)));
    let again = blend_body(&now);
    assert_eq!(scx_record::write_text(&again).unwrap(), now);
    let faces = blend_faces(&two);
    assert!(!faces.is_empty());
    assert_eq!(blend_faces(&again), faces);
}

/// A body whose net was changed after it was certified is refused by its face, in place and
/// moved; the control point is moved by 1e-4 in its record.
#[test]
fn a_body_with_a_net_not_its_blends_is_refused_by_its_face() {
    let body = blend_body(OLD[1]);
    let text = scx_record::write_text(&body).unwrap();
    let (id, net) = body
        .faces()
        .find_map(|f| match f.surface() {
            Surface::Procedural(p) => match p.definition() {
                Definition::Blend(b) => Some((f.id(), b.base().net().clone())),
                _ => None,
            },
            _ => None,
        })
        .unwrap();
    // the net's own text in the body's, the number in the middle of it changed
    let spelled = txt(&net);
    let spelled = spelled.trim_end();
    let start = text.find(spelled).unwrap();
    let middle = start + spelled.len() / 2;
    let at = middle + text[middle..].find(char::is_whitespace).unwrap() + 1;
    let end = at + text[at..].find(char::is_whitespace).unwrap();
    let moved = text[at..end].parse::<f64>().unwrap() + 1e-4;
    let bad = format!("{}{moved}{}", &text[..at], &text[end..]);
    let e = scx_record::read_text(&bad, &Document::default(), Limits::default()).unwrap_err();
    assert!(
        matches!(&e.cause, ReadCause::NotCertified { face, .. } if *face == id),
        "{e:?}"
    );
}

/// Each blend face's loops (pin `take_uv_trims` / `put_back_uv_trims`, PF84): the pin lifts a
/// blend face's trim curves off its record and puts them back on read; scx keeps each use's
/// pcurve on the face's own loop record, so a read body written again, in text and binary,
/// gives back every blend face's loops, pcurve and interval, to the bit.
#[test]
fn a_rounded_bodys_blend_faces_keep_their_pcurves() {
    let body = blend_body(OLD[1]);
    let blend = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Procedural(p) if matches!(p.definition(), Definition::Blend(_)));
    let loops = |b: &Brep| -> Vec<String> {
        b.faces()
            .filter(blend)
            .map(|f| format!("{:?} {:?}", f.id(), f.record().loops))
            .collect()
    };
    let want = loops(&body);
    assert!(!want.is_empty());
    let pcurves = body
        .faces()
        .filter(blend)
        .flat_map(|f| f.record().loops.iter().flat_map(|l| l.uses.iter()))
        .filter(|u| matches!(u.geom, UseGeom::Pcurve { .. }))
        .count();
    assert!(pcurves > 0, "the blend faces' uses carry pcurves");
    let text = scx_record::write_text(&body).unwrap();
    assert_eq!(loops(&blend_body(&text)), want, "text");
    let bytes = scx_record::encode(&body).unwrap();
    let back = scx_record::decode(&bytes, &Document::default(), Limits::default()).unwrap();
    assert_eq!(loops(&back), want, "binary");
}

/// A blend face continued past its section's feet (format version 8, `blend_across`,
/// PF1203), or over part of its section (row PF6214), reads back as the face written, to
/// the bit, its `t` range kept, under a placement and either flip; a face on its section still writes the `blend_net` kind.
#[test]
fn a_blend_face_past_its_feet_round_trips() {
    let net = square(Size::Constant(mm(2.0)), Section::Circle)
        .to_nurbs(
            Extent1d::new(0.0, 4.0).unwrap(),
            1e-6,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let turn = Affine::from_axes(
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::new(1.0, 2.0, 3.0),
    );
    let on = BlendSurface::placed(net.clone(), &Affine::IDENTITY, [false, false]).unwrap();
    let on = Surface::Procedural(Arc::new(Procedural::new(on).unwrap()));
    for across in [
        Extent1d::new(0.0, 1.25).unwrap(),
        Extent1d::new(-0.5, 1.0).unwrap(),
        Extent1d::new(-0.25, 1.5).unwrap(),
        // over part of the section (row PF6214), and past one foot short of the other
        Extent1d::new(0.25, 1.0).unwrap(),
        Extent1d::new(0.0, 0.75).unwrap(),
        Extent1d::new(-0.25, 0.5).unwrap(),
    ] {
        for (place, flip) in [
            (Affine::IDENTITY, [false, false]),
            (turn, [true, false]),
            (turn, [false, true]),
        ] {
            let face =
                BlendSurface::placed_across(net.clone(), &place, flip, Some(across)).unwrap();
            assert_eq!(face.across(), Some(across));
            // the net ends where the range does, to the bit (t2 1221zzPY)
            let want = if flip[1] {
                Extent1d::new(-across.max(), -across.min()).unwrap()
            } else {
                across
            };
            assert_eq!(face.net().domain().y_interval(), want);
            assert!(face.bound().is_finite() && face.bound() >= net.bound().unwrap());
            let s = Surface::Procedural(Arc::new(Procedural::new(face).unwrap()));
            face_round_trips(&s);
            assert!(txt(&s).contains("blend_across"));
        }
    }
    assert!(!txt(&on).contains("blend_across") && txt(&on).contains("blend_net"));
}

/// A coarsened net's face (row PF2287) is written as `blend_coarse`, its certified net and its
/// reserve, and reads back to the bit, placed or not, with its coarse net and bound.
#[test]
fn a_coarse_blend_face_round_trips() {
    let fine = chord_rim()
        .to_nurbs(
            Extent1d::new(0.0, 1.2).unwrap(),
            1e-6,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    for reserve in [0.0, 0.1e-6, 1.0] {
        let net = fine.coarsened(reserve);
        assert_eq!(net.reserve(), Some(reserve));
        if reserve < 1.0 {
            assert!(
                net.removed() > 0.0 && net.net() != net.hermite(),
                "{} {:?}",
                fine.spans().len(),
                fine.bound()
            );
        }
        let place = Affine::translation(Vec3::new(1.0, 2.0, 3.0));
        for face in [
            face_of(net.clone(), &Affine::IDENTITY),
            face_of(net, &place),
        ] {
            face_round_trips(&face);
            assert!(txt(&face).starts_with("blend_coarse"));
        }
    }
}

/// Coarsened faces of a round along the mitre of two equal rims, written before such a spine
/// was certified on the rims' normal angle: the first spine is the offsets' own intersection,
/// which that certificate now takes, the second is stretched by a fifth and is not. The third
/// number is the bound the writer gave.
const BEFORE_THE_MITRE_CHART: [(&str, u64); 2] = [
    (
        include_str!("data/blend_mitre_four_foot.txt"),
        0x3ea0_66b2_e70d_96bf,
    ),
    (
        include_str!("data/blend_mitre_four_foot_stretched.txt"),
        0x3e8b_5631_a789_582b,
    ),
];

/// A coarsened mitre written before the normal-angle certificate reads to the bit, with the
/// coarse net and the bound its writer had, and is refused with an interior control point of
/// its certified net moved past the allowance.
#[test]
fn a_mitre_written_before_the_angle_certificate_reads_as_written() {
    for (text, bound) in BEFORE_THE_MITRE_CHART {
        let s: Surface = from_txt(text).unwrap();
        assert_eq!(txt(&s), text);
        let Surface::Procedural(p) = &s else {
            panic!("not a procedural face");
        };
        let Definition::Blend(face) = p.definition() else {
            panic!("not a blend face");
        };
        let net = face.base();
        assert!(net.removed() > 0.0 && net.net() != net.hermite());
        assert_eq!(net.bound().map(f64::to_bits), Some(bound));
        face_round_trips(&s);
        let h = net.hermite();
        let (rows, cols) = (h.points().nrows(), h.points().ncols());
        let mut pts = h.points().clone().into_points();
        pts[cols + 1][2] += 10. * net.tolerance();
        let moved = NurbsSurface::new(
            h.knot_vector(ParamAxis::U).clone(),
            h.knot_vector(ParamAxis::V).clone(),
            Net::new(rows, cols, pts).unwrap(),
            h.weights().cloned(),
        )
        .unwrap();
        let got = BlendNet::from_parts(NetParts {
            blend: net.blend().clone(),
            tolerance: net.tolerance(),
            fit: net.fit(),
            joints: net.joints().to_vec(),
            claims: net.spans().iter().map(|s| s.proof().into()).collect(),
            net: moved,
            revolved: net.revolved_run(),
            reserve: net.reserve(),
        });
        assert!(matches!(got, Err(NetError::NotProved { .. })), "{got:?}");
    }
}
