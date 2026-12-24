// Written for solidcorex. Apache-2.0.
//! A unit whose records scx cannot read has no size, so a file in it is refused or read in the
//! units the caller assumes, and never read as millimetres or radians without a word
//! (scx#292). The file is a 20 x 30 x 10 block scx writes, with its units' records replaced;
//! the truth is 20 * 30 * 10 cubic length units.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_p21::parse;
use scx_p21::units::Units;
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{Import, MissingUnits, ReadOptions, StepError, import};

/// The length and plane angle units as scx writes them.
const MM: &str = "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))";
const RAD: &str = "(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))";

const LENGTH: MissingUnits = MissingUnits {
    length: true,
    angle: false,
};

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The block's file in millimetres and radians, with no validation properties: they state the
/// size once more, in units of their own.
fn block() -> String {
    let size = [20.0, 30.0, 10.0].map(Length::from_mm);
    let doc = Document::default();
    let body = scx_make::block(&Frame::WORLD, size, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let options = WriteOptions::default().without_validation();
    run(|cx| write_bodies("block", &[Body::new("block", &body)], &options, cx))
        .unwrap()
        .into_parts()
        .0
        .text
}

/// The block's file with the unit `old`, written once, replaced by `new`.
fn block_with(old: &str, new: &str) -> String {
    let text = block();
    assert_eq!(text.matches(old).count(), 1, "{old} in\n{text}");
    text.replace(old, new)
}

fn read(text: &str, opts: &ReadOptions) -> Result<Import, StepError> {
    let ex = parse(text).unwrap().exchange;
    run(|cx| import(&ex, opts, cx))
}

/// The volume of the file's one body.
fn volume_of(i: &Import) -> f64 {
    assert!(i.unbuilt.is_empty(), "{:?}", i.unbuilt);
    let [built] = i.built.as_slice() else {
        panic!("{} bodies", i.built.len());
    };
    assert_eq!(built.body.faces().len(), 6);
    volume(
        &built.body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn assert_volume(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{got} mm3 against {want}"
    );
}

/// What `text`'s import is refused for.
fn missing(text: &str) -> MissingUnits {
    let e = match read(text, &ReadOptions::default()) {
        Err(e) => e,
        Ok(i) => panic!(
            "read as {} mm3 with the report {:?}",
            volume_of(&i),
            i.read.report
        ),
    };
    assert_eq!((e.kind(), e.name()), (ErrorKind::Refused, "no_units"));
    match e {
        StepError::NoUnits { missing, .. } => missing,
        e => panic!("{e}"),
    }
}

/// The units the tests replace read as the file states them.
#[test]
fn a_block_in_readable_units_is_its_size() {
    let i = read(&block(), &ReadOptions::default()).unwrap();
    assert_volume(volume_of(&i), 6000.0);
    let metres = block_with(MM, "( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.) )");
    let i = read(&metres, &ReadOptions::default()).unwrap();
    assert_volume(volume_of(&i), 6000.0 * 1e9);
}

/// A length unit that states its size in a record scx does not know, in none, in a unit that
/// has no size of its own, or as a conversion of such a unit.
#[test]
fn a_length_unit_that_cannot_be_read_is_refused() {
    for unit in [
        "( LENGTH_UNIT() NAMED_UNIT(*) WIBBLE_UNIT($,.METRE.) )",
        "( LENGTH_UNIT() NAMED_UNIT(*) )",
        "( CONTEXT_DEPENDENT_UNIT('block') LENGTH_UNIT() NAMED_UNIT(*) )",
        "( CONVERSION_BASED_UNIT('INCH',#9001) LENGTH_UNIT() NAMED_UNIT(*) );\n\
         #9001=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#9002);\n\
         #9002=( LENGTH_UNIT() NAMED_UNIT(*) WIBBLE_UNIT(.MILLI.,.METRE.) )",
        // Not even known to be a length.
        "( CONVERSION_BASED_UNIT('INCH',#9001) LENGTH_UNIT() NAMED_UNIT(*) );\n\
         #9001=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#9002);\n\
         #9002=( NAMED_UNIT(*) WIBBLE_UNIT(.MILLI.,.METRE.) )",
    ] {
        assert_eq!(missing(&block_with(MM, unit)), LENGTH, "{unit}");
    }
}

/// The caller's way to read such a file: the units it assumes stand in, and the report says so.
#[test]
fn an_unreadable_length_unit_is_read_as_the_assumed_one_and_reported() {
    let text = block_with(MM, "( LENGTH_UNIT() NAMED_UNIT(*) WIBBLE_UNIT($,.METRE.) )");
    let metres = Units {
        len: 1000.0,
        ang: 1.0,
    };
    let i = read(&text, &ReadOptions::default().assuming_units(metres)).unwrap();
    assert_volume(volume_of(&i), 6000.0 * 1e9);
    let [assumed] = i.read.report.assumed.as_slice() else {
        panic!("{:?}", i.read.report);
    };
    assert_eq!((assumed.units, assumed.which), (metres, LENGTH));
}

/// The plane angle unit is read by the same rule.
#[test]
fn a_plane_angle_unit_that_cannot_be_read_is_refused() {
    let unit = "( NAMED_UNIT(*) PLANE_ANGLE_UNIT() WIBBLE_UNIT($,.RADIAN.) )";
    let angle = MissingUnits {
        length: false,
        angle: true,
    };
    assert_eq!(missing(&block_with(RAD, unit)), angle);
}
