// Written for solidcorex.
//! An assembly whose placements are listed in representations plainly linked to the two its
//! relationship names, with the two items of the `ITEM_DEFINED_TRANSFORMATION` in the order
//! ISO 10303-43 asks and crossed, as some programs write them. Read either way, `item_1` is the
//! part's origin and `item_2` the assembly's placement, (50, 0, 0): the part stands at x = 50, not
//! at -50.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::fmt::Write as _;

use scx_p21::error::{EntityCause, InvalidValue};
use scx_p21::part42::geom::Placement;
use scx_p21::product::{Frame, ProductStructure, Transformation, read};
use scx_p21::{P21Error, parse};

/// What every file here holds: millimetres (#20), a solid (#101) whose shell is empty (the product
/// structure does not read topology), the part's origin #1, the assembly's placement #2 at
/// x = 50 and its own origin #3; the assembly Top (#50, its shape #54), the part (#70, #74) and
/// the use of the part in Top (#90, its shape #91).
const BASE: &str = "\
#8=PRODUCT_DEFINITION_CONTEXT('part definition',#9,'design');\n\
#9=APPLICATION_CONTEXT('');\n\
#20=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#21,#22))REPRESENTATION_CONTEXT('',''));\n\
#21=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n\
#22=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n\
#100=CLOSED_SHELL('',());\n#101=MANIFOLD_SOLID_BREP('Cube',#100);\n\
#1=AXIS2_PLACEMENT_3D('',#11,$,$);\n#11=CARTESIAN_POINT('',(0.,0.,0.));\n\
#2=AXIS2_PLACEMENT_3D('',#12,$,$);\n#12=CARTESIAN_POINT('',(50.,0.,0.));\n\
#3=AXIS2_PLACEMENT_3D('',#13,$,$);\n#13=CARTESIAN_POINT('',(0.,0.,0.));\n\
#51=PRODUCT('Top','Top','',());\n#53=PRODUCT_DEFINITION_FORMATION('','',#51);\n\
#50=PRODUCT_DEFINITION('design','',#53,#8);\n#54=PRODUCT_DEFINITION_SHAPE('','',#50);\n\
#71=PRODUCT('Part','Part','',());\n#73=PRODUCT_DEFINITION_FORMATION('','',#71);\n\
#70=PRODUCT_DEFINITION('design','',#73,#8);\n#74=PRODUCT_DEFINITION_SHAPE('','',#70);\n\
#90=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','Part:1','',#50,#70,$);\n\
#91=PRODUCT_DEFINITION_SHAPE('','',#90);\n";

/// The two items as ISO 10303-43 asks: `transform_item_1` in `rep_1`, the part's.
const IN_ORDER: (u64, u64) = (1, 2);
const CROSSED: (u64, u64) = (2, 1);

fn structure(data: &str) -> ProductStructure {
    let t = format!(
        "ISO-10303-21;\nHEADER;FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{BASE}{data}ENDSEC;\nEND-ISO-10303-21;\n"
    );
    match parse(&t) {
        Ok(p) => read(&p.exchange).unwrap(),
        Err(e) => panic!("{}\n{t}", e.one_line()),
    }
}

fn list(ids: &[u64]) -> String {
    let ids: Vec<String> = ids.iter().map(|i| format!("#{i}")).collect();
    ids.join(",")
}

/// `SHAPE_REPRESENTATION` #`id` listing `items`.
fn rep(id: u64, items: &[u64]) -> String {
    format!("#{id}=SHAPE_REPRESENTATION('',({}),#20);\n", list(items))
}

/// Relationship #`id` without a transformation.
fn plain(id: u64, a: u64, b: u64) -> String {
    format!("#{id}=SHAPE_REPRESENTATION_RELATIONSHIP('','',#{a},#{b});\n")
}

/// The part's shape #170 placed in Top's #160 by `items` (relationship #93, #92 its operator).
fn placed(items: (u64, u64)) -> String {
    format!(
        "#162=SHAPE_DEFINITION_REPRESENTATION(#54,#160);\n\
#172=SHAPE_DEFINITION_REPRESENTATION(#74,#170);\n\
#92=ITEM_DEFINED_TRANSFORMATION('','',#{},#{});\n\
#93=(REPRESENTATION_RELATIONSHIP('','',#170,#160)REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#92)SHAPE_REPRESENTATION_RELATIONSHIP());\n\
#94=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#93,#91);\n",
        items.0, items.1
    )
}

fn at(x: f64) -> Frame {
    Frame::Placement(Placement {
        origin: [x, 0.0, 0.0],
        axis: None,
        ref_direction: None,
    })
}

/// The part of `shapes` stands at x = 50, its items written in order or crossed, nothing left
/// out.
#[track_caller]
fn stands_at_50(shapes: &str) {
    for items in [IN_ORDER, CROSSED] {
        let s = structure(&format!("{shapes}{}", placed(items)));
        assert_eq!(s.left_out, []);
        let link = s.links.iter().find(|l| l.entity == 93).unwrap();
        assert_eq!(
            link.transformation,
            Some(Transformation::Items {
                entity: 92,
                item_1: at(0.0),
                item_2: at(50.0),
            }),
            "items {items:?}"
        );
    }
}

/// Both products name an empty representation, and the one plainly linked to it lists the
/// placements, whichever of the two the link names first.
#[test]
fn items_listed_only_in_linked_representations() {
    let reps = rep(160, &[]) + &rep(161, &[3, 2]) + &rep(170, &[]) + &rep(171, &[101, 1]);
    stands_at_50(&(reps.clone() + &plain(180, 160, 161) + &plain(181, 170, 171)));
    stands_at_50(&(reps.clone() + &plain(180, 161, 160) + &plain(181, 171, 170)));
    // One item listed says enough.
    stands_at_50(&(reps.clone() + &plain(180, 160, 161)));
    stands_at_50(&(reps + &plain(181, 170, 171)));
}

/// The link leads on from one representation to the next.
#[test]
fn items_listed_two_links_away() {
    stands_at_50(
        &(rep(160, &[])
            + &rep(161, &[])
            + &rep(1620, &[3, 2])
            + &rep(170, &[])
            + &rep(171, &[101, 1])
            + &plain(180, 1620, 161)
            + &plain(181, 160, 161)
            + &plain(182, 171, 170)),
    );
}

/// The placement of `shapes` with `items` is left out, as no list says which item is the part's:
/// neither read as written nor crossed.
#[track_caller]
fn is_unclear(shapes: &str, items: (u64, u64)) {
    let s = structure(&format!("{shapes}{}", placed(items)));
    assert!(s.links.iter().all(|l| l.entity != 93), "items {items:?}");
    let why = P21Error::entity(92, EntityCause::Invalid(InvalidValue::ItemOrder)).within(93);
    assert!(s.left_out.contains(&why), "{:?}", s.left_out);
    assert_eq!(s.occurrences[0].placements, []);
}

/// The origin the two products share is listed on both sides and says nothing: the assembly's
/// placement decides.
#[test]
fn an_origin_listed_on_both_sides_says_nothing() {
    let linked = plain(180, 160, 161) + &plain(181, 170, 171);
    let part = rep(170, &[]) + &rep(171, &[101, 1]);
    stands_at_50(&(rep(160, &[]) + &rep(161, &[1, 2]) + &part + &linked));
    // Listed by the assembly's own representation: that alone would read as the wrong side.
    stands_at_50(&(rep(160, &[1]) + &rep(161, &[2]) + &part + &linked));
}

/// Both sides list both items, so the sides say nothing; the two representations the relationship
/// names have one each, and they decide.
#[test]
fn items_listed_on_both_sides_are_told_apart_by_the_named_representations() {
    let linked = plain(180, 170, 171) + &plain(181, 160, 161);
    stands_at_50(
        &(rep(170, &[101, 1]) + &rep(160, &[3, 2]) + &rep(171, &[2]) + &rep(161, &[1]) + &linked),
    );
}

/// The sides leave it open and the named representations list one of the items only, an origin both
/// products use, perhaps. Items that then look crossed are not guessed at, whichever of the
/// two is the wrong guess; items that look as ISO 10303-43 has them are read so.
#[test]
fn an_order_no_list_tells_is_left_out() {
    let linked = plain(180, 170, 171) + &plain(181, 160, 161);
    // The part's own representation lists its origin.
    let part = rep(170, &[101, 1]) + &rep(171, &[2]) + &rep(160, &[]) + &rep(161, &[1, 2]);
    is_unclear(&(part.clone() + &linked), CROSSED);
    // The assembly's lists the same origin, and the file is in order.
    let assembly = rep(170, &[101]) + &rep(171, &[1, 2]) + &rep(160, &[1]) + &rep(161, &[2]);
    is_unclear(&(assembly + &linked), IN_ORDER);
    // The assembly's placement is listed nowhere.
    let nowhere = rep(170, &[]) + &rep(171, &[101, 1]) + &rep(160, &[1]) + &rep(161, &[]);
    is_unclear(&(nowhere + &linked), IN_ORDER);
    let s = structure(&format!("{part}{linked}{}", placed(IN_ORDER)));
    assert_eq!(s.left_out, []);
    let link = s.links.iter().find(|l| l.entity == 93).unwrap();
    let Some(Transformation::Items { item_1, item_2, .. }) = &link.transformation else {
        panic!("{link:?}");
    };
    assert_eq!((item_1, item_2), (&at(0.0), &at(50.0)));
}

/// A linked representation may have other units than the one the relationship names. An item's
/// lengths are in the units of the one that lists it: 50 in metres is x = 50000. Where the
/// named one lists it too, its own hold; where the linked one names no unit, the named one's.
#[test]
fn an_items_lengths_are_in_the_units_of_the_representation_that_lists_it() {
    let metres = "#30=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#31,#22))REPRESENTATION_CONTEXT('',''));\n\
#31=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));\n\
#32=REPRESENTATION_CONTEXT('','');\n";
    let linked = plain(180, 160, 161) + &plain(181, 170, 171);
    let part = rep(170, &[]) + &rep(171, &[101, 1]);
    for (own, context, x) in [
        (&[3][..], 30, 50_000.0),
        (&[3, 2], 30, 50.0),
        (&[3], 32, 50.0),
    ] {
        let other = format!("#161=SHAPE_REPRESENTATION('',(#2),#{context});\n");
        for items in [IN_ORDER, CROSSED] {
            let shapes = format!("{metres}{part}{}{other}{linked}", rep(160, own));
            let s = structure(&format!("{shapes}{}", placed(items)));
            let link = s.links.iter().find(|l| l.entity == 93).unwrap();
            assert_eq!(
                link.transformation,
                Some(Transformation::Items {
                    entity: 92,
                    item_1: at(0.0),
                    item_2: at(x),
                }),
                "own {own:?} context #{context} items {items:?}"
            );
        }
    }
}

/// Links that run in a ring, twice between the same two or from one representation to itself
/// make one group.
#[test]
fn representations_linked_in_a_ring() {
    let part = rep(170, &[]) + &rep(171, &[101, 1]) + &plain(180, 170, 171) + &plain(181, 171, 170);
    stands_at_50(
        &(rep(160, &[])
            + &rep(161, &[])
            + &rep(163, &[3, 2])
            + &plain(182, 160, 161)
            + &plain(183, 161, 163)
            + &plain(184, 163, 160)
            + &plain(185, 163, 163)
            + &part),
    );
    // A ring of 20000, the placement listed half way round.
    const N: u64 = 20_000;
    let mut ring = rep(160, &[]) + &part;
    let id = |k: u64| {
        if k.is_multiple_of(N) {
            160
        } else {
            1000 + k % N
        }
    };
    for k in 0..N {
        if k > 0 {
            ring += &rep(id(k), if k == N / 2 { &[2] } else { &[] });
        }
        let _ = write!(ring, "{}", plain(100_000 + k, id(k + 1), id(k)));
    }
    stands_at_50(&ring);
}

/// A relationship that places a component says nothing of one shape, though it has no
/// transformation: another use of the part placed by one does not join the two sides.
#[test]
fn a_placing_relationship_joins_no_sides() {
    let second = "#95=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','Part:2','',#50,#70,$);\n\
#96=PRODUCT_DEFINITION_SHAPE('','',#95);\n\
#97=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#98,#96);\n";
    stands_at_50(
        &(rep(160, &[])
            + &rep(161, &[3, 2])
            + &rep(170, &[])
            + &rep(171, &[101, 1])
            + &plain(180, 160, 161)
            + &plain(181, 170, 171)
            + second
            + &plain(98, 170, 160)),
    );
}

/// A plain link between the assembly's representation and the part's own does not make the two
/// one shape: a relationship places one in the other. What each side lists still says whose an
/// item is, also in the representations linked to it.
#[test]
fn a_plain_link_beside_the_placement_joins_no_sides() {
    let beside = plain(180, 160, 170);
    stands_at_50(&(rep(160, &[3, 2]) + &rep(170, &[101, 1]) + &beside));
    let linked = plain(181, 161, 160) + &plain(182, 170, 171) + &plain(183, 170, 160);
    let part = rep(170, &[]) + &rep(171, &[101, 1]);
    stands_at_50(&(rep(160, &[]) + &rep(161, &[3, 2]) + &part + &linked));
    // The assembly's own representation lists the origin they share, the linked ones the rest.
    stands_at_50(&(rep(160, &[1]) + &rep(161, &[2]) + &part + &linked));
}

/// Where links join the two sides by way of a third representation, the two the relationship
/// names are asked alone.
#[test]
fn sides_joined_through_another_are_asked_alone() {
    stands_at_50(
        &(rep(160, &[3, 2])
            + &rep(170, &[101, 1])
            + &rep(171, &[])
            + &plain(180, 160, 171)
            + &plain(181, 171, 170)),
    );
}
