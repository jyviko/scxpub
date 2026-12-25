// Written for solidcorex. Apache-2.0.
//! One assembly with every record the writer has (PF8600): written, read back into the writer's
//! own input, and written again as the same records ([`same_file`]). A record one of the two sides
//! loses, changes or puts on another item makes the second file another one.

use super::pmi::{cylinders, every_kind, plane};
use super::same_file::differences;
use super::*;
use scx_brep::FaceId;
use scx_num::math::Affine;
use scx_step::attributes::{self, Item, Limits, On as AttributeOn, Reason, Value};
use scx_step::pmi::{On, Pmi, on_bodies, read as read_pmi};
use scx_step::write::Attribute;

/// A body as the writer takes it, with what it borrows.
struct OwnBody {
    name: String,
    body: Brep,
    colour: Option<Colour>,
    faces: Vec<(FaceId, Colour)>,
    layer: String,
    material: Option<Material>,
    named: Vec<(FaceId, String)>,
    attributes: Vec<(FaceId, OwnAttribute)>,
}

/// A user attribute: its name, its value and its group.
#[derive(Clone)]
struct OwnAttribute(String, Value, String);

impl OwnAttribute {
    fn given(&self) -> Attribute<'_> {
        Attribute {
            group: &self.2,
            ..Attribute::new(&self.0, self.1.clone())
        }
    }
}

/// A child: a part, its placement, its name, its designator, its attributes and its own material.
struct OwnChild {
    part: usize,
    placement: Frame,
    name: String,
    designator: String,
    attributes: Vec<OwnAttribute>,
    material: Option<Material>,
}

/// A part likewise.
struct OwnPart {
    name: String,
    part_number: String,
    revision: String,
    description: String,
    bodies: Vec<OwnBody>,
    children: Vec<OwnChild>,
    pmi: Pmi<On>,
    attributes: Vec<OwnAttribute>,
}

fn write_all(parts: &[OwnPart]) -> String {
    let mut names = Vec::new();
    for (part, p) in parts.iter().enumerate() {
        for (body, b) in p.bodies.iter().enumerate() {
            names.extend(b.named.iter().map(|(face, name)| FaceName {
                part,
                body,
                face: *face,
                name: name.clone(),
            }));
        }
    }
    let on_faces: Vec<Vec<Vec<(FaceId, Attribute<'_>)>>> = parts
        .iter()
        .map(|p| {
            let of = p.bodies.iter().map(|b| &b.attributes);
            of.map(|l| l.iter().map(|(f, a)| (*f, a.given())).collect())
                .collect()
        })
        .collect();
    let parts: Vec<Part<'_>> = parts
        .iter()
        .zip(&on_faces)
        .map(|(p, on_faces)| Part {
            name: &p.name,
            part_number: &p.part_number,
            revision: &p.revision,
            description: &p.description,
            bodies: p
                .bodies
                .iter()
                .zip(on_faces)
                .map(|(b, on_faces)| Body {
                    colour: b.colour.as_ref(),
                    faces: &b.faces,
                    layer: &b.layer,
                    material: b.material.as_ref(),
                    face_attributes: on_faces,
                    ..Body::new(&b.name, &b.body)
                })
                .collect(),
            children: p
                .children
                .iter()
                .map(|c| Child {
                    name: &c.name,
                    reference_designator: &c.designator,
                    attributes: c.attributes.iter().map(OwnAttribute::given).collect(),
                    material: c.material.as_ref(),
                    ..Child::new(c.part, c.placement)
                })
                .collect(),
            pmi: p.pmi.clone(),
            attributes: p.attributes.iter().map(OwnAttribute::given).collect(),
        })
        .collect();
    let opts = WriteOptions::default().named("machine").naming_faces(names);
    let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(w.omitted, []);
    w.into_parts().0.text
}

/// A machine: a plate, and twice a unit of the same plate and of a group of a block and two
/// pins, once turned a quarter about z and once laid over. The plate has a part number, a
/// revision, a colour, a green hole, a named top and a layer it shares with the block; every
/// kind of PMI is on the group, whose pins are of two materials. The plate has a description and
/// attributes, on itself, on its top and on one of its places, which has a designator and is of
/// another material. So is one of the group, in the unit that is placed twice.
fn machine() -> Vec<OwnPart> {
    let own = |name: &str, body: Brep| OwnBody {
        name: name.to_owned(),
        body,
        colour: None,
        faces: vec![],
        layer: String::new(),
        material: None,
        named: vec![],
        attributes: vec![],
    };
    let part = |name: &str, bodies, children| OwnPart {
        name: name.to_owned(),
        part_number: String::new(),
        revision: String::new(),
        description: String::new(),
        bodies,
        children,
        pmi: Pmi::default(),
        attributes: vec![],
    };
    let child = |part, placement, name: &str| OwnChild {
        part,
        placement,
        name: name.to_owned(),
        designator: String::new(),
        attributes: vec![],
        material: None,
    };
    let said = |name: &str, value, group: &str| OwnAttribute(name.into(), value, group.into());
    let of = |name: &str, density| Material {
        name: name.to_owned(),
        density,
    };
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);

    let hole = scx_make::cylinder(
        &at([20.0, 10.0, -1.0]),
        mm(4.0),
        mm(8.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let slab = block([0.0; 3], [60.0, 30.0, 5.0]);
    let slab = run(|cx| boolean(&slab, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let mut plate = own("Plate body", slab);
    plate.colour = Some(Colour::new([1.0, 0.0, 0.0], 0.25, "Signal").unwrap());
    let green = Colour::opaque([0.0, 0.5, 0.0]).unwrap();
    plate.faces = vec![(cylinders(&plate.body)[0].1, green)];
    plate.layer = "Sheets".to_owned();
    plate.material = Some(of("Steel", 7.85));
    let top = plane(&plate.body, 2, 5.0);
    plate.named = vec![(top, "Top".to_owned())];
    plate.attributes = vec![(top, said("finish", Value::Text("ground".into()), ""))];

    let (bodies, pmi) = every_kind();
    let mut group: Vec<OwnBody> = ["Block", "Pin 1", "Pin 2"]
        .into_iter()
        .zip(bodies)
        .map(|(name, body)| own(name, body))
        .collect();
    group[0].layer = "Sheets".to_owned();
    group[1].material = Some(of("Steel", 7.85));
    group[2].material = Some(of("Brass", 8.5));

    let mut parts = vec![
        part(
            "Machine",
            vec![],
            vec![
                child(2, at([0.0, 0.0, 100.0]), "low plate"),
                child(1, frame([200.0, 0.0, 0.0], z, y), "turned"),
                child(1, frame([0.0, 300.0, 0.0], x, y), "laid"),
            ],
        ),
        part(
            "Unit",
            vec![],
            vec![
                child(2, at([0.0, 0.0, 20.0]), "its plate"),
                child(3, frame([5.0, 6.0, 7.0], z, y), "its group"),
            ],
        ),
        part("Plate", vec![plate], vec![]),
        part("Group", group, vec![]),
    ];
    (parts[2].part_number, parts[2].revision) = ("P-100".to_owned(), "B".to_owned());
    parts[2].description = "Base plate".to_owned();
    parts[2].attributes = vec![
        said("drawing", Value::Text("D-7".into()), "Papers"),
        said("pieces", Value::Integer(3), ""),
    ];
    parts[0].children[0].designator = "PL1".to_owned();
    parts[0].children[0].attributes = vec![said("checked", Value::Boolean(true), "")];
    parts[0].children[0].material = Some(of("Zinc", 7.14));
    parts[1].children[1].material = Some(of("Iron", 7.87));
    parts[3].pmi = pmi;
    parts
}

fn placed(tree: &scx_step::ProductTree, instance: usize) -> Affine {
    *tree.instances[instance].world.placed().unwrap()
}

/// What `text` holds, as the writer's input: every part, with what the crate's readers find on
/// its items.
fn read_all(text: &str) -> (Vec<OwnPart>, Import) {
    let (ex, imp) = read_back(text);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    // Nothing to say, so no unit taken on trust: neither the geometry's nor a property's.
    let report = &imp.read.report;
    assert_eq!(
        (&report.warnings[..], &report.assumed[..]),
        (&[][..], &[][..])
    );
    let look = presentation(&ex);
    let colour = |item: u64| {
        let s = look.styles.get(&item)?;
        let name = s.name.clone().unwrap_or_default();
        Some(Colour::new(s.colour, s.opacity.unwrap_or(1.0), name).unwrap())
    };
    let materials = material::read(&ex);
    let of_places = material::occurrences(&ex);
    let pmi = on_bodies(&read_pmi(&ex), &imp.built);
    assert_eq!((pmi.skipped, pmi.partial), (vec![], vec![]));
    let parts = pmi.parts;
    let read = attributes::read(&ex, &Limits::default());
    let lost = |l: &&attributes::LeftOut| l.reason != Reason::Material;
    assert_eq!(read.left_out.iter().find(lost), None);
    let said_of = |on: &AttributeOn| -> Vec<OwnAttribute> {
        let of = read.attributes.iter().filter(|a| a.on == *on);
        of.map(own_attribute).collect()
    };

    let tree = &imp.read.products;
    let own = (0..tree.parts.len()).map(|k| {
        let p = &tree.parts[k];
        let instance = tree.instances.iter().position(|i| i.part == k).unwrap();
        // The part's bodies, as indices into the bodies built.
        let built: Vec<usize> = tree
            .bodies_of(instance)
            .map(|b| imp.built.iter().position(|x| x.entity == b.body).unwrap())
            .collect();
        let bodies = built.iter().map(|&i| {
            let b = &imp.built[i];
            let stated = materials.iter().find(|m| match &m.target {
                Target::Definition(d) => *d == p.definition,
                Target::Items { items, .. } => items.contains(&b.entity),
            });
            let layer = look.layers.iter().find(|l| l.items.contains(&b.entity));
            OwnBody {
                name: b.name.clone(),
                body: b.body.clone(),
                colour: colour(b.entity),
                faces: b
                    .faces
                    .iter()
                    .filter_map(|(id, f)| Some((*f, colour(*id)?)))
                    .collect(),
                layer: layer.map(|l| l.name.clone()).unwrap_or_default(),
                material: stated.map(|m| Material {
                    name: m.name.clone().unwrap(),
                    density: m.density.unwrap(),
                }),
                named: b
                    .faces
                    .iter()
                    .map(|(id, f)| (*f, get(&ex, *id).params()[0].as_str().unwrap().to_owned()))
                    .collect(),
                attributes: read
                    .attributes
                    .iter()
                    .filter_map(|a| {
                        let AttributeOn::Shape { items, .. } = &a.on else {
                            return None;
                        };
                        let on = |(id, _): &&(u64, FaceId)| items.contains(&Item::Face(*id));
                        Some((b.faces.iter().find(on)?.1, own_attribute(a)))
                    })
                    .collect(),
            }
        });
        let own_pmi = parts
            .iter()
            .find(|q| rid(&get(&ex, q.shape).params()[2]) == p.definition);
        let pmi = own_pmi.map_or_else(Pmi::default, |q| {
            assert_eq!(q.left, []);
            let (own, _) = q.pmi.map(|o: &On| -> Result<Vec<On>, ()> {
                let body = built.iter().position(|i| *i == o.body).unwrap();
                Ok(vec![On { body, item: o.item }])
            });
            own
        });
        let back = placed(tree, instance).inverse().unwrap();
        let children = tree
            .instances
            .iter()
            .enumerate()
            .filter(|(_, i)| i.parent == Some(instance))
            .map(|(n, i)| {
                let a = back * placed(tree, n);
                let o = a.translation_part();
                let f = frame([o.x, o.y, o.z], arr(a.z_axis()), arr(a.x_axis()));
                let by = i.by.as_ref().unwrap();
                let own = of_places.iter().find(|m| m.occurrence == by.entity);
                OwnChild {
                    part: i.part,
                    placement: f,
                    name: by.name.clone(),
                    designator: by.reference_designator.clone().unwrap_or_default(),
                    attributes: said_of(&AttributeOn::Occurrence(by.entity)),
                    material: own.map(|m| Material {
                        name: m.name.clone().unwrap(),
                        density: m.density.unwrap(),
                    }),
                }
            })
            .collect();
        OwnPart {
            name: p.name.clone(),
            part_number: p.part_number.clone(),
            revision: p.revision.clone(),
            description: p.product_description.clone(),
            bodies: bodies.collect(),
            children,
            pmi,
            attributes: said_of(&AttributeOn::Part(p.definition)),
        }
    });
    (own.collect(), imp)
}

fn own_attribute(a: &attributes::Attribute) -> OwnAttribute {
    let group = a.group.as_deref().unwrap_or_default();
    OwnAttribute(a.name.to_string(), a.value.clone(), group.to_owned())
}

/// `v` with no negative zero, which would be another text.
fn arr(v: Vec3) -> V {
    [v.x + 0.0, v.y + 0.0, v.z + 0.0]
}

/// The machine's file says all of it: read back and written again it is the same records, and its
/// bodies stand where the placements put them, by hand.
#[test]
fn an_assembly_with_every_record_reads_back_and_writes_the_same_records() {
    let text = write_all(&machine());
    let (parts, imp) = read_all(&text);
    let again = write_all(&parts);
    let ex = |text: &str| parse(text).unwrap().exchange;
    assert_eq!(differences(&ex(&text), &ex(&again)), Vec::<String>::new());
    // With every line at unit speed the bytes are the same too.
    assert_eq!(write_all(&read_all(&again).0), again);

    // The plate three times and the group's three bodies twice.
    let tree = &imp.read.products;
    assert_eq!((imp.built.len(), tree.placed.len()), (4, 9));
    // The plate's corner (60, 30, 5): lifted by 100; in the unit it is (60, 30, 25), which the
    // quarter turn about z takes to (200 - 30, 60, 25), and laying the unit over (its z along x,
    // its x along y, so its y along z) to (25, 300 + 60, 30).
    let plate = imp.built.iter().find(|b| b.name == "Plate body").unwrap();
    let mut corners: Vec<V> = tree
        .placements_of(plate.entity)
        .map(|p| {
            let c = p
                .world
                .placed()
                .unwrap()
                .apply(Point3::new(60.0, 30.0, 5.0));
            [c.x, c.y, c.z]
        })
        .collect();
    corners.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let by_hand = [
        [25.0, 360.0, 30.0],
        [60.0, 30.0, 105.0],
        [170.0, 60.0, 25.0],
    ];
    for (c, h) in corners.iter().zip(by_hand) {
        assert!((0..3).all(|i| (c[i] - h[i]).abs() < 1e-9), "{c:?} {h:?}");
    }
    assert_eq!(corners.len(), 3);
}
