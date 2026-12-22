// Written for solidcorex. Apache-2.0.
//! [`read`]: the sections of a file to a [`Drawing`].

use std::collections::BTreeMap;

use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;

use crate::convert::{Fields, Outcome, Vertices, convert};
use crate::error::{DxfError, Malformed};
use crate::model::{
    Block, Blocks, Drawing, Entity, LayerId, RawGroup, RawValue, SkipReason, Skipped,
};
use crate::reader::{Item, Reader};
use crate::text::{CodePage, RawName};
use crate::tokens::{Group, Value};
use crate::units::Units;

/// The layer a record is on when it names none (the format's default).
const DEFAULT_LAYER: &[u8] = b"0";

/// The items of a [`Reader`], one of which may be put back.
struct Cursor<'a> {
    reader: Reader<'a>,
    peeked: Option<(Item<'a>, u64)>,
}

impl<'a> Cursor<'a> {
    fn next(
        &mut self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Item<'a>, u64)>, DxfError> {
        if let Some(p) = self.peeked.take() {
            return Ok(Some(p));
        }
        let line = self.reader.tokens().line();
        Ok(self.reader.next_item(budget, stop)?.map(|i| (i, line)))
    }

    /// The next record's kind and line, its other groups in `buf`; `None` at the section's end.
    fn record(
        &mut self,
        buf: &mut Vec<Group<'a>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(&'a [u8], u64)>, DxfError> {
        buf.clear();
        let Some((Item::Group(first), line)) = self.next(budget, stop)? else {
            return Ok(None);
        };
        if first.code != 0 {
            return Err(DxfError::malformed(
                line,
                Malformed::GroupOutsideRecord { code: first.code },
            ));
        }
        let Value::Text(kind) = first.value else {
            return Err(DxfError::malformed(line, Malformed::WrongType { code: 0 }));
        };
        loop {
            match self.next(budget, stop)? {
                Some((Item::Group(g), _)) if g.code != 0 => buf.push(g),
                Some(other) => {
                    self.peeked = Some(other);
                    break;
                }
                None => break,
            }
        }
        Ok(Some((kind, line)))
    }
}

/// The layer names in order of first use; names are the same layer when they differ only in
/// ASCII case.
struct Layers {
    names: Vec<RawName>,
    index: BTreeMap<Vec<u8>, u32>,
    /// The last name seen and its id: a drawing's entities come in layer runs.
    last: (Vec<u8>, u32),
}

impl Layers {
    fn new() -> Self {
        let mut l = Self {
            names: Vec::new(),
            index: BTreeMap::new(),
            last: (Vec::new(), 0),
        };
        l.intern(DEFAULT_LAYER);
        l
    }

    fn intern(&mut self, name: &[u8]) -> LayerId {
        if !self.names.is_empty() && self.last.0 == name {
            return LayerId(self.last.1);
        }
        let key = name.to_ascii_uppercase();
        let id = if let Some(&id) = self.index.get(&key) {
            id
        } else {
            let id = u32::try_from(self.names.len()).unwrap_or(u32::MAX);
            self.names.push(RawName(name.to_vec()));
            self.index.insert(key, id);
            id
        };
        self.last = (name.to_vec(), id);
        LayerId(id)
    }
}

struct State<'a> {
    layers: Layers,
    units: Option<Units>,
    version: Option<RawName>,
    code_page: Option<CodePage>,
    entities: Vec<Entity>,
    skipped: Vec<Skipped>,
    blocks: Blocks,
    block: Option<Block>,
    /// The groups of a sub-record, and the vertices' groups with where each starts.
    sub: Vec<Group<'a>>,
    vgroups: Vec<Group<'a>>,
    vstarts: Vec<usize>,
    /// The kind of each vertex and then `SEQEND`, for a polyline returned raw.
    vkinds: Vec<&'a [u8]>,
}

fn raw_record(kind: &[u8], groups: &[Group<'_>], out: &mut Vec<RawGroup>) {
    out.push(RawGroup {
        code: 0,
        value: RawValue::Text(kind.to_vec()),
    });
    out.extend(groups.iter().map(|g| RawGroup {
        code: g.code,
        value: match g.value {
            Value::Text(t) => RawValue::Text(t.to_vec()),
            Value::Int(i) => RawValue::Int(i),
            Value::Real(r) => RawValue::Real(r),
        },
    }));
}

/// Reads a DXF file (ASCII or binary) to a [`Drawing`].
///
/// - The entities of the `ENTITIES` section and of every block are read to geometry
///   ([`Geometry`](crate::Geometry)); a record that is not (text, hatches, a tilted extrusion,
///   ...) is returned raw, with why, in `skipped`. Nothing is dropped.
/// - `INSERT`s stay references ([`Geometry::Insert`](crate::Geometry::Insert));
///   [`Drawing::expand`] places them.
/// - Nothing is scaled; the drawing's [`Units`] are returned as read.
/// - Every group costs the `budget` as [`Tokens`](crate::Tokens) charges it, and no more:
///   the work of the rest is proportional to the groups. `stop` is looked at as the
///   tokenizer does.
///
/// # Errors
///
/// [`DxfError`] with the line: the file is not DXF (the tokenizer's and the sections'
/// causes), an entity record is not a valid entity ([`Malformed`]), the budget ran out or the
/// stop was set. A DWG file is [`Unsupported::Dwg`](crate::Unsupported::Dwg).
pub fn read(bytes: &[u8], budget: &mut Budget, stop: &Stop) -> Result<Drawing, DxfError> {
    let mut cur = Cursor {
        reader: Reader::new(bytes)?,
        peeked: None,
    };
    let mut st = State {
        layers: Layers::new(),
        units: None,
        version: None,
        code_page: None,
        entities: Vec::new(),
        skipped: Vec::new(),
        blocks: Blocks::default(),
        block: None,
        sub: Vec::new(),
        vgroups: Vec::new(),
        vstarts: Vec::new(),
        vkinds: Vec::new(),
    };
    let mut entities: Vec<Entity> = Vec::new();
    let mut skipped: Vec<Skipped> = Vec::new();
    while let Some((item, _)) = cur.next(budget, stop)? {
        let Item::Section(name) = item else { continue };
        match name {
            b"HEADER" => header(&mut cur, &mut st, budget, stop)?,
            b"BLOCKS" => blocks(&mut cur, &mut st, budget, stop)?,
            b"ENTITIES" => {
                records(&mut cur, &mut st, budget, stop, entity_record)?;
                entities.append(&mut st.entities);
                skipped.append(&mut st.skipped);
            }
            _ => {
                while let Some((item, _)) = cur.next(budget, stop)? {
                    if matches!(item, Item::EndSection) {
                        break;
                    }
                }
            }
        }
    }
    Ok(Drawing {
        units: st.units.unwrap_or(Units::Unitless),
        version: st.version,
        code_page: st.code_page,
        layers: st.layers.names,
        entities,
        skipped,
        blocks: st.blocks,
    })
}

/// `$ACADVER`, `$INSUNITS` and `$DWGCODEPAGE`; every other variable is passed over.
fn header<'a>(
    cur: &mut Cursor<'a>,
    st: &mut State<'a>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), DxfError> {
    let mut var: &[u8] = &[];
    while let Some((item, line)) = cur.next(budget, stop)? {
        let g = match item {
            Item::Group(g) => g,
            Item::EndSection => break,
            Item::Section(_) => continue,
        };
        let at = |m| DxfError::malformed(line, m);
        match (g.code, g.value) {
            (9, Value::Text(name)) => var = name,
            (9, _) => return Err(at(Malformed::WrongType { code: 9 })),
            (1, Value::Text(v)) if var == b"$ACADVER" => {
                if st.version.replace(RawName(v.to_vec())).is_some() {
                    return Err(at(Malformed::DuplicateGroup { code: 9 }));
                }
            }
            (3, Value::Text(v)) if var == b"$DWGCODEPAGE" => {
                if st.code_page.replace(CodePage::from_name(v)).is_some() {
                    return Err(at(Malformed::DuplicateGroup { code: 9 }));
                }
            }
            (70, Value::Int(v)) if var == b"$INSUNITS" => {
                if st.units.replace(Units::from_code(v)).is_some() {
                    return Err(at(Malformed::DuplicateGroup { code: 9 }));
                }
            }
            (1 | 3 | 70, _) if matches!(var, b"$ACADVER" | b"$DWGCODEPAGE" | b"$INSUNITS") => {
                return Err(at(Malformed::WrongType { code: g.code }));
            }
            _ => {}
        }
    }
    Ok(())
}

type RecordFn<'a> = fn(
    &mut Cursor<'a>,
    &mut State<'a>,
    &'a [u8],
    u64,
    &[Group<'a>],
    &mut Budget,
    &Stop,
) -> Result<(), DxfError>;

/// Calls `each` for every record of the section just opened.
fn records<'a>(
    cur: &mut Cursor<'a>,
    st: &mut State<'a>,
    budget: &mut Budget,
    stop: &Stop,
    each: RecordFn<'a>,
) -> Result<(), DxfError> {
    let mut buf: Vec<Group<'a>> = Vec::new();
    while let Some((kind, line)) = cur.record(&mut buf, budget, stop)? {
        each(cur, st, kind, line, &buf, budget, stop)?;
    }
    Ok(())
}

fn blocks<'a>(
    cur: &mut Cursor<'a>,
    st: &mut State<'a>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), DxfError> {
    records(cur, st, budget, stop, block_record)?;
    if st.block.is_some() {
        return Err(DxfError::malformed(
            cur.reader.tokens().line(),
            Malformed::BlockStructure,
        ));
    }
    Ok(())
}

fn block_record<'a>(
    cur: &mut Cursor<'a>,
    st: &mut State<'a>,
    kind: &'a [u8],
    line: u64,
    buf: &[Group<'a>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), DxfError> {
    let bad = |m| DxfError::malformed(line, m);
    match kind {
        b"BLOCK" => {
            if st.block.is_some() {
                return Err(bad(Malformed::BadBlock));
            }
            let f = Fields { groups: buf, line };
            let name = f.text_opt(2)?.ok_or_else(|| bad(Malformed::BadBlock))?;
            // The format's defaults: a base point at the origin, no flags.
            st.block = Some(Block {
                name: RawName(name.to_vec()),
                base: Point2::new(f.real_or(10, 0.0)?, f.real_or(20, 0.0)?),
                base_z: f.real_or(30, 0.0)?,
                flags: f.int_opt(70)?.unwrap_or(0),
                entities: Vec::new(),
                skipped: Vec::new(),
            });
            Ok(())
        }
        b"ENDBLK" => {
            let mut b = st
                .block
                .take()
                .ok_or_else(|| bad(Malformed::BlockStructure))?;
            b.entities = core::mem::take(&mut st.entities);
            b.skipped = core::mem::take(&mut st.skipped);
            if st.blocks.push(b) {
                Ok(())
            } else {
                Err(bad(Malformed::DuplicateBlock))
            }
        }
        _ if st.block.is_none() => Err(bad(Malformed::BlockStructure)),
        _ => entity_record(cur, st, kind, line, buf, budget, stop),
    }
}

/// The `VERTEX` records after a `POLYLINE` (into `st`), or the `ATTRIB` records after an
/// `INSERT` (returned raw), up to `SEQEND`.
fn sequence<'a>(
    cur: &mut Cursor<'a>,
    st: &mut State<'a>,
    kind: &[u8],
    line: u64,
    paper_space: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Skipped>, DxfError> {
    let mut attributes = Vec::new();
    loop {
        let mut sub = core::mem::take(&mut st.sub);
        let got = cur.record(&mut sub, budget, stop);
        let (k, l) = match got {
            Ok(Some(r)) => r,
            Ok(None) => {
                st.sub = sub;
                return Err(DxfError::malformed(line, Malformed::MissingSeqend));
            }
            Err(e) => {
                st.sub = sub;
                return Err(e);
            }
        };
        let mut done = false;
        let mut misplaced = false;
        match k {
            b"VERTEX" if kind == b"POLYLINE" => {
                st.vstarts.push(st.vgroups.len());
                st.vgroups.extend_from_slice(&sub);
                st.vkinds.push(k);
            }
            b"ATTRIB" if kind == b"INSERT" => {
                let mut groups = Vec::new();
                raw_record(k, &sub, &mut groups);
                attributes.push(Skipped {
                    kind: RawName(k.to_vec()),
                    line: l,
                    reason: SkipReason::NotCurve,
                    groups,
                    paper_space,
                });
            }
            b"SEQEND" => {
                st.vkinds.push(k);
                done = true;
            }
            _ => misplaced = true,
        }
        st.sub = sub;
        if misplaced {
            return Err(DxfError::malformed(l, Malformed::MissingSeqend));
        }
        if done {
            return Ok(attributes);
        }
    }
}

/// One entity record (a `POLYLINE` and an `INSERT` with attributes read their following
/// records first).
fn entity_record<'a>(
    cur: &mut Cursor<'a>,
    st: &mut State<'a>,
    kind: &'a [u8],
    line: u64,
    buf: &[Group<'a>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), DxfError> {
    let fields = Fields { groups: buf, line };
    let paper_space = fields.int_opt(67)? == Some(1);
    st.vgroups.clear();
    st.vstarts.clear();
    st.vkinds.clear();
    let followed = match kind {
        b"POLYLINE" => true,
        b"INSERT" => fields.int_opt(66)?.is_some_and(|v| v != 0),
        _ => false,
    };
    let attributes = if followed {
        sequence(cur, st, kind, line, paper_space, budget, stop)?
    } else {
        Vec::new()
    };
    let vertices = Vertices {
        groups: &st.vgroups,
        starts: &st.vstarts,
    };
    match convert(kind, &fields, &vertices)? {
        Outcome::Entity {
            geometry,
            elevation,
            thickness,
            normal,
            open_turn,
        } => {
            let layer = match fields.text_opt(8)? {
                Some(name) => st.layers.intern(name),
                None => LayerId(0),
            };
            st.entities.push(Entity {
                geometry,
                layer,
                elevation,
                thickness,
                normal,
                paper_space,
                line,
                open_turn,
            });
        }
        Outcome::Skip(reason) => {
            let mut groups = Vec::new();
            raw_record(kind, buf, &mut groups);
            if kind == b"POLYLINE" {
                let ends = st
                    .vstarts
                    .iter()
                    .skip(1)
                    .copied()
                    .chain(core::iter::once(st.vgroups.len()));
                for ((&s, e), k) in st.vstarts.iter().zip(ends).zip(&st.vkinds) {
                    raw_record(k, st.vgroups.get(s..e).unwrap_or_default(), &mut groups);
                }
                if let Some(k) = st.vkinds.last().filter(|k| **k == b"SEQEND") {
                    raw_record(k, &[], &mut groups);
                }
            }
            st.skipped.push(Skipped {
                kind: RawName(kind.to_vec()),
                line,
                reason,
                groups,
                paper_space,
            });
        }
    }
    st.skipped.extend(attributes);
    Ok(())
}
