# 100. AP242 semantic PMI in scx-step: write and read (PF2596)

Status: 12-10, slices 1 and 2 built (area-step-pmi-1-1, finished on area-step-pmi-2-1); slice 3
(area-step-pmi-3-1) reads the NIST structures the census skipped; slice 4 (area-step-pmi-3-2) adds
common datums; slice 5 (area-step-pmi-3-3) the dimensioning standard (ruling Q4); slice 6 (area-step-pmi-3-4) the
part-level validation properties; slice 12 (12-24) names what the reader does not keep. Source: SolidCraft main a3eca1c3c1. Row PF2596 (tier S, a SolidCraft swap blocker).

## What and where from

SolidCraft exports and imports semantic PMI: datum features, geometric tolerances with datum
frames, and dimensions (sizes, distances, angles, a counted diameter on a pattern of like holes),
each on the faces, edges and vertices an annotation names. solidcore (the kernel) has none, so no
ledger row moves. The code lives in SolidCraft's adapter, `kernel-solidcore` `step_out/pmi.rs`
(`write_pmi`) and `step_in/pmi.rs` (`step_read_pmi`), from SolidCraft commits 0e80eb9cab,
5f6d1a656e, 43f0edad13, 5726c3f6d1, faf0493a7b, 126b231b09, af69b261e4 and 6f169db211. Brett
ruled (12-09) that this code may come into scx. It is ported here.

## Crate placement

- **scx-step** (`scx_step::pmi` and the writer's `write/pmi.rs`): all generic AP242 semantic PMI
  entity writing and reading. This is the whole port.
- **No new helper crate.** Nothing in the port is special to SolidCraft. Finding the like holes of
  a counted diameter and measuring a dimension's current value both stay in SolidCraft. If they
  ever come into scx, they belong in a body-query crate (scx-bodyq), not in a STEP crate.
- **The records in modules of their own** (12-25, PR #445, scx issue 423): `pmi/datum.rs`, `tolerance.rs`,
  `dimension.rs`, `target.rs`, `standard.rs` and `part.rs` (`Pmi`, `Record`) hold them as plain data on
  scx-num alone; `scx_step::pmi` re-exports them, so every path is as before. The modules are private, and
  the lookups from an AP242 word to a value stay inside the crate. The PR made them a base crate,
  `scx-pmi-model`. D141 (issue 436): modules until a format other than STEP reads or writes PMI. For that
  move: `Count` and `Pmi::counts` are in `pmi/counts.rs` beside the reader of a file's counts, and the word
  lookups (`of`, `word`) become public. `On`, `Item`, `FileItem` and what `read` gives stay with STEP.
- **SolidCraft** (`crates/io` `step_pmi`): the mapping from an annotation to a `Pmi` record, and
  back.

## The port, in scx idiom

- **One typed value both ways.** `Pmi<I>` holds `Datum`, `Dimension` and `Tolerance` records.
  - The writer takes `Pmi<On>`, where `On` is a body index plus an `Item`: a face, edge, vertex,
    or the centre of a cylinder face. It is the field `Part::pmi` (ruling Q2); the empty default
    writes nothing and adds no work beyond one emptiness check per part.
  - `read(&Exchange)` gives each part's `Pmi<FileItem>`, keyed by the file's own entity ids. It
    lists what it skipped as typed `Skip`s.
  - `on_bodies(&read, &import.built)` (one part's `Pmi` before slice 12) carries the read PMI onto the imported bodies through
    `Built::faces/edges/vertices`. This replaces SolidCraft's geometric matching of edges and
    vertices, which was there only because solidcore's import gave no edge or vertex map.
- **Typed limits.** Deviations and an ISO 286 fit are one `Limits` enum, so a dimension cannot
  carry both.
- **Typed errors, all or nothing.** A record that does not write returns
  `WriteError::Pmi { part, record, cause: PmiCause }` (17 causes, each with a stable name), and
  nothing is written. The PMI is written inside the same `Writer` pass, so the export is not
  re-parsed and spliced as SolidCraft's was.
- **Assemblies.** PMI hangs on each part's own `PRODUCT_DEFINITION_SHAPE`, so assemblies work.
  SolidCraft refused anything but a single part.

## Schema fixes over the source (AP242 ed4 long form)

| Entity | SolidCraft wrote | Rule | scx writes |
|---|---|---|---|
| `DATUM` | the letters as its name (bug:step-pmi-datum-name) | WR4: name `''` | `''` |
| several faces of one feature | one `GISU` per face | IIRU UR2: one usage per (representation, aspect) | one `ITEM_IDENTIFIED_REPRESENTATION_USAGE` of the set |
| `DATUM_SYSTEM` | every system named `''` | UR1: (shape, name) unique | named by its references (`A\|B(L)\|C(M)`); equal systems shared |
| `DATUM_REFERENCE_COMPARTMENT` | description `''` | WR2: no description | `$` |
| `DIMENSIONAL_SIZE_WITH_DATUM_FEATURE` | `applies_to` written `*` (bug:step-pmi-applies-to-star) | not derived; WR1: `applies_to :=: SELF` | a reference to itself |
| `CENTRE_OF_SYMMETRY` | `.T.` | a derived aspect, not product-definitional | `.F.` |
| `CENTRE_OF_SYMMETRY` | the axis as supplemental geometry (`AXIS1_PLACEMENT` in a `CONSTRUCTIVE_GEOMETRY_REPRESENTATION`, with a usage) | RP 4.1 §5.1.4 (ruling Q3, the relationship alone, retired 12-22) | the same, beside the `SHAPE_ASPECT_DERIVING_RELATIONSHIP` |
| `CIRCULAR_RUNOUT_TOLERANCE` | a trailing `$` (an angle attribute) | the long form gives it no attribute of its own; NIST writes none | the inherited attributes only |
| `TOLERANCE_VALUE` | refused only for upper < lower | WR1: upper > lower, strictly | equal limits refused (`step_pmi_deviations`) |
| tolerance magnitude | refused at 0 | `geometric_tolerance` WR1: magnitude >= 0 | 0 written (a zero tolerance at a material condition is a real callout) |
| `DATUM_REFERENCE_COMPARTMENT` of a common datum | none (one datum per compartment) | RP 4.1 §6.9.8: `base` a `COMMON_DATUM_LIST` of `DATUM_REFERENCE_ELEMENT`s | that list, each element on one datum with its own modifiers; the compartment's own modifiers `$` (slice 4) |
| `ITEM_IDENTIFIED_REPRESENTATION_USAGE` | the set of items as a bare list | `identified_item` is a select; a defined type in a select is typed (ISO 10303-21 §12.1.8; RP 4.1 §6.5.1 writes it so) | `SET_REPRESENTATION_ITEM((...))` (slice 3) |

The reader still accepts SolidCraft's forms: several GISUs on one aspect, `DATUM` letters in the
identification, a `COMPOSITE_SHAPE_ASPECT` described as `pattern of features`, and (slice 3) the
set of items as a bare list.

## Tests

`crates/scx-step/tests/write/pmi.rs` (a module of the `write` test program; no new binary) has
13 tests:

- 3 port SolidCraft's reader tests (`step_in/pmi_tests.rs`);
- 1 ports the adapter's refusal test, extended to every cause;
- 1 is new, for the schema fixes above (with checks in the round-trip, centre and refusal
  tests for the slice 2 fixes);
- 1 is new, the NIST corpus census below;
- 7 port the nine ignored `drawing_gdt_tests` as follows.

| gdt test | scx test |
|---|---|
| `..._writes_datums_and_frames_on_their_faces_and_lists_the_rest` | `datums_and_frames_are_written_on_their_faces_and_the_file_imports_the_same` |
| `step_insert_with_pmi_brings_the_datums_and_frames_..._back_in` | `the_pmi_of_a_write_comes_back_on_the_imported_bodies_and_writes_again` |
| `..._writes_datums_and_frames_on_edges_on_their_edge_curves` | `a_datum_and_a_frame_on_edges_are_written_on_their_edge_curves` |
| `..._writes_what_a_dimension_measures_now` | not portable: SolidCraft measures the value; scx-step writes the value it is given (covered by every value test) |
| `..._writes_a_datum_on_a_size_as_a_size_with_datum_feature` | `a_datum_on_a_size_is_one_size_with_datum_feature_that_applies_to_itself` |
| `..._writes_an_angle_between_two_model_edges` | `an_angle_between_two_edges_is_an_angular_location_in_radians` |
| `..._writes_plane_dimensions_on_their_faces_and_edges` | `plane_dimensions_are_written_on_their_faces_edges_and_vertices` |
| `..._writes_a_distance_from_a_hole_s_centre_on_its_axis` | `a_distance_from_a_holes_centre_ends_on_the_axis_its_centre_is_identified_with` |
| `..._writes_a_counted_diameter_on_a_pattern_of_like_holes` | `a_counted_diameter_is_a_size_of_a_pattern_of_its_holes` (finding the holes is SolidCraft's; its "count does not match" half stays there) |

SolidCraft's test `two_edges_between_the_same_two_faces_each_come_back_on_their_own_edge` is not
ported on purpose. It checked the geometric edge matching, which `on_bodies` replaces with the
import's own edge map.

## NIST corpus census (slice 2)

`every_nist_pmi_entity_is_read_or_skipped_with_a_cause` reads the 16 AP242 files (`cargo xtask
corpus fetch nist-pmi`; skipped without `SCX_CORPUS_CACHE`). For each file, every datum feature,
dimension and geometric tolerance entity (a census by entity name) is either read or skipped
with a typed cause; none is lost and nothing panics. Read / census on 12-10:

| file | datum features | dimensions | tolerances | skips |
|---|---|---|---|---|
| ctc_01 e1 | 3/3 | 1/12 | 2/6 | NoItems 13, NoValue 2 |
| ctc_02 e2 | 5/6 | 0/7 | 14/22 | NoItems 16 |
| ctc_03 e2 | 4/6 | 1/10 | 4/13 | NoItems 19, SizeName 1 |
| ctc_04 e1 | 6/8 | 1/9 | 1/7 | NoItems 15, NotAnItem 1 |
| ctc_05 e1 | 2/2 | 2/6 | 6/10 | DatumReference 3, NotAnItem 5 |
| ftc_06 e2 | 2/6 | 8/24 | 7/28 | NoItems 37, NotAnItem 2, SizeName 2 |
| ftc_07 e2 | 0/5 | 0/17 | 6/27 | Broken 9, NoItems 34 |
| ftc_08 e2 | 0/11 | 10/10 | 23/33 | NoItems 21 |
| ftc_09 e1 | 8/8 | 8/22 | 4/31 | NoItems 40, NotAnItem 1 |
| ftc_10 e2 | 2/11 | 2/26 | 5/40 | Broken 17, NoItems 48, NotAnItem 3 |
| ftc_11 e2 | 0/2 | 5/6 | 4/4 | NoItems 2, SizeName 1 |
| stc_06 e3 | 4/6 | 10/17 | 7/25 | Broken 3, NoItems 18, SizeName 6 |
| stc_07 e3 | 0/3 | 41/41 | 5/22 | Broken 5, CentreNotOfOneFace 2, NoItems 13 |
| stc_08 e3 | 6/8 | 0/7 | 13/30 | NoItems 26 |
| stc_09 e3 | 8/8 | 4/22 | 8/27 | NoItems 28, SizeName 9 |
| stc_10 e2 | 0/9 | 16/27 | 12/37 | NoItems 34, NotAnItem 3, SizeName 8 |

Read plus skipped equals the census for every file and class. Most skips are `NoItems`: aspects whose items the files reach by other routes (composite
aspects, usages on other representations). Raising the read share is slice 3.

## Slice 3: reading what NIST writes (12-10, area-step-pmi-3-1)

Five readings, biggest skip cause first:

1. **Composite aspects.** An aspect with no usage of its own that is a `composite_shape_aspect`
   (or a subtype: group, unit, continuous, all around, between) or a `datum_feature` (a composite
   unit, RP 4.1 §6.5.2) has the items of its components: what its `SHAPE_ASPECT_RELATIONSHIP`s
   relate to, without the `DATUM` a datum feature establishes, recursively, each item once, in
   file order. This covers a feature of several faces (§6.5.1), multiple features (§6.4), a
   datum on a group, written as a complex instance or the older way (§6.5.2), all around and
   between. A pattern's features are the group's components the same way, so a pattern datum
   feature no longer counts its `DATUM` as a feature.
2. **Complex aspects.** The `of_shape` and description of a complex instance are read from its
   `SHAPE_ASPECT` record (before, its first record: a complex datum feature went to part 0 and a
   complex pattern was not seen).
3. **Typed item sets.** An `ITEM_IDENTIFIED_REPRESENTATION_USAGE` naming
   `SET_REPRESENTATION_ITEM((...))` is read (every NIST file with several faces on one aspect
   writes it so); the writer now writes it too (schema table above).
4. **Every size of RP 4.1 Table 4.** `Size` has all 14 names (curve length, spherical and toroidal
   sizes, thickness); the writer writes the name it is given. A name outside the table stays
   `SizeName`.
5. **A datum feature's items on its datum.** Where a datum feature has neither usages nor
   components, the usages of the `DATUM` it establishes are its items (NIST ctc_02, ftc_06 and
   stc_08 put the face there). This is a reading order fixed before reading, not a retry: a usage
   on the datum that names supplemental geometry is still `NotAnItem`.

Read / census after slice 3 (before: the table above):

| file | datum features | dimensions | tolerances | skips |
|---|---|---|---|---|
| ctc_01 e1 | 3/3 | 8/12 | 6/6 | NoValue 4 |
| ctc_02 e2 | 6/6 | 7/7 | 22/22 | none |
| ctc_03 e2 | 6/6 | 9/10 | 13/13 | NoValue 1 |
| ctc_04 e1 | 8/8 | 7/9 | 6/7 | NotAnItem 3 |
| ctc_05 e1 | 2/2 | 2/6 | 6/10 | DatumReference 3, NotAnItem 5 |
| ftc_06 e2 | 6/6 | 20/24 | 27/28 | NoItems 1, NotAnItem 4 |
| ftc_07 e2 | 5/5 | 17/17 | 26/27 | NoItems 1 |
| ftc_08 e2 | 11/11 | 10/10 | 31/33 | DatumReference 2 |
| ftc_09 e1 | 8/8 | 21/22 | 31/31 | NotAnItem 1 |
| ftc_10 e2 | 11/11 | 23/26 | 35/40 | DatumReference 1, NoItems 1, NotAnItem 6 |
| ftc_11 e2 | 2/2 | 6/6 | 4/4 | none |
| stc_06 e3 | 6/6 | 17/17 | 25/25 | none |
| stc_07 e3 | 3/3 | 41/41 | 12/22 | CentreNotOfOneFace 10 |
| stc_08 e3 | 8/8 | 7/7 | 28/30 | DatumReference 1, NoItems 1 |
| stc_09 e3 | 8/8 | 20/22 | 25/27 | NotAnItem 4 |
| stc_10 e2 | 9/9 | 21/27 | 31/37 | DatumReference 1, NotAnItem 11 |

In all: datum features 50 -> 102 of 102, dimensions 109 -> 236 of 263, tolerances 121 -> 328 of
362 (280 -> 666 of 727 records). The census test now also asserts each file's read counts, so a
lost reading shows. What is left is skipped for a cause the record cannot hold or the file does
not give:

- `NotAnItem` 34: usages naming supplemental geometry (trimmed curves, curve sets, planes), not a
  face, edge or vertex.
- `CentreNotOfOneFace` 10 (stc_07): a centre derived from a feature of two half-cylinder faces;
  `Item::Centre` names one face.
- `DatumReference` 8: common datums (`COMMON_DATUM_LIST`, `A-B`); `DatumRef` holds one datum.
- `NoValue` 5: no `DIMENSIONAL_CHARACTERISTIC_REPRESENTATION` in the file.
- `NoItems` 4: aspects nothing names (no usage, no component).

The read records keep no mark of a group (each feature on its own) against a union (the features
as one), RP 4.1 §6.5.2: SolidCraft's annotation names faces, and a record's items are its faces.

Tests: `composite_aspects_read_the_items_of_their_components` (a file in the RP forms: a complex
composite datum feature, a group with a nested composite and a typed set, a datum feature named
on its datum; items checked against the file's own graph) and
`every_size_name_of_the_table_writes_and_reads_back` (14 names written and read back; an unknown
name skips with it). The round trip, refusal and census tests check the typed set.

## Slice 4: common datums (12-10, area-step-pmi-3-2)

Ruled 12-10 (coordinator, PF2596 Q-a): `Tolerance::datums` is a `Vec<Compartment>`, and
`Compartment(pub Vec<DatumRef>)` holds one datum or several of equal weight (`A-B`), in order.
A public type change: SolidCraft's frames are `vec![DatumRef.into()]` per compartment. The
writer writes one datum as the compartment's base, as before, and two or more as a typed
`COMMON_DATUM_LIST` of `DATUM_REFERENCE_ELEMENT`s, each on its `DATUM` with its own material
modifier; the system's name joins them with `-` (`A(M)-B|C`). An empty compartment or one datum
twice refuses (`step_pmi_compartment`). The reader reads the list back; a nested common datum or
a modifier on the compartment itself still skips as `DatumReference`.

The 8 `DatumReference` skips now read: ctc_05 tolerances 6 -> 9, ftc_08 31 -> 33, ftc_10 35 -> 36,
stc_08 28 -> 29, stc_10 31 -> 32; tolerances 328 -> 336 of 362, 666 -> 674 of 727 in all. Ruling
Q-b keeps `CentreNotOfOneFace` (stc_07, 10): a centre of a composite feature is not one centre
per face.

Tests: `a_common_datum_is_one_compartment_of_a_common_datum_list` (`A(M)-B|C` written: the list,
its elements, their datums and modifiers checked in the file's graph, and read back equal) and
two refusal cases (empty compartment, one datum twice).

## Slice 5: the dimensioning standard; no ID_ATTRIBUTE (12-10, area-step-pmi-3-3)

Ruling Q4's extras, read against the ed4 long form:

- **Standard reference (written).** `Pmi::standard: Option<Standard>`, one of RP 4.1 §4
  Figure 1's values: `Asme2009` (product `ASME Y14.5`, edition `ASME Y14.5-2009`), `Asme1994`
  (`ASME Y14.5M-1994`), `Iso1101` (product `ISO 1101`, no edition). A part with records gets
  its own `PRODUCT_DEFINITION_CONTEXT` in the application context `geometrical dimensioning and
  tolerancing representation`, an `additional context` of its product definition (the RP says
  this context is required whenever GD&T is present); with a standard, a `DOCUMENT` is applied
  to that context (`APPLIED_DOCUMENT_REFERENCE`, `ROLE_ASSOCIATION` `mandatory`) and is a
  `DOCUMENT_PRODUCT_EQUIVALENCE` of the standard's edition (`PRODUCT_DEFINITION_FORMATION`,
  document type `configuration controlled document version`, WR3) or, for ISO, its product
  (type `configuration controlled document`, WR2; the RP: no formation for ISO), the product in
  category `document`; the document's id is the edition (or ISO's product), so two standards
  are two documents. The document chain is shared between parts; each part's context is its
  own, so two parts with two standards read back their own. A standard is written and read
  with the part's records; alone it writes nothing. The reader also takes an edition written
  with a colon (`ASME Y14.5:2009`, NIST stc_07); other documents (ASME Y14.41, ISO 16792:
  presentation standards) read as no standard. SolidCraft offers ASME Y14.5-2018, which
  Figure 1 does not list: it has no `Standard` value until the RP names it.
- **ID_ATTRIBUTE (not written).** The ed4 global rule `unique_gdt_element_id_constraint` asks,
  per `PRODUCT_DEFINITION_SHAPE`, that either every shape aspect on it has an id or none does,
  and the same of geometric tolerances; but `general_datum_reference` WR3 forbids an id on a
  `DATUM_REFERENCE_COMPARTMENT` or `DATUM_REFERENCE_ELEMENT`, which are shape aspects of the
  same shape. A part with a datum system so cannot carry ids without failing one rule or the
  other, and ids on only the parts without one would be a second form for no reader's gain.
  The RP's recommendation yields to the schema here; the reader ignores ids.
- **Validation properties.** Slice 6, below.

Tests: `each_part_reads_back_its_own_dimensioning_standard` (an assembly of four parts, three
standards and none: contexts, documents, document types and equivalences checked in the file's
graph, each part read back) and `nist_files_read_the_standard_they_apply` (stc_07 reads
`Asme2009`, ftc_10 none).

## Persistent identifiers (12-24, #429)

Read from the CAx-IF practice *Persistent IDs for Design Iteration and Downstream Exchange* 1.8 and
the published edition 4 long form (ISO/TS 10303-442 ed-7, `mim_lf.exp`), which differs from the
practice's listing: `uuid_relationship` has four attributes (no `tree_root`), and its WR4 forbids
relationships that lead back to where they start.

- **Reading (`scx_step::ids`).** `V4_UUID_ATTRIBUTE` and `V5_UUID_ATTRIBUTE` with the file entities
  they stand on, sets and ordered lists alike, and `UUID_RELATIONSHIP` as the file gives it. The
  kind is the entity's, not the version digit in the text: §4.3.5.1's examples from three systems
  disagree with the digit, and §4.3.2.2 says to pass over the schema's rule on it.
- **Where the practice puts them.** A product on the `PRODUCT_DEFINITION_SHAPE` and a version on the
  `PRODUCT_DEFINITION` (§4.3.1), supplemental geometry on the `SHAPE_ASPECT` that names it
  (Figure 10), a user-defined attribute on its `PROPERTY_DEFINITION` (Figure 11).
- **PMI.** The file's entities stand beside the records, in `PartPmi::ids` and `PartOnBodies::ids`
  (`RecordIds`), and not on them: a record is also what an application makes, and one that is made
  has no entity. `RecordIds::records` gives the record of each entity, which joins an identifier
  with it. A frame below another leads to the whole tolerance, and the `DATUM` of a size that is
  its own datum feature to the size. `on_bodies` takes the ids of the records it leaves out along
  with them, so the places of the others stay right.
- **Not read:** identifiers in the ANCHOR section (one note says how many), `ID_ATTRIBUTE`, and
  `HASH_BASED_V5_UUID_ATTRIBUTE`, all as the practice asks.
- **Said in a note:** text that is no UUID, a missing entity, something named that is no entity, a
  UUID held twice, an unknown role, an entity of a kind that no reading here has a place for (it is
  given as `FileTarget::Other`), an entity of UUIDs without a reading, and what an attribute holds
  beyond its UUID and items (an approximate location).
- **On the bodies.** `ids::on_bodies` holds the places of each face and edge once, and
  `OnBodies::of` gives those of one identifier. A list for each identifier would grow with the
  product of the identifiers on a face and the bodies that share it.
- **What an import names as unused** no longer has `V4_UUID_ATTRIBUTE` and `V5_UUID_ATTRIBUTE`, as
  this reader takes them. `ID_ATTRIBUTE` and the hash-based one stay there.
- **Not tested:** no public file we know of holds a UUID, so only files scx writes and hand-made ones
  are read.
- **Writing (`WriteOptions::ids`).** The caller hands in each UUID, its kind and what it stands on
  in the caller's terms (a part's product or version, a placed child, a body, a face or an edge of
  one, a PMI record),
  and the relationships. They are written last, so every other entity keeps its number, with the
  practice's line in `FILE_DESCRIPTION` (§3). One case moves the numbers: an identifier on the seam
  of a whole sphere, an edge that is only written where something names it, as for PMI. A datum's goes on its `DATUM_FEATURE` (or on the size
  that is one), a composite tolerance's on its top frame. No identifier is made or hashed here.
- **The edition.** Identifiers need edition 4. With none named the file is in that one as soon as
  one identifier or relationship is written; one that does not write asks for no edition. A lower
  edition named leaves all of them out, each listed with the edition it needs.
- **What does not write** is left out and listed (`Omitted::Id` in `Written::omitted`, by its
  place among those handed in), or refuses the file with `OnUnwritable::Refuse`: text that is no UUID, a vertex, a
  face's centre, nothing, something the file does not have, a PMI record that was left out itself.
  What stays keeps its meaning: an identifier on two halves of a hole one of which is not written goes
  whole, as it would read as if the other half were deleted; two of the same UUID (whatever its case)
  both go, as which one was meant is not known; so does every relationship of a circle, and no other.
  With none written the file is the same bytes as without.
- **Several files (`write_files`).** An identifier goes whole into each file that has all it stands
  on: into the part's own, a use's into the structure file, a product's and a version's into both.
  Relationships are in the structure file. An identifier on things of several files, and a UUID
  given twice wherever the two stand, are in no file and on the structure file's list. Every file
  names an identifier by its place among all handed in.
- **Round trip.** `an_assembly_with_an_identifier_on_everything_writes_the_same_records_again`
  (`tests/write/everything.rs`): every part, version, use, body, face, edge and PMI record of an
  assembly, read back and written again.
- **Not written yet:** ordered lists (`UUID_LIST_ITEM`), and identifiers on supplemental geometry,
  user-defined attributes and the lower frames of a composite tolerance. The practice also wants `-`
  as the revision of a part that has none (§4.3.1); the revision is written as given.

## Slice 6: semantic PMI validation properties (12-10, area-step-pmi-3-4)

When the write asks for validation properties (`WriteOptions::validation`, on by default), a part
with PMI also gets RP 4.1 §10.1.1's part-level counts, combined in one `PROPERTY_DEFINITION`
`pmi validation property` on its shape with one unnamed `REPRESENTATION` (§10.3): `number of
semantic pmi elements` (its records) and every Table 22 type, 0 included as the RP asks:
dimensional locations, dimensional sizes, geometric tolerances, composite tolerances (0: none
are written), datums (the `DATUM`s, a size's datum included), datum targets (0). Each is an
`INTEGER_REPRESENTATION_ITEM` with its value written as a real (§10.1). The element-level
properties (§10.1.2: affected geometry, datum references, Unicode string) are left for later
(slice 8); checking the counts on import is slice 7.

Test: `the_pmi_validation_counts_are_the_files_own` (each count against the file's own number of
entities of its type; none without validation properties).

## Slice 7: checking a file's PMI counts (12-10, area-step-pmi-4-1)

`scx_step::pmi::counts` reads the counts a file states and checks them against what `read`
found, as `scx_step::validation` does for volume and area. `stated(&Exchange)` gives each
Table 22 figure of each `pmi validation property` on a `PRODUCT_DEFINITION_SHAPE`;
`check(&Exchange, &Read)` gives a `Mismatch` for each figure that is not the number of records
read for that part, with the number of entities of that kind the reader skipped (`accounted()`
says the figure is the records read plus the skips). It does not fail and is not on the import's
path. The writer and the reader count by one function, `Pmi::counts`, so a written file always
checks clean. `Count::DatumFeatures` is the name older files give the datums' figure.

What the check found on the 16 NIST files, and what was done:
- **Unread entity: `DIRECTED_DIMENSIONAL_LOCATION`** (a subtype of `DIMENSIONAL_LOCATION` with
  no attribute of its own; stc_07, 4). The reader looked for the supertype's name only, so these
  were neither read nor skipped and the census did not list them; stc_07 stated 4 locations and
  had 0 read. They read now: stc_07 dimensions 41 -> 45 of 45, read share 674 -> 678 of 731
  records.
- Figures that differ for another reason are the file's: `composite tolerances` and `datum
  targets` are not read (stc_06 4, ftc_06 4 and 6, ftc_07 6); NIST's `semantic pmi elements` sums
  differ per file (ctc_02's includes its 9 datum targets, stc_08's has no datums); stc_10 states
  19 locations of a file with 2; a skip accounts for the rest. Six files state no count.

The census test's file list now leaves out `ftc_08 ... ap242-e1-tg` (the tessellated variant of
the same part, which the corpus manifest holds as a 17th AP242 file).

## Slice 8: element-level validation properties (12-10, area-step-pmi-4-2)

RP 4.1 §10.1.2, in the form the NIST files carry (every file with validation properties states
`affected area`, `datum references` and, for edges, `affected curve length`). With validation
properties on, each datum (its `DATUM`), dimension and geometric tolerance gets a `pmi
validation property` on the element itself, one `REPRESENTATION` of:
- `affected area`: the sum of the areas of the faces its items name, each face once
  (`scx_mass::face_area`), an `AREA_MEASURE` in the square millimetre `DERIVED_UNIT` the part's
  own area uses; a centre counts its cylinder face; a vertex adds nothing;
- `affected curve length`: the length of its edges, each once (`scx_mass::edge_length`), a
  `LENGTH_MEASURE` in millimetres;
- `datum references` (tolerances only): the letters of its datum frame, `,` between
  compartments and `-` within a common datum (`A,B,C`; `A-B,C`); `none` for a tolerance with no
  datum, as NIST writes it. Modifiers are not part of it.
Each figure is written only where the integrator's own estimate is within the accuracy asked
(`WriteOptions::validation`), as the part's volume and area are; otherwise it is left out and
listed in `Written::omitted` as `Omitted::Affected { record, error }`, the record's other figures
still written. An area whose error counts gaps that are only sampled is written, and the file's `not
certified: sampled figure_gaps` line counts it (PF8739). A face integrated by scx's own retry (PF1222) is noted in `Written::pmi_owed`.
`pmi::elements::stated(&Exchange)` reads the three figures back, in millimetres, for a caller to
check against the bodies it built.

Not written: `equivalent unicode string` and `number of PMI presentation elements`. Both
describe the presentation of an element (the NIST files give them only with their annotation
presentation: a text such as `FCF` plus symbol glyphs and `\w` separators, and a count of the
element's presentation entities). scx-step writes no presentation, so there is no string to
state, and the RP's glyph and separator forms are not in the sources at hand (no
invented format). It lands with presentation PMI.

## Slice 9: supplemental geometry as an item (12-10, area-step-pmi-4-3)

A usage may name something that is none of a face, an edge or a vertex: supplemental geometry
(RP 4.1 §6.8: a trimmed curve, a composite curve, a curve set, a point, a plane) or, for a feature
of a whole body, its solid (NIST ctc_02 8 points, ctc_04, ctc_05, ftc_06 20 trimmed curves,
ftc_10, stc_09 111, stc_10 and four `MANIFOLD_SOLID_BREP`s: 34 records skipped as `NotAnItem`).
`FileItem::Geometry(entity)` is such an item: the record reads with it, by the file's entity id
(a new variant of a public enum). No imported body has it, so `on_bodies` leaves a record with
one out and lists it with that item, as with any item that came in as nothing. The kinds taken
are those of `SUPPLEMENTAL` (points, lines and conics, B-spline curves and surfaces, trimmed and
composite curves, polylines, geometric sets and curve sets, planes and cylindrical surfaces,
axis placements, solids); any other entity still skips as `NotAnItem`. Of supplemental geometry
the writer writes a centre's axis only (PF6652, below).

All 34 now read: datums 102 of 102, dimensions 262 of 267 (the 4 directed locations included),
tolerances 348 of 362; in all 712 of 731 records read (from 678). What is skipped is a centre
of two half-cylinder faces (stc_07, 10), no value (5) and no items (4).

## Slice 10: locations, composite tolerances, per-part counts (12-10, area-step-pmi-5-1)

- **Locations (RP 4.1 §5.1.1, Tables 1 and 2).** `Measured::Distance` gains `location:
  Location`, one of the 13 names of `dimensional_location.name`: `linear distance` (the
  default), `curved distance`, the eight `linear distance <end> <end>` of features with a
  circular cross section (centre, inner, outer) and the three single-end ones for a circular
  feature against a non-circular one. The writer writes the name given; the reader takes all
  13, and a name outside the tables still skips as `LocationName`. All 48 NIST locations are
  `linear distance`, so no census figure moves. API: the variant gains a field (a
  struct-literal change at the swap).
- **Composite tolerances (RP 4.1 §6.9.9).** `Tolerance::lower: Vec<Tolerance<I>>` holds the
  frames related below a frame by `GEOMETRIC_TOLERANCE_RELATIONSHIP('composite', '', upper,
  lower)`; each frame is a geometric tolerance of its own (value, zone, datums, items), a chain
  of three nests. The writer writes every frame, each with its own validation property, then
  the relationships; `Pmi::counts` counts a frame as a geometric tolerance and a link as a
  composite one (`number of composite tolerances`, no longer 0), and the datum references and
  elements follow per frame. The reader chains the file's relationships: a frame below another
  is read with it, not as a tolerance of its own. What cannot be chained is listed, never lost,
  as `Skip::ToleranceRelationship` on the relationship or frame: a relationship that is not
  `composite` (`precedence`, `simultaneity`: not recommended), a cycle, a frame below two
  frames (read below the first in file order), a chain deeper than 16, and the frames and links
  below a frame that is itself skipped (its cause). Counts: the 22 composite tolerances of
  NIST stated by ctc_04, ftc_06, ftc_07, stc_06, stc_08 now equal the relationships read;
  stc_07 states 6 and reads 4, the two others being links of frames it skips (a centre of two
  faces, ruling Q-b), accounted by the skips.
- **Centre of several faces.** Unchanged by ruling Q-b: it stays the typed skip
  `CentreNotOfOneFace` (stc_07, 10 records); a record has no way to hold one centre of
  several faces, and one centre per face would be a different meaning.
- **Per-part counts and element figures, tested.** Two coverage gaps of slices 7-8 are now
  tests: a two-part assembly stating its counts per part (a wrong figure is found on its part
  only; the older `number of datum features` is the datums' figure), and `Omitted::Affected`
  at an accuracy no estimate can meet (each record listed once per element, the other figures
  and the counts written). A refusal of the integrator on a face (the `error: Some` path) is
  not exercised: no face of the test bodies makes it refuse.

## Slice 11: datum targets (12-10, area-step-pmi-5-2)

RP 4.1 §6.6. `Pmi::targets: Vec<Target<I>>`; a `Target` is a datum's letters, its number in the
datum (`A1`'s `1`) and a `TargetKind`:
- **Placed** (`PLACED_DATUM_TARGET_FEATURE`, Table 10): a `TargetShape` (`Point`, `Line`,
  `Circle`, `CircularCurve`, `Rectangle`, with their sizes in mm), a placement `at: Frame` (an
  `AXIS2_PLACEMENT_3D` named `orientation`: z the surface normal pointing away from the
  material, x the length direction), the features it lies on (`on`, a
  `FEATURE_FOR_DATUM_TARGET_RELATIONSHIP`; a file may name none, as NIST ctc_05) and an
  optional `movable` direction (§6.6.4).
- **Explicit** (`DATUM_TARGET`, §6.6.2): `Area` or `Curve` with the items its usages name.
  Their geometry is supplemental, so they are read only: the writer refuses them
  (`step_pmi_target_geometry`), as the only supplemental geometry it writes is a centre's axis.

The writer writes each placed target after the datums and sizes (it relates to its `DATUM` by a
`SHAPE_ASPECT_RELATIONSHIP` named `datum target`), its placement and sizes in the
`SHAPE_REPRESENTATION_WITH_PARAMETERS` of a property definition on the target, and its
feature relationship. With validation properties it states what the target is, as RP 4.1
§10.1.2 asks for "the length or area of the target geometry": a circle's or rectangle's area,
a line's or circular curve's length, nothing for a point. `Pmi::counts` counts `number of
datum targets` (no longer 0) and each target as an element. New write refusals: `step_pmi_target_id`
(no number, or the datum's number twice), `step_pmi_target_movable`, `step_pmi_target_geometry`;
an unknown datum is `step_pmi_unknown_datum`, a size not positive `step_pmi_not_a_length`.

The reader reads the placement through the part 42 reader with the units of the representation
context, so a file in inches gives millimetres. A target skips with `TargetKind` (a
description outside the tables), `NoLetters` (no datum), `NoValue` (a size missing, or no
length and plane-angle units in the context) or `Broken` (no geometry or an unreadable
placement). All 21 NIST targets read (ctc_02 9, ctc_05 2, ftc_06 6, ftc_10 4 explicit areas),
and the files' own `number of datum targets` (ctc_02 9, ftc_06 6) now equal the targets read.

Tests: `datum_targets_of_every_shape_are_written_with_their_placement_and_read_back`,
`explicit_and_unplaced_datum_targets_read_and_the_rest_skip_with_a_cause`, six refusal cases in
`pmi_that_cannot_be_written_refuses_the_whole_write`, and the NIST census and counts tests
check the targets.

## PF6652 as built (12-22): a hole centre's axis

A distance from a hole's centre ended on a `CENTRE_OF_SYMMETRY` that only said which face it
derives from (ruling Q3). Q3 is retired: RP 4.1 §5.1.4 recommends that a derived item is also
placed in constructive geometry, and a reader that does not work out a cylinder's axis has nothing
else to measure from. The pin's route (`write_pmi`'s `centre`) is ported beside the derivation,
which stays: the cylinder face's axis (its frame's origin and z, in the part's coordinates and
millimetres) is an `AXIS1_PLACEMENT`, the one item of a `CONSTRUCTIVE_GEOMETRY_REPRESENTATION` in
the part's context; that is related to the representation holding the face's solid or sheet, and a
`GEOMETRIC_ITEM_SPECIFIC_USAGE` identifies the centre with the axis. Each centre has its own, as in
the pin. The reader is unchanged: a centre is its face's, whatever its own usage names.

Not claimed: that every hole dimension needs an axis. A size has none.

Test: `a_distance_from_a_holes_centre_ends_on_the_axis_its_centre_is_identified_with`, on a plate at
the origin and on one turned and moved off it. Two of the pin's faults in the same writer are in the
catalogue: bug:step-pmi-applies-to-star and bug:step-pmi-datum-name.

## The editions of AP242 (12-24, #422)

Which edition a file is in (the maintainers' decision of 12-24): with none named, the lowest that
holds everything that is written; nothing is left out to stay on a lower one. A named edition is
taken, also where a lower one would do. What it does not hold is left out, with what would be wrong
without it, and each is in `Written::omitted` with its cause (`PmiCause::Edition`, `DatumLeftOut`,
`DatumTargetLeftOut`); never the shape, which is all in edition 1. What no edition has a form for is
a record that does not write, whatever the edition. `WriteOptions::edition` is that choice
(`EditionChoice::LowestThatFits`, the default, or `Named`), `Written::edition` the edition taken and
`Written::needing` what in the file edition 1 does not hold, with the first edition that does.

The edition is in the identifier in `FILE_SCHEMA` and the year of the
`APPLICATION_PROTOCOL_DEFINITION` (`write/edition.rs`): `442 1 1 4` and 2014, `442 3 1 4` and 2020,
`442 4 1 4` and 2022, `442 7 1 4` and 2025. That year is in the file's second instance, so the
edition is settled before the first: what needs a later one is reported to `Needs` with the first
edition that holds it. What rests on a PMI record is in `write/pmi/records.rs`: a tolerance and a
datum target on their datum, a tolerance on each target of its datum; a size may be the datum. A
composite tolerance is one record.

No PMI record needs a later edition yet, because the writer has no entity that edition 1 lacks.
Checked against the four long forms (MBx-IF's `ap242_is_mim_lf_v1.36`, `ap242ed2_mim_lf_v1.101` and
`ap242ed3_mim_lf_v1.152`, and ISO/TS 10303-442 ed-7's `mim_lf.exp`): of the names in `write.rs`,
`write/`, the tolerance kinds and `scx-p21`'s `part42::write`, 169 are entities, and each is in all
four with the same attributes in the same order. Two attributes have a wider type from edition 2 on
(`styled_item.styles` may be empty, `representation_relationship.rep_1` and `rep_2` may be a
reference), which what is written fits as it did. The schemas' rules were not evaluated.

**The check on one record needs edition 2** (Brett, D153, 12-25; PF8712). `property_definition.definition`
is a `characterized_definition`, which takes in a `characterized_item`, and with it a tolerance or a
`dimensional_size`, from edition 2 on; RP 4.1 §10.1.2 leaves both out for edition 1. The validation
property of one record (what it affects) is written on just these, on a tolerance always, as it states
the datum references even where there are none, and on a size or a pattern with a figure to state. So:
- With no edition named, one such property takes the file to edition 2 (`Element::Check` in
  `Written::needing`). Every file with a tolerance and validation properties is in edition 2 or later.
- In edition 1, named, the record is written without it and the loss is listed (`Omitted::Check`,
  `step_pmi_check_edition`). The strict option refuses the file.
- The properties on a datum, a datum target, a location and a size that is a datum's feature are on
  shape aspects or relationships of two, which edition 1 takes. They stay, as do the part's counts and
  its volume and area.
- Whether a size has a figure is measured before the file is begun (`write/pmi.rs`, `checks`), once.

Persistent identifiers need edition 4 (above). To come with a need of their own: composite layers
(edition 4), placeholders for drawn PMI (edition 3) and the default view (edition 2).

Tests: in `tests/write/edition.rs` a bare block, and an assembly with every kind of PMI and no
validation properties, are in edition 1 with none named, and in the one that is; with these properties
the assembly is in edition 2 (`a_check_on_a_tolerance_or_an_ordinary_size_needs_edition_2`, written and
read back in both). Without them the four files of the assembly differ in those
two lines only and `Protocol` reads the edition back; every entity in them is on the list read off
edition 1; and with none named the file is byte for byte the one written at 3e3dc89396
(`tests/data/plate_pmi.step`). `the_assembly_reads_back_as_given` reads that assembly back whole:
places, bodies, colours, layer, materials, part number and PMI. As no record needs a later edition,
`src/write/edition/tests.rs` says itself which one does and runs the whole write: what is left out,
with which cause, and that the file is byte for byte the one of the PMI without it.

## Records left out (12-24, #422)

A record that does not write is left out and listed, by default (`WriteOptions::unwritable`,
`OnUnwritable::LeaveOut`; the maintainers' decision of 12-24). `Refuse` is the strict option: no
file, and the first such record with its cause, also where it is only the named edition that does
not hold it. A fault in a body refuses with either. `Written::omitted` has every record left out
(`Omitted::Pmi { record, cause }`, by part), every set of datum targets that got smaller
(`Omitted::TargetSet`) and, before them, that none of a part's PMI is in the file
(`Omitted::WholePmi`). A caller that can hand on nothing but the file has to ask for `Refuse`.

- **Decided before the file is begun**, in two steps. `write/pmi/check.rs` finds what does not write
  in any edition, with the causes in the order they were, so `Refuse` names the record it named.
  What is left settles the edition, so a record that does not write never raises it; then what a
  named edition does not hold goes (`write/pmi/records.rs`). A record left out leaves nothing
  behind, a whole sphere's seam that only it was on included.
- **Whether an item has an entity** is read off the body (`topology::writable`): every face, and the
  edges and vertices its faces' loops run on, by the rule the write itself uses. The test
  `a_record_on_any_edge_or_vertex_is_written_or_listed` holds the two together.
- **What stays means what it meant.** A tolerance or a target whose datum was left out goes
  (`step_pmi_datum_left_out`), a size taking the datum it establishes with it. A tolerance to a datum
  one of whose targets was left out goes (`step_pmi_datum_target_left_out`): the targets are what
  establishes the datum (ISO 5459, ASME Y14.5), so with fewer it is another datum. The datum stays
  with the targets it has left, and the smaller set is listed; with none left it goes
  (`step_pmi_no_target_left`), or the file would say that the whole feature is the datum. Letters
  given twice count as left out for what names them, since which of the two was meant is not known. A
  composite tolerance is one record.
- **A target too large for its validation property** (a circle past about 1.5e154 mm, whose area is
  no finite number) goes with `step_pmi_target_extent`. Without the properties it is written.
- **The counts** are of what is in the file. A part none of whose records write has no PMI at all.
- **`plan(parts, root, options, cx)`** gives the same list, the edition and what needs it before
  anything is written. It is the write up to the header and the text, which cannot fail, so the two
  cannot differ; it costs what the write does less those.

Tests (`tests/write/left_out.rs`): for each way a record can fail (the cases of
`pmi_that_cannot_be_written_refuses_the_whole_write`) the file is byte for byte the one of the PMI
with the listed records taken out by hand, and the plan gives the same list. The two reasons
together, and that a record which does not write asks for no edition, are in
`src/write/edition/tests.rs`.

## Slice 12: what the reader does not keep is named (12-24, scx issue 421)

A record that was read used to drop in silence what it has no field for: a projected zone, a
free state, a statistical size. Nothing more is kept now, but the kinds of thing listed here are
named where the reader leaves them out. What it still leaves out unsaid is at the end of this slice.
The code is `pmi/losses.rs`.

- **`Read::partial`.** One `Partial { entity, lost }` for each thing a record that was read does
  not hold: the record's entity and a `Loss`, with the numbers where the file has some. `Loss` has
  the tolerance's modifiers but Ⓜ/Ⓛ, projected and non-uniform zones, affected planes, the unit
  basis, the disposition (Ⓤ) and the maximum tolerance; a datum reference's modifiers, with their
  value; a dimension's notes; and `Entity`, for a record of a complex instance or a zone definition
  that has no reading here (`RUNOUT_ZONE_DEFINITION`). One entry may have no record: two `DATUM`s
  of a part with the same letters are a `DuplicateDatumLetters` also where neither has a datum
  feature, so a caller cannot take every entry for one of a record.
- **`Skipped::lost`.** The same of an entity that was skipped. In stc_07 the four tolerances with
  its 8 projected zones are all skipped (a centre of several faces): the zones would be lost
  with them. `Read::losses` gives both lists. An entry is a loss of a record and not an entity of
  the file: a projected zone of two tolerances is two entries, and past a bound (below)
  `Loss::More` stands for what is not listed. A count of entries is a count of the file's entities
  only where neither happens, as in the NIST files, whose zones have one tolerance each.
- **More skips.** `Skip::Kind` names a dimension or tolerance the reader has no record for:
  `ANGULAR_SIZE`, `DIMENSIONAL_SIZE_WITH_PATH`, `DIMENSIONAL_LOCATION_WITH_PATH`, a simple
  `DIMENSIONAL_LOCATION_WITH_NORMAL_CONSTRAINT`, `DIMENSIONAL_LOCATION_WITH_DATUM_FEATURE` or
  `EXTERNALLY_DEFINED_DIMENSION_DEFINITION`, a
  `GROUP_GEOMETRIC_TOLERANCE_WITH_DATUM_SYSTEM_REFERENCE`, a
  `GEOMETRIC_TOLERANCE` of no kind (a frame below another too, `Broken` before).
  `Skip::Notes(n)` is the file's notes (RP 4.1 §7.4, a property named `semantic text`) and
  `Skip::Callouts(n)` its drawn callouts, one entry each with the first one's id.
- **Zone names (RP 4.1 Table 13).** `within a circle` and `within a cylinder` are Ø, `within a
  sphere` SØ, the names between lines or surfaces a width. Any other name was a width before, which
  is wrong for a cone: it is `Zone::Unknown` and one `Loss::ZoneForm`. The names of zones that
  are not of one width give a `Loss::NonUniformZone` instead: `non uniform` is `Zone::Unknown`,
  the two between non-equidistant lines or surfaces are a width. A form whose
  name is `unknown` or the empty string is `Zone::Unknown` with no entry, as the file says no more.
  One whose name is not given (`$`), or a zone that leads to no form, is `Zone::Unknown` and a
  `Loss::ZoneForm` with an empty name: the file should say which zone it is and does not. The
  writer writes
  `Zone::Unknown` as `unknown`.
- **A range of values.** The limits a dimension states as values (`lower limit`, `upper limit`) are a
  `Loss::ValueRange` unless its deviations give the same limits, to 1e-6 mm or radians. Deviations
  that give others, a fit, or a tolerance the reader does not know leave them named. A length is
  never the same as an angle. Of a limit stated more than once, each value that the deviations do not
  give is an entry of its own, in any order of the set.
- **Affected planes.** By the name or the description of the relationship, from the zone or the
  toleranced feature to the plane, or from the plane to the zone.
- **Tolerance principle.** Only the two names of RP 4.1 Table 5 are one (`Loss::TolerancePrinciple`).
  Any other name of a dimension's value is a label, as CAD systems give their records, and no entry.
- **Datums by entity.** `PartPmi::ids` has the file's `DATUM` of each datum, of each datum reference
  frame by frame, and of each size and target that names one, in the order of the records. Two
  datums of a part with the same letters are told apart by it, and the pair is one
  `Loss::DuplicateDatumLetters`. The records themselves have letters alone: a record that is made
  and not read has no entity, and an application holds the same records for both. A record that is
  skipped or left out takes its ids with it; a reference whose datum is not there keeps its id, and
  `DatumIds::datum` finds none for it, where the letters would find the other datum.
- **`on_bodies`** takes the `Read` and gives an `OnBodies`: each part on the bodies with what was
  left out of it, and both lists.
- **One reading for each way of writing.** A datum, a datum system and its references, a value and
  its notes, a location and the links between them have the same reading as a simple instance and
  as a complex one, whose attributes are each in the record of their entity; the lists of RP 4.1
  may be one member without a list. Of an id two `DATA` sections define, the first is meant.
- **Not the same in each way of writing.** Two known deviations:
  - A placed datum target. Its angle unit (the measure of a conversion) and its placement (the
    `AXIS2_PLACEMENT_3D` with its point and directions) are read as simple instances only, so a
    file that writes them complex has the target skipped. With every instance of the 17 NIST files
    rewritten as a complex one, 17 identifiers put on placed targets no longer find their record:
    15 for the angle unit, 2 for the placement. Every other identifier finds the same one.
  - `DIMENSIONAL_LOCATION_WITH_NORMAL_CONSTRAINT`, `DIMENSIONAL_LOCATION_WITH_DATUM_FEATURE` and
    `EXTERNALLY_DEFINED_DIMENSION_DEFINITION`. A simple instance names no more than its own kind
    and is a `Skip::Kind`. A complex one also names the location, the datum feature or the size it
    is, and is read as that.
- **Bounds.** Records share zones and datum systems, so the lists could grow with the product of
  two counts of a file. A record lists 64 losses, a text 200 characters, a file as many losses as
  it has entities and 1024 more; what is past that is one `Loss::More` for each record. The work
  is bounded too: a read looks at 16 times as many members of the lists that records share, so
  4000 tolerances on one zone of 4000 definitions are not 16 million looks.

What the 17 AP242 files of NIST have of these kinds
(`the_nist_files_say_what_the_records_do_not_hold` checks each file):

| what | number | files |
|---|---|---|
| modifiers but Ⓜ/Ⓛ | 24: free state 14, tangent plane 6, separate requirement 2, statistical 2 | ftc_07, ftc_08, ftc_09, ftc_11, stc_07, stc_08 |
| projected zones | 27 | ctc_04, ftc_07, ftc_09, ftc_10, stc_07, stc_09, stc_10 |
| unit basis | 5 | ctc_03, ftc_07, ftc_10, stc_07, stc_10 |
| unequally disposed | 3 | ctc_02 |
| dimension modifiers | 7: statistical 3, continuous feature 2, controlled radius 2 | ctc_05, ftc_06, ftc_07, stc_06, stc_07 |
| value ranges | 35 | ctc_01 2, ftc_07 1, stc_07 32 |
| value qualifiers | 3: average 2, maximum 1 | ftc_11 |
| tolerance principle | 4: independency | stc_07 |
| size as an angle | 1 | ctc_04 |
| notes | 96 | 13 files |
| drawn callouts | 840 | 16 files |

The value ranges are the ones to look at first: these 35 dimensions state their limits as an
`upper limit` and a `lower limit` beside the nominal value (RP 4.1 §5.2.4) and not as a
`PLUS_MINUS_TOLERANCE`, so they read as dimensions without a tolerance.

The records read stay (102 datums, 262 dimensions, 348 tolerances, 21 targets), as do the 21
entities skipped before: 12 centres of several faces, 5 without a value, 4 without an item.

Not named: the description text of a tolerance (stc_07 has 7 such as `4 COPLANAR SURFACES`), the
angle selection of an `ANGULAR_LOCATION`, the general tolerances of a file (RP 4.1 §4.1, §6.3),
the qualification of a limit (`MEASURE_QUALIFICATION`), annotations outside a callout (the
tessellated ones of the ftc_08 `-tg` file), an affected plane whose relationship leads from the
plane to a toleranced feature, and all but the last of several `PLUS_MINUS_TOLERANCE`s or
`nominal value`s of one dimension.

## Left for later
- `equivalent unicode string` and `number of PMI presentation elements`, with presentation PMI.
- A centre of several faces (10 NIST skips, kept by ruling Q-b); group against union.
- Records for what slice 12 names: the value ranges first, then modifiers, zones, unit basis and
  notes.
