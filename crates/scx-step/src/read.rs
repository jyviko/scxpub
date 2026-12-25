// Written for solidcorex.
//! The read: units, uncertainty and the entity plan of every body, with no geometry yet.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::error::EntityCause;
use scx_p21::product::{self, ItemKind};
use scx_p21::units::{MissingUnits, UnitKind, Units};
use scx_p21::{Exchange, Instance, P21Error, Param, protocol};

use crate::composite;
use crate::error::StepError;
use crate::external;
use crate::products::{self, Lengths, ProductTree};
use crate::report::{AssumedUnits, ImportReport, ImportWarning, SkipReason, Skipped};
use crate::shapes;
use crate::skeleton::{self, ShellPlan};
use crate::tessellated::{self, Contexts, ListedMesh, Reads};
use crate::units::{self, Resolved, UnitsFault};
use crate::unused;

/// What the caller decides about a read.
///
/// Every field starts at the option that assumes nothing and changes nothing.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct ReadOptions {
    /// The units to use for a representation context that names none (or only one of the two).
    /// With `None`, such a context is [`StepError::NoUnits`]. The file's own units always win.
    pub assume_units: Option<Units>,
    /// Close a body the file's own topology leaves open through `scx-stitch` (SP4): each
    /// face is built a sheet of its own and the sheets are sewn within the file's
    /// allowance (its stated uncertainty, never below the document's zone). Only
    /// [`import`](crate::import), [`build_body`](crate::build_body) and
    /// [`build_closing_gaps`](crate::build_closing_gaps) act on it; a body that closes as written is built as written.
    pub close_gaps: bool,
    /// Heal a built body the import check faults (PT29, the pin's import-time heal):
    /// `scx_repair::heal` with failing items skipped, kept only when the check then finds
    /// fewer faults and decides no fewer checks ([`Note::Healed`](crate::Note)). Only
    /// [`import`](crate::import) and [`build_body`](crate::build_body) act on it.
    pub heal: bool,
    /// Build a body whose build is refused as a sheet of its faces (PF1642, the pin's
    /// import of a solid it refuses "as surfaces"): each face built alone, those refused
    /// alone left out, the rest sewn at the body's allowance
    /// ([`build_as_surfaces`](crate::build_as_surfaces), [`Built::surfaces`](crate::Built)).
    /// Only [`import`](crate::import) and [`build_body`](crate::build_body) act on it.
    pub surfaces_of_refused: bool,
    /// How tight the build proves each edge's gap to its faces, and each vertex's to its
    /// edges ([`ProvedTo`], PF2387). Every build acts on it, through
    /// [`ImportedBody::proved_to`].
    pub proved_to: ProvedTo,
    /// What a surface model of closed shells is read as ([`ClosedModels`], PF7473).
    pub closed_models: ClosedModels,
}

/// What a `SHELL_BASED_SURFACE_MODEL` whose shells are all `CLOSED_SHELL`s is read as, where
/// they close.
///
/// By ISO 10303-42 such a model states no material, but many systems write their solids that
/// way, and nothing in the file says which was meant. The caller may know: this crate's
/// writer ([`crate::write`]) and `scx-iges`'s write a solid as a solid and only a closed
/// surface as such a model, so for a file its own system wrote (by the
/// header's `FILE_NAME`) [`ClosedModels::Surfaces`] gives back the body written. The pin asks
/// the same of the header (`own_file`, #35269).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum ClosedModels {
    /// The solid each shell encloses. The default.
    #[default]
    Solids,
    /// The surface: each shell bounds a region that holds no material. A model with open
    /// shells beside closed ones is read as under [`ClosedModels::Solids`] (the pin's rule:
    /// its writer and this crate's never write one).
    Surfaces,
}

/// How tight the build proves the gaps of a body's edges to their faces and of its vertices
/// to their edges (PF2387).
///
/// Either way every gap the build records is a proved upper bound of the true gap, and an
/// edge whose bound is past the document's zone records that bound as its accuracy. The
/// choice is how much search is spent tightening a bound the source's own uncertainty
/// already covers: whether its records hold does not depend on it. A looser bound is still a
/// recorded accuracy, so the checks that read accuracies (a Full check's wide edges and
/// crossing faces) can find more under [`ProvedTo::Source`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum ProvedTo {
    /// To the document: each gap is decided against the document's zone, and one past it is
    /// searched until its bracket is half the zone wide, so the bound recorded is the gap to
    /// within half the zone. The default.
    #[default]
    Document,
    /// To the source: each gap is decided against the body's allowance (the file's stated
    /// uncertainty, never below the zone, [`allowance`](crate::assemble::allowance), capped
    /// at 1 mm), lowered to a quarter of the body's smallest feature where that feature is
    /// under twice it (the pin's `feature_tolerance`, [`Note::ProvedFinerThanStated`](crate::Note)).
    /// A gap the search proves within that reach records the bound it reached where that is
    /// past the zone (never the zone, never none), so an edge may record a looser bound than
    /// under [`ProvedTo::Document`], at most the reach, for less search. A gap past the reach
    /// is raised past the file's claim and searched as under [`ProvedTo::Document`]. A file
    /// that states no uncertainty (where the pin takes 1e-3 mm), or one below the zone, is
    /// proved as under [`ProvedTo::Document`].
    Source,
}

impl ReadOptions {
    /// These options, assuming `units` where a context names none.
    #[must_use]
    pub const fn assuming_units(mut self, units: Units) -> Self {
        self.assume_units = Some(units);
        self
    }

    /// These options, healing a body the import check faults (PT29).
    #[must_use]
    pub const fn healing(mut self) -> Self {
        self.heal = true;
        self
    }

    /// These options, building a refused body as a sheet of its faces (PF1642).
    #[must_use]
    pub const fn keeping_refused_as_surfaces(mut self) -> Self {
        self.surfaces_of_refused = true;
        self
    }

    /// These options, closing gaps through stitching (SP4).
    #[must_use]
    pub const fn closing_gaps(mut self) -> Self {
        self.close_gaps = true;
        self
    }

    /// These options, proving each gap to `proved_to` ([`ProvedTo`], PF2387).
    #[must_use]
    pub const fn proving_to(mut self, proved_to: ProvedTo) -> Self {
        self.proved_to = proved_to;
        self
    }

    /// These options, reading a surface model of closed shells as `closed_models` says.
    #[must_use]
    pub const fn reading_closed_models(mut self, closed_models: ClosedModels) -> Self {
        self.closed_models = closed_models;
        self
    }
}

/// Whether a body is a solid or a sheet (01: `scx-step` reads both).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolidOrSheet {
    /// `MANIFOLD_SOLID_BREP` or `BREP_WITH_VOIDS`.
    Solid,
    /// `SHELL_BASED_SURFACE_MODEL`.
    Sheet,
}

/// One body of the file: what SP2 to SP4 turn into a `Brep`.
#[derive(Clone, Debug, PartialEq)]
pub struct ImportedBody {
    /// The body's entity id. The bodies of one surface model read as several (its closed
    /// shells beside open ones, row PF3095) all carry the model's.
    pub entity: u64,
    /// Its number among the file's bodies, from 0, those of the layers of composite parts counted
    /// with the others: its place in [`Imported::bodies`] when these were bodies too. What was
    /// saved by such a place is found by it ([`Imported::numbered`]).
    pub number: usize,
    /// Its name.
    pub name: String,
    /// Solid or sheet, as the file states it: a surface model's shells may still close, and
    /// its build then gives material ([`ShellRole::Model`](crate::ShellRole), [`Built::kind`](crate::Built)).
    pub kind: SolidOrSheet,
    /// The first representation (entity id, in id order) that lists it, of a part's if there is
    /// one before those of layers; `None` for a body of
    /// the file's unlisted topology (a file whose topology no representation lists, read in
    /// its one geometric representation context).
    pub representation: Option<u64>,
    /// The units and uncertainty of that representation's context.
    pub context: Resolved,
    /// Its shells: a solid's outer shell first, then its voids.
    pub shells: Vec<ShellPlan>,
    /// How tight its build proves its gaps: the read's [`ReadOptions::proved_to`].
    pub proved_to: ProvedTo,
}

impl ImportedBody {
    /// The [`number`](Self::number) of a body that is not of an [`Imported`] file: no body of
    /// one has it.
    pub const UNNUMBERED: usize = usize::MAX;
}

/// The result of a read.
///
/// SP2 adds each body's `Brep` and its findings to [`ImportedBody`]; the rest is as built here.
#[derive(Clone, Debug, PartialEq)]
pub struct Imported {
    /// The bodies, in the order of the first representations that list them, then of their
    /// items.
    pub bodies: Vec<ImportedBody>,
    /// The bodies only the layers of composite parts list, in the same order: no bodies of a
    /// part. [`composite::read`](crate::composite::read) has the layers.
    pub layers: Vec<ImportedBody>,
    /// The file's parts, the assembly expanded into instances, and every body with its
    /// placement in the world frame (SP8).
    pub products: ProductTree,
    /// The tessellated geometry the file's representations list, by entity id, not read yet
    /// ([`tessellated::read`](crate::tessellated::read), which [`import`](crate::import)
    /// calls).
    pub meshes: Vec<ListedMesh>,
    /// The bodies not in `bodies`, each with its reason.
    pub skipped: Vec<Skipped>,
    /// What else the read has to say.
    pub report: ImportReport,
}

impl Imported {
    /// The body of number `number` ([`ImportedBody::number`]), one of a part or of a layer.
    #[must_use]
    pub fn numbered(&self, number: usize) -> Option<&ImportedBody> {
        [&self.bodies, &self.layers].into_iter().find_map(|l| {
            let at = l.binary_search_by_key(&number, |b| b.number).ok()?;
            l.get(at)
        })
    }
}

/// Read the solids and sheets of an exchange.
///
/// A file whose representation context names no length unit or plane angle unit is refused
/// unless [`ReadOptions::assume_units`] supplies them; the units used are in
/// [`ImportedBody::context`], and an assumption is in [`ImportReport::assumed`]. A body whose
/// entities are not what its kind needs is skipped with its reason; the rest are read.
pub fn read(ex: &Exchange, opts: &ReadOptions) -> Result<Imported, StepError> {
    Ok(read_with(ex, opts, None)?.0)
}

/// [`read`], and the tessellated solids, shells, wires and sets that others are left out of the
/// meshes for. Of these, those that did not read with `reads`, where given, are taken for none.
pub(crate) fn read_with(
    ex: &Exchange,
    opts: &ReadOptions,
    reads: Option<&mut Reads<'_>>,
) -> Result<(Imported, BTreeSet<u64>), StepError> {
    if opts.assume_units.is_some_and(|u| !units::assumable(u)) {
        return Err(StepError::BadAssumedUnits);
    }
    let declared = protocol::of_exchange(ex);
    // The layers of a composite part are products too, and no parts of it.
    let whole = product::read_assuming(ex, opts.assume_units)?;
    let without = composite::without_layers(ex, &whole);
    let products = without.as_ref().map_or(&whole, |w| &w.structure);
    let mut bodies = Vec::new();
    let mut layers = Vec::new();
    let mut number = 0;
    let mut skipped = Vec::new();
    let early = ex.ends_early.map(ImportWarning::EndsEarly);
    let doubts = declared.doubt.iter().cloned().map(ImportWarning::Protocol);
    let mut warnings: Vec<ImportWarning> = early.into_iter().chain(doubts).collect();
    let mut assumed = Vec::new();
    let mut resolve = |representation: Option<u64>, ctx: Option<u64>| {
        let found = units::resolve_noting(ex, ctx, opts.assume_units);
        let (context, unreadable) = found.map_err(|f| match f {
            UnitsFault::Missing(missing) => match representation {
                Some(representation) => StepError::NoUnits {
                    representation,
                    missing,
                },
                None => match ctx {
                    Some(context) => StepError::UnlistedNoUnits { context, missing },
                    None => StepError::UnlistedContext {
                        contexts: Vec::new(),
                    },
                },
            },
            // Only a context names units, so only one can name two: `ctx` is that context.
            UnitsFault::Conflicting(which) => StepError::ConflictingUnits {
                context: ctx.or(representation).unwrap_or_default(),
                which,
            },
        })?;
        if context.assumed.any() {
            assumed.push(AssumedUnits {
                representation,
                units: context.units,
                which: context.assumed,
            });
        }
        if context.several_uncertainties {
            warnings.push(ImportWarning::SeveralUncertainties { representation });
        }
        for (kind, unit) in unreadable.units {
            let (size, assumed) = match kind {
                UnitKind::Angle => (context.units.ang, context.assumed.angle),
                _ => (context.units.len, context.assumed.length),
            };
            warnings.push(unreadable_unit(representation, unit, kind, size, assumed));
        }
        for measure in unreadable.uncertainties {
            warnings.push(ImportWarning::IgnoredUncertainty {
                representation,
                measure,
            });
        }
        for undefined in unreadable.prefixes {
            warnings.push(ImportWarning::UnknownPrefix {
                representation,
                undefined,
            });
        }
        Ok::<_, StepError>(context)
    };
    // One body's plan into `bodies` (a surface model's closed shells beside open ones each a
    // body of its own, [`skeleton::pieces`], every piece under the model's entity, name and
    // place), or its fault into `skipped`.
    let mut plan =
        |entity: u64, name: &str, representation: Option<u64>, context: Resolved, planned, of| {
            let list = match of {
                Of::Part => &mut bodies,
                Of::Layer => &mut layers,
            };
            match planned {
                Ok(p) => {
                    for (kind, shells) in skeleton::pieces(p) {
                        list.push(ImportedBody {
                            entity,
                            number,
                            name: name.to_owned(),
                            kind,
                            representation,
                            context,
                            shells,
                            proved_to: opts.proved_to,
                        });
                        number += 1;
                    }
                }
                Err(e) => skipped.push(Skipped {
                    entity,
                    why: SkipReason::Malformed(Box::new(e)),
                }),
            }
        };
    // Whether a representation the products reach lists something read as a body: a body,
    // or a tessellated item (read by `tessellated`). Only a file whose representations list
    // none is read from its unlisted topology (below).
    let mut lists_any = false;
    // The first representation of a part that lists each body: a body one lists is read by it,
    // also where a layer lists it before. The others are the layers'. Both structures have the
    // same representations.
    let mut own: BTreeMap<u64, usize> = BTreeMap::new();
    for (r, rep) in products.representations.iter().enumerate() {
        for i in &rep.items {
            if matches!(i.kind, ItemKind::Body(_)) {
                own.entry(i.entity).or_insert(r);
            }
        }
    }
    let mut contexts: BTreeMap<usize, Resolved> = BTreeMap::new();
    for (r, rep) in products.representations.iter().enumerate() {
        if rep.items.iter().any(|i| own.get(&i.entity) == Some(&r)) {
            contexts.insert(r, resolve(Some(rep.entity), rep.context)?);
        }
    }
    let mut no_units: Vec<(u64, &product::Representation)> = Vec::new();
    let mut seen = BTreeSet::new();
    for (r, rep) in whole.representations.iter().enumerate() {
        lists_any |= rep.items.iter().any(|i| match &i.kind {
            ItemKind::Body(_) => true,
            ItemKind::Other(name) => tessellated::is_name(name),
            _ => false,
        });
        let listed: Vec<_> = rep
            .items
            .iter()
            .filter_map(|i| match i.kind {
                ItemKind::Body(k) if seen.insert(i.entity) => Some((i, k)),
                _ => None,
            })
            .collect();
        for (item, kind) in listed {
            let (r, of) = match own.get(&item.entity) {
                Some(&own) => (own, Of::Part),
                None => (r, Of::Layer),
            };
            let representation = whole.representations.get(r).map(|r| r.entity);
            let context = match contexts.get(&r) {
                Some(context) => Ok(*context),
                None => resolve(representation, rep.context),
            };
            // Units that do not read refuse a part's shape (above), not a layer's.
            let Ok(context) = context else {
                no_units.push((item.entity, rep));
                continue;
            };
            contexts.insert(r, context);
            let planned = skeleton::body(ex, item.entity, kind, opts.closed_models);
            plan(
                item.entity,
                &item.name,
                representation,
                context,
                planned,
                of,
            );
        }
    }
    // The representations whose units are said, where they were assumed.
    let entity = |r: usize| whole.representations.get(r).map(|r| r.entity);
    let mut said: BTreeSet<u64> = contexts.keys().filter_map(|&r| entity(r)).collect();
    // The pin reads unlisted topology only when nothing is planned (its `with_selection_mode`),
    // and it plans the bodies and tessellated items of every representation, also one no
    // product reaches (its `loose` pass), as `tessellated` reads them: so a file is read from
    // its unlisted topology only when no representation at all lists one. The whole-file scan
    // runs only when the products' representations list none.
    if !lists_any && !any_representation_lists_a_body(ex) {
        let roots = skeleton::unlisted(ex);
        if !roots.is_empty() {
            // The file's topology is listed by no representation: it is read in the file's
            // one 3D geometric representation context, the only one that can be its units
            // (a 2D draughting context beside it holds no topology). With several, which one
            // is not said, so the read refuses; with none, only assumed units read it.
            let contexts: Vec<u64> = ex
                .instances()
                .filter(|(_, e)| is_3d_context(e))
                .map(|(id, _)| id)
                .collect();
            if contexts.len() > 1 {
                return Err(StepError::UnlistedContext { contexts });
            }
            let context = resolve(None, contexts.first().copied())?;
            for (id, kind) in roots {
                let name = ex
                    .get(id)
                    .and_then(|e| e.params().first())
                    .and_then(Param::as_str)
                    .unwrap_or_default()
                    .to_owned();
                let planned = skeleton::unlisted_body(ex, id, kind, opts.closed_models);
                plan(id, &name, None, context, planned, Of::Part);
            }
        }
    }
    for (entity, rep) in no_units {
        if let Err(fault) = units::resolve(ex, rep.context, opts.assume_units) {
            let why = P21Error::entity(rep.entity, EntityCause::Units(fault));
            let why = SkipReason::Malformed(Box::new(why));
            skipped.push(Skipped { entity, why });
        }
    }
    let mut contexts = Contexts::new(ex, opts);
    let (meshes, mut holders, holding) = tessellated::listed(ex, &mut contexts, reads);
    let read_in: BTreeMap<u64, u64> = meshes
        .iter()
        .map(|m| (m.entity, m.representation))
        .collect();
    let mut lengths = Lengths::default();
    let mut placing = Vec::new();
    for m in &meshes {
        let length = contexts.length(m.context);
        lengths.meshes.insert(m.representation, length);
        placing.push((m.representation, m.context));
    }
    // Those that maps have their origins in: one can list no more than that. The layers'
    // representations have their lengths too, to number the bodies by; only what a part's rest on
    // is said. Both structures have the same representations, a layer's without items in `products`.
    let origins: BTreeSet<usize> = whole.maps.iter().map(|m| m.representation).collect();
    let of_parts: BTreeSet<usize> = products.maps.iter().map(|m| m.representation).collect();
    let body = |i: &product::Item| matches!(i.kind, ItemKind::Body(_));
    let mapped = |i: &product::Item| matches!(i.kind, ItemKind::Mapped { .. });
    let mesh = |i: &product::Item| read_in.contains_key(&i.entity);
    let both = whole.representations.iter().zip(&products.representations);
    for (at, (r, own)) in both.enumerate() {
        if r.items.iter().any(body) {
            let units = units::resolve(ex, r.context, opts.assume_units);
            lengths.bodies.insert(r.entity, units.map(|c| c.units.len));
        }
        if r.items.iter().any(|i| mesh(i) || mapped(i)) || origins.contains(&at) {
            let length = contexts.length(r.context);
            lengths.meshes.insert(r.entity, length);
        }
        let any = |i: &product::Item| body(i) || mesh(i) || mapped(i);
        if own.items.iter().any(any) || of_parts.contains(&at) {
            placing.push((r.entity, r.context));
        }
    }
    // A body or mesh is read in the first representation that lists it and placed by each, scaled
    // by the length of both, and a mapped item is placed by the length of the one that lists it
    // and of the one its map has the origin in: so what the length rests on is said of each.
    for (representation, context) in placing {
        if !said.insert(representation) {
            continue;
        }
        let length = lengths.meshes.get(&representation);
        let length = length.or_else(|| lengths.bodies.get(&representation));
        let Some(&Ok(mm)) = length else {
            continue;
        };
        let units = contexts.assumed(context);
        for &(kind, unit) in &contexts.get(context).unreadable {
            if kind == UnitKind::Length {
                let representation = Some(representation);
                let assumed = units.is_some();
                warnings.push(unreadable_unit(representation, unit, kind, mm, assumed));
            }
        }
        if let Some(units) = units {
            assumed.push(AssumedUnits {
                representation: Some(representation),
                units,
                which: MissingUnits {
                    length: true,
                    angle: false,
                },
            });
        }
        for undefined in &contexts.get(context).undefined_prefixes {
            if undefined.kind == UnitKind::Length {
                warnings.push(ImportWarning::UnknownPrefix {
                    representation: Some(representation),
                    undefined: undefined.clone(),
                });
            }
        }
    }
    // Those of the bodies came first, whatever their representations.
    assumed.sort_by_key(|a: &AssumedUnits| a.representation);
    let (marked, marks) = shapes::alternatives(ex, products);
    let plain = products::plain_links(products);
    let alternatives = shapes::kept_apart(products, &plain, marked);
    let (mut tree, left_out) = products::tree(
        products,
        &plain,
        &lengths,
        BTreeMap::new(),
        &read_in,
        &mut holders,
        &alternatives,
    )?;
    if without.is_some() || !alternatives.is_empty() {
        // perf: a second walk of the bodies, for a file with layers or alternatives only.
        // A body a part lists is read in that part's representation, wherever it is placed. Only
        // the bodies' places are asked for here.
        let of_bodies = own.iter().filter_map(|(b, &r)| Some((*b, entity(r)?)));
        let was = products::tree(
            &whole,
            &products::plain_links(&whole),
            &lengths,
            of_bodies.collect(),
            &BTreeMap::new(),
            &mut tessellated::Holders::default(),
            &shapes::Alternatives::new(),
        )?;
        let is_alternative =
            |d, rep| shapes::is_alternative(products, &plain, &alternatives, d, rep);
        let was = products::Whole::new(was);
        products::number_as(&mut tree, was, &lengths, is_alternative);
    }
    if let Some(without) = &without {
        warnings.push(without.warning.clone());
    }
    warnings.extend(left_out);
    let (left_out, managed) = external::fill(ex, products, &mut tree.parts);
    warnings.extend(left_out);
    if holders.short() {
        warnings.push(ImportWarning::FacesNotCompared {
            limit: tessellated::MAX_LOOK_UPS,
        });
    }
    if bodies.is_empty() && skipped.is_empty() {
        warnings.push(if meshes.is_empty() {
            ImportWarning::NoBodies
        } else {
            ImportWarning::OnlyMeshes {
                meshes: meshes.len(),
            }
        });
    }
    let taken = bodies.iter().chain(&layers).map(|b| b.entity);
    let taken = taken.chain(skipped.iter().map(|s| s.entity)).collect();
    let mut read = tessellated::parts(ex, &meshes);
    read.extend(marks);
    let files = tree.parts.iter().flat_map(|p| &p.external_files);
    let layered = without.map_or_default(|w| w.taken);
    warnings.extend(unused::warnings(
        ex,
        &taken,
        files.map(|f| f.document).chain(managed),
        &read,
        layered,
    ));
    let imported = Imported {
        bodies,
        layers,
        products: tree,
        meshes,
        skipped,
        report: ImportReport {
            declared,
            warnings,
            assumed,
            raised: Vec::new(),
        },
    };
    Ok((imported, holding))
}

/// Whose a body is.
#[derive(Clone, Copy)]
enum Of {
    Part,
    Layer,
}

/// The warning that `unit` of `representation`'s context, a unit of `kind`, cannot be read:
/// `size` is the one `assumed` for it, else that of another unit the context names.
const fn unreadable_unit(
    representation: Option<u64>,
    unit: u64,
    kind: UnitKind,
    size: f64,
    assumed: bool,
) -> ImportWarning {
    if assumed {
        ImportWarning::UnreadableUnit {
            representation,
            unit,
            kind,
            size,
        }
    } else {
        ImportWarning::IgnoredUnit {
            representation,
            unit,
            kind,
            size,
        }
    }
}

/// Whether any representation entity of the file, reached by a product or not, lists a body or
/// a tessellated item (the pin's `rd.reps`, every representation, with `is_solid_item` or
/// `tessellated::is_item` items).
fn any_representation_lists_a_body(ex: &Exchange) -> bool {
    ex.instances().any(|(_, e)| {
        product::representation_params(e)
            .and_then(|p| p.get(1))
            .and_then(Param::as_list)
            .is_some_and(|items| {
                items.iter().filter_map(Param::as_ref_id).any(|i| {
                    ex.get(i).is_some_and(|ie| {
                        product::body_kind(ie.name()).is_some() || tessellated::is_item(ie)
                    })
                })
            })
    })
}

/// Whether an instance is a geometric representation context of three dimensions, or one
/// whose dimension is not a number (counted, so the read never guesses past it).
fn is_3d_context(e: &Instance) -> bool {
    e.record("GEOMETRIC_REPRESENTATION_CONTEXT")
        .is_some_and(|p| p.last().and_then(Param::as_i64).is_none_or(|d| d == 3))
}
