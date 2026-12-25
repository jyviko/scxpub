// Written for solidcorex. Apache-2.0.
//! What a file says about how its items look (PT29, the pin's `step_in` styles and layers):
//! each styled item's surface colour, its colour's name and its opacity; each presentation
//! layer and the items it holds; and the items the file marks invisible.
//!
//! - **Styles.** A `STYLED_ITEM` (or `OVER_RIDING_STYLED_ITEM`) styles its item with the
//!   first surface colour its style list reaches: a `COLOUR_RGB` (its name kept when the
//!   file gives one) or a `DRAUGHTING_PRE_DEFINED_COLOUR` (its name, the eight basic
//!   colours, white otherwise). A curve, point, symbol, text or null style, and a surface
//!   style's boundary, silhouette, segmentation, control-grid or parameter lines, are not
//!   the surface's colour and are not followed. The first styled item of an item wins.
//!   `SURFACE_STYLE_TRANSPARENT` gives its opacity (`1 - transparency`).
//! - **Layers.** Each `PRESENTATION_LAYER_ASSIGNMENT`: its name, description and the items
//!   assigned to it (a styled item stands for its item).
//! - **Invisibility.** An `INVISIBILITY` lists styled items, representations or layers: a
//!   representation hides every item it lists and those of the representations linked to it
//!   (`SHAPE_REPRESENTATION_RELATIONSHIP`), a layer every item assigned to it.
//!
//! Each search through a style list is bounded (the pin's 64 entities, 4 levels of nesting).

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use scx_p21::product::representation_params;
use scx_p21::{Exchange, Param};

/// Most entities one style search visits.
const MAX_STYLE_ENTITIES: usize = 64;
/// Deepest list nesting a style search follows.
const MAX_STYLE_DEPTH: usize = 4;

/// An item's surface look.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Style {
    /// sRGB, each in `[0, 1]`.
    pub colour: [f64; 3],
    /// The colour's name in the file (a `COLOUR_RGB`'s non-empty name, or a pre-defined
    /// colour's).
    pub name: Option<String>,
    /// Its opacity in `[0, 1]` (1 opaque), where the file gives a transparency.
    pub opacity: Option<f64>,
}

/// A presentation layer.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct Layer {
    /// The `PRESENTATION_LAYER_ASSIGNMENT`.
    pub entity: u64,
    /// Its name.
    pub name: String,
    /// Its description.
    pub description: String,
    /// The items assigned to it, in the file's order (a styled item as its item).
    pub items: Vec<u64>,
}

/// What a file says about how its items look.
#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct Presentation {
    /// Each styled item's surface look, by item.
    pub styles: BTreeMap<u64, Style>,
    /// The layers, by entity id.
    pub layers: Vec<Layer>,
    /// The items the file marks invisible.
    pub invisible: BTreeSet<u64>,
}

/// The file's styles, layers and invisible items.
#[must_use]
pub fn presentation(ex: &Exchange) -> Presentation {
    let mut styled: BTreeMap<u64, u64> = BTreeMap::new();
    let mut styles: BTreeMap<u64, Style> = BTreeMap::new();
    let mut layers = Vec::new();
    let mut reps: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
    let mut links: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
    let mut targets: Vec<u64> = Vec::new();
    // By id and not section by section: of two looks of an item the first counts.
    for (id, e) in ex.in_id_order().iter() {
        let p = e.params();
        let rf = |i: usize| p.get(i).and_then(Param::as_ref_id);
        let name = e.name();
        match name {
            "STYLED_ITEM" | "OVER_RIDING_STYLED_ITEM" if !e.is_complex() => {
                let Some(item) = rf(2) else { continue };
                styled.insert(id, item);
                if styles.contains_key(&item) {
                    continue;
                }
                if let Some((colour, cname)) = colour(ex, p.get(1)) {
                    styles.insert(
                        item,
                        Style {
                            colour,
                            name: cname,
                            opacity: transparency(ex, p.get(1)).map(|t| 1.0 - t),
                        },
                    );
                }
            }
            "PRESENTATION_LAYER_ASSIGNMENT" => layers.push((id, p.to_vec())),
            "INVISIBILITY" => {
                if let Some(items) = p.first().and_then(Param::as_list) {
                    targets.extend(items.iter().filter_map(Param::as_ref_id));
                }
            }
            "SHAPE_REPRESENTATION_RELATIONSHIP" | "REPRESENTATION_RELATIONSHIP"
                if !e.is_complex() =>
            {
                if let (Some(a), Some(b)) = (rf(2), rf(3)) {
                    links.entry(a).or_default().push(b);
                    links.entry(b).or_default().push(a);
                }
            }
            // A draughting model's items are drawn annotations: it hides as itself.
            _ if e.record("DRAUGHTING_MODEL").is_none() => {
                let items = representation_params(e).and_then(|p| p.get(1)?.as_list());
                if let Some(items) = items {
                    reps.insert(id, items.iter().filter_map(Param::as_ref_id).collect());
                }
            }
            _ => {}
        }
    }
    let item_of = |i: u64| styled.get(&i).copied().unwrap_or(i);
    let layers: Vec<Layer> = layers
        .into_iter()
        .map(|(entity, p)| {
            let s = |i: usize| p.get(i).and_then(Param::as_str).unwrap_or("").to_owned();
            let items = p
                .get(2)
                .and_then(Param::as_list)
                .unwrap_or(&[])
                .iter()
                .filter_map(Param::as_ref_id)
                .map(item_of)
                .collect();
            Layer {
                entity,
                name: s(0),
                description: s(1),
                items,
            }
        })
        .collect();
    let by_layer: BTreeMap<u64, &Layer> = layers.iter().map(|l| (l.entity, l)).collect();
    let mut invisible = BTreeSet::new();
    let mut seen = BTreeSet::new();
    let mut queue: Vec<u64> = targets.into_iter().map(item_of).collect();
    while let Some(t) = queue.pop() {
        if !seen.insert(t) {
            continue;
        }
        if let Some(l) = by_layer.get(&t) {
            queue.extend(l.items.iter().copied());
        } else if let Some(items) = reps.get(&t) {
            invisible.extend(items.iter().copied());
            queue.extend(links.get(&t).into_iter().flatten().copied());
        } else {
            invisible.insert(t);
        }
    }
    Presentation {
        styles,
        layers,
        invisible,
    }
}

/// The entities a style search does not follow: not the surface's colour.
fn not_surface(name: &str) -> bool {
    matches!(
        name,
        "CURVE_STYLE"
            | "CURVE_STYLE_RENDERING"
            | "POINT_STYLE"
            | "SYMBOL_STYLE"
            | "TEXT_STYLE"
            | "NULL_STYLE"
            | "SURFACE_STYLE_BOUNDARY"
            | "SURFACE_STYLE_SILHOUETTE"
            | "SURFACE_STYLE_SEGMENTATION_CURVE"
            | "SURFACE_STYLE_CONTROL_GRID"
            | "SURFACE_STYLE_PARAMETER_LINE"
    )
}

/// Pushes every reference in `p` (lists and typed values to [`MAX_STYLE_DEPTH`]).
fn refs(p: &Param, out: &mut VecDeque<u64>, depth: usize) {
    match p {
        Param::Ref(r) => out.push_back(*r),
        Param::List(v) if depth < MAX_STYLE_DEPTH => {
            for x in v {
                refs(x, out, depth + 1);
            }
        }
        Param::Typed { value, .. } if depth < MAX_STYLE_DEPTH => refs(value, out, depth + 1),
        _ => {}
    }
}

/// The bounded breadth-first search from a style list, in the file's order: the first
/// entity `hit` takes, skipping what `skip`
/// names (and not descending into it).
fn search<T>(
    ex: &Exchange,
    styles: Option<&Param>,
    skip: impl Fn(&str) -> bool,
    hit: impl Fn(&scx_p21::Instance) -> Option<T>,
) -> Option<T> {
    let mut queue: VecDeque<u64> = VecDeque::new();
    refs(styles?, &mut queue, 0);
    let mut seen = BTreeSet::new();
    while let Some(id) = queue.pop_front() {
        if seen.len() > MAX_STYLE_ENTITIES || !seen.insert(id) {
            continue;
        }
        let Some(e) = ex.get(id) else { continue };
        if skip(e.name()) {
            continue;
        }
        if let Some(t) = hit(e) {
            return Some(t);
        }
        for r in e.records() {
            for p in &r.params {
                refs(p, &mut queue, 0);
            }
        }
    }
    None
}

/// The surface colour a style list reaches first, with its name in the file.
fn colour(ex: &Exchange, styles: Option<&Param>) -> Option<([f64; 3], Option<String>)> {
    search(ex, styles, not_surface, |e| match e.name() {
        "COLOUR_RGB" => {
            let p = e.params();
            let c = |i: usize| p.get(i).and_then(Param::as_f64).map(|x| x.clamp(0.0, 1.0));
            let name = p
                .first()
                .and_then(Param::as_str)
                .filter(|s| !s.is_empty())
                .map(str::to_owned);
            Some(([c(1)?, c(2)?, c(3)?], name))
        }
        "DRAUGHTING_PRE_DEFINED_COLOUR" => {
            let named = e.params().first().and_then(Param::as_str).unwrap_or("");
            let rgb = match named {
                "red" => [1.0, 0.0, 0.0],
                "green" => [0.0, 1.0, 0.0],
                "blue" => [0.0, 0.0, 1.0],
                "yellow" => [1.0, 1.0, 0.0],
                "magenta" => [1.0, 0.0, 1.0],
                "cyan" => [0.0, 1.0, 1.0],
                "black" => [0.0, 0.0, 0.0],
                _ => [1.0, 1.0, 1.0],
            };
            Some((rgb, (!named.is_empty()).then(|| named.to_owned())))
        }
        _ => None,
    })
}

/// The transparency in `[0, 1]` a style list reaches first (0 opaque).
fn transparency(ex: &Exchange, styles: Option<&Param>) -> Option<f64> {
    search(
        ex,
        styles,
        |n| n == "COLOUR_RGB",
        |e| {
            (e.name() == "SURFACE_STYLE_TRANSPARENT").then(|| {
                e.params()
                    .first()
                    .and_then(Param::as_f64)
                    .filter(|x| x.is_finite())
                    .map(|x| x.clamp(0.0, 1.0))
            })?
        },
    )
}
