//! The geometry of a via at a point of a route: its shapes on conductor
//! layers as metal of the net, its shapes on cut layers as cuts, as
//! [the module](super) describes.

use std::collections::{HashMap, HashSet};

use ariadne_pnr::def::{GeneratedVia, ViaDefinition, ViaGeometry, ViaReference};
use ariadne_pnr::lef::{LayerKind, ViaShape as LefShape};

use crate::layout::landing::Patch;
use crate::resistance::{validate_polygon, Segment};

use super::{checked, Cut, Error, Place, Reader, Rect};

/// The cuts a generated via may hold.
const MAX_CUTS: i64 = 4096;

/// A shape of a via about its origin: a rectangle by two corners, or a
/// ring, each on a LEF layer.
enum Shape {
    Rect {
        layer: String,
        rect: Rect,
    },
    Polygon {
        layer: String,
        points: Vec<(i128, i128)>,
    },
}

impl Shape {
    fn layer(&self) -> &str {
        match self {
            Self::Rect { layer, .. } | Self::Polygon { layer, .. } => layer,
        }
    }

    /// The shape turned by `orientation` about the origin and moved to `at`.
    fn placed(
        &self,
        orientation: Option<ariadne_pnr::geometry::Orientation>,
        at: (i64, i64),
    ) -> Self {
        let turn = |(x, y): (i128, i128)| -> (i128, i128) {
            let (x, y) = orientation.map_or((x, y), |o| o.rotate(x, y));
            (x + i128::from(at.0), y + i128::from(at.1))
        };
        match self {
            Self::Rect { layer, rect } => Self::Rect {
                layer: layer.clone(),
                rect: Rect::new(turn(rect.min), turn(rect.max)),
            },
            Self::Polygon { layer, points } => Self::Polygon {
                layer: layer.clone(),
                points: points.iter().map(|&point| turn(point)).collect(),
            },
        }
    }
}

/// Places the via of `net` at `at`, where the wire arrives on `from`,
/// and returns the conductor the wire goes on to.
pub(super) fn place(
    reader: &mut Reader,
    net: &str,
    via: &ViaReference,
    at: (i64, i64),
    from: &str,
) -> Result<String, Error> {
    let place = Place::Via {
        net: net.to_owned(),
        via: via.name.clone(),
        at,
    };
    let shapes: Vec<Shape> = shapes(reader, via, &place)?
        .iter()
        .map(|shape| shape.placed(via.orientation, at))
        .collect();
    // The conductors the via names, in the LEF's stack order.
    let mut conductors: Vec<(usize, &str)> = Vec::new();
    for shape in &shapes {
        if let Some((index, layer)) = reader
            .technology
            .layers
            .iter()
            .enumerate()
            .find(|(_, layer)| layer.name == shape.layer())
        {
            if matches!(layer.kind, LayerKind::Routing(_) | LayerKind::Masterslice)
                && !conductors.iter().any(|(_, name)| *name == layer.name)
            {
                conductors.push((index, layer.name.as_str()));
            }
        }
    }
    // Stack order, whatever order the via lists its shapes in.
    conductors.sort_unstable_by_key(|&(index, _)| index);
    let from_index = conductors
        .iter()
        .find(|(_, name)| *name == from)
        .map(|&(index, _)| index)
        .ok_or_else(|| Error::Unsupported {
            what: "a via that does not lead on from the layer of its wire",
            at: place.clone(),
        })?;
    // The wire goes on to the conductor of the via farthest from `from`
    // in the LEF's stack, the upper one of two as far.
    let next = conductors
        .iter()
        .filter(|(index, _)| *index != from_index)
        .max_by_key(|(index, _)| index.abs_diff(from_index))
        .map(|(_, name)| (*name).to_owned())
        .ok_or_else(|| Error::Unsupported {
            what: "a via that leads on to no other conductor",
            at: place.clone(),
        })?;
    // Only this placement's enclosures are eligible landings. Wires
    // and enclosures placed by other vias can mask a displaced cut.
    let mut enclosures: HashMap<&str, Vec<Vec<Segment>>> = HashMap::new();
    let mut cuts = Vec::new();
    for shape in &shapes {
        let layer = shape.layer();
        let kind = reader.lef_layer(layer).map(|layer| &layer.kind);
        match kind {
            Some(LayerKind::Cut(_)) => cuts.push(shape),
            Some(LayerKind::Routing(_) | LayerKind::Masterslice) => {
                let start = reader.shapes.len();
                match shape {
                    Shape::Rect { rect, .. } => reader.rect(layer, net, *rect, &place)?,
                    Shape::Polygon { points, .. } => reader.polygon(layer, net, points, &place)?,
                }
                for enclosure in &reader.shapes[start..] {
                    let outline = validate_polygon(&enclosure.outline, None).map_err(|source| {
                        Error::InvalidViaEnclosure {
                            layer: layer.to_owned(),
                            source: Box::new(source),
                            at: place.clone(),
                        }
                    })?;
                    enclosures.entry(layer).or_default().push(outline);
                }
            }
            _ => {
                return Err(Error::Unsupported {
                    what: "a via shape on an overlap layer",
                    at: place.clone(),
                });
            }
        }
    }
    // The conductors the cuts of the via join to the one next above.
    let joined = cuts
        .into_iter()
        .map(|shape| cut(reader, shape, &conductors, &enclosures, &place))
        .collect::<Result<HashSet<_>, _>>()?;
    // Every transition of the via, a stacked one's each, needs its own
    // cut: another path of the net would hide one that is missing.
    if let Some(pair) = conductors
        .windows(2)
        .find(|pair| !joined.contains(&pair[0].0))
    {
        return Err(Error::ViaWithoutCut {
            lower: pair[0].1.to_owned(),
            upper: pair[1].1.to_owned(),
            at: place,
        });
    }
    Ok(next)
}

/// Adds each cut of the shape on a cut layer: a cut of the via layer of
/// the stackup between the via's conductors about that layer. Returns
/// the LEF index of the conductor below.
fn cut(
    reader: &mut Reader,
    shape: &Shape,
    conductors: &[(usize, &str)],
    enclosures: &HashMap<&str, Vec<Vec<Segment>>>,
    place: &Place,
) -> Result<usize, Error> {
    let Shape::Rect { rect, .. } = shape else {
        return Err(Error::Unsupported {
            what: "a polygon cut",
            at: place.clone(),
        });
    };
    let index = reader
        .technology
        .layers
        .iter()
        .position(|layer| layer.name == shape.layer())
        .expect("a declared layer");
    let lower = conductors
        .iter()
        .rev()
        .find(|(at, _)| *at < index)
        .copied()
        .ok_or_else(|| Error::Unsupported {
            what: "a cut layer with no conductor of its via below it",
            at: place.clone(),
        })?;
    let upper = conductors
        .iter()
        .find(|(at, _)| *at > index)
        .map(|(_, name)| *name)
        .ok_or_else(|| Error::Unsupported {
            what: "a cut layer with no conductor of its via above it",
            at: place.clone(),
        })?;
    let (via, via_layer) = reader.via_layer(lower.1, upper, place)?;
    let (width, height) = (rect.max.0 - rect.min.0, rect.max.1 - rect.min.1);
    let side = width as f64 * reader.dbu_um;
    let cut_width_um = via_layer.cut_width_um;
    if width != height
        || !cut_width_um.is_finite()
        || cut_width_um <= 0.0
        || (side - cut_width_um).abs() > cut_width_um * 1e-9
    {
        // A cut of the engines' limit fits; a vaster one is named by its bound.
        let found = |value: i128| i64::try_from(value).unwrap_or(i64::MAX);
        return Err(Error::CutFootprint {
            via: via_layer.name(),
            cut_width_um,
            found: (found(width), found(height)),
            at: place.clone(),
        });
    }
    if (rect.min.0 + rect.max.0) % 2 != 0 || (rect.min.1 + rect.max.1) % 2 != 0 {
        return Err(Error::HalfUnitCut { at: place.clone() });
    }
    let centre = checked(
        ((rect.min.0 + rect.max.0) / 2, (rect.min.1 + rect.max.1) / 2),
        place,
    )?;
    // Use the same footprint and positive-area test as Layout::resolve.
    let patch = Patch::Cut {
        centre,
        width_um: cut_width_um,
        dbu_um: reader.dbu_um,
    };
    for layer in [lower.1, upper] {
        if !enclosures
            .get(layer)
            .is_some_and(|outlines| outlines.iter().any(|outline| patch.overlaps(outline, &[])))
        {
            return Err(Error::ViaCutOffEnclosure {
                layer: layer.to_owned(),
                centre,
                at: place.clone(),
            });
        }
    }
    reader.cuts.push(Cut { via, centre });
    Ok(lower.0)
}

/// The shapes of the via about its origin: those of its `VIAS` entry in
/// the DEF, a fixed list or a generated array, or of its `VIA` in the LEF.
fn shapes(reader: &Reader, via: &ViaReference, place: &Place) -> Result<Vec<Shape>, Error> {
    if let Some(def_via) = reader.design.vias.iter().find(|v| v.name == via.name) {
        return match &def_via.definition {
            ViaDefinition::Fixed(list) => Ok(list
                .iter()
                .map(|shape| match &shape.geometry {
                    ViaGeometry::Rect([a, b]) => Shape::Rect {
                        layer: shape.layer.clone(),
                        rect: Rect::new(
                            (i128::from(a.0), i128::from(a.1)),
                            (i128::from(b.0), i128::from(b.1)),
                        ),
                    },
                    ViaGeometry::Polygon(points) => Shape::Polygon {
                        layer: shape.layer.clone(),
                        points: points
                            .iter()
                            .map(|&(x, y)| (i128::from(x), i128::from(y)))
                            .collect(),
                    },
                })
                .collect()),
            ViaDefinition::Generated(rule) => {
                roles(reader, rule, place)?;
                generated(rule, place)
            }
        };
    }
    let Some(lef_via) = reader.technology.vias.iter().find(|v| v.name == via.name) else {
        return Err(Error::Unsupported {
            what: "a via that neither the DEF nor the LEF defines",
            at: place.clone(),
        });
    };
    Ok(lef_via
        .layers
        .iter()
        .flat_map(|entry| {
            entry.shapes.iter().map(move |shape| match shape {
                LefShape::Rect { corners, .. } => Shape::Rect {
                    layer: entry.name.clone(),
                    rect: Rect::new(
                        (i128::from(corners[0].0), i128::from(corners[0].1)),
                        (i128::from(corners[1].0), i128::from(corners[1].1)),
                    ),
                },
                LefShape::Polygon { points, .. } => Shape::Polygon {
                    layer: entry.name.clone(),
                    points: points
                        .iter()
                        .map(|&(x, y)| (i128::from(x), i128::from(y)))
                        .collect(),
                },
            })
        })
        .collect())
}

/// Refuses a generated via whose `LAYERS` are not a conductor, a cut
/// layer above it and a conductor above that: each shape is read by the
/// kind of its layer, so a misnamed cut layer would draw cuts as metal.
fn roles(reader: &Reader, rule: &GeneratedVia, place: &Place) -> Result<(), Error> {
    let mut below = None;
    let roles = ["bottom conductor", "cut layer", "top conductor"];
    for (role, layer) in roles.into_iter().zip(&rule.layers) {
        let found = reader
            .technology
            .layers
            .iter()
            .enumerate()
            .find(|(_, declared)| declared.name == *layer)
            .filter(|(_, declared)| match declared.kind {
                LayerKind::Cut(_) => role == "cut layer",
                LayerKind::Routing(_) | LayerKind::Masterslice => role != "cut layer",
                _ => false,
            })
            .map(|(index, _)| index)
            .filter(|&index| below.is_none_or(|below| index > below));
        below = Some(found.ok_or_else(|| Error::ViaLayerRole {
            layer: layer.clone(),
            role,
            at: place.clone(),
        })?);
    }
    Ok(())
}

/// The shapes of a generated via about its origin: `ROWCOL` cuts of
/// `CUTSIZE` at `CUTSPACING`, the array centred on `ORIGIN`, and the two
/// enclosure rectangles, `ENCLOSURE` beyond the array, moved by `OFFSET`.
fn generated(rule: &GeneratedVia, place: &Place) -> Result<Vec<Shape>, Error> {
    let unsupported = |what: &'static str| Error::Unsupported {
        what,
        at: place.clone(),
    };
    if rule.pattern.is_some() {
        return Err(unsupported("a via with a cut pattern"));
    }
    let (cut_x, cut_y) = rule.cut_size;
    let (rows, columns) = rule.row_col.unwrap_or((1, 1));
    if cut_x <= 0 || cut_y <= 0 {
        return Err(unsupported("a via with a cut of no size"));
    }
    // The parser saw to it that the counts are positive.
    if rows.saturating_mul(columns) > MAX_CUTS {
        return Err(unsupported("a via with a cut array beyond 4096 cuts"));
    }
    let [bottom, cut, top] = &rule.layers;
    let (spacing_x, spacing_y) = rule.cut_spacing;
    let width =
        i128::from(columns) * i128::from(cut_x) + i128::from(columns - 1) * i128::from(spacing_x);
    let height =
        i128::from(rows) * i128::from(cut_y) + i128::from(rows - 1) * i128::from(spacing_y);
    let (origin_x, origin_y) = rule.origin.unwrap_or((0, 0));
    if width % 2 != 0 || height % 2 != 0 {
        return Err(unsupported(
            "a via whose cut array has no centre on the database grid",
        ));
    }
    let (left, low) = (
        i128::from(origin_x) - width / 2,
        i128::from(origin_y) - height / 2,
    );
    let mut shapes = Vec::with_capacity(rows as usize * columns as usize + 2);
    let (step_x, step_y) = (
        i128::from(cut_x) + i128::from(spacing_x),
        i128::from(cut_y) + i128::from(spacing_y),
    );
    for row in 0..i128::from(rows) {
        for column in 0..i128::from(columns) {
            let (x, y) = (left + column * step_x, low + row * step_y);
            shapes.push(Shape::Rect {
                layer: cut.clone(),
                rect: Rect::new((x, y), (x + i128::from(cut_x), y + i128::from(cut_y))),
            });
        }
    }
    let offset = rule.offset.unwrap_or([(0, 0); 2]);
    for (side, layer) in [bottom, top].into_iter().enumerate() {
        let (enclose_x, enclose_y) = rule.enclosure[side];
        let (dx, dy) = offset[side];
        shapes.push(Shape::Rect {
            layer: layer.clone(),
            rect: Rect::new(
                (
                    left - i128::from(enclose_x) + i128::from(dx),
                    low - i128::from(enclose_y) + i128::from(dy),
                ),
                (
                    left + width + i128::from(enclose_x) + i128::from(dx),
                    low + height + i128::from(enclose_y) + i128::from(dy),
                ),
            ),
        });
    }
    Ok(shapes)
}
