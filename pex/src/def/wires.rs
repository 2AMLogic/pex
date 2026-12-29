//! The routes of a net: the metal of their wires, the vias at their
//! points and their `RECT` patches, as [the module](super) describes.

use ariadne_pnr::def::{Net, RoutePoint, RouteSegment, RuleLayer, Taper};
use ariadne_pnr::lef::LayerKind;

use super::vias;
use super::{checked, Error, Place, Reader, Rect};

/// Reads every route of the net: each wire, the vias at its points and
/// its patches.
pub(super) fn route(reader: &mut Reader, net: &Net, special: bool) -> Result<(), Error> {
    for segment in net.routes.iter().flat_map(|route| &route.segments) {
        // The layer the wire leaving the point is on: the segment's,
        // then that of the last via at the point.
        let mut current: String = segment.layer.clone();
        let mut layer = current.as_str();
        let mut previous: Option<&RoutePoint> = None;
        // The direction of the stroke before, in the run since the last via.
        let mut incoming: Option<(i64, i64)> = None;
        for point in &segment.points {
            let (x, y) = point.location;
            let at = Place::Wire {
                net: net.name.clone(),
                layer: layer.to_owned(),
                at: (x, y),
            };
            checked((i128::from(x), i128::from(y)), &at)?;
            if let Some(from) = previous {
                let (width, extension) = width(reader, net, segment, special, layer, &at)?;
                stroke(
                    reader,
                    &net.name,
                    from,
                    point,
                    width,
                    extension,
                    special,
                    layer,
                    &mut incoming,
                )?;
            }
            for via in &point.vias {
                current = vias::place(reader, &net.name, via, point.location, layer)?;
                layer = current.as_str();
                incoming = None;
            }
            for patch in &point.patches {
                let [dx1, dy1, dx2, dy2] = *patch;
                let at = Place::Wire {
                    net: net.name.clone(),
                    layer: layer.to_owned(),
                    at: (x, y),
                };
                let rect = Rect::new(
                    (
                        i128::from(x) + i128::from(dx1),
                        i128::from(y) + i128::from(dy1),
                    ),
                    (
                        i128::from(x) + i128::from(dx2),
                        i128::from(y) + i128::from(dy2),
                    ),
                );
                reader.rect(layer, &net.name, rect, &at)?;
            }
            previous = Some(point);
        }
    }
    Ok(())
}

/// The width of the wire in database units, even and positive, and the
/// extension its rule gives, `None` when the wire has none.
fn width(
    reader: &Reader,
    net: &Net,
    segment: &RouteSegment,
    special: bool,
    layer: &str,
    at: &Place,
) -> Result<(i64, Option<i64>), Error> {
    let (width, extension) = if special {
        let width = segment.width.ok_or_else(|| Error::Unsupported {
            what: "a special wire that states no width",
            at: at.clone(),
        })?;
        (width, None)
    } else {
        // `TAPERRULE` names the rule, `TAPER` the layer's default, and
        // without either the net's rule applies.
        let rule = match (&segment.taper, &net.non_default_rule) {
            (Some(Taper::Rule(name)), _) | (None, Some(name)) => Some(name.as_str()),
            _ => None,
        };
        let rule = match rule {
            Some(name) => rule_layer(reader, net, name, layer)?,
            None => None,
        };
        match rule {
            Some(rule) => (rule.width, rule.wire_extension),
            None => match reader.lef_layer(layer).map(|layer| &layer.kind) {
                Some(LayerKind::Routing(routing)) => (routing.width, None),
                _ => {
                    return Err(Error::Unsupported {
                        what: "a wire on a layer that is not a routing layer",
                        at: at.clone(),
                    });
                }
            },
        }
    };
    if width <= 0 {
        return Err(Error::NonPositiveWireWidth {
            net: net.name.clone(),
            layer: layer.to_owned(),
            width,
        });
    }
    if width % 2 != 0 {
        return Err(Error::OddWireWidth {
            net: net.name.clone(),
            layer: layer.to_owned(),
            width,
        });
    }
    Ok((width, extension))
}

/// The entry of nondefault rule `name` for `layer`, `None` when the rule
/// has none for it.
fn rule_layer<'a>(
    reader: &'a Reader,
    net: &Net,
    name: &str,
    layer: &str,
) -> Result<Option<&'a RuleLayer>, Error> {
    let rule = reader
        .design
        .non_default_rules
        .iter()
        .find(|rule| rule.name == name)
        .ok_or_else(|| Error::UnknownRule {
            rule: name.to_owned(),
            net: net.name.clone(),
            layer: layer.to_owned(),
        })?;
    Ok(rule.layers.iter().find(|entry| entry.layer == layer))
}

/// The metal of the wire from `from` to `to`, of width `width`, on
/// `layer`: its body, a square at a bend of a special wire, or a square
/// for a wire of one point. `incoming` is the direction of the stroke
/// before on the run, which the stroke replaces.
#[allow(clippy::too_many_arguments)]
fn stroke(
    reader: &mut Reader,
    net: &str,
    from: &RoutePoint,
    to: &RoutePoint,
    width: i64,
    extension: Option<i64>,
    special: bool,
    layer: &str,
    incoming: &mut Option<(i64, i64)>,
) -> Result<(), Error> {
    let (x0, y0) = from.location;
    let (x1, y1) = to.location;
    let half = width / 2;
    // A point's extension is that of the wire arriving at it; a wire
    // leaving a point with a via takes the default of its layer.
    let arriving = || from.extension.filter(|_| from.vias.is_empty());
    let (before, after) = if special {
        (arriving().unwrap_or(0), to.extension.unwrap_or(0))
    } else {
        let default = extension.unwrap_or(half);
        (
            arriving().unwrap_or(default),
            to.extension.unwrap_or(default),
        )
    };
    let at = Place::Wire {
        net: net.to_owned(),
        layer: layer.to_owned(),
        at: (x0, y0),
    };
    let square = Rect::new(
        (
            i128::from(x0) - i128::from(half),
            i128::from(y0) - i128::from(half),
        ),
        (
            i128::from(x0) + i128::from(half),
            i128::from(y0) + i128::from(half),
        ),
    );
    let (dx, dy) = (x1 - x0, y1 - y0);
    if dx == 0 && dy == 0 {
        return match (before, after) {
            (0, 0) => Ok(()),
            (b, a) if b == half && a == half => reader.rect(layer, net, square, &at),
            _ => Err(Error::Unsupported {
                what: "a wire of one point with extensions of its own",
                at: at.clone(),
            }),
        };
    }
    if dx != 0 && dy != 0 {
        return Err(Error::Unsupported {
            what: "a wire that is not horizontal or vertical",
            at: at.clone(),
        });
    }
    // A special wire that states no extension at `from` joins the stroke
    // before: a square fills a bend, and a stroke that doubles back is
    // capped.
    let mut before = before;
    if special && from.extension.is_none() {
        if let Some(last) = *incoming {
            if (last.0 == 0) != (dx == 0) {
                reader.rect(layer, net, square, &at)?;
            } else if last.0.signum() != dx.signum() || last.1.signum() != dy.signum() {
                before = half;
            }
        }
    }
    *incoming = Some((dx, dy));
    let rect = if dy == 0 {
        let (lo, hi) = if x0 < x1 {
            (
                i128::from(x0) - i128::from(before),
                i128::from(x1) + i128::from(after),
            )
        } else {
            (
                i128::from(x1) - i128::from(after),
                i128::from(x0) + i128::from(before),
            )
        };
        Rect::new(
            (lo, i128::from(y0) - i128::from(half)),
            (hi, i128::from(y0) + i128::from(half)),
        )
    } else {
        let (lo, hi) = if y0 < y1 {
            (
                i128::from(y0) - i128::from(before),
                i128::from(y1) + i128::from(after),
            )
        } else {
            (
                i128::from(y1) - i128::from(after),
                i128::from(y0) + i128::from(before),
            )
        };
        Rect::new(
            (i128::from(x0) - i128::from(half), lo),
            (i128::from(x0) + i128::from(half), hi),
        )
    };
    reader.rect(layer, net, rect, &at)
}
