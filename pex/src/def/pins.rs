//! The pins of the design: the `PINS` entries as ports, and the pins of
//! the instances a net connects, placed as their components are, as
//! [the module](super) describes.

use std::collections::HashMap;

use ariadne_pnr::def::{
    Component, Connection, PinDirection, PinShape, Placement, Position, EVERY_COMPONENT,
};
use ariadne_pnr::lef::{PinDirection as LefDirection, Shape as LefShape};

use crate::layout::{Pin, PinKind};
use crate::spef::Direction;

use super::{names, Error, Place, Reader, Rect, Warning};

/// Reads the `PINS` entries: every shape of a pin as metal of its net,
/// and its first rectangle as its terminal.
pub(super) fn ports(reader: &mut Reader) -> Result<(), Error> {
    for pin in &reader.design.pins {
        if pin.ports.is_empty() {
            reader.warnings.push(Warning::PortWithoutGeometry {
                pin: pin.name.clone(),
                net: pin.net.clone(),
            });
            continue;
        }
        let direction = match pin.direction {
            None => Direction::InOut,
            Some(PinDirection::Input) => Direction::Input,
            Some(PinDirection::Output) => Direction::Output,
            Some(PinDirection::Inout | PinDirection::Feedthru) => Direction::InOut,
        };
        let mut terminal: Option<Pin> = None;
        for port in &pin.ports {
            let first = port.shapes.first().map(layer).unwrap_or("");
            let position = position(&port.placement).ok_or_else(|| Error::Unsupported {
                what: "a port of a pin that states no placement",
                at: Place::Port {
                    pin: pin.name.clone(),
                    layer: first.to_owned(),
                },
            })?;
            // A port's shapes are turned by its orientation about the
            // origin, then moved to its location.
            let turn = |(x, y): (i64, i64)| -> (i128, i128) {
                let (x, y) = position.orientation.rotate(i128::from(x), i128::from(y));
                (
                    x + i128::from(position.location.0),
                    y + i128::from(position.location.1),
                )
            };
            for shape in &port.shapes {
                let layer = layer(shape);
                let at = Place::Port {
                    pin: pin.name.clone(),
                    layer: layer.to_owned(),
                };
                match shape {
                    PinShape::Rect { corners, .. } => {
                        let rect = Rect::new(turn(corners[0]), turn(corners[1]));
                        reader.rect(layer, &pin.net, rect, &at)?;
                        if terminal.is_none() && !rect.is_empty() {
                            let (min, max) = rect.corners(&at)?;
                            terminal = Some(Pin {
                                name: pin.name.clone(),
                                kind: PinKind::Port,
                                direction,
                                layer: layer.to_owned(),
                                min,
                                max,
                            });
                        }
                    }
                    PinShape::Polygon { points, .. } => {
                        let points: Vec<_> = points.iter().map(|&p| turn(p)).collect();
                        reader.polygon(layer, &pin.net, &points, &at)?;
                    }
                }
            }
        }
        reader
            .pins
            .push(terminal.ok_or_else(|| Error::PinWithoutRectangle {
                pin: pin.name.clone(),
            })?);
    }
    Ok(())
}

/// Reads the connections of the nets: each `( compName pinName )`, and
/// each `( * pinName )` for every component whose cell has the pin, as
/// the placed `PORT` geometry of the cell's pin.
pub(super) fn connections(reader: &mut Reader) -> Result<(), Error> {
    let divider = reader.design.divider_char;
    // The net each component pin was read under: once under one net.
    let mut seen: HashMap<(String, String), String> = HashMap::new();
    for net in reader.design.nets.iter().chain(&reader.design.special_nets) {
        for connection in &net.connections {
            match connection {
                Connection::Pin(name) => {
                    match reader.design.pins.iter().find(|pin| pin.name == *name) {
                        None => reader.warnings.push(Warning::NoPort {
                            net: net.name.clone(),
                            pin: name.clone(),
                        }),
                        Some(declared) if declared.net != net.name => {
                            return Err(Error::PinNetMismatch {
                                pin: name.clone(),
                                declared: declared.net.clone(),
                                net: net.name.clone(),
                            });
                        }
                        Some(_) => {}
                    }
                }
                Connection::Component { component, pin } => {
                    let components: Vec<&Component> = if component == EVERY_COMPONENT {
                        reader
                            .design
                            .wildcard_components(pin, |component, pin| {
                                reader
                                    .technology
                                    .macro_by_name(&component.model)
                                    .is_some_and(|macro_| {
                                        let pin = names::decoded(pin);
                                        macro_
                                            .pins
                                            .iter()
                                            .any(|declared| names::decoded(&declared.name) == pin)
                                    })
                            })
                            .ok_or_else(|| Error::UnknownPin {
                                component: component.clone(),
                                pin: pin.clone(),
                                net: net.name.clone(),
                                why: "no component's cell has a pin of that name",
                            })?
                    } else {
                        match reader
                            .design
                            .components
                            .iter()
                            .find(|candidate| candidate.name == *component)
                        {
                            Some(component) => vec![component],
                            None => {
                                return Err(Error::UnknownPin {
                                    component: component.clone(),
                                    pin: pin.clone(),
                                    net: net.name.clone(),
                                    why: "the design has no such component",
                                });
                            }
                        }
                    };
                    for component in components {
                        // A component pin is read once under a net. Under
                        // a second net its metal is read again, so the
                        // model reports the short, and the terminal stays
                        // with the first.
                        let with_pin = match seen.insert(
                            (component.name.clone(), names::decoded(pin)),
                            net.name.clone(),
                        ) {
                            None => true,
                            Some(previous) if previous == net.name => continue,
                            Some(_) => false,
                        };
                        component_pin(reader, component, pin, &net.name, divider, with_pin)?;
                    }
                }
            }
        }
    }
    Ok(())
}

/// The layer a shape of a DEF pin is on.
fn layer(shape: &PinShape) -> &str {
    match shape {
        PinShape::Rect { layer, .. } | PinShape::Polygon { layer, .. } => layer,
    }
}

/// Where a placed component or port sits, `None` when it is unplaced.
fn position(placement: &Placement) -> Option<Position> {
    match placement {
        Placement::Unplaced => None,
        Placement::Placed(position) | Placement::Fixed(position) | Placement::Cover(position) => {
            Some(*position)
        }
    }
}

/// Reads the pin of the placed component for `net`: every shape of its
/// `PORT` geometry as metal, and the first rectangle as its terminal
/// `compName:pinName` when `with_pin`.
fn component_pin(
    reader: &mut Reader,
    component: &Component,
    pin: &str,
    net: &str,
    divider: char,
    with_pin: bool,
) -> Result<(), Error> {
    let unknown = |why| Error::UnknownPin {
        component: component.name.clone(),
        pin: pin.to_owned(),
        net: net.to_owned(),
        why,
    };
    let position =
        position(&component.placement).ok_or_else(|| unknown("the component is not placed"))?;
    let macro_ = reader
        .technology
        .macro_by_name(&component.model)
        .ok_or_else(|| unknown("its cell is not in the library"))?;
    let size = macro_
        .size
        .ok_or_else(|| unknown("its cell declares no SIZE"))?;
    // The pin is known by its name with the escapes decoded.
    let name = names::decoded(pin);
    let mut named = macro_
        .pins
        .iter()
        .filter(|declared| names::decoded(&declared.name) == name);
    let declared = named
        .next()
        .ok_or_else(|| unknown("its cell has no pin of that name"))?;
    if let Some(other) = named.next() {
        return Err(Error::AmbiguousName {
            first: declared.name.clone(),
            second: other.name.clone(),
        });
    }
    let direction = match declared.direction {
        LefDirection::Input => Direction::Input,
        LefDirection::Output | LefDirection::OutputTristate => Direction::Output,
        LefDirection::Inout | LefDirection::Feedthru => Direction::InOut,
    };
    let path = names::levels(&component.name, Some(divider));
    // A point of the macro is taken from its origin to the cell's lower
    // left corner, turned and mirrored by the orientation about that
    // corner, then moved to the component's location.
    let turn = |(x, y): (i64, i64)| -> (i128, i128) {
        let (x, y) = position.orientation.place(
            (i128::from(size.0), i128::from(size.1)),
            (
                i128::from(x) + i128::from(macro_.origin.0),
                i128::from(y) + i128::from(macro_.origin.1),
            ),
        );
        (
            x + i128::from(position.location.0),
            y + i128::from(position.location.1),
        )
    };
    let mut terminal: Option<Pin> = None;
    for geometry in declared.ports.iter().flat_map(|port| &port.geometry) {
        let at = Place::Pin {
            pin: format!("{}:{pin}", component.name),
            layer: geometry.layer.clone(),
        };
        for shape in &geometry.shapes {
            match shape {
                LefShape::Rect(first, second) => {
                    let rect = Rect::new(turn(*first), turn(*second));
                    reader.rect(&geometry.layer, net, rect, &at)?;
                    if terminal.is_none() && !rect.is_empty() {
                        let (min, max) = rect.corners(&at)?;
                        terminal = Some(Pin {
                            name: name.clone(),
                            kind: PinKind::Instance { path: path.clone() },
                            direction,
                            layer: geometry.layer.clone(),
                            min,
                            max,
                        });
                    }
                }
                LefShape::Polygon(points) => {
                    let points: Vec<_> = points.iter().map(|&p| turn(p)).collect();
                    reader.polygon(&geometry.layer, net, &points, &at)?;
                }
            }
        }
    }
    if with_pin {
        let terminal = terminal.ok_or_else(|| Error::PinWithoutRectangle {
            pin: format!("{}:{name}", path.join("/")),
        })?;
        reader.pins.push(terminal);
    }
    Ok(())
}
