//! The names of the DEF, their escapes decoded, as
//! [the module](super) describes.

use std::collections::HashMap;

use crate::layout::PinKind;

use super::{Error, Reader};

/// The levels of `name`, split at each `divider` that no `\\` escapes,
/// the escapes decoded; one level when there is no divider.
pub(super) fn levels(name: &str, divider: Option<char>) -> Vec<String> {
    let mut levels = vec![String::new()];
    let mut characters = name.chars();
    while let Some(character) = characters.next() {
        let literal = match character {
            // A lone `\\` at the end escapes nothing and stays.
            '\\' => characters.next().unwrap_or(character),
            _ if Some(character) == divider => {
                levels.push(String::new());
                continue;
            }
            _ => character,
        };
        levels.last_mut().expect("never empty").push(literal);
    }
    levels
}

/// `name` as one level, its escapes decoded.
pub(super) fn decoded(name: &str) -> String {
    levels(name, None).concat()
}

/// `name` of a net or a port as the one level the model holds.
fn flat(name: &str, divider: char) -> Result<String, Error> {
    if levels(name, Some(divider)).len() > 1 {
        return Err(Error::HierarchicalName {
            name: name.to_owned(),
            divider,
        });
    }
    Ok(decoded(name))
}

/// Decodes the net names of the shapes and the names of the ports, which
/// the sub-readers carry as the DEF spells them.
pub(super) fn decode(reader: &mut Reader) -> Result<(), Error> {
    let divider = reader.design.divider_char;
    // The spelling each decoded net name was first met under.
    let mut spellings: HashMap<String, String> = HashMap::new();
    for net in reader.shapes.iter_mut().filter_map(|s| s.net.as_mut()) {
        let name = flat(net, divider)?;
        let first = spellings.entry(name.clone()).or_insert_with(|| net.clone());
        if first != net {
            return Err(Error::AmbiguousName {
                first: first.clone(),
                second: net.clone(),
            });
        }
        *net = name;
    }
    // Ports that decode alike are refused by the model as a repeated name.
    for pin in &mut reader.pins {
        if pin.kind == PinKind::Port {
            pin.name = flat(&pin.name, divider)?;
        }
    }
    Ok(())
}
