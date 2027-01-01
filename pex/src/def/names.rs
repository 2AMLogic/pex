//! The names of the DEF, their escapes decoded, as
//! [the module](super) describes.

use std::collections::HashMap;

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
pub(super) fn flat(name: &str, divider: char) -> Result<String, Error> {
    let mut path = levels(name, Some(divider));
    if path.len() > 1 {
        return Err(Error::HierarchicalName {
            name: name.to_owned(),
            divider,
        });
    }
    Ok(path.pop().expect("a name has at least one level"))
}

/// Decodes the net names of the shapes. Net records must have a single
/// spelling per name, while `+ NET` on a port is a reference.
pub(super) fn decode_nets(reader: &mut Reader) -> Result<(), Error> {
    let divider = reader.design.divider_char;
    let mut spellings = HashMap::new();
    for net in reader.design.nets.iter().chain(&reader.design.special_nets) {
        let first = spellings
            .entry(flat(&net.name, divider)?)
            .or_insert(&net.name);
        if *first != &net.name {
            return Err(Error::AmbiguousName {
                first: (*first).clone(),
                second: net.name.clone(),
            });
        }
    }
    for net in reader
        .shapes
        .iter_mut()
        .filter_map(|shape| shape.net.as_mut())
    {
        *net = flat(net, divider)?;
    }
    Ok(())
}
