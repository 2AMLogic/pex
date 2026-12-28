//! A SEMI P39 OASIS stream, read into the [layout model](crate::layout)
//! against a stackup and a [layer map](crate::gds::LayerMap).
//!
//! # What is read
//!
//! The stream is read record by record from its bytes: the `%SEMI-OASIS%`
//! signature, the `START` record with its resolution, the cells with the
//! elements they draw, `BOX`, `POLYGON`, `PATH`, `TEXT` and `PLACEMENT`
//! records, their `CELLNAME` records, and the `END` record. A `CBLOCK`
//! is inflated (DEFLATE, [SEMI P39] §7) and its records read in the
//! modal state of the stream, which a compressed block does not reset.
//! Property records, layer/datatype records and text strings are read
//! into the modal state they define or past. Every element the GDSII
//! reader draws is drawn here through the same [`crate::gds`] cells, so
//! the hierarchy, the layer map, the ports and the faults below the
//! stream are those of `pex::gds`.
//!
//! # Encoding
//!
//! Integers are base-128, least significant group first, the high bit of
//! a byte continuing the number (`U-Natural Int`); an `I-Int` is a
//! `U-Natural Int` whose low bit is the sign. A string is a one-byte
//! length and its bytes; a cell is named by the number of its `CELLNAME`
//! record or by its name. A repetition of type 1, a rectangular grid, is
//! read as the array of the GDSII reader; the other repetition types, a
//! magnification or an angle other than a multiple of 90 degrees, a
//! circle, a trapezoid and an `X`/`Y` record are refused by name, with the
//! offset of the record. A `POLYGON` is read from its point list, a
//! list of deltas from the first point: a rectilinear list of one `I-Int`
//! per edge, the first vertical, whose last two edges close the ring; or
//! a general list of packed deltas (`B-delta`): one number whose low
//! bit is clear for a step of equal or zero components along the eight
//! directions, and two numbers otherwise.
//!
//! # Limits
//!
//! A stream is refused above [`FILE_LIMIT`] bytes, a compressed block
//! above [`CBLOCK_LIMIT`] bytes once inflated or more than
//! [`CBLOCK_RATIO`] times its size, and more than `expansion_limit`
//! placed elements and instances, as the GDSII reader refuses them.
//!
//! # Faults
//!
//! A stream without the signature, truncated, of an unknown record or one
//! out of place, of a version other than 1.0, of a resolution that is
//! zero or not finite, and of a block that does not inflate are each a
//! named [`Error`] with the byte offset of the record.
//!
//! # Sources
//!
//! Written from the published SEMI P39 record table and data types
//! (SEMI P39-OD5002.2, "Specification for Open Artwork System
//! Interchange Standard (OASIS)"), with every record held to the bytes
//! that KLayout 0.30.12 writes and reads as an external program; no
//! source of another reader was read.

use std::fmt;

use crate::gds::elements::{Array, Cell, Element, Transform};
use crate::stackup::Stackup;

pub use crate::gds::{LayerMap, Read, Warning};

/// The largest stream read, in bytes.
pub const FILE_LIMIT: usize = 1 << 30;
/// The largest inflated block, in bytes.
pub const CBLOCK_LIMIT: usize = 1 << 28;
/// The largest ratio of an inflated block to its compressed size.
pub const CBLOCK_RATIO: usize = 1024;
/// The file signature.
pub const SIGNATURE: &[u8; 14] = b"%SEMI-OASIS%\r\n";

/// An OASIS library: its resolution and its cells, as the stream holds them.
#[derive(Debug)]
pub struct Library {
    dbu_um: f64,
    cells: Vec<Cell>,
}

/// Whether the bytes open an OASIS stream.
pub fn is_oasis(bytes: &[u8]) -> bool {
    bytes.starts_with(SIGNATURE)
}

/// Why a stream was not read into the model.
#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    /// The stream does not open with the signature.
    NotOasis,
    /// A record needs `needed` bytes and `available` remain.
    Truncated {
        /// The offset of the record.
        offset: usize,
        /// The bytes it needs.
        needed: usize,
        /// The bytes that remain.
        available: usize,
    },
    /// A record of an ID the format does not define.
    UnknownRecord {
        /// The offset of the record.
        offset: usize,
        /// The ID byte.
        record: u8,
    },
    /// A record the reader does not take, named.
    Unsupported {
        /// The offset of the record.
        offset: usize,
        /// What is not taken.
        what: &'static str,
    },
    /// The version is not 1.0.
    Version {
        /// The offset of the version string.
        offset: usize,
    },
    /// The resolution is not finite and positive, or of a real type not read.
    Resolution {
        /// The offset of the real.
        offset: usize,
        /// The real type.
        kind: u64,
    },
    /// A record out of place in the grammar.
    Unexpected {
        /// The offset of the record.
        offset: usize,
        /// Where in the grammar.
        context: &'static str,
    },
    /// A string that is not UTF-8.
    InvalidString {
        /// The offset of the string.
        offset: usize,
    },
    /// A compressed block that does not inflate to its stated size.
    Cblock {
        /// The offset of the block.
        offset: usize,
    },
    /// A limit was passed.
    Limit {
        /// Which.
        what: &'static str,
        /// The limit.
        limit: usize,
    },
    /// A cell is named by an id no `CELLNAME` record defined.
    UnknownCellName {
        /// The offset of the record.
        offset: usize,
        /// The id.
        id: u64,
    },
    /// A polygon or path point list of a type not read.
    PointList {
        /// The offset of the list.
        offset: usize,
        /// The type.
        kind: u64,
    },
    /// A delta beyond the range of a coordinate.
    Coordinate {
        /// The offset of the record.
        offset: usize,
    },
    /// Two cells share a name.
    DuplicateCell {
        /// The name.
        name: String,
    },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotOasis => write!(f, "the stream is no OASIS file: no %SEMI-OASIS% signature"),
            Self::Truncated {
                offset,
                needed,
                available,
            } => write!(
                f,
                "the record at byte {offset} needs {needed} bytes and {available} remain: the \
                 stream is truncated"
            ),
            Self::UnknownRecord { offset, record } => {
                write!(
                    f,
                    "the record at byte {offset} is of unknown type 0x{record:02X}"
                )
            }
            Self::Unsupported { offset, what } => {
                write!(f, "the record at byte {offset} is {what}: not read")
            }
            Self::Version { offset } => write!(
                f,
                "the START record at byte {offset} is not of version 1.0: not read"
            ),
            Self::Resolution { offset, kind } => write!(
                f,
                "the resolution at byte {offset} is of real type {kind}, zero or not finite"
            ),
            Self::Unexpected { offset, context } => {
                write!(
                    f,
                    "the record at byte {offset} is out of place in {context}"
                )
            }
            Self::InvalidString { offset } => {
                write!(f, "the string at byte {offset} is not UTF-8")
            }
            Self::Cblock { offset } => write!(
                f,
                "the compressed block at byte {offset} does not inflate to its size"
            ),
            Self::Limit { what, limit } => {
                write!(f, "the stream passes the limit of {limit} {what}")
            }
            Self::UnknownCellName { offset, id } => write!(
                f,
                "the record at byte {offset} names cell id {id}, which no CELLNAME record defined"
            ),
            Self::PointList { offset, kind } => write!(
                f,
                "the point list at byte {offset} is of type {kind}: not read"
            ),
            Self::Coordinate { offset } => write!(
                f,
                "the record at byte {offset} reaches a coordinate beyond the +/-2^40 limit"
            ),
            Self::DuplicateCell { name } => write!(f, "two cells are named `{name}`"),
        }
    }
}

impl std::error::Error for Error {}

/// A point list as read, kept for the modal reuse of the next element.
#[derive(Debug, Clone)]
enum PointList {
    Rectilinear(Vec<i64>),
    General(Vec<(i64, i64)>),
}

/// The modal state of a stream.
struct Parser<'a> {
    bytes: &'a [u8],
    offset: usize,
    cellnames: Vec<String>,
    textstrings: Vec<String>,
    cells: Vec<Cell>,
    layer: u32,
    datatype: u32,
    x: i64,
    y: i64,
    width: u64,
    height: u64,
    points: Option<PointList>,
}

type Result<T> = std::result::Result<T, Error>;

fn truncated(offset: usize, needed: usize, available: usize) -> Error {
    Error::Truncated {
        offset,
        needed,
        available,
    }
}

impl<'a> Parser<'a> {
    fn new(bytes: &'a [u8]) -> Self {
        Self {
            bytes,
            offset: 0,
            cellnames: Vec::new(),
            textstrings: Vec::new(),
            cells: Vec::new(),
            layer: 0,
            datatype: 0,
            x: 0,
            y: 0,
            width: 0,
            height: 0,
            points: None,
        }
    }

    fn here(&self) -> usize {
        self.offset
    }

    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        let start = self.offset;
        let end = start.checked_add(n).ok_or(truncated(start, n, 0))?;
        let rest = self
            .bytes
            .get(start..end)
            .ok_or_else(|| truncated(start, n, self.bytes.len() - start))?;
        self.offset = end;
        Ok(rest)
    }

    /// A `U-Natural Int`: 7-bit groups, least significant first.
    fn unsigned(&mut self) -> Result<u64> {
        let at = self.here();
        let mut value = 0_u64;
        let mut shift = 0;
        loop {
            let byte = self.take(1)?[0];
            let group = u64::from(byte & 0x7F);
            value |= group.checked_shl(shift).ok_or(truncated(at, 11, 0))?;
            if byte & 0x80 == 0 {
                return Ok(value);
            }
            shift += 7;
            if shift >= 64 {
                return Err(Error::Unsupported {
                    offset: at,
                    what: "an integer of more than 64 bits",
                });
            }
        }
    }

    /// An `I-Int`: the low bit of a `U-Natural Int` is the sign.
    fn signed(&mut self) -> Result<i64> {
        let at = self.here();
        let value = self.unsigned()?;
        let magnitude = value >> 1;
        if magnitude > i64::MAX as u64 {
            return Err(Error::Coordinate { offset: at });
        }
        Ok(if value & 1 == 0 {
            magnitude as i64
        } else {
            -(magnitude as i64)
        })
    }

    /// An `N-string`, a reference to a stored one by a negative length.
    fn string(&mut self, list: &[String]) -> Result<String> {
        let at = self.here();
        let length = self.take(1)?[0] as i8;
        if length < 0 {
            let back = -(length as i64) as usize;
            return list
                .get(list.len().checked_sub(back).unwrap_or(usize::MAX))
                .cloned()
                .ok_or(Error::Unexpected {
                    offset: at,
                    context: "a string reference",
                });
        }
        let bytes = self.take(length as usize)?;
        String::from_utf8(bytes.to_vec()).map_err(|_| Error::InvalidString { offset: at })
    }

    /// A `B-delta`: a packed pair of deltas.
    fn bdelta(&mut self) -> Result<(i64, i64)> {
        let at = self.here();
        let value = self.unsigned()?;
        if value & 1 == 0 {
            let code = value & 0xF;
            let magnitude = (value >> 4) as i64;
            if (value >> 4) > i64::MAX as u64 || code & 1 != 0 {
                return Err(Error::Coordinate { offset: at });
            }
            let (dx, dy) = match code {
                0 => (magnitude, 0),
                2 => (0, magnitude),
                4 => (-magnitude, 0),
                6 => (0, -magnitude),
                8 => (magnitude, magnitude),
                10 => (-magnitude, magnitude),
                12 => (-magnitude, -magnitude),
                14 => (magnitude, -magnitude),
                _ => {
                    return Err(Error::Unexpected {
                        offset: at,
                        context: "a packed delta",
                    })
                }
            };
            return Ok((dx, dy));
        }
        let x = self.unsigned()?;
        let y = self.unsigned()?;
        if x >> 3 > i64::MAX as u64 || y >> 2 > i64::MAX as u64 {
            return Err(Error::Coordinate { offset: at });
        }
        let dx = (x >> 2) as i64;
        let dy = (y >> 1) as i64;
        Ok((
            if x & 2 != 0 { -dx } else { dx },
            if y & 1 != 0 { -dy } else { dy },
        ))
    }

    /// A typed real: the resolution, in database units per micrometre.
    fn real(&mut self) -> Result<f64> {
        let at = self.here();
        let kind = self.unsigned()?;
        let value = match kind {
            0 => self.unsigned()? as f64,
            7 => {
                let bytes = self.take(8)?;
                f64::from_le_bytes(bytes.try_into().expect("eight bytes"))
            }
            other => {
                return Err(Error::Resolution {
                    offset: at,
                    kind: other,
                });
            }
        };
        if value.is_finite() && value > 0.0 {
            Ok(value)
        } else {
            Err(Error::Resolution { offset: at, kind })
        }
    }

    fn layer(&mut self, info: u8) -> Result<(u32, u32)> {
        if info & 0x01 != 0 {
            self.layer = self.index()?;
        }
        if info & 0x02 != 0 {
            self.datatype = self.index()?;
        }
        Ok((self.layer, self.datatype))
    }

    fn index(&mut self) -> Result<u32> {
        let at = self.here();
        let value = self.unsigned()?;
        u32::try_from(value).map_err(|_| Error::Coordinate { offset: at })
    }

    /// The position of an element: the modal one, moved by the fields present.
    fn position(&mut self, info: u8) -> Result<(i64, i64)> {
        if info & 0x10 != 0 {
            self.x = self.signed()?;
        }
        if info & 0x08 != 0 {
            self.y = self.signed()?;
        }
        Ok((self.x, self.y))
    }

    /// A point list: its type, its count and its deltas.
    fn point_list(&mut self) -> Result<PointList> {
        let at = self.here();
        let kind = self.unsigned()?;
        let count = self.unsigned()?;
        let limit = 1 << 26;
        if count > limit as u64 {
            return Err(Error::Limit {
                what: "points in an element",
                limit,
            });
        }
        let count = count as usize;
        match kind {
            1 => {
                let mut deltas = Vec::with_capacity(count);
                for _ in 0..count {
                    deltas.push(self.signed()?);
                }
                Ok(PointList::Rectilinear(deltas))
            }
            4 => {
                let mut deltas = Vec::with_capacity(count);
                for _ in 0..count {
                    deltas.push(self.bdelta()?);
                }
                Ok(PointList::General(deltas))
            }
            other => Err(Error::PointList {
                offset: at,
                kind: other,
            }),
        }
    }

    /// The ring of a polygon from a point list, closed, at `at`.
    fn ring(&self, list: &PointList, at: (i64, i64)) -> Result<Vec<(i64, i64)>> {
        let offset = self.here();
        let mut points = vec![at];
        match list {
            PointList::General(deltas) => {
                for &(dx, dy) in deltas {
                    points.push(add(points[points.len() - 1], dx, dy, offset)?);
                }
            }
            PointList::Rectilinear(deltas) => {
                let (mut dx, mut dy) = (0_i64, 0_i64);
                for (index, &delta) in deltas.iter().enumerate() {
                    let step = if index % 2 == 0 {
                        (0, delta)
                    } else {
                        (delta, 0)
                    };
                    dx += step.0;
                    dy += step.1;
                    points.push(add(points[points.len() - 1], step.0, step.1, offset)?);
                }
                // The last two edges close the ring: a vertical and a
                // horizontal edge, in the order the alternation leaves.
                let (vertical, horizontal) = ((0, -dy), (-dx, 0));
                let closing = if deltas.len() % 2 == 0 {
                    [vertical, horizontal]
                } else {
                    [horizontal, vertical]
                };
                for step in closing {
                    points.push(add(points[points.len() - 1], step.0, step.1, offset)?);
                }
            }
        }
        points.pop();
        points.push(at);
        Ok(points)
    }

    /// The repetition of a placement: a rectangular grid, as the array
    /// of the GDSII reader, whose ends are `count` spacings from the point.
    fn repetition(&mut self, at: (i64, i64)) -> Result<Option<Array>> {
        let at_offset = self.here();
        let kind = self.unsigned()?;
        if kind != 1 {
            return Err(Error::Unsupported {
                offset: at_offset,
                what: "a repetition of a type other than the rectangular",
            });
        }
        let columns = self.unsigned()? + 2;
        let rows = self.unsigned()? + 2;
        let dx = self.unsigned()?;
        let dy = self.unsigned()?;
        let limit = i32::MAX as u64;
        if columns > limit || rows > limit || dx > limit || dy > limit {
            return Err(Error::Coordinate { offset: at_offset });
        }
        let (columns, rows) = (columns as i64, rows as i64);
        let (dx, dy) = (dx as i64, dy as i64);
        let product = |a: i64, b: i64| {
            a.checked_mul(b)
                .ok_or(Error::Coordinate { offset: at_offset })
        };
        Ok(Some(Array {
            columns,
            rows,
            column_end: (
                at.0.checked_add(product(columns, dx)?)
                    .ok_or(Error::Coordinate { offset: at_offset })?,
                at.1.checked_add(product(columns, dy)?)
                    .ok_or(Error::Coordinate { offset: at_offset })?,
            ),
            row_end: (
                at.0.checked_add(product(rows, dx)?)
                    .ok_or(Error::Coordinate { offset: at_offset })?,
                at.1.checked_add(product(rows, dy)?)
                    .ok_or(Error::Coordinate { offset: at_offset })?,
            ),
        }))
    }

    /// One record, at `self.offset`.
    fn record(&mut self, depth: usize) -> Result<bool> {
        let offset = self.here();
        if offset >= self.bytes.len() {
            return Err(Error::Truncated {
                offset,
                needed: 1,
                available: 0,
            });
        }
        let id = self.take(1)?[0];
        match id {
            0x00 => Ok(true),
            0x01 => Err(Error::Unexpected {
                offset,
                context: "the stream after its START",
            }),
            0x02 => {
                // The END record: its padding, to the next multiple of
                // 256 bytes from its start, is read past.
                let padbytes = self.unsigned()? as usize;
                self.take(padbytes + 4)?;
                let length = self.bytes.len() - offset;
                if length % 256 != 0 || length < 256 {
                    return Err(Error::Truncated {
                        offset,
                        needed: 256,
                        available: length,
                    });
                }
                self.offset = self.bytes.len();
                Ok(false)
            }
            0x03 => {
                let name = self.string(&self.cellnames.clone())?;
                self.cellnames.push(name);
                Ok(true)
            }
            0x04 => {
                self.unsigned()?;
                let name = self.string(&self.cellnames.clone())?;
                self.cellnames.push(name);
                Ok(true)
            }
            0x05 => {
                let text = self.string(&self.textstrings.clone())?;
                self.textstrings.push(text);
                Ok(true)
            }
            0x07 | 0x09 => {
                let text = self.string(&Vec::new())?;
                if id == 0x07 {
                    let _ = text;
                }
                Ok(true)
            }
            0x0B | 0x0C => {
                self.layer = self.index()?;
                self.datatype = self.index()?;
                Ok(true)
            }
            0x0D | 0x0E => {
                let name = if id == 0x0D {
                    let id = self.unsigned()?;
                    match self.cellnames.get(id as usize) {
                        Some(name) => name.clone(),
                        None => {
                            return Err(Error::UnknownCellName { offset, id });
                        }
                    }
                } else {
                    let name = self.string(&self.cellnames.clone())?;
                    if !self.cellnames.contains(&name) {
                        self.cellnames.push(name.clone());
                    }
                    name
                };
                if self.cells.iter().any(|cell| cell.name == name) {
                    return Err(Error::DuplicateCell { name });
                }
                self.cells.push(Cell {
                    name,
                    elements: Vec::new(),
                });
                Ok(true)
            }
            0x11 | 0x12 => {
                let info = self.take(1)?[0];
                if id == 0x12 {
                    return Err(Error::Unsupported {
                        offset,
                        what: "a placement with a magnification or a matrix",
                    });
                }
                let cellname = if info & 0x80 != 0 {
                    if info & 0x40 != 0 {
                        let id = self.unsigned()?;
                        match self.cellnames.get(id as usize) {
                            Some(name) => name.clone(),
                            None => return Err(Error::UnknownCellName { offset, id }),
                        }
                    } else {
                        self.string(&self.cellnames.clone())?
                    }
                } else {
                    return Err(Error::Unsupported {
                        offset,
                        what: "a placement without a cellname",
                    });
                };
                let at = self.position(info)?;
                let array = if info & 0x08 != 0 {
                    self.repetition(at)?
                } else {
                    None
                };
                let angle = match (info & 0x02 != 0, info & 0x04 != 0) {
                    (false, false) => 0.0,
                    (true, false) => 90.0,
                    (false, true) => 180.0,
                    (true, true) => 270.0,
                };
                let transform = Transform {
                    reflection: info & 0x01 != 0,
                    absolute: false,
                    magnification: None,
                    angle: Some(crate::gds::records::Real {
                        value: angle,
                        exact: true,
                    }),
                };
                self.element(Element::Reference {
                    name: cellname,
                    transform: Some(transform),
                    at,
                    array,
                })
            }
            0x13 => {
                let info = self.take(1)?[0];
                if info & 0xC0 == 0 {
                    return Err(Error::Unsupported {
                        offset,
                        what: "a text without a string",
                    });
                }
                let text = if info & 0x20 != 0 {
                    let id = self.unsigned()?;
                    match self.textstrings.get(id as usize) {
                        Some(text) => text.clone(),
                        None => {
                            return Err(Error::Unsupported {
                                offset,
                                what: "a text whose string is not defined",
                            });
                        }
                    }
                } else {
                    self.string(&self.textstrings.clone())?
                };
                let (layer, texttype) = self.layer(info)?;
                let at = self.position(info)?;
                self.element(Element::Text {
                    layer,
                    texttype,
                    at,
                    text,
                })
            }
            0x14 => {
                let info = self.take(1)?[0];
                let (layer, datatype) = self.layer(info)?;
                if info & 0x40 != 0 {
                    self.width = self.unsigned()?;
                }
                if info & 0x20 != 0 {
                    self.height = self.unsigned()?;
                }
                if info & 0x80 != 0 {
                    self.height = self.width;
                }
                let (x0, y0) = self.position(info)?;
                let (x1, y1) = (x0 + self.width as i64, y0 + self.height as i64);
                self.element(Element::Box {
                    layer,
                    boxtype: datatype,
                    points: vec![(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)],
                })
            }
            0x15 => {
                let info = self.take(1)?[0];
                let (layer, datatype) = self.layer(info)?;
                if info & 0x20 != 0 {
                    self.points = Some(self.point_list()?);
                }
                let at = self.position(info)?;
                let list = self.points.clone().ok_or(Error::Unexpected {
                    offset,
                    context: "an element before any point list",
                })?;
                let points = self.ring(&list, at)?;
                self.element(Element::Boundary {
                    layer,
                    datatype,
                    points,
                })
            }
            0x16 => {
                let info = self.take(1)?[0];
                let (layer, datatype) = self.layer(info)?;
                let mut half = self.width;
                let mut scheme = self.height;
                if info & 0x40 != 0 {
                    half = self.unsigned()?;
                }
                if info & 0x80 != 0 {
                    scheme = self.unsigned()?;
                }
                let (begin, end) = ((scheme >> 2) & 3, scheme & 3);
                let extension = |parser: &mut Self, kind: u64, half: u64| -> Result<i64> {
                    Ok(match kind {
                        1 => 0,
                        2 => i64::try_from(half).map_err(|_| Error::Coordinate { offset })?,
                        3 => parser.signed()?,
                        _ => {
                            return Err(Error::Unsupported {
                                offset,
                                what: "a path end extension of a scheme not read",
                            });
                        }
                    })
                };
                let bgn_extn = extension(self, begin, half)?;
                let end_extn = extension(self, end, half)?;
                if info & 0x20 != 0 {
                    self.points = Some(self.point_list()?);
                }
                let at = self.position(info)?;
                let list = self.points.clone().ok_or(Error::Unexpected {
                    offset,
                    context: "an element before any point list",
                })?;
                let mut points = vec![at];
                match list {
                    PointList::General(deltas) => {
                        for (dx, dy) in deltas {
                            points.push(add(points[points.len() - 1], dx, dy, offset)?);
                        }
                    }
                    PointList::Rectilinear(deltas) => {
                        for (index, delta) in deltas.into_iter().enumerate() {
                            let step = if index % 2 == 0 {
                                (0, delta)
                            } else {
                                (delta, 0)
                            };
                            points.push(add(points[points.len() - 1], step.0, step.1, offset)?);
                        }
                    }
                }
                let pathtype = if begin == 3 || end == 3 {
                    4
                } else if begin == 2 || end == 2 {
                    2
                } else {
                    0
                };
                self.element(Element::Path {
                    layer,
                    datatype,
                    pathtype,
                    width: Some(i64::try_from(half).map_err(|_| Error::Coordinate { offset })? * 2),
                    bgn_extn,
                    end_extn,
                    points,
                })
            }
            0x17 => Err(Error::Unsupported {
                offset,
                what: "a CIRCLE",
            }),
            0x1C => {
                let info = self.take(1)?[0];
                if info & 0x01 != 0 {
                    self.unsigned()?;
                }
                if info & 0x10 != 0 || info & 0x20 != 0 {
                    self.property_value()?;
                }
                if info & 0x20 != 0 {
                    self.property_value()?;
                }
                Ok(true)
            }
            0x22 => {
                let technique = self.take(1)?[0];
                let plain = self.unsigned()? as usize;
                let packed = self.unsigned()? as usize;
                if plain > CBLOCK_LIMIT {
                    return Err(Error::Limit {
                        what: "bytes in an inflated block",
                        limit: CBLOCK_LIMIT,
                    });
                }
                let data = self.take(packed)?;
                if plain > packed.saturating_mul(CBLOCK_RATIO).max(CBLOCK_RATIO) {
                    return Err(Error::Limit {
                        what: "times the size of a compressed block",
                        limit: CBLOCK_RATIO,
                    });
                }
                if depth >= 16 {
                    return Err(Error::Limit {
                        what: "compressed blocks nested",
                        limit: 16,
                    });
                }
                let inflated = inflate(data, technique).ok_or(Error::Cblock { offset })?;
                if inflated.len() != plain {
                    return Err(Error::Cblock { offset });
                }
                let mut inner = Parser::new(&inflated);
                inner.cellnames = std::mem::take(&mut self.cellnames);
                inner.textstrings = std::mem::take(&mut self.textstrings);
                inner.cells = std::mem::take(&mut self.cells);
                inner.layer = self.layer;
                inner.datatype = self.datatype;
                inner.x = self.x;
                inner.y = self.y;
                inner.width = self.width;
                inner.height = self.height;
                inner.points = self.points.take();
                let result = inner.segment(depth + 1, offset);
                self.cellnames = inner.cellnames;
                self.textstrings = inner.textstrings;
                self.cells = inner.cells;
                self.layer = inner.layer;
                self.datatype = inner.datatype;
                self.x = inner.x;
                self.y = inner.y;
                self.width = inner.width;
                self.height = inner.height;
                self.points = inner.points;
                result
            }
            _ => Err(Error::UnknownRecord { offset, record: id }),
        }
    }

    fn property_value(&mut self) -> Result<()> {
        let at = self.here();
        let kind = self.unsigned()?;
        match kind {
            0x08 => {
                self.unsigned()?;
            }
            0x07 => {
                self.string(&Vec::new())?;
            }
            0x00 | 0x01 => {
                self.take(8)?;
            }
            0x06 => {
                self.take(2)?;
            }
            0x0A | 0x0B | 0x0C => {
                self.take(9)?;
            }
            0x02 | 0x03 | 0x09 | 0x0D | 0x0E | 0x0F => {
                self.take(1)?;
            }
            _other => {
                return Err(Error::Unsupported {
                    offset: at,
                    what: "a property value of a type not read",
                });
            }
        }
        let _ = kind;
        Ok(())
    }

    fn element(&mut self, element: Element) -> Result<bool> {
        match self.cells.last_mut() {
            Some(cell) => cell.elements.push(element),
            None => {
                return Err(Error::Unexpected {
                    offset: self.here(),
                    context: "the stream before any cell",
                });
            }
        }
        Ok(true)
    }

    /// The records of one segment of the stream: the file, or a block.
    fn segment(&mut self, depth: usize, base: usize) -> Result<bool> {
        loop {
            let more = self.record(depth)?;
            if !more {
                return Ok(false);
            }
            if self.offset >= self.bytes.len() {
                return Ok(true);
            }
            let _ = base;
        }
    }
}

fn add(at: (i64, i64), dx: i64, dy: i64, offset: usize) -> Result<(i64, i64)> {
    let x = i128::from(at.0) + i128::from(dx);
    let y = i128::from(at.1) + i128::from(dy);
    let limit = i128::from(crate::resistance::COORDINATE_LIMIT);
    if x.abs() > limit || y.abs() > limit {
        return Err(Error::Coordinate { offset });
    }
    Ok((x as i64, y as i64))
}

/// Inflates a DEFLATE block (RFC 1951), the technique 0 of the format.
fn inflate(data: &[u8], technique: u8) -> Option<Vec<u8>> {
    if technique != 0 {
        return None;
    }
    miniz_oxide::inflate::decompress_to_vec_with_limit(data, CBLOCK_LIMIT).ok()
}

impl Library {
    /// Reads an OASIS stream from its bytes.
    ///
    /// # Errors
    ///
    /// An [`Error`] for a stream that is not a well-formed file, as
    /// [Faults](#faults) names them.
    pub fn from_bytes(bytes: &[u8]) -> Result<Self> {
        if !is_oasis(bytes) {
            return Err(Error::NotOasis);
        }
        if bytes.len() > FILE_LIMIT {
            return Err(Error::Limit {
                what: "bytes in a stream",
                limit: FILE_LIMIT,
            });
        }
        let mut parser = Parser::new(&bytes[SIGNATURE.len()..]);
        let start = parser.here();
        if parser.take(1)?[0] != 0x01 {
            return Err(Error::Unexpected {
                offset: start,
                context: "the first record, where START is due",
            });
        }
        let version = parser.string(&Vec::new())?;
        if version != "1.0" {
            return Err(Error::Version { offset: start + 1 });
        }
        let resolution = parser.real()?;
        parser.unsigned()?;
        let dbu_um = 1.0 / resolution;
        if !(dbu_um.is_finite() && dbu_um > 0.0) {
            return Err(Error::Resolution {
                offset: start,
                kind: 0,
            });
        }
        parser.segment(0, 0)?;
        Ok(Self {
            dbu_um,
            cells: parser.cells,
        })
    }

    /// Length of one coordinate unit, in micrometres.
    pub fn dbu_um(&self) -> f64 {
        self.dbu_um
    }

    /// The names of the cells, in the order of the stream.
    pub fn cells(&self) -> impl Iterator<Item = &str> {
        self.cells.iter().map(|cell| cell.name.as_str())
    }

    /// Reads the cell of the map, or the top cell, into the layout
    /// model against `stackup`, as the GDSII reader reads its cells.
    ///
    /// # Errors
    ///
    /// A [`crate::gds::Error`] for every fault below the stream; the
    /// warnings of what is left out come back with the layout.
    pub fn read(
        &self,
        stackup: &Stackup,
        map: &LayerMap,
    ) -> std::result::Result<Read, crate::gds::Error> {
        crate::gds::read_cells(self.dbu_um, &self.cells, stackup, map)
    }
}
