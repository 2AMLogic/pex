//! The elements of a stream in the grammar of the format: the library
//! header, and each cell with the elements it draws, in its own frame.
//! Private to [`pex::gds`](super).
//!
//! The grammar is read record by record. An element opens with its
//! type and, optionally, an ELFLAGS and a PLEX record, carries its own
//! records in their order, and closes with PROPATTR and PROPVALUE
//! pairs and an ENDEL. The records of the library header that name
//! reference libraries, fonts, attribute tables, generations, tapes and
//! filtered formats are read past. A record of a type the grammar does
//! not have there is an unexpected record, and a stream that ends
//! before ENDEL, ENDSTR or ENDLIB is truncated.

use super::records::{Real, Record, RecordType, Stream};
use super::Error;

/// A structure: a cell with the elements it draws.
#[derive(Debug)]
pub(crate) struct Cell {
    /// The name of the cell.
    pub name: String,
    /// The elements, in the order the stream holds them.
    pub elements: Vec<Element>,
}

/// An element as drawn in the frame of its cell.
#[derive(Debug)]
pub(crate) enum Element {
    /// A filled polygon, closed: its last point is its first.
    Boundary {
        layer: u32,
        datatype: u32,
        points: Vec<(i64, i64)>,
    },
    /// The closed outline of a circle, symmetric about its center; only
    /// an OASIS stream draws one.
    Circle {
        layer: u32,
        datatype: u32,
        points: Vec<(i64, i64)>,
    },
    /// A centreline of a width, with the style of its ends.
    Path {
        layer: u32,
        datatype: u32,
        /// 0 flush, 1 round, 2 extended by half a width, 4 by its
        /// extensions; 0 when the record is left out.
        pathtype: i64,
        /// In database units; `None` when the record is left out. A
        /// negative width is absolute, which is one no magnification
        /// changes.
        width: Option<i64>,
        bgn_extn: i64,
        end_extn: i64,
        points: Vec<(i64, i64)>,
    },
    /// A rectangle, closed: its last point is its first.
    Box {
        layer: u32,
        boxtype: u32,
        points: Vec<(i64, i64)>,
    },
    /// A reference to another cell, once or as a rectangular array.
    Reference {
        name: String,
        transform: Option<Transform>,
        /// The reference point.
        at: (i64, i64),
        /// The array, for an AREF.
        array: Option<Array>,
    },
    /// A text at a point.
    Text {
        layer: u32,
        texttype: u32,
        at: (i64, i64),
        text: String,
    },
    /// An electrical node, which draws no geometry.
    Node,
}

/// The array of an AREF.
#[derive(Debug)]
pub(crate) struct Array {
    /// The number of columns, positive.
    pub columns: i64,
    /// The number of rows, positive.
    pub rows: i64,
    /// Displaced from the reference point by the column spacing times
    /// the number of columns.
    pub column_end: (i64, i64),
    /// Displaced from the reference point by the row spacing times the
    /// number of rows.
    pub row_end: (i64, i64),
}

/// The STRANS record of a reference or a text, with the MAG and ANGLE
/// records that follow it.
#[derive(Debug)]
pub(crate) struct Transform {
    /// Reflected about the x axis before it turns.
    pub reflection: bool,
    /// The magnification or the angle is absolute, measured in the
    /// top cell rather than in the cell that holds the element.
    pub absolute: bool,
    /// The magnification, 1 when the record is left out.
    pub magnification: Option<Real>,
    /// The angle in degrees, counter-clockwise, 0 when left out.
    pub angle: Option<Real>,
}

/// Reads a stream: the size of a database unit in metres, and the
/// cells in the order of the stream.
pub(crate) fn parse(bytes: &[u8]) -> Result<(f64, Vec<Cell>), Error> {
    // A stream opens with a HEADER record of one two-byte integer; a
    // file of anything else says so before its first bytes are read as
    // a length.
    if bytes.len() >= 4 && (bytes[2] != RecordType::Header as u8 || bytes[3] != 0x02) {
        return Err(Error::NotGdsii { offset: 0 });
    }
    let mut stream = Stream::new(bytes);
    stream
        .expect(RecordType::Header, "the library header")?
        .int2()?;
    stream
        .expect(RecordType::BgnLib, "the library header")?
        .skip()?;
    stream
        .expect(RecordType::LibName, "the library header")?
        .string()?;
    let units = loop {
        let record = stream.any("UNITS")?;
        match record.kind {
            RecordType::Units => break record,
            RecordType::Reflibs
            | RecordType::Fonts
            | RecordType::Attrtable
            | RecordType::Generations
            | RecordType::TapeNum
            | RecordType::TapeCode
            | RecordType::Format
            | RecordType::Mask
            | RecordType::EndMasks => record.skip()?,
            _ => {
                return Err(Error::UnexpectedRecord {
                    offset: record.offset,
                    found: record.kind.name(),
                    expected: "UNITS",
                    context: "the library header",
                });
            }
        }
    };
    let [_, db_in_meters] = units.reals()?[..] else {
        return Err(Error::BadBody {
            offset: units.offset,
            record: units.kind.name(),
        });
    };
    let mut cells = Vec::new();
    loop {
        let record = stream.any("a structure or ENDLIB")?;
        match record.kind {
            RecordType::EndLib => {
                record.empty()?;
                break;
            }
            RecordType::BgnStr => {
                record.skip()?;
                cells.push(structure(&mut stream)?);
            }
            _ => {
                return Err(Error::UnexpectedRecord {
                    offset: record.offset,
                    found: record.kind.name(),
                    expected: "BGNSTR or ENDLIB",
                    context: "the library",
                });
            }
        }
    }
    let mut seen = std::collections::HashSet::new();
    for cell in &cells {
        if !seen.insert(cell.name.as_str()) {
            return Err(Error::DuplicateCell {
                name: cell.name.clone(),
            });
        }
    }
    Ok((db_in_meters, cells))
}

/// The XY records of an element, as points: one record, or several
/// that follow each other and hold the points of a polygon longer than
/// one record takes.
fn xy(stream: &mut Stream<'_>) -> Result<Vec<(i64, i64)>, Error> {
    let mut points = stream.expect(RecordType::Xy, "an element")?.points()?;
    while let Some(record) = stream.take(RecordType::Xy)? {
        points.extend(record.points()?);
    }
    Ok(points)
}

/// The STRANS, MAG and ANGLE records of a reference or a text.
fn transform(stream: &mut Stream<'_>) -> Result<Option<Transform>, Error> {
    let Some(record) = stream.take(RecordType::Strans)? else {
        return Ok(None);
    };
    let bits = record.bits()?;
    let magnification = match stream.take(RecordType::Mag)? {
        Some(record) => Some(record.real()?),
        None => None,
    };
    let angle = match stream.take(RecordType::Angle)? {
        Some(record) => Some(record.real()?),
        None => None,
    };
    Ok(Some(Transform {
        reflection: bits & 0x8000 != 0,
        absolute: bits & 0x0006 != 0,
        magnification,
        angle,
    }))
}

/// The element the record opens, through its ENDEL.
fn element(stream: &mut Stream<'_>, record: Record<'_>) -> Result<Element, Error> {
    // A record that opens an element holds no data.
    record.skip()?;
    stream.metadata()?;
    let layer = |stream: &mut Stream<'_>| {
        Ok(u32::from(
            stream.expect(RecordType::Layer, "an element")?.int2()? as u16,
        ))
    };
    let tagged = |stream: &mut Stream<'_>, kind: RecordType, default: i64| -> Result<i64, Error> {
        match stream.take(kind)? {
            Some(record) => Ok(i64::from(record.int2()?)),
            None => Ok(default),
        }
    };
    let extension = |stream: &mut Stream<'_>, kind: RecordType| -> Result<i64, Error> {
        match stream.take(kind)? {
            Some(record) => record.int4(),
            None => Ok(0),
        }
    };
    let element = match record.kind {
        RecordType::Boundary => {
            let layer = layer(stream)?;
            let datatype =
                u32::from(stream.expect(RecordType::Datatype, "BOUNDARY")?.int2()? as u16);
            Element::Boundary {
                layer,
                datatype,
                points: xy(stream)?,
            }
        }
        RecordType::Path => {
            let layer = layer(stream)?;
            let datatype = u32::from(stream.expect(RecordType::Datatype, "PATH")?.int2()? as u16);
            let pathtype = tagged(stream, RecordType::Pathtype, 0)?;
            let width = match stream.take(RecordType::Width)? {
                Some(record) => Some(record.int4()?),
                None => None,
            };
            let bgn_extn = extension(stream, RecordType::BgnExtn)?;
            let end_extn = extension(stream, RecordType::EndExtn)?;
            Element::Path {
                layer,
                datatype,
                pathtype,
                width,
                bgn_extn,
                end_extn,
                points: xy(stream)?,
            }
        }
        RecordType::Box => {
            let layer = layer(stream)?;
            let boxtype = u32::from(stream.expect(RecordType::BoxType, "BOX")?.int2()? as u16);
            Element::Box {
                layer,
                boxtype,
                points: xy(stream)?,
            }
        }
        RecordType::Sref | RecordType::Aref => {
            let name = stream
                .expect(RecordType::Sname, "a reference")?
                .string()?
                .to_owned();
            let transform = transform(stream)?;
            let reference = if record.kind == RecordType::Aref {
                let [columns, rows] = stream.expect(RecordType::Colrow, "AREF")?.int2s()?[..]
                else {
                    return Err(Error::BadBody {
                        offset: record.offset,
                        record: record.kind.name(),
                    });
                };
                let points = stream.expect(RecordType::Xy, "AREF")?.points()?;
                let [at, column_end, row_end] = points[..] else {
                    return Err(Error::BadBody {
                        offset: record.offset,
                        record: "AREF",
                    });
                };
                (
                    at,
                    Some(Array {
                        columns: i64::from(columns),
                        rows: i64::from(rows),
                        column_end,
                        row_end,
                    }),
                )
            } else {
                let points = stream.expect(RecordType::Xy, "SREF")?.points()?;
                let [at] = points[..] else {
                    return Err(Error::BadBody {
                        offset: record.offset,
                        record: "SREF",
                    });
                };
                (at, None)
            };
            let (at, array) = reference;
            Element::Reference {
                name,
                transform,
                at,
                array,
            }
        }
        RecordType::Text => {
            let layer = layer(stream)?;
            let texttype = u32::from(stream.expect(RecordType::TextType, "TEXT")?.int2()? as u16);
            if let Some(record) = stream.take(RecordType::Presentation)? {
                record.skip()?;
            }
            if let Some(record) = stream.take(RecordType::Pathtype)? {
                record.skip()?;
            }
            if let Some(record) = stream.take(RecordType::Width)? {
                record.skip()?;
            }
            transform(stream)?;
            let points = stream.expect(RecordType::Xy, "TEXT")?.points()?;
            let [at] = points[..] else {
                return Err(Error::BadBody {
                    offset: record.offset,
                    record: "TEXT",
                });
            };
            let text = stream
                .expect(RecordType::String, "TEXT")?
                .string()?
                .to_owned();
            Element::Text {
                layer,
                texttype,
                at,
                text,
            }
        }
        RecordType::Node => {
            layer(stream)?;
            stream.expect(RecordType::Nodetype, "NODE")?.int2()?;
            xy(stream)?;
            Element::Node
        }
        _ => {
            return Err(Error::UnexpectedRecord {
                offset: record.offset,
                found: record.kind.name(),
                expected: "an element or ENDSTR",
                context: "a structure",
            });
        }
    };
    stream.properties()?;
    stream.end(RecordType::EndEl, "the end of an element")?;
    Ok(element)
}

/// The structure whose BGNSTR record was read, through its ENDSTR.
fn structure(stream: &mut Stream<'_>) -> Result<Cell, Error> {
    let name = stream
        .expect(RecordType::StrName, "a structure")?
        .string()?
        .to_owned();
    let mut elements = Vec::new();
    loop {
        let record = stream.any("an element or ENDSTR")?;
        if record.kind == RecordType::EndStr {
            record.empty()?;
            break;
        }
        elements.push(element(stream, record)?);
    }
    Ok(Cell { name, elements })
}
