//! The records of the GDSII stream: the framing every reader of the
//! format starts from, and the decoding of its data types. Private to
//! [`pex::gds`](super).
//!
//! A stream is a sequence of records. The first two bytes of a record are
//! its length in bytes, the header included, so a record is 4 to 65535
//! bytes long; the third byte is its record type and the fourth its data
//! type; the rest is its data. Everything is big-endian. A string is
//! padded with a NUL to an even length, which the reader strips. An
//! eight-byte real is a sign bit, a seven-bit exponent in excess of 64
//! to the base 16, and a 56-bit mantissa: the value is the mantissa
//! times 16 to the exponent, over 2^56.

use std::fmt;

use super::Error;

/// The data types of the stream, the fourth byte of a record header.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum DataType {
    /// No data: the record is its header.
    NoData,
    /// Bit arrays, two bytes each.
    BitArray,
    /// Two-byte signed integers.
    Int2,
    /// Four-byte signed integers.
    Int4,
    /// Four-byte reals. Defined by the format, used by no element.
    Real4,
    /// Eight-byte reals.
    Real8,
    /// ASCII characters.
    Ascii,
}

impl DataType {
    fn from_byte(byte: u8) -> Option<Self> {
        Some(match byte {
            0x00 => Self::NoData,
            0x01 => Self::BitArray,
            0x02 => Self::Int2,
            0x03 => Self::Int4,
            0x04 => Self::Real4,
            0x05 => Self::Real8,
            0x06 => Self::Ascii,
            _ => return None,
        })
    }

    pub(crate) fn name(self) -> &'static str {
        match self {
            Self::NoData => "no data",
            Self::BitArray => "bit array",
            Self::Int2 => "two-byte integers",
            Self::Int4 => "four-byte integers",
            Self::Real4 => "four-byte reals",
            Self::Real8 => "eight-byte reals",
            Self::Ascii => "an ASCII string",
        }
    }
}

/// The record types of the stream, the third byte of a record header.
/// The types the format defines and no release uses are left out, so
/// that a record of one of them is an unknown record.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum RecordType {
    Header,
    BgnLib,
    LibName,
    Units,
    EndLib,
    BgnStr,
    StrName,
    EndStr,
    Boundary,
    Path,
    Sref,
    Aref,
    Text,
    Layer,
    Datatype,
    Width,
    Xy,
    EndEl,
    Sname,
    Colrow,
    Node,
    TextType,
    Presentation,
    String,
    Strans,
    Mag,
    Angle,
    Reflibs,
    Fonts,
    Attrtable,
    Pathtype,
    Generations,
    Elflags,
    Nodetype,
    Propattr,
    Propvalue,
    Box,
    BoxType,
    Plex,
    BgnExtn,
    EndExtn,
    TapeNum,
    TapeCode,
    Format,
    Mask,
    EndMasks,
}

impl RecordType {
    fn from_byte(byte: u8) -> Option<Self> {
        Some(match byte {
            0x00 => Self::Header,
            0x01 => Self::BgnLib,
            0x02 => Self::LibName,
            0x03 => Self::Units,
            0x04 => Self::EndLib,
            0x05 => Self::BgnStr,
            0x06 => Self::StrName,
            0x07 => Self::EndStr,
            0x08 => Self::Boundary,
            0x09 => Self::Path,
            0x0A => Self::Sref,
            0x0B => Self::Aref,
            0x0C => Self::Text,
            0x0D => Self::Layer,
            0x0E => Self::Datatype,
            0x0F => Self::Width,
            0x10 => Self::Xy,
            0x11 => Self::EndEl,
            0x12 => Self::Sname,
            0x13 => Self::Colrow,
            0x15 => Self::Node,
            0x16 => Self::TextType,
            0x17 => Self::Presentation,
            0x19 => Self::String,
            0x1A => Self::Strans,
            0x1B => Self::Mag,
            0x1C => Self::Angle,
            0x1F => Self::Reflibs,
            0x20 => Self::Fonts,
            0x21 => Self::Pathtype,
            0x22 => Self::Generations,
            0x23 => Self::Attrtable,
            0x26 => Self::Elflags,
            0x2A => Self::Nodetype,
            0x2B => Self::Propattr,
            0x2C => Self::Propvalue,
            0x2D => Self::Box,
            0x2E => Self::BoxType,
            0x2F => Self::Plex,
            0x30 => Self::BgnExtn,
            0x31 => Self::EndExtn,
            0x32 => Self::TapeNum,
            0x33 => Self::TapeCode,
            0x36 => Self::Format,
            0x37 => Self::Mask,
            0x38 => Self::EndMasks,
            _ => return None,
        })
    }

    pub(crate) fn name(self) -> &'static str {
        match self {
            Self::Header => "HEADER",
            Self::BgnLib => "BGNLIB",
            Self::LibName => "LIBNAME",
            Self::Units => "UNITS",
            Self::EndLib => "ENDLIB",
            Self::BgnStr => "BGNSTR",
            Self::StrName => "STRNAME",
            Self::EndStr => "ENDSTR",
            Self::Boundary => "BOUNDARY",
            Self::Path => "PATH",
            Self::Sref => "SREF",
            Self::Aref => "AREF",
            Self::Text => "TEXT",
            Self::Layer => "LAYER",
            Self::Datatype => "DATATYPE",
            Self::Width => "WIDTH",
            Self::Xy => "XY",
            Self::EndEl => "ENDEL",
            Self::Sname => "SNAME",
            Self::Colrow => "COLROW",
            Self::Node => "NODE",
            Self::TextType => "TEXTTYPE",
            Self::Presentation => "PRESENTATION",
            Self::String => "STRING",
            Self::Strans => "STRANS",
            Self::Mag => "MAG",
            Self::Angle => "ANGLE",
            Self::Reflibs => "REFLIBS",
            Self::Fonts => "FONTS",
            Self::Attrtable => "ATTRTABLE",
            Self::Pathtype => "PATHTYPE",
            Self::Generations => "GENERATIONS",
            Self::Elflags => "ELFLAGS",
            Self::Nodetype => "NODETYPE",
            Self::Propattr => "PROPATTR",
            Self::Propvalue => "PROPVALUE",
            Self::Box => "BOX",
            Self::BoxType => "BOXTYPE",
            Self::Plex => "PLEX",
            Self::BgnExtn => "BGNEXTN",
            Self::EndExtn => "ENDEXTN",
            Self::TapeNum => "TAPENUM",
            Self::TapeCode => "TAPECODE",
            Self::Format => "FORMAT",
            Self::Mask => "MASK",
            Self::EndMasks => "ENDMASKS",
        }
    }
}

impl fmt::Display for RecordType {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// One record of the stream: where it starts, its type, its data type
/// and its data.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Record<'a> {
    /// Byte offset of the record in the stream.
    pub offset: usize,
    /// The record type.
    pub kind: RecordType,
    /// The data type.
    pub data_type: DataType,
    /// The data of the record, the header left out.
    pub body: &'a [u8],
}

impl<'a> Record<'a> {
    /// The body of a record whose data type is `data` and whose values
    /// are `unit` bytes each.
    fn typed(self, data: DataType, unit: usize) -> Result<&'a [u8], Error> {
        if self.data_type != data {
            return Err(Error::WrongDataType {
                offset: self.offset,
                record: self.kind.name(),
                data_type: self.data_type.name(),
            });
        }
        if !self.body.len().is_multiple_of(unit) {
            return Err(Error::BadBody {
                offset: self.offset,
                record: self.kind.name(),
            });
        }
        Ok(self.body)
    }

    /// The body of a record of one value of `unit` bytes.
    fn fixed(self, data: DataType, unit: usize) -> Result<&'a [u8], Error> {
        let body = self.typed(data, unit)?;
        if body.len() != unit {
            return Err(Error::BadBody {
                offset: self.offset,
                record: self.kind.name(),
            });
        }
        Ok(body)
    }

    pub(crate) fn empty(self) -> Result<(), Error> {
        if !self.typed(DataType::NoData, 1)?.is_empty() {
            return Err(Error::BadBody {
                offset: self.offset,
                record: self.kind.name(),
            });
        }
        Ok(())
    }

    /// The only two-byte integer of the record.
    pub(crate) fn int2(self) -> Result<i32, Error> {
        let value = self.fixed(DataType::Int2, 2)?;
        Ok(i16::from_be_bytes([value[0], value[1]]) as i32)
    }

    /// The only bit array of the record, its bits as written.
    pub(crate) fn bits(self) -> Result<u16, Error> {
        let value = self.fixed(DataType::BitArray, 2)?;
        Ok(u16::from_be_bytes([value[0], value[1]]))
    }

    /// The two-byte integers of the record.
    pub(crate) fn int2s(self) -> Result<Vec<i32>, Error> {
        Ok(self
            .typed(DataType::Int2, 2)?
            .as_chunks::<2>()
            .0
            .iter()
            .map(|v| i16::from_be_bytes(*v) as i32)
            .collect())
    }

    /// The only eight-byte real of the record, and whether the `f64`
    /// holds it exactly: the mantissa has more bits than an `f64` does.
    pub(crate) fn real(self) -> Result<Real, Error> {
        let body = self.fixed(DataType::Real8, 8)?;
        let mantissa = mantissa(body);
        Ok(Real {
            value: real8(body),
            exact: (mantissa as f64) as u64 == mantissa,
        })
    }

    /// Checks the data type and length of a record whose values are
    /// not used, against those the format gives its record type.
    pub(crate) fn skip(self) -> Result<(), Error> {
        use RecordType as R;
        let (data, unit, count) = match self.kind {
            R::BgnLib | R::BgnStr => (DataType::Int2, 2, Some(12)),
            R::Boundary
            | R::Path
            | R::Sref
            | R::Aref
            | R::Text
            | R::Node
            | R::Box
            | R::EndMasks => return self.empty(),
            R::Elflags | R::Presentation => (DataType::BitArray, 2, Some(1)),
            R::Plex | R::Width => (DataType::Int4, 4, Some(1)),
            R::Pathtype | R::Generations | R::TapeNum | R::Format => (DataType::Int2, 2, Some(1)),
            R::TapeCode => (DataType::Int2, 2, Some(6)),
            R::Reflibs | R::Fonts | R::Attrtable | R::Mask => (DataType::Ascii, 1, None),
            // The other types are decoded where they are read.
            _ => return Ok(()),
        };
        let body = self.typed(data, unit)?;
        if count.is_some_and(|count| body.len() != count * unit) {
            return Err(Error::BadBody {
                offset: self.offset,
                record: self.kind.name(),
            });
        }
        Ok(())
    }

    /// The only four-byte integer of the record.
    pub(crate) fn int4(self) -> Result<i64, Error> {
        let value = self.fixed(DataType::Int4, 4)?;
        Ok(i32::from_be_bytes([value[0], value[1], value[2], value[3]]) as i64)
    }

    /// The four-byte integers of the record, as pairs `(x, y)`; a
    /// record of an odd count of them is a bad record.
    pub(crate) fn points(self) -> Result<Vec<(i64, i64)>, Error> {
        let values: Vec<i64> = self
            .typed(DataType::Int4, 4)?
            .as_chunks::<4>()
            .0
            .iter()
            .map(|v| i32::from_be_bytes(*v) as i64)
            .collect();
        if !values.len().is_multiple_of(2) {
            return Err(Error::BadBody {
                offset: self.offset,
                record: self.kind.name(),
            });
        }
        Ok(values
            .as_chunks::<2>()
            .0
            .iter()
            .map(|p| (p[0], p[1]))
            .collect())
    }

    /// The eight-byte reals of the record.
    pub(crate) fn reals(self) -> Result<Vec<f64>, Error> {
        Ok(self
            .typed(DataType::Real8, 8)?
            .as_chunks::<8>()
            .0
            .iter()
            .map(|bytes| real8(bytes))
            .collect())
    }

    /// The string of the record, its NUL padding stripped; a body that
    /// is not UTF-8 is refused, as no name of the model can hold it.
    pub(crate) fn string(self) -> Result<&'a str, Error> {
        let body = self.typed(DataType::Ascii, 1)?;
        let text = body.strip_suffix(b"\0").unwrap_or(body);
        std::str::from_utf8(text).map_err(|_| Error::InvalidString {
            offset: self.offset,
        })
    }
}

/// An eight-byte real as read.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Real {
    /// The nearest `f64`.
    pub value: f64,
    /// Whether `value` is the number of the record.
    pub exact: bool,
}

/// The 56-bit mantissa of an eight-byte real.
fn mantissa(bytes: &[u8]) -> u64 {
    let mut mantissa = [0u8; 8];
    mantissa[1..].copy_from_slice(&bytes[1..8]);
    u64::from_be_bytes(mantissa)
}

/// An eight-byte real: the mantissa over 2^56, times 16 to the exponent
/// in excess of 64, with the sign of the first bit.
fn real8(bytes: &[u8]) -> f64 {
    let exponent = i32::from(bytes[0] & 0x7f) - 64;
    let mantissa = mantissa(bytes);
    if mantissa == 0 {
        return 0.0;
    }
    let sign = if bytes[0] & 0x80 == 0 { 1.0 } else { -1.0 };
    sign * (mantissa as f64) * 2f64.powi(4 * exponent - 56)
}

/// The records of one stream, in order, each with its offset.
#[derive(Debug)]
pub(crate) struct Records<'a> {
    bytes: &'a [u8],
    offset: usize,
}

impl<'a> Records<'a> {
    pub fn new(bytes: &'a [u8]) -> Self {
        Self { bytes, offset: 0 }
    }
}

impl<'a> Iterator for Records<'a> {
    type Item = Result<Record<'a>, Error>;

    fn next(&mut self) -> Option<Self::Item> {
        let rest = &self.bytes[self.offset..];
        if rest.is_empty() {
            return None;
        }
        if rest.len() < 4 {
            self.offset = self.bytes.len();
            return Some(Err(Error::Truncated {
                offset: self.bytes.len() - rest.len(),
                needed: 4,
                available: rest.len(),
            }));
        }
        let offset = self.offset;
        let length = usize::from(u16::from_be_bytes([rest[0], rest[1]]));
        if length < 4 || length % 2 != 0 {
            self.offset = self.bytes.len();
            return Some(Err(Error::BadLength { offset, length }));
        }
        if length > rest.len() {
            self.offset = self.bytes.len();
            return Some(Err(Error::Truncated {
                offset,
                needed: length,
                available: rest.len(),
            }));
        }
        let kind = match RecordType::from_byte(rest[2]) {
            Some(kind) => kind,
            None => {
                self.offset = self.bytes.len();
                return Some(Err(Error::UnknownRecordType {
                    offset,
                    record_type: rest[2],
                }));
            }
        };
        let data_type = match DataType::from_byte(rest[3]) {
            Some(data_type) => data_type,
            None => {
                self.offset = self.bytes.len();
                return Some(Err(Error::UnknownDataType {
                    offset,
                    data_type: rest[3],
                }));
            }
        };
        self.offset += length;
        Some(Ok(Record {
            offset,
            kind,
            data_type,
            body: &rest[4..length],
        }))
    }
}

/// The records of a stream with one looked ahead, for the grammar of
/// the elements: optional records are taken when the next one is of
/// their type, and a fault ends the stream.
#[derive(Debug)]
pub(crate) struct Stream<'a> {
    records: Records<'a>,
    peeked: Option<Record<'a>>,
    fault: Option<Error>,
}

impl<'a> Stream<'a> {
    pub fn new(bytes: &'a [u8]) -> Self {
        Self {
            records: Records::new(bytes),
            peeked: None,
            fault: None,
        }
    }

    /// The next record, without taking it; `None` at the end of the
    /// stream.
    pub fn peek(&mut self) -> Result<Option<Record<'a>>, Error> {
        if let Some(fault) = &self.fault {
            return Err(fault.clone());
        }
        if self.peeked.is_none() {
            if let Some(result) = self.records.next() {
                match result {
                    Ok(record) => self.peeked = Some(record),
                    Err(error) => {
                        self.fault = Some(error.clone());
                        return Err(error);
                    }
                }
            }
        }
        Ok(self.peeked)
    }

    /// The next record, whatever it is; the stream ended where
    /// `expected` was due.
    pub fn any(&mut self, expected: &'static str) -> Result<Record<'a>, Error> {
        self.peek()?;
        self.peeked.take().ok_or(Error::UnexpectedEnd { expected })
    }

    /// The next record if it is of type `kind`.
    pub fn take(&mut self, kind: RecordType) -> Result<Option<Record<'a>>, Error> {
        if self.peek()?.is_some_and(|record| record.kind == kind) {
            Ok(self.peeked.take())
        } else {
            Ok(None)
        }
    }

    /// The next record, which is of type `kind` where `context` needs
    /// it.
    pub fn expect(&mut self, kind: RecordType, context: &'static str) -> Result<Record<'a>, Error> {
        let record = self.any(kind.name())?;
        if record.kind != kind {
            return Err(Error::UnexpectedRecord {
                offset: record.offset,
                found: record.kind.name(),
                expected: kind.name(),
                context,
            });
        }
        Ok(record)
    }

    /// The next record, of type `kind` and of no data: ENDEL, ENDSTR
    /// and ENDLIB.
    pub fn end(&mut self, kind: RecordType, context: &'static str) -> Result<(), Error> {
        self.expect(kind, context)?.empty()
    }

    /// Takes the ELFLAGS and PLEX records an element may open with,
    /// which name no geometry.
    pub fn metadata(&mut self) -> Result<(), Error> {
        for kind in [RecordType::Elflags, RecordType::Plex] {
            if let Some(record) = self.take(kind)? {
                record.skip()?;
            }
        }
        Ok(())
    }

    /// Takes the PROPATTR and PROPVALUE pairs an element may close
    /// with, which name no geometry.
    pub fn properties(&mut self) -> Result<(), Error> {
        while let Some(attribute) = self.take(RecordType::Propattr)? {
            attribute.int2()?;
            self.expect(RecordType::Propvalue, "a property")?.string()?;
        }
        Ok(())
    }
}
