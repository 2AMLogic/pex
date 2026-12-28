//! SEMI P39 OASIS 1.0 input. The reader scans the stream sequentially,
//! resolves numbered names after END, and feeds the same cell library,
//! hierarchy traversal, layer mapping and port binding as [`crate::gds`].
//! An OASIS file is recognized by its signature, independently of its name.
//!
//! RECTANGLE, POLYGON, PATH, TRAPEZOID (including compact forms), TEXT and
//! PLACEMENT support absolute/relative coordinates, modal fields and all
//! twelve repetition encodings. The shared layout model accepts Manhattan
//! paths and unit-scale, orthogonal placements. Circles and extension
//! records report their record name. Properties and layer names are metadata.
//! Offset tables can occur in START or END. The reader checks CRC32 and
//! checksum32 END signatures over the original file bytes up to the signature.
//!
//! A file is limited to 1 GiB, including a separate 1 GiB budget for all
//! inflated bytes. A CBLOCK (raw RFC 1951 DEFLATE) is limited to 256 MiB
//! and 1024 times its packed size; CBLOCKs cannot nest. Materialization
//! permits 2^20 elements after repetitions, 2^24 points and 1 GiB of name
//! bytes. The layer map separately limits hierarchy expansion (2^20 by
//! default). Hierarchy traversal uses an explicit stack. Coordinates are
//! limited to ±2^40 database units. Errors within compressed data identify
//! the file offset of its CBLOCK.
//!
//! Sources: SEMI P39, *Specification for OASIS — Open Artwork System
//! Interchange Standard*, record definitions and basic data types;
//! [RFC 1951](https://www.rfc-editor.org/rfc/rfc1951). The fixture was
//! converted by KLayout as an external program (scripts/oasis-fixture.sh).

use std::collections::{HashMap, HashSet};
use std::fmt;
use std::rc::Rc;

use crate::gds::elements::{Cell, Element, Transform};
use crate::gds::records::Real;
pub use crate::gds::{LayerMap, Read, Warning};
use crate::stackup::Stackup;

mod encoding;
mod geometry;
use encoding::Cursor;
use geometry::{add, coord, Point};

/// Maximum file size, and cumulative inflated bytes.
pub const FILE_LIMIT: usize = 1 << 30;
/// Maximum inflated bytes per compressed block.
pub const CBLOCK_LIMIT: usize = 1 << 28;
/// Maximum inflated to packed byte ratio.
pub const CBLOCK_RATIO: usize = 1024;
const POINT_LIMIT: usize = 1 << 24;
const REPETITION_LIMIT: usize = 1 << 20;
// SEMI P39 element record IDs. The same info-byte positions have different
// meanings for placements, text, and shapes.
const PLACEMENT: u64 = 17;
const PLACEMENT_TRANSFORM: u64 = 18;
const TEXT: u64 = 19;
const RECTANGLE: u64 = 20;
const POLYGON: u64 = 21;
const PATH: u64 = 22;
const TRAPEZOID_A: u64 = 24;
const TRAPEZOID_B: u64 = 25;
const CTRAPEZOID: u64 = 26;

/// The complete SEMI P39 file signature.
pub const SIGNATURE: &[u8; 13] = b"%SEMI-OASIS\r\n";

/// Whether the bytes begin with the OASIS signature.
pub fn is_oasis(bytes: &[u8]) -> bool {
    bytes.starts_with(SIGNATURE)
}

/// A cell library decoded from OASIS.
#[derive(Debug)]
pub struct Library(crate::gds::Library);

/// A stream decoding error. Offsets are zero-based file byte offsets.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Error {
    NotOasis,
    Truncated {
        offset: usize,
    },
    Invalid {
        offset: usize,
        what: &'static str,
    },
    Unsupported {
        offset: usize,
        record: u64,
        name: &'static str,
    },
    UnknownName {
        offset: usize,
        table: &'static str,
        id: u64,
    },
    Limit {
        offset: usize,
        what: &'static str,
        limit: u64,
    },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotOasis => write!(f, "missing OASIS signature at byte 0"),
            Self::Truncated { offset } => write!(f, "truncated stream at byte {offset}"),
            Self::Invalid { offset, what } => write!(f, "{what} at byte {offset}"),
            Self::Unsupported {
                offset,
                record,
                name,
            } => write!(f, "unsupported {name} record ({record}) at byte {offset}"),
            Self::UnknownName { offset, table, id } => {
                write!(f, "undefined {table} reference {id} at byte {offset}")
            }
            Self::Limit {
                offset,
                what,
                limit,
            } => write!(f, "{what} limit ({limit}) exceeded at byte {offset}"),
        }
    }
}
impl std::error::Error for Error {}
type Result<T> = std::result::Result<T, Error>;

fn check(n: usize, limit: usize, what: &'static str, offset: usize) -> Result<()> {
    if n > limit {
        Err(Error::Limit {
            offset,
            what,
            limit: limit as u64,
        })
    } else {
        Ok(())
    }
}

#[derive(Clone)]
enum Name {
    Inline(Rc<str>),
    Ref(u64),
}

impl Name {
    fn read(c: &mut Cursor, numbered: bool) -> Result<Self> {
        if numbered {
            Ok(Self::Ref(c.uint()?))
        } else {
            Ok(Self::Inline(c.string()?.into()))
        }
    }

    fn resolve<'a>(
        &'a self,
        table: &'a Table<Box<str>>,
        label: &'static str,
        offset: usize,
    ) -> Result<&'a str> {
        match self {
            Self::Inline(s) => Ok(s),
            Self::Ref(id) => table
                .values
                .get(id)
                .map(AsRef::as_ref)
                .ok_or(Error::UnknownName {
                    offset,
                    table: label,
                    id: *id,
                }),
        }
    }
}

#[derive(Default)]
struct Table<T> {
    numbered: Option<bool>,
    values: HashMap<u64, T>,
}

impl<T> Table<T> {
    fn define(&mut self, c: &mut Cursor, explicit: bool, value: T, offset: usize) -> Result<()> {
        let id = if explicit {
            c.uint()?
        } else {
            self.values.len() as u64
        };
        if self
            .numbered
            .replace(explicit)
            .is_some_and(|old| old != explicit)
        {
            return Err(Error::Invalid {
                offset,
                what: "mixed implicit and explicit numbering in a name table",
            });
        }
        if self.values.insert(id, value).is_some() {
            return Err(Error::Invalid {
                offset,
                what: "duplicate name table reference number",
            });
        }
        Ok(())
    }
}

#[derive(Default)]
struct Modal {
    relative: bool,
    geometry_xy: Point,
    placement_xy: Point,
    text_xy: Point,
    layer: Option<u32>,
    datatype: Option<u32>,
    text_layer: Option<u32>,
    text_type: Option<u32>,
    width: Option<i64>,
    height: Option<i64>,
    half_width: Option<i64>,
    start_extension: Option<i64>,
    end_extension: Option<i64>,
    polygon: Option<Rc<[Point]>>,
    path: Option<Rc<[Point]>>,
    compact_type: Option<u64>,
    placement_name: Option<Name>,
    text: Option<Name>,
    repetition: Option<Rc<[Point]>>,
}

/// Update a modal only if its field is present, then require a defined value.
fn field<T: Clone>(
    slot: &mut Option<T>,
    present: bool,
    c: &mut Cursor,
    read: impl FnOnce(&mut Cursor) -> Result<T>,
) -> Result<T> {
    if present {
        *slot = Some(read(c)?);
    }
    slot.clone().ok_or(Error::Invalid {
        offset: c.offset(),
        what: "use of undefined modal",
    })
}

fn dimension(c: &mut Cursor) -> Result<i64> {
    let offset = c.offset();
    coord(i128::from(c.uint()?), offset)
}

fn layer_number(c: &mut Cursor) -> Result<u32> {
    let offset = c.offset();
    u32::try_from(c.uint()?).map_err(|_| Error::Invalid {
        offset,
        what: "layer or datatype exceeds 32 bits",
    })
}

fn position(c: &mut Cursor, info: u8, at: &mut Point, relative: bool) -> Result<Point> {
    let offset = c.offset();
    for (bit, component) in [(0x10, &mut at.0), (0x08, &mut at.1)] {
        if info & bit != 0 {
            let base = if relative { *component } else { 0 };
            *component = coord(i128::from(base) + i128::from(c.sint()?), offset)?;
        }
    }
    Ok(*at)
}

type Layer = (u32, u32);

enum Drawing {
    Boundary(Layer, Rc<[Point]>),
    Path {
        layer: Layer,
        points: Rc<[Point]>,
        width: i64,
        begin: i64,
        end: i64,
    },
    Text(Layer, Name),
    Placement {
        name: Name,
        flip: bool,
        angle: Real,
        mag: Real,
    },
}

struct Record {
    drawing: Drawing,
    origin: Point,
    repetition: Option<Rc<[Point]>>,
    offset: usize,
}

struct RawCell {
    name: Name,
    offset: usize,
    elements: Vec<Record>,
}

#[derive(Default)]
struct Decoder {
    names: Table<Box<str>>,
    texts: Table<Box<str>>,
    properties: Table<()>,
    property_strings: Table<()>,
    property_refs: Vec<(bool, u64, usize)>,
    cells: Vec<RawCell>,
    modal: Modal,
    inflated: usize,
    elements: usize,
    points: usize,
    offsets_in_end: bool,
    file_size: usize,
    in_cell: bool,
}

impl Decoder {
    fn layer(&mut self, c: &mut Cursor, info: u8, text: bool) -> Result<Layer> {
        let m = &mut self.modal;
        let (layer, datatype) = if text {
            (&mut m.text_layer, &mut m.text_type)
        } else {
            (&mut m.layer, &mut m.datatype)
        };
        Ok((
            field(layer, info & 1 != 0, c, layer_number)?,
            field(datatype, info & 2 != 0, c, layer_number)?,
        ))
    }

    fn geometry(&mut self, c: &mut Cursor, id: u64, info: u8, offset: usize) -> Result<Drawing> {
        let layer = self.layer(c, info, false)?;
        let m = &mut self.modal;
        if id == POLYGON {
            let points = field(&mut m.polygon, info & 32 != 0, c, |c| {
                Ok(geometry::point_list(c, true)?.into())
            })?;
            return Ok(Drawing::Boundary(layer, points));
        }
        if id == PATH {
            let half = field(&mut m.half_width, info & 64 != 0, c, dimension)?;
            let scheme = if info & 128 != 0 { c.uint()? } else { 0 };
            if scheme > 15 {
                return Err(Error::Invalid {
                    offset,
                    what: "unknown path extension scheme",
                });
            }
            let mut extension = |slot: &mut Option<i64>, kind| {
                field(slot, kind != 0, c, |c| match kind {
                    1 => Ok(0),
                    2 => Ok(half),
                    _ => coord(i128::from(c.sint()?), offset),
                })
            };
            let begin = extension(&mut m.start_extension, scheme >> 2)?;
            let end = extension(&mut m.end_extension, scheme & 3)?;
            let points = field(&mut m.path, info & 32 != 0, c, |c| {
                Ok(geometry::point_list(c, false)?.into())
            })?;
            return Ok(Drawing::Path {
                layer,
                points,
                width: 2 * half,
                begin,
                end,
            });
        }
        let compact = if id == CTRAPEZOID {
            Some(field(&mut m.compact_type, info & 128 != 0, c, |c| {
                c.uint()
            })?)
        } else {
            None
        };
        // Implied dimensions have no encoded field but update the geometry modals.
        let (width_factor, height_factor) = match compact {
            Some(16..=19 | 25) => (None, Some(1)),
            Some(20 | 21) => (Some(2), None),
            Some(22 | 23) => (None, Some(2)),
            None if id == RECTANGLE && info & 128 != 0 => (None, Some(1)),
            _ => (None, None),
        };
        let has_width = info & 64 != 0;
        let has_height = info & 32 != 0;
        if (has_width && width_factor.is_some()) || (has_height && height_factor.is_some()) {
            return Err(Error::Invalid {
                offset,
                what: if id == RECTANGLE {
                    "RECTANGLE square must omit height"
                } else {
                    "CTRAPEZOID must omit its implied dimension"
                },
            });
        }
        if has_width {
            m.width = Some(dimension(c)?);
        }
        if has_height {
            m.height = Some(dimension(c)?);
        }
        let missing = Error::Invalid {
            offset,
            what: "use of undefined width or height",
        };
        let (w, h) = match (width_factor, height_factor) {
            (Some(factor), _) => {
                let h = m.height.ok_or(missing)?;
                (coord(i128::from(factor) * i128::from(h), offset)?, h)
            }
            (_, Some(factor)) => {
                let w = m.width.ok_or(missing)?;
                (w, coord(i128::from(factor) * i128::from(w), offset)?)
            }
            _ => (
                m.width.ok_or_else(|| missing.clone())?,
                m.height.ok_or(missing)?,
            ),
        };
        m.width = Some(w);
        m.height = Some(h);
        let points = match (id, compact) {
            (RECTANGLE, _) => vec![(0, 0), (w, 0), (w, h), (0, h), (0, 0)],
            (_, Some(kind)) => geometry::compact_trapezoid(kind, w, h, offset)?,
            _ => {
                let a = if id != TRAPEZOID_B {
                    coord(i128::from(c.sint()?), offset)?
                } else {
                    0
                };
                let b = if id != TRAPEZOID_A {
                    coord(i128::from(c.sint()?), offset)?
                } else {
                    0
                };
                geometry::trapezoid(info & 128 != 0, w, h, a, b, offset)?
            }
        };
        Ok(Drawing::Boundary(layer, points.into()))
    }

    fn element(&mut self, c: &mut Cursor, id: u64, offset: usize) -> Result<()> {
        if !self.in_cell {
            return Err(Error::Invalid {
                offset,
                what: "element outside a cell",
            });
        }
        let info = c.byte()?;
        let m = &mut self.modal;
        let (drawing, origin, repeated) = match id {
            PLACEMENT | PLACEMENT_TRANSFORM => {
                let name = field(&mut m.placement_name, info & 128 != 0, c, |c| {
                    Name::read(c, info & 64 != 0)
                })?;
                let exact = |value| Real { value, exact: true };
                let mag = if id == PLACEMENT_TRANSFORM && info & 4 != 0 {
                    c.real()?
                } else {
                    exact(1.0)
                };
                let angle = if id == PLACEMENT {
                    exact(f64::from((info >> 1) & 3) * 90.0)
                } else if info & 2 != 0 {
                    c.real()?
                } else {
                    exact(0.0)
                };
                let origin = position(c, info >> 1, &mut m.placement_xy, m.relative)?;
                (
                    Drawing::Placement {
                        name,
                        flip: info & 1 != 0,
                        angle,
                        mag,
                    },
                    origin,
                    info & 8 != 0,
                )
            }
            TEXT => {
                let text = field(&mut m.text, info & 64 != 0, c, |c| {
                    Name::read(c, info & 32 != 0)
                })?;
                let layer = self.layer(c, info, true)?;
                let origin = position(c, info, &mut self.modal.text_xy, self.modal.relative)?;
                (Drawing::Text(layer, text), origin, info & 4 != 0)
            }
            _ => {
                let shape = self.geometry(c, id, info, offset)?;
                let origin = position(c, info, &mut self.modal.geometry_xy, self.modal.relative)?;
                (shape, origin, info & 4 != 0)
            }
        };
        let repetition = if repeated {
            let kind = c.uint()?;
            Some(field(&mut self.modal.repetition, kind != 0, c, |c| {
                Ok(geometry::repetition(c, kind)?.into())
            })?)
        } else {
            None
        };
        let count = repetition.as_ref().map_or(1, |r| r.len());
        self.elements = self.elements.saturating_add(count);
        check(
            self.elements,
            REPETITION_LIMIT,
            "elements after repetitions",
            offset,
        )?;
        let vertices = match &drawing {
            Drawing::Boundary(_, p) | Drawing::Path { points: p, .. } => p.len(),
            _ => 0,
        };
        self.points = self.points.saturating_add(count.saturating_mul(vertices));
        check(self.points, POINT_LIMIT, "materialized points", offset)?;
        self.cells.last_mut().unwrap().elements.push(Record {
            drawing,
            origin,
            repetition,
            offset,
        });
        Ok(())
    }

    /// A sequential reader consumes all six (strict, offset) pairs in place.
    /// Cell and text references need no seeks even when the tables follow the cells.
    fn offsets(&self, c: &mut Cursor) -> Result<()> {
        for _ in 0..6 {
            let offset = c.offset();
            if c.uint()? > 1 || c.size()? >= self.file_size {
                return Err(Error::Invalid {
                    offset,
                    what: "invalid name table offset or strict flag",
                });
            }
        }
        Ok(())
    }

    fn property(&mut self, c: &mut Cursor, offset: usize) -> Result<()> {
        let info = c.byte()?;
        if info & 4 != 0 {
            if info & 2 != 0 {
                self.property_refs.push((false, c.uint()?, offset));
            } else {
                c.string()?;
            }
        }
        if info & 8 != 0 {
            return Ok(());
        }
        let mut n = u64::from(info >> 4);
        if n == 15 {
            n = c.uint()?;
        }
        for _ in 0..n {
            match c.uint()? {
                kind @ 0..=7 => {
                    c.real_value(kind)?;
                }
                8 | 9 => {
                    c.uint()?;
                }
                10..=12 => {
                    c.bytes()?;
                }
                13..=15 => {
                    self.property_refs.push((true, c.uint()?, offset));
                }
                _ => {
                    return Err(Error::Invalid {
                        offset,
                        what: "unknown property value type",
                    })
                }
            }
        }
        Ok(())
    }

    fn compressed_block(&mut self, c: &mut Cursor, offset: usize) -> Result<()> {
        use miniz_oxide::inflate::{
            core::{decompress, inflate_flags, DecompressorOxide},
            TINFLStatus,
        };
        if c.block.is_some() {
            return Err(Error::Invalid {
                offset,
                what: "nested CBLOCK",
            });
        }
        if c.uint()? != 0 {
            return Err(Error::Invalid {
                offset,
                what: "unknown CBLOCK compression type",
            });
        }
        let plain = c.size()?;
        let packed = c.size()?;
        check(plain, CBLOCK_LIMIT, "inflated block bytes", offset)?;
        if plain > packed.saturating_mul(CBLOCK_RATIO) {
            return Err(Error::Limit {
                offset,
                what: "CBLOCK expansion ratio",
                limit: CBLOCK_RATIO as u64,
            });
        }
        self.inflated = self.inflated.saturating_add(plain);
        check(
            self.inflated,
            FILE_LIMIT,
            "cumulative inflated bytes",
            offset,
        )?;
        let data = c.take(packed)?;
        let mut bytes = vec![0; plain];
        let mut inflater = Box::<DecompressorOxide>::default();
        let (status, consumed, written) = decompress(
            &mut inflater,
            data,
            &mut bytes,
            0,
            inflate_flags::TINFL_FLAG_USING_NON_WRAPPING_OUTPUT_BUF,
        );
        if status != TINFLStatus::Done || consumed != packed || written != plain {
            return Err(Error::Invalid {
                offset,
                what: "invalid DEFLATE data or CBLOCK size",
            });
        }
        self.segment(&mut Cursor::compressed(&bytes, offset))
    }

    fn end(&self, c: &mut Cursor, offset: usize) -> Result<()> {
        if c.block.is_some() || self.file_size - offset != 256 {
            return Err(Error::Invalid {
                offset,
                what: "END must occupy the final 256 file bytes",
            });
        }
        if self.offsets_in_end {
            self.offsets(c)?;
        }
        c.bytes()?;
        let scheme = c.uint()?;
        let signature_offset = c.offset();
        let signed_bytes = c.consumed();
        let signature = match scheme {
            0 => None,
            1 | 2 => Some(u32::from_le_bytes(c.take(4)?.try_into().unwrap())),
            _ => {
                return Err(Error::Invalid {
                    offset,
                    what: "unknown validation scheme",
                });
            }
        };
        if c.remaining() != 0 {
            return Err(Error::Invalid {
                offset,
                what: "bytes after END",
            });
        }
        if let Some(signature) = signature {
            let (computed, what) = if scheme == 1 {
                (
                    crc32fast::hash(signed_bytes),
                    "CRC32 validation signature mismatch",
                )
            } else {
                let sum = signed_bytes
                    .iter()
                    .fold(0u32, |sum, &byte| sum.wrapping_add(u32::from(byte)));
                (sum, "checksum32 validation signature mismatch")
            };
            if computed != signature {
                return Err(Error::Invalid {
                    offset: signature_offset,
                    what,
                });
            }
        }
        Ok(())
    }

    fn segment(&mut self, c: &mut Cursor) -> Result<()> {
        while c.remaining() != 0 {
            let offset = c.offset();
            let id = c.uint()?;
            match id {
                0 | 29 => {} // PAD or PROPERTY_REPEAT (metadata)
                2 => return self.end(c, offset),
                3..=10 => {
                    // Name table pairs: implicit ID, then explicit ID.
                    self.in_cell = false;
                    let explicit = id.is_multiple_of(2);
                    match id {
                        3 | 4 => {
                            let s = c.string()?.into();
                            self.names.define(c, explicit, s, offset)?;
                        }
                        5 | 6 => {
                            let s = c.string()?.into();
                            self.texts.define(c, explicit, s, offset)?;
                        }
                        7 | 8 => {
                            c.string()?;
                            self.properties.define(c, explicit, (), offset)?;
                        }
                        _ => {
                            c.bytes()?;
                            self.property_strings.define(c, explicit, (), offset)?;
                        }
                    }
                }
                11 | 12 => {
                    // LAYERNAME carries a name and two intervals, without a reference number.
                    self.in_cell = false;
                    c.string()?;
                    for _ in 0..2 {
                        match c.uint()? {
                            0 => {}
                            1..=3 => {
                                c.uint()?;
                            }
                            4 => {
                                c.uint()?;
                                c.uint()?;
                            }
                            _ => {
                                return Err(Error::Invalid {
                                    offset,
                                    what: "invalid LAYERNAME interval",
                                })
                            }
                        }
                    }
                }
                13 | 14 => {
                    let name = Name::read(c, id == 13)?;
                    self.cells.push(RawCell {
                        name,
                        offset,
                        elements: Vec::new(),
                    });
                    self.modal = Modal::default();
                    self.in_cell = true;
                }
                15 | 16 if self.in_cell => self.modal.relative = id == 16,
                15 | 16 => {
                    return Err(Error::Invalid {
                        offset,
                        what: "coordinate mode outside a cell",
                    })
                }
                PLACEMENT..=CTRAPEZOID => self.element(c, id, offset)?,
                28 => self.property(c, offset)?,
                34 => self.compressed_block(c, offset)?,
                _ => {
                    let name = match id {
                        1 => "START",
                        27 => "CIRCLE",
                        30 | 31 => "XNAME",
                        32 => "XELEMENT",
                        33 => "XGEOMETRY",
                        _ => "unknown",
                    };
                    return Err(Error::Unsupported {
                        offset,
                        record: id,
                        name,
                    });
                }
            }
        }
        if c.block.is_some() {
            Ok(())
        } else {
            Err(Error::Truncated { offset: c.offset() })
        }
    }

    fn finish(self, dbu_um: f64) -> Result<Library> {
        for (string, id, offset) in self.property_refs {
            let (table, label) = if string {
                (&self.property_strings, "PROPSTRING")
            } else {
                (&self.properties, "PROPNAME")
            };
            if !table.values.contains_key(&id) {
                return Err(Error::UnknownName {
                    offset,
                    table: label,
                    id,
                });
            }
        }
        let mut cells = Vec::with_capacity(self.cells.len());
        let mut seen = HashSet::new();
        let mut name_bytes = 0usize;
        for raw in self.cells {
            let name = raw.name.resolve(&self.names, "CELLNAME", raw.offset)?;
            name_bytes = name_bytes.saturating_add(name.len());
            check(
                name_bytes,
                FILE_LIMIT,
                "materialized name bytes",
                raw.offset,
            )?;
            let name = name.to_owned();
            if !seen.insert(name.clone()) {
                return Err(Error::Invalid {
                    offset: raw.offset,
                    what: "duplicate cell name",
                });
            }
            let mut elements = Vec::new();
            for rec in raw.elements {
                let offsets = rec.repetition.as_deref().unwrap_or(&[(0, 0)]);
                let name = match &rec.drawing {
                    Drawing::Text(_, name) => {
                        name.resolve(&self.texts, "TEXTSTRING", rec.offset)?
                    }
                    Drawing::Placement { name, .. } => {
                        name.resolve(&self.names, "CELLNAME", rec.offset)?
                    }
                    _ => "",
                };
                name_bytes = name_bytes.saturating_add(offsets.len().saturating_mul(name.len()));
                check(
                    name_bytes,
                    FILE_LIMIT,
                    "materialized name bytes",
                    rec.offset,
                )?;
                for &delta in offsets {
                    let at = add(rec.origin, delta, rec.offset)?;
                    let translate = |points: &[Point]| {
                        points
                            .iter()
                            .map(|&p| add(at, p, rec.offset))
                            .collect::<Result<Vec<_>>>()
                    };
                    elements.push(match &rec.drawing {
                        Drawing::Boundary((layer, datatype), points) => Element::Boundary {
                            layer: *layer,
                            datatype: *datatype,
                            points: translate(points)?,
                        },
                        Drawing::Path {
                            layer: (layer, datatype),
                            points,
                            width,
                            begin,
                            end,
                        } => Element::Path {
                            layer: *layer,
                            datatype: *datatype,
                            points: translate(points)?,
                            width: Some(*width),
                            pathtype: if *begin == *width / 2 && begin == end {
                                2
                            } else {
                                4
                            },
                            bgn_extn: *begin,
                            end_extn: *end,
                        },
                        Drawing::Text((layer, texttype), _) => Element::Text {
                            layer: *layer,
                            texttype: *texttype,
                            at,
                            text: name.to_owned(),
                        },
                        Drawing::Placement {
                            flip, angle, mag, ..
                        } => Element::Reference {
                            name: name.to_owned(),
                            transform: Some(Transform {
                                reflection: *flip,
                                absolute: false,
                                magnification: Some(*mag),
                                angle: Some(*angle),
                            }),
                            at,
                            array: None,
                        },
                    });
                }
            }
            cells.push(Cell { name, elements });
        }
        Ok(Library(crate::gds::Library::from_cells(dbu_um, cells)))
    }
}

impl Library {
    /// Decode the stream and resolve forward references in its name tables.
    pub fn from_bytes(bytes: &[u8]) -> Result<Self> {
        check(bytes.len(), FILE_LIMIT, "stream bytes", 0)?;
        if !is_oasis(bytes) {
            return Err(Error::NotOasis);
        }
        let mut c = Cursor::file(bytes);
        c.take(SIGNATURE.len())?;
        let start = c.offset();
        if c.uint()? != 1 || c.string()? != "1.0" {
            return Err(Error::Invalid {
                offset: start,
                what: "expected OASIS 1.0 START",
            });
        }
        let offset = c.offset();
        let dbu_um = 1.0 / c.real()?.value;
        if !(dbu_um.is_finite() && dbu_um > 0.0) {
            return Err(Error::Invalid {
                offset,
                what: "invalid database resolution",
            });
        }
        let offset = c.offset();
        let offsets_in_end = match c.uint()? {
            0 => false,
            1 => true,
            _ => {
                return Err(Error::Invalid {
                    offset,
                    what: "invalid START offset flag",
                })
            }
        };
        let mut decoder = Decoder {
            file_size: bytes.len(),
            offsets_in_end,
            ..Decoder::default()
        };
        if !offsets_in_end {
            decoder.offsets(&mut c)?;
        }
        decoder.segment(&mut c)?;
        decoder.finish(dbu_um)
    }

    /// Length of one database unit in micrometres.
    pub fn dbu_um(&self) -> f64 {
        self.0.dbu_um()
    }

    /// The names of the cells in stream order.
    pub fn cells(&self) -> impl Iterator<Item = &str> {
        self.0.cells()
    }

    /// Read the selected hierarchy with the shared layer map and port rules.
    pub fn read(
        &self,
        stackup: &Stackup,
        map: &LayerMap,
    ) -> std::result::Result<Read, crate::gds::Error> {
        self.0.read(stackup, map)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inflated_byte_limit_counts_previous_blocks() {
        // Account for the previous blocks without allocating the full budget.
        let mut decoder = Decoder {
            inflated: FILE_LIMIT - 1,
            ..Decoder::default()
        };
        let error = decoder
            .segment(&mut Cursor::file(&[34, 0, 2, 1, 0]))
            .unwrap_err();
        assert_eq!(
            error,
            Error::Limit {
                offset: 0,
                what: "cumulative inflated bytes",
                limit: FILE_LIMIT as u64
            }
        );
    }
}
