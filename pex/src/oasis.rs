//! SEMI P39 OASIS 1.0 input. The reader scans the stream sequentially,
//! resolves numbered names after END, and feeds the same cell library,
//! hierarchy traversal, layer mapping and port binding as [`crate::gds`].
//! An OASIS file is recognized by its signature, independently of its name.
//!
//! RECTANGLE, POLYGON, PATH, TRAPEZOID (including compact forms), TEXT and
//! PLACEMENT support absolute/relative coordinates, modal fields and all
//! twelve repetition encodings. Paths of any slope are stroked as the
//! GDSII reader strokes them (see [`crate::gds`]); OASIS has no round
//! end. Placements are unit-scale and orthogonal. Extension records report
//! their record name. Properties and layer names are metadata.
//!
//! # Circles
//!
//! A CIRCLE becomes a convex octagon on the database grid. About its
//! center, with radius `r`, the vertices are `(±r, ±a)` and `(±a, ±r)`,
//! where `a` is `r (1 - √((4 - π) / 2)) ≈ 0.3449 r` rounded to the
//! nearest database unit. The area is that of the disk before rounding,
//! the extent is exactly `2r`, and the boundary lies from 4.9% of `r`
//! inside the circle to 5.8% outside before rounding. The vertex set is
//! invariant under quarter turns and reflections. A radius of 1 gives a
//! diamond of four vertices. A zero radius is [`Error::Invalid`].
//!
//! The edges run along the axes or at 45 degrees, so an axis-aligned edge
//! crosses them on database points and the octagon merges with rectangles
//! at any position. Two 45 degree edges, as of two circles, can cross
//! between points, which extraction refuses as for any outline
//! ([`crate::layout`]).
//!
//! A CIRCLE on a via pair of the layer map is one cut at its center when
//! `2r` equals the `cut_width_um` of the via, with the resistance per cut
//! and the square landing of the stackup. Any other diameter is refused.
//! A cut width of an odd number of database units has no such circle.
//! Offset tables can occur in START or END. The reader checks CRC32 and
//! checksum32 END signatures over the original file bytes up to the signature.
//!
//! A file is limited to 1 GiB, including a separate 1 GiB budget for all
//! inflated bytes. A CBLOCK (raw RFC 1951 DEFLATE) is limited to 256 MiB
//! and 1024 times its packed size; CBLOCKs cannot nest. Materialization
//! permits 2^20 elements after repetitions, 2^24 points and 1 GiB of name
//! bytes. At most 2^20 distinct forward property references are tracked.
//! The layer map separately limits hierarchy expansion (2^20 by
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
use encoding::{Cursor, StringKind};
use geometry::{add, coord, Point};

/// Maximum file size, and cumulative inflated bytes.
pub const FILE_LIMIT: usize = 1 << 30;
/// Maximum inflated bytes per compressed block.
pub const CBLOCK_LIMIT: usize = 1 << 28;
/// Maximum inflated to packed byte ratio.
pub const CBLOCK_RATIO: usize = 1024;
const POINT_LIMIT: usize = 1 << 24;
const REPETITION_LIMIT: usize = 1 << 20;
const PROPERTY_REF_LIMIT: usize = 1 << 20;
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
const CIRCLE: u64 = 27;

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
    fn read(c: &mut Cursor, numbered: bool, inline_kind: StringKind) -> Result<Self> {
        if numbered {
            Ok(Self::Ref(c.uint()?))
        } else {
            Ok(Self::Inline(c.string(inline_kind)?.into()))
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
    fn define(&mut self, c: &mut Cursor, explicit: bool, value: T, offset: usize) -> Result<u64> {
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
        Ok(id)
    }
}

#[derive(Default)]
struct Modal {
    // Metadata is discarded, so only definedness matters. A complete PROPERTY
    // defines the name, value list (possibly empty), and standard flag together.
    property_defined: bool,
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
    radius: Option<i64>,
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
    Circle(Layer, Rc<[Point]>),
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

#[derive(Clone, Copy, Eq, Hash, PartialEq)]
enum PropertyTable {
    Name,
    String,
}

struct ForwardProperty {
    first_use: usize,
    required: StringKind,
}

#[derive(Default)]
struct Decoder {
    names: Table<Box<str>>,
    texts: Table<Box<str>>,
    property_tables: [Table<StringKind>; 2],
    property_refs: HashMap<(PropertyTable, u64), ForwardProperty>,
    strict_offsets: [Option<(usize, usize)>; 6],
    first_offsets: [usize; 6],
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
        if id == CIRCLE {
            let radius = field(&mut m.radius, info & 32 != 0, c, |c| {
                coord(i128::from(c.uint()?), offset)
            })?;
            if radius == 0 {
                return Err(Error::Invalid {
                    offset,
                    what: "zero CIRCLE radius",
                });
            }
            return Ok(Drawing::Circle(layer, geometry::circle(radius).into()));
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
                    Name::read(c, info & 64 != 0, StringKind::Name)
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
                    Name::read(c, info & 32 != 0, StringKind::Ascii)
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
            Drawing::Boundary(_, p) | Drawing::Circle(_, p) | Drawing::Path { points: p, .. } => {
                p.len()
            }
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

    /// Retain strict declarations until END, when all table starts are known.
    fn offsets(&mut self, c: &mut Cursor) -> Result<()> {
        for slot in &mut self.strict_offsets {
            let flag = c.offset();
            let strict = c.uint()?;
            if strict > 1 {
                return Err(Error::Invalid {
                    offset: flag,
                    what: "invalid name table strict flag",
                });
            }
            let offset = c.offset();
            let declared = c.size()?;
            if declared >= self.file_size {
                return Err(Error::Invalid {
                    offset,
                    what: "name table offset outside file",
                });
            }
            if strict == 1 {
                *slot = Some((offset, declared));
            }
        }
        Ok(())
    }

    fn define_property(
        &mut self,
        c: &mut Cursor,
        table: PropertyTable,
        explicit: bool,
        offset: usize,
    ) -> Result<()> {
        let field = c.offset();
        // PROPSTRING itself is binary. Its uses specify the required string type.
        let kind = StringKind::classify(c.bytes()?);
        if table == PropertyTable::Name {
            kind.require(StringKind::Name, field)?;
        }
        let id = self.property_tables[table as usize].define(c, explicit, kind, offset)?;
        if let Some(pending) = self.property_refs.get(&(table, id)) {
            kind.require(pending.required, field)?;
        }
        Ok(())
    }

    fn property_ref(
        &mut self,
        table: PropertyTable,
        id: u64,
        required: StringKind,
        offset: usize,
    ) -> Result<()> {
        if let Some(kind) = self.property_tables[table as usize].values.get(&id) {
            return kind.require(required, offset);
        }
        // One pending entry covers uses of the same ID as different string types.
        let pending = self
            .property_refs
            .entry((table, id))
            .or_insert(ForwardProperty {
                first_use: offset,
                required,
            });
        pending.required = pending.required.max(required);
        check(
            self.property_refs.len(),
            PROPERTY_REF_LIMIT,
            "distinct forward property references",
            offset,
        )
    }

    fn property(&mut self, c: &mut Cursor, offset: usize) -> Result<()> {
        let info = c.byte()?;
        let has_name = info & 4 != 0;
        let reuse_values = info & 8 != 0;
        if !self.modal.property_defined && (!has_name || reuse_values) {
            return Err(Error::Invalid {
                offset,
                what: "undefined property name or value list",
            });
        }
        if has_name {
            if info & 2 != 0 {
                self.property_ref(PropertyTable::Name, c.uint()?, StringKind::Name, offset)?;
            } else {
                c.string(StringKind::Name)?;
            }
        }
        if reuse_values {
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
                10 => {
                    c.string(StringKind::Ascii)?;
                }
                11 => {
                    c.bytes()?;
                }
                12 => {
                    c.string(StringKind::Name)?;
                }
                kind @ 13..=15 => {
                    let required = match kind {
                        13 => StringKind::Ascii,
                        14 => StringKind::Binary,
                        _ => StringKind::Name,
                    };
                    self.property_ref(PropertyTable::String, c.uint()?, required, offset)?;
                }
                _ => {
                    return Err(Error::Invalid {
                        offset,
                        what: "unknown property value type",
                    })
                }
            }
        }
        self.modal.property_defined = true;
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

    fn end(&mut self, c: &mut Cursor, offset: usize) -> Result<()> {
        if c.block.is_some() || self.file_size - offset != 256 {
            return Err(Error::Invalid {
                offset,
                what: "END must occupy the final 256 file bytes",
            });
        }
        if self.offsets_in_end {
            self.offsets(c)?;
        }
        for (declaration, first) in self.strict_offsets.iter().zip(self.first_offsets) {
            if let Some((offset, declared)) = *declaration {
                if declared != first {
                    return Err(Error::Invalid {
                        offset,
                        what: "strict name table offset disagrees with first record",
                    });
                }
            }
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
            if (3..=12).contains(&id) {
                // CELLNAME, TEXTSTRING, PROPNAME, PROPSTRING, LAYERNAME.
                // XNAME is unsupported. Zero denotes an absent table.
                let first = &mut self.first_offsets[((id - 3) / 2) as usize];
                if *first == 0 {
                    *first = offset; // Cursor::offset reports the enclosing CBLOCK.
                }
                self.in_cell = false;
                self.modal = Modal::default();
            }
            match id {
                0 => {} // PAD
                2 => return self.end(c, offset),
                3..=10 => {
                    // Name table pairs: implicit ID, then explicit ID.
                    let explicit = id.is_multiple_of(2);
                    match id {
                        3 | 4 => {
                            let s = c.string(StringKind::Name)?.into();
                            self.names.define(c, explicit, s, offset)?;
                        }
                        5 | 6 => {
                            let s = c.string(StringKind::Ascii)?.into();
                            self.texts.define(c, explicit, s, offset)?;
                        }
                        7 | 8 => {
                            self.define_property(c, PropertyTable::Name, explicit, offset)?;
                        }
                        _ => {
                            self.define_property(c, PropertyTable::String, explicit, offset)?;
                        }
                    }
                }
                11 | 12 => {
                    // LAYERNAME carries a name and two intervals, without a reference number.
                    c.string(StringKind::Name)?;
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
                    let name = Name::read(c, id == 13, StringKind::Name)?;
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
                // Every limit of a circle is reported at its record.
                CIRCLE => self.element(c, id, offset).map_err(|error| match error {
                    Error::Limit { what, limit, .. } => Error::Limit {
                        offset,
                        what,
                        limit,
                    },
                    error => error,
                })?,
                28 => self.property(c, offset)?,
                29 if self.modal.property_defined => {}
                29 => {
                    return Err(Error::Invalid {
                        offset,
                        what: "PROPERTY_REPEAT before PROPERTY",
                    })
                }
                34 => self.compressed_block(c, offset)?,
                _ => {
                    let name = match id {
                        1 => "START",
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
        let missing = self
            .property_refs
            .into_iter()
            .filter_map(|((table, id), pending)| {
                let label = match table {
                    PropertyTable::String => "PROPSTRING",
                    PropertyTable::Name => "PROPNAME",
                };
                (!self.property_tables[table as usize]
                    .values
                    .contains_key(&id))
                .then_some((pending.first_use, label, id))
            });
        if let Some((offset, table, id)) = missing.min() {
            return Err(Error::UnknownName { offset, table, id });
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
                        Drawing::Circle((layer, datatype), points) => Element::Circle {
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
        if c.uint()? != 1 || c.string(StringKind::Ascii)? != "1.0" {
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
    fn forward_property_budget_counts_distinct_table_and_id_pairs() {
        let mut decoder = Decoder::default();
        for id in 0..PROPERTY_REF_LIMIT as u64 {
            decoder
                .property_ref(PropertyTable::Name, id, StringKind::Name, 10)
                .unwrap();
        }
        decoder
            .property_ref(PropertyTable::Name, 0, StringKind::Name, 20)
            .unwrap();
        assert_eq!(
            decoder.property_refs[&(PropertyTable::Name, 0)].first_use,
            10
        );
        assert_eq!(
            decoder.property_ref(PropertyTable::String, 0, StringKind::Binary, 30),
            Err(Error::Limit {
                offset: 30,
                what: "distinct forward property references",
                limit: PROPERTY_REF_LIMIT as u64,
            })
        );
    }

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
