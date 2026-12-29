//! Primitive data types of SEMI P39. All file and record lengths are unsigned integers.

use super::{Error, Result};
use crate::gds::records::Real;

/// P39 string types, ordered from arbitrary bytes to the most restrictive.
#[derive(Clone, Copy, Default, Eq, Ord, PartialEq, PartialOrd)]
pub(super) enum StringKind {
    #[default]
    Binary,
    Ascii,
    Name,
}

impl StringKind {
    pub fn classify(bytes: &[u8]) -> Self {
        let mut kind = if bytes.is_empty() {
            Self::Ascii
        } else {
            Self::Name
        };
        for byte in bytes {
            match byte {
                b'!'..=b'~' => {}
                b' ' => kind = Self::Ascii,
                _ => return Self::Binary,
            }
        }
        kind
    }

    pub fn require(self, required: Self, offset: usize) -> Result<()> {
        if self < required {
            return Err(Error::Invalid {
                offset,
                what: match required {
                    Self::Name => "OASIS n-string requires one or more printable ASCII characters excluding space",
                    _ => "OASIS a-string requires printable ASCII characters",
                },
            });
        }
        Ok(())
    }
}

pub(super) struct Cursor<'a> {
    bytes: &'a [u8],
    pub pos: usize,
    // An inflated byte has no file address. Report the containing CBLOCK.
    pub block: Option<usize>,
}

impl<'a> Cursor<'a> {
    pub fn file(bytes: &'a [u8]) -> Self {
        Self {
            bytes,
            pos: 0,
            block: None,
        }
    }

    pub fn compressed(bytes: &'a [u8], offset: usize) -> Self {
        Self {
            bytes,
            pos: 0,
            block: Some(offset),
        }
    }

    pub fn offset(&self) -> usize {
        self.block.unwrap_or(self.pos)
    }

    pub fn remaining(&self) -> usize {
        self.bytes.len() - self.pos
    }

    pub fn consumed(&self) -> &'a [u8] {
        &self.bytes[..self.pos]
    }

    pub fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        if n > self.remaining() {
            return Err(Error::Truncated {
                offset: self.offset(),
            });
        }
        let start = self.pos;
        self.pos += n;
        Ok(&self.bytes[start..self.pos])
    }

    pub fn byte(&mut self) -> Result<u8> {
        Ok(self.take(1)?[0])
    }

    pub fn uint(&mut self) -> Result<u64> {
        let offset = self.offset();
        let mut value = 0;
        let mut shift = 0;
        loop {
            let byte = self.byte()?;
            let group = u64::from(byte & 0x7f);
            // The END padding length commonly encodes zero in over 200 bytes.
            if group != 0 {
                if shift >= 64 || group > u64::MAX >> shift {
                    return Err(Error::Invalid {
                        offset,
                        what: "integer exceeds 64 bits",
                    });
                }
                value |= group << shift;
            }
            if byte & 128 == 0 {
                return Ok(value);
            }
            shift = (shift + 7).min(64);
        }
    }

    pub fn sint(&mut self) -> Result<i64> {
        Ok(signed(self.uint()?))
    }

    pub fn size(&mut self) -> Result<usize> {
        let offset = self.offset();
        usize::try_from(self.uint()?).map_err(|_| Error::Invalid {
            offset,
            what: "length exceeds address space",
        })
    }

    pub fn bytes(&mut self) -> Result<&'a [u8]> {
        let len = self.size()?;
        self.take(len)
    }

    pub fn string(&mut self, kind: StringKind) -> Result<&'a str> {
        let offset = self.offset();
        let bytes = self.bytes()?;
        StringKind::classify(bytes).require(kind, offset)?;
        std::str::from_utf8(bytes).map_err(|_| Error::Invalid {
            offset,
            what: "invalid string",
        })
    }

    pub fn real(&mut self) -> Result<Real> {
        let kind = self.uint()?;
        self.real_value(kind)
    }

    pub fn real_value(&mut self, kind: u64) -> Result<Real> {
        let offset = self.offset();
        let (mut value, exact) = match kind {
            0..=5 => {
                let (num, den) = match kind {
                    0 | 1 => (self.uint()?, 1),
                    2 | 3 => (1, self.uint()?),
                    _ => (self.uint()?, self.uint()?),
                };
                if den == 0 {
                    return Err(Error::Invalid {
                        offset,
                        what: "zero real denominator",
                    });
                }
                // Reduce before conversion. A binary64 has 53 significant bits
                // and can represent a reduced fraction only with a dyadic denominator.
                let (mut gcd, mut rem) = (den, num);
                while rem != 0 {
                    (gcd, rem) = (rem, gcd % rem);
                }
                let (num, den) = (num / gcd, den / gcd);
                let bits = if num == 0 {
                    0
                } else {
                    64 - num.leading_zeros() - num.trailing_zeros()
                };
                (num as f64 / den as f64, den.is_power_of_two() && bits <= 53)
            }
            6 => (
                f32::from_le_bytes(self.take(4)?.try_into().unwrap()) as f64,
                true,
            ),
            7 => (f64::from_le_bytes(self.take(8)?.try_into().unwrap()), true),
            _ => {
                return Err(Error::Invalid {
                    offset,
                    what: "unknown real type",
                })
            }
        };
        if !value.is_finite() {
            return Err(Error::Invalid {
                offset,
                what: "non-finite real",
            });
        }
        if matches!(kind, 1 | 3 | 5) {
            value = -value;
        }
        Ok(Real { value, exact })
    }

    pub fn gdelta(&mut self) -> Result<(i64, i64)> {
        let first = self.uint()?;
        if first & 1 == 0 {
            Ok(directed(first >> 1, 3))
        } else {
            Ok((signed(first >> 1), self.sint()?))
        }
    }
}

fn signed(value: u64) -> i64 {
    let magnitude = (value >> 1) as i64;
    if value & 1 == 0 {
        magnitude
    } else {
        -magnitude
    }
}

/// A two- or three-bit compass direction followed by the magnitude.
pub(super) fn directed(value: u64, bits: u32) -> (i64, i64) {
    let m = (value >> bits) as i64;
    match value & ((1 << bits) - 1) {
        0 => (m, 0),
        1 => (0, m),
        2 => (-m, 0),
        3 => (0, -m),
        4 => (m, m),
        5 => (-m, m),
        6 => (-m, -m),
        _ => (m, -m),
    }
}
