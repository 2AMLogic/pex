#!/usr/bin/env python3
"""Writes the GDSII fixture of the layout reader, by hand, record by record.

    python3 scripts/gds-fixture.py --output pex/tests/fixtures/wires.gds
    python3 scripts/gds-fixture.py --fixture fill --output pex/tests/fixtures/fill.gds

The fixtures are committed, and `pex/tests/gds.rs` builds the same streams
with a writer of its own and holds the files to them byte for byte, so that
a change to either is a change to both. Nothing here needs a layout
library: a record is its
length in bytes, the four of its header included, its type, its data
type and its data, all big-endian.

What it draws, in a database unit of 1 nm:

* `BAR_X`: a bar on 68/20 from x = 0 to 10 um at y = 4.5 to 5.5 um.
* `BAR_Y`: a bar on 69/20 from x = 0 to 10 um at y = 0 to 0.6 um, drawn
  along x and placed along y.
* `VIA1`: a box on 67/44 of 0.2 um about the origin.
* `RUN`: a path on 69/20 of width 1 um from x = 0 to 10 um at y = 0.5.
* `CROSSING`: `BAR_X` as drawn and `BAR_Y` turned by 90 degrees, the
  two thick wires that cross on two layers of the geode-fem reference
  case (`pex/tests/fixtures/geode-fem.json`, `crossing`): `along_x`
  from (0, 4.5) to (10, 5.5) and `along_y` from (4.7, 0) to (5.3, 10).
  Four texts on 68/5 and 69/5 name the nets `AX` and `AY` and their
  ports at the ends of the wires.
* `WIRES`: `CROSSING`; a box on 68/20 from (0, 0) to (10, 1) with a
  property; `RUN` at (8, 0) and `RUN` reflected about the x axis at
  (12, 4); a 2 by 2 array of `VIA1` over the overlap of the box and the
  first run, at x = 8.5 and 9.5 um and y = 0.3 and 0.7 um; texts `P0`
  on 68/5 and `Q0` on 69/5 at both ends of the runs; and a boundary on
  64/20 under the box, which maps to nothing and is a warning.

`WIRES` references every other cell, so it is the top cell; `CROSSING`
is read by name for the reference case.

The `fill` fixture (`--fixture fill`), in the same database unit:

* `WIRE_A`: a bar on 68/20 from (0, 0) to (10, 0.5) um, with the texts
  `A` on 68/5 at both of its ends.
* `WIRE_B`: a bar on 68/20 from (0, 2) to (10, 2.5) um, with the texts
  `B` on 68/5 at both of its ends.
* `SQUARE`: a box on 68/21 of 1 um about the origin.
* `FILL`: the two wires; a 5 by 1 array of `SQUARE` at x = 1, 3, 5, 7
  and 9 um and y = 0.75 um, of a column spacing of 2 um (the record's
  end over the count, as the reader takes it), dummy fill on a datatype
  of its own, which
  the layer map `pex/tests/fixtures/fill-map.json` names a fill layer of
  `M1`; and a boundary on 64/20 under the wires, which maps to nothing
  and is a warning.
"""

import argparse
import hashlib
import math
import struct
import sys

NO_DATA, BIT_ARRAY, INT2, INT4, REAL8, ASCII = 0x00, 0x01, 0x02, 0x03, 0x05, 0x06
HEADER, BGNLIB, LIBNAME, UNITS, ENDLIB, BGNSTR, STRNAME, ENDSTR = range(8)
BOUNDARY, PATH, SREF, AREF, TEXT, LAYER, DATATYPE, WIDTH, XY, ENDEL, SNAME, COLROW = range(
    0x08, 0x14
)
NODE, TEXTTYPE, PRESENTATION, STRING, STRANS, MAG, ANGLE = 0x15, 0x16, 0x17, 0x19, 0x1A, 0x1B, 0x1C
PATHTYPE, ELFLAGS, NODETYPE, PROPATTR, PROPVALUE, BOX, BOXTYPE = (
    0x21, 0x26, 0x2A, 0x2B, 0x2C, 0x2D, 0x2E,
)
BGNEXTN, ENDEXTN = 0x30, 0x31


def record(kind, data_type, body=b""):
    return struct.pack(">HBB", 4 + len(body), kind, data_type) + body


def int2(kind, *values):
    return record(kind, INT2, b"".join(struct.pack(">h", v) for v in values))


def int4(kind, *values):
    return record(kind, INT4, b"".join(struct.pack(">i", v) for v in values))


def string(kind, text):
    body = text.encode("ascii")
    return record(kind, ASCII, body + (b"\0" if len(body) % 2 else b""))


def gds_real(value):
    if value == 0.0:
        return b"\0" * 8
    sign = 0
    if value < 0.0:
        sign, value = 0x80, -value
    exponent = math.ceil(math.log(value, 16.0))
    mantissa = value / 16.0**exponent
    if mantissa >= 1.0:
        exponent, mantissa = exponent + 1, mantissa / 16.0
    bits = int(round(mantissa * 2**56))
    if bits >= 2**56:
        bits, exponent = bits >> 4, exponent + 1
    return bytes([sign | (exponent + 64)]) + bits.to_bytes(7, "big")


def reals(kind, *values):
    return record(kind, REAL8, b"".join(gds_real(v) for v in values))


def points(*pairs):
    return int4(XY, *(c for pair in pairs for c in pair))


def boundary(layer, datatype, *pairs):
    return record(BOUNDARY, NO_DATA) + int2(LAYER, layer) + int2(DATATYPE, datatype) + points(*pairs) + record(ENDEL, NO_DATA)


def path(layer, datatype, width, *pairs):
    return (
        record(PATH, NO_DATA)
        + int2(LAYER, layer)
        + int2(DATATYPE, datatype)
        + int2(PATHTYPE, 0)
        + int4(WIDTH, width)
        + points(*pairs)
        + record(ENDEL, NO_DATA)
    )


def box(layer, boxtype, *pairs, props=()):
    body = record(BOX, NO_DATA) + int2(LAYER, layer) + int2(BOXTYPE, boxtype) + points(*pairs)
    for attr, value in props:
        body += int2(PROPATTR, attr) + string(PROPVALUE, value)
    return body + record(ENDEL, NO_DATA)


def sref(name, at, angle=None, reflect=False):
    body = record(SREF, NO_DATA) + string(SNAME, name)
    if reflect or angle is not None:
        body += record(STRANS, BIT_ARRAY, struct.pack(">H", 0x8000 if reflect else 0))
    if angle is not None:
        body += reals(ANGLE, angle)
    return body + points(at) + record(ENDEL, NO_DATA)


def aref(name, columns, rows, *pairs):
    return (
        record(AREF, NO_DATA)
        + string(SNAME, name)
        + int2(COLROW, columns, rows)
        + points(*pairs)
        + record(ENDEL, NO_DATA)
    )


def text(layer, texttype, name, at):
    return (
        record(TEXT, NO_DATA)
        + int2(LAYER, layer)
        + int2(TEXTTYPE, texttype)
        + points(at)
        + string(STRING, name)
        + record(ENDEL, NO_DATA)
    )


def cell(name, *elements):
    return int2(BGNSTR, *([0] * 12)) + string(STRNAME, name) + b"".join(elements) + record(ENDSTR, NO_DATA)


def wires():
    library = (
        int2(HEADER, 600)
        + int2(BGNLIB, *([0] * 12))
        + string(LIBNAME, "wires")
        + reals(UNITS, 0.001, 1e-9)
    )
    bar_x = cell("BAR_X", boundary(68, 20, (0, 4500), (10000, 4500), (10000, 5500), (0, 5500), (0, 4500)))
    bar_y = cell("BAR_Y", boundary(69, 20, (0, 0), (10000, 0), (10000, 600), (0, 600), (0, 0)))
    via1 = cell("VIA1", box(67, 44, (-100, -100), (100, -100), (100, 100), (-100, 100), (-100, -100)))
    run = cell("RUN", path(69, 20, 1000, (0, 500), (10000, 500)))
    crossing = cell(
        "CROSSING",
        sref("BAR_X", (0, 0)),
        sref("BAR_Y", (5300, 0), angle=90.0),
        text(68, 5, "AX0", (500, 5000)),
        text(68, 5, "AX0", (9500, 5000)),
        text(69, 5, "AY0", (5000, 500)),
        text(69, 5, "AY0", (5000, 9500)),
    )
    top = cell(
        "WIRES",
        box(68, 20, (0, 0), (10000, 0), (10000, 1000), (0, 1000), (0, 0), props=((1, "pex fixture"),)),
        sref("CROSSING", (0, 0)),
        sref("RUN", (8000, 0)),
        sref("RUN", (12000, 4000), reflect=True),
        aref("VIA1", 2, 2, (8500, 300), (9500, 300), (8500, 700)),
        text(68, 5, "P0", (500, 500)),
        text(69, 5, "P0", (17500, 500)),
        text(69, 5, "Q0", (12500, 3500)),
        text(69, 5, "Q0", (21500, 3500)),
        boundary(64, 20, (0, -3000), (10000, -3000), (10000, -2000), (0, -2000), (0, -3000)),
    )
    return library + bar_x + bar_y + via1 + run + crossing + top + record(ENDLIB, NO_DATA)


def fill():
    library = (
        int2(HEADER, 600)
        + int2(BGNLIB, *([0] * 12))
        + string(LIBNAME, "fill")
        + reals(UNITS, 0.001, 1e-9)
    )
    wire_a = cell(
        "WIRE_A",
        boundary(68, 20, (0, 0), (10000, 0), (10000, 500), (0, 500), (0, 0)),
        text(68, 5, "A", (500, 250)),
        text(68, 5, "A", (9500, 250)),
    )
    wire_b = cell(
        "WIRE_B",
        boundary(68, 20, (0, 2000), (10000, 2000), (10000, 2500), (0, 2500), (0, 2000)),
        text(68, 5, "B", (500, 2250)),
        text(68, 5, "B", (9500, 2250)),
    )
    square = cell("SQUARE", box(68, 21, (0, 0), (1000, 0), (1000, 1000), (0, 1000), (0, 0)))
    top = cell(
        "FILL",
        sref("WIRE_A", (0, 0)),
        sref("WIRE_B", (0, 0)),
        aref("SQUARE", 5, 1, (1000, 750), (11000, 750), (1000, 750)),
        boundary(64, 20, (0, -3000), (10000, -3000), (10000, -2000), (0, -2000), (0, -3000)),
    )
    return library + wire_a + wire_b + square + top + record(ENDLIB, NO_DATA)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output", required=True, help="the stream to write")
    parser.add_argument("--fixture", choices=["wires", "fill"], default="wires")
    args = parser.parse_args()
    data = {"wires": wires, "fill": fill}[args.fixture]()
    with open(args.output, "wb") as stream:
        stream.write(data)
    digest = hashlib.sha256(data).hexdigest()
    print(f"{args.output}: {len(data)} bytes, sha256 {digest}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
