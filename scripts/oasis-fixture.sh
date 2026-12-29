#!/bin/sh
# One-time fixture conversion with KLayout 0.30.12.
# scripts/oasis-fixture.sh pex/tests/fixtures/wires.gds pex/tests/fixtures/wires.oas
# --cblocks selects DEFLATE. Level 0 disables forming new shape arrays.
# The original instance array of four VIA1 cuts is retained.
# strmcmp --expand-arrays pex/tests/fixtures/wires.gds pex/tests/fixtures/wires.oas
# exits 0 with no differences for these files (KLayout 0.30.12).
# cargo test --test gds oasis_conversion compares resolved nets, ports and outputs.
set -eu
if [ "$#" -ne 2 ]; then
    echo "usage: $0 input.gds output.oas" >&2
    exit 2
fi
exec strm2oas --cblocks --compression-level=0 "$1" "$2"
