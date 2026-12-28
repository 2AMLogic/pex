#!/bin/sh
# Converts the GDSII fixture to OASIS, once, with KLayout as an external program.
#
#     scripts/oasis-fixture.sh pex/tests/fixtures/wires.gds pex/tests/fixtures/wires.oas
#
# The conversion is committed and this script documents it: `strm2oas` of KLayout
# 0.30.12 writes the stream with compressed blocks on (the default) and shape
# arrays off, so that every element is one BOX, PATH, TEXT or PLACEMENT record and
# the array of cuts is one type-1 repetition. The conversion was checked with
# `klt diff` on the two files: equal geometry, labels and hierarchy. KLayout is
# used as an external program only; no source of it was read.
set -eu
strm2oas --compression-level=0 "$1" "$2"
