# pex

A from-scratch, MIT-licensed Rust layout parasitic resistance and capacitance
(RC) extraction engine. Its goal is to turn physical IC polygons and dielectric
stackups into coupled SPICE and IEEE 1481 SPEF netlists.

**Current status.** The `pex::resistance` solver meshes polygonal conductors
with integer vertices, slots and edges of any slope. `extract_multilayer`
connects those meshes through explicit cuts defined by a process stackup.
Both extraction paths return a multi-terminal conductance matrix, pairwise
effective resistances and equivalent resistor edges. `pex::spice` writes
either network as a SPICE `.subckt` with a JSON report of the port mapping,
matrices and diagnostics; the report of a multilayer network also records
each layer's sheet resistance, the coordinate scale and the resistance of
every cut. The `pex::stackup` module loads and validates dielectric, conductor
and via layers from TOML or JSON, and reads the dielectric layers of a stack
from the shared structure file (JSON, format version 1) together with a
process table of conductors and vias. `pex::benchmarks` and `pex::verify`
provide analytic RC references and physical
invariant checks. `pex::bias` moves a shape by the etch bias of its layer,
which `pex::capacitance` applies to every shape and
`pex::resistance::extract_biased` to a sheet. `pex::capacitance` computes the Maxwell capacitance matrix
from conductor surface panels, cut evenly or graded towards the conductor
edges, in homogeneous media and lossless planar
dielectric stacks, and the complex shunt admittance `Y = G + jωC` of the
conductors over conductive slabs such as a silicon substrate.
`pex::spice::write_rc_subckt` writes a Maxwell matrix as a SPICE `.subckt`
of capacitors, and an admittance at its extraction frequency as a narrowband
RC network, refusing a matrix that no network of passive branches
reproduces. `pex::reduce` eliminates the nodes of an RC network whose time
constant is below a threshold, `pex::rc` joins the resistance mesh of each
net, on one layer or across layers through vias, with the panel charges of one
capacitance solve into the distributed RC network it reduces. Such a network
is written as a SPICE `.subckt` by `pex::spice::write_network_subckt`, and as
IEEE 1481 SPEF by `pex::spef`, one `*D_NET` block per net, from the nets and
connections the caller names. `pex::layout` merges the shapes, via cuts and
pins of a layout drawn against a stackup into nets with their sheets, and
`pex::pipeline` takes a layout model and a stackup through all of it to a
reduced RC network, a SPEF file, a SPICE `.subckt` and a JSON summary; the
`pex` command runs that pipeline on the layout in its JSON form or read
from a binary GDSII or OASIS stream or a routed DEF design with its LEF
library:

```sh
pex --layout layout.json --stackup stackup.json \
    --spef out.spef --spice out.spice --json out.json \
    --epsilon-r 3.9 --ground-plane 0 --max-edge 1 --max-cell 1000

pex --layout top.gds --stackup stackup.toml --layer-map layers.json \
    [--cell TOP] [--window 0,0,50,50] --spef out.spef --json out.json \
    --epsilon-r 3.9 --ground-plane 0 --max-edge 1 --max-cell 1000

pex --layout routed.def --lef tech.lef --lef cells.lef --stackup stackup.toml \
    --spef out.spef --epsilon-r 3.9 --max-edge 1 --max-cell 1000
```

`--refine <n>` also extracts at `n` finer meshes, each with every cell cut in
two along each axis, and writes to the `--json` summary how much every net's
capacitances and resistances changed between the two finest.
`--refine-target <fraction>` refines until the largest change is within the
fraction, or writes nothing and fails before a mesh above `--max-panels`
(32768) is solved. The files are those of the finest mesh. A change is not a
bound on the error: on the parallel-plate benchmark the capacitance changes by
up to twenty times less than it is off. The rules and the measured table are in
[`pex::pipeline`](pex/src/pipeline.rs) under *Refinement*.

`--corners <file> --corner <name>` extracts at a process corner: see
[Process corners](#process-corners). `pex --help` lists the options. [`pex::layout`](pex/src/layout.rs) documents
the JSON layout format. [`pex::oasis`](pex/src/oasis.rs) recognizes an OASIS
1.0 file by its 13-byte signature, including when its filename ends in
`.gds`. Other `.gds` files use [`pex::gds`](pex/src/gds.rs). Other inputs
use JSON. Both stream formats accept the same `--layer-map`, `--cell` and
`--window`. The map identifies vias, fill and label layers. Label text on
metal names the net and binds its port. The reader reports unmapped geometry
by layer and datatype.

A `PATH` of either format may run at any slope. It is stroked into one
polygon on the database grid. The offsets of an oblique segment are
rounded to the nearest database unit. Axis-aligned and 45 degree edges
keep their slopes through joints. A turn beyond 120 degrees is bevelled.
A GDSII round end is approximated by half an octagon. Rounding its
vertices can exclude a label just inside the ideal semicircle. A path
that doubles back or folds over itself is refused. An oblique outline
overlaps other shapes only where their edges cross on the grid, and takes
the etch bias of its layer as any outline does. [`pex::gds`](pex/src/gds.rs)
has the rules.

The OASIS reader accepts rectangles, polygons, paths, trapezoids, texts,
circles, placements and all repetition types. A circle is read as a convex
octagon with axis-aligned and 45 degree sides on the database grid. Its area
is that of the disk and its extent is the diameter, both before rounding the
side length, and its boundary lies from 4.9% of the radius inside the circle
to 5.8% outside. A radius of one database unit gives a diamond. A circle on a
via layer is one cut at its center when its diameter is the `cut_width_um` of
the via. [`pex::oasis`](pex/src/oasis.rs) has the rules. An extension record
gives a named error. A file and its cumulative inflated data are each limited to
1 GiB. One compressed block may expand to at most 256 MiB and 1024 times
its compressed size. Compressed blocks cannot nest. The parser limits the
decoded library to 2^20 elements after repetitions, 2^24 points and 1 GiB
of materialized names. It tracks up to 2^20 distinct forward references to
property names and strings. The layer map's `expansion_limit` separately bounds
placed elements and instances in the selected cell (default 2^20). The
shared hierarchy walk uses an explicit stack and detects cycles.

A `.def` layout is a DEF 5.8 design, read with the LEF 5.8 files of
`--lef`, the technology first. The files are parsed by
[`ariadne-pnr`](https://crates.io/crates/ariadne-pnr), and
[`pex::def`](pex/src/def.rs) takes into the layout model:

- the horizontal and vertical wires of `NETS` and `SPECIALNETS`, at the LEF,
  `NONDEFAULTRULES` (with `TAPER` and `TAPERRULE`) or special-wire width,
  with their point extensions, and regular-net `RECT` patches;
- LEF vias, DEF `VIAS` and generated via arrays, as cuts and metal
  enclosures;
- the rectangles and polygons of top-level `PINS` (named `<port>`), and the
  LEF `PORT` geometry of connected instance pins (named `<inst>:<pin>`) under
  the component's orientation.

Each LEF routing layer is the stackup conductor of the same name, and each
cut must be the `cut_width_um` square of the one stackup via between its two
conductors and overlap its placed via's enclosure on both layers.
Electrical values come from the stackup, not the LEF. An
unresolved layer, via, rule or pin, a construct outside this subset (a
non-manhattan wire, an odd wire width in database units, `MASK` or `STYLE` on
a wire) and a cut the model cannot hold are errors that name where they are.
So are a via with no cut between two of its conductors, a hierarchical net or
port name (an unescaped `DIVIDERCHAR`; the model holds one level for a net),
and `BUSBITCHARS` other than `[]`.
`BLOCKAGES`, `OBS` and the pins of unconnected instances add no metal. The
full rules are in the module documentation.

`cargo test --test def` checks the reader on a fixture written for this
repository. Its committed records show OpenSTA reading all five nets of the
SPEF, and chronos annotating the one net that is a resistive tree and
refusing the other four as `NotATree`
(`pex/tests/fixtures/chronos-def-spef.txt` gives the chronos commit and
command).

To read the dielectric layers from a shared v1 structure JSON file, pass
it with `--structure`. The accompanying `--stackup` is a native process
table with its usual `conductors` and `vias` arrays and an empty top-level
`dielectrics` array (`dielectrics = []` in TOML or `"dielectrics": []` in
JSON). For example, to place a grounded backside 4 µm below the top of
an open substrate and write a SPEF file, run

```sh
pex --layout layout.json --structure structure.json --stackup process.toml \
    --substrate-depth 4 --stratified --backside ground --spef out.spef
```

When the bottom layer omits `thickness`, supply a finite positive depth
`d` in micrometres with `--substrate-depth`. The layer spans `z = −d` to
`z = 0`. When the bottom layer specifies a thickness, it
starts at zero and the reader ignores the depth option. The solve options
`--backside`, `--open-epsilon-r` and `--top-epsilon-r` select the exterior
media. A layer with `material` and `eps_r` that omits `conductivity_s_m`
is treated as nonconducting and named on stderr and in the JSON warnings,
unless a [process corner](#process-corners) gives it a conductivity.

Extraction is electrostatic by default, and warns `conductivity_ignored`
when a slab conducts, or `dielectric_loss_ignored` when a slab has a
dielectric loss (`loss_tangent` or `epsilon_r_loss` in a stackup document, a
negative `eps_r` imaginary part in a structure file). `--frequency <Hz>` with
`--stratified` includes the conductivity and the loss at that frequency: the SPICE and JSON outputs then carry metal
resistances, capacitances and substrate conductances, a narrowband network.
SPEF has no record for those conductances, so `--spef` fails and no output
is written; extract without `--frequency` for a timing SPEF. A negative
branch is refused: between two wires above a grounded lossy substrate the
conductance branch is negative, and such a pair has no passive network
unless the metal or a contact touches the conducting slab
(`pex/tests/narrowband.rs`). The complex solve is dense up to 5792 panels and
window by window above that (`pex::capacitance::windowed`, *Conducting
slabs*). Substrate coupling reaches farther than oxide coupling: the halo must
grow with the depth to the substrate's ground, and over a substrate with none
no short halo is accurate. A coupling the halo drops has no branch, so it is
also not checked for a negative one.

The pipeline solves electrostatic capacitance in one dense solve up to 8192 panels.
Above that limit it solves window by window, with a default halo of 5 µm
(`--halo`) and section size of 10 µm (`--section`). Use `--windowed` to
run the windowed solver below the limit too. The JSON summary records
which solver ran and what the windowed solve dropped. `--threads` sets
how many threads solve the windows: one by default, which starts no
thread; the files are the same bytes at any count, and no more threads
are started than there are windows (`pex::capacitance::windowed`,
*Threads*).

A shape marked `"floating": true` in the JSON layout, or drawn on a pair
the layer map names a fill layer (`"fill": [{ "gds_layer": 68,
"gds_datatype": 21, "layer": "M1" }]`), is dummy metal: the solve gives
it no net charge and no row or column, it has no node in any file, and
the summary counts it under `floating`, naming the pieces a window cut.
`--float-unnamed` lets every conductor that no net names and no pin
bounds float as well. Without either, such metal is held at zero volts as
before. A layout without floating shapes produces the same SPEF, SPICE and
JSON files byte for byte.

A stackup may give a reference temperature (`reference_temperature_c`, in
degrees Celsius) and, on each conductor and via layer, a linear `tc1` and
a quadratic `tc2` temperature coefficient. `--temperature <C>` scales
every sheet and cut resistance of a layer that carries a coefficient to
C degrees Celsius as `R_ref · (1 + tc1 · ΔT + tc2 · ΔT²)`, before anything
is meshed; the capacitance does not change. A layer without a coefficient
keeps its resistance and is named in a warning, and a coefficient with no
reference temperature is refused. The JSON summary records the
temperature under `temperature` and the SPEF file carries it as a
comment. Without `--temperature` the files are byte for byte as before.

### Process corners

A corner file, TOML or JSON, names corners and, per layer, replaces or
adjusts the values of one stackup. Conductors are referred to by name, vias
by `lower` and `upper`, and dielectrics, which have no name, by their
position in `dielectrics`, from 0:

```toml
[[corners]]
name = "cworst"

[[corners.dielectrics]]
index = 0
thickness_scale = 0.9
epsilon_r_scale = 1.05
loss_tangent_scale = 1.2

[[corners.conductors]]
layer = "M1"
thickness_scale = 1.1
sheet_resistance_scale = 0.9
etch_bias_delta_um = 0.01

[[corners.vias]]
lower = "M1"
upper = "M2"
resistance_per_cut_ohm = 4.0
```

```sh
pex --layout layout.json --stackup stackup.toml \
    --corners corners.toml --corner cworst \
    --stratified --spef cworst.spef --json cworst.json --max-edge 1 --max-cell 1000
```

An entry writes at most one key of each row, and a quantity it leaves out
keeps its nominal value:

| entry | replaces | adjusts |
| --- | --- | --- |
| `conductors` | `thickness_um` | `thickness_scale` |
| | `sheet_resistance_ohm_per_sq` | `sheet_resistance_scale` |
| | `etch_bias_um`, of either sign or zero | `etch_bias_delta_um`, added; of either sign, not zero |
| `vias` | `resistance_per_cut_ohm` | `resistance_per_cut_scale` |
| | `cut_width_um` | `cut_width_scale` |
| `dielectrics` | `thickness_um` | `thickness_scale` |
| | `epsilon_r` | `epsilon_r_scale` |
| | `conductivity_s_per_m`, `>= 0` | `conductivity_scale` |
| | `loss_tangent`, `>= 0` | `loss_tangent_scale` |

Every number, and every value it results in, must be finite, and `> 0`
where the table says nothing else. A scale multiplies the nominal value, so
it leaves a conductivity or a loss tangent of zero at zero.

The corner is applied before a GDSII or OASIS stream is read, so the
stream's cuts must be drawn at the corner's cut width; the resistance per
cut does not follow the width. An etch bias must be a whole number of
database units, as in the stackup. A slab's loss part is the corner's
`epsilon_r` times its `loss_tangent`, also where the stackup writes
`epsilon_r_loss`. Conductivity and loss take effect at a positive
`--frequency`.

A dielectric whose thickness changes moves every height at or above its top
face by the difference, keeps heights below its bottom face and keeps the
fraction of a height inside it. A conductor whose thickness changes keeps
its bottom face and moves nothing. `--temperature` scales the resistances
the corner gives. Under `--epsilon-r`, which reads no slab, a corner with a
`dielectrics` entry is refused. The JSON summary and the SPEF file name the
corner; without `--corner` the files are byte for byte as before. The rules
are in [`pex::stackup::corner`](pex/src/stackup/corner.rs), and
`cargo test --test corner` checks them; `cargo test --test narrowband`
checks a lossy corner at 10 GHz.

## Why build this

Post-layout sign-off on analog, mixed-signal, and standard-cell designs lives or
dies on accurate interconnect resistance and coupling capacitance. Existing open
extractors either use coarse perimeter/area heuristics or require heavyweight
external meshes with brittle netlist stitching. `pex` is built to sit cleanly
between [klayout-tools](https://github.com/2AMLogic/klayout-tools) layout
geometry, dielectric stackup descriptions, and
[capsaicin](https://github.com/2AMLogic/capsaicin) /
[chronos](https://github.com/2AMLogic/chronos) simulation and timing:

1. **Exact analytic + field-calibrated primitives.** Validate every sheet,
   via-array, parallel-plate, fringing, and lateral-coupling kernel against
   closed-form benchmarks and 3D field-solver references
   ([geode-fem](https://github.com/2AMLogic/geode-fem),
   [fasterhenry](https://github.com/2AMLogic/fasterhenry)).
2. **Slotted power metal and multi-finger devices.** First-class polygon
   discretization for slotted thick top metal, tapered traces, and dense analog
   routing.
3. **Moment-preserving RC reduction.** TICER / nodal elimination so extracted
   SPICE `.subckt` and SPEF outputs run fast without distorting dominant poles
   or crosscoupling victim glitches.

## The plan

1. **Analytic benchmark harness (implemented).** Canonical 2D/3D conductor configurations
   (parallel plate, microstrip, coplanar strips, crossing bus, Kelvin via
   chain, slotted resistor) with exact or published field-solver reference
   values.
2. **Stackup and geometry model (partially implemented).** Validated TOML and
   JSON stackups describe planar dielectric layers, conductor thickness, sheet
   resistance, etch bias, via cuts and their temperature coefficients. The
   shared structure file (JSON,
   format version 1) supplies the dielectric layers while the process table
   supplies the conductors and vias. `pex::gds` and `pex::oasis` read GDSII
   and OASIS into the layout model with a shared layer map, and `pex::def` reads
   routed DEF with its LEF library.
3. **Resistance network extractor (partially implemented).** Finite-volume
   meshing handles traces, bends, tapers, and slots whose edges have any
   slope. Each via cut adds its stackup resistance between the contacted layers.
4. **2.5D and 3D capacitance extractor (partially implemented).** The panel
   solver handles planar stacks with an open or grounded backside: Maxwell
   capacitance between lossless slabs, and frequency-dependent admittance once
   a slab conducts or has a dielectric loss. A windowed solve takes either matrix past its dense panel
   limit, dropping and reporting coupling beyond a halo; it holds
   every conductor at a potential unless it is marked floating: dummy fill
   carries no net charge instead, every solve eliminates it, in a window
   through the panels the window holds, and it has no row or column.
5. **RC network reduction (TICER, implemented).** `pex::rc` joins a
   resistance mesh per net, on one layer or across layers through vias, with
   the panel charges of one capacitance solve, dense or windowed over a mesh
   above the dense panel limit, into an RC network, and
   `pex::reduce` eliminates its internal nodes below a configurable
   time-constant threshold, preserving DC conductance between retained nodes.
   Elimination can change the total coupling capacitance.
6. **SPICE `.subckt` and IEEE 1481 SPEF writers (implemented).** `pex::spice`
   writes a resistor network, a capacitor network or a narrowband RC network
   as a SPICE `.subckt` with a JSON extraction report of its port mapping, and
   a reduced RC network as a `.subckt`;
   `pex::spef` writes a reduced RC network as SPEF, one `*D_NET` block per
   net. `pex::pipeline` takes a layout model and a stackup through the
   resistance, capacitance and reduction stages above to the two files and a
   JSON summary, and the `pex` command runs it.

## Correctness

Run `cargo test --test resistance -- --nocapture` to reproduce the straight-bar,
rotated-strip, tapered-trace, 90-degree bend, and slotted-strap checks, and to
read off the first-order convergence of the resistance near oblique edges. The
geometries, solver settings, references, and results are in the
[sheet-resistance benchmarks](pex/src/resistance.rs#L87-L132).

The validation plan for extraction kernels includes passivity, conservation,
reciprocity, mesh-refinement convergence, and comparisons with closed-form
solutions, `geode-fem` electrostatic solves, and Magic / ngspice reference runs.
One layout has been compared with Magic, below.

`cargo test --test geode_fem -- --nocapture` compares the capacitance solve
with `geode-fem` field solutions for conductors of finite thickness, the
shapes the closed forms and the published strip values do not cover: two
thick wires side by side over a ground plane in one dielectric, the same pair
with air above the oxide, and two thick wires that cross at right angles on
two layers. The reference matrices were solved with `geode` on tetrahedral
meshes outside the test suite and are committed in
`pex/tests/fixtures/geode-fem.json`, with the script that regenerates them,
`scripts/geode-fem-reference.py`; the test calls neither program. Every
entry agrees within the sum of the panel error and the reference's mesh and
box error: `pex` is 1.3 to 2.4 % under the reference on the self entries,
where the mesh error of the reference is 3.6 to 4.0 %, and two negative
controls, one uniform dielectric for the stratified pair and the layers'
heights exchanged for the crossing wires, are refused.

The same test checks three geometries on the planar sky130A stack. Two
met1 wires run side by side, met2 crosses met1, and a met1 wire runs
between two met1 neighbours. Both solvers take wire heights and film
permittivities from the [SKY130 stackup](pex/tests/fixtures/sky130-stackup.toml),
which includes li1 through met5. The reference's mesh and box errors sum to
1.19–1.94 % on the seven self entries and 2.25–3.73 % on the couplings.
Every entry agrees within its reference error plus its panel error. The
largest difference is 1.78 % on the coupling between the two outer wires.
The tables, solver settings and per-entry error estimates are in
[`pex::capacitance`](pex/src/capacitance.rs).

`cargo test --test geode_admittance -- --nocapture` compares the conductance
and effective capacitance of `solve_admittance` with `geode eqs` solutions
for thick wires over conductive silicon, at 0.01, 1 and 100 times the pole of
the substrate under the wires: one 10 by 1 by 0.5 µm trace (100 S/m,
grounded backside), and a pair 1 µm apart (10 S/m, backside grounded and
open). The committed fixture is `pex/tests/fixtures/geode-admittance.json`,
from `scripts/geode-admittance-reference.py`. Every self and mutual entry of
both matrices is within the sum of `pex`'s panel error and the reference's
mesh and box error:

| Case | `G`, `pex` against `geode-fem` | `C_eff` | Reference error | Largest fraction of the bound |
|------|-------------------------------|---------|-----------------|-------------------------------|
| One trace, grounded backside | −2.6 to −2.1 % | −0.9 to −0.1 % | 4.4 to 9.7 % | 0.31 |
| Pair, grounded backside | −4.4 to −4.0 % | −2.4 to +4.4 % | 5.4 to 20.1 % | 0.47 |
| Pair, open backside | −3.0 to +8.2 % | −1.1 to +2.8 % | 1.9 to 24.3 % | 0.49 |

The per-entry table is in the documentation of
[`pex::capacitance::admittance`](pex/src/capacitance/admittance.rs).

`cargo test --test magic -- --nocapture` holds one whole extraction, from a
GDSII file of eight nets on li1, met1 and met2 to the capacitance between
nets and the resistance of each, to a committed run beside Magic 8.3.683
with the sky130A technology file of open_pdks `f6eeac7`. The stack is
`pex/tests/fixtures/sky130-stackup.toml`, which cites the public source of
every value, and `pex` takes its dielectric slabs with thin sheets.
`scripts/magic-reference.py` draws the layout, runs both tools and records
their numbers and settings in `pex/tests/fixtures/magic-reference.json`;
`python3 scripts/magic-reference.py table` prints every entry. The test
calls neither Magic nor the PDK. Against Magic, resistances are 1.0 to
1.7 % lower except on the net with vias, 4.1 % lower, and total capacitances 5 to 36 % lower, mostly because thin sheets
have no side walls. The coupling of two parallel lines is 23 % lower and
that of a crossing 92 % higher. Couplings below 10 aF, several of which
Magic does not report, differ by up to two orders of magnitude. On the two
larger cases cut down to 1 µm lines, `pex` with thick walls in the slabs
gives 2.5 to 2.6 times Magic's coupling; the missing side walls and the
uniform permittivity account for what the other `pex` runs differ from
that, and Magic's 60 to 62 % shortfall is unexplained. Magic uses fitted
rules, so this
is a plausibility check and not an accuracy figure. A second test raises
met1 by 0.1 µm, which the recorded values catch and the wide bounds
against Magic do not.

`cargo test --test geode_conduction -- --nocapture` compares the
two-terminal resistance of `pex::resistance`, on one sheet and through via
cuts, with `geode-fem` direct-current field solutions for an L bend, a
slotted plate, a taper, an oblique jog, and two sheets joined by one via or
by a 2 by 3 via array, where the current in each cut is compared too. The
reference was solved with `geode` on tetrahedral meshes outside the test
suite, with nodes on the slanted edges, and is committed in
`pex/tests/fixtures/geode-conduction.json`, with the script that regenerates
it, `scripts/geode-conduction-reference.py`; the test calls neither program.
The reference method reads a straight bar to `R_sq L / W` within 1e-9, and
each case is held to `abs(R_pex - R_ref) <= error_pex + error_ref` in ohms,
both errors derived from the solvers' own refinement series and neither from
their difference. `pex` differs from the reference by -0.53 to +0.76 %,
within the sum of the two errors. The table, the model of the vias and the
negative controls are in the documentation of
[`pex::resistance`](pex/src/resistance.rs).

`cargo test --test resistance -- spice subckt subcircuit json ngspice` checks
the writers of `pex::spice`: the resistor cards of a written subcircuit
rebuild the extracted conductance matrix, every resistance reads back bit for
bit, the subcircuit and the JSON report are byte for byte deterministic, and
with ngspice on `PATH` the port currents of the written subcircuit match the
columns of that matrix, for a single-layer and for a multilayer extraction
alike.

`cargo test --test capacitance -- spice ngspice` checks the subcircuits that
`pex::spice::write_rc_subckt` writes from the capacitance solves: the
capacitor cards rebuild the Maxwell matrix, and the resistor and capacitor
cards the `G` and `C_eff` of an admittance, each within `1e-12` of the
largest diagonal entry; the bytes and the port mapping are deterministic; a
matrix that no network of passive branches reproduces, positive
semidefinite or not, is refused with the branch named; and with ngspice on
`PATH` the complex currents entering the ports of the written network in an
AC analysis at the extraction frequency, one port at 1 V and the others at
0 V, match every column of `Y` within `1e-9` of the largest magnitude of the
column, for a lossless capacitor network over a grounded and over an open
backside and for lossy networks over a grounded substrate.

`cargo test --test rc -- --nocapture` checks the distributed RC network that
`pex::rc` joins from a resistance mesh per net and a capacitance solve: the
capacitances summed over the nodes of each net are the Maxwell matrix within
`1e-9` of its largest entry, the direct currents of the terminals are those
of the resistance extraction within `1e-9`, the Elmore delay of a wire is
`R C / 2` at its open end within `1e-9` and `3 R C / 8` at its midpoint
within 10 % from five cells on, a reduction keeps the Elmore delay at every
node that stays within `1e-9`, and with ngspice on `PATH` the victim noise
and the 50 % delay of two coupled wires are the same in the full and the
reduced network. The mesh and error table is in the documentation of
[`pex::rc`](pex/src/rc.rs).

`cargo test --test rc_windowed -- --nocapture` checks the network `pex::rc`
joins from a windowed solve. With an infinite halo every element is that of
the dense network within `1e-9`, with each conductor whole and in sections;
with a finite halo the capacitances summed over the nodes of each net are
the windowed matrix of the result within `1e-9` of its largest diagonal
entry; a pair the halo dropped is named by conductor and has no branch; the
same shapes in another order give the same network bit for bit, and on
zero, two and eight threads as on one, in one dielectric and in slabs; and
a bus of 8320 panels above the dense limit gives a network.

`cargo test --test floating -- --nocapture` checks floating conductors,
from the solve to the files. Two geometries put a floating plate between
the two plates of the `parallel-plates` case of `pex::benchmarks`. With the
thin plate off centre, 0.1 µm over the lower one, the outer plates see
52.58 fF, 5.7 % over the area term of their 0.25 µm, where the plate held at
zero volts leaves 1.70 fF. With it half-way, the published value applies:
under equal and opposite potentials the mid-plane of two identical plates in
an open homogeneous medium is an equipotential, so a neutral sheet of no
thickness there changes nothing; the result is that of the two plates alone
within 1e-10, and 0.8 % under Palmer's published 52.988 fF, within its 1 %
band. A floating strip 10 µm from a wire moves the wire's capacitance by
7e-10 of it, the strip held at zero by 1.1e-7.

For a complete solve, the held ports see the Schur complement
`C_gg − C_gf C_ff⁻¹ C_fg` of the all-held matrix. The homogeneous and
stratified tests check each entry within 1e-10 of the largest all-held
diagonal and the residual charge on each floating conductor within 1e-12
of the largest reduced diagonal for a one-volt excitation. Over a
conductive substrate the same identity holds for the complex admittance
`Y`. The single-fill test checks each entry within 1e-10 of `|Y_ff|`
and reciprocity within 1e-12 of `sqrt(|Y_ii| |Y_jj|)`. It also checks
that the reduced capacitance is positive definite and the conductance
is positive semidefinite within the test's numerical tolerance.

A solve with fill succeeds only if, after the elimination, every panel
potential and the net charge of every floating conductor are within
`potential_tolerance` (the charge as a fraction of that on the excited
panels); otherwise it reports that it did not converge.

When every window contains the whole mesh, the windowed test checks
agreement with the reduced dense matrix within 1e-9, relative to the
geometric mean of the corresponding dense diagonal entries. A truncated
window imposes zero net charge only on the panels of each floating
conductor inside it. Fill beyond the halo contributes no coupling or
screening in that window, so the assembled matrix can differ from the
global Schur complement. On the 240-panel fill pattern with 2.5 µm
sections, the test bounds the error against dense by 3e-2, 1e-2 and
3e-3 at halos of 1.5, 2.5 and 5 µm.

The same fill pattern in sections that cut its squares, and the layout
with fill through `pex::pipeline`, are solved on zero, two and eight
threads as on one, in one dielectric and in the slabs of the stackup: the
matrix, the asymmetry, the dropped pairs, the squares cut, the network
the charges build and the SPEF, SPICE and JSON files are the same bits.
Where four windows fail under a tolerance none can meet, the plate's
window a hundred times the work of the three squares', every thread count
returns the error of the first section in order, as one thread does.

The network of a layout with fill sums to the reduced matrix in both
dense and windowed extraction. The SPEF, SPICE and JSON files contain no
node for the fill. The GDS fixture `pex/tests/fixtures/fill.gds` checks
floating fill drawn on its own datatype. For a layout without floating
shapes, `pex/tests/fixtures/golden/` holds the three files from each
solver for byte-for-byte comparison.

`cargo test --test bias -- --nocapture` checks the etch bias. A shape
biased on its layer meshes and solves as the same shape drawn at its final
size, panel for panel and bit for bit, and a bar with full-width contacts
etched either way reads `R_sq (L + 2b) / (W + 2b)` within 1e-9. Every
refusal has a test: a corner sharper than 30 degrees, a bias that is not
a whole number of database units, a hole closed or let through, a shape
split or removed, and two conductors the bias brings together. A strip at
45 degrees and one of slope 4 / 3, biased, extract as the same strips
written out at their etched size, and a 45 degree wire read from a GDSII
stream on a biased layer gives the SPEF of the wire drawn at its etched
size. A check that fails if the
bias were ignored, and one that fails if its sign were reversed, run on
each path. The unit tests of `pex::bias` compare axis-aligned shapes with
an independent cell-by-cell reference and measure the returned edges of
sloped shapes against their ideal etched lines.
The definition of the quantity, with its sources, is in the documentation
of [`pex::bias`](pex/src/bias.rs), and the rule for terminals in that of
[`pex::resistance`](pex/src/resistance.rs).

`cargo test --test spef` checks the SPEF writer `pex::spef`. A reader
that follows the module's documentation rebuilds the network from the file:
every resistance and capacitance is within `1e-12` relative, no element is
lost or doubled, and each `*D_NET` total is the sum of the records of its
block, a coupling capacitance in the block of each of its nets. A network
reduced by `pex::reduce` is written, every refusal has a test, and two runs
give the same bytes. With `openroad` on `PATH`, OpenSTA reads the file
through `read_spef` as an external program without a warning, and the wire
capacitance it reports for each net of a five-buffer design matches the
total of the net's block within `1e-6` relative: its figure differs from
the written one at the seventh digit. The test skips where the program is
absent; the capture of the run at OpenROAD `26Q3-1510-g6cb3f2b704` is
committed in `pex/tests/fixtures/opensta-spef.txt`.

`cargo test --test pipeline` checks the layout pipeline `pex::pipeline` and
the `pex` command. A hand-written model of two nets across two layers joined
by a cut, with a port and an instance pin on each net, is extracted into
SPEF, SPICE and the JSON summary: the network passes
`pex::verify` before and after a reduction, the direct-current conductance
among the pins, a Schur complement of the network solved by the test's own
code, is the same before and after and is the resistance the summary
reports; a net with one pin is in all three files as a distributed
network from its pin, with its capacitance to ground and its coupling to
the other nets (which is then no longer in those nets' capacitance to
ground), and for a layout with one, on the dense and the windowed path,
each net's ground and couplings are those of the solved matrix within
`1e-9` of its largest diagonal entry; a net with no pin is a warning by
name and in no file; a mesh above the dense panel limit takes the windowed path, whose
summary names the path, the controls, the windows, the dropped couplings
and the asymmetry, and a window itself above the limit is `WindowTooLarge`
and the command exits non-zero having written no file; `--threads` writes
the same three files as one thread and refuses a count that is not a whole
number of one or more; a bus of twenty
lines of 10 µm by 0.5 µm at a pitch of 1 µm, thin sheets in cells of
0.5 µm over a ground plane, extracted both ways with a halo of 1.5 µm in
sections of 2.5 µm (`cargo test --test pipeline
the_windowed_path_below -- --nocapture`), differs from the dense path by
at most 3.2e-3 on a net's total capacitance and 9.6e-3 on a coupling over
the geometric mean of the two totals, within its tolerances of 1e-2 and
2e-2, and gives the same windowed bytes under reordered input; under an
etch bias the resistance and the capacitance are those of the layout drawn
at its etched size, and differ from the unbiased and the oppositely biased
ones; and the bytes of the three files are the same across runs and input
orders. Three runs are gated, since a dense solve near the limit and a
windowed solve of 24,576 panels take minutes unoptimized:
`cargo test --release -p pex --test pipeline -- --ignored --nocapture`
extracts a bus of 8000 panels, just below the limit, both ways with a
finite halo and holds each total and coupling to the same tolerances,
a bus of 24,576 panels, every line a net, through the windowed path, its
capacitances non-negative, each coupling alike on both nets and each net's
ground and couplings its entry of the windowed matrix diagonal within
`1e-9` of the largest, and the same bus at 1, 2, 4 and 8 threads, the
windowed solve alone and the whole extraction timed apart, the solve and
the three files those of one thread; the tests print their times, and
`/usr/bin/time -v` around them gives the peak memory of each path. With ngspice on `PATH` the
written subcircuit is run: the port currents at 1 Hz are the columns of
that direct-current matrix within `1e-9`, and with every port at one volt
the current is that of the total capacitance to ground. With `openroad` on
`PATH`, OpenSTA reads the written SPEF file through `read_spef` and the wire
capacitance it reports for each net is the total of the net's block within
`1e-6` relative; the capture of the run is committed in
`pex/tests/fixtures/opensta-pipeline-spef.txt`.

`scripts/oasis-fixture.sh pex/tests/fixtures/wires.gds pex/tests/fixtures/wires.oas`
reproduces the OASIS fixture with KLayout 0.30.12. `cargo test --test gds
oasis_conversion` compares both cells' resolved nets, warnings, and the
bytes of all three extraction outputs across the two formats. `cargo test
--test oasis` checks individual record encodings and malformed streams.

`cargo test --test gds` checks the GDSII reader `pex::gds`. The committed
fixture `pex/tests/fixtures/wires.gds`, written by
`scripts/gds-fixture.py` and held to it byte for byte by a writer of the
test, draws two wires that cross on two layers, placed with a turn, a
box joined through an array of cuts to a run placed by reflection, and
the texts that name the nets; the pins of the instances at the other
ends of the wires are in its layer map. The stream reads to the model
drawn by hand, net for net, and the pipeline gives the same SPEF, SPICE
and JSON bytes from the stream as from that model, across reads. Its
`CROSSING` cell is the crossing case of the geode-fem reference: read
from the stream and taken through the pipeline, every entry of its
capacitance matrix agrees with the reference within the sum of the
reference's error and the panel error of a series, and the comparison
refuses the layers' heights exchanged. With ngspice on `PATH` the
subcircuit written from the stream is run: the port currents at 1 Hz are
the direct-current matrix and, every port at one volt, the current is
the total capacitance to ground. Every fault has a test with its
message: a stream truncated at each of its bytes, a record of a bad
length, type or data type, out of place in the grammar, a cell that is
unknown, duplicated, cyclic or ambiguous as the top, a transform, a
path, an array or a cut the database grid cannot hold, a layer map that
names no via or repeats a pair; and what is left out is listed by layer
and datatype, with the nodes and the texts over no metal. The command
is checked on the fixture with its maps in JSON and in TOML.

CI runs every check against ngspice: the three above, that of
`pex/tests/reduce.rs`, `cargo test --test reduce -- ngspice --nocapture`,
which compares the AC port currents of a ladder and of its reduction with
the nodal solves of that file, and that of `pex/tests/pipeline.rs`. Each of
its runners installs ngspice from the Ubuntu package and prints its version. A test that needs ngspice and cannot
start it prints that it is skipped and passes, which prints `ok` as a test
that ran does. So CI runs the tests with `PEX_REQUIRE_NGSPICE=1`, which makes
a missing ngspice a failure that names the variable, and then runs the
ngspice tests again with their output shown, where the log says what each of
them measured. Without the variable, a developer who has no ngspice still
gets the skip. The OpenSTA checks, of `pex/tests/spef.rs` and
`pex/tests/pipeline.rs`, are the one check against a simulator that CI does
not run: no runner installs `openroad`, so they still run only where
`openroad` is installed, and the committed captures stand in elsewhere.

## Licence

MIT. See [`LICENSE`](LICENSE) and [`CONTRIBUTING.md`](CONTRIBUTING.md).
