# Roadmap

`pex` is a from-scratch, MIT-licensed Rust engine for layout parasitic
resistance and capacitance (RC) extraction. Its goal, stated in the
[README](README.md), is to turn physical IC polygons and dielectric stackups
into coupled SPICE and IEEE 1481 SPEF netlists. Every extraction kernel is to
be validated against closed-form benchmarks and field-solver references, and
every solver and reducer must hold reciprocity, passivity, non-negative
branch values and DC conservation in its tests ([`CLAUDE.md`](CLAUDE.md)).
Resistance and capacitance extraction, the TICER reduction, the SPICE
writers and the SPEF writer exist today, and `pex::rc` joins a resistance mesh
per net with the panel charges of one capacitance solve into a distributed RC
network, for nets on one layer or across layers through vias. `pex::layout`
resolves a layout model into nets and `pex::pipeline` takes it, with a
stackup, to a reduced network, SPEF, SPICE and a JSON summary through the
`pex` command; the work now is layout ingestion, the file readers that feed
the model.

Status as of 2026-12-27, `main` @ `b39b1dd` with #137. This file orders the
work. It is not the evidence of record: the plan and its status are in
[README §The plan](README.md#the-plan), the reproducing commands in
[README §Correctness](README.md#correctness), the rules in
[`CLAUDE.md`](CLAUDE.md) and [`CONTRIBUTING.md`](CONTRIBUTING.md), and the
acceptance criteria in the issues linked below. `WORK_PLAN.md` is a generated
snapshot of the tracker, not direction.

## Where it stands

The numbers below are the six items of [README §The plan](README.md#the-plan).

| Plan item | State on `main` | Evidence |
|---|---|---|
| 1. Analytic benchmark harness | Implemented | `pex::benchmarks`, `pex::verify`, [`pex/benchmarks/analytic-rc.json`](pex/benchmarks/analytic-rc.json), #2 |
| 2. Stackup and geometry model | Partial: TOML and JSON stackups load and validate, and the shared dielectric structure file (JSON, format version 1) is read into a stackup together with a process table of conductors and vias. GDS/OASIS polygon and connectivity ingestion is not started | `pex::stackup`, #4, #142 |
| 3. Resistance network extractor | Partial per the README: polygons with slots and edges of any slope, and multilayer extraction through via cuts; held to `geode-fem` conduction references on an L bend, a slotted plate, a taper, an oblique jog, one via and a 2 by 3 via array | `pex::resistance`, #5, #6, #30, #7, #156, #167 |
| 4. 2.5D and 3D capacitance extractor | Partial per the README: the Maxwell matrix in a homogeneous or stratified lossless dielectric, and the complex shunt admittance over conductive slabs, from surface panels. Windowed extraction of the lossless matrix takes a mesh past the dense limit; a conductor marked floating, dummy fill, is eliminated with no net charge in every solve; 3D is not started | [`pex/src/capacitance.rs`](pex/src/capacitance.rs), #40, #50, #41, #42, #43 |
| 5. RC network reduction (TICER) | Implemented: `pex::reduce` on an explicit network, and `pex::rc`, which joins one resistance mesh per net, on one layer or across layers through vias, with the panel charges of one capacitance solve, dense or windowed above the dense panel limit, into the network to reduce | `pex::reduce`, `pex::rc`, #59, #70, #86, #119 |
| 6. SPICE `.subckt` and SPEF writers | SPICE `.subckt` for resistor, capacitor, narrowband RC and reduced RC networks, with the JSON report of a resistance extraction; IEEE 1481 SPEF for a reduced network, from the nets the caller names; and `pex::pipeline` from a layout model to both files and a JSON summary, its capacitance dense below the panel limit and windowed above it, run by the `pex` command | `pex::spice`, `pex::spef`, `pex::pipeline`, #36, #52, #44, #69, #117, #141 |

Also in place: the licence gate in CI (cargo-deny, copyleft-notice scan and
the spec-route path check), #1.

Not yet on `main`, although the README names them:

- GDS/OASIS and DEF/LEF ingestion (plan item 2, #118 and #120) is not
  started. The `pex` command reads the layout model in its JSON form until
  the readers land.
- Validation against field solutions beyond the cases below
  ([README §Correctness](README.md#correctness)). The only external
  programs the tests call today are ngspice, for the written subcircuits,
  and OpenSTA, for the written SPEF file. One layout on a SKY130 stackup is
  held to a committed run beside Magic (#175, `pex/tests/magic.rs`), with
  thin sheets in the slabs; on two couplings cut down to 1 µm, Magic is
  60 to 62 % under a thick-wall `pex` reference, unexplained. The field
  solutions of
  `geode-fem` for thick wires, a pair over a ground plane in one and in
  two dielectrics and a pair crossing on two layers, are a committed
  reference the capacitance solve is held to (#91,
  `pex/tests/fixtures/geode-fem.json`); they were solved outside the test
  suite and are agreed with to 1.3 to 2.4 % on the self entries, as far
  as the reference's mesh error of about 4 % allows. The same fixture
  holds a met1 pair, a met1/met2 crossing and a met1 wire between neighbours
  on the planar sky130A stack (#155, #162). The stratified solve agrees
  on every entry within the sum of its panel, mesh and box errors
  (`cargo test --test geode_fem sky130 -- --nocapture`). Thin sheets are
  covered by closed forms and published strip values. The direct-current
  solutions of `geode-fem` for an L bend, a slotted plate, a taper, an
  oblique jog, one via and a 2 by 3 via array (with its cut currents) are a
  committed reference the resistance solve is held to (#156, #167, `pex/tests/fixtures/geode-conduction.json`): -0.53 to
  +0.76 % from the reference, within the sum of the two refinement errors. The
  `geode eqs` solutions for thick wires over conductive silicon, one trace
  and a pair with the backside grounded and open, are a committed reference
  the complex admittance is held to (#186,
  `cargo test --test geode_admittance`,
  `pex/tests/fixtures/geode-admittance.json`): every entry of `G` and `C_eff`
  is within the panel, mesh and box errors, `G` from -4.4 to +8.2 % and
  `C_eff` from -2.4 to +4.4 % of the reference.
- [`docs/specs/`](docs/specs/README.md) holds no specification yet, and
  `docs/sources.md`, which [`CONTRIBUTING.md`](CONTRIBUTING.md) names, does
  not exist. Nothing has needed the spec route so far.

## Now

- **A thick conductor beside another net (resolved in #92).** `pex::rc`
  sums the panel shares at each resistance node, separately for ground
  and for each other net. Wires of finite thickness can couple even with
  negative shares on individual panels. A sum still negative beyond
  roundoff gives `NegativeShare` at that node. This can happen when cells
  are finer than panels. See [the mesh cases](pex/src/rc.rs) and
  `cargo test --test rc thick_wires`.

## Next

Open curated issues, each independent of the others:

1. **#68 Apply the stackup's etch bias to conductor outlines** (plan
   item 2).
2. **#71 Grade capacitance panels towards conductor edges** (plan item 4).

GDS/OASIS polygon and connectivity ingestion (plan item 2) is still to be
filed. See [Later](#later).

## Later

Named in [README §The plan](README.md#the-plan). The README numbers them
but does not otherwise rank them against each other. After #117 the path
from the layout model to the netlist is complete in `pex::pipeline`, and
after #141 it takes the windowed solve above the dense panel limit; what
is left is ingestion, the readers of #118 and #120 that build the model
from a file.

- **GDS/OASIS polygon and connectivity ingestion** (plan item 2), the missing
  half of end-to-end layout extraction. The README places `pex` between
  `klayout-tools` layout geometry and `capsaicin` / `chronos` simulation and
  timing, and [`CLAUDE.md`](CLAUDE.md) says to consume sibling functionality
  rather than duplicate it.
- **3D capacitance** (plan item 4, beyond what #39 scopes). Floating
  fill is extracted (#147): fill generation is not.
- **Field-calibrated validation**: further comparisons with `geode-fem`
  electrostatic solves (finer reference meshes than those of #91 and #186),
  further Magic / ngspice reference runs, plus passivity, conservation,
  reciprocity and mesh-refinement convergence for every kernel
  ([README §Correctness](README.md#correctness)).
- **Remaining resistance work.** Plan item 3 is still marked partially
  implemented; the README's kernel list includes via arrays, and no open
  issue says what remains.

## Blocked and waiting

- Nothing is blocked.

## Not planned

Ruled out by [`CLAUDE.md`](CLAUDE.md) and [`CONTRIBUTING.md`](CONTRIBUTING.md):

- Copying or translating code, pattern tables or test files from another
  extractor (OpenRCX, FasterCap, Magic, commercial decks).
- Reading copyleft tool source outside the spec route. FasterCap, FastCap2
  and any other copyleft extractor are external black-box oracles only; #39 further
  rules out reading FastCap, ASITIC or any binary-derived reconstruction.
- Dependencies outside the permissive licence list that `deny.toml` enforces.
- Accuracy or runtime claims without geometry, stackup, solver settings,
  reference oracle and reproducing command.
- Duplicating functionality that a sibling (`klayout-tools`, `geode-fem`,
  `fasterhenry`, `capsaicin`, `chronos`) already provides.
- Any material from private repositories in code, docs, issues or commits.

## Open direction questions

1. With the TICER reduction (plan item 5, #59), the SPEF writer (plan
   item 6, #69), nets across layers (#86) and the layout pipeline (#117)
   done, is GDS/OASIS ingestion (plan item 2, #118 and #120) next?
2. Plan item 4 says "2.5D and 3D", and #39 scopes only the 2.5D
   stratified-medium solver. Is a 3D capacitance solver in scope for `pex`
   itself, or is 3D limited to validating against `geode-fem` references?
3. Should GDS/OASIS polygon and connectivity ingestion be implemented in this
   repository, or consumed from `klayout-tools` under the siblings-first rule?
4. What remains before plan item 3 (resistance network extractor) counts as
   implemented rather than partially implemented?
5. Is there a target process or reference design that defines "end-to-end
   layout extraction" as done? #39 names Sky130, GF180MCU and IHP SG13G2 as
   context only.
