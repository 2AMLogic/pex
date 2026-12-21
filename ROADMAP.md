# Roadmap

`pex` is a from-scratch, MIT-licensed Rust engine for layout parasitic
resistance and capacitance (RC) extraction. Its goal, stated in the
[README](README.md), is to turn physical IC polygons and dielectric stackups
into coupled SPICE and IEEE 1481 SPEF netlists. Every extraction kernel is to
be validated against closed-form benchmarks and field-solver references, and
every solver and reducer must hold reciprocity, passivity, non-negative
branch values and DC conservation in its tests ([`CLAUDE.md`](CLAUDE.md)).
Resistance extraction and its SPICE writer exist today; the work now is the
capacitance extractor, after which reduction, the SPEF writer and layout
ingestion complete the path from layout to netlist.

Status as of 2026-12-21, `main` @ `49cc3b4`. This file orders the work. It is
not the evidence of record: the plan and its status are in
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
| 2. Stackup and geometry model | Partial: TOML and JSON stackups load and validate. GDS/OASIS polygon and connectivity ingestion is not started | `pex::stackup`, #4 |
| 3. Resistance network extractor | Partial per the README: polygons with slots and edges of any slope, and multilayer extraction through via cuts | `pex::resistance`, #5, #6, #30, #7 |
| 4. 2.5D and 3D capacitance extractor | Geometry only: conductors are meshed into surface panels. No field is solved yet | [`pex/src/capacitance.rs`](pex/src/capacitance.rs), #40, #50 |
| 5. RC network reduction (TICER) | Not started; no issue | README only |
| 6. SPICE `.subckt` and SPEF writers | SPICE `.subckt` and JSON report implemented for single-layer and multilayer resistance networks. No capacitor cards, no SPEF | `pex::spice`, #36, #52 |

Also in place: the licence gate in CI (cargo-deny, copyleft-notice scan and
the spec-route path check), #1.

Not yet on `main`, although the README names them:

- End-to-end layout extraction, capacitance extraction and the SPEF writer
  are "still planned" ([README](README.md), current status).
- Validation against 3D field-solver references and Magic reference runs
  ([README §Correctness](README.md#correctness)). The only external simulator
  the tests call today is ngspice, for the written subcircuits.
- [`docs/specs/`](docs/specs/README.md) holds no specification yet, and
  `docs/sources.md`, which [`CONTRIBUTING.md`](CONTRIBUTING.md) names, does
  not exist. Nothing has needed the spec route so far.

## Now

- **#41 Solve homogeneous Maxwell capacitance from conductor surface
  panels.** The first field solve of plan item 4 and the root of the #39
  chain; labelled important, and every other open capacitance issue waits on
  it. Its dependencies (#40, #2) are closed. Four Builder passes on
  2026-12-21 ended without a pull request (recorded on the issue), so the
  issue may need a smaller first increment.

## Next

The rest of the #39 chain, in the order the issues fix. Each is blocked only
by the one before it.

1. **#42 Lossless stratified-medium Green function for planar capacitance**
   (after #41).
2. **#43 Complex substrate admittance from conductive dielectric slabs**,
   which also adds optional conductivity to the stackup schema (after #42).
3. **#44 Capacitance and narrowband RC SPICE subcircuits from extracted
   admittance** (after #43).
4. **#39** closes when its children do: the 2.5D stratified-dielectric and
   lossy-substrate capacitance and conductance extractor, with its
   closed-form, lossy-silicon relaxation and ngspice acceptance checks.

## Later

Named in [README §The plan](README.md#the-plan) and not yet filed as issues.
The README numbers them but does not otherwise rank them against each other.

- **GDS/OASIS polygon and connectivity ingestion** (plan item 2), the missing
  half of end-to-end layout extraction. The README places `pex` between
  `klayout-tools` layout geometry and `capsaicin` / `chronos` simulation and
  timing, and [`CLAUDE.md`](CLAUDE.md) says to consume sibling functionality
  rather than duplicate it.
- **Windowed coupling and ground capacitance with shield and fill awareness,
  and 3D capacitance** (plan item 4, beyond what #39 scopes).
- **RC network reduction (TICER)** with a configurable time-constant
  threshold, preserving DC conductance and total node and coupling charge
  (plan item 5).
- **Field-calibrated validation**: comparisons with `geode-fem` electrostatic
  solves and Magic / ngspice reference runs, plus passivity, conservation,
  reciprocity and mesh-refinement convergence for every kernel
  ([README §Correctness](README.md#correctness)).
- **Remaining resistance work.** Plan item 3 is still marked partially
  implemented; the README's kernel list includes via arrays, and no open
  issue says what remains.

## Blocked and waiting

- #42 waits on #41; #43 on #42; #44 on #43; #39 on all of its children.
- **IEEE 1481 SPEF writer** (plan item 6) waits for the capacitance extractor
  ([README §The plan](README.md#the-plan)). No issue yet.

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

1. After the #39 chain, which comes first: GDS/OASIS ingestion (plan item 2),
   TICER reduction (plan item 5) or the SPEF writer (plan item 6)? The README
   numbers them but gives no priority.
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
