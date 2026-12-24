# Roadmap

`pex` is a from-scratch, MIT-licensed Rust engine for layout parasitic
resistance and capacitance (RC) extraction. Its goal, stated in the
[README](README.md), is to turn physical IC polygons and dielectric stackups
into coupled SPICE and IEEE 1481 SPEF netlists. Every extraction kernel is to
be validated against closed-form benchmarks and field-solver references, and
every solver and reducer must hold reciprocity, passivity, non-negative
branch values and DC conservation in its tests ([`CLAUDE.md`](CLAUDE.md)).
Resistance and capacitance extraction, the TICER reduction, the SPICE
writers and the SPEF writer exist today; the work now is joining the
resistance and capacitance solutions into one RC network, after which
layout ingestion completes the path from layout to netlist.

Status as of 2026-12-24, `main` @ `ee14a36`. This file orders the work. It is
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
| 4. 2.5D and 3D capacitance extractor | Partial per the README: Maxwell capacitance from surface panels in a homogeneous medium and in planar dielectric stacks, and the complex admittance over conductive slabs. Windowed coupling with shield and fill awareness, and 3D, are not started | [`pex/src/capacitance.rs`](pex/src/capacitance.rs), #39, #41, #42, #43, #44 |
| 5. RC network reduction (TICER) | Implemented: `Network::reduce` eliminates the nodes below a time-constant threshold | `pex::reduce`, #59 |
| 6. SPICE `.subckt` and SPEF writers | SPICE `.subckt` for resistor, capacitor and narrowband RC networks, with the JSON report of a resistance extraction; IEEE 1481 SPEF for a reduced network, from the nets the caller names | `pex::spice`, `pex::spef`, #36, #52, #44, #69 |

Also in place: the licence gate in CI (cargo-deny, copyleft-notice scan and
the spec-route path check), #1.

Not yet on `main`, although the README names them:

- End-to-end layout extraction is "still planned"
  ([README](README.md), current status): nothing builds a network and the
  nets it is written for from a layout, and GDS/OASIS ingestion is not
  filed.
- Validation against 3D field-solver references and Magic reference runs
  ([README §Correctness](README.md#correctness)). The only external
  programs the tests call today are ngspice, for the written subcircuits,
  and OpenSTA, for the written SPEF file.
- [`docs/specs/`](docs/specs/README.md) holds no specification yet, and
  `docs/sources.md`, which [`CONTRIBUTING.md`](CONTRIBUTING.md) names, does
  not exist. Nothing has needed the spec route so far.

## Now

- **#70 Build a distributed RC network from the resistance and capacitance
  solutions.** The step between the two extractors and the two writers,
  which all exist: `pex::reduce` and `pex::spef` take a network that
  nothing extracts yet.

## Next

The other open curated issues, each independent of the others:

1. **#68 Apply the stackup's etch bias to conductor outlines** (plan
   item 2).
2. **#71 Grade capacitance panels towards conductor edges** (plan item 4).

## Later

Named in [README §The plan](README.md#the-plan) and not yet filed as issues.
The README numbers them but does not otherwise rank them against each other.
After #70, GDS/OASIS ingestion is the half of the path that is left: #70 and
the SPEF writer take a network and a description of its nets, and nothing
builds either from a layout.

- **GDS/OASIS polygon and connectivity ingestion** (plan item 2), the missing
  half of end-to-end layout extraction. The README places `pex` between
  `klayout-tools` layout geometry and `capsaicin` / `chronos` simulation and
  timing, and [`CLAUDE.md`](CLAUDE.md) says to consume sibling functionality
  rather than duplicate it.
- **Windowed coupling and ground capacitance with shield and fill awareness,
  and 3D capacitance** (plan item 4, beyond what #39 scopes).
- **Field-calibrated validation**: comparisons with `geode-fem` electrostatic
  solves and Magic / ngspice reference runs, plus passivity, conservation,
  reciprocity and mesh-refinement convergence for every kernel
  ([README §Correctness](README.md#correctness)).
- **Remaining resistance work.** Plan item 3 is still marked partially
  implemented; the README's kernel list includes via arrays, and no open
  issue says what remains.

## Blocked and waiting

- Nothing is blocked. The SPEF writer (plan item 6, #69) waited for the
  capacitance extractor and landed after it; it does not block #70, and
  #70 does not block it.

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

1. Settled by the tracker for two of the three: TICER reduction (plan
   item 5, #59) and the SPEF writer (plan item 6, #69) came before
   GDS/OASIS ingestion (plan item 2), which is still not filed.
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
