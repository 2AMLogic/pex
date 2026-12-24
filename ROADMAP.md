# Roadmap

`pex` is a from-scratch, MIT-licensed Rust engine for layout parasitic
resistance and capacitance (RC) extraction. Its goal, stated in the
[README](README.md), is to turn physical IC polygons and dielectric stackups
into coupled SPICE and IEEE 1481 SPEF netlists. Every extraction kernel is to
be validated against closed-form benchmarks and field-solver references, and
every solver and reducer must hold reciprocity, passivity, non-negative
branch values and DC conservation in its tests ([`CLAUDE.md`](CLAUDE.md)).
Resistance and capacitance extraction, the TICER reduction and the SPICE
writers exist today, and `pex::rc` joins a resistance mesh per net with the
panel charges of one capacitance solve into a distributed RC network; the
work now is the SPEF writer, nets across layers and layout ingestion, which
complete the path from layout to netlist.

Status as of 2026-12-24, `main` @ `ee14a36` with #70. This file orders the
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
| 2. Stackup and geometry model | Partial: TOML and JSON stackups load and validate. GDS/OASIS polygon and connectivity ingestion is not started | `pex::stackup`, #4 |
| 3. Resistance network extractor | Partial per the README: polygons with slots and edges of any slope, and multilayer extraction through via cuts | `pex::resistance`, #5, #6, #30, #7 |
| 4. 2.5D and 3D capacitance extractor | Partial per the README: the Maxwell matrix in a homogeneous or stratified lossless dielectric, and the complex shunt admittance over conductive slabs, from surface panels. Windowed coupling with shield and fill awareness, and 3D, are not started | [`pex/src/capacitance.rs`](pex/src/capacitance.rs), #40, #50, #41, #42, #43 |
| 5. RC network reduction (TICER) | Implemented: `pex::reduce` on an explicit network, and `pex::rc`, which joins one single-layer resistance mesh per net with the panel charges of one capacitance solve into the network to reduce. Nets across layers are not started | `pex::reduce`, `pex::rc`, #59, #70 |
| 6. SPICE `.subckt` and SPEF writers | Partial per the README: SPICE `.subckt` and JSON report for single-layer and multilayer resistance networks, a Maxwell matrix as capacitors and an admittance as a narrowband RC network. No SPEF | `pex::spice`, #36, #52, #44 |

Also in place: the licence gate in CI (cargo-deny, copyleft-notice scan and
the spec-route path check), #1.

Not yet on `main`, although the README names them:

- End-to-end layout extraction and the SPEF writer are "still planned"
  ([README](README.md), current status).
- Validation against 3D field-solver references and Magic reference runs
  ([README §Correctness](README.md#correctness)). The only external simulator
  the tests call today is ngspice, for the written subcircuits.
- [`docs/specs/`](docs/specs/README.md) holds no specification yet, and
  `docs/sources.md`, which [`CONTRIBUTING.md`](CONTRIBUTING.md) names, does
  not exist. Nothing has needed the spec route so far.

## Now

- **Nets across several layers with vias**, the follow-up of #70, which
  scopes one layer. `pex::rc` takes one sheet per net. A net that crosses
  layers needs the mesh of `extract_multilayer`, whose cells would retain
  their outlines and their layer as the single-layer mesh does since #70,
  and its panels located on each layer. No issue yet.
- **A thick conductor beside another net.** #70 refuses a wire of finite
  thickness next to another net: the wall panels on its far side carry a
  positive charge when the other net is at one volt, a negative share at
  the panel, at every mesh the tests tried. The multi-net checks draw thin
  sheets. See [open question 6](#open-direction-questions).

## Next

Nothing waits on a closed issue; these wait on an issue each.

1. **IEEE 1481 SPEF writer** (plan item 6). The capacitance extractor it
   waited for is on `main`, and the writer takes the `reduce::Network` that
   `pex::rc` builds as the SPICE writer does.
2. **GDS/OASIS polygon and connectivity ingestion** (plan item 2), the
   missing half of end-to-end layout extraction; see [Later](#later).
3. The follow-ups of #70 in [Now](#now).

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
- **Field-calibrated validation**: comparisons with `geode-fem` electrostatic
  solves and Magic / ngspice reference runs, plus passivity, conservation,
  reciprocity and mesh-refinement convergence for every kernel
  ([README §Correctness](README.md#correctness)).
- **Remaining resistance work.** Plan item 3 is still marked partially
  implemented; the README's kernel list includes via arrays, and no open
  issue says what remains.

## Blocked and waiting

- Nothing. The #39 chain closed with #41 to #44, and the SPEF writer, which
  waited for the capacitance extractor, has no issue yet.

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

1. With the #39 chain and the reduction on `main`, which comes first: the
   SPEF writer (plan item 6), GDS/OASIS ingestion (plan item 2) or nets
   across layers (the follow-up of #70)? The README numbers the first two
   but gives no priority.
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
6. A conductor of finite thickness beside another net has panels on its far
   side with a positive induced charge, which #70 refuses as a negative
   share. Should such a panel be lumped into its node before the share is
   checked, or should the far side be modelled another way?
