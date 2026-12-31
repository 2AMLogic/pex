# Roadmap

`pex` is a from-scratch, MIT-licensed Rust engine for layout parasitic
resistance and capacitance (RC) extraction. Its goal, stated in the
[README](README.md), is to turn physical IC polygons and dielectric stackups
into coupled SPICE and IEEE 1481 SPEF netlists. Every extraction kernel is to
be validated against closed-form benchmarks and field-solver references, and
every solver and reducer must hold reciprocity, passivity, non-negative
branch values and DC conservation in its tests ([`CLAUDE.md`](CLAUDE.md)).
The `pex` command reads JSON layouts, GDSII and OASIS. Given a stackup,
it resolves nets and via connections, extracts and reduces the RC network,
and writes SPEF, SPICE and a JSON summary. Routed DEF with LEF is the
remaining layout input in the plan (#120).

Status as of 2026-12-31, checked against `origin/main` at `306b3cb`.
This file orders the work. The plan and its status are in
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
| 2. Stackup and geometry model | Partially implemented. Validated TOML and JSON stackups describe planar dielectrics, conductor thickness, sheet resistance, etch bias, via cuts and resistance temperature coefficients. A shared v1 structure file can supply dielectrics alongside a process table of conductors and vias. The GDSII and OASIS readers use a shared layer map. DEF/LEF remains open. | `pex::stackup`, [`pex::gds`](pex/src/gds.rs), [`pex::oasis`](pex/src/oasis.rs), #142, #118, #148, #120 |
| 3. Resistance network extractor | Partial per the README: polygons with slots and edges of any slope, and multilayer extraction through via cuts; held to `geode-fem` conduction references on an L bend, a slotted plate, a taper, an oblique jog, one via and a 2 by 3 via array | `pex::resistance`, #5, #6, #30, #7, #156, #167 |
| 4. 2.5D and 3D capacitance extractor | Partially implemented. Surface panels give the Maxwell matrix in a homogeneous or stratified lossless dielectric, or complex shunt admittance for slabs with conductivity or dielectric loss. Both solves can run window by window above their dense panel limits and impose zero net charge on floating fill. The scope of 3D remains open. | [`pex::capacitance`](pex/src/capacitance.rs), #147, PRs #204 and #209 |
| 5. RC network reduction (TICER) | Implemented: `pex::reduce` on an explicit network, and `pex::rc`, which joins one resistance mesh per net, on one layer or across layers through vias, with the panel charges of one capacitance solve, dense or windowed above the dense panel limit, into the network to reduce | `pex::reduce`, `pex::rc`, #59, #70, #86, #119 |
| 6. SPICE `.subckt` and SPEF writers | Implemented. SPICE represents resistor, capacitor, narrowband RC and reduced RC networks. The electrostatic pipeline writes the reduced network as SPEF and SPICE with a JSON summary. At a positive `--frequency` with `--stratified`, SPICE and JSON also carry substrate conductances, which SPEF cannot represent. | `pex::spice`, `pex::spef`, `pex::pipeline`, #69, #117, PR #198 |

Also in place: the licence gate in CI (cargo-deny, copyleft-notice scan and
the spec-route path check), #1.

Validation on `main` is described in [README §Correctness](README.md#correctness).

- The writer tests use ngspice for subcircuits and OpenSTA through
  OpenROAD for SPEF when the tools are installed. One GDSII layout on a
  SKY130 stackup is held to a committed run beside Magic (#175,
  `cargo test --test magic`), with thin sheets in the slabs. On two
  couplings cut down to 1 µm, Magic is 60 to 62 % under a thick-wall
  `pex` reference, unexplained.
- The `geode-fem` capacitance reference covers a thick-wire pair over a
  ground plane in one and in two dielectrics, and a pair crossing on two
  layers (#91, `pex/tests/fixtures/geode-fem.json`). The self entries
  from `pex` are 1.3 to 2.4 % below those field solutions, within the
  reference's mesh error of about 4 %. The same fixture
  holds a met1 pair, a met1/met2 crossing and a met1 wire between neighbours
  on the planar sky130A stack (#155, #162). The stratified solve agrees
  on every entry within the sum of its panel, mesh and box errors
  (`cargo test --test geode_fem sky130 -- --nocapture`). Thin sheets are
  covered by closed forms and published strip values.
- The `geode-fem` direct-current reference covers an L bend, a slotted
  plate, a taper, an oblique jog, one via and a 2 by 3 via array with its
  cut currents (#156, #167, `pex/tests/fixtures/geode-conduction.json`).
  Resistances differ by -0.53 to +0.76 % from the reference, within the
  sum of the two refinement errors (`cargo test --test geode_conduction`).
- The `geode eqs` solutions for thick wires over conductive silicon, one trace
  and a pair with the backside grounded and open, are a committed reference
  the complex admittance is held to (#186,
  `cargo test --test geode_admittance`,
  `pex/tests/fixtures/geode-admittance.json`): every entry of `G` and `C_eff`
  is within the panel, mesh and box errors, `G` from -4.4 to +8.2 % and
  `C_eff` from -2.4 to +4.4 % of the reference.

[`docs/specs/`](docs/specs/README.md) holds no specification yet, and
`docs/sources.md`, which [`CONTRIBUTING.md`](CONTRIBUTING.md) names, does
not exist. Nothing has needed the spec route so far.

## Now

- **Stream geometry.** Both readers flatten a selected cell and use the same
  layer map to identify via layers and bind ports. Both accept oblique paths.
  GDSII also supports round ends (PR #195), and OASIS approximates circles
  on the database grid (PR #212).
- **Process and mesh controls.** Etch bias applies to conductor outlines
  (#68), including sloped edges (PR #205). Capacitance panels can be
  graded towards conductor edges (#71). The CLI can extract at a named
  process corner with `--corner` and `--corners` (PR #182). With
  `--refine` it reports how much each net's capacitances and resistances
  change between the two finest meshes (PR #203).
- **A thick conductor beside another net (resolved in #92).** `pex::rc`
  sums the panel shares at each resistance node, separately for ground
  and for each other net. Wires of finite thickness can couple even with
  negative shares on individual panels. A sum still negative beyond
  roundoff gives `NegativeShare` at that node. This can happen when cells
  are finer than panels. See [the mesh cases](pex/src/rc.rs) and
  `cargo test --test rc thick_wires`.

## Next

1. **Read routed DEF 5.8 with LEF 5.8** into the layout model, including
   wiring, vias and pins. See [issue #120](https://github.com/2AMLogic/pex/issues/120)
   and the review status [below](#blocked-and-waiting).
2. **Run the SPEF writer's OpenSTA checks in CI.** CI installs ngspice,
   but the OpenSTA checks skip when OpenROAD is absent. The CI change is
   in draft. See [issue #176](https://github.com/2AMLogic/pex/issues/176)
   and [PR #177](https://github.com/2AMLogic/pex/pull/177).

## Later

- **3D capacitance** (plan item 4). The current solver assumes planar
  dielectric stacks (#39). Question 2 below concerns the scope of a 3D solver.
- **Field-calibrated validation.** Further comparisons with `geode-fem`
  using finer reference meshes for electrostatics (#91) and admittance (#186),
  further Magic / ngspice reference runs, plus passivity, conservation,
  reciprocity and mesh-refinement convergence for every kernel
  ([README §Correctness](README.md#correctness)).
- **Remaining resistance work.** Plan item 3 is partially implemented.
  The via-array reference includes individual cut currents (#167). The
  completion criteria for the extractor are open below.

## Blocked and waiting

- The layout-ingestion parent [#115](https://github.com/2AMLogic/pex/issues/115)
  carries `loom:blocked` while it waits for DEF/LEF. Issue #120 carries
  `loom:building`, and its open [PR #208](https://github.com/2AMLogic/pex/pull/208)
  carries both `loom:changes-requested` and `loom:blocked`.
- The tracker also marks the merge-risk hold digest (#12) and the Repo
  Skills update (PR #151) with `loom:blocked`.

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

1. **Answered.** GDSII (#118) and OASIS (#148) now feed the layout-to-netlist
   pipeline. The remaining ingestion work is DEF/LEF (#120).
2. Plan item 4 says "2.5D and 3D", and #39 scopes only the 2.5D
   stratified-medium solver. Is a 3D capacitance solver in scope for `pex`
   itself, or is 3D limited to validating against `geode-fem` references?
3. **Answered for the readers.** Both readers live in `pex` (#118, #148).
   PR #140 documents GDSII file interchange with `klayout-tools`. What
   further geometry or connectivity, if any, should the projects share?
4. What remains before plan item 3 (resistance network extractor) counts as
   implemented rather than partially implemented?
5. Is there a target process or reference design that defines "end-to-end
   layout extraction" as done? #39 names Sky130, GF180MCU and IHP SG13G2 as
   context only.
