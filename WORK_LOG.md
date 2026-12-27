# Work Log

Chronological record of completed work in this repository, maintained by the Guide role.

## Archives

## Entries

### 2026-12-27

- **PR #138**: Add an end-to-end layout-model to SPEF/SPICE/JSON pipeline and CLI
- **PR #137**: refactor: build layout via cuts directly in each resolved net
- **Issue #117** (closed): Add an end-to-end layout-model to SPEF/SPICE/JSON pipeline and CLI
- **Issue #136** (closed): Build layout via cuts directly in each resolved net

### 2026-12-26

- **PR #135**: refactor(pex-wasm): echo resistance terminals from the request type
- **PR #134**: refactor: move merged polygons and shape indices together through layout resolution
- **PR #131**: refactor: share one exact Fraction between slabs, merge and landing
- **PR #129**: refactor: share one union-find and the name_of/twice_area helpers
- **Issue #133** (closed): Echo resistance terminals from the request type in pex-wasm instead of a mirrored output type
- **Issue #132** (closed): Move merged polygons and shape indices together through layout resolution
- **Issue #130** (closed): Share one exact Fraction type between capacitance slabs, layout merge and via landing
- **Issue #127** (closed): Share one union-find and the duplicated name_of/twice_area helpers across the geometry modules

- **PR #126**: refactor: share the wire fixtures and invariant tolerance between the rc test suites
- **PR #124**: refactor(rc): stream resistance links into the elements instead of buffering each net
- **PR #121**: feat(rc): build the network from a windowed capacitance solve
- **PR #123**: feat: merge drawn layout shapes into per-net conductors, vias and pins (pex::layout)
- **Issue #125** (closed): Share the wire fixtures and invariant tolerance between the dense and windowed rc test suites
- **Issue #122** (closed): Stream resistance links into RC elements instead of buffering each net
- **Issue #119** (closed): Build the pex::rc network from a windowed capacitance solve
- **Issue #116** (closed): Merge drawn layout shapes into per-net, per-layer conductors, vias and pins (pex::layout model)

### 2026-12-25

- **PR #114**: fix(rc): check capacitance shares after summing panels at each node
- **PR #113**: feat: apply the stackup's etch bias to conductor outlines
- **PR #112**: test: compare the capacitance solve with geode-fem for thick wires
- **PR #111**: feat: windowed capacitance extraction above the dense panel limit
- **PR #109**: Build pex-wasm's single-layer and multilayer field samples in one function
- **Issue #92** (closed): Extract an RC network for finite-thickness wires beside another net
- **Issue #68** (closed): Apply the stackup's etch bias to conductor outlines
- **Issue #91** (closed): Compare the capacitance solver with geode-fem field solutions for thick and crossing wires
- **Issue #87** (closed): Extract coupling capacitance in windows so that a layout can exceed the dense panel limit
- **Issue #93** (closed): Build pex-wasm's single-layer and multilayer field samples in one function

- **PR #108**: test: check the terminal-matrix invariants in one helper
- **Issue #106** (closed): Check the resistance tests' terminal-matrix invariants in one helper
- **PR #105**: feat(rc): extract distributed RC networks for nets that cross layers through vias
- **PR #104**: refactor(site): build the matrix panel tables with one function
- **PR #103**: test: parse ngspice raw files in one place
- **PR #101**: refactor: share the dense linear solver between the rc and reduce tests
- **Issue #86** (closed): Extract a distributed RC network for nets that cross layers through vias
- **Issue #100** (closed): Build the workbench's three matrix panel tables with one function
- **Issue #99** (closed): Parse ngspice raw files in one place for the four simulator test suites
- **Issue #95** (closed): Share the dense linear solver between the rc and reduce tests
- **PR #98**: refactor: share the port-current column check between the two ngspice resistance tests
- **PR #96**: docs: record pex's answers to the structure file v1 questions
- **PR #94**: ci: run the ngspice tests against an installed ngspice, and fail when it is missing
- **Issue #97** (closed): Share the port-current column check between the two ngspice resistance tests
- **Issue #89** (closed): Structure file v1: review the dielectric split, open bottom layer, conductivity, complex eps_r, material references and units for a stackup reader
- **Issue #90** (closed): Run the ngspice comparison tests in CI, and fail there when ngspice is missing

### 2026-12-24

- **PR #85**: refactor: keep one copy of each workbench preset request
- **Issue #83** (closed): Keep one copy of the workbench preset requests, shared by the site and the pex-wasm tests
- **PR #82**: refactor: share the residual and iterative refinement of the capacitance solves
- **PR #81**: refactor: build pex-wasm resistance responses in one function
- **PR #80**: refactor: share the network invariant helpers between the rc and reduce tests
- **PR #78**: feat: grade capacitance panels towards conductor edges in mesh
- **PR #76**: feat: join a resistance mesh per net with panel charges into an RC network
- **PR #75**: feat: write SPEF from a reduced RC network
- **PR #73**: refactor: derive pex-wasm floating-terminal voltages from effective resistance
- **Issue #74** (closed): Share the residual and iterative-refinement loop between the real and complex capacitance solves
- **Issue #77** (closed): Build pex-wasm's single-layer and multilayer resistance responses in one function
- **Issue #79** (closed): Share the network invariant helpers between the rc and reduce tests
- **Issue #71** (closed): Grade capacitance panels towards conductor edges in mesh
- **Issue #70** (closed): Build a distributed RC network from the resistance and capacitance solutions
- **Issue #69** (closed): Write SPEF from a reduced RC network
- **Issue #72** (closed): Replace pex-wasm's dense floating-terminal solver with the effective-resistance identity

### 2026-12-22

- **Issue #39** (closed): Implement 2.5D stratified-dielectric and lossy-substrate capacitance/conductance extractor (pex::capacitance)
- **PR #66**: feat: write RC subcircuits from extracted capacitance and admittance
- **Issue #44** (closed): Write capacitance and narrowband RC SPICE subcircuits from extracted admittance
- **PR #65**: feat: extract complex substrate admittance from conductive slabs
- **Issue #43** (closed): Extract complex substrate admittance from conductive dielectric slabs
- **PR #63**: feat: solve panel capacitance in planar dielectric stacks
- **PR #62**: feat: solve homogeneous Maxwell capacitance from panels
- **Issue #42** (closed): Add a lossless stratified-medium Green function for planar capacitance
- **Issue #41** (closed): Solve homogeneous Maxwell capacitance from conductor surface panels
- **PR #60**: feat: reduce RC networks by TICER node elimination
- **PR #46**: Bump Repo Skills 0.29.20 -> 0.29.29
- **Issue #59** (closed): Add TICER reduction for RC networks

### 2026-12-21

- **PR #58**: docs: write the roadmap
- **PR #56**: feat: write multilayer networks as SPICE subcircuits and JSON reports
- **Issue #52** (closed): Write SPICE subcircuits and JSON reports from multilayer resistance extractions
- **PR #55**: refactor: write the extraction report through Serde structs
- **Issue #53** (closed): Replace the handwritten SPICE report JSON encoder
- **PR #54**: fix: bound capacitance panels across the whole mesh
- **Issue #50** (closed): Bound the capacitance panel count across the whole mesh, not per shape
- **PR #51**: feat: stitch conductor meshes through resistive via cuts
- **Issue #7** (closed): Stitch multilayer sheet-resistance meshes through via cuts
- **PR #48**: feat: mesh multilayer conductor polygons into capacitance panels
- **Issue #40** (closed): Mesh multilayer conductor polygons into capacitance surface panels
- **PR #47**: test: parse the SPICE report tests' JSON with serde_json
- **Issue #38** (closed): Replace the SPICE report test JSON parser with serde_json
- **Issue #3** (closed): Planar dielectric stackup model and 2D polygon finite-volume sheet-resistance solver
- **PR #9**: feat: add pex::stackup loader for TOML and JSON process stackups
- **Issue #4** (closed): Load and validate planar process stackups in TOML and JSON
- **PR #8**: feat: add analytic RC benchmarks and matrix validators
- **Issue #2** (closed): Analytic 2D/3D RC benchmark harness and physical invariant test suite

### 2026-12-20

- **PR #37**: feat: write an extracted resistor network as a SPICE subcircuit
- **Issue #36** (closed): Write an extracted resistor network as a SPICE .subckt with deterministic port mapping
- **PR #31**: feat: extract sheet resistance from polygons of any edge slope
- **PR #34**: fix: reject resistance extractions with an unjoined SPICE network
- **Issue #30** (closed): Extract sheet resistance from polygons with edges of any slope
- **Issue #32** (closed): Two-terminal extraction can return a finite resistance with an empty SPICE network

### 2026-12-17

- **PR #28**: perf: skip segment tests for hole pairs whose extents are disjoint
- **Issue #26** (closed): Hole validation is quadratic in the hole count on plates with many slots
- **PR #25**: perf: resolve bands per slab row and assemble whole cells directly
- **PR #24**: refactor: test one vertex per polygon for hole containment
- **PR #19**: feat: mesh 45-degree sheet boundaries and contacts
- **Issue #21** (closed): Reduce sheet-resistance extraction slowdown on Manhattan plates with many slots
- **Issue #22** (closed): Simplify polygon hole containment checks
- **Issue #6** (closed): Handle 45-degree edges in the sheet-resistance mesh
- **PR #18**: fix: reject face-sharing rectangle terminals as overlapping
- **PR #17**: docs: describe the Manhattan sheet-resistance solver
- **Issue #14** (closed): Abutting rectangle terminals get no direct face conductance in pex::resistance
- **Issue #15** (closed): Update README when the Manhattan sheet-resistance solver lands
- **PR #13**: feat: add multi-terminal sheet-resistance solver for Manhattan conductors
- **Issue #5** (closed): Extract multi-terminal sheet resistance from Manhattan polygons

### 2026-12-16

- **PR #11**: Bump Repo Skills 0.29.15 -> 0.29.20

### 2026-12-15

- **PR #10**: ci: add licence gate with cargo-deny, copyleft notice scan and spec-route check
- **Issue #1** (closed): Licence gate: cargo-deny, copyleft-notice scan, and spec-route PR path check
