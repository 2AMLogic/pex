# Work Log

Chronological record of completed work in this repository, maintained by the Guide role.

## Archives

## Entries

### 2026-12-21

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
