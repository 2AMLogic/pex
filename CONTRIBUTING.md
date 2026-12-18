# Contributing

## The one hard rule: written from scratch, and MIT-clean

`pex` is released under MIT. All algorithms, field formulas, and data structures
are written here from published electromagnetics/circuit literature and open
interchange specifications.

| Source | Licence | Rule |
|---|---|---|
| Published literature (Sakurai-Tamaru, Wong, Sheehan TICER, Ruehli, Nabors-White), IEEE 1481 SPEF, SPICE netlist syntax | n/a | Read freely; cite the paper and equation in module docstrings |
| `2AMLogic/geode-fem`, `2AMLogic/fasterhenry`, `2AMLogic/klayout-tools`, Magic (BSD) | MIT / Apache-2.0 / BSD | Permissive references; use `geode-fem` and Magic as external validation oracles, never copy code verbatim |
| FasterCap, FastCap2, or any GPL/LGPL extractor | GPL / LGPL | External black-box execution only; source strictly via the spec route below |

## The spec route for copyleft sources

1. **A spec issue names the source** (`Spec: ...`) with project, commit/tag, and licence.
2. **The reading session writes only `docs/specs/` and `docs/sources.md`** — zero engine code or tests.
3. **The spec records mathematical/behavioural semantics only**, reviewed by a separate session before merge.
4. **Implementing sessions read only `docs/specs/`, never copyleft source.**

## Standards

- Rust stable; `cargo fmt --all --check`, `cargo clippy --workspace --all-targets -- -D warnings`, and `cargo test --workspace` green.
- Permissive crates.io dependencies only (MIT, Apache-2.0, BSD-2-Clause, BSD-3-Clause, ISC, Zlib, Unicode-3.0, Unlicense); `deny.toml` is the list CI enforces with `cargo deny check licenses sources`.
- The licence gate runs in CI (`scripts/check-licence-gate.sh`; `--self-test` exercises it). `notice` fails on a GPL, AGPL or LGPL notice in a tracked file, outside the vendored toolkit trees and the files that name the licences without being under them: `CONTRIBUTING.md`, `CLAUDE.md`, `docs/sources.md`, and the `Licence:` header field of a specification. `spec-route` fails a pull request that changes `docs/specs/` together with anything outside `docs/specs/` and `docs/sources.md`.
