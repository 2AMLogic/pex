# Working in pex

A from-scratch MIT Rust layout parasitic RC extraction engine. Read
[`README.md`](README.md) for the plan and [`CONTRIBUTING.md`](CONTRIBUTING.md)
before writing code.

## Rules for this repo

- **Licence boundary.** Never copy or translate code, pattern tables, or test
  files from another extractor (OpenRCX, FasterCap, Magic, commercial decks).
  Copyleft tool source may only be inspected under a dedicated `Spec:` issue
  that writes behavioural prose/equations in `docs/specs/` and zero engine code
  (`CONTRIBUTING.md` §The spec route for copyleft sources).
- **Physics and invariants first.** Every resistance/capacitance solver and
  reducer must enforce reciprocity, passivity, non-negative conductances/
  capacitances, and DC charge/current conservation in unit tests.
- **No unmeasured claims.** Cite geometry, stackup, solver settings, reference
  oracle, and reproducing command for every reported accuracy or runtime figure.
- **Public repo.** Zero material from private 2AM Logic repositories (internal
  designs, fleet infrastructure, confidential roadmaps) may appear in code,
  docs, issues, or commit messages.
- **Siblings first.** Consume shared constants/stackups/FEM references from
  `klayout-tools`, `geode-fem`, `fasterhenry`, `capsaicin`, and `chronos` rather
  than duplicating sibling functionality.
