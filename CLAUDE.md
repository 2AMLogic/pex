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

## Direction

Where this project is going, and what is next, is in [`ROADMAP.md`](ROADMAP.md).
Read it before proposing or planning work. `WORK_PLAN.md` is a generated
snapshot of the tracker, not direction.

<!-- BEGIN LOOM ORCHESTRATION -->
This repository uses [Loom](https://github.com/2AMLogic/loom) for AI-powered development orchestration — see the Loom repository for the full guide (roles, labels, worktrees, configuration). When installed, Loom also writes a locally-substituted copy of that guide to `.loom/CLAUDE.md`.

Work is coordinated through `loom:` labels on issues and pull requests, and the same roles run either under `loom-daemon` or by hand in an attended session — daemon mode is optional. Create the labels once with `.loom/scripts/sync-labels.sh` (an install ships `.github/labels.yml` but does not create the labels on the forge). A pull request ready for review carries `loom:review-requested`; Judge reviews it and applies `loom:pr` (approved) or `loom:changes-requested`; Doctor fixes a `loom:changes-requested` pull request and returns it to `loom:review-requested`. Only a `loom:pr` pull request gets merged, and always via this repo's merge script (`.loom/scripts/merge-pr.sh`) — never a raw forge merge command such as `gh pr merge`. Full state machine: `.loom/docs/label-state-machine.md`.
<!-- END LOOM ORCHESTRATION -->

<!-- BEGIN REPO-SKILLS -->
This repository has [Repo Skills](https://github.com/2AMLogic/repo) v0.29.20 installed —
general repository hygiene and environment commands invoked as `/repo:<command>`. Run
`/repo:help` for the command list, or see `.claude/skills/repo/SKILL.md` for the full
guide. Hygiene commands apply safe, reversible fixes by default and report each
change; run with `--ask` to review first, and `--prune` to allow irreversible
removals. Managed by `install.sh` — edit outside the markers only.
<!-- END REPO-SKILLS -->
