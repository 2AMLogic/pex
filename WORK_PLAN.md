# Work Plan

Backlog snapshot from current GitHub label state, maintained by the Guide role.

The body below is a snapshot of GitHub label state as of the last merged docs-maintenance PR — it may lag live labels until the next one merges. The `_Generated:` stamp at the top of the generated region dates the snapshot; `git log -1 -- WORK_PLAN.md` finds the merge that wrote it.

<!-- Maintained automatically by the Guide triage agent. Manual edits are fine but may be overwritten. -->

<!-- guide:plan-body:start -->
_Generated: 2026-12-27T18:22:47Z (snapshot; compare against live labels)_
## Operator Attention: Merge-Risk-Hold Pileup

Judge-approved PRs under a hold (`loom:blocked` or `loom:operator`) — a human merge decision, or the prerequisite shown, is missing.

- **#139**: Bump Repo Skills 0.29.29 -> 0.31.2 *(held: champion merge-risk hold)*

## Very Important

`loom:very-important` (one counts per workspace); every stage takes these first.

_None._

## Important

`loom:important`; taken before unlabelled work.

- **#115**: Ingest DEF 5.8 + LEF 5.8 routed wiring and GDSII polygons into pex::rc for end-to-end layout-to-SPEF extraction *(held)*

## Ready

Human-approved issues (`loom:issue`) ready for implementation — excluding held (`loom:blocked`/`loom:operator`/`loom:frozen`), `loom:building`, and issues with an open linked PR (native admission `OPEN_PR`; listed under Issues with Open PRs).

_None._

## Issues with Open PRs (Not Dispatchable)

`loom:issue` issues an open linked PR already holds — native admission would refuse them (`OPEN_PR`); listed with the PR and its stage, not counted above.

_None._

## In Progress

Issues currently being built (`loom:building`).

- **#118**: Read hierarchical GDSII with a layer map and TEXT ports into the pex layout model
- **#141**: Use the windowed capacitance solver in the extraction pipeline when a mesh is too large for one solve
- **#142**: Read the shared layer-stack file (structure file v1) into a `Stackup`

## PRs Awaiting Review

PRs waiting on Judge (`loom:review-requested`).

- **#143**: Read the shared structure file v1 into a Stackup with a process table

## Approved (Awaiting Merge)

PRs that passed review (`loom:pr`); unmarked PRs are queued for Champion auto-merge, PRs marked `*(held …)*` are not (the hold decides), and PRs marked `*(draft: not queued)*` are drafts the Champion queue skips.

- **#139**: Bump Repo Skills 0.29.29 -> 0.31.2 *(held: champion merge-risk hold)*

## Proposed

Issues carrying `loom:curated`.

- **#118**: Read hierarchical GDSII with a layer map and TEXT ports into the pex layout model *(curated)*
- **#120**: Read routed DEF 5.8 with LEF 5.8 into the pex layout model *(curated)* *(held)*
- **#141**: Use the windowed capacitance solver in the extraction pipeline when a mesh is too large for one solve *(curated)*
- **#142**: Read the shared layer-stack file (structure file v1) into a `Stackup` *(curated)*

## Proposed (Architect / Hermit)

_None._

## Epics

_None._

## Backlog Balance

| Bucket | Count |
|------|-------|
| Operator merge-risk holds | 1 |
| Very important | 0 |
| Important | 1 |
| Ready (`loom:issue`, net of holds/building/open-linked-PRs) | 0 |
| In Progress (`loom:building`) | 3 |
| Held, no other bucket | 1 |
| PRs awaiting review | 1 |
| Approved PRs awaiting merge | 1 |
| Curated | 4 |
| Architect / Hermit proposals | 0 |
| Active epics | 0 |
<!-- guide:plan-body:end -->
