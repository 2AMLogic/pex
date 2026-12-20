# Work Plan

Backlog snapshot from current GitHub label state, maintained by the Guide role.

The body below is a snapshot of GitHub label state as of the last merged docs-maintenance PR — it may lag live labels until the next one merges. The `_Generated:` stamp at the top of the generated region dates the snapshot; `git log -1 -- WORK_PLAN.md` finds the merge that wrote it.

<!-- Maintained automatically by the Guide triage agent. Manual edits are fine but may be overwritten. -->

<!-- guide:plan-body:start -->
_Generated: 2026-12-20T13:43:39Z (snapshot; compare against live labels)_
## Operator Attention: Merge-Risk-Hold Pileup

Judge-approved PRs under a hold (`loom:blocked` or `loom:operator`) — a human merge decision, or the prerequisite shown, is missing.

_None._

## Very Important

`loom:very-important` (one counts per workspace); every stage takes these first.

_None._

## Important

`loom:important`; taken before unlabelled work.

- **#4**: Load and validate planar process stackups in TOML and JSON

## Ready

Human-approved issues (`loom:issue`) ready for implementation — excluding held (`loom:blocked`/`loom:operator`/`loom:frozen`), `loom:building`, and issues with an open linked PR (native admission `OPEN_PR`; listed under Issues with Open PRs).

_None._

## Issues with Open PRs (Not Dispatchable)

`loom:issue` issues an open linked PR already holds — native admission would refuse them (`OPEN_PR`); listed with the PR and its stage, not counted above.

_None._

## In Progress

Issues currently being built (`loom:building`).

- **#2**: Analytic 2D/3D RC benchmark harness and physical invariant test suite
- **#4**: Load and validate planar process stackups in TOML and JSON
- **#30**: Extract sheet resistance from polygons with edges of any slope
- **#32**: Two-terminal extraction can return a finite resistance with an empty SPICE network

## PRs Awaiting Review

PRs waiting on Judge (`loom:review-requested`).

- **#31**: feat: extract sheet resistance from polygons of any edge slope

## Approved (Awaiting Merge)

PRs that passed review (`loom:pr`); unmarked PRs are queued for Champion auto-merge, PRs marked `*(held …)*` are not (the hold decides).

- **#8**: feat: add analytic RC benchmarks and matrix validators — closes #2
- **#9**: feat: add pex::stackup loader for TOML and JSON process stackups — closes #4

## Proposed

Issues carrying `loom:curated`.

- **#2**: Analytic 2D/3D RC benchmark harness and physical invariant test suite *(curated)*
- **#4**: Load and validate planar process stackups in TOML and JSON *(curated)*
- **#30**: Extract sheet resistance from polygons with edges of any slope *(curated)*
- **#32**: Two-terminal extraction can return a finite resistance with an empty SPICE network *(curated)*

## Proposed (Architect / Hermit)

_None._

## Epics

_None._

## Backlog Balance

| Bucket | Count |
|------|-------|
| Operator merge-risk holds | 0 |
| Very important | 0 |
| Important | 1 |
| Ready (`loom:issue`, net of holds/building/open-linked-PRs) | 0 |
| In Progress (`loom:building`) | 4 |
| Held, no other bucket | 3 |
| PRs awaiting review | 1 |
| Approved PRs awaiting merge | 2 |
| Curated | 4 |
| Architect / Hermit proposals | 0 |
| Active epics | 0 |
<!-- guide:plan-body:end -->
