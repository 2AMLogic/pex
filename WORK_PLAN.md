# Work Plan

Backlog snapshot from current GitHub label state, maintained by the Guide role.

The body below is a snapshot of GitHub label state as of the last merged docs-maintenance PR — it may lag live labels until the next one merges. The `_Generated:` stamp at the top of the generated region dates the snapshot; `git log -1 -- WORK_PLAN.md` finds the merge that wrote it.

<!-- Maintained automatically by the Guide triage agent. Manual edits are fine but may be overwritten. -->

<!-- guide:plan-body:start -->
_Generated: 2026-12-25T05:45:41Z (snapshot; compare against live labels)_
## Operator Attention: Merge-Risk-Hold Pileup

Judge-approved PRs under a hold (`loom:blocked` or `loom:operator`) — a human merge decision, or the prerequisite shown, is missing.

_None._

## Very Important

`loom:very-important` (one counts per workspace); every stage takes these first.

_None._

## Important

`loom:important`; taken before unlabelled work.

- **#68**: Apply the stackup's etch bias to conductor outlines
- **#92**: Extract an RC network for finite-thickness wires beside another net

## Ready

Human-approved issues (`loom:issue`) ready for implementation — excluding held (`loom:blocked`/`loom:operator`/`loom:frozen`), `loom:building`, and issues with an open linked PR (native admission `OPEN_PR`; listed under Issues with Open PRs).

- **#68**: Apply the stackup's etch bias to conductor outlines
- **#87**: Extract coupling capacitance in windows so that a layout can exceed the dense panel limit
- **#92**: Extract an RC network for finite-thickness wires beside another net
- **#93**: Build pex-wasm's single-layer and multilayer field samples in one function

## Issues with Open PRs (Not Dispatchable)

`loom:issue` issues an open linked PR already holds — native admission would refuse them (`OPEN_PR`); listed with the PR and its stage, not counted above.

_None._

## In Progress

Issues currently being built (`loom:building`).

- **#86**: Extract a distributed RC network for nets that cross layers through vias
- **#91**: Compare the capacitance solver with geode-fem field solutions for thick and crossing wires
- **#95**: Share the dense linear solver between the rc and reduce tests

## PRs Awaiting Review

PRs waiting on Judge (`loom:review-requested`).

- **#101**: refactor: share the dense linear solver between the rc and reduce tests

## Approved (Awaiting Merge)

PRs that passed review (`loom:pr`); unmarked PRs are queued for Champion auto-merge, PRs marked `*(held …)*` are not (the hold decides).

_None._

## Proposed

Issues carrying `loom:curated`.

- **#68**: Apply the stackup's etch bias to conductor outlines *(curated)*
- **#86**: Extract a distributed RC network for nets that cross layers through vias *(curated)*
- **#87**: Extract coupling capacitance in windows so that a layout can exceed the dense panel limit *(curated)*
- **#91**: Compare the capacitance solver with geode-fem field solutions for thick and crossing wires *(curated)*
- **#92**: Extract an RC network for finite-thickness wires beside another net *(curated)*

## Proposed (Architect / Hermit)

- **#99**: Parse ngspice raw files in one place for the four simulator test suites *(hermit)*
- **#100**: Build the workbench's three matrix panel tables with one function *(hermit)*

## Epics

_None._

## Backlog Balance

| Bucket | Count |
|------|-------|
| Operator merge-risk holds | 0 |
| Very important | 0 |
| Important | 2 |
| Ready (`loom:issue`, net of holds/building/open-linked-PRs) | 4 |
| In Progress (`loom:building`) | 3 |
| Held, no other bucket | 1 |
| PRs awaiting review | 1 |
| Approved PRs awaiting merge | 0 |
| Curated | 5 |
| Architect / Hermit proposals | 2 |
| Active epics | 0 |
<!-- guide:plan-body:end -->
