# `/repo:update-tools` Reference — Update (step 4)

Companion to `commands/repo/update-tools.md` (step 4). Read this before running step 4 of the command, before the first `--dry-run`. Follow the inline order, including the confirmation gates and private checkout preparation, before applying.

**Never offer a dev-mode tool (step 1/3) an update here — not even when its
source clone reports behind in step 3.** There is nothing to update: the
installed files already are the source clone. Running an installer/updater
over a dev install anyway would replace its symlinks with rendered copies,
silently ending the live-editing setup `--dev` exists to provide, with no
signal to the operator that it happened — exactly the harm this whole check
exists to prevent. If the report showed the source clone behind its remote,
the fix is a plain `git -C <source> pull` on that clone, run by the operator
directly — outside this update flow, not through it.

**Commit drift is offered on exactly the same terms as version drift.** A tool
reported `current, but N commits behind source HEAD` (step 3) goes into the same
confirmation prompt as a `STALE` one, with its distance shown, and is updated
only if the user approves it. The update mechanism does not care which signal
triggered it: the resync/installer paths below are idempotent and re-runnable
(Safety Rule 2) and they install whatever is at the source clone's
`origin/HEAD` — which *is* the unreleased work the commit-drift row is
reporting. Two things do not change: it is never auto-applied just because an
unchanged version number makes it look like a no-op (Safety Rule 1 applies
unchanged — it is a real code change), and a tool whose commit drift came back
**unknown** is never offered an update on that basis, because nothing was
actually compared.

**Frozen components are the one status an ordinary re-run does NOT fix, so
report the trade-off instead of quietly escalating.** A skill lands in
`skipped_overrides` precisely because the consumer edited it; the installer's
default is to preserve that edit, and re-running the installer without
`--force` skips it again and reports the identical status next pass. Only
`<source>/scripts/install-anvil.sh --force <this-repo>` overwrites it — and `--force` is
**global, not per-skill**: it overwrites *every* consumer-modified skill body
plus the lib override assets, with no undo. So for a tool reported
`current, but N skill(s) frozen behind`:

- Offer the plain (non-`--force`) re-run only if the status line also
  reports commit drift (`; also M commits behind source HEAD`) — that still upgrades the unmodified components, and leaves the
  frozen ones exactly where they were.
- Never add `--force` on your own initiative, and never treat a frozen count as
  license to escalate. Surface the choice explicitly, with the per-skill frozen
  versions from step 3 and the preview command, and let the operator decide
  which local edits they are willing to lose:

  ```bash
  # Preview exactly what --force would overwrite, per frozen skill:
  diff -ru <source>/anvil/skills/<name> <this-repo>/.anvil/skills/<name>
  ```

- A frozen component the operator intends to keep edited is a legitimate steady
  state, not a defect. Say so rather than re-reporting it as an action item
  every pass: the value of the row is that the gap is *visible*, not that it
  must be closed. It belongs in the report unconditionally, but in the
  confirmation prompt only as information unless the operator asks for
  `--force`.

#### Select the landing checkout before anything is previewed, applied or staged

Select the local destination branch and its checkout `$LAND` before preview.
For a commit-producing run, pin that branch's tip and give the installer a
private worktree `$APPLY` based on it. Step 5 commits there and publishes the
verified result to the selected branch. The uncommitted shape applies directly
in the checkout the operator requested.

Detect whether `<this-repo>`'s own default branch is push-protected,
mirroring `.loom/scripts/land-resync-commit.sh`'s
`default_branch_requires_pr()` exactly — same fail-closed-on-error /
fail-open-when-undetectable split, same `PROTECTION_SOURCE` side effect
(lines 598–625 as of commit `082176e`). Reuse the *pattern* here; this
command does not source that script:

```bash
DEFAULT=$(git -C <this-repo> symbolic-ref --quiet --short refs/remotes/origin/HEAD | sed 's#^origin/##')
DEFAULT=${DEFAULT:-main}
CUR=$(git -C <this-repo> symbolic-ref --short HEAD)

# Try the rulesets API, fall back to legacy branch protection, and treat
# ANY API failure or unparseable answer as protected — never assume
# unprotected on ambiguity. {owner}/{repo} here is gh's own placeholder for
# *this* repo's `origin` remote (the consumer being updated) — resolved
# from cwd, exactly like step 1's tool discovery. Do NOT substitute the
# tool-source-repo slug step 2's version check reads; that is a different
# repo answering a different question.
#
# Records WHY in PROTECTION_SOURCE at each protected return, so step 5's
# report can name the reason instead of just "protected" (same side effect,
# same strings as the mirrored function).
PROTECTION_SOURCE=""
default_branch_requires_pr() {
  if [ "$FORCE_BRANCH" = "1" ]; then
    PROTECTION_SOURCE="--branch forced the branch + PR path (detection skipped)"
    return 0
  fi
  # Fail OPEN in the two cases where detection cannot run *at all*, exactly
  # as the mirrored function does — a Gitea forge, or no `gh` on PATH.
  # This is deliberate, not an oversight: these are the scenarios `--branch`
  # exists for, and failing closed here would both diverge silently from
  # land-resync-commit.sh and make the flag redundant (every non-GitHub repo
  # would take the branch + PR path whether or not it needed one).
  case "$(printf '%s' "${LOOM_FORGE_TYPE:-}" | tr '[:upper:]' '[:lower:]')" in
    gitea) return 1 ;;                         # fail open — pass --branch if it does need a PR
  esac
  command -v gh >/dev/null 2>&1 || return 1    # fail open — same reason
  # From here on the forge *was* asked, so an unhelpful answer fails CLOSED.
  local rule_types
  if ! rule_types="$(cd <this-repo> && gh api "repos/{owner}/{repo}/rules/branches/$DEFAULT" --jq '.[].type' 2>/dev/null)"; then
    PROTECTION_SOURCE="rules API call failed — assumed protected (fail closed)"
    return 0
  fi
  if grep -qvE '^[A-Za-z0-9_]*$' <<< "$rule_types"; then
    PROTECTION_SOURCE="rules API answer unparseable — assumed protected (fail closed)"
    return 0
  fi
  if grep -qxE 'pull_request|required_status_checks' <<< "$rule_types"; then
    PROTECTION_SOURCE="ruleset rule(s): $(grep -xE 'pull_request|required_status_checks' <<< "$rule_types" | tr '\n' ' ' | sed 's/ $//')"
    return 0
  fi
  local legacy
  legacy="$(cd <this-repo> && gh api "repos/{owner}/{repo}/branches/$DEFAULT/protection" \
    --jq '[.required_pull_request_reviews, .required_status_checks] | map(select(. != null)) | length' 2>/dev/null || true)"
  if [[ "$legacy" =~ ^[0-9]+$ && "$legacy" -gt 0 ]]; then
    PROTECTION_SOURCE="legacy branch protection (PR reviews / status checks required)"
    return 0
  fi
  return 1   # the forge definitively answered "no rules"
}
```

`FORCE_BRANCH=1` is what `--branch` sets — the escape hatch for exactly the
two fail-open cases above, where the detection cannot run at all (a
non-GitHub remote with no `gh api` to answer it, or a Gitea forge). On
those remotes the detector reports "unprotected" because it has no evidence
either way, so `--branch` is how the operator supplies that evidence by
hand and forces the branch + PR path.

Now choose the checkout, in this priority order: `--branch` wins from
**either** branch; a feature checkout keeps its ordinary path only when the
flag is absent; an ordinary default-branch call still gets the protection
check; and `--no-commit` / `--stage-only` (`NO_COMMIT=1`) lands nothing, so
it selects nothing:

```bash
# The local checkout that will receive the verified update.
LAND="<this-repo>"
if [ "${NO_COMMIT:-0}" = "1" ]; then
  LAND_SHAPE="uncommitted"        # --no-commit / --stage-only: nothing is landed
elif [ "${FORCE_BRANCH:-0}" = "1" ]; then
  default_branch_requires_pr      # FORCE_BRANCH short-circuits it: "protected", with PROTECTION_SOURCE set
  LAND_SHAPE="tooling"            # --branch wins from EITHER branch
elif [ "$CUR" != "$DEFAULT" ]; then
  LAND_SHAPE="feature"            # on a feature branch, no --branch: commit right here
elif default_branch_requires_pr; then
  LAND_SHAPE="tooling"            # on the default branch, and it is protected
else
  LAND_SHAPE="default"            # on the default branch, unprotected: land on it
fi

if [ "$LAND_SHAPE" = "tooling" ]; then
  WANT_BRANCH="tooling/update-<tool>-<new>"   # requested name; may be rewritten below
  git -C <this-repo> fetch origin "$DEFAULT" --quiet
  if [ -x <this-repo>/.loom/scripts/worktree.sh ] && [ -n "${ISSUE_NUMBER:-}" ]; then
    # A Loom-managed repo, and this run is already attached to a real issue
    # number: use the repo's own worktree helper — never a bare
    # `git worktree add` — it is what writes the `.loom-managed` sentinel
    # that authorizes later cleanup. Do not invent an issue number to
    # unlock this arm; the ordinary ad hoc invocation has none.
    #
    # Ask for JSON and take the path the helper REPORTS. Its directory is
    # not always `.loom/worktrees/issue-$ISSUE_NUMBER`: under an external
    # worktree root (`worktree.root`, LOOM_WORKTREE_ROOT) it is namespaced
    # as `.loom/worktrees/<repo-basename>/issue-$ISSUE_NUMBER`, and a path
    # reconstructed from the number does not exist (repo#1404).
    #
    # NOTE: worktree.sh ALWAYS rewrites a custom branch argument to
    # `feature/<arg>` (BRANCH_NAME="feature/$CUSTOM_BRANCH", and it prints
    # "Custom branch '…' resolved to '…' (feature/ prefix applied)"), so the
    # branch this creates is `feature/tooling/update-<tool>-<new>`, NOT the
    # name passed in — read the real one below, never $WANT_BRANCH.
    if ! WT_JSON="$(<this-repo>/.loom/scripts/worktree.sh --json "$ISSUE_NUMBER" "$WANT_BRANCH")"; then
      echo "ERROR: worktree.sh could not prepare the tooling worktree for issue $ISSUE_NUMBER — stopping before any update." >&2
      exit 1
    fi
    WT="$(printf '%s\n' "$WT_JSON" | jq -r '.worktreePath // empty' 2>/dev/null)"
  else
    # No issue number in scope (the normal case for an ad hoc
    # /repo:update-tools run): a plain worktree following the same
    # conventions the helper would use — off origin/$DEFAULT, not off
    # local $DEFAULT, under .loom/worktrees/ when this is a Loom-managed
    # repo, otherwise a sibling scratch directory. `git worktree add -b`
    # takes the name literally — no prefix is applied on this path.
    WT_ROOT="<this-repo>/.loom/worktrees"; [ -d "<this-repo>/.loom" ] || WT_ROOT="/tmp"
    WT="$WT_ROOT/tooling-update-<tool>-<new>"
    git -C <this-repo> worktree add -b "$WANT_BRANCH" "$WT" "origin/$DEFAULT" \
      || { echo "ERROR: could not create the tooling worktree $WT — stopping before any update." >&2; exit 1; }
  fi
  # Either arm: $WT must be an existing checkout that is its own repo root.
  # `git -C` on any other existing directory under <this-repo> walks UP into
  # <this-repo>, and the commit would land on whatever branch it is on — the
  # very thing the tooling shape exists to avoid.
  if [ ! -d "$WT" ] || [ "$(cd "$WT" && pwd -P)" != "$(git -C "$WT" rev-parse --show-toplevel 2>/dev/null)" ]; then
    echo "ERROR: no usable tooling worktree at '$WT' — stopping before any update." >&2
    exit 1
  fi
  # The two paths above end up with differently-shaped branch names
  # (`feature/tooling/update-…` vs. `tooling/update-…`). Never reuse
  # $WANT_BRANCH for the push or the PR — ask the worktree what it is
  # actually on, which also covers worktree.sh's "directory already exists"
  # fast path (it reuses that worktree's current branch, typically
  # `feature/issue-$ISSUE_NUMBER`, and creates nothing new):
  BRANCH="$(git -C "$WT" symbolic-ref --short HEAD)"
  # …and because of that fast path the answer must be CHECKED, not just read
  # (repo#1611). When `.loom/worktrees/issue-$ISSUE_NUMBER` already exists,
  # worktree.sh hands it back as is — on whatever branch it is on,
  # `feature/issue-$ISSUE_NUMBER` typically — while its JSON still reports
  # the REQUESTED name under `branchName`, so neither that field nor
  # $WANT_BRANCH says where a commit would land. The only tooling branches
  # are the two names the arms above create; anything else, or a detached
  # HEAD (which prints nothing), is some other work's branch.
  if [ "$BRANCH" != "$WANT_BRANCH" ] && [ "$BRANCH" != "feature/$WANT_BRANCH" ]; then
    echo "ERROR: the worktree at '$WT' is on '${BRANCH:-a detached HEAD}', not a tooling branch — worktree.sh reused the existing issue-$ISSUE_NUMBER worktree instead of creating one. Re-run with no issue number in scope, so the plain arm creates a separate tooling worktree — stopping before any update." >&2
    exit 1
  fi
  LAND="$WT"
fi
# The uncommitted shape runs the installer in place. For all other shapes
# the preparation block in the landing reference assigns a private worktree.
APPLY="$LAND"
```

The `feature` and `default` shapes land on the original branch. The
`tooling` shape lands on the verified tooling branch in `$WT`.
`--no-commit` / `--stage-only` applies in `<this-repo>` and skips step 5.

For each selected tool, update its source clone with `git pull --ff-only`.
Stop on a dirty or diverged source. Choose the updater using the
`layout_version` rule below. For a commit-producing run, **run the preparation
blocks in item 1 of `update-tools-landing.md` before previewing**. Use
`LOOM_OUTPUT=1` for Loom's C7 resync and `LOOM_OUTPUT=0` for every other
updater or installer. For `uncommitted`, set `LOOM_OUTPUT=0` and keep
`APPLY=$LAND`.

For C7 resyncs bind the invocation once, including its working directory.
Loom creates its own private worktree at the pinned base, with each dry-run
removing it before the apply. Repo Skills can take the source clone resolved
in step 1 explicitly with `--source <source>` when the isolated checkout
lacks a machine-local sidecar.

```bash
RESYNC_DIR="$APPLY"
if [ "$LOOM_OUTPUT" = 1 ]; then
  RESYNC_DIR="$LAND"
  RESYNC=("$LAND/.loom/scripts/resync-installed.sh" --output "$APPLY" --base "$parent")
else
  RESYNC=("$APPLY/<tool-root>/scripts/resync-installed.sh")
fi
```

Report the preview from the local-modification check below and obtain the
operator's choice before applying. Run the matching command for the selected
tool. Keep the full installer target and its current directory in `$APPLY`.

```bash
# C7 resync tools only. The staged Loom resync can report a non-essential
# check skipped (75). Partial updates and failures stop before staging.
rc=0
( cd "$RESYNC_DIR" && "${RESYNC[@]}" ) || rc=$?
if [ "$rc" != 0 ] && ! { [ "$LOOM_OUTPUT" = 1 ] && [ "$rc" = 75 ]; }; then
  echo "Resync stopped ($rc). Inspect its output and $APPLY." >&2
  exit 1
fi
```

For installer-only tools, run the tool's installer after the same confirmation:

```bash
cd "$APPLY" || exit 1
# Anvil:       <source>/scripts/install-anvil.sh "$APPLY"
# kicad-tools: <source>/scripts/install-kct.sh "$APPLY"
# squad:       <source>/scripts/release-install.sh   # run in the source clone to build the release
#              bash <SQUAD_HOME>/current/install.sh [--no-codex] [--no-link] "$APPLY"
# Repo Skills layout change: <source>/install.sh "$APPLY"
# Unknown tools: use their C7 resync, or pass the private checkout to their installer.
```

**squad's update is two commands, and its source is a release install.** Run
`scripts/release-install.sh` in the squad source clone first (do not `git pull`
`<SQUAD_HOME>/current`, which is not a clone), then the installer from
`<SQUAD_HOME>/current`. If the installer exits `1` with `differs from its
installed copy`, report the tool as a **legacy (pre-receipt) install needing
manual adoption** — squad's installer cannot upgrade a pre-receipt install
(e.g. v0.1.0) until it is adopted — and point the operator at the upstream
migration issue in `2AMLogic/squad`. Do not report it as a generic failure,
and do not retry or force it.

**Prefer a tool's C7 resync over its installer.** [Contract][contract] C7 gives
every conforming tool the same consumer-side entry point —
`<tool-root>/scripts/resync-installed.sh`, with `--dry-run` / `--quiet` and the
same exit codes (`0` in sync, `2` drift found, `1` error) — so the same two
commands drive any tool that ships one. Run `--dry-run` first, report it, check
local modifications and obtain confirmation before applying. Loom and Repo
Skills ship C7 resyncs. Anvil and kicad-tools use their idempotent installers.

**Loom resync.** Use the invoked checkout's script with `--output` and the
pinned `--base` for all three commit-producing shapes. A private output path
must be absent when resync starts. If it exists, retain it for inspection and
start a fresh run. Exit 3 means local divergence blocked the update. Report the
blocked paths for an operator decision and preserve the partial staging
checkout. A retry with `--force` requires explicit confirmation and a fresh
output path. The in-place, uncommitted form uses the bare resync in the
requested checkout. Report a linked-worktree refusal.

**Repo Skills resync.** Run it in `$APPLY`. It resolves the checkout root
from its working directory. It updates tracked install metadata there and
keeps machine-local metadata in the ignored sidecar.

#### A `layout_version` bump needs the installer re-run, not resync

**Resync only refreshes file contents at their existing destinations — it
cannot move a file to a new destination or rewire a new hook.** C5's tracked
metadata carries `layout_version` alongside `version`/`commit` for exactly
this reason: content and placement/wiring drift independently, and only the
former is resync's job. `resync-installed.sh` says so itself when it hits
this case: "only refreshes file contents. Re-run install.sh to pick up moved
destinations or changed wiring." So before trusting a `0`/`2` resync exit
code as sufficient, compare the installed `layout_version` against the
source's: if the source has bumped it, resync alone is not enough — the
installer has to run so it can move files, add new surfaces, and rewire
hooks. This is a separate trigger from "resync cannot resolve the drift"
below; check `layout_version` first.

**That installer re-run is not automatically the destructive path — its
safety differs per tool, and "fallback" should not be read as "destructive"
across the board:**

- **Repo Skills**: safe/idempotent. Verified going 0.10.0 → 0.11.2 across a
  `layout_version` bump (1 → 2) — the re-run added the new
  `.agents/skills/repo/` surface and respected existing hook wiring, with no
  uninstall step and no confirmation flag needed.
- **Anvil** and **kicad-tools**: already verified safe/idempotent (issue
  #135, below), independent of `layout_version` — a second installer run
  succeeds cleanly with no duplication.
- **Loom**: the one tool here where the installer re-run is *not* the plain
  path — its installer refuses a non-interactive reinstall over an existing
  `.loom/` and exits with an error instead, so a Loom `layout_version` bump
  falls back to resync (which will warn it cannot fully resolve the drift)
  rather than to a bare installer re-run. `--confirm-reinstall` (below) is
  Loom's genuinely destructive path — it is a different action from "the
  installer re-run" that Repo Skills, Anvil, and kicad-tools all perform
  safely, and the two must not be conflated under one "fallback" label.

#### Between the dry-run and the apply: flag repo-local modifications

**A `would update` / `would sync` path that upstream never touched is a repo-local
modification about to be destroyed — diff the dry-run against upstream before
applying.** A resync rewrites managed files wholesale, so any repo-local patch
to one of them is silently reverted. That has already eaten the same
`.loom/roles/guide.md` patch three times in this repo, and the third time the
only thing that caught it was a session memory note — nothing in this flow
(repo#405). The signal was in the dry-run output every time, and reading it
costs one `git diff --name-only` per candidate file:

1. **Capture the dry-run's overwrite set.** Exit `2` means drift was
   found. The overwrite verb depends on the updater: Loom prints
   `  would update <rel>`, Repo Skills prints `  would sync <rel>` (sometimes
   followed by a parenthesized detail). Match both — a `would add` / `would
   create` has nothing to overwrite yet. Run the same
   `$RESYNC` the preview ran — for a commit-producing Loom update this is the
   staged form — and read the dry-run's own exit
   status before filtering: in a pipeline it is `sed`'s `0` that survives, so
   a refused or failed dry-run reads as an **empty** flagged set, i.e. "no
   local modifications" (repo#1611). Anything but `0` (in sync) or `2` (drift)
   is no answer at all: report it and stop.

   ```bash
   ( cd "$RESYNC_DIR" && "${RESYNC[@]}" --dry-run ) > /tmp/update-tools-dryrun.txt 2>&1; rc=$?
   # 0 = in sync, 2 = drift found — both are answers. Anything else leaves the
   # flagged set UNKNOWN (not empty): stop, and show what the dry-run said.
   case "$rc" in
     0|2) ;;
     *)
       echo "ERROR: the resync --dry-run exited $rc — the local-modification set is unknown, not empty — stopping before the apply:" >&2
       sed 's/^/  /' /tmp/update-tools-dryrun.txt >&2
       exit 1 ;;
   esac
   sed -E -n '/^[[:space:]]*would (update|sync)[[:space:]]+/{s///;s/  \(.*\)$//;p;}' /tmp/update-tools-dryrun.txt \
     > /tmp/update-tools-would-update.txt
   ```

   Both streams are captured — Loom's refusal explains itself on stderr — and
   redirecting to a file already disables the script's ANSI colors, so the
   captured lines are plain paths; strip escapes yourself if you teed the run
   through a TTY.

2. **Map each `<rel>` back to a path in the source clone.** The two trees
   mirror each other, but the prefix is per tool and is documented in that
   tool's own resync script header — do not guess it:
   - **Loom** — `<rel>` is relative to `defaults/`: installed `roles/guide.md`
     <- `defaults/roles/guide.md`, installed `scripts/x.sh` <-
     `defaults/scripts/x.sh`.
   - **Repo Skills** — the header comment table in
     `scripts/repo/resync-installed.sh` gives the mapping, e.g. installed
     `.claude/commands/repo/<cmd>.md` <- `commands/repo/<cmd>.md`.

3. **Ask whether upstream actually changed that file** across the
   installed→HEAD range. `<installed-commit>` is the metadata `commit` field
   from step 1 (`loom_commit` for Loom's legacy inline shape), and the source
   clone was already brought to `origin/HEAD` by the `git -C <source> pull
   --ff-only` at the top of this step:

   ```bash
   git -C <source> diff --name-only <installed-commit>..origin/HEAD -- <source-path>
   ```

4. **Empty output means LOCAL MODIFICATION.** Upstream has not touched that
   file since the installed commit, yet the resync still wants to rewrite it —
   the only way both can be true is that the *installed* copy diverged
   locally. **Non-empty output is an ordinary upstream update**: leave it in
   the normal overwrite list and do not flag it. This is the distinction
   the whole check turns on; a genuine upstream change must never be reported
   as a local modification, or the flag becomes noise the operator learns to
   click through.

**A large `blocked` count right after an update-tools commit is usually a
subject mismatch, not real local edits.** If the dry-run reports most Loom files
as blocked (local-divergence guard, needs `--force`) and the last Loom update in
this repo was committed as `chore(tooling): update loom …` (the subject earlier
versions of this command prescribed), the guard failed to recognize that commit
as a resync, so it read every file in it as a local fix. The upstream-diff check
above tells the two apart: a genuinely modified file has no upstream change.
Future Loom updates use the recognized subject (step 5); see
rjwalters/loom#12618 for the content-based guard.

Report the flagged set as its own block **before** the confirmation prompt,
naming what would be lost:

```
LOCAL MODIFICATIONS — will be overwritten by resync
===================================================
  roles/guide.md   (upstream unchanged since <installed-commit>)
```

```bash
# Per flagged file, show exactly what the resync would destroy — the source
# copy that would be written vs the installed copy at the pinned base. The
# installed path is the resync's own destination for that <rel> (for Loom,
# $LAND/.loom/<rel> on a staged Loom preview, otherwise $APPLY/<installed-path>; for Repo Skills, the header table's destination):
git diff --no-index -- <source>/<source-path> "$RESYNC_DIR/<installed-path>"
```

**The confirmation prompt must list these files by name and offer three
choices for the affected tool**, not a bare yes/no:

- **apply and re-patch** — run the resync, then re-apply the local
  modification immediately (recipe below) and confirm in step 5 that it
  survived;
- **skip this tool** — leave it stale for this run and keep the local patch;
- **abort** — stop the whole update run.

Never fold a flagged tool into a blanket "update all?" confirmation: the
operator cannot consent to losing a patch they were never shown.

**Former recurring case in this repo — `.loom/roles/guide.md` (resolved).**
Through Loom 0.18.121 this file carried a repo-local
`preflight_refresh_docs_pr_exclude()` block (repo#280, restored by repo#391 and
again at the 0.18.121 resync) that upstream's `defaults/roles/guide.md` lacked,
and every resync stripped it. loom#6627 landed in Loom 0.18.130: upstream now
ships the equivalent `refresh_docs_pr_exclude_from_origin()` (same behavior,
different contract — it reads and rewrites `GUIDE_DOCS_PR_EXCLUDE` in place
instead of taking a positional argument), and
`commands/repo/tests/test-work-log-docs-pr-self-loop.sh` targets that name.
**Do not re-apply the old patch from history** — it would duplicate upstream's
logic. A flagged `roles/guide.md` from this point on means a *new* local
divergence and should be investigated, not re-patched. The recipe it replaces
is kept here only as the shape to use for any future genuine local patch:

```bash
git log --oneline -- .loom/roles/guide.md          # find <last-restoring-commit>
git show <last-restoring-commit> -- .loom/roles/guide.md | git apply
bash commands/repo/tests/test-work-log-docs-pr-self-loop.sh   # must pass again
```

**Two blind spots, so an empty flagged set is not proof nothing will be lost:**

- A file that upstream changed **and** carries a repo-local patch has a
  non-empty diff, so it is reported as an ordinary update. Step 5's
  net-negative-lines cross-check is the backstop for that case.
- `would remove` lines (a payload file retired upstream) delete the installed
  copy outright rather than rewriting it. If such a file holds repo-local
  content, save it before applying — the diff check above says nothing about
  it.

For **Loom specifically**, `--confirm-reinstall` is the **destructive
fallback**, used only when resync cannot resolve the drift (including a
`layout_version` bump — see above, since Loom's plain installer re-run is not
available as a middle option the way it is for the other three tools):

```bash
# Destructive — uninstalls the existing Loom payload before writing the new version.
# Inventory and back up project-owned Loom hooks, scripts, and agent configuration first.
( cd "$APPLY" && <source>/install.sh --quick -y --confirm-reinstall "$APPLY" )
```

For that installer prepare an ordinary private checkout (`LOOM_OUTPUT=0`) at the
recorded base. Confirm the reinstall separately with the user; do not escalate to it just because a
resync pass exited non-zero — see the re-run caveat first. This flag, and the
uninstall-then-reinstall it performs, is what "destructive" refers to
throughout this doc — it is **not** a description of the plain installer
re-run that Repo Skills, Anvil, and kicad-tools perform for a `layout_version`
bump (above), which is a normal, non-destructive, idempotent update for those
three.

**Anvil and kicad-tools rows verified correct as written (issue #135) — do not
re-investigate.** Unlike Loom, neither installer refuses a non-interactive
reinstall over an existing install, so `<source>/scripts/install-anvil.sh
<this-repo>` and `<source>/scripts/install-kct.sh <this-repo>` both succeed on
a second run and need no resync-equivalent or destructive-fallback split:

- **Anvil** (`2AMLogic/anvil` `scripts/install-anvil.sh`, checked at `8302890`):
  Stage 3's "active-install guard" only sets `UPGRADE=true` when `.anvil/`
  already exists and proceeds — no exit, no confirmation gate bypassed by
  `-y`. The installer's own `--help` text tells consumers to "re-run
  `install-anvil.sh .` from the anvil checkout" to upgrade.
- **kicad-tools** (`2AMLogic/kicad-tools` `scripts/install-kct.sh`, checked at
  `87561cf`): the header comment states outright "Re-running the installer is
  the upgrade/idempotency path: a second run with the same args adds no
  duplicate CLAUDE.md block and no duplicate dependency" — Stage 5 explicitly
  no-ops when the dependency is already present and up to date.

**Re-run caveat: `resync-installed.sh` syncs itself.** The script is part of the
`.loom/scripts/` payload it updates, so the copy that starts the run is the
*old* one. A stale copy carrying a bug can die partway through (observed going
0.16.0 → 0.18.0: `line 509: verb_past: unbound variable`) after it has already
written the newer script to disk. Re-running it once is expected to pick up the
freshly-synced copy and complete cleanly (in that case, 70 further files
updated). Treat a single failed pass as "retry once", not as a broken update or
a reason to reach for `--confirm-reinstall`.

If the source clone has local modifications or `--ff-only` fails, report it
and skip that tool rather than resolving on your own.

After updating, re-read each metadata file to confirm the new version and show
a summary of what changed (`git status --short`).

[contract]: https://github.com/2AMLogic/repo/blob/main/INSTALLER-CONTRACT.md
