# `/repo:update-tools` Reference — Landing (step 5)

Companion to `commands/repo/update-tools.md` (steps 4–5). Read item 1 in step 4, before applying the update, then finish the remaining landing procedure in step 5. The default landing behavior and explicit confirmation for pushing the `tooling/…` branch stay inline in the command.

1. **Isolate the installer's footprint.** Snapshot `$LAND`'s working tree
   *before* running the installer so a pre-existing dirty tree is never folded
   into the update commit (a direct update's rule; Loom's staged form needs no
   snapshot — see below). **Each run of this recipe needs a private scratch
   directory:** another update on the same host must not be able to rewrite
   these lists. **Use its literal, spelled-out path — never a
   `$(mktemp)`-assigned shell variable — as the `>` redirect target.** In a
   Loom-managed repo the destructive-write guard denies a write whose target
   is an unexpanded shell variable outright, because it cannot statically
   resolve where the write lands (fail-closed, #4921/#4178); a literal path
   sidesteps that ambiguity entirely, so do not "clean this back up" into
   `$pre`/`$post`/`$changed` variables for readability.

   In step 4, after confirmation and before applying each tool's update, create
   that tool's directory (on both the direct and the staged path):

   ```bash
   mktemp -d /tmp/update-tools.XXXXXXXX
   ```

   Replace `<snapshot-dir>` in every block below with the path it printed, and
   keep that value through this tool's commit. Then run:

   ```bash
   if [ "$APPLY" = "$LAND" ]; then
     git -C "$LAND" status --porcelain --untracked-files=all | sed 's/^...//' | sort > '<snapshot-dir>/pre.txt'
   fi
   ```

   After the updater runs, continue in step 5 with the saved pre-update list.
   `$APPLY` is the checkout the updater **wrote into** — `$LAND` itself for
   every tool except Loom's on the `tooling` shape, where the resync was
   staged through `--output` into a disposable worktree (step 4's resync
   block). The footprint is read from that checkout and from nowhere else:

   - **A direct update in `$LAND`** keeps `post − pre`, exactly as before.
   - **Loom's staged update** needs no subtraction. `$APPLY` is a fresh
     detached checkout of `$LAND`'s HEAD, so everything dirty in it *is* this
     apply's output — its own status is the footprint, complete. A path that
     `$LAND` also has dirty is exactly where a local edit and the upstream
     change overlap: the old `post − pre` dropped it from the commit and
     discarded the upstream change while reporting success (repo#1614). The
     local edit stays in `$LAND`, untouched, and it is the fast-forward below
     that refuses the overlap.

   Each snapshot spells out `--untracked-files=all`: a bare `status
   --porcelain` obeys the operator's `status.showUntrackedFiles`, and set to
   `no` it hides every file the installer just created — the commit landed
   without it and the run reported success (repo#1616).

   ```bash
   if [ "$APPLY" != "$LAND" ]; then
     # Staged Loom: a fresh checkout, so its own status is the whole footprint.
     git -C "$APPLY" status --porcelain --untracked-files=all | sed 's/^...//' | sort > '<snapshot-dir>/changed.txt'
   else
     git -C "$APPLY" status --porcelain --untracked-files=all | sed 's/^...//' | sort > '<snapshot-dir>/post.txt'
     # Paths the installer actually changed = post minus pre:
     comm -13 '<snapshot-dir>/pre.txt' '<snapshot-dir>/post.txt' > '<snapshot-dir>/changed.txt'
   fi
   # Stage ONLY those paths — never `git add -A`:
   git -C "$APPLY" add -- $(cat '<snapshot-dir>/changed.txt') \
     || { echo "ERROR: could not stage the updater's footprint in $APPLY — nothing was committed; inspect it." >&2; exit 1; }
   ```

   Stage **only** those paths — the block's last line — never
   `git add -A`. If `<snapshot-dir>/changed.txt` is empty the installer was
   a no-op. The landing block below reports "already current" and skips the
   commit. On Loom's staged path it also drops
   the now-idle staging worktree with a plain `worktree remove`, which
   refuses one that is not clean instead of discarding it.

   **For a direct update this recipe is unchanged whether step 4 ran a resync
   or a full installer re-run for a `layout_version` bump** — `post − pre`
   captures whatever the installer actually touched either way, moved/new/
   rewired files included; a real Repo Skills `layout_version` re-run staged
   39 files this way with no change to the recipe itself.

2. **Cross-check the flagged set before committing.** Staging is the last point
   at which a dropped repo-local patch is still cheap to recover, so show the
   per-file diffstat and the net line delta of everything the installer
   touched:

   ```bash
   git -C "$APPLY" diff --stat --cached -- $(cat '<snapshot-dir>/changed.txt')
   # Net line delta per changed file (added - removed), most-negative first —
   # a resync that dropped a local patch shows up as a large negative number:
   git -C "$APPLY" diff --numstat --cached -- $(cat '<snapshot-dir>/changed.txt') \
     | awk '{printf "%+d\t%s\n", $(1) - $(2), $(3)}' | sort -n
   ```

   **Any file from step 4's `LOCAL MODIFICATIONS` set whose net delta is
   negative must be called out by name in the landing summary** — e.g.
   `roles/guide.md: -81 lines — flagged local modification was overwritten;
   re-apply before committing`. Never let it land silently. If the operator
   chose *apply and re-patch*, re-apply the patch **now**, before the commit,
   and re-run the two commands above until that file is no longer
   net-negative; if the patch will not re-apply cleanly, stop and report
   rather than committing the loss.

   A net-negative file that was **not** in the flagged set is normally a
   genuine upstream trim — mention it in the summary, but it needs no action.
   If step 4 flagged nothing, say so explicitly ("no repo-local modifications
   flagged") so the absence is a reported result rather than an unasked
   question.

   On Loom's staged path the staged set is the staging checkout's whole
   status, so this is also where a path that is *not* the update's would show
   — one a checkout hook left behind when the staging worktree was created
   (the resync warns when it sees such paths, and its own printed `git add`
   leaves them out). Unstage it before the commit (`git -C "$APPLY"
   restore --staged -- <path>`); never let it ride along in the update commit,
   and never widen the staging to `git add -A`. Delete that path's line from
   `<snapshot-dir>/changed.txt` too: the landing block checks the staged paths
   against that list.

3. **Commit + land on the checkout step 4 selected — without ever committing
   straight to the default branch.**

   A confirmed bump is safe to fast-forward-merge into *local* `$DEFAULT` on an
   unprotected repo (the `default` shape). But when
   `<this-repo>`'s default branch carries a PR-required ruleset or legacy
   branch protection, that local merge is a dead end: the resulting commit
   cannot be pushed straight to `$DEFAULT`, and the only way out by hand is to
   cherry-pick it onto a fresh branch off `origin/$DEFAULT`, open a PR, and
   reset local `$DEFAULT` afterwards (repo#530). That is why step 4 selected
   the checkout *before* the update ran: on the `tooling` shape the updater,
   the footprint snapshot and the commit all happen in the worktree — for
   Loom, in the `--output` staging worktree its resync wrote into, whose
   commit the block below fast-forwards onto the tooling branch — so neither
   local `$DEFAULT` nor the feature branch the run started on is ever written
   to, and for Loom nor is the primary checkout. Use the commit subject for the tool being updated.

   ```bash
   MSG="chore(tooling): update <tool> <old>→<new>"
   # Commit-drift update (version identical on both sides): <old>→<new> would
   # read "0.9.0→0.9.0" and say nothing. Use the installed commits instead:
   #   chore(tooling): update <tool> 0.9.0 (abc1234→def5678)
   #
   # Loom is the exception — use its own recognized subject (see below):
   #   MSG="chore(loom): resync installed Loom to v<new>"
   ```

   **Loom's commit subject is not negotiable.** Loom's
   `resync-installed.sh` local-divergence guard trusts an installed file only
   when its last commit subject matches `RESYNC_COMMIT_SUBJECT_RE`, and the
   generic `chore(tooling): update …` subject does not match. Commit a Loom
   update with a subject that does, and every other tool keeps the generic one:

   | Tool | `$MSG` |
   |------|--------|
   | Loom | `chore(loom): resync installed Loom to v<new>` |
   | Repo Skills, Anvil, kicad-tools | `chore(tooling): update <tool> <old>→<new>` |

   `<new>` must be a plain `X.Y.Z` — the regex is end-anchored, so nothing but
   an optional ` (#N)` may follow it. This also covers the commit-drift case:
   if Loom's version is identical on both sides, still emit the `v<new>` form,
   because the regex has no sha form. (Companion issue proposing a
   content-based guard: rjwalters/loom#12618.)

   Run the following in one Bash call with the step 4 checkout variables and
   the single-line commit subject `$MSG`. The three landing shapes share the
   same verification of the committed tree and parent.

   ```bash
   set -o pipefail
   fail() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }

   case "$LAND_SHAPE" in
     default) land_branch=${DEFAULT:?} ;;
     feature) land_branch=${CUR:?} ;;
     tooling) land_branch=${BRANCH:?} ;;
     uncommitted) exit 0 ;;
     *) fail "Unknown landing shape '$LAND_SHAPE'." ;;
   esac
   land_ref="refs/heads/$land_branch"
   [ "$(git -C "$LAND" symbolic-ref -q HEAD)" = "$land_ref" ] ||
     fail "The checkout in $LAND moved off '$land_branch'. Inspect it before landing."

   [ -r '<snapshot-dir>/changed.txt' ] || fail "Cannot read this update's footprint."
   if [ ! -s '<snapshot-dir>/changed.txt' ]; then
     if [ "$APPLY" != "$LAND" ]; then
       git -C "$LAND" -c status.showUntrackedFiles=normal worktree remove "$APPLY" ||
         fail "The staging worktree at $APPLY could not be removed. Inspect git -C $APPLY status --untracked-files=all."
       rmdir "$(dirname "$APPLY")" 2>/dev/null || true
     fi
     echo "already current — the updater changed nothing in $APPLY."
     exit 0
   fi

   # Pin both sides of the staged diff before running any commit hooks.
   parent=$(git -C "$APPLY" rev-parse --verify HEAD) || exit 1
   tree=$(git -C "$APPLY" write-tree) || exit 1
   git -C "$APPLY" diff --name-only --no-renames "$parent" "$tree" | sort | cmp -s - '<snapshot-dir>/changed.txt' ||
     fail "The staged paths in $APPLY differ from the footprint and nothing was committed."

   commit_ref="$land_ref"
   if [ "$LAND_SHAPE" = "default" ]; then
     tmp="tooling/update-<tool>-<new>"
     git -C "$LAND" switch --no-track -c "$tmp" ||
       fail "Could not create and switch to '$tmp'. The update stays staged in $LAND."
     commit_ref="refs/heads/$tmp"
   elif [ "$APPLY" != "$LAND" ]; then
     # Loom's tooling update uses a private, detached staging checkout.
     commit_ref=HEAD
   fi
   [ "$(git -C "$APPLY" rev-parse --symbolic-full-name HEAD)" = "$commit_ref" ] ||
     fail "The checkout in $APPLY moved. Inspect its staged update."

   # Identify this invocation's own commit even if another writer commits first
   # or a post-commit hook advances the ref before git commit returns.
   marker=$(mktemp '<snapshot-dir>/commit.XXXXXXXX') || exit 1
   action="repo-update $marker"
   GIT_REFLOG_ACTION="$action" git -C "$APPLY" -c core.logAllRefUpdates=true commit -m "$MSG" ||
     fail "Commit refused. Inspect the staged update in $APPLY."
   # Hooks inherit the marker. Two matching writes make ownership ambiguous.
   entry=$(git -C "$APPLY" reflog show -2 --fixed-strings --grep-reflog="$action: " \
     --format='%H %gs' "$commit_ref") || exit 1
   update=${entry%% *}
   [ "$entry" = "$update $action: $MSG" ] && [ "$(git -C "$APPLY" rev-parse --verify "$commit_ref")" = "$update" ] ||
     fail "Cannot identify this run's commit at the tip of $commit_ref. Kept the history in $APPLY for inspection."

   actual_parent=$(git -C "$APPLY" show -s --format=%P "$update") || exit 1
   [[ $actual_parent =~ ^[0-9a-f]+$ ]] || fail "Expected one parent for $update. Inspect $APPLY."
   actual_tree=$(git -C "$APPLY" rev-parse --verify "$update^{tree}") || exit 1
   if [ "$actual_parent" != "$parent" ] || [ "$actual_tree" != "$tree" ]; then
     # Undo only this commit, to its own parent, while it still holds the ref.
     git -C "$APPLY" update-ref --no-deref -m 'repo: undo unverified update' "$commit_ref" "$actual_parent" "$update" ||
       fail "Could not undo $update at $commit_ref. Inspect the current tip in $APPLY."
     fail "The update commit $update was undone because its parent or staged tree changed. Inspect git -C $APPLY status."
   fi

   if [ "$LAND_SHAPE" = "default" ]; then
     git -C "$LAND" switch --no-guess -- "$DEFAULT" || fail "Could not return to '$DEFAULT'. Kept '$tmp'."
     git -C "$LAND" merge --ff-only --no-autostash --no-overwrite-ignore "$update" ||
       fail "Fast-forward to $update failed. Kept '$tmp'."
     [ "$(git -C "$LAND" rev-parse --verify "$commit_ref")" = "$update" ] &&
       git -C "$LAND" merge-base --is-ancestor "$update" "$land_ref" ||
       fail "The branches moved during landing. Kept '$tmp'."
     git -C "$LAND" branch -d -- "$tmp" || fail "Update landed. Could not remove '$tmp'."
     echo "Landed $update on '$DEFAULT'."
   elif [ "$LAND_SHAPE" = "feature" ]; then
     echo "Landed $update on '$CUR'."
   elif [ "$LAND_SHAPE" = "tooling" ]; then
     if [ "$APPLY" != "$LAND" ]; then
       [ "$(git -C "$LAND" symbolic-ref -q HEAD)" = "$land_ref" ] ||
         fail "The tooling checkout moved off '$BRANCH'. Kept $APPLY."
       git -C "$LAND" merge --ff-only --no-autostash --no-overwrite-ignore "$update" ||
         fail "'$BRANCH' refused the fast-forward. The update is in $APPLY at $update. Inspect edits in $LAND before retrying."
       [ "$(git -C "$APPLY" rev-parse --verify HEAD)" = "$update" ] &&
         git -C "$LAND" merge-base --is-ancestor "$update" "$land_ref" ||
         fail "The staging or tooling tip moved during landing. Kept $APPLY."
       git -C "$LAND" -c status.showUntrackedFiles=normal worktree remove "$APPLY" ||
         fail "The update landed, but $APPLY could not be removed. Inspect git -C $APPLY status --untracked-files=all."
       rmdir "$(dirname "$APPLY")" 2>/dev/null || true
     fi
     echo "Landed $update on '$BRANCH' in $LAND ($PROTECTION_SOURCE)."
   fi
   ```

   The fast-forward is refused when `$LAND` moved after the resync was staged
   against its HEAD, or when `$LAND` carries an uncommitted edit — or an
   untracked file, an *ignored* one included — on a path the update also
   changes (repo#1614, repo#1616). The two flags are what make that hold
   under an operator's git config: under `merge.autoStash` git would stash the
   edit, land the commit and exit 0 with the re-application left as an index
   conflict, and by default it silently replaces an ignored file. Nothing is
   lost either way: `$LAND` keeps its own changes, and the complete update
   commit exists in the staging worktree, which is kept. Inspect it first
   (`git -C "$APPLY" status --untracked-files=all` to see what it holds,
   `git -C "$APPLY" show --stat HEAD` for the update), then commit or stash
   `$LAND`'s edits — or move the ignored file aside — and retry the
   `merge --ff-only --no-autostash --no-overwrite-ignore`, or cherry-pick that
   commit onto `$BRANCH` by sha; remove `$APPLY` — with a plain
   `worktree remove`, never `--force` — only after the update has landed.

   Fast-forward-merging into local `$DEFAULT` here would be worse than useless
   — the commit would exist only where the operator cannot push it, and
   recovering means exactly the manual cherry-pick-and-reset repo#530
   describes. Skipping straight to a branch avoids ever creating that
   unpushable commit.

   **Pushing the `tooling/…` branch and opening the PR happens only on
   explicit operator confirmation — never automatically:**

   ```bash
   # $BRANCH here is the name re-derived from $WT in step 4 — the actual local
   # branch — so this pushes the right refspec on both worktree paths. Using
   # the requested `tooling/update-…` name on the worktree.sh path would fail
   # with `src refspec … does not match any`, since the branch there is
   # `feature/tooling/update-…`.
   git -C "$WT" push -u origin "$BRANCH"
   gh pr create --head "$BRANCH" --base "$DEFAULT" --title "$MSG" \
     --body "Automated tool bump via /repo:update-tools (Safety Rule 5 carve-out)."
   ```

   This is a **narrow carve-out of Safety Rule 5** ("never push"), scoped to
   the `tooling/…` branch alone, confirmed by the operator each time — not a
   repeal of the rule. Rule 5's prohibition on pushing `$DEFAULT` itself is
   unchanged: nothing in this path ever pushes `$DEFAULT`, protected or not.

4. **Report** the verified commit ID printed by the landing block, the
   flagged-set outcome from item 2, which `$LAND_SHAPE` was taken and why
   (`default` / `feature` / `tooling` — on `tooling`, quote
   `$PROTECTION_SOURCE` as the detector set it, e.g. "ruleset rule(s):
   pull_request", and name `$BRANCH`, the branch actually landed on, which
   the `worktree.sh` path `feature/`-prefixes; for Loom, that it was staged
   through `--output` and the primary checkout was not written), and — for
   the two shapes that
   stop at a local commit (`default`, `feature`) — a reminder that it has
   **not** been pushed (run `git push` explicitly to share it). The `tooling`
   shape's PR, once opened, is already shared; report its URL instead of a
   push reminder.
