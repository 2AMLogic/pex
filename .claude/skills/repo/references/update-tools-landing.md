# `/repo:update-tools` Reference — Landing (steps 4–5)

1. **Prepare the private installer checkout before the preview in step 4.**
   For each tool in a commit-producing run, reserve a new directory. Use its
   literal path for `<snapshot-dir>` in every block for that tool. The Git
   directory keeps installer scripts on the repository filesystem and out of
   the landing checkout's file inventory. With a no-exec Git directory, use
   `mktemp -d` on a private, executable filesystem.

   ```bash
   common=$(git -C "$LAND" rev-parse --path-format=absolute --git-common-dir) || exit 1
   mktemp -d "$common/update-tools.XXXXXXXX"
   ```

   Bind the destination once. A worktree rooted at its recorded commit gives
   the updater a clean index and private files. Loom's resync creates that
   worktree itself through `--output`. For a full installer re-run, including
   a separately confirmed Loom reinstall, use the ordinary worktree arm.
   Set `LOOM_OUTPUT=1` only for the Loom resync. Carry the checkout variables
   into later calls. For `--no-commit` skip this preparation and step 5.

   ```bash
   case "$LAND_SHAPE" in
     default) land_branch=${DEFAULT:?} ;;
     feature) land_branch=${CUR:?} ;;
     tooling) land_branch=${BRANCH:?} ;;
     *) exit 1 ;;
   esac
   land_ref="refs/heads/$land_branch"
   [ "$(git -C "$LAND" symbolic-ref --no-recurse HEAD)" = "$land_ref" ] || exit 1
   parent=$(git -C "$LAND" show-ref --verify --hash "$land_ref") || exit 1
   printf '%s\n' "$parent" > '<snapshot-dir>/parent' || exit 1
   printf '%s\n' "$land_branch" > '<snapshot-dir>/branch' || exit 1
   APPLY='<snapshot-dir>/worktree'
   if [ "${LOOM_OUTPUT:-0}" != 1 ]; then
     git -C "$LAND" worktree add --detach "$APPLY" "$parent" || exit 1
     dirt=$(git -C "$APPLY" status --porcelain --ignore-submodules=none --untracked-files=all) || exit 1
     [ -z "$dirt" ] || { echo "Checkout hooks left changes in $APPLY. Inspect them before applying." >&2; exit 1; }
   fi
   ```

   After the confirmed updater succeeds, stage its output in `$APPLY`.
   For a Loom resync, first stage exactly the paths in its printed `git add`
   allowlist. If it withheld the recipe, stop and inspect the index. Its
   explicit “no resync output” result needs no staging. For other installers
   collect tracked changes and all non-ignored new files from the private
   checkout, including staged additions and deletions. NUL delimiters and
   literal pathspecs preserve spaces, newlines and pathspec characters.

   ```bash
   set -eo pipefail
   [ "$APPLY" = '<snapshot-dir>/worktree' ] && [ "$APPLY" -ef "$(git -C "$APPLY" rev-parse --show-toplevel)" ] || exit 1
   parent=$(cat '<snapshot-dir>/parent')
   paths=(--name-only --no-renames --no-relative --ignore-submodules=none -z)
   if [ "${LOOM_OUTPUT:-0}" = 1 ]; then
     git -C "$APPLY" diff --cached "${paths[@]}" "$parent" -- | LC_ALL=C sort -zu > '<snapshot-dir>/changed.z'
   else
     installer_paths() {
       git -C "$APPLY" diff "${paths[@]}" "$@" -- &&
         git -C "$APPLY" ls-files -z --others --exclude-standard
     }
     installer_paths "$parent" | LC_ALL=C sort -zu > '<snapshot-dir>/changed.z'
     # An already staged deletion has no index or filesystem path to add.
     installer_paths | LC_ALL=C sort -zu > '<snapshot-dir>/stage.z'
     if [ -s '<snapshot-dir>/stage.z' ]; then
       git -C "$APPLY" --literal-pathspecs add --pathspec-file-nul --pathspec-from-file='<snapshot-dir>/stage.z'
     fi
   fi
   ```

2. **Cross-check flagged local modifications before committing.**

   ```bash
   git -C "$APPLY" diff --cached --stat
   git -C "$APPLY" diff --cached --numstat
   ```

   Report each flagged file that lost lines. If the operator chose *apply and
   re-patch*, restore the patch in `$APPLY`, stage the repaired file and repeat
   the cross-check. Stop if the patch cannot be restored. Mention upstream
   trims separately and report when the preview flagged no files.

3. **Commit in the private checkout and publish to the selected local branch.**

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

   Run the following block with the verified landing checkout and the private
   directory from step 4. The repository's `scripts/land-tool-update.py` helper
   locks the landing index and prepares a Git transaction against the named
   branch and its expected parent. It applies Git's binary diff to the
   locked index and checkout, preserving unrelated changes. A pending Git
   operation, overlapping edit, occupied index lock, changed checkout or moved
   branch stops publication.

   ```bash
   set -eo pipefail
   fail() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
   [ "$APPLY" = '<snapshot-dir>/worktree' ] && [ "$APPLY" -ef "$(git -C "$APPLY" rev-parse --show-toplevel)" ] ||
     fail "Expected this update's private checkout."
   parent=$(cat '<snapshot-dir>/parent')
   land_branch=$(cat '<snapshot-dir>/branch')
   [ "$(git -C "$APPLY" rev-parse --verify HEAD)" = "$parent" ] &&
     [ "$(git -C "$APPLY" rev-parse --symbolic-full-name HEAD)" = HEAD ] ||
     fail "The staging checkout moved. Inspect $APPLY."
   [ -r '<snapshot-dir>/changed.z' ] || fail "Missing installer footprint."
   tree=$(git -C "$APPLY" write-tree)
   git -C "$APPLY" diff --name-only --no-renames --no-relative --ignore-submodules=none -z "$parent" "$tree" -- |
     LC_ALL=C sort -zu | cmp -s - '<snapshot-dir>/changed.z' ||
     fail "The staged paths differ from the installer footprint and nothing was committed."

   finish_checkout() {
     git -C "$LAND" -c status.showUntrackedFiles=all worktree remove "$APPLY" ||
       fail "Inspect remaining files in $APPLY."
     rm -f -- '<snapshot-dir>/branch' '<snapshot-dir>/parent' '<snapshot-dir>/stage.z' '<snapshot-dir>/changed.z'
     rmdir -- '<snapshot-dir>' || fail "Inspect remaining files in <snapshot-dir>."
   }
   if [ ! -s '<snapshot-dir>/changed.z' ]; then
     finish_checkout
     echo "already current"
     exit 0
   fi

   vacant=()
   if [ "$LAND_SHAPE" = default ]; then
     tmp="tooling/update-<tool>-<new>"
     if git -C "$LAND" show-ref --verify --quiet "refs/heads/$tmp"; then
       fail "Existing recovery branch '$tmp'. The update stays staged in $APPLY."
     fi
     vacant=(--vacant-branch "$tmp")
   fi

   # A hook can stage extra paths or write its own commit. Identify exactly one
   # reflog entry for this invocation and verify the parent and complete tree.
   marker=$(python3 -I -c 'import uuid; print(uuid.uuid4())')
   action="repo-update $marker"
   GIT_REFLOG_ACTION="$action" git -C "$APPLY" -c core.logAllRefUpdates=true commit -m "$MSG" ||
     fail "Commit refused. Inspect the staged update in $APPLY."
   entry=$(git -C "$APPLY" reflog show -2 --fixed-strings --grep-reflog="$action: " --format='%H %gs' HEAD)
   update=${entry%% *}
   [ "$entry" = "$update $action: $MSG" ] && [ "$(git -C "$APPLY" rev-parse HEAD)" = "$update" ] ||
     fail "Cannot identify this run's commit. Kept the history in $APPLY for inspection."
   actual_parent=$(git -C "$APPLY" show -s --format=%P "$update")
   [[ $actual_parent =~ ^[0-9a-f]+$ ]] || fail "Expected one parent. Inspect $APPLY."
   if [ "$actual_parent" != "$parent" ] || [ "$(git -C "$APPLY" rev-parse "$update^{tree}")" != "$tree" ]; then
     git -C "$APPLY" update-ref --no-deref -m 'repo: undo unverified update' HEAD "$actual_parent" "$update" ||
       fail "Could not undo $update in $APPLY. Inspect its history."
     fail "The private update commit $update was undone. Inspect $APPLY."
   fi

   if ! (cd "$LAND" && python3 -I '<this-repo>/scripts/land-tool-update.py' "$land_branch" "$parent" "$update" "${vacant[@]}"); then
     if [ "$LAND_SHAPE" = default ]; then
       git -C "$APPLY" branch --no-track -- "$tmp" "$update" ||
         echo "Could not create recovery branch '$tmp'. The commit is in $APPLY." >&2
     fi
     fail "Inspect $LAND and the verified update at $update in $APPLY before retrying."
   fi
   echo "Landed $update on '$land_branch'."
   finish_checkout
   ```

   On a refusal, inspect the landing checkout and the retained private commit.
   Once the destination is ready, retry the helper with the recorded branch,
   parent and update ID. If this attempt created a default recovery branch,
   verify its tip equals the update and omit `--vacant-branch` for that
   retry. A destination that has advanced needs a new run from its new tip. Remove a clean staging worktree only after confirming the landing.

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
