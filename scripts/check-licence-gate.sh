#!/usr/bin/env bash
# The licence gate: the two repository checks that keep pex's clean-room MIT
# boundary mechanical. CI runs both (.github/workflows/ci.yml); run a check by
# hand from anywhere inside the repository.
#
#   notice
#       Copyleft notice scan. Fails when a tracked file carries GPL, AGPL or
#       LGPL notice text.
#   spec-route [--base <ref>] [--head <ref>]
#       Fails a change that touches docs/specs/ and a path outside docs/specs/
#       and docs/sources.md.
#   spec-route-range --base <ref> --head <ref>
#       The spec-route check for a merge queue, which stacks pull requests on
#       one base: every first-parent commit in the range is checked against
#       its own first parent.
#   --self-test
#       Exercises both checks in a throwaway repository.
#
# Exit: 0 the check passed, 1 it failed, 2 it could not run.
set -euo pipefail

ME="${0##*/}"
SELF="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/${BASH_SOURCE[0]##*/}"

SPEC_DIR=docs/specs/
SOURCES_FILE=docs/sources.md

# Trees checked in as installed tooling rather than as pex's own code: Loom
# installs and resyncs them wholesale, so their contents are their upstream's.
VENDORED_TREES=(.loom .claude .codex .agents)

# Files that name the copyleft licences without being under them. Add an entry
# only with a reason a reviewer can check.
EXEMPT_FILES=(
  CONTRIBUTING.md               # the licence table names what is refused
  CLAUDE.md                     # the licence-boundary rule for coding agents
  docs/sources.md               # the sources register names each source's licence
  scripts/check-licence-gate.sh # the patterns and this list name the licences
)

# Notice text that marks a file as GPL, AGPL or LGPL; the match is
# case-insensitive. Every notice carries the title of its licence, whichever
# line break the header wraps it at. The acronym is matched as a word of its
# own, so short forms count too (GPL-2.0, LGPL-3.0-only, AGPLv3, "GNU GPL",
# COPYING.GPL) and an identifier such as GplChecker does not.
TITLE_PATTERN='General Public License'
ACRONYM_PATTERN='(^|[^A-Za-z0-9_])(A?GPL|LGPL)(v[0-9]|[^A-Za-z0-9_]|$)'

usage() {
  cat >&2 <<EOF
usage: $ME notice
       $ME spec-route [--base <ref>] [--head <ref>]
       $ME spec-route-range --base <ref> --head <ref>
       $ME --self-test

  notice             scan the tracked files for a GPL, AGPL or LGPL notice
  spec-route         the diff from the merge base of --base and --head (the
                     base branch and HEAD by default)
  spec-route-range   each first-parent commit from --base to --head, for a
                     merge queue
  --self-test        run both checks against planted fixtures

Exit: 0 passed, 1 failed, 2 could not run.
EOF
}

# enter_repo: moves to the top of the repository the caller is inside.
enter_repo() {
  local top
  top="$(git rev-parse --show-toplevel)" || {
    echo "$ME: not inside a git repository" >&2
    exit 2
  }
  cd "$top"
}

# default_base: the branch a change is proposed against.
default_base() {
  if git rev-parse -q --verify origin/main >/dev/null; then
    echo origin/main
  else
    echo main
  fi
}

# parse_refs <arguments>: fills BASE and HEAD from --base and --head.
parse_refs() {
  BASE=''
  HEAD=''
  while [ "$#" -gt 0 ]; do
    case "$1" in
      --base | --head) ;;
      *) echo "$ME: unknown argument: $1" >&2; exit 2 ;;
    esac
    if [ "$#" -lt 2 ]; then
      echo "$ME: $1 needs a ref" >&2
      exit 2
    fi
    case "$1" in
      --base) BASE="$2" ;;
      --head) HEAD="$2" ;;
    esac
    shift 2
  done
}

# notice_scan: fails when a tracked file outside the vendored trees and the
# exempt files carries a copyleft notice.
notice_scan() {
  local excludes=() tree file matches rc
  for tree in "${VENDORED_TREES[@]}"; do
    excludes+=(":(exclude,glob)$tree/**")
  done
  for file in "${EXEMPT_FILES[@]}"; do
    excludes+=(":(exclude)$file")
  done

  # git grep searches the tracked files, the set `git ls-files` prints, and
  # skips binary files (-I). It exits 0 when it finds a match and 1 when it
  # finds none.
  matches="$(
    git -c core.quotePath=false grep -n -i -I -E \
      -e "$TITLE_PATTERN" -e "$ACRONYM_PATTERN" -- . "${excludes[@]}"
  )" && rc=0 || rc=$?
  case $rc in
    0 | 1) ;;
    *)
      echo "$ME: git grep exited $rc" >&2
      return 2
      ;;
  esac

  if [ "$rc" -eq 0 ]; then
    # A specification names the licence of the source it was read from on the
    # Licence: field of the header it opens with (docs/specs/README.md), and
    # the spec route exists only for copyleft sources, so that field names a
    # copyleft licence. The field names a licence without carrying one, so a
    # match on that line is dropped; the rest of the file is scanned.
    matches="$(
      printf '%s\n' "$matches" | awk '
        tolower($0) ~ /^docs\/specs\/[^:]+:[0-9]+:[[:space:]]*licen[cs]e[[:space:]]*:/ { next }
        { print }
      '
    )"
  fi

  if [ -z "$matches" ]; then
    echo "$ME: no GPL, AGPL or LGPL notice in tracked files"
    return 0
  fi

  {
    echo "$ME: GPL, AGPL or LGPL notice text in tracked files:"
    printf '%s\n' "$matches" | sed 's/^/  /'
    cat <<EOF

pex is MIT-licensed and written from scratch (CONTRIBUTING.md, "The one hard
rule"). Remove the notice, or the file. A file that may name the licences
without being under them belongs in EXEMPT_FILES in $ME, with a reason a
reviewer can check.
EOF
  } >&2
  return 1
}

# spec_route_check <base> <head>: the spec-route rule on one diff, from the
# merge base of the two refs to the head.
spec_route_check() {
  local base="$1" head="$2" ref merge_base changed path spec_touched=0
  local outside=()
  for ref in "$base" "$head"; do
    git rev-parse -q --verify "$ref^{commit}" >/dev/null 2>&1 || {
      echo "$ME: not a commit: $ref" >&2
      return 2
    }
  done
  merge_base="$(git merge-base "$base" "$head")" || {
    echo "$ME: no merge base for $base and $head" >&2
    return 2
  }
  # --no-renames reports a move as the deletion of the old path and the
  # addition of the new one, so both sides of it are checked.
  changed="$(
    git -c core.quotePath=false diff --name-only --no-renames "$merge_base" "$head"
  )" || return 2
  if [ -n "$changed" ]; then
    while IFS= read -r path; do
      case "$path" in
        "$SPEC_DIR"*) spec_touched=1 ;;
        "$SOURCES_FILE") ;;
        *) outside+=("$path") ;;
      esac
    done <<<"$changed"
  fi

  if [ "$spec_touched" -eq 0 ]; then
    echo "$ME: $base..$head touches nothing under $SPEC_DIR"
    return 0
  fi
  if [ "${#outside[@]}" -eq 0 ]; then
    echo "$ME: a spec change: it stays under $SPEC_DIR and in $SOURCES_FILE"
    return 0
  fi

  {
    echo "$ME: this change touches $SPEC_DIR and paths outside it:"
    printf '  %s\n' "${outside[@]}"
    cat <<EOF

The spec route keeps a reading session's change to $SPEC_DIR and
$SOURCES_FILE (CONTRIBUTING.md, "The spec route for copyleft sources"): a
session that has opened copyleft source writes no engine code. Split the
change; the engine part is its own pull request.
EOF
  } >&2
  return 1
}

# spec_route_range <base> <head>: the spec-route rule on each first-parent
# commit from base to head. The rule is about one pull request, and a merge
# queue stacks several on its base, so the range as one diff would fail a
# specification queued beside an engine change.
spec_route_range() {
  local base="$1" head="$2" ref commits commit rc status=0
  for ref in "$base" "$head"; do
    git rev-parse -q --verify "$ref^{commit}" >/dev/null 2>&1 || {
      echo "$ME: not a commit: $ref" >&2
      return 2
    }
  done
  commits="$(git rev-list --first-parent --reverse "$base..$head")" || return 2
  if [ -z "$commits" ]; then
    echo "$ME: no commits between $base and $head" >&2
    return 2
  fi
  while IFS= read -r commit; do
    echo "$ME: checking $commit against its first parent"
    rc=0
    spec_route_check "$commit^1" "$commit" || rc=$?
    if [ "$rc" -gt 1 ]; then
      return "$rc"
    fi
    if [ "$rc" -eq 1 ]; then
      status=1
    fi
  done <<<"$commits"
  return "$status"
}

# self_test: builds a throwaway repository, plants notices and spec-route
# changes in it and asserts the exit code of this script for each.
self_test() {
  local repo pass=0 fail=0 tree header
  # Not local: the EXIT trap runs after this function has returned.
  scratch="$(mktemp -d)" || return 2
  # The scratch directory goes when the script exits, however it exits.
  trap 'rm -rf "$scratch"' EXIT
  repo="$scratch/repo"

  git init -q -b main "$repo"
  git -C "$repo" config user.name "pex licence gate self-test"
  git -C "$repo" config user.email "pex-self-test@localhost"
  git -C "$repo" config commit.gpgsign false

  # write <path>: the content arrives on stdin.
  write() {
    mkdir -p "$repo/$(dirname "$1")"
    cat > "$repo/$1"
  }
  # stage <message>: records the tree as it stands.
  stage() {
    git -C "$repo" add -A -f
    git -C "$repo" commit -q -m "$1"
  }
  # record <name> <want-exit> <got-exit> <output> [<path the output names>]
  record() {
    local name="$1" want="$2" got="$3" output="$4" named="${5:-}"
    if [ "$got" -eq "$want" ] && [[ -z "$named" || "$output" == *"$named"* ]]; then
      pass=$((pass + 1))
      echo "ok   $name"
    else
      fail=$((fail + 1))
      echo "FAIL $name: expected exit $want${named:+ naming $named}, got $got"
      printf '%s\n' "$output" | sed 's/^/     | /'
    fi
  }
  # expect_ok <name> <argument...>: the check passes.
  expect_ok() {
    local name="$1" got=0 output
    shift
    output="$(cd "$repo" && bash "$SELF" "$@" 2>&1)" && got=0 || got=$?
    record "$name" 0 "$got" "$output"
  }
  # expect_fail <name> <path the output names> <argument...>: the check fails.
  expect_fail() {
    local name="$1" named="$2" got=0 output
    shift 2
    output="$(cd "$repo" && bash "$SELF" "$@" 2>&1)" && got=0 || got=$?
    record "$name" 1 "$got" "$output" "$named"
  }
  # expect_err <name> <argument...>: the check cannot run.
  expect_err() {
    local name="$1" got=0 output
    shift
    output="$(cd "$repo" && bash "$SELF" "$@" 2>&1)" && got=0 || got=$?
    record "$name" 2 "$got" "$output"
  }
  # branch <name>: a new branch at main, checked out.
  branch() {
    git -C "$repo" checkout -q -b "$1" main
  }
  write_spec() {
    write docs/specs/foo.md <<'EOF'
Source:    Example Extractor, https://example.invalid/extractor
Revision:  v1.0
Licence:   GPL-2.0
Read on:   2026-12-15
Scope:     Via resistance
EOF
  }
  write_sources() {
    write docs/sources.md <<'EOF'
| Source | Licence | Access |
|---|---|---|
| Example Extractor | GPL-2.0 | spec route only |
EOF
  }
  # write_engine_change <marker>: a change to the engine crate.
  write_engine_change() {
    write pex/src/lib.rs <<EOF
// SPDX-License-Identifier: MIT
//! pex placeholder: change $1 outside docs/specs/.
EOF
  }

  # --- the copyleft notice scan ---------------------------------------------

  write LICENSE <<'EOF'
MIT License

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction.
EOF
  write CONTRIBUTING.md <<'EOF'
# Contributing

| Source | Licence | Rule |
|---|---|---|
| Published literature | n/a | Read freely |
| FasterCap, FastCap2, or any GPL/LGPL extractor | GPL / LGPL | External black-box execution only |

## The spec route for copyleft sources

1. **A spec issue names the source** (`Spec: ...`) with project, commit/tag, and licence.
2. **The reading session writes only `docs/specs/` and `docs/sources.md`** — zero engine code or tests.
EOF
  write CLAUDE.md <<'EOF'
# Working in pex

- **Licence boundary.** Never copy or translate code from another extractor.
  GPL tool source may only be inspected under a dedicated `Spec:` issue.
EOF
  write Cargo.toml <<'EOF'
[workspace]
resolver = "2"
members = ["pex"]
EOF
  write pex/src/lib.rs <<'EOF'
// SPDX-License-Identifier: MIT
//! `pex` — placeholder.
EOF
  write pex/README.md <<'EOF'
# pex

From-scratch MIT Rust extraction engine.
EOF
  stage seed
  expect_ok 'a tree of permissively licensed files passes' notice

  for tree in "${VENDORED_TREES[@]}"; do
    write "$tree/probe.txt" <<'EOF'
It under the terms of the GNU General Public License as published by
the Free Software Foundation.
EOF
    stage "vendored $tree"
    expect_ok "a vendored tree ($tree) is outside the scan" notice
  done

  write docs/specs/README.md <<'EOF'
# Specifications

A specification starts with a header:

```
Source:    <project and URL>
Licence:   <licence of the source>
```
EOF
  write_spec
  write_sources
  stage specification
  expect_ok "a specification's Licence: field and the sources register may name the licence" notice

  cat >>"$repo/docs/specs/foo.md" <<'EOF'

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.
EOF
  stage notice in a specification
  expect_fail 'a notice in the body of a specification is not exempt' docs/specs/foo.md notice
  write_spec
  stage specification restored

  write pex/src/planted.rs <<'EOF'
/*
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * (at your option) any later version.
 */
EOF
  stage 'planted notice'
  expect_fail 'a planted GPL header fails the scan' pex/src/planted.rs notice

  for header in \
    '// SPDX-License-Identifier: LGPL-3.0-only' \
    '// Licensed under the GNU Affero General Public License, version 3.' \
    '// AGPLv3'; do
    write pex/src/planted.rs <<<"$header"
    stage 'planted notice'
    expect_fail "a planted notice fails the scan: $header" pex/src/planted.rs notice
  done
  rm "$repo/pex/src/planted.rs"
  stage 'notice removed'
  expect_ok 'removing the notice clears the scan' notice

  write pex/src/untracked.rs <<'EOF'
// It under the terms of the GNU General Public License as published by
// the Free Software Foundation.
EOF
  expect_ok 'an untracked file is not scanned' notice
  rm "$repo/pex/src/untracked.rs"

  # --- the spec-route check --------------------------------------------------
  # main is the base every branch below grows from, so it carries no spec.
  git -C "$repo" rm -q docs/specs/foo.md docs/sources.md
  stage specification withdrawn

  branch spec-only
  write_spec
  write_sources
  stage 'a specification and its source row'
  expect_ok 'docs/specs/foo.md with docs/sources.md passes' spec-route --base main --head spec-only
  expect_ok 'the base and head default to the base branch and HEAD' spec-route

  branch spec-and-code
  write_spec
  write_engine_change one
  stage 'a specification with engine code'
  expect_fail 'docs/specs/foo.md with pex/src/lib.rs fails' pex/src/lib.rs spec-route --base main --head spec-and-code

  branch code-only
  write_engine_change one
  stage 'engine code only'
  expect_ok 'a change outside docs/specs/ passes' spec-route --base main --head code-only

  branch spec-source-and-code
  write_spec
  write_sources
  write_engine_change one
  stage 'a specification, its source row and engine code'
  expect_fail 'docs/sources.md does not buy a path outside docs/specs/' pex/src/lib.rs spec-route --base main --head spec-source-and-code

  branch moved-into-specs
  mkdir -p "$repo/docs/specs"
  git -C "$repo" mv pex/README.md docs/specs/moved.md
  stage 'a move into docs/specs/'
  expect_fail 'a move into docs/specs/ counts on both sides' pex/README.md spec-route --base main --head moved-into-specs

  expect_err 'an unknown ref cannot be checked, so it is not a pass' spec-route --base no-such-ref --head main

  # --- the spec-route check on a merge group ---------------------------------

  branch stacked
  write_spec
  stage 'specification'
  write_engine_change one
  stage 'engine'
  expect_ok 'a range that stacks a spec commit and a code commit passes' spec-route-range --base main --head stacked
  expect_fail 'the same range as one diff fails: one change, both sides' pex/src/lib.rs spec-route --base main --head stacked
  write docs/specs/bar.md <<'EOF'
Source:    Example Extractor, https://example.invalid/extractor
Licence:   GPL-2.0
Scope:     Pad resistance
EOF
  write_engine_change two
  stage 'a mixed commit'
  expect_fail 'a stacked range fails when one commit mixes both sides' pex/src/lib.rs spec-route-range --base main --head stacked
  expect_err 'an empty range cannot be checked, so it is not a pass' spec-route-range --base main --head main

  # --- the command line ------------------------------------------------------

  expect_err 'no command prints the usage'
  expect_err 'an unknown command prints the usage' bogus

  echo "$ME: self-test: $pass passed, $fail failed"
  [ "$fail" -eq 0 ]
}

command="${1:-}"
if [ -z "$command" ]; then
  usage
  exit 2
fi
shift

case "$command" in
  notice)
    [ "$#" -eq 0 ] || { usage; exit 2; }
    enter_repo
    notice_scan
    ;;
  spec-route)
    parse_refs "$@"
    enter_repo
    [ -n "$HEAD" ] || HEAD=HEAD
    [ -n "$BASE" ] || BASE="$(default_base)"
    spec_route_check "$BASE" "$HEAD"
    ;;
  spec-route-range)
    parse_refs "$@"
    enter_repo
    if [ -z "$BASE" ] || [ -z "$HEAD" ]; then
      echo "$ME: spec-route-range needs --base and --head" >&2
      exit 2
    fi
    spec_route_range "$BASE" "$HEAD"
    ;;
  --self-test)
    [ "$#" -eq 0 ] || { usage; exit 2; }
    self_test
    ;;
  *)
    echo "$ME: unknown command: $command" >&2
    usage
    exit 2
    ;;
esac
