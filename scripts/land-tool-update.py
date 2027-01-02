"""Fast-forward a named local branch and its checked-out files to a verified tool update."""

import argparse
from contextlib import contextmanager
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def git(*args, **kwargs):
    return subprocess.run(["git", *args], check=True, **kwargs)


def value(*args):
    return git(*args, stdout=subprocess.PIPE, text=True).stdout.rstrip("\n")


def changed_paths(*revisions, cached=False, env=None):
    args = ["diff", "--name-only", "--no-renames", "--no-relative", "--ignore-submodules=none", "-z"]
    if cached:
        args.append("--cached")
    output = git(*args, *revisions, "--", stdout=subprocess.PIPE, env=env).stdout
    return {Path(os.fsdecode(name)) for name in output.split(b"\0") if name}


def check_directory_replacements(paths):
    # git apply can discover a non-empty directory only after writing other
    # files. Check for untracked descendants (including ignored files) first.
    for path in paths:
        if path.is_dir() and not path.is_symlink():
            others = git("--literal-pathspecs", "ls-files", "--others", "-z", "--", path,
                         stdout=subprocess.PIPE).stdout
            if others:
                raise RuntimeError(f"Local files occupy the update path {str(path)!r}")
        for directory in path.parents:
            if directory.is_symlink() or (directory.exists() and not directory.is_dir()):
                if directory not in paths:
                    raise RuntimeError(f"Local path {str(directory)!r} obstructs {str(path)!r}")


@contextmanager
def prepared_update(ref, parent, update, vacant_ref):
    # Preparing a checked-out branch update locks both its ref and this worktree's
    # HEAD reflog. EOF aborts a prepared transaction if validation or checkout fails.
    with subprocess.Popen(
        ["git", "update-ref", "--no-deref", "-m", "repo: land tool update", "--stdin"],
        stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True,
    ) as txn:
        def command(name, edits=""):
            txn.stdin.write(edits + name + "\n")
            txn.stdin.flush()
            if txn.stdout.readline() != f"{name}: ok\n":
                raise RuntimeError(f"Git refused to {name} the update to {ref}")

        try:
            command("start")
            edits = f"update {ref} {update} {parent}\n"
            if vacant_ref:
                edits += f"verify {vacant_ref} {'0' * len(parent)}\n"
            command("prepare", edits)
            yield
            command("commit")
        finally:
            txn.stdin.close()


def publish(branch, parent, update, vacant_branch):
    os.chdir(value("rev-parse", "--show-toplevel"))
    ref = f"refs/heads/{branch}"
    git("check-ref-format", ref)
    vacant_ref = f"refs/heads/{vacant_branch}" if vacant_branch else None
    if vacant_ref:
        git("check-ref-format", vacant_ref)
    # Resolve literal commit IDs before incorporating them in the transaction.
    if value("rev-parse", "--verify", "--end-of-options", f"{update}^{{commit}}") != update:
        raise ValueError("Expected the verified update commit ID")
    if value("show", "-s", "--format=%P", update) != parent:
        raise ValueError("The update must be a single child of the expected tip")

    gitdir = Path(value("rev-parse", "--absolute-git-dir"))
    index = Path(value("rev-parse", "--path-format=absolute", "--git-path", "index"))
    if index != gitdir / "index":
        raise RuntimeError("Landing requires the checkout's own index")
    lock = index.with_name(index.name + ".lock")
    # Use Git's own index lock name so ordinary switch, merge, add and commit
    # cannot start an index write during the named-ref transaction.
    target = lock.open("xb")
    published = False
    try:
        with target:
            with index.open("rb") as source:
                shutil.copyfileobj(source, target)
            shutil.copymode(index, lock)

        with prepared_update(ref, parent, update, vacant_ref):
            if value("symbolic-ref", "--no-recurse", "HEAD") != ref:
                raise RuntimeError(f"The landing checkout moved off {branch}")
            alias = subprocess.run(["git", "symbolic-ref", "-q", ref], stdout=subprocess.DEVNULL)
            if alias.returncode != 1:
                raise RuntimeError(f"Expected a direct branch ref at {ref}")
            for state in ("MERGE_HEAD", "CHERRY_PICK_HEAD", "REVERT_HEAD", "sequencer",
                          "rebase-merge", "rebase-apply", "BISECT_START", "MERGE_AUTOSTASH"):
                if (gitdir / state).exists():
                    raise RuntimeError(f"Pending Git operation in the landing checkout ({state})")
            touched = changed_paths(parent, update)
            dirty = changed_paths(parent, cached=True) | changed_paths()
            overlap = touched & dirty
            overlap.update(ancestor for path in touched for ancestor in path.parents if ancestor in dirty)
            overlap.update(ancestor for path in dirty for ancestor in path.parents if ancestor in touched)
            if overlap:
                raise RuntimeError(f"Update overlaps a local edit at {str(min(overlap))!r}")
            check_directory_replacements(touched)
            locked_env = {**os.environ, "GIT_INDEX_FILE": str(lock)}
            # Apply Git's exact binary patch to the locked index and worktree.
            # --index checks local content and refuses an existing file on an
            # added path, even when the user ignores it. Unrelated edits stay put.
            with tempfile.TemporaryFile() as patch:
                git("diff", "--binary", "--full-index", "--no-ext-diff", "--no-textconv",
                    "--no-renames", "--no-color", "--no-relative", "--submodule=short",
                    "--ignore-submodules=none", "--src-prefix=a/", "--dst-prefix=b/",
                    parent, update, "--", stdout=patch)
                patch.seek(0)
                git("-c", "apply.ignoreWhitespace=no", "apply", "-p1", "--index",
                    "--whitespace=nowarn", stdin=patch, env=locked_env)
            if touched & changed_paths(update, cached=True, env=locked_env):
                raise RuntimeError("The prepared index differs from the update on an installer path")
        published = True
        os.replace(lock, index)
    finally:
        if not published:
            lock.unlink(missing_ok=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("branch")
    parser.add_argument("parent")
    parser.add_argument("update")
    parser.add_argument("--vacant-branch")
    args = parser.parse_args()
    try:
        publish(args.branch, args.parent, args.update, args.vacant_branch)
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError) as error:
        sys.exit(f"Tool update stopped: {error}")
