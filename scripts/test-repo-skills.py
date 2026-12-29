"""Test the installed Repo Skills branch deletion, update landing and startup hooks."""

import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
import textwrap
import unittest


ROOT = Path(__file__).resolve().parents[1]
DELETION = ROOT / ".claude/skills/repo/references/branches-deletion.md"
BRANCHES = ROOT / ".claude/commands/repo/branches.md"
LANDING = ROOT / ".claude/skills/repo/references/update-tools-landing.md"
RESYNC = ROOT / ".claude/skills/repo/scripts/resync-installed.sh"
BRANCHES_COPIES = (BRANCHES, ROOT / ".agents/skills/repo-branches/SKILL.md")
REFERENCE_COPIES = (ROOT / ".claude/skills/repo/references", ROOT / ".agents/skills/repo/references")
DEFAULT_REF = "refs/heads/main"
TOPIC_REF = "refs/heads/topic"


def bash_block(path, heading=None):
    text = path.read_text(encoding="utf-8")
    if heading:
        text = text.split(heading, 1)[1]
    return text.split("```bash\n", 1)[1].split("\n```", 1)[0]


class RepoSkillsTest(unittest.TestCase):
    def setUp(self):
        self.repo = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        self.env = {key: value for key, value in os.environ.items() if not key.startswith("GIT_")}
        for key in ["BASH_ENV", "CDPATH", "LOOM_ROLE", "REPO_HANDOFF_SIBLING_ROOT"]:
            self.env.pop(key, None)
        self.env.update(
            GIT_CONFIG_GLOBAL=os.devnull,
            GIT_CONFIG_NOSYSTEM="1",
            GIT_AUTHOR_NAME="Fixture",
            GIT_AUTHOR_EMAIL="fixture@example.invalid",
            GIT_COMMITTER_NAME="Fixture",
            GIT_COMMITTER_EMAIL="fixture@example.invalid",
            branch="topic",
            default="main",
            REPO_PRUNE_WORKTREE_SCOPE=str(self.repo / ".git"),
        )
        self.git("init", "-q", "--initial-branch=main", "--template=")

    def run_command(self, *args, input_text=None, cwd=None, check=True):
        return subprocess.run(
            args,
            cwd=cwd or self.repo,
            env=self.env,
            input=input_text,
            text=True,
            capture_output=True,
            check=check,
            timeout=20,
        )

    def git(self, *args):
        return self.run_command("git", *args).stdout.strip()

    def reviewed_tips(self):
        resolver = bash_block(BRANCHES, "**Resolve both refs")
        return self.run_command("bash", input_text=resolver).stdout.split()

    def tree_check(self, path, arm, topic, default, cwd=None):
        block = bash_block(path, f"**Arm {arm} —")
        block = block.replace("<branch-sha>", topic).replace("<default-sha>", default)
        return self.run_command("bash", input_text=block, cwd=cwd, check=False)

    def squash_topic(self):
        self.git("commit", "-qm", "Base", "--allow-empty")
        self.base_sha = self.git("rev-parse", DEFAULT_REF)
        self.git("switch", "-qc", "topic")
        (self.repo / "change").write_text("Feature\n")
        self.git("add", "change")
        self.git("commit", "-qm", "Topic")
        self.git("switch", "-q", "main")
        self.git("merge", "-q", "--squash", "topic")
        self.git("commit", "-qm", "Squash topic")
        topic_sha, default_sha = self.reviewed_tips()
        self.assertNotEqual(topic_sha, default_sha)
        self.tree_check(BRANCHES, 1, topic_sha, default_sha).check_returncode()
        return topic_sha, default_sha

    def prune(self, topic_sha, default_sha, *, flag="-D", source="local", setup=""):
        block = bash_block(DELETION)
        if source == "local":
            record = bash_block(BRANCHES, "For a local check (5a or 5b arms 1–3)")
            block = self.run_command("bash", input_text=record).stdout + block
        for name, value in {
            "branch-sha": topic_sha,
            "default-sha": default_sha,
            "delete-flag": flag,
            "proof-source": source,
        }.items():
            block = block.replace(f"<{name}>", value)
        return self.run_command("bash", input_text=f"{setup}\n{block}", check=False)

    def test_moved_default_invalidates_squash_verdict(self):
        topic_sha, default_sha = self.squash_topic()
        self.git("update-ref", DEFAULT_REF, self.base_sha, default_sha)
        result = self.prune(topic_sha, default_sha)
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn("KEEP topic", result.stderr)
        self.assertEqual(self.git("rev-parse", TOPIC_REF), topic_sha)

    def test_default_is_verified_in_the_deleting_transaction(self):
        topic_sha, default_sha = self.squash_topic()
        setup = f'''git() {{
          if [[ "$1 $2 $3" == "update-ref -m repo: prune branch" ]]; then
            command git update-ref {DEFAULT_REF} {self.base_sha} {default_sha} || return
          fi
          command git "$@"
        }}'''
        result = self.prune(topic_sha, default_sha, setup=setup)
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn("KEEP topic", result.stderr)
        self.assertEqual(self.git("rev-parse", DEFAULT_REF), self.base_sha)
        self.assertEqual(self.git("rev-parse", TOPIC_REF), topic_sha)

    def test_unchanged_default_permits_squash_prune(self):
        topic_sha, default_sha = self.squash_topic()
        result = self.prune(topic_sha, default_sha)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("DELETED topic", result.stdout)
        self.assertEqual(self.git("for-each-ref", "--format=%(refname)", TOPIC_REF), "")

    def test_local_verdict_requires_the_reviewed_default(self):
        topic_sha, _ = self.squash_topic()
        result = self.prune(topic_sha, "<default-sha>")
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn("KEEP topic", result.stderr)
        self.assertEqual(self.git("rev-parse", TOPIC_REF), topic_sha)

    def test_ordinary_prune_when_head_points_to_the_default(self):
        self.git("commit", "-qm", "Base", "--allow-empty")
        self.git("branch", "topic")
        topic_sha, default_sha = self.reviewed_tips()
        result = self.prune(topic_sha, default_sha, flag="-d")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("DELETED topic", result.stdout)

    def test_forge_verdict_can_prune_without_a_default_pin(self):
        topic_sha, default_sha = self.squash_topic()
        self.git("update-ref", DEFAULT_REF, self.base_sha, default_sha)
        result = self.prune(topic_sha, "<default-sha>", source="forge")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("DELETED topic", result.stdout)

    def test_default_name_with_an_apostrophe(self):
        self.git("commit", "-qm", "Base", "--allow-empty")
        self.git("branch", "-m", "team's-main")
        self.git("branch", "topic")
        self.env["default"] = "team's-main"
        topic_sha, default_sha = self.reviewed_tips()
        result = self.prune(topic_sha, default_sha)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("DELETED topic", result.stdout)

    def landing_source(self, marker):
        blocks = re.findall(r"```bash\n(.*?)\n *```", LANDING.read_text(encoding="utf-8"), re.S)
        (block,) = [block for block in blocks if marker in block]
        return textwrap.dedent(block)

    def landing_block(self, snapshot, marker, setup=""):
        block = self.landing_source(marker).replace("<snapshot-dir>", str(snapshot))
        block = block.replace("<tool>", "repo").replace("<new>", "0.31.11")
        block = block.replace("<this-repo>", str(ROOT))
        return self.run_command("bash", input_text=setup + "\n" + block, check=False)

    def landing_run(self, shape="default", loom_output=False, files=None, linked=False):
        """Run the published preparation block before any installer writes."""
        land = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        self.git("-C", str(land), "init", "-q", "--initial-branch=main", "--template=")
        for name, content in (files or {}).items():
            path = land / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(content)
            if name.endswith(".sh"):
                path.chmod(0o755)
            self.git("-C", str(land), "add", "--", name)
        self.git("-C", str(land), "commit", "-qm", "Base", "--allow-empty")
        branch = {"default": "main", "feature": "feature/topic", "tooling": "tooling/update-repo"}[shape]
        if linked:
            worktree = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve() / "linked"
            self.git("-C", str(land), "worktree", "add", "-qb", branch, str(worktree))
            land = worktree
        elif branch != "main":
            self.git("-C", str(land), "switch", "-qc", branch)
        self.env["LAND"] = str(land)
        snapshot = Path(self.run_command("bash", input_text=self.landing_source("mktemp -d")).stdout.strip())
        apply = snapshot / "worktree"
        self.env.update(LAND=str(land), APPLY=str(apply), DEFAULT="main", CUR=branch, BRANCH=branch,
                        LAND_SHAPE=shape, MSG="Update", LOOM_OUTPUT=str(int(loom_output)))
        self.landing_block(snapshot, "worktree add --detach").check_returncode()
        if loom_output:
            # Loom creates its --output checkout at --base and reports an allowlist.
            parent = (snapshot / "parent").read_text().strip()
            self.git("-C", str(land), "worktree", "add", "-q", "--detach", str(apply), parent)
        return land, apply, snapshot

    def prepare_landing(self, shape, staged=False):
        land, apply, snapshot = self.landing_run(shape, loom_output=staged)
        (apply / "helper").write_text("Update\n")
        if staged:
            self.git("-C", str(apply), "add", "helper")
        self.landing_block(snapshot, "paths=(").check_returncode()
        return land, apply, snapshot

    def publish(self, snapshot, setup=""):
        return self.landing_block(snapshot, "GIT_REFLOG_ACTION=", setup)

    def test_overlapping_updates_keep_private_footprints(self):
        runs = []
        for files in (["shared-helper", "release-metadata"], ["shared-helper"]):
            land, apply, snapshot = self.landing_run()
            for name in files:
                (apply / name).write_text("Update\n")
            runs.append((land, apply, snapshot, files))
        self.assertNotEqual(runs[0][2], runs[1][2])
        for land, apply, snapshot, _ in runs:
            self.env.update(LAND=str(land), APPLY=str(apply))
            self.landing_block(snapshot, "paths=(").check_returncode()
        for land, apply, snapshot, files in runs:
            self.env.update(LAND=str(land), APPLY=str(apply))
            self.publish(snapshot).check_returncode()
            committed = self.git("-C", str(land), "show", "--format=", "--name-only", "main")
            self.assertEqual(sorted(committed.split()), sorted(files))

    def test_landing_refuses_a_commit_that_differs_from_the_footprint(self):
        for shape in ("default", "feature", "tooling"):
            with self.subTest(shape=shape):
                land, _, snapshot = self.prepare_landing(shape)
                base = self.git("-C", str(land), "rev-parse", "HEAD")
                (snapshot / "changed.z").write_bytes(b"helper\0release-metadata\0")
                result = self.publish(snapshot)
                self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertIn("nothing was committed", result.stderr)
                self.assertEqual(self.git("-C", str(land), "rev-parse", "HEAD"), base)

    def test_patch_equivalence_gives_no_verdict_across_a_merge(self):
        def commit(name, content):
            (self.repo / name).write_text(content)
            self.git("add", name)
            self.git("commit", "-qm", f"{name} {content.strip()}")

        def resolve(branch, content):
            self.git("switch", "-q", branch)
            self.git("merge", "-q", "--no-ff", "--no-commit", "side")
            commit("shared", content)

        commit("shared", "base\n")
        self.git("switch", "-qc", "side")
        commit("shared", "side\n")
        self.git("switch", "-q", "main")
        self.git("switch", "-qc", "topic")
        commit("feature", "ordinary\n")
        self.git("switch", "-q", "main")
        commit("other", "main only\n")
        self.git("cherry-pick", "topic")
        resolve("topic", "topic resolution\n")
        resolve("main", "main resolution\n")
        topic_sha, default_sha = self.reviewed_tips()
        cherry = self.git("cherry", default_sha, topic_sha).splitlines()
        self.assertTrue(cherry and all(line.startswith("- ") for line in cherry), cherry)
        for path in BRANCHES_COPIES:
            with self.subTest(path=path):
                result = self.tree_check(path, 3, topic_sha, default_sha)
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(result.stdout, "")

    def test_whitespace_patch_equivalence_preserves_the_only_topic_ref(self):
        data = self.repo / "state"
        data.write_text("idle\n")
        self.git("add", "state")
        self.git("commit", "-qm", "Base")
        self.git("switch", "-qc", "topic")
        data.write_text("data out\n")
        self.git("commit", "-qam", "Topic change")
        self.git("switch", "-q", "main")
        data.write_text("dataout\n")
        self.git("commit", "-qam", "Different main change")
        topic, default = self.reviewed_tips()
        self.assertEqual(self.git("cherry", default, topic), f"- {topic}")
        for path in BRANCHES_COPIES:
            with self.subTest(path=path):
                for arm in (1, 2, 3):
                    proof = self.tree_check(path, arm, topic, default)
                    self.assertNotEqual(proof.returncode, 0, f"arm {arm} authorized deletion")
                self.assertEqual(self.git("for-each-ref", "--contains", topic, "--format=%(refname)"), TOPIC_REF)

    def assert_only_topic_ref_kept(self, topic, default, cwd=None):
        for path in BRANCHES_COPIES:
            for arm in (1, 2, 3):
                with self.subTest(path=path, arm=arm):
                    self.assertNotEqual(self.tree_check(path, arm, topic, default, cwd).returncode, 0)
        self.assertEqual(self.git("for-each-ref", "--contains", topic, "--format=%(refname)"), TOPIC_REF)

    def test_merge_driver_cannot_prove_that_a_conflict_landed(self):
        self.git("config", "merge.keep-current.driver", "true")
        (self.repo / ".gitattributes").write_text("state merge=keep-current\n")
        (self.repo / "state").write_text("base\n")
        self.git("add", ".gitattributes", "state")
        self.git("commit", "-qm", "Base")
        self.git("switch", "-qc", "topic")
        (self.repo / "state").write_text("topic-only\n")
        self.git("commit", "-qam", "Topic")
        self.git("switch", "-q", "main")
        (self.repo / "state").write_text("main-only\n")
        self.git("commit", "-qam", "Main")
        topic, default = self.reviewed_tips()
        self.assertEqual(self.git("merge-tree", "--write-tree", default, topic),
                         self.git("rev-parse", f"{default}^{{tree}}"))
        self.assert_only_topic_ref_kept(topic, default)

    def test_pruning_from_a_subdirectory_compares_the_whole_tree(self):
        docs = self.repo / "docs"
        docs.mkdir()
        (docs / "guide").write_text("Shared\n")
        self.git("add", "docs")
        self.git("commit", "-qm", "Base")
        self.git("switch", "-qc", "topic")
        (self.repo / "outside").write_text("Only copy\n")
        self.git("add", "outside")
        self.git("commit", "-qm", "Topic")
        self.git("switch", "-q", "main")
        self.git("config", "diff.relative", "true")
        topic, default = self.reviewed_tips()
        self.run_command("git", "diff", "--quiet", default, topic, cwd=docs)
        self.assert_only_topic_ref_kept(topic, default, docs)

    def test_pruning_compares_gitlink_object_ids(self):
        self.git("commit", "-qm", "Library v1", "--allow-empty")
        v1 = self.git("rev-parse", "HEAD")
        self.git("commit", "-qm", "Library v2", "--allow-empty")
        v2 = self.git("rev-parse", "HEAD")
        self.git("update-index", "--add", "--cacheinfo", f"160000,{v1},library")
        self.git("commit", "-qm", "Pin library v1")
        self.git("switch", "-qc", "topic")
        self.git("update-index", "--cacheinfo", f"160000,{v2},library")
        self.git("commit", "-qm", "Pin library v2")
        self.git("switch", "-q", "main")
        self.git("config", "diff.ignoreSubmodules", "all")
        topic, default = self.reviewed_tips()
        self.git("diff", "--quiet", default, topic)
        self.assert_only_topic_ref_kept(topic, default)

    def test_containment_accepts_squash_among_unrelated_default_changes(self):
        topic, _ = self.squash_topic()
        (self.repo / "unrelated").write_text("Main only\n")
        self.git("add", "unrelated")
        self.git("commit", "-qm", "Main advances")
        default = self.git("rev-parse", "HEAD")
        for path in BRANCHES_COPIES:
            self.tree_check(path, 1, topic, default).check_returncode()
            self.assertNotEqual(self.tree_check(path, 2, topic, default).returncode, 0)

    def test_historical_tree_match_recognizes_a_squash_after_a_later_edit(self):
        topic, _ = self.squash_topic()
        (self.repo / "change").write_text("Later edit\n")
        self.git("commit", "-qam", "Edit after squash")
        default = self.git("rev-parse", DEFAULT_REF)
        for path in BRANCHES_COPIES:
            with self.subTest(path=path):
                for arm in (1, 2):
                    self.assertNotEqual(self.tree_check(path, arm, topic, default).returncode, 0)
                self.tree_check(path, 3, topic, default).check_returncode()
        self.prune(topic, default).check_returncode()

    def test_preview_names_every_overwritten_file(self):
        report = re.search(r"^report\(\) \{.*?^\}", RESYNC.read_text(encoding="utf-8"), re.S | re.M)[0]
        preview = f'''say() {{ printf '%s\\n' "$*"; }}; GREEN= NC=
        {report}
        report "would sync" "" .claude/commands/repo/audit.md
        report "would sync" "" scripts/tool.sh "execute bit missing"
        report "would update" "" roles/guide.md
        report "would add" "" new.md
        exit 2'''
        script = self.repo / "preview.sh"
        script.write_text(preview)
        self.env["RESYNC_DIR"] = str(self.repo)
        for references in REFERENCE_COPIES:
            with self.subTest(references=references):
                text = (references / "update-tools-update.md").read_text(encoding="utf-8")
                blocks = re.findall(r"```bash\n(.*?)\n *```", text, re.S)
                (block,) = [block for block in blocks if "--dry-run )" in block]
                block = textwrap.dedent(block).replace("/tmp/", f"{self.repo}/")
                setup = f'RESYNC=(bash "{script}")\n'
                self.run_command("bash", input_text=setup + block)
                self.assertEqual(
                    (self.repo / "update-tools-would-update.txt").read_text().splitlines(),
                    [".claude/commands/repo/audit.md", "scripts/tool.sh", "roles/guide.md"],
                )

    def install_widening_hook(self, land):
        hook = land / ".git/hooks/pre-commit"
        hook.parent.mkdir(exist_ok=True)
        hook.write_text("#!/bin/sh\necho record > release-record\ngit add release-record\n")
        hook.chmod(0o755)

    def test_landing_undoes_a_commit_that_a_hook_widened(self):
        for shape, staged in (("default", False), ("feature", False), ("tooling", False), ("tooling", True)):
            with self.subTest(shape=shape, staged=staged):
                land, apply, snapshot = self.prepare_landing(shape, staged)
                base = self.git("-C", str(land), "rev-parse", "HEAD")
                self.install_widening_hook(land)
                result = self.publish(snapshot)
                self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
                self.assertIn("was undone", result.stderr)
                self.assertEqual(self.git("-C", str(land), "rev-parse", "main"), base)
                self.assertEqual(self.git("-C", str(apply), "rev-parse", "HEAD"), base)
                self.assertTrue((apply / "helper").exists())

    def test_default_landing_keeps_a_pre_existing_temporary_branch(self):
        land, apply, snapshot = self.prepare_landing("default")
        temp_branch = "tooling/update-repo-0.31.11"
        self.git("-C", str(land), "branch", temp_branch)
        base = self.git("-C", str(land), "rev-parse", "HEAD")
        result = self.publish(snapshot)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertEqual(self.git("-C", str(land), "branch", "--show-current"), "main")
        for ref in ("main", temp_branch):
            self.assertEqual(self.git("-C", str(land), "rev-parse", ref), base)
        self.assertEqual(self.git("-C", str(apply), "diff", "--cached", "--name-only"), "helper")

    def test_landing_preserves_a_concurrent_editor_commit(self):
        for shape in ("feature", "tooling"):
            for when in ("before", "after", "rollback"):
                with self.subTest(shape=shape, when=when):
                    land, apply, snapshot = self.prepare_landing(shape)
                    base = self.git("-C", str(land), "rev-parse", "HEAD")
                    # Schedule an ordinary editor commit before/after git commit or
                    # between the recipe's verification and its rollback transaction.
                    if when == "rollback":
                        self.install_widening_hook(land)
                    setup = '''editor_commit() {
                      echo note > "$LAND/notes"
                      command git -C "$LAND" add notes &&
                        env -u GIT_REFLOG_ACTION git -C "$LAND" commit --only -qm "Editor" -- notes &&
                        command git -C "$LAND" rev-parse HEAD > "$LAND/.git/editor-tip"
                    }
                    git() {
                      if [[ " $* " == *" commit -m "* ]]; then
                        if [[ $when = before ]]; then editor_commit || return 1; fi
                        command git "$@" || return 1
                        if [[ $when = after ]]; then editor_commit || return 1; fi
                      else
                        if [[ $when = rollback && " $* " == *" update-ref "* ]]; then editor_commit || return 1; fi
                        command git "$@"
                      fi
                    }'''
                    self.env["when"] = when
                    result = self.publish(snapshot, setup)
                    editor = (land / ".git/editor-tip").read_text().strip()
                    self.assertEqual(self.git("-C", str(land), "show", f"{editor}:notes"), "note")
                    self.assertNotEqual(result.returncode, 0, result.stdout)
                    self.assertEqual(self.git("-C", str(land), "rev-parse", self.env["BRANCH"]), editor)
                    # Publication can never use the editor's commit as the
                    # update's parent or transiently put the update on its branch.
                    self.assertEqual(self.git("-C", str(land), "rev-parse", "HEAD^"), base)
                    self.assertEqual(self.git("-C", str(land), "ls-tree", "HEAD", "helper"), "")
                    if when == "rollback":
                        self.assertIn("was undone", result.stderr)
                        self.assertEqual(self.git("-C", str(apply), "rev-parse", "HEAD"), base)
                    else:
                        self.assertEqual(self.git("-C", str(apply), "show", "HEAD:helper"), "Update")
                        self.assertEqual(self.git("-C", str(apply), "rev-parse", "HEAD^"), base)

    def test_landing_keeps_an_ambiguous_post_commit_hook_write(self):
        land, apply, snapshot = self.prepare_landing("feature")
        hook = land / ".git/hooks/post-commit"
        hook.parent.mkdir(exist_ok=True)
        hook.write_text(
            "#!/bin/sh\n"
            "test -e notes && exit 0\n"
            "echo record > notes\n"
            'git add notes && git commit -qm "$MSG"\n'
        )
        hook.chmod(0o755)
        result = self.publish(snapshot)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn("Kept the history", result.stderr)
        self.assertEqual(self.git("-C", str(apply), "show", "HEAD:notes"), "record")
        self.assertEqual(self.git("-C", str(apply), "show", "HEAD^:helper"), "Update")
        self.assertEqual(self.git("-C", str(land), "ls-tree", "HEAD", "helper", "notes"), "")

    def test_failed_default_publication_keeps_the_update_branch(self):
        for operation in ("moved-checkout", "locked-index"):
            with self.subTest(operation=operation):
                land, apply, snapshot = self.prepare_landing("default")
                base = self.git("-C", str(land), "rev-parse", "main")
                if operation == "moved-checkout":
                    self.git("-C", str(land), "switch", "-qc", "elsewhere")
                else:
                    (land / ".git/index.lock").write_text("other writer")
                result = self.publish(snapshot)
                self.assertNotEqual(result.returncode, 0, result.stdout)
                self.assertEqual(self.git("-C", str(land), "rev-parse", "main"), base)
                self.assertEqual(self.git("-C", str(land), "show", "tooling/update-repo-0.31.11:helper"), "Update")
                self.assertEqual(self.git("-C", str(apply), "show", "HEAD:helper"), "Update")
                if operation == "moved-checkout":
                    self.assertEqual(self.git("-C", str(land), "rev-parse", "elsewhere"), base)
                    self.assertFalse((land / "helper").exists())
                else:
                    self.assertEqual((land / ".git/index.lock").read_text(), "other writer")

    def test_landing_fast_forwards_the_verified_staged_commit(self):
        land, apply, snapshot = self.prepare_landing("tooling", staged=True)
        base = self.git("-C", str(land), "rev-parse", "main")
        self.publish(snapshot).check_returncode()
        self.assertEqual(self.git("-C", str(land), "show", f"{self.env['BRANCH']}:helper"), "Update")
        self.assertEqual(self.git("-C", str(land), "rev-parse", "main"), base)
        self.assertFalse(apply.exists())

    def test_direct_install_excludes_editor_files_in_the_same_checkout(self):
        for shape in ("default", "feature", "tooling"):
            with self.subTest(shape=shape):
                land, apply, snapshot = self.landing_run(shape)
                (land / "meeting-notes.txt").write_text("editor\n")
                (land / "agenda").write_text("already staged\n")
                self.git("-C", str(land), "add", "agenda")
                (land / "agenda").write_text("later edit\n")
                self.git("-C", str(land), "config", "status.showUntrackedFiles", "no")
                payload = "tool payload [1]\nnew"
                (apply / payload).write_text("installer\n")
                self.landing_block(snapshot, "paths=(").check_returncode()
                self.publish(snapshot).check_returncode()
                self.assertEqual(self.git("-C", str(land), "ls-tree", "-rz", "--name-only", "HEAD"), payload + "\0")
                self.assertEqual((land / payload).read_text(), "installer\n")
                self.assertEqual((land / "meeting-notes.txt").read_text(), "editor\n")
                self.assertEqual(self.git("-C", str(land), "ls-files", "--others", "--exclude-standard"),
                                 "meeting-notes.txt")
                self.assertEqual(self.git("-C", str(land), "diff", "--cached", "--name-only"), "agenda")
                self.assertEqual(self.git("-C", str(land), "show", ":agenda"), "already staged")
                self.assertEqual((land / "agenda").read_text(), "later edit\n")

    def test_installer_runs_privately_and_lands_its_complete_delta(self):
        script = rb"""#!/bin/sh
set -eu
printf 'saved by editor' > "$LAND/meeting-notes.txt"
git rm --quiet -- retired
printf '\000\001\002' > binary
ln -s binary link
"""
        land, apply, snapshot = self.landing_run(
            "tooling", linked=True,
            files={"fixture/scripts/resync-installed.sh": script, "retired": b"old", "binary": b"old"},
        )
        parent = self.git("-C", str(land), "rev-parse", "HEAD")
        ref = REFERENCE_COPIES[0] / "update-tools-update.md"
        bind = bash_block(ref, "For C7 resyncs bind the invocation").replace("<tool-root>", "fixture")
        run = bash_block(ref, "Report the preview from the local-modification check")
        self.run_command("bash", input_text=bind + "\n" + run)
        self.landing_block(snapshot, "paths=(").check_returncode()
        self.publish(snapshot).check_returncode()
        self.assertEqual(self.git("-C", str(land), "rev-parse", "HEAD^"), parent)
        self.assertEqual(self.git("-C", str(land), "rev-parse", "main"), parent)
        self.assertFalse((land / "retired").exists())
        self.assertEqual((land / "binary").read_bytes(), bytes([0, 1, 2]))
        self.assertEqual(os.readlink(land / "link"), "binary")
        self.assertEqual((land / "meeting-notes.txt").read_bytes(), b"saved by editor")
        self.assertEqual(self.git("-C", str(land), "status", "--porcelain"), "?? meeting-notes.txt")
        self.assertFalse(apply.exists())

    def test_tracked_overlap_keeps_index_and_worktree_edits(self):
        for staged in (False, True):
            with self.subTest(staged=staged):
                land, apply, snapshot = self.landing_run("feature", files={"helper": b"original\n"})
                base = self.git("-C", str(land), "rev-parse", "HEAD")
                (apply / "helper").write_text("Update\n")
                (land / "helper").write_text("Edited\n")
                if staged:
                    self.git("-C", str(land), "add", "helper")
                index = self.git("-C", str(land), "write-tree")
                self.landing_block(snapshot, "paths=(").check_returncode()
                result = self.publish(snapshot)
                self.assertNotEqual(result.returncode, 0, result.stdout)
                self.assertEqual(self.git("-C", str(land), "rev-parse", "HEAD"), base)
                self.assertEqual(self.git("-C", str(land), "write-tree"), index)
                self.assertEqual((land / "helper").read_text(), "Edited\n")
                self.assertEqual(self.git("-C", str(apply), "show", "HEAD:helper"), "Update")

    def test_rejected_ref_transaction_keeps_checkout_and_allows_retry(self):
        land, apply, snapshot = self.prepare_landing("feature")
        base = self.git("-C", str(land), "rev-parse", "HEAD")
        index = (land / ".git/index").read_bytes()
        hook = land / ".git/hooks/reference-transaction"
        hook.parent.mkdir(exist_ok=True)
        hook.write_text(
            "#!/bin/sh\n"
            'if [ "$1" = prepared ] && grep -q " refs/heads/feature/topic$"; then exit 1; fi\n'
        )
        hook.chmod(0o755)
        result = self.publish(snapshot)
        self.assertNotEqual(result.returncode, 0, result.stderr)
        self.assertFalse((land / "helper").exists())
        self.assertFalse((land / ".git/index.lock").exists())
        self.assertEqual((land / ".git/index").read_bytes(), index)
        for ref in ("main", self.env["BRANCH"]):
            self.assertEqual(self.git("-C", str(land), "rev-parse", ref), base)
        update = self.git("-C", str(apply), "rev-parse", "HEAD")
        hook.unlink()
        self.run_command("python3", "-I", str(ROOT / "scripts/land-tool-update.py"),
                         self.env["BRANCH"], base, update, cwd=land)
        self.assertEqual(self.git("-C", str(land), "rev-parse", "HEAD"), update)
        self.assertEqual(self.git("-C", str(land), "rev-parse", "main"), base)
        self.assertEqual(self.git("-C", str(land), "status", "--porcelain"), "")

    def test_switch_before_commit_or_publication_never_redirects_the_update(self):
        for shape in ("feature", "default", "tooling"):
            for when in ("commit", "publish"):
                with self.subTest(shape=shape, when=when):
                    land, apply, snapshot = self.prepare_landing(shape)
                    other = "other" if shape == "default" else "main"
                    if other == "other":
                        self.git("-C", str(land), "branch", other)
                    base = self.git("-C", str(land), "rev-parse", "HEAD")
                    self.env.update(when=when, other=other)
                    setup = """git() {
                      if [[ $when = commit && " $* " == *" commit -m "* ]]; then
                        command git -C "$LAND" switch "$other" || return
                      fi
                      command git "$@"
                    }
                    python3() {
                      if [[ $when = publish && " $* " == *"land-tool-update.py "* ]]; then
                        command git -C "$LAND" switch "$other" || return
                      fi
                      command python3 "$@"
                    }"""
                    result = self.publish(snapshot, setup)
                    self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
                    self.assertEqual(self.git("-C", str(land), "branch", "--show-current"), other)
                    for ref in (other, self.env["BRANCH"]):
                        self.assertEqual(self.git("-C", str(land), "rev-parse", ref), base)
                    self.assertFalse((land / "helper").exists())
                    self.assertEqual(self.git("-C", str(land), "status", "--porcelain"), "")
                    self.assertEqual(self.git("-C", str(apply), "show", "HEAD:helper"), "Update")

    def test_prepared_publication_excludes_an_ordinary_switch(self):
        land, _, snapshot = self.prepare_landing("feature")
        base = self.git("-C", str(land), "rev-parse", "main")
        hook = land / ".git/hooks/reference-transaction"
        hook.parent.mkdir(exist_ok=True)
        hook.write_text(
            "#!/bin/sh\n"
            'if [ "$1" = prepared ] && grep -q " refs/heads/feature/topic$"; then\n'
            '  git -C "$LAND" switch main 2>"$LAND/.git/switch-error" && exit 1\n'
            'fi\nexit 0\n'
        )
        hook.chmod(0o755)
        self.publish(snapshot).check_returncode()
        self.assertIn("index.lock", (land / ".git/switch-error").read_text())
        self.assertEqual(self.git("-C", str(land), "rev-parse", "main"), base)
        self.assertEqual(self.git("-C", str(land), "branch", "--show-current"), self.env["BRANCH"])
        self.assertEqual(self.git("-C", str(land), "show", "HEAD:helper"), "Update")
        self.assertEqual(self.git("-C", str(land), "status", "--porcelain"), "")

    def test_landing_preserves_pending_merge_and_index(self):
        land, apply, snapshot = self.prepare_landing("feature")
        parent = self.git("-C", str(land), "rev-parse", "HEAD")
        self.git("-C", str(land), "switch", "-qc", "side")
        (land / "side-file").write_text("From side\n")
        self.git("-C", str(land), "add", "side-file")
        self.git("-C", str(land), "commit", "-qm", "Side")
        side = self.git("-C", str(land), "rev-parse", "HEAD")
        self.git("-C", str(land), "switch", self.env["BRANCH"])
        self.git("-C", str(land), "merge", "--no-ff", "--no-commit", "side")
        pending = {path: (land / ".git" / path).read_bytes() for path in ("MERGE_HEAD", "MERGE_MSG", "index")}
        result = self.publish(snapshot)
        self.assertNotEqual(result.returncode, 0, result.stderr)
        self.assertIn("MERGE_HEAD", result.stderr)
        for path, data in pending.items():
            self.assertEqual((land / ".git" / path).read_bytes(), data)
        self.assertEqual(self.git("-C", str(land), "rev-parse", "HEAD"), parent)
        self.assertEqual(self.git("-C", str(land), "rev-parse", "side"), side)
        self.assertEqual((land / "side-file").read_text(), "From side\n")
        self.assertFalse((land / "helper").exists())
        self.assertEqual(self.git("-C", str(apply), "show", "HEAD:helper"), "Update")

    def test_landing_preserves_untracked_and_ignored_overlaps(self):
        for ignored in (False, True):
            with self.subTest(ignored=ignored):
                land, apply, snapshot = self.prepare_landing("tooling")
                if ignored:
                    exclude = land / ".git/info/exclude"
                    exclude.parent.mkdir(exist_ok=True)
                    exclude.write_text("/helper\n")
                (land / "helper").write_text("Editor copy\n")
                parent = self.git("-C", str(land), "rev-parse", "HEAD")
                result = self.publish(snapshot)
                self.assertNotEqual(result.returncode, 0, result.stdout)
                self.assertEqual(self.git("-C", str(land), "rev-parse", "HEAD"), parent)
                self.assertEqual((land / "helper").read_text(), "Editor copy\n")
                self.assertEqual(self.git("-C", str(apply), "show", "HEAD:helper"), "Update")

    def test_noop_cleans_private_checkout_and_preserves_landing_changes(self):
        land, apply, snapshot = self.landing_run()
        parent = self.git("-C", str(land), "rev-parse", "HEAD")
        (land / "notes").write_text("editor")
        self.landing_block(snapshot, "paths=(").check_returncode()
        result = self.publish(snapshot)
        result.check_returncode()
        self.assertIn("already current", result.stdout)
        self.assertFalse(apply.exists())
        self.assertFalse(snapshot.exists())
        self.assertEqual(self.git("-C", str(land), "rev-parse", "HEAD"), parent)
        self.assertEqual((land / "notes").read_text(), "editor")

    def test_replacing_a_directory_keeps_an_ignored_editor_file(self):
        land, apply, snapshot = self.landing_run("feature", files={"item/old": b"old", "first": b"old"})
        (apply / "item/old").unlink()
        (apply / "item").rmdir()
        (apply / "item").write_text("Replacement")
        (apply / "first").write_text("Updated")
        exclude = land / ".git/info/exclude"
        exclude.parent.mkdir(exist_ok=True)
        exclude.write_text("/item/notes\n")
        (land / "item/notes").write_text("Editor")
        self.landing_block(snapshot, "paths=(").check_returncode()
        base = self.git("-C", str(land), "rev-parse", "HEAD")
        result = self.publish(snapshot)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertEqual(self.git("-C", str(land), "rev-parse", "HEAD"), base)
        self.assertEqual((land / "item/notes").read_text(), "Editor")
        self.assertEqual((land / "item/old").read_bytes(), b"old")
        self.assertEqual((land / "first").read_bytes(), b"old")
        self.assertEqual(self.git("-C", str(land), "status", "--porcelain"), "")

    def test_runtimes_share_landing_and_installer_procedures(self):
        for name in ("update-tools-landing.md", "update-tools-update.md"):
            self.assertEqual((REFERENCE_COPIES[0] / name).read_bytes(),
                             (REFERENCE_COPIES[1] / name).read_bytes())

    def session_start(self):
        config = json.loads((ROOT / ".agents/hooks.json").read_text())
        command = config["repo-skills-handoff"]["SessionStart"][0]["command"]
        payload = json.dumps({"cwd": str(self.repo), "hookEventName": "SessionStart"})
        result = self.run_command(command, cwd=ROOT / ".agents", input_text=payload)
        return json.loads(result.stdout)

    def test_agy_system_message_contains_only_a_fixed_notice(self):
        self.assertEqual(self.session_start(), {})
        note = self.repo / ".claude/handoff.md"
        note.parent.mkdir()
        note.write_text("Fixture note body marker\n")
        start = self.session_start()
        message = start["injectSteps"][0]["systemMessage"]["systemMessage"]
        self.assertIn(".claude/handoff.md", message)
        self.assertNotIn("Fixture note body marker", message)
        note.write_text("# Fixture outline marker\n" + "Content\n" * 2000)
        self.assertEqual(self.session_start(), start)
        self.env["LOOM_ROLE"] = "doctor"
        self.assertEqual(self.session_start(), {})

    def test_agy_sibling_notice_omits_workspace_paths(self):
        siblings = self.repo / "fixture-siblings"
        note = siblings / "fixture-checkout" / ".claude/handoff.md"
        note.parent.mkdir(parents=True)
        note.write_text("Fixture sibling note marker\n")
        self.env["REPO_HANDOFF_SIBLING_ROOT"] = str(siblings)
        message = self.session_start()["injectSteps"][0]["systemMessage"]["systemMessage"]
        self.assertIn("REPO_HANDOFF_SIBLING_ROOT", message)
        self.assertNotIn("fixture-checkout", message)
        self.assertNotIn("Fixture sibling note marker", message)


if __name__ == "__main__":
    unittest.main()
