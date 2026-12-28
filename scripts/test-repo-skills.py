"""Test the installed Repo Skills branch deletion, update landing and startup hooks."""

import json
import os
from pathlib import Path
import re
import shutil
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
        proof = bash_block(BRANCHES, "**Arm 1 — tree containment**")
        proof = proof.replace("<branch-sha>", topic_sha).replace("<default-sha>", default_sha)
        self.run_command("bash", input_text=proof)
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

    def landing_run(self):
        """One update invocation: its own checkout and private snapshot directory."""
        land = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        self.git("-C", str(land), "init", "-q", "--initial-branch=main", "--template=")
        self.git("-C", str(land), "commit", "-qm", "Base", "--allow-empty")
        creator = self.landing_source("mktemp -d")
        snapshot = self.run_command("bash", input_text=creator).stdout.strip()
        self.addCleanup(shutil.rmtree, snapshot)
        self.env.update(LAND=str(land), APPLY=str(land), DEFAULT="main", LAND_SHAPE="default", MSG="Update")
        return land, snapshot

    def landing_source(self, marker):
        blocks = re.findall(r"```bash\n(.*?)\n *```", LANDING.read_text(encoding="utf-8"), re.S)
        (block,) = [block for block in blocks if marker in block]
        return textwrap.dedent(block)

    def landing_block(self, snapshot, marker):
        block = self.landing_source(marker).replace("<snapshot-dir>", snapshot)
        return self.run_command("bash", input_text=block, check=False)

    def test_overlapping_updates_keep_private_footprints(self):
        runs = []
        for files in (["shared-helper", "release-metadata"], ["shared-helper"]):
            land, snapshot = self.landing_run()
            self.landing_block(snapshot, "/pre.txt'\n")
            for name in files:
                (land / name).write_text("Update\n")
            runs.append((land, snapshot, files))
        self.assertNotEqual(runs[0][1], runs[1][1])
        # B writes its lists between A's snapshot and A's commit.
        for land, snapshot, _ in runs:
            self.env.update(LAND=str(land), APPLY=str(land))
            self.landing_block(snapshot, "comm -13").check_returncode()
        for land, snapshot, files in runs:
            self.env.update(LAND=str(land), APPLY=str(land))
            self.landing_block(snapshot, 'LAND_SHAPE" = "default"').check_returncode()
            committed = self.git("-C", str(land), "show", "--format=", "--name-only", "main")
            self.assertEqual(sorted(committed.split()), sorted(files))

    def test_landing_refuses_a_commit_that_differs_from_the_footprint(self):
        for shape in ("default", "feature", "tooling"):
            with self.subTest(shape=shape):
                land, snapshot = self.landing_run()
                base = self.git("-C", str(land), "rev-parse", "main")
                (land / "shared-helper").write_text("Update\n")
                self.git("-C", str(land), "add", "shared-helper")
                Path(snapshot, "changed.txt").write_text("release-metadata\nshared-helper\n")
                self.env["LAND_SHAPE"] = shape
                result = self.landing_block(snapshot, f'LAND_SHAPE" = "{shape}"')
                self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
                self.assertIn("nothing was committed", result.stderr)
                self.assertEqual(self.git("-C", str(land), "rev-parse", "main"), base)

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
                block = bash_block(path, "**Arm 3")
                block = block.replace("<branch-sha>", topic_sha).replace("<default-sha>", default_sha)
                result = self.run_command("bash", input_text=block, check=False)
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(result.stdout, "")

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
        self.env["LAND"] = str(self.repo)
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

    def test_landing_undoes_a_commit_that_a_hook_widened(self):
        for shape, staged in (("default", False), ("feature", False), ("tooling", False), ("tooling", True)):
            with self.subTest(shape=shape, staged=staged):
                land, snapshot = self.landing_run()
                base = self.git("-C", str(land), "rev-parse", "main")
                apply = land
                if staged:
                    apply = land / ".git/staging"
                    self.git("-C", str(land), "worktree", "add", "-q", "--detach", str(apply))
                hook = land / ".git/hooks/pre-commit"
                hook.parent.mkdir(exist_ok=True)
                hook.write_text("#!/bin/sh\necho record > release-record\ngit add release-record\n")
                hook.chmod(0o755)
                (apply / "helper").write_text("Update\n")
                self.git("-C", str(apply), "add", "helper")
                Path(snapshot, "changed.txt").write_text("helper\n")
                self.env.update(APPLY=str(apply), LAND_SHAPE=shape, BRANCH="main", CUR="main")
                result = self.landing_block(snapshot, f'LAND_SHAPE" = "{shape}"')
                self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
                self.assertIn("was undone", result.stderr)
                self.assertEqual(self.git("-C", str(land), "rev-parse", "main"), base)
                self.assertEqual(self.git("-C", str(apply), "rev-parse", "HEAD"), base)
                self.assertTrue((apply / "helper").exists())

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
