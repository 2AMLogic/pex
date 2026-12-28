"""Test the installed Repo Skills branch deletion and startup hooks."""

import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
DELETION = ROOT / ".claude/skills/repo/references/branches-deletion.md"
BRANCHES = ROOT / ".claude/commands/repo/branches.md"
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
        for name, value in {
            "branch-sha": topic_sha,
            "default-ref": DEFAULT_REF if source == "local" else "<default-ref>",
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
