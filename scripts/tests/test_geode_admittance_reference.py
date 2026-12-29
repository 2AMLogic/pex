"""Check the generator's command-line streams without geode or Gmsh."""

from contextlib import redirect_stderr, redirect_stdout
import io
import json
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts/geode-admittance-reference.py"


class AdmittanceReferenceTest(unittest.TestCase):
    def test_default_stdout_is_a_fixture(self):
        fixture = json.loads((ROOT / "pex/tests/fixtures/geode-admittance.json").read_text())
        recorded = fixture["cases"][0]["runs"][0]
        stem = "trace-far-grounded-coarse"

        def replay(command, **kwargs):
            if command[1] == "--version":
                version = "version_reported" if command[0] == "geode" else "mesher_version"
                return subprocess.CompletedProcess(command, 0, fixture["oracle"][version], "")
            if command[1] == "mesh":
                path = Path(command[command.index("--spec-out") + 1])
                data = {"capacitance": {}, "materials": [{"physical_group": "silicon"}]}
            else:
                self.assertEqual(command[1], "eqs")
                path = Path(command[command.index("-o") + 1])
                data = {
                    "status": "ok",
                    "mesh": {"n_nodes": recorded["n_nodes"], "n_tets": recorded["n_tets"],
                             "sha256": recorded["mesh_sha256"]},
                    "eqs": {"n_dof": recorded["n_dof"]},
                    "admittance": recorded["admittance"],
                }
            path.write_text(json.dumps(data))
            return subprocess.CompletedProcess(command, 0, "", "")

        stdout, stderr = io.StringIO(), io.StringIO()
        with tempfile.TemporaryDirectory() as work:
            argv = [str(SCRIPT), "--work", work, "--geode", "geode", "--gmsh", "gmsh",
                    "--oracle-check", "--cases", "trace", "--only", stem]
            with patch.object(sys, "argv", argv), patch("subprocess.run", side_effect=replay), \
                    redirect_stdout(stdout), redirect_stderr(stderr):
                runpy.run_path(str(SCRIPT), run_name="__main__")

        runs = json.loads(stdout.getvalue())["cases"][0]["runs"]
        self.assertEqual(len(runs), 1)
        self.assertEqual(runs[0]["admittance"], recorded["admittance"])
        self.assertIn(stem, stderr.getvalue())
