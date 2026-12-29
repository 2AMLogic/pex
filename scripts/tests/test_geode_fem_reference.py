"""Check the SKY130 solver inputs against the recorded runs without remeshing."""

import hashlib
from itertools import product
import json
from pathlib import Path
import runpy
import unittest

ROOT = Path(__file__).resolve().parents[2]
generator = runpy.run_path(str(ROOT / "scripts/geode-fem-reference.py"))


class Sky130ReferenceTest(unittest.TestCase):
    def test_stackup_generates_the_recorded_geode_layouts(self):
        fixture = json.loads((ROOT / "pex/tests/fixtures/geode-fem.json").read_text())
        records = {case["name"]: case for case in fixture["cases"]}
        for case in generator["sky130_cases"]():
            record = records[case["name"]]
            for field in ("boxes", "meshes", "mesh_algorithm"):
                self.assertEqual(case[field], record[field], f"{case['name']}: {field}")
            hashes = {(run["box"], run["walls"], run["mesh"]): run["layout_sha256"]
                      for run in record["runs"]}
            for box, walls, mesh in product(case["boxes"], ("grounded", "natural"), case["meshes"]):
                key = (box["name"], walls, mesh["name"])
                with self.subTest(case=case["name"], run=key):
                    layout = generator["layout"](case, box, mesh, walls)
                    data = json.dumps(layout, indent=1).encode()
                    self.assertEqual(hashlib.sha256(data).hexdigest(), hashes[key])
