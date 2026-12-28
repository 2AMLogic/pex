"""Regression tests for the MSH writer and scratch directory ownership."""

from pathlib import Path
import runpy
import tempfile
import unittest

generator = runpy.run_path(str(Path(__file__).resolve().parents[1] / "geode-conduction-reference.py"))


class ConductionReferenceTest(unittest.TestCase):
    def test_coarse_bar_entities_match_the_mesh(self):
        bar = generator["bar"]()
        nodes, tets, faces = generator["mesh"](bar, 1)
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "mesh.msh"
            generator["write_msh"](path, bar, nodes, tets, faces)
            lines = path.read_text().splitlines()

        def section(name):
            return lines[lines.index("$" + name) + 1:lines.index("$End" + name)]

        header, left, right, volume = section("Entities")
        self.assertEqual(header, "0 0 2 1")
        for entity, bounds in [(left, [0, 0, 0, 0, 5, 0.5]),
                               (right, [20, 0, 0, 20, 5, 0.5]),
                               (volume, [0, 0, 0, 20, 5, 0.5])]:
            self.assertEqual(list(map(float, entity.split()[1:7])), bounds)
        volume_tag = int(volume.split()[0])
        node_block = list(map(int, section("Nodes")[1].split()))
        self.assertEqual(node_block, [3, volume_tag, 0, 252])
        blocks = iter(section("Elements")[1:])
        for entity, triangles in [(left, faces["a"]), (right, faces["b"])]:
            self.assertEqual(list(map(int, next(blocks).split())),
                             [2, int(entity.split()[0]), 2, len(triangles)])
            for _ in triangles:
                next(blocks)
        self.assertEqual(list(map(int, next(blocks).split())), [3, volume_tag, 4, 600])

    def test_occupied_run_directory_is_preserved(self):
        with tempfile.TemporaryDirectory() as work:
            run_dir = Path(work) / "bar-bar-coarse"
            run_dir.mkdir()
            existing = run_dir / "mesh.msh"
            existing.write_text("existing mesh")
            with self.assertRaises(FileExistsError):
                generator["solve_part"]("bar", generator["bar"](), "unused-geode",
                                        work, 2, only=[run_dir.name])
            self.assertEqual(existing.read_text(), "existing mesh")
            self.assertEqual(list(run_dir.iterdir()), [existing])
