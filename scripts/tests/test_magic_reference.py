"""Regression tests for the SKY130 comparison, without Magic or the PDK."""

import json
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile
import unittest

generator = runpy.run_path(str(Path(__file__).resolve().parents[1] / "magic-reference.py"))


class MagicNumbersTest(unittest.TestCase):
    def setUp(self):
        nets = sorted({generator["net_of"](port) for port, _, _ in generator["PINS"]})
        self.ohms = {net: i for i, net in enumerate(nets, start=1)}
        self.ext = "scale 1000 1 500000\n" + "".join(f'node "{net}_a" 0 10\n' for net in nets)
        self.spice = "".join(f"R{i} {net}_a {net}_b {i}\n" for net, i in self.ohms.items())

    def test_records_each_resistance_once(self):
        duplicate = f"R99 iso_b iso_a {self.ohms['iso']}\n"
        numbers = generator["magic_numbers"](self.ext, self.spice + duplicate)
        self.assertEqual(numbers["resistance_ohm"], self.ohms)
        self.assertEqual(len(numbers["resistor_cards"]), len(self.ohms) + 1)

    def test_rejects_invalid_extractions(self):
        spice_without_iso = "\n".join(line for line in self.spice.splitlines() if "iso_a" not in line)
        ext_without_iso = self.ext.replace('node "iso_a" 0 10\n', "")
        for error, ext, spice in [
            ("capacitance scale", self.ext.replace("1000 1 ", "1000 2 "), self.spice),
            ("resistor ports", self.ext, self.spice.replace("iso_b", "other_b")),
            ("conflicting resistances", self.ext, self.spice + "R99 iso_b iso_a 99\n"),
            ("resistance.*iso", self.ext, spice_without_iso),
            ("ground capacitance.*iso", ext_without_iso, spice_without_iso),
        ]:
            with self.subTest(error=error), self.assertRaisesRegex(ValueError, error):
                generator["magic_numbers"](ext, spice)


class ReferenceGeneratorTest(unittest.TestCase):
    def test_magic_numbers_under_python_optimization(self):
        result = subprocess.run([sys.executable, "-O", __file__, "MagicNumbersTest"],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_couplings_require_both_directions_to_agree(self):
        def net(name, pin, couplings):
            return {"name": name, "ground_capacitance_f": 0, "coupling_capacitance_f": couplings,
                    "resistance_ohm": [{"a": pin, "ohm": 1}]}

        a, b = {"n2": 1e-18}, {"n1": 1e-18}
        summary = {"panels": 2, "nets": [net("n1", "cpa_a", a), net("n2", "cpb_a", b)]}
        self.assertEqual(generator["pex_numbers"](summary)["coupling_capacitance_af"],
                         {"cpa-cpb": 1.0})
        for forward, reverse in [(a, {}), ({}, b), (a, {"n1": 2e-18})]:
            summary["nets"][0]["coupling_capacitance_f"] = forward
            summary["nets"][1]["coupling_capacitance_f"] = reverse
            with self.subTest(forward=forward, reverse=reverse):
                with self.assertRaisesRegex(ValueError, "nonreciprocal coupling"):
                    generator["pex_numbers"](summary)

    def test_revision_from_installed_metadata(self):
        commit = "0123456789abcdef" * 2 + "01234567"
        with tempfile.TemporaryDirectory() as work:
            pdk = Path(work) / "sky130A"
            (pdk / ".config").mkdir(parents=True)
            sources = pdk / "SOURCES"
            sources.write_text(f"magic {'f' * 40}\nopen_pdks {commit}\n")
            self.assertEqual(generator["open_pdks_commit"](pdk), commit)
            sources.unlink()
            nodeinfo = pdk / ".config/nodeinfo.json"
            nodeinfo.write_text(json.dumps({"commit": {"open_pdks": commit},
                                            "reference": {"open_pdks": "f" * 40}}))
            self.assertEqual(generator["open_pdks_commit"](pdk), commit)
            sources.write_text("open_pdks unknown\n")
            nodeinfo.write_text(json.dumps({"reference": {"open_pdks": commit}}))
            with self.assertRaisesRegex(ValueError, "open_pdks commit"):
                generator["open_pdks_commit"](pdk)


if __name__ == "__main__":
    unittest.main()
