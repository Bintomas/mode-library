"""Verify the packaged LT 600 ridge family and its public interface."""

import hashlib
import json
import os
from pathlib import Path
import re
import unittest

import numpy as np

from modelib import load_family


ROOT = Path(__file__).resolve().parents[1]
FAMILY_NAME = "lt600_zcut_ridge_1550"
STAGED = ROOT / "staged" / FAMILY_NAME
FAMILY = Path(os.environ.get("MODELIB_ZCUT_FAMILY",
                            STAGED if STAGED.is_dir() else ROOT / "families" / FAMILY_NAME))


class LT600ZCutFamilyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.family = load_family(FAMILY)
        cls.validation = json.loads((FAMILY / "validation.json").read_text(encoding="utf-8"))

    def test_checksums(self):
        metadata = json.loads((FAMILY / "family.json").read_text(encoding="utf-8"))
        checksums = metadata["sha256"]
        indexed = {"sections.npz", "overlaps.npz", "README.md", "family.json", "validation.json"}
        self.assertEqual(set(checksums), indexed)
        for name in sorted(indexed - {"family.json"}):
            with self.subTest(name=name):
                actual = hashlib.sha256((FAMILY / name).read_bytes()).hexdigest()
                self.assertEqual(actual, checksums[name])

        expected_self = checksums.pop("family.json")
        canonical = json.dumps(metadata, indent=2, ensure_ascii=False) + "\n"
        self.assertEqual(hashlib.sha256(canonical.encode("utf-8")).hexdigest(), expected_self)

    def test_array_shapes_and_width_grid(self):
        family = self.family
        self.assertEqual(family.w_um.shape, (783,))
        np.testing.assert_allclose(family.w_um, np.arange(18, 801) / 100, rtol=0, atol=1e-12)
        for name in ("neff", "te_fraction", "ridge_fraction", "native_mode"):
            with self.subTest(name=name):
                self.assertEqual(getattr(family, name).shape, (783, 32))
        self.assertEqual(family.overlap_conj.shape, (782, 32, 32))

    def test_validation_tapers(self):
        family = self.family
        tapers = self.validation["tapers"]
        self.assertEqual([
            (taper["widths_um"], taper["input_mode"], taper["output_modes"],
             [row["length_um"] for row in taper["comparison"]])
            for taper in tapers
        ], [
            ([.50, 4.], "TE0", ["TE0", "TE2"], [5, 10, 20, 40]),
            ([1., 4.], "TM0", ["TM0", "all_bound_modes", "TE1"], [5, 10, 20, 40]),
            ([.18, 1.], "TE0", ["TE0"], [10, 20, 50, 100]),
        ])
        for taper in tapers:
            start, end = taper["widths_um"]
            input_mode = taper["input_mode"]
            input_column = family.mode_index(start, input_mode)
            output_columns = list(family.bound_modes(end).values())
            for row in taper["comparison"]:
                length = row["length_um"]
                with self.subTest(start=start, end=end, input_mode=input_mode, length=length):
                    matrix = family.transmission([(0., start), (length, end)])
                    powers = np.abs(matrix)**2
                    self.assertTrue(np.all(powers.sum(axis=0) <= 1 + 1e-9))
                    actual = [
                        powers[output_columns, input_column].sum() if mode == "all_bound_modes"
                        else family.power(matrix, start, input_mode, end, mode)
                        for mode in taper["output_modes"]
                    ]
                    np.testing.assert_allclose(actual, row["library"], rtol=0, atol=1e-9)
                    self.assertAlmostEqual(row["slope"], (end-start)/length, places=12)
                    self.assertIsNotNone(row["fdtd"])
                    self.assertEqual(len(row["fdtd"]), len(taper["output_modes"]))
                    self.assertTrue(np.isfinite(row["fdtd"]).all())
                    delta = np.asarray(row["library"]) - row["fdtd"]
                    np.testing.assert_allclose(delta, row["delta_library_minus_fdtd"], rtol=0, atol=1e-14)
                    if row["slope"] <= .09:
                        self.assertLessEqual(np.max(np.abs(delta)), .003)

    def test_readme_comparison(self):
        readme = (FAMILY / "README.md").read_text(encoding="utf-8")
        observed = [tuple(cell.strip() for cell in line.split("|")[6:8])
                    for line in readme.splitlines()
                    if line.startswith(("| 0.50 → 4.00 |", "| 1.00 → 4.00 |", "| 0.18 → 1.00 |"))]
        expected = []
        for taper in self.validation["tapers"]:
            for row in taper["comparison"]:
                expected.extend((f"{power:.8f}", f"{delta:+.8f}") for power, delta in
                                zip(row["fdtd"], row["delta_library_minus_fdtd"], strict=True))
        self.assertEqual(observed, expected)

    def test_bound_mode_labels(self):
        family = self.family
        expected = {
            0.18: {'TE0': 0},
            0.5: {'TE0': 0},
            0.53: {'TE0': 0, 'TE1': 1},
            0.54: {'TE0': 0, 'TM0': 1},
            1.0: {'TE0': 0, 'TM0': 1, 'TE1': 3},
            4.0: {'TE0': 0, 'TE1': 1, 'TE2': 2, 'TM0': 3, 'TM1': 4, 'TE3': 5, 'TM2': 7, 'TE4': 6},
        }
        for width, names in expected.items():
            with self.subTest(width=width):
                self.assertEqual(family.bound_modes(width), names)
        unbound_tm = {
            0.5: 5,
            0.53: 24,
        }
        for width, column in unbound_tm.items():
            with self.subTest(width=width):
                with self.assertRaises(ValueError) as caught:
                    family.mode_index(width, "TM0")
                self.assertIn(f"{width:g}", str(caught.exception))
                self.assertIn("TM0", str(caught.exception))
                self.assertIn("bound modes:", str(caught.exception))
                self.assertEqual(family.mode_index(width, "TM0", bound_only=False), column)

    def test_power_uses_bound_modes_by_default(self):
        family = self.family
        width = 0.5
        matrix = np.eye(family.modes)
        for mode_in, mode_out in (("TM0", "TE0"), ("TE0", "TM0")):
            with self.subTest(mode_in=mode_in, mode_out=mode_out):
                with self.assertRaisesRegex(ValueError, r"TM0.*" + re.escape(f"{width:g}")):
                    family.power(matrix, width, mode_in, width, mode_out)
        self.assertEqual(family.power(matrix, width, "TM0", width, "TM0", bound_only=False), 1.)


if __name__ == "__main__":
    unittest.main()
