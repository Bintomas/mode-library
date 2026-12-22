"""Verify the packaged Z-cut LT 600 thin-strip family and its validation table."""

import hashlib
import json
from pathlib import Path
import unittest

import numpy as np

from modelib import load_family


NAME = "lt600_zcut_strip280s20_1550"
FAMILY = Path(__file__).resolve().parents[1] / "families" / NAME


class LT600ZCutStripTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.family = load_family(FAMILY)
        cls.validation = json.loads((FAMILY / "validation.json").read_text(encoding="utf-8"))

    def test_checksums(self):
        sums = json.loads((FAMILY / "family.json").read_text(encoding="utf-8"))["sha256"]
        self.assertEqual(set(sums), {"sections.npz", "overlaps.npz", "README.md", "validation.json"})
        for name, value in sums.items():
            self.assertEqual(hashlib.sha256((FAMILY / name).read_bytes()).hexdigest(), value, name)

    def test_symmetry_classes_do_not_couple(self):
        overlap = self.family.overlap_conj
        self.assertEqual(overlap.shape, (60, 80, 80))
        self.assertFalse(overlap[:, :40, 40:].any() or overlap[:, 40:, :40].any())

    def test_bound_mode_labels(self):
        for width in self.family.w_um:
            modes = self.family.bound_modes(width)
            self.assertEqual((modes["TE0"], modes["TM0"]), (0, 40))
            self.assertLessEqual(set(modes), {"TE0", "TM0", "TE1"})

    def test_validation_tapers(self):
        family = self.family
        for taper in self.validation["tapers"]:
            mode = taper["input_mode"]
            for row in taper["comparison"]:
                first, second = row["lengths_um"]
                a, b = first / 30, second / 30
                left = np.r_[np.full(30, a), np.full(30, b), 5.]
                matrix = np.eye(family.modes, dtype=complex)
                for k, length in enumerate(left):
                    matrix = np.exp(1j * family._beta[k] * length)[:, None] * matrix
                    if k < len(left) - 1:
                        matrix = family._interface(k) @ matrix
                power = abs(matrix[family.mode_index(1., mode), family.mode_index(family.w_um[0], mode)]) ** 2
                self.assertAlmostEqual(power, row["library"][0], places=9)
                self.assertAlmostEqual(row["library"][0] - row["eme"][0], row["delta_library_minus_eme"][0], places=12)
                self.assertLessEqual(abs(row["delta_library_minus_eme"][0]), taper["summary"]["all"]["abs_delta_max"] + 1e-12)


if __name__ == "__main__":
    unittest.main()
