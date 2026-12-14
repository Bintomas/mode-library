"""Verify the packaged LT 600 ridge family and its public interface."""

import hashlib
import json
from pathlib import Path
import unittest

import numpy as np

from modelib import load_family


FAMILY = Path(__file__).resolve().parents[1] / "families" / "lt600_ridge_1550"


class LT600FamilyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.family = load_family(FAMILY)

    def test_checksums(self):
        metadata = json.loads((FAMILY / "family.json").read_text(encoding="utf-8"))
        checksums = metadata["sha256"]
        data_files = {"sections.npz", "overlaps.npz", "README.md", "validation.json"}
        self.assertEqual(set(checksums), data_files | {"family.json"})
        for name in sorted(data_files):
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
        validation = json.loads((FAMILY / "validation.json").read_text(encoding="utf-8"))
        tapers = validation["tapers"]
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

    def test_bound_mode_labels(self):
        family = self.family
        for width in (.50, .56):
            with self.subTest(width=width), self.assertRaises(ValueError) as caught:
                family.mode_index(width, "TM0")
            message = str(caught.exception)
            self.assertIn(f"{width:g}", message)
            self.assertIn("TM0", message)
            self.assertIn("bound modes: TE0", message)
        self.assertEqual(family.mode_index(.57, "TM0"), 1)
        self.assertEqual(family.mode_index(.18, "TE0"), 0)
        self.assertEqual(family.bound_modes(1.), {"TE0": 0, "TM0": 1, "TE1": 3})
        self.assertEqual(family.bound_modes(4.), {
            "TE0": 0, "TE1": 1, "TE2": 2, "TM0": 3,
            "TM1": 4, "TE3": 5, "TE4": 6, "TM2": 7,
        })
        self.assertEqual(family.mode_index(.50, "TM0", bound_only=False), 7)
        self.assertEqual(family.mode_index(.56, "TM0", bound_only=False), 3)

    def test_power_uses_bound_modes_by_default(self):
        family = self.family
        matrix = np.eye(family.modes)
        with self.assertRaisesRegex(ValueError, r"TM0.*0\.5"):
            family.power(matrix, .50, "TM0", .50, "TE0")
        with self.assertRaisesRegex(ValueError, r"TM0.*0\.5"):
            family.power(matrix, .50, "TE0", .50, "TM0")
        self.assertEqual(family.power(matrix, .50, "TM0", .50, "TM0", bound_only=False), 1.)


if __name__ == "__main__":
    unittest.main()
