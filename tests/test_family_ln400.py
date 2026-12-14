"""Verify the packaged LN 400 rib family and its public interface."""

import hashlib
import json
from pathlib import Path
import unittest

import numpy as np

from modelib import load_family


FAMILY = Path(__file__).resolve().parents[1] / "families" / "ln400_rib_1310"
LENGTHS = list(range(20, 201, 10))


class LN400FamilyTests(unittest.TestCase):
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
        self.assertEqual((FAMILY / "family.json").read_bytes().count(b"\r"), 0)

    def test_array_shapes_and_width_grid(self):
        family = self.family
        self.assertEqual(family.w_um.shape, (783,))
        np.testing.assert_allclose(family.w_um, np.arange(18, 801) / 100, rtol=0, atol=1e-12)
        for name in ("neff", "te_fraction", "ridge_fraction", "native_mode"):
            with self.subTest(name=name):
                self.assertEqual(getattr(family, name).shape, (783, 36))
        self.assertEqual(family.overlap_conj.shape, (782, 36, 36))
        self.assertAlmostEqual(family.wavelength_m, 1.31e-6, places=15)

    def test_validation_tapers(self):
        family = self.family
        validation = json.loads((FAMILY / "validation.json").read_text(encoding="utf-8"))
        self.assertTrue(validation["library_settings"]["clamp_negative_imag"])
        self.assertEqual(validation["library_settings"]["propagation"], "endpoint")
        tapers = validation["tapers"]
        self.assertEqual([
            (taper["widths_um"], taper["input_mode"], taper["output_modes"], taper["eme_cells"],
             [row["length_um"] for row in taper["comparison"]])
            for taper in tapers
        ], [
            ([.8, 3.], "TE0", ["TE0"], 100, LENGTHS),
            ([.8, 3.], "TM0", ["TM0", "TE1"], 100, LENGTHS),
        ])
        for taper in tapers:
            start, end = taper["widths_um"]
            input_mode = taper["input_mode"]
            for row in taper["comparison"]:
                length = row["length_um"]
                with self.subTest(start=start, end=end, input_mode=input_mode, cells=taper["eme_cells"],
                                  length=length):
                    matrix = family.transmission([(0., start), (length, end)])
                    powers = np.abs(matrix)**2
                    self.assertTrue(np.all(powers.sum(axis=0) <= 1 + 1e-9))
                    actual = [family.power(matrix, start, input_mode, end, mode)
                              for mode in taper["output_modes"]]
                    np.testing.assert_allclose(actual, row["library"], rtol=0, atol=1e-9)
                    np.testing.assert_allclose(np.subtract(row["library"], row["eme"]),
                                               row["delta_library_minus_eme"], rtol=0, atol=1e-15)
                    self.assertAlmostEqual(row["slope"], (end - start) / length, places=11)

    def test_bound_mode_labels(self):
        family = self.family
        for width in (.18, .30, .34):
            with self.subTest(width=width), self.assertRaises(ValueError) as caught:
                family.mode_index(width, "TM0")
            message = str(caught.exception)
            self.assertIn(f"{width:g}", message)
            self.assertIn("TM0", message)
            self.assertIn("bound modes: TE0", message)
            self.assertEqual(family.bound_modes(width), {"TE0": 0})
        self.assertEqual(family.mode_index(.36, "TM0"), 3)
        self.assertEqual(family.mode_index(.30, "TM0", bound_only=False), 7)
        self.assertEqual(family.bound_modes(.8), {"TE0": 0, "TM0": 3, "TE1": 1})
        self.assertEqual(family.bound_modes(3.), {
            "TE0": 0, "TE1": 3, "TM0": 1, "TE2": 2,
            "TM1": 4, "TE3": 5, "TM2": 7, "TE4": 6,
        })

    def test_te0_is_bound_everywhere_and_tm_starts_at_0p36(self):
        family = self.family
        labels = [family.bound_modes(float(width)) for width in family.w_um]
        self.assertTrue(all(label.get("TE0") == 0 for label in labels))
        with_tm = [float(width) for width, label in zip(family.w_um, labels) if "TM0" in label]
        self.assertAlmostEqual(with_tm[0], .36, places=9)
        self.assertEqual(len(with_tm), int(np.sum(family.w_um > .355)))

    def test_names_follow_polarisation_and_columns_follow_tracking(self):
        family = self.family
        self.assertEqual((family.mode_index(1.93, "TM0"), family.mode_index(1.93, "TE1")), (3, 1))
        self.assertEqual((family.mode_index(1.95, "TM0"), family.mode_index(1.95, "TE1")), (1, 3))
        # at 1.94 um both mixed columns have a TE fraction above 0.5, so both carry TE names
        self.assertEqual(family.bound_modes(1.94), {"TE0": 0, "TE1": 3, "TE2": 1, "TM0": 2, "TE3": 4})

    def test_power_uses_bound_modes_by_default(self):
        family = self.family
        matrix = np.eye(family.modes)
        with self.assertRaisesRegex(ValueError, r"TM0.*0\.3"):
            family.power(matrix, .30, "TM0", .30, "TE0")
        with self.assertRaisesRegex(ValueError, r"TM0.*0\.3"):
            family.power(matrix, .30, "TE0", .30, "TM0")
        self.assertEqual(family.power(matrix, .30, "TM0", .30, "TM0", bound_only=False), 1.)


if __name__ == "__main__":
    unittest.main()
