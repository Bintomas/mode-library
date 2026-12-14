"""Verify that families/index.json agrees with the family folders."""

import json
from pathlib import Path
import unittest

import numpy as np


FAMILIES = Path(__file__).resolve().parents[1] / "families"
REQUIRED = {
    "name", "material", "cut", "propagation", "film_nm", "structure", "core_nm", "slab_nm",
    "cladding", "cladding_top_above_film_um", "box_um", "sidewall_deg", "wavelength_nm",
    "width_um", "width_step_um", "n_sections", "n_modes", "mode_set", "checked_against",
}


class IndexTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.index = json.loads((FAMILIES / "index.json").read_text(encoding="utf-8"))
        cls.entries = {entry["name"]: entry for entry in cls.index["families"]}

    def test_one_entry_per_folder(self):
        folders = {path.name for path in FAMILIES.iterdir() if path.is_dir()}
        self.assertEqual(set(self.entries), folders)
        self.assertEqual(len(self.entries), len(self.index["families"]))

    def test_required_fields(self):
        for name, entry in self.entries.items():
            with self.subTest(name=name):
                self.assertLessEqual(REQUIRED, set(entry))
                self.assertIn(entry["structure"], {"rib", "strip"})
                self.assertIn(entry["cladding"], {"SiO2", "air"})
                self.assertEqual(entry["slab_nm"] == 0, entry["structure"] == "strip")
                self.assertLessEqual(entry["core_nm"] + entry["slab_nm"], entry["film_nm"])

    def test_entries_match_the_data(self):
        for name, entry in self.entries.items():
            with self.subTest(name=name):
                metadata = json.loads((FAMILIES / name / "family.json").read_text(encoding="utf-8"))
                with np.load(FAMILIES / name / "sections.npz") as sections:
                    widths = sections["w_um"]
                    shape = sections["neff"].shape
                self.assertAlmostEqual(entry["wavelength_nm"], metadata["wavelength_m"] * 1e9, places=6)
                self.assertAlmostEqual(entry["sidewall_deg"], metadata["sidewall_deg"], places=6)
                self.assertEqual((entry["n_sections"], entry["n_modes"]), shape)
                self.assertAlmostEqual(entry["width_um"][0], float(widths[0]), places=9)
                self.assertAlmostEqual(entry["width_um"][1], float(widths[-1]), places=9)
                steps = np.diff(widths)
                if entry["width_step_um"] is None:
                    self.assertGreater(float(steps.max() - steps.min()), 1e-9)
                else:
                    np.testing.assert_allclose(steps, entry["width_step_um"], rtol=0, atol=1e-9)


if __name__ == "__main__":
    unittest.main()
