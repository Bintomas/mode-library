"""Power, phase, and composition checks for the public modal-family interface."""

import unittest

import numpy as np

from modelib import Family


class FamilyTests(unittest.TestCase):
    def test_uniform_waveguide_has_only_phase(self):
        neff = np.array([[1.9, 1.8]])
        family = Family([1.0], neff, [[.99, .03]], [[.7, .8]], [[1, 2]],
                        np.empty((0, 2, 2)), 1550e-9)
        actual = family.transmission([(0., 1.), (7., 1.)])
        amplitude_error = np.max(abs(abs(actual) - np.eye(2)))
        phase_error = np.max(abs(actual - np.diag(np.exp(2j * np.pi * neff[0] * 7/1.55))))
        print(f"modelib uniform maximum amplitude error={amplitude_error:.12g}, phase error={phase_error:.12g}")
        self.assertLessEqual(amplitude_error, 1e-9)
        self.assertLessEqual(phase_error, 1e-9)

    def test_uniform_10_mm_clamps_numerical_gain(self):
        neff = np.array([[1.9-1e-6j, 1.8+1e-6j]])
        args = ([1.0], neff, [[.99, .03]], [[.7, .8]], [[1, 2]], np.empty((0, 2, 2)), 1550e-9)
        path = [(0., 1.), (10_000., 1.)]
        family, unclamped = Family(*args), Family(*args, clamp_negative_imag=False).subset(1., 1.)
        actual = np.sum(abs(family.transmission(path))**2, axis=0)
        raw = np.sum(abs(unclamped.transmission(path))**2, axis=0)
        print(f"modelib 10 mm maximum column power={actual.max():.12g}, unclamped={raw.max():.12g}")
        self.assertTrue(np.all(actual <= 1+1e-12))
        self.assertGreater(raw[0], 1+1e-12)
        self.assertAlmostEqual(actual[1], np.exp(-4*np.pi*1e-6*10_000/1.55), places=12)
        np.testing.assert_array_equal(family.neff, neff)

    def test_composition_across_partial_cells_and_reversal(self):
        beta = np.array([[1.7, 1.5], [1.9, 1.6], [2.0, 1.8]])
        overlaps = np.array([[[.99, -.06j], [-.08j, 1.01]], [[1., .13], [-.12, .98]]])
        family = Family([1., 2., 3.], beta, np.tile([.9, .1], (3, 1)), np.ones((3, 2)),
                        np.tile([1, 2], (3, 1)), overlaps, 1550e-9)
        path = [(0., 1.), (8., 3.), (16., 1.)]
        for method in ("endpoint", "midpoint"):
            with self.subTest(method=method):
                whole = family.transmission(path, method=method)
                first = family.transmission([(0., 1.), (2., 1.5)], method=method)
                second = family.transmission([(2., 1.5), *path[1:]], method=method)
                error = np.max(abs(whole - second @ first))
                power = np.max(np.sum(abs(whole)**2, axis=0))
                print(f"modelib {method} split max error={error:.12g}, total power max={power:.12g}")
                self.assertLessEqual(error, 1e-9)
                self.assertLessEqual(power, 1+1e-6)
        np.testing.assert_allclose(family.dwell_lengths(path), [4., 8., 4.], atol=1e-12)


if __name__ == "__main__":
    unittest.main()
