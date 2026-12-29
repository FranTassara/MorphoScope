"""Numerical tests for the fluorescence density of the second channel."""

import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from image_processor import ImageProcessor
from preprocessing import apply_mask


class FluorescenceTests(unittest.TestCase):
    def setUp(self):
        self.processor = ImageProcessor(0.1, 0.1, 1.0)
        rng = np.random.default_rng(0)
        self.stack = rng.poisson(6, size=(4, 80, 80)).astype(np.uint8)
        self.stack[:, 30:50, 30:50] = 100
        self.mask = np.zeros((80, 80), dtype=bool)
        self.mask[20:60, 20:60] = True

    def measure(self, stack, mask):
        return self.processor.calculate_fluorescence(apply_mask(stack, mask), mask)

    def test_empty_space_around_the_roi_changes_nothing(self):
        wide = np.zeros((4, 300, 300), dtype=np.uint8)
        wide[:, 100:180, 100:180] = self.stack
        wide_mask = np.zeros((300, 300), dtype=bool)
        wide_mask[100:180, 100:180] = self.mask
        self.assertEqual(self.measure(wide, wide_mask), self.measure(self.stack, self.mask))

    def test_background_inside_the_roi_is_left_out(self):
        per_pixel, per_um2 = self.measure(self.stack, self.mask)
        self.assertGreater(per_pixel, 90)
        self.assertAlmostEqual(per_um2, per_pixel / 0.01, delta=1)

    def test_uniform_signal_returns_its_intensity(self):
        per_pixel, _ = self.measure(np.full((4, 80, 80), 50, dtype=np.uint8), self.mask)
        self.assertEqual(per_pixel, 50)

    def test_empty_roi_returns_zero(self):
        self.assertEqual(self.measure(self.stack, np.zeros((80, 80), dtype=bool)), (0.0, 0.0))


if __name__ == "__main__":
    unittest.main()
