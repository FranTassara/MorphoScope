"""Numerical tests for filters, thresholds and region of interest."""

import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import preprocessing as pp


class ThresholdTests(unittest.TestCase):
    def test_threshold_is_exclusive_and_keeps_intensity(self):
        stack = np.array([[[1, 5, 6, 200]]], dtype=np.uint8)
        result = pp.apply_threshold(stack, 5)
        np.testing.assert_array_equal(result, [[[0, 0, 6, 200]]])
        self.assertEqual(result.dtype, np.uint8)

    def test_input_is_not_modified(self):
        stack = np.arange(27, dtype=np.uint8).reshape(3, 3, 3)
        original = stack.copy()
        pp.apply_threshold(stack, 10)
        pp.apply_mask(stack, np.zeros((3, 3), dtype=bool))
        np.testing.assert_array_equal(stack, original)

    def test_percent_of_max(self):
        stack = np.array([[[0, 50, 200]]], dtype=np.uint8)
        self.assertAlmostEqual(pp.percent_of_max_threshold(stack, 2.0), 4.0)

    def test_triangle_separates_signal_from_background(self):
        rng = np.random.default_rng(0)
        stack = rng.poisson(5, size=(5, 60, 60)).astype(np.uint8)
        stack[:, 20:30, 20:30] = 180
        threshold = pp.triangle_threshold(stack)
        self.assertGreater(threshold, 5)
        self.assertLess(threshold, 180)

    def test_triangle_ignores_the_padding(self):
        rng = np.random.default_rng(0)
        image = rng.poisson(5, size=(5, 60, 60)).astype(np.uint8)
        image[:, 20:30, 20:30] = 180
        padded = np.zeros((5, 60, 100), dtype=np.uint8)
        padded[:, :, 20:80] = image
        region = (slice(0, 60), slice(20, 80))
        self.assertEqual(pp.triangle_threshold(padded, region), pp.triangle_threshold(image))
        self.assertNotEqual(pp.triangle_threshold(padded), pp.triangle_threshold(image))


class FilterTests(unittest.TestCase):
    def test_median_does_not_mix_slices(self):
        stack = np.zeros((3, 9, 9), dtype=np.uint8)
        stack[1] = 100
        np.testing.assert_array_equal(pp.apply_median(stack, 3), stack)

    def test_gaussian_mixes_slices_and_preserves_range(self):
        stack = np.zeros((5, 9, 9), dtype=np.uint8)
        stack[2] = 100
        result = pp.apply_gaussian(stack, 1.0)
        self.assertGreater(result[1, 4, 4], 1)
        self.assertLessEqual(result.max(), 100)


class PolygonTests(unittest.TestCase):
    def test_first_axis_is_x(self):
        # Wide rectangle: x from 1 to 8, y from 1 to 3
        mask = pp.polygon_mask([(0.5, 0.5), (8.5, 0.5), (8.5, 3.5), (0.5, 3.5)], (12, 6))
        expected = np.zeros((12, 6), dtype=bool)
        expected[1:9, 1:4] = True
        np.testing.assert_array_equal(mask, expected)

    def test_repeated_closing_vertex_changes_nothing(self):
        triangle = [(1.2, 1.1), (15.3, 4.0), (6.7, 17.9)]
        np.testing.assert_array_equal(
            pp.polygon_mask(triangle, (20, 20)),
            pp.polygon_mask(triangle + [triangle[0]], (20, 20)))

    def test_mask_applies_to_every_slice(self):
        stack = np.ones((4, 5, 5), dtype=np.uint8)
        mask = np.zeros((5, 5), dtype=bool)
        mask[2, 3] = True
        result = pp.apply_mask(stack, mask)
        self.assertEqual(result.sum(), 4)
        self.assertTrue(np.all(result[:, 2, 3] == 1))


class CropTests(unittest.TestCase):
    def test_both_ends_are_included(self):
        stack = np.arange(6).reshape(6, 1, 1)
        np.testing.assert_array_equal(pp.crop_z(stack, 1, 3).ravel(), [1, 2, 3])


if __name__ == "__main__":
    unittest.main()
