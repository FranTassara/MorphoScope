"""Tests for the loaders, with small files written to a temporary folder."""

import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
import tifffile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import image_io


class TifTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = str(Path(folder.name) / "stack.tif")

    def test_single_channel_is_returned_as_z_x_y(self):
        data = np.arange(3 * 4 * 5, dtype=np.uint8).reshape(3, 4, 5)  # Z, Y, X
        tifffile.imwrite(self.path, data, imagej=True, metadata={"axes": "ZYX", "spacing": 0.7})
        image = image_io.load_image(self.path)
        self.assertEqual(len(image.channels), 1)
        np.testing.assert_array_equal(image.channels[0], data.transpose(0, 2, 1))
        self.assertAlmostEqual(image.voxel_size[2], 0.7)
        self.assertEqual(image.dimensions, (5, 4, 3))  # width, height, depth
        self.assertEqual(image.region, (slice(0, 5), slice(0, 4)))

    def test_channels_are_separated(self):
        data = np.arange(3 * 2 * 4 * 5, dtype=np.uint8).reshape(3, 2, 4, 5)  # Z, C, Y, X
        tifffile.imwrite(self.path, data, imagej=True, metadata={"axes": "ZCYX"})
        image = image_io.load_image(self.path)
        self.assertEqual(image.channel_names, ["Channel 1", "Channel 2"])
        for c in range(2):
            np.testing.assert_array_equal(image.channels[c], data[:, c].transpose(0, 2, 1))

    def load_calibrated(self, unit, pixels_per_unit=(10.623103, 5.0), spacing=0.7):
        metadata = {"axes": "ZYX", "spacing": spacing}
        if unit is not None:
            metadata["unit"] = unit
        tifffile.imwrite(self.path, np.zeros((3, 4, 5), dtype=np.uint8), imagej=True,
                         resolution=pixels_per_unit, metadata=metadata)
        return image_io.load_image(self.path)

    def test_voxel_size_is_read_from_the_file(self):
        for unit in ("micron", "um", "\\u00B5m"):
            with self.subTest(unit=unit):
                image = self.load_calibrated(unit)
                np.testing.assert_allclose(image.voxel_size, (1 / 10.623103, 0.2, 0.7), rtol=1e-6)
                self.assertEqual(image.assumed_axes, ())

    def test_other_length_units_are_converted(self):
        image = self.load_calibrated("nm", pixels_per_unit=(0.01, 0.01), spacing=700)
        np.testing.assert_allclose(image.voxel_size, (0.1, 0.1, 0.7), rtol=1e-6)

    def test_uncalibrated_files_use_the_defaults_and_say_so(self):
        for unit in (None, "pixel"):
            with self.subTest(unit=unit):
                image = self.load_calibrated(unit, pixels_per_unit=(72, 72))
                np.testing.assert_allclose(image.voxel_size, (0.1, 0.1, 0.7))
                self.assertEqual(image.assumed_axes, ("X", "Y"))

    def test_missing_metadata_is_reported(self):
        tifffile.imwrite(self.path, np.zeros((3, 4, 5), dtype=np.uint8),
                         metadata=None, photometric="minisblack")
        image = image_io.load_image(self.path)
        self.assertEqual(image.voxel_size, (0.1, 0.1, 1.0))
        self.assertEqual(image.assumed_axes, ("X", "Y", "Z"))


class CziTests(unittest.TestCase):
    def load(self, data):
        """Load a (C, Z, Y, X) array through a stand-in for pylibCZIrw."""
        size_c, size_z, size_y, size_x = data.shape
        distances = [{"@Id": axis, "Value": value}
                     for axis, value in (("X", "9.2e-8"), ("Y", "9.2e-8"), ("Z", "1e-6"))]
        document = mock.MagicMock()
        document.metadata = {"ImageDocument": {"Metadata": {
            "Information": {"Image": {"SizeX": size_x, "SizeY": size_y,
                                      "SizeZ": size_z, "SizeC": size_c}},
            "Scaling": {"Items": {"Distance": distances}}}}}
        document.read.side_effect = lambda plane: data[plane["C"], plane["Z"]][:, :, np.newaxis]
        czi = mock.MagicMock()
        czi.open_czi.return_value.__enter__.return_value = document
        module = types.ModuleType("pylibCZIrw")
        module.czi = czi
        with mock.patch.dict(sys.modules, {"pylibCZIrw": module}):
            return image_io.load_image("stack.czi")

    def test_padding_maps_back_to_the_original_pixels(self):
        data = np.arange(2 * 3 * 4 * 9, dtype=np.uint16).reshape(2, 3, 4, 9)
        image = self.load(data)
        self.assertEqual(image.channels[0].shape, (3, 9, 9))
        self.assertEqual(image.padding, (0, 2))
        x_pad, y_pad = image.padding
        self.assertEqual(image.channels[1][2, 7 + x_pad, 3 + y_pad], data[1, 2, 3, 7])
        self.assertEqual(image.channels[1].sum(), data[1].sum())

    def test_region_selects_exactly_the_original_image(self):
        for height in (4, 5):  # even and odd amount of padding
            with self.subTest(height=height):
                data = np.arange(1, 3 * height * 9 + 1, dtype=np.uint16).reshape(1, 3, height, 9)
                image = self.load(data)
                x, y = image.region
                np.testing.assert_array_equal(
                    image.channels[0][:, x, y], data[0].transpose(0, 2, 1))

    def test_square_images_are_not_padded(self):
        image = self.load(np.ones((1, 2, 5, 5), dtype=np.uint8))
        self.assertEqual(image.padding, (0, 0))
        self.assertEqual(image.dimensions, (5, 5, 2))
        self.assertAlmostEqual(image.voxel_size[0], 0.092)


class FormatTests(unittest.TestCase):
    def test_unsupported_extension(self):
        with self.assertRaises(ValueError):
            image_io.load_image("stack.png")


if __name__ == "__main__":
    unittest.main()
