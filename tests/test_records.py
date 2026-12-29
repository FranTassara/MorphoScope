"""Tests for the quantification records and the results table."""

import csv
import json
import re
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import preprocessing as pp
import records
import results_table
from config import Config
from image_io import LoadedImage
from measurement import repeat_measurement

VALUES = {key: i for i, key in enumerate(results_table.COLUMNS.values())}

HEADER_V1 = ["Image filename", "Spread x [pixel]", "Spread y [pixel]", "Spread z [pixel]",
             "Spread x*y [pixel2]", "Spread x*y*z [pixel3]", "Spread x [um]", "Spread y [um]",
             "Spread z [um]", "Spread x*y [um2]", "Spread x*y*z [um3]", "Axonal Volume",
             "Fluorescence_px", "Fluorescence_um", "Observation"]


class TemporaryFolder(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.folder = Path(folder.name)


class RecordTests(TemporaryFolder):
    def make(self, padding=(0, 2)):
        """Record of a 12 x 8 image that was padded to 12 x 12."""
        path = self.folder / "ZT2 brain 1.czi"
        path.write_bytes(b"image")
        rng = np.random.default_rng(2)
        stack = np.zeros((4, 12, 12), dtype=np.uint8)
        stack[:, :, 2:10] = rng.integers(1, 200, size=(4, 12, 8))
        image = LoadedImage([stack], ["Channel 1"], (0.1, 0.1, 1.0), (12, 12, 4),
                            padding=padding, original_size=(12, 8))
        _, step = pp.run_step(stack, {"filter": "percent_of_max", "percent": 20.0})
        return image, records.build_record(
            str(path), image, (0.1, 0.1, 1.0), ("file",) * 3, 1, [step],
            [(1.25, 3.5), (10.5, 3.1), (9.7, 9.3)], 20.0, (0, 3), {})

    def test_polygon_is_stored_in_pixels_of_the_original_file(self):
        _, record = self.make()
        self.assertEqual(record["polygon"]["vertices_xy"][0], [1.25, 1.5])
        self.assertEqual(record["input"]["size_xyz"], [12, 8, 4])

    def test_repeating_a_padded_image_puts_the_polygon_back(self):
        image, record = self.make()
        mask = pp.polygon_mask([(1.25, 3.5), (10.5, 3.1), (9.7, 9.3)], (12, 12))
        stack = pp.apply_mask(pp.apply_threshold(image.channels[0], record["steps"][0]["threshold"]), mask)
        result = repeat_measurement(image, record)
        self.assertEqual(result["voxels_above_threshold"], np.count_nonzero(stack))
        self.assertEqual(result["pixels_above_threshold"], np.count_nonzero(stack.any(axis=0)))

    def test_saving_and_reading_changes_nothing(self):
        _, record = self.make()
        path = records.save_record(record, str(self.folder / "results.csv"))
        self.assertEqual(records.load_record(path), record)
        self.assertEqual(Path(path).parent.name, "results_records")

    def test_the_hash_does_not_depend_on_the_name(self):
        (self.folder / "a.tif").write_bytes(b"same")
        (self.folder / "b.tif").write_bytes(b"same")
        self.assertEqual(records.file_sha256(str(self.folder / "a.tif")),
                         records.file_sha256(str(self.folder / "b.tif")))

    def test_other_files_are_rejected(self):
        path = self.folder / "other.json"
        for text in ("{}", "[]", "not json"):
            path.write_text(text)
            with self.subTest(text=text), self.assertRaises(ValueError):
                records.load_record(str(path))

    def test_records_of_newer_versions_are_rejected(self):
        _, record = self.make()
        record["record_format"] = records.RECORD_FORMAT + 1
        path = self.folder / "new.json"
        path.write_text(json.dumps(record))
        with self.assertRaisesRegex(ValueError, "newer"):
            records.load_record(str(path))

    def test_the_recorded_threshold_is_used_instead_of_recalculated(self):
        stack = np.arange(27, dtype=np.uint8).reshape(3, 3, 3)
        result, _ = pp.run_step(stack, {"filter": "triangle", "threshold": 20.0})
        self.assertEqual(np.count_nonzero(result), 6)


class ResultsTableTests(TemporaryFolder):
    def setUp(self):
        super().setUp()
        self.path = str(self.folder / "results.csv")

    def read(self, delimiter=","):
        with open(self.path, newline="", encoding="utf-8") as csv_file:
            return list(csv.DictReader(csv_file, delimiter=delimiter))

    def test_new_files_have_every_column(self):
        results_table.append_row(self.path, VALUES)
        self.assertEqual(list(self.read()[0]), list(results_table.COLUMNS))
        self.assertEqual(self.read()[0]["Record ID"], str(VALUES["record_id"]))

    def test_files_of_earlier_versions_keep_their_columns(self):
        for header, delimiter in ((HEADER_V1, ","), (list(results_table.COLUMNS)[:16], ","), (HEADER_V1, ";")):
            with self.subTest(columns=len(header), delimiter=delimiter):
                Path(self.path).write_text(delimiter.join(header) + "\n")
                results_table.append_row(self.path, VALUES)
                row = self.read(delimiter)[0]
                self.assertEqual(list(row), header)
                self.assertEqual(row["Fluorescence_px" if header is HEADER_V1 else "Fluorescence_px [AU/pixel]"],
                                 str(VALUES["fluorescence_px"]))
                self.assertEqual(row["Observation"], str(VALUES["observation"]))

    def test_other_csv_files_are_not_touched(self):
        Path(self.path).write_text("name,age\n")
        with self.assertRaises(ValueError):
            results_table.append_row(self.path, VALUES)
        self.assertEqual(Path(self.path).read_text(), "name,age\n")


class VersionTests(unittest.TestCase):
    def test_the_citation_has_the_version_of_the_program(self):
        text = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
        self.assertEqual(re.search(r"^version: (.+)$", text, re.M).group(1).strip(), Config.VERSION)


if __name__ == "__main__":
    unittest.main()
