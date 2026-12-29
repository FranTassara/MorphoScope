"""Tests for the script that repeats quantifications with other thresholds."""

import contextlib
import csv
import io
import os
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import tifffile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import preprocessing as pp
import processors
import records
import threshold_sweep as sweep
from image_io import load_image
from measurement import repeat_measurement

TRIANGLE = {"filter": "triangle"}
PERCENT = {"filter": "percent_of_max", "percent": 20.0}
GAUSSIAN = {"filter": "gaussian", "sigma": 1.0}
MEDIAN = {"filter": "median", "size": 3}
VERTICES = [(3.2, 4.1), (35.7, 3.3), (36.4, 25.8), (4.9, 26.2)]


class SweepCase(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.folder = Path(folder.name)
        self.image_path = self.folder / "ZT2 brain 1.tif"
        self.write_image(self.image_path, seed=3)

    @staticmethod
    def write_image(path, seed):
        """An elongated bright structure over a noisy background."""
        z, y, x = np.mgrid[:5, :30, :40]
        signal = 180 * np.exp(-((x - 20) / 9) ** 2 - ((y - 15) / 4) ** 2 - ((z - 2) / 1.5) ** 2)
        noise = np.random.default_rng(seed).poisson(6, size=signal.shape)
        tifffile.imwrite(str(path), np.clip(signal + noise, 0, 255).astype(np.uint8),
                         imagej=True, metadata={"axes": "ZYX"})

    def make_record(self, *steps, vertices=VERTICES):
        """Quantify the image as the window does, and return its record."""
        image = load_image(str(self.image_path))
        stack, applied = image.channels[0], []
        for step in steps:
            stack, step = pp.run_step(stack, step, image.region)
            applied.append(step)
        record = records.build_record(
            str(self.image_path), image, (0.2, 0.2, 1.0), ("edited",) * 3, 1, applied,
            vertices, 700.0, (1, 3), {})
        record["results"] = repeat_measurement(image, record)
        return record

    def sweep(self, record, **options):
        return list(sweep.sweep_record(record, load_image(str(self.image_path)), **options))


class SweepRecordTests(SweepCase):
    def test_the_recorded_threshold_gives_the_recorded_result(self):
        for steps in ([TRIANGLE], [PERCENT], [GAUSSIAN, PERCENT], [PERCENT, GAUSSIAN],
                      [MEDIAN, TRIANGLE, GAUSSIAN], [PERCENT, TRIANGLE]):
            with self.subTest(steps=[step["filter"] for step in steps]):
                record = self.make_record(*steps)
                rows = [row for row in self.sweep(record) if row["reproduces_record"] != ""]
                self.assertEqual(len(rows), 1)
                self.assertIs(rows[0]["reproduces_record"], True)
                self.assertEqual(rows[0]["complexity_um2"], record["results"]["spread_xy_um"])

    def test_a_different_result_is_detected(self):
        record = self.make_record(PERCENT)
        record["results"]["spread_xy_um"] *= 1.001
        self.assertIn(False, [row["reproduces_record"] for row in self.sweep(record)])

    def test_one_row_per_reference_and_factor(self):
        rows = self.sweep(self.make_record(PERCENT))
        self.assertEqual([(row["reference"], row["factor"]) for row in rows],
                         [(reference, factor) for reference in sweep.REFERENCES for factor in sweep.FACTORS])
        for row in rows:
            self.assertEqual(tuple(row), sweep.COLUMNS)

    def test_thresholds_are_multiples_of_each_reference(self):
        record = self.make_record(PERCENT)
        image = load_image(str(self.image_path))
        expected = {"triangle": pp.triangle_threshold(image.channels[0]),
                    "record": 0.2 * image.channels[0].max()}
        for row in self.sweep(record):
            self.assertAlmostEqual(row["threshold"], row["factor"] * expected[row["reference"]])

    def test_every_row_matches_a_direct_measurement(self):
        """Independent of the shortcut that skips equivalent thresholds."""
        image = load_image(str(self.image_path))
        mask = pp.polygon_mask(VERTICES, image.channels[0].shape[1:])
        for row in self.sweep(self.make_record(PERCENT)):
            selected = (image.channels[0] > row["threshold"])[1:4] & mask
            self.assertEqual(row["voxels_above_threshold"], np.count_nonzero(selected))
            self.assertEqual(row["pixels_above_threshold"], np.count_nonzero(selected.any(axis=0)))
            self.assertAlmostEqual(row["complexity_um2"], row["spread_x_um"] * row["spread_y_um"])

    def test_triangle_is_calculated_after_the_previous_filters(self):
        record = self.make_record(GAUSSIAN, PERCENT)
        blurred = pp.apply_gaussian(load_image(str(self.image_path)).channels[0], 1.0)
        self.assertAlmostEqual(self.sweep(record)[0]["reference_threshold"], pp.triangle_threshold(blurred))

    def test_a_record_without_threshold(self):
        rows = self.sweep(self.make_record(GAUSSIAN))
        recorded = [row for row in rows if row["reference"] == "record"]
        self.assertEqual([(row["factor"], row["threshold"]) for row in recorded], [(1.0, 0.0)])
        self.assertIs(recorded[0]["reproduces_record"], True)
        self.assertEqual(recorded[0]["recorded_method"], "none")
        self.assertEqual(len(rows), 1 + len(sweep.FACTORS))

    def test_a_threshold_above_every_voxel_leaves_empty_cells(self):
        row = self.sweep(self.make_record(PERCENT), factors=(100.0,), references=("record",))[0]
        self.assertEqual((row["voxels_above_threshold"], row["pixels_above_threshold"]), (0, 0))
        self.assertEqual((row["complexity_um2"], row["spread_x_um"], row["spread_y_px"]), ("", "", ""))

    def test_the_polygon_identifier_depends_only_on_the_vertices(self):
        first, second = self.make_record(PERCENT), self.make_record(TRIANGLE)
        other = self.make_record(PERCENT, vertices=VERTICES[:3])
        self.assertEqual(sweep.polygon_id(first), sweep.polygon_id(second))
        self.assertNotEqual(sweep.polygon_id(first), sweep.polygon_id(other))


class CommandLineTests(SweepCase):
    def setUp(self):
        super().setUp()
        self.record_path = Path(records.save_record(self.make_record(PERCENT), str(self.folder / "results.csv")))
        self.output = self.folder / "sweep.csv"

    def run_script(self, *options):
        """Exit code and error messages."""
        errors = io.StringIO()
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(errors):
            try:
                code = sweep.main([str(self.record_path.parent), "-o", str(self.output), *options])
            except SystemExit as stop:
                code = stop.code
        return code, errors.getvalue()

    def read(self):
        with open(self.output, newline="", encoding="utf-8") as table:
            return list(csv.DictReader(table))

    def test_table_of_a_folder_of_records(self):
        records.save_record(self.make_record(TRIANGLE), str(self.folder / "results.csv"))
        self.assertEqual(self.run_script(), (0, ""))
        rows = self.read()
        self.assertEqual(tuple(rows[0]), sweep.COLUMNS)
        self.assertEqual(len(rows), 2 * len(sweep.REFERENCES) * len(sweep.FACTORS))
        self.assertEqual(len({row["record_id"] for row in rows}), 2)

    def test_factors_and_references_can_be_chosen(self):
        self.assertEqual(self.run_script("--factors", "1", "4", "--references", "record")[0], 0)
        self.assertEqual([(row["reference"], row["factor"]) for row in self.read()],
                         [("record", "1.0"), ("record", "4.0")])

    def test_an_existing_table_is_not_replaced_by_accident(self):
        self.output.write_text("mine")
        code, errors = self.run_script()
        self.assertEqual(code, 2)
        self.assertIn("already exists", errors)
        self.assertEqual(self.output.read_text(), "mine")
        self.assertEqual(self.run_script("--overwrite")[0], 0)
        self.assertEqual(len(self.read()), len(sweep.REFERENCES) * len(sweep.FACTORS))

    def test_a_renamed_image_is_recognized_by_its_content(self):
        images = self.folder / "images"
        images.mkdir()
        self.write_image(images / "another.tif", seed=8)
        self.image_path.rename(images / "k7f3.tif")
        self.assertEqual(self.run_script("--images", str(images))[0], 0)
        self.assertEqual({row["reproduces_record"] for row in self.read()}, {"", "True"})

    def test_a_missing_image_does_not_stop_the_others(self):
        lost = self.make_record(PERCENT)
        lost["input"]["filename"] = "A lost.tif"
        records.save_record(lost, str(self.folder / "results.csv"))
        code, errors = self.run_script()
        self.assertEqual(code, 1)
        self.assertIn("A lost.tif was not found", errors)
        self.assertEqual({row["image_filename"] for row in self.read()}, {self.image_path.name})

    def test_a_modified_image_is_not_measured(self):
        self.write_image(self.image_path, seed=8)
        code, errors = self.run_script()
        self.assertEqual(code, 1)
        self.assertIn("modified", errors)
        self.assertEqual(self.read(), [])

    def test_invalid_options_do_not_create_the_table(self):
        for options in (["--factors", "0"], ["--processors", "9999"], ["--processors", "a"]):
            with self.subTest(options=options):
                self.assertEqual(self.run_script(*options)[0], 2)
                self.assertFalse(self.output.exists())


class ProcessorTests(unittest.TestCase):
    def test_list(self):
        self.assertEqual(processors.processor_list("8,10"), [8, 10])

    def test_processors_that_do_not_exist_are_rejected(self):
        for numbers in ([], [-1], [os.cpu_count()]):
            with self.subTest(numbers=numbers), self.assertRaises(ValueError):
                processors.use_only(numbers)


if __name__ == "__main__":
    unittest.main()
