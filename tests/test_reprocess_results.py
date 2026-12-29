"""Tests for the script that applies other filters to a results file."""

import argparse
import contextlib
import io
import unittest

import test_threshold_sweep as base
from test_threshold_sweep import GAUSSIAN, MEDIAN, PERCENT, TRIANGLE

import records
import reprocess_results as script
import results_table
from image_io import load_image


class FilterTests(unittest.TestCase):
    def test_filters_of_the_command_line(self):
        for text, step in (("percent:3", {"filter": "percent_of_max", "percent": 3.0}), ("triangle", TRIANGLE),
                           ("gaussian:1", GAUSSIAN), ("median:3", MEDIAN)):
            self.assertEqual(script.parse_filter(text), step)

    def test_invalid_filters(self):
        for text in ("percent", "percent:0", "percent:nan", "triangle:3", "median:1.5", "other:3"):
            with self.subTest(text=text), self.assertRaises(argparse.ArgumentTypeError):
                script.parse_filter(text)


class ReprocessTests(base.SweepCase):
    def setUp(self):
        super().setUp()
        self.results = str(self.folder / "results.csv")
        self.output = str(self.folder / "filtered.csv")

    def quantify(self, *steps, observation="", vertices=base.VERTICES):
        """What the window leaves after a quantification."""
        record = self.make_record(*steps, vertices=vertices)
        records.save_record(record, self.results)
        results_table.append_row(self.results, {**record["results"], "image_filename": self.image_path.name,
                                                "observation": observation, "record_id": record["record_id"]})
        return record

    def run_script(self, *filters, options=()):
        errors = io.StringIO()
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(errors):
            try:
                code = script.main([self.results, "-o", self.output, "--filters", *filters, *options])
            except SystemExit as stop:
                code = stop.code
        return code, errors.getvalue()

    def test_filtering_afterwards_is_the_same_as_filtering_before(self):
        image = load_image(str(self.image_path))
        for steps in ([PERCENT], [TRIANGLE], [GAUSSIAN, TRIANGLE], [MEDIAN, PERCENT]):
            with self.subTest(steps=[step["filter"] for step in steps]):
                before = self.make_record(*steps)
                after = script.reprocess(self.make_record(), image, steps)
                self.assertEqual(after["results"], before["results"])
                self.assertEqual(after["steps"], before["steps"])
                self.assertEqual(after["threshold"], before["threshold"])

    def test_the_new_file_has_its_own_records(self):
        original = self.quantify(observation="note")
        content = (self.folder / "results.csv").read_bytes()
        self.assertEqual(self.run_script("percent:20"), (0, ""))
        row = results_table.read_results(self.output)[0]
        expected = self.make_record(PERCENT)["results"]
        self.assertAlmostEqual(float(row["spread_xy_um"]), expected["spread_xy_um"])
        self.assertAlmostEqual(float(row["axonal_volume (integrated intensity)"]), expected["integrated_intensity"])
        self.assertEqual((row["image_filename"], row["observation"]), (self.image_path.name, "note"))
        record = records.load_record(records.find_record(self.output, row["record_id"]))
        self.assertEqual(record["reprocessed_from"], original["record_id"])
        self.assertEqual(record["polygon"], original["polygon"])
        self.assertEqual((self.folder / "results.csv").read_bytes(), content)

    def test_records_whose_row_was_deleted_are_not_used(self):
        self.quantify(vertices=base.VERTICES[:3])
        (self.folder / "results.csv").unlink()
        valid = self.quantify()
        self.assertEqual(self.run_script("triangle")[0], 0)
        rows = results_table.read_results(self.output)
        self.assertEqual(len(rows), 1)
        record = records.load_record(records.find_record(self.output, rows[0]["record_id"]))
        self.assertEqual(record["reprocessed_from"], valid["record_id"])

    def test_a_row_without_record_does_not_stop_the_others(self):
        results_table.append_row(self.results, {"image_filename": "old.tif", "spread_xy_um": 3})
        self.quantify()
        code, errors = self.run_script("triangle")
        self.assertEqual(code, 1)
        self.assertIn("old.tif: its record was not found", errors)
        self.assertEqual(len(results_table.read_results(self.output)), 1)

    def test_existing_results_are_not_modified(self):
        self.quantify()
        content = (self.folder / "results.csv").read_bytes()
        self.output = self.results
        self.assertEqual(self.run_script("triangle")[0], 2)
        self.assertEqual((self.folder / "results.csv").read_bytes(), content)


if __name__ == "__main__":
    unittest.main()
