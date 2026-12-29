"""Tests for the comparison between operators."""

import contextlib
import csv
import io
import json
import math
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import agreement
import operator_agreement as script
import results_table

# Shrout & Fleiss (1979), table 2: six targets and four judges
SHROUT_FLEISS = np.array([[9, 2, 5, 8], [6, 1, 3, 2], [8, 4, 6, 8], [7, 1, 2, 6], [10, 5, 6, 9], [6, 2, 4, 7]])
# Bland & Altman (1986): peak flow with two meters, first measurement (l/min)
LARGE_METER = [494, 395, 516, 434, 476, 557, 413, 442, 650, 433, 417, 656, 267, 478, 178, 423, 427]
MINI_METER = [512, 430, 520, 428, 500, 600, 364, 380, 658, 445, 432, 626, 260, 477, 259, 350, 451]


class IccTests(unittest.TestCase):
    def test_published_example(self):
        icc, low, high = agreement.icc_2_1(SHROUT_FLEISS)
        self.assertAlmostEqual(icc, 0.2898, places=4)
        self.assertAlmostEqual(low, 0.0188, places=3)
        self.assertAlmostEqual(high, 0.7611, places=3)

    def test_a_constant_difference_lowers_it(self):
        images = np.arange(10.0)
        self.assertEqual(agreement.icc_2_1(np.column_stack([images, images])), (1.0, 1.0, 1.0))
        icc, low, high = agreement.icc_2_1(np.column_stack([images, images + 5]))
        self.assertLess(icc, 0.6)
        self.assertTrue(low < icc < high)

    def test_not_defined_without_enough_data(self):
        for ratings in (np.ones((1, 3)), np.ones((5, 1)), np.ones((5, 2))):
            self.assertTrue(all(math.isnan(value) for value in agreement.icc_2_1(ratings)))

    def test_the_interval_contains_the_true_value_95_percent_of_the_times(self):
        generator = np.random.default_rng(4)
        true_icc = 9 / (9 + 1 + 2)
        inside = 0
        for _ in range(600):
            ratings = (generator.normal(0, 3, (20, 1)) + generator.normal(0, 1, (1, 3))
                       + generator.normal(0, 2 ** 0.5, (20, 3)))
            _, low, high = agreement.icc_2_1(ratings)
            inside += low <= true_icc <= high
        self.assertTrue(0.92 < inside / 600 < 0.98, inside / 600)

    def test_the_bootstrap_uses_the_same_icc(self):
        self.assertAlmostEqual(agreement._icc_only(SHROUT_FLEISS), agreement.icc_2_1(SHROUT_FLEISS)[0])

    def test_two_images_of_a_brain_are_not_independent(self):
        generator = np.random.default_rng(1)
        ratings = generator.normal(0, 2, (15, 1)) + generator.normal(0, 1, (15, 2))
        repeated = np.repeat(ratings, 2, axis=0)  # Hemispheres that add no information
        separate = agreement.bootstrap_icc(repeated, range(30), ["ZT2"] * 30)
        by_brain = agreement.bootstrap_icc(repeated, np.repeat(range(15), 2), ["ZT2"] * 30)
        self.assertGreater(by_brain[1] - by_brain[0], 1.2 * (separate[1] - separate[0]))


class BlandAltmanTests(unittest.TestCase):
    def test_published_example(self):
        result = agreement.bland_altman(LARGE_METER, MINI_METER)
        self.assertAlmostEqual(result["bias"], -2.1, places=1)
        self.assertAlmostEqual(result["sd"], 38.8, places=1)
        self.assertAlmostEqual(result["bias_ci_low"], -22.0, delta=0.1)
        self.assertAlmostEqual(result["bias_ci_high"], 17.8, delta=0.1)
        self.assertAlmostEqual(result["upper_limit"], result["bias"] + 1.96 * result["sd"])

    def test_exchanging_the_operators_changes_only_the_sign(self):
        one = agreement.bland_altman(LARGE_METER, MINI_METER)
        other = agreement.bland_altman(MINI_METER, LARGE_METER)
        self.assertAlmostEqual(one["bias"], -other["bias"])
        self.assertAlmostEqual(one["upper_limit_ci_high"], -other["lower_limit_ci_low"])


class WelchTests(unittest.TestCase):
    def test_against_scipy(self):
        first, second = np.array([5.1, 6.3, 7.7, 4.2, 9.0]), np.array([1.1, 2.0, 1.4, 1.9, 2.2, 1.0, 1.7])
        result = agreement.welch(first, second)
        self.assertAlmostEqual(result["p_value"], stats.ttest_ind(first, second, equal_var=False).pvalue)
        for limit in ("ci_low", "ci_high"):  # At the end of the interval, p = 0.05
            self.assertAlmostEqual(
                stats.ttest_ind(first - result[limit], second, equal_var=False).pvalue, 0.05)

    def test_hedges_g(self):
        # Pooled SD of 1, difference of 2 and correction of 1 - 3 / (4 * 6 - 9)
        self.assertAlmostEqual(agreement.welch([3, 4, 5], [1, 2, 3])["hedges_g"], 2 * 0.8)

    def test_a_group_with_one_brain_has_no_interval(self):
        result = agreement.welch([3.0], [1.0, 2.0])
        self.assertEqual(result["difference"], 1.5)
        self.assertTrue(math.isnan(result["p_value"]))


class ScriptTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.folder = Path(folder.name)
        self.output = self.folder / "agreement"
        generator = np.random.default_rng(7)
        self.key = [{"blind_filename": f"img_{i:02}.czi", "original_filename": f"original {i}.czi",
                     "condition": "ZT2" if i < 12 else "ZT14", "brain": f"C{i // 2 % 6}"} for i in range(24)]
        self.truth = {row["blind_filename"]: (30 if row["condition"] == "ZT2" else 15) * generator.lognormal(0, 0.2)
                      for row in self.key}
        self.write_key()
        self.write("Ana", {image: value for image, value in self.truth.items()})
        self.write("Luis", {image: 1.2 * value for image, value in self.truth.items()})

    def write_key(self):
        with open(self.folder / "key.csv", "w", newline="", encoding="utf-8") as key_file:
            writer = csv.DictWriter(key_file, list(self.key[0]))
            writer.writeheader()
            writer.writerows(self.key)

    def write(self, name, values, **others):
        path = self.folder / f"{name}.csv"
        if path.exists():
            path.unlink()
        for image, value in values.items():
            results_table.append_row(str(path), {"image_filename": image, "spread_xy_um": value,
                                                 "observation": 'two\nlines, "quoted"', **others})

    def write_record(self, name, image, sigma):
        folder = self.folder / f"{name}_records"
        folder.mkdir(exist_ok=True)
        (folder / f"img_{image}-{name}.json").write_text(json.dumps({
            "record_format": 1, "channel": 1,
            "steps": [{"filter": "gaussian", "sigma": sigma}, {"filter": "triangle", "threshold": sigma * 3}],
            "voxel_size_um": {axis: {"value": 0.1, "source": "file"} for axis in "xyz"}}))

    def run_script(self, *options, names=("Ana", "Luis")):
        """Exit code, printed text and warnings."""
        printed, errors = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(printed), contextlib.redirect_stderr(errors):
            try:
                code = script.main([*(f"{name}={self.folder / name}.csv" for name in names),
                                    "--key", str(self.folder / "key.csv"), "-o", str(self.output), *options])
            except SystemExit as stop:
                code = stop.code
        return code, printed.getvalue(), errors.getvalue()

    def read(self, name):
        with open(self.output / name, newline="", encoding="utf-8") as table:
            return list(csv.DictReader(table))

    def test_known_differences_between_operators(self):
        self.assertEqual(self.run_script()[0], 0)
        self.assertEqual({path.name for path in self.output.iterdir()}, set(script.OUTPUT_FILES))

        ratio = next(row for row in self.read("bland_altman.csv") if row["scale"] == "ratio")
        for column in ("bias", "lower_limit", "upper_limit"):
            self.assertAlmostEqual(float(ratio[column]), 1 / 1.2)

        ratings = np.array([[value, 1.2 * value] for value in self.truth.values()])
        rows = self.read("icc.csv")
        self.assertEqual([row["images_from"] for row in rows], ["all", "ZT2", "ZT14"])
        self.assertAlmostEqual(float(rows[0]["icc_2_1"]), agreement.icc_2_1(ratings)[0])
        self.assertAlmostEqual(float(rows[1]["icc_2_1"]), agreement.icc_2_1(ratings[:12])[0])
        self.assertEqual([row["brains"] for row in rows], ["12", "6", "6"])

    def test_the_conditions_are_compared_with_one_value_per_brain(self):
        self.run_script()
        rows = {row["operator"]: row for row in self.read("conditions.csv")}
        values = np.array(list(self.truth.values())).reshape(12, 2).mean(axis=1)
        expected = agreement.welch(values[:6], values[6:])
        self.assertEqual((rows["Ana"]["condition_1"], rows["Ana"]["brains_1"]), ("ZT2", "6"))
        for column in expected:
            self.assertAlmostEqual(float(rows["Ana"][column]), expected[column])
        self.assertAlmostEqual(float(rows["Luis"]["difference"]), 1.2 * expected["difference"])
        self.assertAlmostEqual(float(rows["Ana - Luis"]["difference"]), -0.2 * expected["difference"])

    def test_three_operators(self):
        self.write("Eva", self.truth)
        self.assertEqual(self.run_script(names=("Ana", "Luis", "Eva"))[0], 0)
        self.assertEqual(len(self.read("bland_altman.csv")), 6)
        self.assertEqual({row["operators"] for row in self.read("icc.csv")}, {"3"})

    def test_images_that_someone_did_not_quantify_are_left_out(self):
        values = dict(self.truth)
        del values["img_03.czi"]
        values["img_05.czi"] = ""
        values["other.czi"] = 5
        self.write("Luis", values)
        code, _, errors = self.run_script()
        self.assertEqual(code, 0)
        self.assertIn("img_03.czi was left out: no valid value from Luis", errors)
        self.assertIn("img_05.czi was left out", errors)
        self.assertIn("not in the key and were ignored: other.czi", errors)
        self.assertEqual(len(self.read("measurements.csv")), 22)

    def test_images_marked_by_an_operator_are_excluded(self):
        rows = [{"image_filename": image, "spread_xy_um": value,
                 "observation": "Rota, NO cuantificar" if image == "img_04.czi" else ""}
                for image, value in self.truth.items()]
        (self.folder / "Luis.csv").unlink()
        for row in rows:
            results_table.append_row(str(self.folder / "Luis.csv"), row)
        self.assertNotIn("img_04.czi", self.run_script()[2])
        code, _, errors = self.run_script("--exclude", "no cuantificar", "--overwrite")
        self.assertEqual(code, 0)
        self.assertIn("img_04.czi was excluded by Luis", errors)
        self.assertNotIn("img_04.czi", {row["blind_filename"] for row in self.read("measurements.csv")})

    def test_an_image_with_two_rows_is_rejected(self):
        results_table.append_row(str(self.folder / "Ana.csv"), {"image_filename": "img_03.czi", "spread_xy_um": 9})
        code, _, errors = self.run_script()
        self.assertEqual(code, 2)
        self.assertIn("more than one row for img_03.czi", errors)
        self.assertFalse(self.output.exists())

    def test_files_saved_by_excel(self):
        self.run_script()
        expected = self.read("icc.csv")
        path = self.folder / "Ana.csv"
        lines = ["Image filename;Spread x*y [um2];Observation"]
        lines += [f"{image};{str(value).replace('.', ',')};año" for image, value in self.truth.items()]
        path.write_bytes("\r\n".join(lines).encode("cp1252"))
        self.assertEqual(self.run_script("--overwrite")[0], 0)
        self.assertEqual(self.read("icc.csv"), expected)

    def test_different_filters_are_reported(self):
        for name in ("Ana", "Luis"):
            self.write(name, self.truth, record_id="")
            path = self.folder / f"{name}.csv"
            rows = results_table.read_results(str(path))
            path.unlink()
            for row in rows:
                image = row["image_filename"]
                results_table.append_row(str(path), {**row, "record_id": f"{image}-{name}"})
                self.write_record(name, image, 2 if (name, image) == ("Luis", "img_04.czi") else 1)
        _, _, errors = self.run_script()
        self.assertEqual(errors.strip(), "WARNING - the operators used different filters, channel or voxel "
                                         "size in: img_04.czi")

    def test_results_without_records_are_reported(self):
        self.assertIn("24 images lack some record", self.run_script()[2])

    def test_more_than_two_conditions(self):
        for row in self.key[:4]:
            row["condition"] = "ZT8"
        self.write_key()
        code, _, errors = self.run_script()
        self.assertEqual(code, 0)
        self.assertIn("ZT2, ZT8, ZT14", errors)
        self.assertFalse((self.output / "conditions.csv").exists())
        self.assertEqual(self.run_script("--conditions", "ZT14", "ZT8", "--overwrite")[0], 0)
        self.assertEqual(self.read("conditions.csv")[0]["condition_1"], "ZT14")
        # The comparison of a previous analysis does not stay with the new one
        self.assertEqual(self.run_script("--overwrite")[0], 0)
        self.assertFalse((self.output / "conditions.csv").exists())

    def test_previous_results_are_not_replaced_by_accident(self):
        self.output.mkdir()
        (self.output / "icc.csv").write_text("previous")
        self.assertEqual(self.run_script()[0], 2)
        self.assertEqual((self.output / "icc.csv").read_text(), "previous")

    def test_wrong_arguments(self):
        self.assertEqual(self.run_script(names=("Ana",))[0], 2)
        self.assertEqual(self.run_script(names=("Ana", "Ana"))[0], 2)
        self.assertEqual(self.run_script("--conditions", "ZT2", "ZT5")[0], 2)
        self.assertFalse(self.output.exists())


if __name__ == "__main__":
    unittest.main()
