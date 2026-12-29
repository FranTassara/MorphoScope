"""
Tests of the main window state: what is measured must be what is on screen.

They drive the real window without a display. Dialogs are replaced by a list of
messages, and the log goes to a temporary folder.
"""

import csv
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
import tifffile

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("MPLBACKEND", "Agg")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

try:
    import pyqtgraph
    from PySide6.QtWidgets import QApplication
except ImportError:
    raise unittest.SkipTest("PySide6 and pyqtgraph are needed for the window tests")

import config

# Keep the tests out of the user's log file (MorphoScope opens it on import)
config.Config.LOG_DIR = Path(tempfile.mkdtemp())
config.Config.LOG_FILE = str(config.Config.LOG_DIR / "morphoscope.log")

import MorphoScope
from image_io import load_image
from measurement import repeat_measurement
from records import load_record

SQUARE = [(5.5, 5.5), (24.5, 5.5), (24.5, 24.5), (5.5, 24.5)]
SMALL = [(10.5, 10.5), (20.5, 10.5), (20.5, 20.5), (10.5, 20.5)]


class WindowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.folder = Path(folder.name)
        self.messages = []
        for kind in ("information", "warning", "critical"):
            patcher = mock.patch.object(
                MorphoScope.QMessageBox, kind,
                side_effect=lambda *args, kind=kind: self.messages.append((kind, args[1])))
            patcher.start()
            self.addCleanup(patcher.stop)

        self.window = MorphoScope.MyMainWindow()
        self.window.csv_file_path = str(self.folder / "results.csv")
        # A: uniform intensity 100. B: uniform intensity 50
        self.add_image("a.tif", np.full((6, 40, 40), 100, dtype=np.uint8))
        self.add_image("b.tif", np.full((6, 40, 40), 50, dtype=np.uint8))
        self.select(0)

    def add_image(self, name, data):
        path = str(self.folder / name)
        tifffile.imwrite(path, data, imagej=True, metadata={"axes": "ZYX"})
        self.window.ui.listWidget_images.addItem(path)

    def select(self, row):
        self.window.ui.listWidget_images.setCurrentRow(row)

    def draw(self, vertices):
        self.window.enable_polygonal_roi_creation()
        self.window.temp_points = list(vertices)
        self.window.apply_roi_mask()

    def filter(self, name, value):
        self.window.ui.comboBox_filter_type_chP.setCurrentText(name)
        with mock.patch.object(MorphoScope.QInputDialog, "getDouble", return_value=(value, True)):
            self.window.apply_selected_filter("chP")

    def rows(self):
        path = Path(self.window.csv_file_path)
        if not path.exists():
            return []
        with open(path, newline="", encoding="utf-8") as csv_file:
            return list(csv.reader(csv_file))[1:]  # without the header

    def records(self):
        return sorted(self.folder.glob("results_records/*.json"))

    def masked_area(self):
        return np.count_nonzero(self.window.complexity_channel[0])

    # -- Switching images ---------------------------------------------------

    def test_new_image_is_not_measured_with_the_previous_data(self):
        self.draw(SQUARE)
        self.select(1)
        self.window.process()
        self.assertEqual(self.rows(), [])
        self.assertEqual(self.messages[-1][0], "warning")

    def test_each_image_is_measured_with_its_own_data(self):
        for row in (0, 1):
            self.select(row)
            self.draw(SQUARE)
            self.window.process()
        a, b = self.rows()
        self.assertEqual((a[0], b[0]), ("a.tif", "b.tif"))
        self.assertEqual(float(a[11]), 2 * float(b[11]))  # integrated intensity

    def test_cleaning_the_list_discards_the_measurement(self):
        self.draw(SQUARE)
        self.window.clean_list()
        self.assertIsNone(self.window.complexity_channel)
        self.assertEqual(self.window.polygon_points, [])

    # -- Region of interest -------------------------------------------------

    def test_redrawn_polygon_replaces_the_previous_one(self):
        self.draw(SQUARE)
        self.assertEqual(self.masked_area(), 19 * 19)
        self.draw(SMALL)
        self.assertEqual(self.masked_area(), 10 * 10)
        self.assertEqual(self.window.polygon_points, SMALL)

    def test_starting_a_new_polygon_discards_the_mask(self):
        self.draw(SQUARE)
        self.window.enable_polygonal_roi_creation()
        self.window.process()
        self.assertEqual(self.rows(), [])

    def test_dragged_polygon_moves_the_mask(self):
        self.draw(SMALL)
        self.window.roi.setPos((7, 3))
        self.assertEqual(self.window.polygon_points, [(x + 7, y + 3) for x, y in SMALL])
        inside = np.argwhere(self.window.complexity_channel[0])
        np.testing.assert_array_equal(inside.min(axis=0), [18, 14])
        np.testing.assert_array_equal(inside.max(axis=0), [27, 23])

    def test_moved_vertex_updates_the_mask(self):
        self.draw(SMALL)
        handle = self.window.roi.getHandles()[2]
        self.window.roi.movePoint(handle, pyqtgraph.Point(30.5, 30.5))
        self.assertEqual(self.window.polygon_points[2], (30.5, 30.5))
        self.assertGreater(self.masked_area(), 10 * 10)

    def test_a_click_adds_one_vertex_after_redrawing(self):
        self.draw(SQUARE)
        self.draw(SMALL)
        self.window.enable_polygonal_roi_creation()
        event = mock.Mock()
        event.scenePos.return_value = pyqtgraph.QtCore.QPointF(10, 10)
        self.window.ui.graphWidget.view.scene().sigMouseClicked.emit(event)
        self.assertEqual(len(self.window.temp_points), 1)

    # -- Filters ------------------------------------------------------------

    def test_filter_after_the_roi_is_measured(self):
        self.window.current_image_data[0][:, :15, :] = 10
        self.draw(SQUARE)
        self.filter("Manual Threshold", 50.0)
        self.assertEqual(self.masked_area(), 10 * 19)
        self.window.undo_filter("chP")
        self.assertEqual(self.masked_area(), 19 * 19)

    # -- Quantification records ---------------------------------------------

    def add_textured_image(self):
        rng = np.random.default_rng(1)
        data = rng.poisson(6, size=(8, 50, 40)).astype(np.uint8)
        for z in range(8):
            data[z, 10 + z:16 + z, 8:34] += 120
        self.add_image("textured.tif", data)
        self.select(self.window.ui.listWidget_images.count() - 1)

    def test_the_record_repeats_the_measurement_exactly(self):
        self.add_textured_image()
        self.filter("Gaussian Blur", 0.8)
        self.filter("Automatic Threshold", None)
        self.draw([(6.3, 7.1), (35.8, 9.4), (33.2, 41.7), (4.9, 30.2)])
        self.window.ui.spinBox_zmin.setValue(1)
        self.window.ui.spinBox_zmax.setValue(6)
        self.window.process()

        record = load_record(str(self.records()[0]))
        repeated = repeat_measurement(load_image(str(self.folder / "textured.tif")), record)
        self.assertEqual(repeated, record["results"])
        self.assertEqual(self.rows()[0][-1], record["record_id"])
        self.assertAlmostEqual(float(self.rows()[0][9]), record["results"]["spread_xy_um"], places=2)

    def test_the_record_describes_what_was_applied(self):
        self.add_textured_image()
        self.filter("Gaussian Blur", 5.0)
        self.window.undo_filter("chP")
        self.filter("Manual Threshold", 3.0)
        self.draw(SQUARE)
        self.window.ui.lineEdit_pixel_size_X.setText("0.25")
        self.window.ui.textEdit_observation.setPlainText("señal débil")
        self.window.process()

        record = load_record(str(self.records()[0]))
        maximum = self.window.current_image.channels[0].max()
        self.assertEqual([step["filter"] for step in record["steps"]], ["percent_of_max"])
        self.assertAlmostEqual(record["threshold"]["threshold"], 0.03 * maximum)
        self.assertEqual(record["polygon"]["vertices_xy"], [list(v) for v in SQUARE])
        self.assertEqual((record["z_range"]["first"], record["z_range"]["last"]), (0, 7))
        self.assertEqual(record["voxel_size_um"]["x"], {"value": 0.25, "source": "edited"})
        self.assertEqual(record["voxel_size_um"]["y"]["source"], "default")
        self.assertEqual(record["software"]["morphoscope"], config.Config.VERSION)
        self.assertEqual(record["input"]["filename"], "textured.tif")
        self.assertEqual(record["observation"], "señal débil")

    def open_record(self, record_path, image_path=""):
        """Click "Load record", choosing these files in the dialogs."""
        with mock.patch.object(MorphoScope.QFileDialog, "getOpenFileName",
                               side_effect=[(str(record_path), ""), (str(image_path), "")]):
            self.window.open_record()

    def measure_textured_image(self):
        self.add_textured_image()
        self.window.ui.comboBox_fluoChannel.setCurrentIndex(1)
        self.filter("Gaussian Blur", 0.8)
        self.filter("Automatic Threshold", None)
        self.draw([(6.3, 7.1), (35.8, 9.4), (33.2, 41.7), (4.9, 30.2)])
        self.window.ui.spinBox_zmin.setValue(1)
        self.window.ui.spinBox_zmax.setValue(6)
        self.window.ui.lineEdit_pixel_size_X.setText("0.123456789")
        self.window.ui.textEdit_observation.setPlainText("first")
        self.window.process()
        return self.records()[0]

    def assert_same_measurement(self):
        first, second = (load_record(str(path)) for path in self.records())
        for key in ("input", "voxel_size_um", "channel", "steps", "threshold", "polygon",
                    "z_range", "results", "fluorescence", "observation"):
            self.assertEqual(first[key], second[key], key)
        self.assertNotEqual(first["record_id"], second["record_id"])

    def test_loading_a_record_repeats_it_in_a_new_window(self):
        record_path = self.measure_textured_image()
        csv_path = self.window.csv_file_path
        self.window = MorphoScope.MyMainWindow()
        with mock.patch.object(MorphoScope.QInputDialog, "getText", return_value=("results", True)):
            self.open_record(record_path)
        self.assertEqual(os.path.normpath(self.window.csv_file_path), os.path.normpath(csv_path))
        self.assertEqual(self.messages[-1], ("information", "Record Loaded"))
        self.window.process()
        self.assertEqual(len(self.rows()), 2)
        self.assert_same_measurement()

    def test_loading_a_record_replaces_the_current_state(self):
        record_path = self.measure_textured_image()
        self.filter("Gaussian Blur", 3.0)
        self.window.roi.setPos((2, 2))
        self.window.ui.spinBox_zmin.setValue(4)
        self.open_record(record_path)
        self.window.process()
        self.assert_same_measurement()

    def test_filters_of_a_loaded_record_can_be_undone(self):
        self.open_record(self.measure_textured_image())
        self.window.undo_filter("chP")
        np.testing.assert_array_equal(self.window.current_image_data[0],
                                      self.window.current_image.channels[0])
        self.assertEqual(self.window.filter_steps, {})

    def test_a_renamed_image_is_accepted_and_another_one_is_not(self):
        record_path = self.measure_textured_image()
        renamed = self.folder / "renamed.tif"
        (self.folder / "textured.tif").rename(renamed)
        self.open_record(record_path, self.folder / "a.tif")
        self.assertEqual(self.messages[-1], ("critical", "Record Not Loaded"))
        self.open_record(record_path, renamed)
        self.assertEqual(self.messages[-1], ("information", "Record Loaded"))
        self.assertEqual(os.path.basename(self.window.current_image_filepath), "renamed.tif")

    def test_the_recorded_threshold_prevails_and_the_change_is_reported(self):
        record_path = self.measure_textured_image()
        record = json.loads(record_path.read_text(encoding="utf-8"))
        record["steps"][1]["threshold"] = 60.0
        record["fluorescence"]["steps"][1]["threshold"] = 60.0
        record_path.write_text(json.dumps(record), encoding="utf-8")
        self.open_record(record_path)
        self.assertIn(("warning", "Thresholds Have Changed"), self.messages)
        measured = self.window.complexity_channel
        self.assertGreater(measured[measured > 0].min(), 60)

    def test_canceled_filters_are_not_recorded(self):
        self.window.ui.comboBox_filter_type_chP.setCurrentText("Gaussian Blur")
        with mock.patch.object(MorphoScope.QInputDialog, "getDouble", return_value=(1.0, False)):
            self.window.apply_selected_filter("chP")
        self.assertEqual(self.window.filter_steps, {})

    def test_filters_do_not_pass_to_the_next_image(self):
        self.filter("Gaussian Blur", 1.0)
        self.select(1)
        self.assertEqual(self.window.filter_steps, {})

    def test_the_fluorescence_channel_is_recorded(self):
        self.window.ui.comboBox_fluoChannel.setCurrentIndex(1)
        self.draw(SQUARE)
        self.window.process()
        fluorescence = load_record(str(self.records()[0]))["fluorescence"]
        self.assertEqual(fluorescence["channel"], 1)
        self.assertEqual(fluorescence["fluorescence_px"], 100)

    def test_a_blocked_csv_leaves_no_record_and_reports_an_error(self):
        self.draw(SQUARE)
        with mock.patch.object(MorphoScope, "append_row", side_effect=PermissionError("open")):
            self.window.process()
        self.assertEqual(self.records(), [])
        self.assertEqual(self.messages[-1], ("critical", "Processing Error"))

    # -- Voxel size ---------------------------------------------------------

    def test_results_use_the_unrounded_voxel_size(self):
        path = str(self.folder / "calibrated.tif")
        tifffile.imwrite(path, np.full((6, 40, 40), 9, dtype=np.uint8), imagej=True,
                         resolution=(10.8738, 10.8738), metadata={"axes": "ZYX", "unit": "um"})
        self.window.ui.listWidget_images.addItem(path)
        self.select(2)
        self.assertAlmostEqual(float(self.window.ui.lineEdit_pixel_size_X.text()),
                               1 / 10.8738, places=6)

    # -- Slice range --------------------------------------------------------

    def test_slice_range_covers_deep_stacks_and_resets(self):
        self.add_image("deep.tif", np.ones((130, 12, 12), dtype=np.uint8))
        self.window.ui.spinBox_zmin.setValue(3)
        self.select(2)
        self.assertEqual(self.window.ui.spinBox_zmin.value(), 0)
        self.assertEqual(self.window.ui.spinBox_zmax.value(), 129)
        self.select(0)
        self.assertEqual(self.window.ui.spinBox_zmax.maximum(), 5)

    def test_single_slice_images_can_be_measured(self):
        path = str(self.folder / "flat.tif")
        tifffile.imwrite(path, np.full((40, 40), 9, dtype=np.uint8), imagej=True)
        self.window.ui.listWidget_images.addItem(path)
        self.select(2)
        self.draw(SQUARE)
        self.window.process()
        self.assertEqual(len(self.rows()), 1)
        self.assertEqual(float(self.rows()[0][3]), 0.0)  # no spread along z


if __name__ == "__main__":
    unittest.main()
