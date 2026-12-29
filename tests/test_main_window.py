"""
Tests of the main window state: what is measured must be what is on screen.

They drive the real window without a display. Dialogs are replaced by a list of
messages, and the log goes to a temporary folder.
"""

import csv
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
            return list(csv.reader(csv_file))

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
