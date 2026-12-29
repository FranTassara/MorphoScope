"""Tests for the script that copies images with random names."""

import contextlib
import csv
import io
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import blind_images as blind
import results_table
from records import file_sha256

NAMES = ["N5 40x ZT14 C17 hizq.czi", "N5 40x ZT14 C17 hder.czi", "N5 40x ZT2 C10 hizq.czi", "ZT2_C3.tif"]


class NameTests(unittest.TestCase):
    def test_condition(self):
        for name, condition in (("N5 40x ZT14 C17 hizq.czi", "ZT14"), ("C2-MAX_ZT2_C1_63x+1.5.tif", "ZT2"),
                                ("zt 02 brain.lsm", "ZT2"), ("ZT2 a ZT2.tif", "ZT2")):
            with self.subTest(name=name):
                self.assertEqual(blind.condition_from_name(name), condition)

    def test_unclear_conditions_are_rejected(self):
        for name in ("control 1.tif", "ZT2 vs ZT14.tif", "ZT140.tif"):
            with self.subTest(name=name), self.assertRaises(ValueError):
                blind.condition_from_name(name)

    def test_both_hemispheres_belong_to_the_same_brain(self):
        self.assertEqual({blind.brain_from_name(name) for name in NAMES},
                         {"N5 40x ZT14 C17", "N5 40x ZT2 C10", "ZT2_C3"})


class BlindCase(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.folder = Path(folder.name)
        self.originals = self.folder / "originals"
        self.originals.mkdir()
        for i, name in enumerate(NAMES):
            (self.originals / name).write_bytes(b"stack %d" % i)
            os.utime(self.originals / name, (1e9 + 1e5 * i,) * 2)
        (self.originals / "notes.txt").write_text("not an image")
        self.output = self.folder / "blind"
        self.key = self.folder / "key.csv"

    def run_script(self, *options, output=None, key=None):
        """Exit code and everything that was printed."""
        printed = io.StringIO()
        with contextlib.redirect_stdout(printed), contextlib.redirect_stderr(printed):
            try:
                code = blind.main(["-o", str(output or self.output), "--key", str(key or self.key),
                                   str(self.originals), *options])
            except SystemExit as stop:
                code = stop.code
        return code, printed.getvalue()

    def read_key(self):
        with open(self.key, newline="", encoding="utf-8") as key_file:
            return list(csv.DictReader(key_file))

    def assert_refused(self, message, *options, **destinations):
        code, printed = self.run_script(*options, **destinations)
        self.assertEqual(code, 2)
        self.assertIn(message, printed)
        self.assertFalse(self.output.exists())
        self.assertFalse(self.key.exists())


class CopyTests(BlindCase):
    def test_the_key_identifies_every_copy(self):
        self.assertEqual(self.run_script()[0], 0)
        rows = self.read_key()
        self.assertEqual(tuple(rows[0]), blind.KEY_COLUMNS)
        self.assertEqual({row["original_filename"] for row in rows}, set(NAMES))
        self.assertEqual({row["blind_filename"] for row in rows}, {path.name for path in self.output.iterdir()})
        for row in rows:
            copy = self.output / row["blind_filename"]
            self.assertEqual(copy.read_bytes(), (self.originals / row["original_filename"]).read_bytes())
            self.assertEqual(file_sha256(str(copy)), row["sha256"])
            self.assertEqual(copy.suffix, Path(row["original_filename"]).suffix)
            self.assertEqual(row["condition"], blind.condition_from_name(row["original_filename"]))

    def test_nothing_visible_reveals_the_originals(self):
        _, printed = self.run_script()
        for name in NAMES:
            self.assertNotIn(name, printed)
        for path in self.output.iterdir():
            self.assertRegex(path.name, r"^img_[a-z0-9]{5}\.(czi|tif)$")
            self.assertNotIn("zt", path.name)
        self.assertEqual(len({path.stat().st_mtime for path in self.output.iterdir()}), 1)

    def test_the_originals_are_not_modified(self):
        before = {path.name: (path.read_bytes(), path.stat().st_mtime) for path in self.originals.iterdir()}
        self.run_script()
        after = {path.name: (path.read_bytes(), path.stat().st_mtime) for path in self.originals.iterdir()}
        self.assertEqual(before, after)

    def test_names_and_order_change_each_time(self):
        images = [Path(f"ZT2 C{i}.tif") for i in range(40)]
        with mock.patch.object(blind, "file_sha256", side_effect=str):
            first, second = blind.build_key(images), blind.build_key(images)
        self.assertFalse({row["blind_filename"] for row in first} & {row["blind_filename"] for row in second})
        order = [row["original_filename"] for row in first]
        self.assertNotEqual(order, [row["original_filename"] for row in second])
        self.assertNotEqual(order, [path.name for path in images])

    def test_a_wrong_copy_is_reported(self):
        def damaged(source, destination):
            Path(destination).write_bytes(b"damaged")
        with mock.patch.object(blind.shutil, "copyfile", damaged):
            code, printed = self.run_script()
        self.assertEqual(code, 1)
        self.assertIn("incomplete", printed)

    def test_the_program_does_not_accept_the_key_as_a_results_file(self):
        self.run_script()
        content = self.key.read_bytes()
        with self.assertRaises(ValueError):
            results_table.append_row(str(self.key), {key: 0 for key in results_table.COLUMNS.values()})
        self.assertEqual(self.key.read_bytes(), content)


class RefusalTests(BlindCase):
    def test_key_inside_the_folder_of_the_copies(self):
        self.assert_refused("key cannot be inside", key=self.output / "key.csv")
        self.assert_refused("key cannot be inside", key=self.output / "more" / "key.csv")

    def test_copies_inside_the_folder_of_the_originals(self):
        self.assert_refused("inside the folder of the originals", output=self.originals / "blind")
        self.assertFalse((self.originals / "blind").exists())

    def test_an_existing_key_is_never_replaced(self):
        self.key.write_text("previous key")
        code, printed = self.run_script()
        self.assertEqual(code, 2)
        self.assertIn("already exists", printed)
        self.assertEqual(self.key.read_text(), "previous key")
        self.assertFalse(self.output.exists())

    def test_a_folder_with_files_is_not_used(self):
        self.output.mkdir()
        (self.output / "other.tif").write_bytes(b"other")
        self.assertEqual(self.run_script()[0], 2)
        self.assertEqual([path.name for path in self.output.iterdir()], ["other.tif"])
        self.assertFalse(self.key.exists())

    def test_every_image_without_condition_is_listed(self):
        for name in ("control a.tif", "control b.tif"):
            (self.originals / name).write_bytes(name.encode())
        self.assert_refused("control a.tif: the name has no ZT\ncontrol b.tif")

    def test_the_same_image_twice(self):
        (self.originals / "ZT14 C99.tif").write_bytes(b"stack 3")
        self.assert_refused("the same image")

    def test_two_images_with_the_same_name(self):
        other = self.folder / "other"
        other.mkdir()
        (other / NAMES[0]).write_bytes(b"another brain")
        self.assert_refused("2 images with this name", str(other))


class SheetTests(BlindCase):
    def write_sheet(self, text, encoding="utf-8"):
        path = self.folder / "sheet.csv"
        path.write_bytes(text.encode(encoding))
        return "--sheet", str(path)

    def test_conditions_and_brains_come_from_the_sheet(self):
        name = "cerebro ñ.tif"
        (self.originals / name).write_bytes(b"stack 9")
        lines = [f"{other};ZT14;b1" for other in NAMES] + [f"{name};ZT2;", "absent.tif;ZT2;"]
        for encoding in ("utf-8", "utf-8-sig", "cp1252"):
            with self.subTest(encoding=encoding):
                self.key = self.folder / f"key {encoding}.csv"
                sheet = self.write_sheet("filename;condition;brain\r\n" + "\r\n".join(lines), encoding)
                self.assertEqual(self.run_script(*sheet, output=self.folder / encoding)[0], 0)
                rows = {row["original_filename"]: (row["condition"], row["brain"]) for row in self.read_key()}
                self.assertEqual(rows[NAMES[2]], ("ZT14", "b1"))
                self.assertEqual(rows[name], ("ZT2", "cerebro ñ"))
                self.assertNotIn("absent.tif", rows)

    def test_incomplete_sheets_are_rejected(self):
        for text, message in (("name,group\na,b\n", "needs the columns"),
                              (f"filename,condition\n{NAMES[0]},ZT2\n", "not in the sheet"),
                              ("filename,condition\n" + "".join(f"{name},\n" for name in NAMES), "is empty"),
                              (f"filename,condition\n{NAMES[0]},ZT2\n{NAMES[0]},ZT14\n", "repeated")):
            with self.subTest(message=message):
                self.assert_refused(message, *self.write_sheet(text))


if __name__ == "__main__":
    unittest.main()
