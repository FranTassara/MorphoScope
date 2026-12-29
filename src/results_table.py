"""
The CSV file with the results of each quantification.

Rows are written following the header that the file already has, so results can
be appended to files created by earlier versions of MorphoScope.

Author: Francisco Tassara
"""

import csv
import os
from typing import Dict, List

# Header of new files, with the key of the value that goes in each column
COLUMNS = {
    "Image filename": "image_filename",
    "Spread x [pixel]": "spread_x_pixel",
    "Spread y [pixel]": "spread_y_pixel",
    "Spread z [pixel]": "spread_z_pixel",
    "Spread x*y [pixel2]": "spread_xy_pixel",
    "Spread x*y*z [pixel3]": "spread_xyz_pixel",
    "Spread x [um]": "spread_x_um",
    "Spread y [um]": "spread_y_um",
    "Spread z [um]": "spread_z_um",
    "Spread x*y [um2]": "spread_xy_um",
    "Spread x*y*z [um3]": "spread_xyz_um",
    "Axonal Volume (integrated intensity)": "axonal_volume (integrated intensity)",
    "Geometric volume [um3]": "geometric_volume_um3",
    "Fluorescence_px [AU/pixel]": "fluorescence_px",
    "Fluorescence_um [AU/um]": "fluorescence_um",
    "Observation": "observation",
    "Record ID": "record_id",
}

# Names used by v1.0.0
_OLD_COLUMNS = {
    "Axonal Volume": "axonal_volume (integrated intensity)",
    "Fluorescence_px": "fluorescence_px",
    "Fluorescence_um": "fluorescence_um",
}


def _read_header(path: str) -> str:
    with open(path, encoding="utf-8-sig", errors="replace") as csv_file:
        return csv_file.readline().strip()


def ensure_table(path: str) -> None:
    """
    Create the file with its header, or check that an existing one can be used.

    Raises
    ------
    ValueError
        If the file exists but it is not a MorphoScope results file
    """
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        with open(path, mode="w", newline="", encoding="utf-8") as csv_file:
            csv.writer(csv_file).writerow(COLUMNS)
    elif "Image filename" not in _read_header(path):
        raise ValueError(f"{os.path.basename(path)} is not a MorphoScope results file.")


def append_row(path: str, values: Dict[str, object]) -> None:
    """
    Add a row, leaving empty the columns that MorphoScope does not know.

    Parameters
    ----------
    path : str
        CSV file; it is created if it does not exist
    values : Dict[str, object]
        Values with the keys of COLUMNS. Those without a column in the file are
        not written.
    """
    ensure_table(path)
    header_line = _read_header(path)
    # Excel saves with semicolons when the comma is the decimal separator
    delimiter = ";" if ";" in header_line else ","
    header: List[str] = next(csv.reader([header_line], delimiter=delimiter))
    keys = [COLUMNS.get(name) or _OLD_COLUMNS.get(name) for name in header]
    with open(path, mode="a", newline="", encoding="utf-8") as csv_file:
        csv.writer(csv_file, delimiter=delimiter).writerow(
            [values.get(key, "") for key in keys])
