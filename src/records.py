"""
Quantification records: everything needed to repeat a measurement.

Each quantification writes one JSON file, in a folder next to the results CSV.
Together with the image, it is enough to obtain the same result again without
drawing the polygon (see measurement.repeat_measurement).

Author: Francisco Tassara
"""

import hashlib
import json
import os
import platform
import re
import uuid
from datetime import datetime
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import scipy
import skimage

from config import Config

# Increase it when a change prevents older versions from reading the file
RECORD_FORMAT = 1


def file_sha256(path: str) -> str:
    """SHA-256 of a file. It identifies the image even if it is renamed."""
    digest = hashlib.sha256()
    with open(path, "rb") as image_file:
        for block in iter(lambda: image_file.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def software_versions() -> Dict[str, str]:
    return {
        "morphoscope": Config.VERSION,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "scikit-image": skimage.__version__,
    }


def to_original(vertices: Sequence[Tuple[float, float]], padding: Tuple[int, int]) -> List[List[float]]:
    """Vertices in the pixels of the file, from those of the loaded stack."""
    return [[float(x) - padding[0], float(y) - padding[1]] for x, y in vertices]


def to_loaded(vertices: Sequence[Sequence[float]], padding: Tuple[int, int]) -> List[Tuple[float, float]]:
    """Vertices in the loaded stack, from those stored in a record."""
    return [(x + padding[0], y + padding[1]) for x, y in vertices]


def threshold_summary(steps: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Method and absolute value of the last threshold applied to a channel."""
    for step in reversed(steps):
        if "threshold" in step:
            return dict(step)
    return {"filter": "none", "threshold": None}


def new_record_id() -> str:
    return f"{datetime.now():%Y%m%dT%H%M%S}-{uuid.uuid4().hex[:6]}"


def build_record(
    image_path: str,
    image,
    voxel_size: Tuple[float, float, float],
    voxel_source: Tuple[str, str, str],
    channel: int,
    steps: List[Dict[str, Any]],
    vertices: Sequence[Tuple[float, float]],
    area: float,
    z_range: Tuple[int, int],
    results: Dict[str, float],
    fluorescence: Optional[Dict[str, Any]] = None,
    results_file: str = "",
    observation: str = "",
) -> Dict[str, Any]:
    """
    Gather a quantification in a dictionary that can be written as JSON.

    Parameters
    ----------
    image : image_io.LoadedImage
        The stack as it was loaded
    voxel_source : Tuple[str, str, str]
        For x, y and z: "file", "default" (not in the file) or "edited"
    channel : int
        Channel used for the complexity, counted from 1 as in the interface
    steps : list
        Filters and thresholds in the order of application, as returned by
        preprocessing.run_step
    vertices : sequence of (x, y)
        Polygon in pixels of the loaded stack; stored in pixels of the file
    z_range : Tuple[int, int]
        First and last slice, both included, counted from 0
    results : Dict[str, float]
        Unrounded results
    fluorescence : dict, optional
        Same information for the second channel, if it was quantified
    """
    width, height = image.original_size or image.dimensions[:2]
    return {
        "record_format": RECORD_FORMAT,
        "record_id": new_record_id(),
        "created": datetime.now().astimezone().isoformat(timespec="seconds"),
        "software": software_versions(),
        "input": {
            "filename": os.path.basename(image_path),
            "sha256": file_sha256(image_path),
            "size_xyz": [width, height, image.dimensions[2]],
            "channels": len(image.channels),
        },
        "voxel_size_um": {
            axis: {"value": value, "source": source}
            for axis, value, source in zip("xyz", voxel_size, voxel_source)
        },
        "channel": channel,
        "steps": steps,
        "threshold": threshold_summary(steps),
        "polygon": {
            "vertices_xy": to_original(vertices, image.padding),
            "units": "pixels of the original file, from the top left corner",
            "area_px2": float(area),
        },
        "z_range": {"first": z_range[0], "last": z_range[1],
                    "counting": "from 0, both included"},
        "results": results,
        "fluorescence": fluorescence,
        "results_file": results_file,
        "observation": observation,
    }


def records_folder(csv_path: str) -> str:
    """Folder of the records that belong to a results file."""
    return os.path.splitext(csv_path)[0] + "_records"


def save_record(record: Dict[str, Any], csv_path: str) -> str:
    """Write a record in the folder of its results file and return the path."""
    folder = records_folder(csv_path)
    os.makedirs(folder, exist_ok=True)
    stem = os.path.splitext(record["input"]["filename"])[0]
    stem = re.sub(r"\s+", "_", stem)[:60]  # Windows limits the length of a path
    path = os.path.join(folder, f"{stem}_{record['record_id']}.json")
    with open(path, "x", encoding="utf-8") as record_file:
        json.dump(record, record_file, indent=2, ensure_ascii=False)
    return path


def find_record(csv_path: str, record_id: str) -> Optional[str]:
    """Record of a row of a results file, or None if it is not in its folder."""
    if not record_id:
        return None
    folder = records_folder(csv_path)
    names = os.listdir(folder) if os.path.isdir(folder) else []
    return next((os.path.join(folder, name) for name in names if name.endswith(f"_{record_id}.json")), None)


def find_image(record: Dict[str, Any], record_path: str) -> Optional[str]:
    """
    Look for the image of a record where MorphoScope leaves it: in the folder
    that contains the records folder, or next to the record itself.
    """
    folder = os.path.dirname(os.path.abspath(record_path))
    for candidate in (os.path.dirname(folder), folder):
        path = os.path.join(candidate, record["input"]["filename"])
        if os.path.isfile(path):
            return path
    return None


def load_record(path: str) -> Dict[str, Any]:
    """
    Read a record.

    Raises
    ------
    ValueError
        If the file is not a record, or a newer MorphoScope wrote it
    """
    try:
        with open(path, encoding="utf-8") as record_file:
            record = json.load(record_file)
        record_format = record["record_format"]
    except (json.JSONDecodeError, UnicodeDecodeError, KeyError, TypeError):
        raise ValueError(f"{os.path.basename(path)} is not a MorphoScope record.")
    if record_format > RECORD_FORMAT:
        raise ValueError(
            f"{os.path.basename(path)} was written by a newer MorphoScope "
            f"({record['software']['morphoscope']}). Update the program to read it.")
    return record
