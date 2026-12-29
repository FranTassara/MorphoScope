"""
Recalculate the complexity of recorded quantifications with other thresholds.

It takes the records that MorphoScope writes with each quantification and repeats
each one with the same image, filters, polygon and slices, changing only the
threshold. The thresholds are multiples of two references:

    triangle  the value that the Triangle method gives for that image
    record    the threshold of the quantification (for example, 3% of the maximum)

The result is a CSV table with one row per record, reference and factor.

Example
-------
    python scripts/threshold_sweep.py results_records -o sweep.csv

Author: Francisco Tassara
"""

import argparse
import csv
import hashlib
import json
import math
import os
import sys
from pathlib import Path
from typing import Any, Dict, Iterator, List, Optional, Tuple

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from image_io import LoadedImage, load_image
from measurement import measure_stack
from preprocessing import run_step, step_threshold
from processors import processor_list, use_only
from records import file_sha256, find_image, load_record

FACTORS = (0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 3.0)
REFERENCES = ("triangle", "record")
IMAGE_EXTENSIONS = (".czi", ".tif", ".lsm")

COLUMNS = (
    "image_filename", "record_id", "polygon_id",
    "reference", "factor", "reference_threshold", "threshold",
    "complexity_um2", "spread_x_um", "spread_y_um",
    "complexity_px2", "spread_x_px", "spread_y_px",
    "voxels_above_threshold", "pixels_above_threshold",
    "recorded_method", "reproduces_record",
)


def polygon_id(record: Dict[str, Any]) -> str:
    """Short identifier of a polygon: equal for records with the same vertices."""
    vertices = json.dumps(record["polygon"]["vertices_xy"])
    return hashlib.sha256(vertices.encode()).hexdigest()[:8]


def split_steps(steps: List[Dict[str, Any]]) -> Tuple[list, Optional[dict], list]:
    """Filters before the last threshold, that threshold, and filters after it."""
    for i in reversed(range(len(steps))):
        if "threshold" in steps[i]:
            return steps[:i], steps[i], steps[i+1:]
    return steps, None, []


def same_results(measured: Dict[str, float], recorded: Dict[str, float]) -> bool:
    return all(math.isclose(measured.get(key, math.nan), value, rel_tol=1e-6, abs_tol=1e-9)
               for key, value in recorded.items())


def sweep_record(
    record: Dict[str, Any],
    image: LoadedImage,
    factors: Tuple[float, ...] = FACTORS,
    references: Tuple[str, ...] = REFERENCES,
) -> Iterator[Dict[str, Any]]:
    """
    Repeat a quantification with several thresholds.

    Only the last threshold of the record is replaced; the other filters are
    applied in their original order. A record without a threshold gets one after
    its filters.

    Yields
    ------
    Dict[str, Any]
        One row of the table, with the keys of COLUMNS
    """
    before, recorded_step, after = split_steps(record["steps"])
    stack = image.channels[record["channel"] - 1]
    for step in before:
        stack, _ = run_step(stack, step, image.region)

    values = {}
    if "triangle" in references:
        values["triangle"] = step_threshold(stack, {"filter": "triangle"}, image.region)
    if "record" in references:
        values["record"] = recorded_step["threshold"] if recorded_step else 0.0

    measured = {}  # Thresholds that select the same voxels are measured once
    for reference, value in values.items():
        # Without a recorded threshold there is nothing to multiply
        unmodified_only = reference == "record" and recorded_step is None
        for factor in ((1.0,) if unmodified_only else factors):
            threshold = factor * value
            key = math.floor(threshold) if np.issubdtype(stack.dtype, np.integer) else threshold
            if key not in measured:
                filtered, _ = run_step(stack, {"filter": "triangle", "threshold": threshold})
                for step in after:
                    filtered, _ = run_step(filtered, step, image.region)
                measured[key] = measure_stack(filtered, image, record)
            result = measured[key]
            is_the_record = reference == "record" and factor == 1.0
            yield {
                "image_filename": record["input"]["filename"],
                "record_id": record["record_id"],
                "polygon_id": polygon_id(record),
                "reference": reference,
                "factor": factor,
                "reference_threshold": value,
                "threshold": threshold,
                "complexity_um2": result.get("spread_xy_um", ""),
                "spread_x_um": result.get("spread_x_um", ""),
                "spread_y_um": result.get("spread_y_um", ""),
                "complexity_px2": result.get("spread_xy_pixel", ""),
                "spread_x_px": result.get("spread_x_pixel", ""),
                "spread_y_px": result.get("spread_y_pixel", ""),
                "voxels_above_threshold": result["voxels_above_threshold"],
                "pixels_above_threshold": result["pixels_above_threshold"],
                "recorded_method": recorded_step["filter"] if recorded_step else "none",
                "reproduces_record": same_results(result, record["results"]) if is_the_record else "",
            }


def find_records(paths: List[str]) -> List[str]:
    """JSON files among the paths, looking inside the folders."""
    found = []
    for path in paths:
        if os.path.isdir(path):
            found += sorted(str(p) for p in Path(path).glob("*.json"))
        else:
            found.append(path)
    return found


class ImageFinder:
    """Locate the image of each record and check that it is the right one."""

    def __init__(self, folder: Optional[str] = None):
        self.folder = folder
        self._by_hash = None

    def find(self, record: Dict[str, Any], record_path: str) -> str:
        """
        Path of the image: next to the record, or in the folder of images by
        name, or in that folder with another name.

        Raises
        ------
        ValueError
            If the image is missing or it is not the one that was quantified
        """
        expected = record["input"]["sha256"]
        filename = record["input"]["filename"]
        candidates = [find_image(record, record_path)]
        if self.folder:
            candidates.append(os.path.join(self.folder, filename))
        candidates = [path for path in candidates if path and os.path.isfile(path)]
        for path in candidates:
            if file_sha256(path) == expected:
                return path

        if self.folder:
            if self._by_hash is None:
                self._by_hash = {file_sha256(str(p)): str(p) for p in Path(self.folder).iterdir()
                                 if p.suffix in IMAGE_EXTENSIONS}
            if expected in self._by_hash:
                return self._by_hash[expected]

        if candidates:
            raise ValueError(f"{filename} was modified after the quantification")
        raise ValueError(f"{filename} was not found (use --images to say where it is)")


def main(arguments: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Recalculate the complexity of recorded quantifications with other thresholds.")
    parser.add_argument("records", nargs="+",
                        help="records (JSON) or folders that contain them")
    parser.add_argument("-o", "--output", required=True, help="CSV file to create")
    parser.add_argument("--images", help="folder of the images, if they are not next to the records")
    parser.add_argument("--factors", nargs="+", type=float, default=FACTORS,
                        help="multiples of each reference (default: %(default)s)")
    parser.add_argument("--references", nargs="+", choices=REFERENCES, default=REFERENCES,
                        help="thresholds to multiply (default: both)")
    parser.add_argument("--processors", type=processor_list, metavar="N,N",
                        help="logical processors to use, for example 8,10 (default: all)")
    parser.add_argument("--overwrite", action="store_true", help="replace the output if it exists")
    options = parser.parse_args(arguments)

    if os.path.exists(options.output) and not options.overwrite:
        parser.error(f"{options.output} already exists (use --overwrite to replace it)")
    if any(factor <= 0 for factor in options.factors):
        parser.error("the factors must be positive")
    paths = find_records(options.records)
    if not paths:
        parser.error("no records were found")
    if options.processors:
        try:
            use_only(options.processors)
        except ValueError as error:
            parser.error(str(error))

    finder = ImageFinder(options.images)
    problems = []
    with open(options.output, "w", newline="", encoding="utf-8") as output_file:
        writer = csv.DictWriter(output_file, COLUMNS)
        writer.writeheader()
        for number, path in enumerate(paths, 1):
            name = os.path.basename(path)
            print(f"[{number}/{len(paths)}] {name}", flush=True)
            try:
                record = load_record(path)
                image = load_image(finder.find(record, path))
                rows = list(sweep_record(record, image, tuple(options.factors), tuple(options.references)))
            except Exception as error:
                problems.append(f"{name}: {error}")
                continue
            if any(row["reproduces_record"] is False for row in rows):
                problems.append(f"{name}: the recorded threshold does not give the recorded result")
            if sum("threshold" in step for step in record["steps"]) > 1:
                problems.append(f"{name}: it has several thresholds; only the last one was changed")
            writer.writerows(rows)
            output_file.flush()  # What is done survives an interruption

    print(f"Table saved in {options.output}")
    for problem in problems:
        print(f"WARNING - {problem}", file=sys.stderr)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
