"""
Repeat the quantifications of a results file with other filters.

The polygons, slices and voxel sizes come from the records, so the images can be
quantified once, without filters, and filtered afterwards. The result is the
same as applying the filters in the window before processing.

It writes a new results CSV with its folder of records; the original files are
not modified. The fluorescence is not calculated.

Example
-------
    python scripts/reprocess_results.py ana/results.csv -o ana_3percent.csv --filters percent:3

Author: Francisco Tassara
"""

import argparse
import copy
import os
import sys
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from image_io import LoadedImage, load_image
from measurement import measure_stack
from preprocessing import run_step
from processors import processor_list, use_only
from records import (find_record, load_record, new_record_id, records_folder, save_record,
                     software_versions, threshold_summary)
from results_table import append_row, read_results
from threshold_sweep import ImageFinder

# Name in the command line: filter, name of its parameter and type of the parameter
FILTERS = {
    "percent": ("percent_of_max", "percent", float),
    "triangle": ("triangle", None, None),
    "gaussian": ("gaussian", "sigma", float),
    "median": ("median", "size", int),
}


def parse_filter(text: str) -> Dict[str, Any]:
    """Convert "percent:3" to {"filter": "percent_of_max", "percent": 3.0}."""
    name, _, value = text.partition(":")
    if name not in FILTERS:
        raise argparse.ArgumentTypeError(f"unknown filter {name} (use {', '.join(FILTERS)})")
    filter_name, parameter, convert = FILTERS[name]
    if parameter is None:
        if value:
            raise argparse.ArgumentTypeError(f"{name} does not take a value")
        return {"filter": filter_name}
    try:
        number = convert(value)
    except ValueError:
        raise argparse.ArgumentTypeError(f"write {name}:VALUE, for example {name}:3")
    if not number > 0:
        raise argparse.ArgumentTypeError(f"the value of {name} must be positive")
    return {"filter": filter_name, parameter: number}


def reprocess(record: Dict[str, Any], image: LoadedImage, filters: List[Dict[str, Any]]) -> Dict[str, Any]:
    """New record with the same polygon and slices, and other filters instead of its own."""
    stack, steps = image.channels[record["channel"] - 1], []
    for step in filters:
        stack, step = run_step(stack, step, image.region)
        steps.append(step)
    new = copy.deepcopy(record)
    new.update(
        record_id=new_record_id(), created=datetime.now().astimezone().isoformat(timespec="seconds"),
        software=software_versions(), steps=steps, threshold=threshold_summary(steps),
        results=measure_stack(stack, image, record), fluorescence=None,
        reprocessed_from=record["record_id"])
    return new


def main(arguments: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Repeat the quantifications of a results file with other filters.")
    parser.add_argument("results", help="results CSV, with its folder of records next to it")
    parser.add_argument("-o", "--output", required=True, help="results CSV to create")
    parser.add_argument("--filters", nargs="+", type=parse_filter, required=True, metavar="FILTER",
                        help="in order: percent:3 (percentage of the maximum), triangle, gaussian:SIGMA, median:SIZE")
    parser.add_argument("--images", help="folder of the images, if they are not next to the results")
    parser.add_argument("--processors", type=processor_list, metavar="N,N",
                        help="logical processors to use, for example 8,10 (default: all)")
    options = parser.parse_args(arguments)

    if not options.output.endswith(".csv"):
        parser.error("the output must end in .csv")
    for path in (options.output, records_folder(options.output)):
        if os.path.exists(path):
            parser.error(f"{path} already exists")
    try:
        rows = read_results(options.results)
        if options.processors:
            use_only(options.processors)
    except (OSError, ValueError) as error:
        parser.error(str(error))

    finder = ImageFinder(options.images)
    problems = []
    for number, row in enumerate(rows, 1):
        name = row["image_filename"]
        print(f"[{number}/{len(rows)}] {name}", flush=True)
        try:
            path = find_record(options.results, row.get("record_id", ""))
            if path is None:
                raise ValueError("its record was not found")
            record = load_record(path)
            new = reprocess(record, load_image(finder.find(record, path)), options.filters)
        except Exception as error:
            problems.append(f"{name}: {error}")
            continue
        # The CSV has the current note, which may have been written after the quantification
        new["observation"] = row.get("observation", "")
        new["results_file"] = os.path.basename(options.output)
        save_record(new, options.output)
        results = new["results"]
        append_row(options.output, {
            **results, "axonal_volume (integrated intensity)": results.get("integrated_intensity", ""),
            "image_filename": name, "observation": new["observation"], "record_id": new["record_id"]})

    print(f"{len(rows) - len(problems)} of {len(rows)} quantifications in {options.output}")
    for problem in problems:
        print(f"WARNING - {problem}", file=sys.stderr)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
