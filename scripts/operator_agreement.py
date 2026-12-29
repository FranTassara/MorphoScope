"""
Compare the results of several operators that quantified the same blind images.

It takes the results CSV of each operator and the key written by blind_images.py,
and creates a folder with:

    icc.csv            ICC(2,1), absolute agreement, with all the images and
                       within each condition
    bland_altman.csv   bias and limits of agreement of each pair of operators
    bland_altman.png   the same, as a figure
    conditions.csv     difference between two conditions for each operator
    measurements.csv   the values used, with the condition of each image

Run it when every operator has finished, because it reveals the conditions.

Example
-------
    python scripts/operator_agreement.py --key private/key.csv -o agreement ^
        Ana=ana/results.csv Luis=luis/results.csv

Author: Francisco Tassara
"""

import argparse
import csv
import json
import math
import os
import re
import sys
from collections import Counter
from itertools import combinations
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from agreement import bland_altman, bootstrap_icc, icc_2_1, welch
from records import find_record, load_record
from results_table import COLUMNS, read_results, read_table

METRICS = {key: name for name, key in COLUMNS.items()
           if key not in ("image_filename", "observation", "record_id")}
OUTPUT_FILES = ("icc.csv", "bland_altman.csv", "bland_altman.png", "conditions.csv", "measurements.csv")
# Colors that can be told apart with color blindness, and a shape for each one
STYLES = (("#257de0", "o"), ("#f47230", "^"), ("#00b894", "s"))


def natural_order(text: str) -> list:
    """Sorting key that puts ZT2 before ZT14."""
    return [int(part) if part.isdigit() else part for part in re.split(r"(\d+)", text)]


def read_key(path: str) -> Dict[str, Dict[str, str]]:
    """Condition and brain of each blind image."""
    rows = read_table(path)
    if not rows or not {"blind_filename", "condition", "brain"} <= set(rows[0]):
        raise ValueError(f"{path} is not a key written by blind_images.py")
    return {row["blind_filename"]: row for row in rows}


def read_operator(name: str, path: str, metric: str) -> Tuple[Dict[str, float], Dict[str, str]]:
    """
    Measurement and record identifier of each image.

    Raises
    ------
    ValueError
        If an image was quantified more than once, because only the operator
        knows which row is the right one
    """
    rows = read_results(path)
    if rows and metric not in rows[0]:
        raise ValueError(f"{path} does not have the column {METRICS[metric]}")
    repeated = [image for image, count in Counter(row["image_filename"] for row in rows).items() if count > 1]
    if repeated:
        raise ValueError(f"{name} has more than one row for {', '.join(sorted(repeated))}. "
                         f"Leave only the valid one in {path}")
    values = {}
    for row in rows:
        text = row[metric].replace(",", ".")  # Decimal comma of Excel
        try:
            values[row["image_filename"]] = float(text) if text else math.nan
        except ValueError:
            raise ValueError(f"{name}, {row['image_filename']}: {row[metric]} is not a number")
    return values, {row["image_filename"]: row.get("record_id", "") for row in rows}


def excluded_images(operators: Dict[str, str], text: str) -> Dict[str, List[str]]:
    """Images with a text in their observation, and the operators who wrote it."""
    excluded: Dict[str, List[str]] = {}
    for name, path in operators.items():
        for row in read_results(path):
            if text.lower() in row.get("observation", "").lower():
                excluded.setdefault(row["image_filename"], []).append(name)
    return excluded


def processing(csv_path: str, record_id: str) -> Optional[str]:
    """Choices of a quantification that should be the same for all the operators."""
    path = find_record(csv_path, record_id)
    if path is None:
        return None
    record = load_record(path)
    steps = [{key: value for key, value in step.items() if key != "threshold"} for step in record["steps"]]
    voxel = [record["voxel_size_um"][axis]["value"] for axis in "xyz"]
    return json.dumps([record["channel"], steps, voxel], sort_keys=True)


def compare_conditions(
    values: np.ndarray, brains: List[str], conditions: List[str], pair: Tuple[str, str]
) -> Dict[str, float]:
    """Difference between two conditions, averaging first the images of each brain."""
    means = []
    for condition in pair:
        groups: Dict[str, list] = {}
        for value, brain, other in zip(values, brains, conditions):
            if other == condition:
                groups.setdefault(brain, []).append(value)
        means.append(np.array([np.mean(group) for group in groups.values()]))
    result = {}
    for i, group in enumerate(means, 1):
        result.update({f"condition_{i}": pair[i-1], f"brains_{i}": len(group),
                       f"mean_{i}": np.mean(group) if len(group) else math.nan,
                       f"sd_{i}": np.std(group, ddof=1) if len(group) > 1 else math.nan})
    result.update(welch(*means))
    return result


def plot_bland_altman(ratings: np.ndarray, names: List[str], conditions: List[str],
                      metric: str, path: str) -> None:
    """One row per pair of operators: differences on the left, ratios on the right."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import FuncFormatter, MaxNLocator

    pairs = list(combinations(range(len(names)), 2))
    title, _, unit = METRICS[metric].partition(" [")
    unit = unit.rstrip("]").replace("um", "µm").replace("2", "²").replace("3", "³")
    label = title.replace("*", " × ") + (f" ({unit})" if unit else "")
    groups = sorted(set(conditions), key=natural_order)

    figure = Figure(figsize=(11, 3.9 * len(pairs) + 0.6), dpi=200, facecolor="white")
    FigureCanvasAgg(figure)
    axes = figure.subplots(len(pairs), 2, squeeze=False)
    for (i, j), row in zip(pairs, axes):
        for axis, is_ratio in zip(row, (False, True)):
            first, second = ratings[:, i], ratings[:, j]
            if is_ratio:
                first, second = np.log(first), np.log(second)
            x, y = (first + second) / 2, first - second
            limits = bland_altman(first, second)
            axis.axhline(0, color="#cccccc", linewidth=1, zorder=1)
            for key, name in (("upper_limit", "+1.96 SD"), ("bias", "Bias"), ("lower_limit", "−1.96 SD")):
                value = limits[key]
                axis.axhline(value, color="#666666", linewidth=1.5, zorder=2,
                             linestyle="-" if key == "bias" else (0, (6, 4)))
                number = f"{math.exp(value):.2f}" if is_ratio else f"{value:.3g}".replace("-", "−")
                axis.annotate(f"{name}\n{number}", (1.02, value), xycoords=("axes fraction", "data"),
                              va="center", fontsize=8, color="#191919", annotation_clip=False)
            for number, group in enumerate(groups):
                color, marker = STYLES[number] if number < len(STYLES) else ("#666666", "D")
                chosen = np.array([condition == group for condition in conditions])
                axis.scatter(np.exp(x[chosen]) if is_ratio else x[chosen], y[chosen], s=46, color=color,
                             marker=marker, edgecolor="white", linewidth=1, label=group, zorder=3)
            reach = 1.2 * max(np.abs(y).max(), abs(limits["upper_limit"]), abs(limits["lower_limit"]), 1e-3)
            axis.set_ylim(-reach, reach)
            axis.set_xlabel(f"{'Geometric mean' if is_ratio else 'Mean'} of {label}", fontsize=9, color="#191919")
            axis.set_ylabel(f"{names[i]} {'/' if is_ratio else '−'} {names[j]}", fontsize=9, color="#191919")
            if is_ratio:
                axis.set_xscale("log")
                axis.xaxis.set_major_locator(MaxNLocator(5))
                axis.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
                axis.xaxis.set_minor_formatter(FuncFormatter(lambda value, _: ""))
                ticks = [tick for tick in MaxNLocator(7).tick_values(math.exp(-reach), math.exp(reach))
                         if abs(math.log(max(tick, 1e-9))) <= reach]
                axis.set_yticks(np.log(ticks))
                axis.set_yticklabels([f"{tick:g}" for tick in ticks])
            axis.tick_params(labelsize=8, colors="#666666")
            for side in ("top", "right"):
                axis.spines[side].set_visible(False)
            for side in ("left", "bottom"):
                axis.spines[side].set_color("#cccccc")
    handles, labels = axes[0][0].get_legend_handles_labels()
    figure.tight_layout(rect=(0, 0, 1, 1 - 0.35 / figure.get_figheight()), w_pad=3, h_pad=2)
    figure.legend(handles, labels, loc="upper left", ncol=len(labels), frameon=False, fontsize=9)
    figure.savefig(path)


def write_rows(path: str, rows: List[Dict[str, Any]]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as table:
        writer = csv.DictWriter(table, list(rows[0]))
        writer.writeheader()
        for row in rows:
            writer.writerow({key: "" if isinstance(value, float) and math.isnan(value) else value
                             for key, value in row.items()})


def analyze(operators: Dict[str, str], key: Dict[str, Dict[str, str]], metric: str,
            pair: Optional[List[str]], output: str, exclude: Optional[str] = None) -> List[str]:
    """
    Write every file of the analysis.

    Only the images that all the operators quantified are used, so that all the
    results refer to the same images.

    Returns
    -------
    List[str]
        Warnings for the user
    """
    names, warnings = list(operators), []
    data = {name: read_operator(name, path, metric) for name, path in operators.items()}
    excluded = excluded_images(operators, exclude) if exclude else {}
    images = []
    for name, (values, _) in data.items():
        unknown = sorted(set(values) - set(key))
        if unknown:
            warnings.append(f"{name}: these images are not in the key and were ignored: {', '.join(unknown)}")
    for image in sorted(key):
        if image in excluded:
            warnings.append(f"{image} was excluded by {', '.join(excluded[image])}")
            continue
        missing = [name for name in names if not data[name][0].get(image, math.nan) > 0]
        if missing:
            warnings.append(f"{image} was left out: no valid value from {', '.join(missing)}")
        else:
            images.append(image)
    if len(images) < 3:
        raise ValueError("there are fewer than 3 images quantified by all the operators\n" + "\n".join(warnings))

    different = []
    unchecked = 0
    for image in images:
        choices = [processing(operators[name], data[name][1][image]) for name in names]
        unchecked += None in choices
        if len(set(choices) - {None}) > 1:
            different.append(image)
    if different:
        warnings.append("the operators used different filters, channel or voxel size in: " + ", ".join(different))
    if unchecked:
        warnings.append(f"{unchecked} images lack some record, so it was not checked that the "
                        "operators used the same filters, channel and voxel size")

    ratings = np.array([[data[name][0][image] for name in names] for image in images])
    conditions = [key[image]["condition"] for image in images]
    # The number of a brain may be repeated in another condition
    brains = [f"{key[image]['condition']}|{key[image]['brain'] or image}" for image in images]
    groups = sorted(set(conditions), key=natural_order)
    if pair is None and len(groups) == 2:
        pair = groups
    if pair is None:
        warnings.append(f"the conditions were not compared, because there are {len(groups)} "
                        f"({', '.join(groups)}); choose two with --conditions")
    elif not set(pair) <= set(groups):
        raise ValueError(f"the conditions of these images are {', '.join(groups)}")

    icc_rows = []
    for scope in ["all"] + (groups if len(groups) > 1 else []):
        chosen = [i for i, condition in enumerate(conditions) if scope in ("all", condition)]
        value, low, high = icc_2_1(ratings[chosen])
        chosen_brains = [brains[i] for i in chosen]
        boot_low, boot_high = bootstrap_icc(ratings[chosen], chosen_brains, [conditions[i] for i in chosen])
        icc_rows.append({
            "metric": METRICS[metric], "images_from": scope, "images": len(chosen),
            "brains": len(set(chosen_brains)), "operators": len(names), "icc_2_1": value,
            "ci_low": low, "ci_high": high, "brain_bootstrap_low": boot_low, "brain_bootstrap_high": boot_high})

    altman_rows = []
    for i, j in combinations(range(len(names)), 2):
        for scale in ("difference", "ratio"):
            first, second = ratings[:, i], ratings[:, j]
            if scale == "ratio":
                result = bland_altman(np.log(first), np.log(second))
                result = {name: math.exp(value) if name != "sd" else value for name, value in result.items()}
                result["sd_log"] = result.pop("sd")
                result["sd"] = math.nan
            else:
                result = dict(bland_altman(first, second), sd_log=math.nan)
            altman_rows.append({"metric": METRICS[metric], "operator_1": names[i], "operator_2": names[j],
                                "scale": scale, "images": len(images), **result})
    altman_rows = [{name: row[name] for name in altman_rows[0]} for row in altman_rows]

    condition_rows = []
    if pair is not None:
        for i, name in enumerate(names):
            condition_rows.append({"metric": METRICS[metric], "operator": name,
                                   **compare_conditions(ratings[:, i], brains, conditions, tuple(pair))})
        for i, j in combinations(range(len(names)), 2):
            result = compare_conditions(ratings[:, i] - ratings[:, j], brains, conditions, tuple(pair))
            result["hedges_g"] = math.nan  # It would be relative to the disagreement, not to the biology
            condition_rows.append({"metric": METRICS[metric], "operator": f"{names[i]} - {names[j]}", **result})

    os.makedirs(output, exist_ok=True)
    write_rows(os.path.join(output, "icc.csv"), icc_rows)
    write_rows(os.path.join(output, "bland_altman.csv"), altman_rows)
    conditions_path = os.path.join(output, "conditions.csv")
    if condition_rows:
        write_rows(conditions_path, condition_rows)
    elif os.path.exists(conditions_path):
        os.remove(conditions_path)  # From the analysis that is being replaced
    write_rows(os.path.join(output, "measurements.csv"), [
        {"blind_filename": image, "original_filename": key[image].get("original_filename", ""),
         "condition": key[image]["condition"], "brain": key[image]["brain"],
         **{f"{name}: {METRICS[metric]}": value for name, value in zip(names, values)}}
        for image, values in zip(images, ratings.tolist())])
    plot_bland_altman(ratings, names, conditions, metric, os.path.join(output, "bland_altman.png"))
    print_summary(icc_rows, altman_rows, condition_rows)
    return warnings


def print_summary(icc_rows: list, altman_rows: list, condition_rows: list) -> None:
    print(f"\n{icc_rows[0]['metric']}\n\nICC(2,1), absolute agreement [95% CI]")
    for row in icc_rows:
        print(f"  {row['images_from']:<8} {row['icc_2_1']:.3f} [{row['ci_low']:.3f}, {row['ci_high']:.3f}]"
              f"   {row['images']} images, {row['brains']} brains")
    print("\nBland-Altman: bias [95% limits of agreement]")
    for row in altman_rows:
        sign = "/" if row["scale"] == "ratio" else "-"
        print(f"  {row['operator_1']} {sign} {row['operator_2']}: {row['bias']:.3g} "
              f"[{row['lower_limit']:.3g}, {row['upper_limit']:.3g}]")
    if condition_rows:
        first = condition_rows[0]
        print(f"\n{first['condition_1']} - {first['condition_2']}, one value per brain [95% CI]")
        for row in condition_rows:
            print(f"  {row['operator']}: {row['difference']:.3g} [{row['ci_low']:.3g}, {row['ci_high']:.3g}]"
                  f"  p = {row['p_value']:.2g}")


def main(arguments: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Compare the results of several operators that quantified the same blind images.")
    parser.add_argument("operators", nargs="+", metavar="NAME=RESULTS.csv", help="results file of each operator")
    parser.add_argument("--key", required=True, help="key written by blind_images.py")
    parser.add_argument("-o", "--output", required=True, help="folder for the results")
    parser.add_argument("--metric", choices=list(METRICS), default="spread_xy_um",
                        help="column to compare (default: %(default)s)")
    parser.add_argument("--conditions", nargs=2, metavar=("A", "B"),
                        help="conditions to compare, as A - B (default: the two in the key)")
    parser.add_argument("--exclude", metavar="TEXT",
                        help="leave out the images that any operator marked with this text in the observation")
    parser.add_argument("--overwrite", action="store_true", help="replace the results of a previous analysis")
    options = parser.parse_args(arguments)

    operators = {}
    for text in options.operators:
        name, separator, path = text.partition("=")
        if not (separator and name and path) or name in operators:
            parser.error(f"{text}: write each operator once, as NAME=RESULTS.csv")
        operators[name] = path
    if len(operators) < 2:
        parser.error("at least two operators are needed")
    existing = [name for name in OUTPUT_FILES if os.path.exists(os.path.join(options.output, name))]
    if existing and not options.overwrite:
        parser.error(f"{options.output} already has {', '.join(existing)} (use --overwrite to replace them)")

    try:
        warnings = analyze(operators, read_key(options.key), options.metric, options.conditions,
                           options.output, options.exclude)
    except (OSError, ValueError) as error:
        parser.exit(2, f"The analysis was not done: {error}\n")
    print(f"\nResults in {options.output}")
    for warning in warnings:
        print(f"WARNING - {warning}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
