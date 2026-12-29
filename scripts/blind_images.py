"""
Copy image stacks with random names, to quantify them without knowing the condition.

The key that links each random name with its original goes to a separate CSV
file, outside the folder of the copies. The originals are not modified.

The condition of each image is read from its name (ZT2, ZT14...) or from a CSV
sheet with the columns "filename", "condition" and, optionally, "brain".

Example
-------
    python scripts/blind_images.py stacks -o blind --key private/key.csv

Author: Francisco Tassara
"""

import argparse
import csv
import os
import random
import re
import shutil
import sys
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from records import file_sha256

IMAGE_EXTENSIONS = (".czi", ".tif", ".lsm")
KEY_COLUMNS = ("blind_filename", "original_filename", "condition", "brain", "sha256", "original_folder")
CODE_CHARACTERS = "bcdfghjkmnpqrstvwx23456789"  # Easy to read, and never spell "zt"


def condition_from_name(filename: str) -> str:
    """
    "ZT2" or "ZT14" from a file name.

    Raises
    ------
    ValueError
        If the name has no ZT, or has two different ones
    """
    found = {int(hour) for hour in re.findall(r"(?<![a-z])ZT[ _-]?(\d{1,2})(?!\d)", filename, re.IGNORECASE)}
    if len(found) != 1:
        raise ValueError(f"{filename}: the name has {'no ZT' if not found else 'more than one ZT'}")
    return f"ZT{found.pop()}"


def brain_from_name(filename: str) -> str:
    """Name without the hemisphere (hizq, hder): equal for both sides of a brain."""
    stem = os.path.splitext(filename)[0]
    return re.sub(r"[ _-]+h[ _-]?(izq|der)(?![a-z])", "", stem, flags=re.IGNORECASE).strip()


def read_sheet(path: str) -> Dict[str, Dict[str, str]]:
    """Rows of the sheet of conditions, by file name. Accepts the CSV files of Excel."""
    content = Path(path).read_bytes()
    try:
        text = content.decode("utf-8-sig")
    except UnicodeDecodeError:
        text = content.decode("cp1252")
    lines = text.splitlines()
    delimiter = max(",;\t", key=lines[0].count) if lines else ","
    reader = csv.DictReader(lines, delimiter=delimiter)
    if not {"filename", "condition"} <= set(reader.fieldnames or []):
        raise ValueError(f'{path} needs the columns "filename" and "condition"')
    rows = {}
    for row in reader:
        name = (row["filename"] or "").strip()
        if not name:
            continue
        if name in rows:
            raise ValueError(f"{name} is repeated in the sheet")
        rows[name] = {key: (row.get(key) or "").strip() for key in ("condition", "brain")}
    return rows


def find_images(sources: List[str]) -> List[Path]:
    """Images among the sources, looking inside the folders but not in their subfolders."""
    images = []
    for source in map(Path, sources):
        if source.is_dir():
            images += [path for path in source.iterdir() if path.suffix in IMAGE_EXTENSIONS]
        elif source.is_file() and source.suffix in IMAGE_EXTENSIONS:
            images.append(source)
        else:
            raise ValueError(f"{source} is not a folder or an image ({', '.join(IMAGE_EXTENSIONS)})")
    if not images:
        raise ValueError("no images were found")
    return images


def build_key(images: List[Path], sheet: Optional[Dict[str, Dict[str, str]]] = None) -> List[Dict[str, str]]:
    """
    Assign a random name to each image.

    Returns
    -------
    List[Dict[str, str]]
        One row per image with KEY_COLUMNS, sorted by random name, so that the
        order says nothing about the originals

    Raises
    ------
    ValueError
        With every image that has a problem, one per line
    """
    problems = []
    for name, count in Counter(path.name.lower() for path in images).items():
        if count > 1:
            problems.append(f"{name}: there are {count} images with this name")

    rows, first_with = [], {}
    for path in images:
        try:
            if sheet is None:
                condition, brain = condition_from_name(path.name), ""
            elif path.name in sheet:
                condition, brain = sheet[path.name]["condition"], sheet[path.name]["brain"]
            else:
                raise ValueError(f"{path.name}: it is not in the sheet")
            if not condition:
                raise ValueError(f"{path.name}: its condition is empty")
        except ValueError as error:
            problems.append(str(error))
            continue
        digest = file_sha256(str(path))
        if digest in first_with and first_with[digest] != path.name:
            problems.append(f"{path.name}: it is the same image as {first_with[digest]}")
        first_with.setdefault(digest, path.name)
        rows.append({
            "original_filename": path.name,
            "condition": condition,
            "brain": brain or brain_from_name(path.name),
            "sha256": digest,
            "original_folder": os.path.abspath(path.parent),
        })
    if problems:
        raise ValueError("\n".join(problems))

    generator = random.SystemRandom()  # Without a seed: the names cannot be obtained again
    codes = set()
    while len(codes) < len(rows):
        codes.add("".join(generator.choice(CODE_CHARACTERS) for _ in range(5)))
    codes = list(codes)
    generator.shuffle(codes)
    for row, code in zip(rows, codes):
        row["blind_filename"] = f"img_{code}{os.path.splitext(row['original_filename'])[1]}"
    return sorted(rows, key=lambda row: row["blind_filename"])


def check_destinations(images: List[Path], output: str, key: str) -> None:
    """Refuse the destinations that would overwrite something or reveal the conditions."""
    output_path, key_path = Path(os.path.realpath(output)), Path(os.path.realpath(key))
    if key_path == output_path or output_path in key_path.parents:
        raise ValueError("the key cannot be inside the folder of the copies")
    if any(Path(os.path.realpath(image.parent)) in (output_path, *output_path.parents) for image in images):
        raise ValueError("the folder of the copies cannot be inside the folder of the originals")
    if key_path.exists():
        raise ValueError(f"{key} already exists; without it, the images it describes cannot be identified")
    if not key_path.parent.is_dir():
        raise ValueError(f"the folder {key_path.parent} does not exist")
    if output_path.exists() and (not output_path.is_dir() or any(output_path.iterdir())):
        raise ValueError(f"{output} is not an empty folder")


def copy_images(rows: List[Dict[str, str]], output: str) -> None:
    """
    Copy the images of a key and check each copy.

    They are copied in the order of the random names, and all get the same
    modification date, because the dates would group the images of a session.
    """
    os.makedirs(output, exist_ok=True)
    date = None
    for number, row in enumerate(rows, 1):
        print(f"[{number}/{len(rows)}] {row['blind_filename']}", flush=True)
        copy = os.path.join(output, row["blind_filename"])
        shutil.copyfile(os.path.join(row["original_folder"], row["original_filename"]), copy)
        if file_sha256(copy) != row["sha256"]:
            raise OSError(f"{row['blind_filename']} was not copied correctly")
        date = date or os.stat(copy).st_mtime
        os.utime(copy, (date, date))


def write_key(rows: List[Dict[str, str]], path: str) -> None:
    with open(path, "x", newline="", encoding="utf-8") as key_file:
        writer = csv.DictWriter(key_file, KEY_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)


def main(arguments: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Copy image stacks with random names, to quantify them without knowing the condition.")
    parser.add_argument("sources", nargs="+", help="images or folders that contain them")
    parser.add_argument("-o", "--output", required=True, help="new folder for the copies")
    parser.add_argument("--key", required=True,
                        help="CSV file to create with the original names; keep it away from the operators")
    parser.add_argument("--sheet", help='CSV with the columns "filename", "condition" and, optionally, '
                                        '"brain" (default: read ZT from the names)')
    options = parser.parse_args(arguments)

    try:
        images = find_images(options.sources)
        check_destinations(images, options.output, options.key)
        rows = build_key(images, read_sheet(options.sheet) if options.sheet else None)
    except (OSError, ValueError) as error:
        parser.exit(2, f"Nothing was copied:\n{error}\n")

    # The key is written before the copies: if the computer stops, no copy is left unidentified
    write_key(rows, options.key)
    try:
        copy_images(rows, options.output)
    except OSError as error:
        parser.exit(1, f"The copy is incomplete: {error}\n"
                       f"Delete {options.output} and {options.key}, and start again.\n")

    # Only totals: whoever runs the script may also be an operator
    conditions = Counter(row["condition"] for row in rows)
    print(f"{len(rows)} images from {len({(row['condition'], row['brain']) for row in rows})} brains ("
          + ", ".join(f"{name}: {count}" for name, count in sorted(conditions.items())) + ")")
    print(f"Copies in {options.output}; key in {options.key}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
