"""
Repeat a quantification from its record, without the graphical interface.

Author: Francisco Tassara
"""

import math
from typing import Any, Dict, List, Tuple

import numpy as np

from image_io import LoadedImage
from image_processor import ImageProcessor
from preprocessing import apply_mask, crop_z, polygon_mask, run_step, step_threshold
from records import to_loaded


def apply_recorded_steps(
    image: LoadedImage,
    channel: int,
    steps: List[Dict[str, Any]]
) -> Tuple[np.ndarray, List[str]]:
    """
    Apply the filters of a record to a channel, with the recorded thresholds.

    Parameters
    ----------
    channel : int
        Counted from 1, as in the record

    Returns
    -------
    Tuple[np.ndarray, List[str]]
        The filtered stack, and a description of each threshold that would be
        different if it were calculated now (for example, because the record
        comes from a version with another definition of the threshold)
    """
    stack = image.channels[channel - 1]
    changes = []
    for step in steps:
        if step.get("threshold") is not None:
            current = step_threshold(stack, step, image.region)
            if not math.isclose(current, step["threshold"], rel_tol=1e-6):
                changes.append(f"channel {channel}, {step['filter']}: "
                               f"{step['threshold']:g} recorded, {current:g} now")
        stack, _ = run_step(stack, step, image.region)
    return stack, changes


def measure_stack(stack: np.ndarray, image: LoadedImage, record: Dict[str, Any]) -> Dict[str, float]:
    """Unrounded results of a filtered stack with the polygon and slices of a record."""
    vertices = to_loaded(record["polygon"]["vertices_xy"], image.padding)
    masked = apply_mask(stack, polygon_mask(vertices, stack.shape[1:]))
    masked = crop_z(masked, record["z_range"]["first"], record["z_range"]["last"])
    voxel_size = [record["voxel_size_um"][axis]["value"] for axis in "xyz"]
    return ImageProcessor(*voxel_size).process_image(masked)["unrounded"]


def repeat_measurement(image: LoadedImage, record: Dict[str, Any]) -> Dict[str, float]:
    """
    Repeat the complexity measurement described by a record.

    Parameters
    ----------
    image : LoadedImage
        The stack of the record, loaded with image_io.load_image
    record : dict
        Read with records.load_record

    Returns
    -------
    Dict[str, float]
        Unrounded results, with the same keys as record["results"]
    """
    stack, _ = apply_recorded_steps(image, record["channel"], record["steps"])
    return measure_stack(stack, image, record)
