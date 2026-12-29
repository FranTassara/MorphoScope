"""
Repeat a quantification from its record, without the graphical interface.

Author: Francisco Tassara
"""

from typing import Any, Dict

import numpy as np

from image_io import LoadedImage
from image_processor import ImageProcessor
from preprocessing import apply_mask, crop_z, polygon_mask, run_step
from records import to_loaded


def filtered_channel(image: LoadedImage, record: Dict[str, Any]) -> np.ndarray:
    """Channel of the record after its filters, with the recorded thresholds."""
    stack = image.channels[record["channel"] - 1]
    for step in record["steps"]:
        stack, _ = run_step(stack, step, image.region)
    return stack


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
    return measure_stack(filtered_channel(image, record), image, record)
