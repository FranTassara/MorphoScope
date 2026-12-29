"""
Filters, thresholds and region of interest, independent of the graphical interface.

All functions take a (Z, X, Y) stack and return a new array: the input is never
modified. Coordinates are (x, y) in pixels of the loaded stack.

Author: Francisco Tassara
"""

from typing import Optional, Sequence, Tuple

import numpy as np
from matplotlib.path import Path as MPLPath
from scipy.ndimage import median_filter
from skimage.filters import gaussian, threshold_triangle


def apply_threshold(stack: np.ndarray, threshold: float) -> np.ndarray:
    """
    Set to zero every voxel at or below an absolute threshold.

    The stack is not binarized: voxels above the threshold keep their intensity,
    which later weights the spreads.
    """
    result = stack.copy()
    result[result <= threshold] = 0
    return result


def percent_of_max_threshold(stack: np.ndarray, percent: float) -> float:
    """Absolute threshold equal to a percentage (0-100) of the stack maximum."""
    return (percent / 100.0) * np.max(stack)


def triangle_threshold(
    stack: np.ndarray,
    region: Optional[Tuple[slice, slice]] = None
) -> float:
    """
    Absolute threshold given by the Triangle method.

    Parameters
    ----------
    stack : np.ndarray
        Complete channel, before applying the polygon
    region : Tuple[slice, slice], optional
        Part of the stack that comes from the file (LoadedImage.region). The
        zeros added to non-square CZI files are not background: counting them
        would raise the peak of the histogram and shift the threshold.
    """
    if region is not None:
        stack = stack[(slice(None),) + tuple(region)]
    return threshold_triangle(stack)


def apply_gaussian(stack: np.ndarray, sigma: float) -> np.ndarray:
    """Gaussian blur in 3D (the same sigma, in voxels, along Z, X and Y)."""
    return gaussian(stack, sigma=sigma, preserve_range=True)


def apply_median(stack: np.ndarray, size: int) -> np.ndarray:
    """Median filter applied to each Z slice separately."""
    return np.stack([median_filter(plane, size=size) for plane in stack], axis=0)


def polygon_mask(
    vertices: Sequence[Tuple[float, float]],
    shape_xy: Tuple[int, int]
) -> np.ndarray:
    """
    Boolean (X, Y) mask of the pixels inside a polygon.

    Parameters
    ----------
    vertices : sequence of (x, y)
        Polygon vertices; the polygon is closed automatically
    shape_xy : Tuple[int, int]
        Mask shape: number of positions along x and along y

    Notes
    -----
    A pixel belongs to the region when its integer coordinate (i, j) falls inside
    the polygon. The viewer draws that pixel from i to i+1, so the test uses its
    corner and not its center.
    """
    closed = np.array(list(vertices) + [vertices[0]])
    size_x, size_y = shape_xy
    x, y = np.meshgrid(np.arange(size_x), np.arange(size_y), indexing='ij')
    points = np.column_stack((x.ravel(), y.ravel()))
    return MPLPath(closed).contains_points(points).reshape(size_x, size_y)


def apply_mask(stack: np.ndarray, mask_xy: np.ndarray) -> np.ndarray:
    """Set to zero, in every Z slice, the pixels outside an (X, Y) mask."""
    result = stack.copy()
    result[:, ~mask_xy] = 0
    return result


def crop_z(stack: np.ndarray, z_start: int, z_end: int) -> np.ndarray:
    """Slices from z_start to z_end, both included and counted from 0."""
    return stack[z_start:z_end+1]
