"""
Image loading for MorphoScope, independent of the graphical interface.

Reads CZI, TIF and LSM stacks and returns them in the (Z, X, Y) order that the
rest of the application uses. Nothing here opens a dialog, so the same loaders
serve the main window and the command-line scripts.

Author: Francisco Tassara
"""

import logging
from dataclasses import dataclass
from typing import List, Optional, Tuple

import numpy as np
import tifffile

from config import Config

logger = logging.getLogger(__name__)


@dataclass
class LoadedImage:
    """
    A stack as it is held in memory after loading.

    Attributes
    ----------
    channels : List[np.ndarray]
        One (Z, X, Y) array per channel
    channel_names : List[str]
        Display names, "Channel 1", "Channel 2"...
    voxel_size : Tuple[float, float, float]
        Voxel size (x, y, z) in micrometers
    dimensions : Tuple[int, int, int]
        Size shown in the interface (width, height, depth), padding included
    padding : Tuple[int, int]
        Columns and rows of zeros added before the image (x, y). Subtract them
        from a loaded coordinate to obtain the coordinate in the original file.
    original_size : Tuple[int, int] or None
        Size (width, height) of the image in the file, without padding.
        None means that there is no padding.
    assumed_axes : Tuple[str, ...]
        Axes ('X', 'Y', 'Z') whose voxel size was not in the file, so that
        voxel_size holds the default of Config for them
    """
    channels: List[np.ndarray]
    channel_names: List[str]
    voxel_size: Tuple[float, float, float]
    dimensions: Tuple[int, int, int]
    padding: Tuple[int, int] = (0, 0)
    original_size: Optional[Tuple[int, int]] = None
    assumed_axes: Tuple[str, ...] = ()

    @property
    def region(self) -> Tuple[slice, slice]:
        """Slices along x and y that select the image and leave the padding out."""
        width, height = self.original_size or self.dimensions[:2]
        x_start, y_start = self.padding
        return slice(x_start, x_start + width), slice(y_start, y_start + height)


def _channel_names(num_channels: int) -> List[str]:
    return [f"Channel {i+1}" for i in range(num_channels)]


def load_czi(file_path: str) -> LoadedImage:
    """
    Load a Zeiss CZI file. Non-square images are centered in a square of zeros.

    Raises
    ------
    KeyError
        If a required metadata key is missing
    """
    # Imported here so that TIF and LSM files can be read without pylibCZIrw
    from pylibCZIrw import czi

    logger.info(f"Loading CZI file: {file_path}")

    with czi.open_czi(file_path) as czifile:
        metadata = czifile.metadata
        image_info = metadata['ImageDocument']['Metadata']['Information']['Image']

        width_px = int(image_info['SizeX'])
        height_px = int(image_info['SizeY'])
        zlim = int(image_info['SizeZ'])
        num_channels = int(image_info.get('SizeC', 1))

        distances = metadata['ImageDocument']['Metadata']['Scaling']['Items']['Distance']
        voxel_size = tuple(
            float(next(item for item in distances if item['@Id'] == axis)['Value']) * 1e6
            for axis in ('X', 'Y', 'Z')
        )

        logger.debug(f"CZI metadata: {width_px}x{height_px}x{zlim}, "
                     f"{num_channels} channels, voxel: {voxel_size[0]:.3f}x"
                     f"{voxel_size[1]:.3f}x{voxel_size[2]:.3f} µm")

        max_dim = max(width_px, height_px)
        x_start = (max_dim - width_px) // 2
        y_start = (max_dim - height_px) // 2

        channels = []
        for c in range(num_channels):
            stack = np.stack(
                [czifile.read(plane={"C": c, "Z": z})[:, :, 0] for z in range(zlim)],
                axis=0
            )

            if width_px != height_px:
                padded = np.zeros((zlim, max_dim, max_dim), dtype=stack.dtype)
                padded[:, y_start:y_start+height_px, x_start:x_start+width_px] = stack
                stack = padded
                logger.debug(f"Applied zero-padding: {width_px}x{height_px} -> {max_dim}x{max_dim}")

            channels.append(stack.transpose(0, 2, 1))  # (Z, Y, X) -> (Z, X, Y)

    logger.info("✓ CZI file loaded successfully")
    return LoadedImage(
        channels=channels,
        channel_names=_channel_names(num_channels),
        voxel_size=voxel_size,
        dimensions=(max_dim, max_dim, zlim),
        padding=(x_start, y_start),
        original_size=(width_px, height_px),
    )


# Micrometers per unit, as ImageJ writes it. Some tifffile versions return the
# micro sign as the literal text \u00B5.
_MICROMETERS_PER_UNIT = {
    "micron": 1.0, "microns": 1.0, "um": 1.0, "\u00b5m": 1.0, "\u03bcm": 1.0, "\\u00b5m": 1.0,
    "nm": 1e-3, "mm": 1e3, "cm": 1e4,
}


def _tif_pixel_size(tiff: tifffile.TiffFile, tag_name: str, unit: float) -> Optional[float]:
    """Pixel size in micrometers from a resolution tag (pixels per unit), or None."""
    tag = tiff.pages[0].tags.get(tag_name)
    if tag is None:
        return None
    pixels, units = tag.value
    if pixels <= 0 or units <= 0:
        return None
    return unit * units / pixels


def load_tif(file_path: str) -> LoadedImage:
    """
    Load a 2D, 3D or 4D TIFF file, reading ImageJ metadata when available.

    The voxel size is read only from files calibrated in a unit of length by
    ImageJ/Fiji. Other TIFs usually carry a printing resolution (72 dpi) that
    says nothing about the sample; for them the defaults of Config are used and
    listed in assumed_axes.

    Raises
    ------
    ValueError
        If the image has an unexpected number of dimensions
    """
    logger.info(f"Loading TIF file: {file_path}")

    with tifffile.TiffFile(file_path) as tiff:
        imagej_metadata = tiff.imagej_metadata or {}
        num_channels = imagej_metadata.get('channels', 1)
        unit = _MICROMETERS_PER_UNIT.get(str(imagej_metadata.get('unit', '')).lower())

        voxel_size_x = voxel_size_y = voxel_size_z = None
        if unit is not None:
            voxel_size_x = _tif_pixel_size(tiff, 'XResolution', unit)
            voxel_size_y = _tif_pixel_size(tiff, 'YResolution', unit)
        if imagej_metadata.get('spacing'):
            # Without a known unit the spacing is taken as micrometers
            voxel_size_z = abs(float(imagej_metadata['spacing'])) * (unit or 1.0)

        full_image = tiff.asarray()

    dims = full_image.ndim
    if dims == 2:
        # Single slice, single channel
        channels = [full_image[np.newaxis, :, :]]
    elif dims == 3:
        if num_channels > 1 and full_image.shape[0] == num_channels:
            # Multi-channel, single Z
            channels = [full_image[c][np.newaxis, :, :] for c in range(num_channels)]
        else:
            # Single channel, multiple Z
            channels = [full_image]
    elif dims == 4:
        # Multi-channel, multiple Z: (Z, C, Y, X)
        channels = [full_image[:, c, :, :] for c in range(num_channels)]
    else:
        raise ValueError(f"Unexpected image dimensions: {dims}")

    if len(channels) != num_channels:
        raise ValueError(
            f"The metadata declares {num_channels} channels but the image has "
            f"shape {full_image.shape}"
        )

    channels = [channel.transpose(0, 2, 1) for channel in channels]  # -> (Z, X, Y)
    zlim, width, height = channels[0].shape

    found = {'X': voxel_size_x, 'Y': voxel_size_y, 'Z': voxel_size_z}
    defaults = {'X': Config.DEFAULT_VOXEL_SIZE_X, 'Y': Config.DEFAULT_VOXEL_SIZE_Y,
                'Z': Config.DEFAULT_VOXEL_SIZE_Z}
    # A single slice has no spacing to miss
    assumed_axes = tuple(axis for axis, size in found.items()
                         if size is None and not (axis == 'Z' and zlim == 1))
    voxel_size = tuple(defaults[axis] if size is None else size
                       for axis, size in found.items())
    if assumed_axes:
        logger.warning(f"No voxel size in the file for {', '.join(assumed_axes)}. "
                       f"Using default values.")

    logger.info(f"✓ TIF file loaded successfully: {width}x{height}x{zlim}, "
                f"voxel: {voxel_size[0]:.4f}x{voxel_size[1]:.4f}x{voxel_size[2]:.4f} µm")
    return LoadedImage(
        channels=channels,
        channel_names=_channel_names(num_channels),
        voxel_size=voxel_size,
        dimensions=(width, height, zlim),
        assumed_axes=assumed_axes,
    )


def load_lsm(file_path: str) -> LoadedImage:
    """Load a Zeiss LSM file (a TIFF with Zeiss metadata)."""
    logger.info(f"Loading LSM file: {file_path}")

    with tifffile.TiffFile(file_path) as tif:
        metadata = tif.lsm_metadata

        num_channels = metadata['DimensionChannels']
        zlim = metadata['DimensionZ']
        width = metadata['DimensionX']
        height = metadata['DimensionY']
        voxel_size = tuple(metadata[f'VoxelSize{axis}'] * 1e6 for axis in 'XYZ')

        logger.debug(f"LSM metadata: {width}x{height}x{zlim}, {num_channels} channels, "
                     f"voxel: {voxel_size[0]:.3f}x{voxel_size[1]:.3f}x{voxel_size[2]:.3f} µm")

        if num_channels == 1:
            channels = [tif.asarray().transpose((0, 2, 1))]  # (Z, Y, X) -> (Z, X, Y)
        else:
            full_image = tif.asarray(series=0)  # (Z, C, Y, X)
            channels = [
                full_image[:, c, :, :].transpose((0, 2, 1))
                for c in range(num_channels)
            ]

    logger.info("✓ LSM file loaded successfully")
    return LoadedImage(
        channels=channels,
        channel_names=_channel_names(num_channels),
        voxel_size=voxel_size,
        dimensions=(width, height, zlim),
    )


_LOADERS = {".czi": load_czi, ".tif": load_tif, ".lsm": load_lsm}


def load_image(file_path: str) -> LoadedImage:
    """
    Load a stack with the loader that matches its extension.

    Raises
    ------
    ValueError
        If the extension is not supported
    """
    for extension, loader in _LOADERS.items():
        if file_path.endswith(extension):
            return loader(file_path)
    raise ValueError(f"Unsupported file format: {file_path}")
