"""
Image loading for MorphoScope, independent of the graphical interface.

Reads CZI, TIF and LSM stacks and returns them in the (Z, X, Y) order that the
rest of the application uses. Nothing here opens a dialog, so the same loaders
serve the main window and the command-line scripts.

Author: Francisco Tassara
"""

import logging
from dataclasses import dataclass
from typing import List, Tuple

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
    metadata_found : bool
        False when a TIF has no ImageJ metadata and default values were used
    """
    channels: List[np.ndarray]
    channel_names: List[str]
    voxel_size: Tuple[float, float, float]
    dimensions: Tuple[int, int, int]
    padding: Tuple[int, int] = (0, 0)
    metadata_found: bool = True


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
    )


def load_tif(file_path: str) -> LoadedImage:
    """
    Load a 2D, 3D or 4D TIFF file, reading ImageJ metadata when available.

    Raises
    ------
    ValueError
        If the image has an unexpected number of dimensions
    """
    logger.info(f"Loading TIF file: {file_path}")

    with tifffile.TiffFile(file_path) as tiff:
        imagej_metadata = tiff.imagej_metadata
        metadata_found = imagej_metadata is not None
        if metadata_found:
            num_channels = imagej_metadata.get('channels', 1)
            voxel_size_z = float(imagej_metadata.get('spacing', Config.DEFAULT_VOXEL_SIZE_Z))
            logger.debug(f"ImageJ metadata: {num_channels} channels, z-spacing: {voxel_size_z} µm")
        else:
            logger.warning("No ImageJ metadata found. Using default values.")
            num_channels = 1
            voxel_size_z = Config.DEFAULT_VOXEL_SIZE_Z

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
    zlim, height, width = channels[0].shape

    logger.info(f"✓ TIF file loaded successfully: {width}x{height}x{zlim}")
    return LoadedImage(
        channels=channels,
        channel_names=_channel_names(num_channels),
        voxel_size=(Config.DEFAULT_VOXEL_SIZE_X, Config.DEFAULT_VOXEL_SIZE_Y, voxel_size_z),
        dimensions=(width, height, zlim),
        metadata_found=metadata_found,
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
