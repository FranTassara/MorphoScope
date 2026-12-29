# MorphoScope

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.17901990.svg)](https://doi.org/10.5281/zenodo.17901990)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

A Python-based GUI application for quantifying structural plasticity in neuronal projections, implementing the methodology from Petsakou et al., 2015 (*Cell*).

## Overview

This tool provides automated 3D quantification of neuronal structural plasticity from confocal microscopy images. It calculates:
- **3D spread** measurements (X, Y, Z axes)
- **Axonal volume** (integrated intensity)
- **Geometric volume** (physical volume of occupied voxels)
- **Fluorescence density** (normalized intensity)
- **PCA-based rotation** for objective axis alignment

The algorithm is based on the research published in:
> **Petsakou A, Sapsis T & Blau J (2015).** *Circadian rhythms in Rho1 activity regulate neuronal plasticity and network hierarchy.* Cell, 162(4):823-835. [DOI: 10.1016/j.cell.2015.07.010](https://doi.org/10.1016/j.cell.2015.07.010)

## Features

- **Multi-format support**: TIFF, CZI, and JPEG image stacks
- **Interactive ROI selection**: Polygon-based region of interest drawing
- **Real-time preview**: Visualize raw and filtered images
- **Advanced filtering**: Gaussian blur, median filter, and thresholding
- **Dual-channel analysis**: Separate channels for morphology and protein quantification
- **Batch processing**: Process multiple images sequentially
- **CSV export**: Export all measurements to spreadsheet-compatible format
- **Quantification records**: Save every parameter of each measurement and load it again to repeat it

## Installation

### Option 1: Standalone Executable

**Windows**

Download the latest release from the [Releases](https://github.com/FranTassara/MorphoScope/releases/tag/v1.0.0) page:
```bash
# Download Morphoscope.exe
# Double-click to run - no installation needed!
```

**macOS (Apple Silicon only — M1/M2/M3/M4)**

Download MorphoScope-macOS-arm64.zip from the same [Releases](https://github.com/FranTassara/MorphoScope/releases/tag/v1.0.0) page, then:

1. Unzip it (double-click the .zip, or unzip MorphoScope-macOS-arm64.zip).
2. The first time you open MorphoScope.app, macOS will warn that it can't verify the developer (the app isn't notarized by Apple). To open it anyway: Right-click (or Control-click) MorphoScope.app → Open → confirm Open in the dialog. If that doesn't show an "Open" option, go to System Settings → Privacy & Security, scroll down, and look for a message about MorphoScope being blocked, then click Open Anyway.
3. After this first-time confirmation, it opens normally with a regular double-click.

Note: this build only runs on Apple Silicon Macs (arm64). Intel Macs are not currently supported.

### Option 2: Python Installation

#### Prerequisites

- Python 3.8 or higher
- PySide6 (Qt for Python)
- Scientific computing libraries

#### Setup

1. **Clone the repository**
```bash
git clone https://github.com/FranTassara/MorphoScope.git
cd MorphoScope
```

2. **Create virtual environment** (recommended)
```bash
python -m venv venv
source venv/bin/activate  # On Windows: venv\Scripts\activate
```

3. **Install dependencies**
```bash
pip install -r requirements.txt
```

4. **Run the application**
```bash
python MorphoScope.py
```

## Quick Start

### Basic Workflow

1. **Load Images**: Click "Load Image" and select your confocal stack (TIFF/CZI)
2. **Set Voxel Dimensions**: Enter X, Y, Z voxel sizes in micrometers
3. **Apply Filters** (optional): 
   - Gaussian blur for noise reduction
   - Median filter for salt-and-pepper noise
   - Threshold to remove background
4. **Draw ROI**: Click "Select ROI" and draw polygon around region of interest
5. **Select Z-Range**: Choose which slices to analyze (default: all)
6. **Process**: Click "Process" to run the analysis
7. **Export Results**: Save measurements to CSV file

### Image Requirements

- **Format**: Confocal Z-stacks (TIFF, CZI, or LSM)
- **Recommended resolution**: 1024×1024 pixels
- **Bit depth**: 8-bit or 16-bit
- **Z-step size**: Consistent spacing (typically 1 μm)
- **Imaging**: Single channel or multi-channel (specify channel for analysis)

## Methodology

### Algorithm Overview

The analysis pipeline follows these steps:

1. **Image Loading & Preprocessing**
   - Load 3D image stack
   - Apply optional filters (Gaussian, median, threshold)
   - Extract user-defined ROI

2. **PCA-Based Rotation**
   - Calculate centroid of intensity-weighted Z-projection
   - Compute covariance matrix
   - Rotate image to align maximum spread with X-axis (objective coordinate system)
   - Apply additional 90° standardization rotation

3. **Mean 3D Curve Calculation**
   - For each X position, calculate intensity-weighted mean Y and Z positions
   - This defines the "spine" of the projection

4. **Local Spread Calculation**
   - For each X position, compute typical deviation (weighted standard deviation) in Y and Z
   - Weighting by fluorescence intensity (C_f) ensures bright regions contribute more

5. **Global Spread Metrics**
   - X-spread: Intensity-weighted standard deviation along X-axis
   - Y-spread: Square root of the intensity-weighted average of the local Y variances
   - Z-spread: Square root of the intensity-weighted average of the local Z variances
   - **3D spread**: Product of X, Y, and Z spreads (σ̄ₓ × σ̄ᵧ × σ̄_z)

6. **Volume and Fluorescence Metrics**
   - **Axonal volume (M)**: Sum of all intensity values (total fluorescent material)
   - **Geometric volume**: Physical volume of occupied voxels in µm³
   - **Fluorescence density**: Intensity normalized by occupied area

### Mathematical Formulation

Where C_f(x, y, z) represents fluorescence intensity at each voxel.

#### 3D Mean Curve

For each x position x_j, the intensity-weighted mean Y and Z coordinates define the central path:

$$P_y(x_j) = \frac{\sum_i y_i \cdot C_f(x_j, y_i, z_i)}{\sum_i C_f(x_j, y_i, z_i)}$$

$$P_z(x_j) = \frac{\sum_i z_i \cdot C_f(x_j, y_i, z_i)}{\sum_i C_f(x_j, y_i, z_i)}$$

This 3D curve (x, P_y(x), P_z(x)) represents the "backbone" of the axonal projection.

#### Local Spreads (Typical Deviations)

The local typical deviations measure spread around the mean curve at each x position:

$$\sigma_y(x_j) = \sqrt{\frac{\sum_i (y_i - P_y(x_j))^2 \cdot C_f(x_j, y_i, z_i)}{\sum_i C_f(x_j, y_i, z_i)}}$$

$$\sigma_z(x_j) = \sqrt{\frac{\sum_i (z_i - P_z(x_j))^2 \cdot C_f(x_j, y_i, z_i)}{\sum_i C_f(x_j, y_i, z_i)}}$$

These are intensity-weighted standard deviations at each X slice.

#### Global Spreads

**Y-axis and Z-axis global spreads** — square root of the intensity-weighted average of the local variances:

$$\bar{\sigma}_y = \sqrt{\frac{\sum_i \sigma_y(x_i)^2 \cdot C_f(x_i, y_i, z_i)}{M}}$$

$$\bar{\sigma}_z = \sqrt{\frac{\sum_i \sigma_z(x_i)^2 \cdot C_f(x_i, y_i, z_i)}{M}}$$

**X-axis global spread** — typical deviation of the entire distribution along X:

$$\bar{\sigma}_x = \sqrt{\frac{\sum_i (x_i - m_x)^2 \cdot C_f(x_i, y_i, z_i)}{M}}$$

where the intensity-weighted center of mass along X is:

$$m_x = \frac{\sum_i x_i \cdot C_f(x_i, y_i, z_i)}{M}$$

**3D Spread** — final metric combining all three axes:

$$\text{3D Spread} = \bar{\sigma}_x \times \bar{\sigma}_y \times \bar{\sigma}_z$$

#### Axonal Volume (Integrated Intensity)

Total fluorescent material:

$$M = \sum_i C_f(x_i, y_i, z_i)$$

This is the sum of the intensities of all the voxels, in arbitrary units. To compare it between images with different voxel sizes, multiply it by the voxel volume (δx · δy · δz).

#### Geometric Volume

Physical volume occupied by the neuronal projection:

$$V_{geometric} = N_{occupied} \cdot \delta x \cdot \delta y \cdot \delta z$$

Where N_occupied is the number of non-zero voxels. This metric quantifies the actual 3D space occupied by the projection, independent of fluorescence intensity.

#### Fluorescence Density

The fluorescence metric quantifies the concentration of fluorescent material within the projection. This implementation uses a maximum intensity Z-projection approach combined with automatic background thresholding:

$$\text{Fluorescence}_{px} = \frac{\sum_{(x,y) \in \Omega} \max_z(C_f(x,y,z))}{N_{occupied}}$$

$$\text{Fluorescence}_{\mu m^2} = \frac{\sum_{(x,y) \in \Omega} \max_z(C_f(x,y,z))}{N_{occupied} \cdot \delta x \cdot \delta y}$$

Where:
- max_z(C_f(x,y,z)) is the maximum intensity Z-projection
- $\Omega$ is the set of pixels inside the ROI where intensity > $T_{triangle}$ (Triangle threshold, computed only with the pixels inside the ROI).
- N_occupied is the number of pixels in $\Omega$ (pixels above threshold).
- δx, δy are voxel dimensions in µm

**Note**: This differs from the original MATLAB implementation which normalized by the full ROI cuboid volume. The current approach provides a more robust measure that:
1. Uses maximum projection to reduce background contributions
2. Counts only occupied pixels, making it independent of ROI shape
3. Uses the Triangle thresholding method to distinguish true signal from low-level background values.
4. Reports both per-pixel (AU/pixel) and per-area (AU/µm²) values

#### Symbol Reference

| Symbol | Description |
|--------|-------------|
| C_f(x,y,z) | Fluorescence intensity at voxel (x,y,z) |
| δx, δy, δz | Voxel dimensions (spacing between points) in µm |
| M | Axonal volume (total integrated intensity) |
| P_y, P_z | Intensity-weighted mean positions (3D curve) |
| σ_y, σ_z | Local typical deviations at each x position |
| σ̄_x, σ̄_y, σ̄_z | Global spreads along each axis |
| N_occupied | Number of pixels belonging to the signal mask |
| $\Omega$ | The region of the projection considered as "signal" (intensity > threshold) |

### Key Differences from Standard Metrics

⚠️ **Important**: These are not simple standard deviations:

1. **Intensity-weighted**: Bright regions contribute more to the measurements
2. **Asymmetric treatment**: X-axis uses the global standard deviation, while Y and Z use the square root of the averaged local variances
3. **Curved structures**: The 3D mean curve accounts for non-linear axonal paths
4. **Normalized by mass**: Global spreads are normalized by total fluorescence (M)

This approach is specifically designed for **curved, non-uniform neuronal projections** where simple bounding box or centroid-based measurements would be inaccurate.

## Output Format

### Quantification records

Each quantification also writes a JSON file in a folder next to the CSV (`results.csv` → `results_records/`). It contains everything needed to repeat the measurement: file name and SHA-256 of the image, channel, filters in order with their parameters, method and absolute value of the threshold, polygon vertices in pixels of the original file, slice range (counted from 0, both ends included), voxel size and its origin, version of MorphoScope, date, and the unrounded results.

To repeat a measurement, click **Load record** and choose the JSON file. MorphoScope restores the image, filters, polygon and slices; then click **Process image and save**. The recorded thresholds are used as they are, even if the method that calculates them has changed.

The last column of the CSV, `Record ID`, tells which record belongs to each row. CSV files created by earlier versions keep their own columns.

### Results table

Results are exported to CSV with the following columns:

| Column | Description | Units |
|--------|-------------|-------|
| Image filename | Source filename | — |
| Spread x [pixel] | X-axis spread (horizontal, maximum length direction) | pixels |
| Spread y [pixel] | Y-axis spread (vertical, perpendicular to X) | pixels |
| Spread z [pixel] | Z-axis spread (depth, dorsal-ventral) | pixels |
| Spread x*y [pixel²] | Product of X and Y spreads | pixels² |
| Spread x*y*z [pixel³] | 3D spread (product of all three) | pixels³ |
| Spread x [µm] | X-axis spread in physical units | µm |
| Spread y [µm] | Y-axis spread in physical units | µm |
| Spread z [µm] | Z-axis spread in physical units | µm |
| Spread x*y [µm²] | Product of X and Y spreads | µm² |
| Spread x*y*z [µm³] | 3D spread in physical units | µm³ |
| Axonal Volume (integrated intensity) | Sum of all intensity values | AU |
| Geometric volume [µm³] | Physical volume of occupied voxels | µm³ |
| Fluorescence_px [AU/pixel] | Mean intensity per occupied pixel | AU/pixel |
| Fluorescence_um [AU/µm²] | Mean intensity per physical area | AU/µm² |
| Observation | User notes | — |
| Record ID | Identifier of the quantification record | — |

### Metric Interpretation

- **3D Spread (σ̄_x × σ̄_y × σ̄_z)**: Measures spatial dispersion of the projection. Higher values indicate more spread/defasciculated projections. *Note: This is NOT a physical volume measurement.*

- **Axonal Volume (M)**: Total fluorescent content. Useful for comparing total protein/marker levels between conditions.

- **Geometric Volume**: Actual physical space occupied. Independent of fluorescence intensity.

- **Fluorescence Density**: Concentration of fluorescent signal. Useful for ensuring comparable staining (PDF) between experimental and control samples.

## Blind quantification

`scripts/blind_images.py` copies the stacks with random names, so that whoever draws the polygons does not know the condition of each image:

```bash
python scripts/blind_images.py stacks -o blind --key private/key.csv
```

The condition is read from the file names (ZT2, ZT14...). If the names do not have it, use `--sheet conditions.csv`, a CSV with the columns `filename`, `condition` and, optionally, `brain`. The originals are not modified.

- The key has the original name, condition, brain and SHA-256 of each copy. MorphoScope does not read it. Keep it where the operators do not look, and make a backup: without it, the results cannot be assigned to a condition.
- Both hemispheres get the same `brain` when the names differ only in `hizq` or `hder`. Otherwise, each image counts as one brain, unless the sheet says something else. The script prints how many brains it found.
- With several operators, give each one the same copies in a separate folder, and let each one save their own CSV file.
- The copies are identical to the originals, so they keep the metadata of the microscope, which may include the original name. MorphoScope does not show it, but ZEN and Fiji do: do not open the copies with other programs until the quantification is finished.

## Applying the filters afterwards

The records keep the polygon and the slices, so the images can be quantified without filters and filtered later:

```bash
python scripts/reprocess_results.py ana/results.csv -o ana_3percent.csv --filters percent:3
```

The result is the same as applying the filters in the window. The filters are applied in the order in which they are written: `percent:3` (percentage of the maximum), `triangle`, `gaussian:1` (sigma) and `median:3` (size). They replace those of the original quantification. The script uses the rows of the CSV, so a quantification whose row was deleted is left out. It writes a new CSV with its records and does not modify the original files. The fluorescence is not calculated.

## Agreement between operators

When two or more operators have quantified the same blind copies, `scripts/operator_agreement.py` compares their results:

```bash
python scripts/operator_agreement.py --key private/key.csv -o agreement Ana=ana/results.csv Luis=luis/results.csv
```

Run it when every operator has finished, because it reveals the conditions. It compares σ̄_x × σ̄_y in µm² (`--metric` chooses another column) and writes in the folder `agreement`:

- `icc.csv`: ICC(2,1), absolute agreement, with its 95% confidence interval. The value with all the images also grows with the difference between conditions, so the values within each condition are the strict ones. The `brain_bootstrap` interval resamples whole brains: prefer it when there are two hemispheres per brain.
- `bland_altman.csv` and `bland_altman.png`: for each pair of operators, bias and 95% limits of agreement, as a difference and as a ratio. Use the ratio if the disagreement grows with the size of the value. The confidence intervals treat the images as independent.
- `conditions.csv`: difference between the two conditions for each operator, with one value per brain (mean of its hemispheres), Welch's 95% confidence interval and p-value, and Hedges' g. The rows of two operators (`Ana - Luis`) tell whether the difference between conditions depends on who measured.
- `measurements.csv`: the values that were used.

Only the images quantified by all the operators are used; the others are listed. An operator with two rows for the same image must delete the discarded one. `--exclude TEXT` also leaves out the images that any operator marked with that text in the observation, for example because the sample was damaged. If the folders of records are next to the CSV files, the script also checks that the operators used the same filters, channel and voxel size.

With two or three operators, the confidence interval of the ICC is wide: report it together with the value.

## Threshold sweep

The complexity depends on the threshold. `scripts/threshold_sweep.py` measures how much: it takes the quantification records and repeats each one with the same image, filters, polygon and slices, changing only the threshold.

```bash
python scripts/threshold_sweep.py results_records -o sweep.csv
```

The thresholds are 0.5, 0.75, 1, 1.25, 1.5, 2 and 3 times two references: the value of the Triangle method for that image (`triangle`) and the threshold of the quantification (`record`). The table has one row per record, reference and factor, with the absolute threshold, σ̄_x × σ̄_y, both spreads, and the number of voxels and pixels above the threshold inside the polygon.

- `reproduces_record` is `True` when the recorded threshold gives the recorded result again. It is only filled in the row of the `record` reference with factor 1.
- In 8-bit images the intensities are integers, so close factors can select the same voxels and give identical rows.
- If the images are not next to the records, use `--images FOLDER`. They are recognized by their content, even if they were renamed.
- `--factors` and `--references` change the thresholds, and `--processors 8,10` restricts the script to some logical processors. See `--help`.

## Contributing

Contributions are welcome! Please feel free to submit a Pull Request. For major changes:

1. Fork the repository
2. Create your feature branch (`git checkout -b feature/AmazingFeature`)
3. Commit your changes (`git commit -m 'Add some AmazingFeature'`)
4. Push to the branch (`git push origin feature/AmazingFeature`)
5. Open a Pull Request

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Authors

- **Original Algorithm**: Afroditi Petsakou, Themistoklis P. Sapsis, Justin Blau
- **Python Implementation**: Francisco Joaquín Tassara

## Acknowledgments

- Original MATLAB implementation by Petsakou et al. (2015)
- Open-source Python scientific computing community (NumPy, SciPy, PySide6)

---

*For questions or issues, please open an issue on GitHub.*
