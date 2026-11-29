# UnBack

This repository includes methods for subtracting the background in fluorescence microscopy images of cells
(e.g. bacteria on agarose pads). The background is estimated from the cell-free pixels only:
- The image is divided into square tiles (sectors).
- In each tile, the median of the pixels away from any cell is taken.
- These medians are smoothed into a background surface, which is subtracted from the image.

This tile implementation is fast. A rolling window with a 1-pixel step would be an alternative, but a slower one.

| File | Purpose |
|---|---|
| `uneven_background_correction.py` | Background estimation and correction |
| `nd2_to_array.py` | Nikon ND2 reader for single images, time series, positions and channels |
| `test_uneven_background_correction.ipynb` | Worked example |

## Installation

Clone or download this repository and add its folder to the Python path.

Requirements:
- Python 3, `numpy`, `scipy`, `scikit-image`;
- `matplotlib` (imported by the correction module);
- `pims` and `pims_nd2` for `nd2_to_array.py`.

The TIFF example also uses tifffile.

```python
import sys
sys.path.append(r'path/to/UnBack')
import uneven_background_correction as bkg
```

---

## How the background is estimated

1. **Cells.** The cells are found in the phase-contrast image: `get_inverted_mask()` inverts it (cells are dark
   in phase) and applies an Otsu threshold.

2. **Margin.** Pixels within `dilation` px of a cell are left out. Bright cells are surrounded by a glow of
   out-of-focus and scattered light, which must not be counted as background. The pixels that remain are
   the cell-free pixels.
3. **Tiles.** The image is divided into square tiles of `estimation_step` px, and each tile gets the median of
   its cell-free pixels.
4. **Surface.** The tile medians are smoothed with a Gaussian (`smoothing_sigma` px) into a background surface.
5. **Subtraction.** `subtracted = image − surface`.
6. **Flat field.** The surface also follows the excitation light, because the background fluorescence
   (medium, agarose, glass) is excited by the same light as the cells. Dividing by the normalised surface
   corrects uneven excitation: `corrected = subtracted / profile`.

---

## How to use

### 1. Read the images

```python
import numpy as np
import tifffile
import nd2_to_array as ndtwo
import uneven_background_correction as bkg

# TIF files
phase_image = tifffile.imread('Point0000_ChannelTrans.tif').astype(float)
fluor_image = tifffile.imread('Point0000_ChannelmCherry.tif').astype(float)

# or ND2 files (single image per file: element [2] is the image)
phase_image = ndtwo.nd2_to_array('Point0000_ChannelTrans_Seq0000.nd2')[2].astype(float)
fluor_image = ndtwo.nd2_to_array('Point0000_ChannelmCherry_Seq0001.nd2')[2].astype(float)
```

What element `[2]` of `nd2_to_array` holds depends on the acquisition:

| acquisition | `[2]` |
|---|---|
| single image | the image |
| stream / time-lapse (`'t'`) | `{frame: image}` |
| several positions and channels (`'mc'`) | `{position: {channel: image}}` |

### 2. Make the cell mask

```python
phase_mask = bkg.get_inverted_mask(phase_image)      # True = cell (dark core in phase contrast)
```



Check the mask by eye:

```python
import matplotlib.pyplot as plt
plt.imshow(phase_image, cmap='gray'); plt.contour(phase_mask, [0.5], colors='r', linewidths=0.5); plt.show()
```

### 3. Subtract the background

```python
corrected, subtracted, surface = bkg.back_sub(
    fluor_image, phase_mask,
    dilation=15,              # px around every cell left out of the background
    estimation_step=128,      # px, side of the tiles
    smoothing_sigma=60)       # px, smoothing of the tile medians
```

| output | |
|---|---|
| `corrected` `[0]` | background subtracted and divided by the flat-field profile (uneven excitation corrected) |
| `subtracted` `[1]` | background subtracted |
| `surface` `[2]` | the background surface (counts) |

Which output to use:
- `subtracted` when only the background has to go: segmentation, spot detection, intensities within a cell,
  ratios between compartments of the same cell.
- `corrected` when absolute intensities are compared between cells in different parts of the field (e.g.
  concentrations). See [step 6](#6-flat-field-and-camera-offset).

### 4. Check the result

```python
from scipy import ndimage
excluded = ndimage.binary_dilation(phase_mask, iterations=15)
free = ~excluded & (fluor_image != 0)
print(np.nanmedian(subtracted[free]))  # near zero if the background is well estimated
```

Use the same dilation setting as in the correction. With `show=True`, the function displays the dilated mask, tile medians, smoothed background, corrected image and background within the mask.

### 5. Choose the settings

**`dilation`: cover the glow of the cells.** Measure how far the glow reaches:

```python
from scipy import ndimage
cells = phase_mask
dist = ndimage.distance_transform_edt(~cells)              # px to the nearest cell
far = np.median(fluor_image[dist > 60])
for a, b in [(1, 3), (3, 5), (5, 10), (10, 15), (15, 20), (20, 30), (30, 40), (40, 60)]:
    ring = (dist > a) & (dist <= b)
    print(f'{a:>2}-{b:<2} px: {np.median(fluor_image[ring]) - far:7.1f} counts above the far background')
```

- The glow fades slowly, so `dilation` is a compromise: a wider margin removes more glow but leaves fewer
  cell-free pixels.
- Example: bright HupA-mCherry cells at 66 nm/px, with 'far' meaning pixels more than 60 px from any cell.
  The excess was 290 counts at 5–10 px, 190 at 10–15 px, 80 at 20–30 px, 44 at 30–40 px and 18 at 40–60 px.
  - Widening the margin from 30 to 60 px lowered the background by 8–15 counts and changed cell intensities
    by only +0.3 to +0.6 %.
  - But it left only 25–46 % of the field as background, and 3–27 of the 256 tiles were empty.
  - 30 px (63–77 % of the field cell-free, no empty tiles) was the better compromise.
- The glow scales with the brightness of the cells, so the relative error is similar for dim cells, and dim
  signals need a smaller margin.
- An empty tile yields NaN, which can propagate during smoothing and normalization. Reduce the dilation or increase the tile size if this happens.

**`estimation_step` and `smoothing_sigma`: how fast the background may change across the field.**
- Large values follow only slow changes, such as uneven illumination, and are robust against local
  contamination.
- Small values follow faster changes, but also the glow of dense groups of cells.
- The defaults (128 px tiles, σ = 60 px) suit a 2048 × 2048 field.
- Choose a tile size that divides both image dimensions, as specified in the original implementation.

### 6. Flat field and camera offset

Dividing by the surface corrects uneven excitation only if two things hold:
- The background fluorescence scales with the excitation light.
- The camera offset is removed first. Most scientific cameras add a fixed offset, often 100 counts, to every
  pixel. It doesn't scale with the light, so it must not be part of the excitation profile.

The profile is the smoothed background divided by its maximum. A positive camera offset flattens this profile. If a dark offset has been measured at the same exposure and binning, subtract it from the floating-point fluorescence image before calling the function.

To check whether the flat field helps in your images: cells sitting on a higher background should be brighter,
and `corrected` should make the cells more alike than `subtracted` does. This is a weak test when cells differ a
lot among themselves.

```python
from scipy.stats import spearmanr
labels = tifffile.imread('cell_labels.tif')  # integer cell IDs, zero for background
ids = np.unique(labels[labels > 0])
m_sub = ndimage.mean(subtracted, labels, ids)
m_cor = ndimage.mean(corrected, labels, ids)
s = ndimage.mean(surface, labels, ids)
spread = lambda v: np.subtract(*np.percentile(v, [75, 25])) / np.median(v)
print(spearmanr(m_sub, s)[0], spread(m_sub), spread(m_cor))   # rho > 0 and spread(m_cor) < spread(m_sub)
```

### 7. Time-lapses and streams

If cells barely move during a stream, the mask is made once and every frame is corrected:

```python
frames = ndtwo.nd2_to_array('Point0000_ChannelFITC_Seq0002.nd2')[2]       # {frame: image}
phase_mask = bkg.get_inverted_mask(phase_image)

subtracted_frames = {}
for t, frame in frames.items():
    out = bkg.back_sub(frame.astype(float), phase_mask)
    subtracted_frames[t] = out[1]
```

For long streams where the background changes only in level
(e.g. bleaching), not in shape, the surface can be estimated once on the mean image and shifted per frame:

```python
mean_image = np.mean([f.astype(float) for f in frames.values()], axis=0)
_, _, surface = bkg.back_sub(mean_image, phase_mask)
free = ~ndimage.binary_dilation(phase_mask, iterations=15) & (mean_image != 0)
ref = np.median(mean_image[free])
subtracted_frames = {t: f - (surface + np.median(f[free]) - ref) for t, f in frames.items()}
```

### 8. Several positions and channels in one ND2

```python
axis, _, images, channels, *_ = ndtwo.nd2_to_array('snapshots.nd2')       # axis 'mc'
for pos in images:                                                       # {position: {channel: image}}
    phase_mask = bkg.get_inverted_mask(images[pos]['Trans'])
    out = bkg.back_sub(images[pos]['mCherry'].astype(float), phase_mask)
```

Channel names (`'Trans'`, `'mCherry'`, …) are those of the acquisition; see `channels`.

## Function reference

`back_sub(signal_image, phase_mask, dilation=15, estimation_step=128, smoothing_sigma=60, show=False)` returns the flat-field-corrected image, subtraction-only image and smoothed background surface, in that order.

`get_inverted_mask(phase_image)` thresholds the reciprocal phase image with Otsu’s method. Use nonzero phase intensities.

`cell_free_bkg_estimation(masked_signal_image, step)` fills each tile with the median of its nonzero pixels, ignoring NaNs. Mark excluded pixels with zero when using this helper directly.

## Limitations

- Glow from a neighbouring cell that lands *on* a cell isn't background and isn't removed. Intensities of cells
  in tight groups include some of their neighbours' light.
- The surface follows only changes slower than about `smoothing_sigma`.
- `get_inverted_mask` assumes cells are darker than the background in phase contrast, and that the phase image
  is even enough for a single Otsu threshold. Otherwise, pass a boolean segmentation mask as the `phase_mask` argument.
- The flat-field correction assumes the background fluorescence scales with the excitation light (see
  [step 6](#6-flat-field-and-camera-offset)).

---

## Cite

Nonequilibrium polysome dynamics promote chromosome segregation and its coupling to cell growth in
*Escherichia coli*.

Alexandros Papagiannakis, Qiwei Yu, Sander K. Govers, Wei-Hsiang Lin, Ned S. Wingreen, Christine Jacobs-Wagner.

eLife 2025;14:RP104276. DOI: https://doi.org/10.7554/eLife.104276.3

## License

MIT (see `LICENSE`).
