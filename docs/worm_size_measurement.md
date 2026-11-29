# Worm body-size measurement from brightfield images

## Purpose

`worm_measure_cellpose.py` performs automated length and width measurements of *Caenorhabditis elegans* in brightfield images. The workflow uses:

1. Cellpose (`cyto2`) detection on the inverted image
2. Local mask growth, shrinkage, and screening on the inverted image
3. Boundary snapping on the original image
4. Ribbon reconstruction and skeleton/EDT-based measurements

The package contains the script and software environment used to generate the pixel-level measurements included in the TGF-beta thermotolerance manuscript.

## Software requirements

The script was developed and release-checked with:

- Python 3.9.23
- Cellpose 2.2.2
- NumPy 1.25.2
- SciPy 1.9.3
- scikit-image 0.21.0
- OpenCV 4.12.0

Create the supplied Conda environment with:

```bash
conda env create -f environments/worm_size_cellpose.yml
conda activate omniposeworms-pub
```

## Settings used for the manuscript

Body-size measurements were generated using the default image-processing settings in this release. Typical commands were of the following form:

```bash
python scripts/worm_size/worm_measure_cellpose.py \
  -g "/path/to/images/*.jpg" \
  --outdir ./output_directory \
  --csv ./output_directory/measurements.csv
```

Only the input images and output locations were specified. No non-default image-processing options were supplied. In particular, overlay images were generated from the original image and experimental tail extension remained disabled.

## Inputs

The script accepts:

- one or more image paths using `-i`;
- glob patterns using `-g`;
- a text file containing image paths using `--list`.

JPG, PNG, and other image formats supported by OpenCV can be used.

## Outputs

The script writes:

1. Overlay images showing the detected and refined measurements
2. A CSV containing one row per automatically measured object
3. Optional screening diagnostics when `--screen-diagnose on` is used

Overlay colors are:

- Green: locally grown mask
- Magenta: contour snapped on the original image
- Cyan: width-regularized ribbon
- Red: skeleton

## Manual review

Overlay images were inspected manually after automated processing. A measurement was retained when the displayed contour, centerline, and width ribbon adequately represented one complete visible worm. Clearly incomplete or inaccurate measurements were excluded.

The final manuscript source-data table contains only measurements retained after this review. The review was a visual quality assessment rather than an additional automated filtering step.

## Measurements used in the manuscript

The script reports several measurements in pixels, including:

- `length_core_px`
- `mid_width_px`
- `width_p95_px`
- `avg_width_px`
- `area_px`

The primary manuscript measurements were:

- length: `length_core_px`
- width: `mid_width_px`

They were converted to micrometers using the calibrated scale of 0.392 pixels/µm:

```text
length = length_core_px / 0.392
width  = mid_width_px / 0.392
```

## Relationship to the manuscript source-data table

The script generated the pixel-level measurements retained in
`data/phenotypes/l4_body_size.csv`. Manual-review decisions, strain and genotype
labels, experimental metadata, and the calibrated `length` and `width` columns
were added during downstream data preparation.

Repeated runs on the same image give similar but not identical dimensions. The
values in the source-data table and the saved overlays are the record of the
measurements used in the study.

The repository does not contain the original microscopy images or overlays; these
are archived in Zenodo (https://doi.org/10.5281/zenodo.24642466). The downstream statistical and
figure-generation analyses use the reviewed measurements in the analysis-ready
phenotype table.

## Standard CSV columns

- `folder`
- `image`
- `rank`
- `length_px`
- `length_core_px`
- `avg_width_px`
- `mid_width_px`
- `width_p95_px`
- `area_px`
- `bend_pose`
- `tail_faint`
- `diam_used`

`rank` is the order after internal sorting and filtering. `bend_pose` is used for adaptive contour refinement, and `tail_faint` is a quality-control flag.
