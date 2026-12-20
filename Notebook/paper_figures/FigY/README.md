# FigY · Lypd1 in serial ganglion sections

The reconstruction uses six consecutive 14 µm sections from one ganglion. Place `Lypd1Cy5_a1.czi` through `Lypd1Cy5_a6.czi` in the input directory in cutting order. The scripts assume 0.312 µm pixels, Lypd1 Cy5 in channel 0, DAPI in channel 1 and the superior end at the top.

## Run from FigY

Python dependencies include NumPy, pandas, SciPy, scikit-image, tifffile, pylibCZIrw, Cellpose 4 (cpsam), Matplotlib and Plotly. Use fresh output directories for each run.

```bash
python 01_register.py ../czi ../registration
python 02_segment_lypd1.py ../czi ../segmentation
python 03_model.py ../segmentation ../registration ../figures/FigY
```

1. Register each section to the preceding section using smoothed DAPI masks at sixfold downsampling. Rotation is searched over ±30° and translation is estimated by phase correlation. The stack and transforms are saved separately.
2. Segment the original Cy5 images with an 18 µm soma diameter and intensity normalization at the 1st and 99.5th percentiles. Save masks and object measurements.
3. Retain objects ≥60 µm² and apply a separate Otsu threshold to log10(mean intensity / background) in each section. Map centroids into the registered stack and interpolate signed distances between DAPI outlines to reconstruct the surface.

## Interpretation

`lypd1_serial_cells.csv` contains area-filtered objects and the `in_ganglion` flag. In `lypd1_serial_summary.csv`, superior and inferior counts include all positive objects on each side, including those outside the outline. The denominators use only the corresponding DAPI-defined areas in mm². Compare `lypd1_pos` with `in_ganglion` before interpreting densities. There is no neuronal counterstain or cross-section deduplication.

The interactive HTML uses physical proportions and loads Plotly from a CDN. The PNG and PDF views exaggerate depth threefold.
