# Fig. 5c · Ion channel expression by VGN subtype

Meghna's HiPlex RNAscope workflow combines mouse vestibular ganglion sections VG4, VG9 and VG10. The heatmap shows Kcnh5, Kcnq3, Kcnd3, Kcnc4 and Kcnab1 across five marker-defined groups.

Run commands from this directory. The six Python scripts are in [scripts/](scripts/). The images, curated segmentations and quantification tables are external inputs.

## Plot from existing tables

Place one `neuron_rnascope_quantification.csv` file in each of `results/VG4/`, `results/VG9/` and `results/VG10/`. The plotting step uses NumPy, pandas, Matplotlib and tifffile.

```bash
python scripts/plot_ion_channels_by_subtype.py
```

The plot includes CR, Calb1, Slc2a4, Meis2 and Fxyd7 cells. For each channel, the script divides each count by the maximum among included neurons in the same section. It then averages individual neurons within each group across sections. Sections with more neurons in a group contribute more to its mean. Check that the maxima are positive before interpreting the heatmap.

The output directory `results/figures/ion_channels_by_subtype/` contains PNG and PDF figures, per-neuron values and a CSV of pooled and section-specific means with cell counts.

## Run from images

The image workflow also uses SciPy, scikit-image, scikit-learn and roifile. Fresh segmentation uses Cellpose with the `cpsam_v2` model (the supplied [wrapper](scripts/cellpose_seg.py) specifies Cellpose ≥4.2).

1. Put the TIFF exports in `data/VG 4 slide b/`, `data/VG 9 slide b/` and `data/Slide b VG 10/`. See [samples.py](scripts/samples.py) for exact filenames and manual corrections.
2. For each section, supply `neuron_masks.tif`, `neuron_measurements.csv` and `probe_density_candidates.tif` in `curated_segmentation/<section>/`. The paper's corrections refer to these label IDs.
3. Use a fresh results directory. Reruns can replace outputs, including ROI archives and cached labels. To change the input or output location, set `HIPLEX_DATA_DIR` or `HIPLEX_RESULTS_DIR` to an absolute path.

```bash
python scripts/hiplex_workflow.py
```

The workflow registers images to PV, imports the curated masks, quantifies puncta, assigns subtypes and plots the pooled results. The optional `--resegment` flag generates new labels. Verify every ID-based correction against those labels before interpreting the results.
