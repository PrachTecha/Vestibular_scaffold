# Fig. 5c — HiPlex ion channel expression by VGN subtype

Puncta counts are normalized to each channel’s maximum among plotted neurons within each section, then averaged by subtype across pooled neurons.

**Input**
- For the heatmap, place `neuron_rnascope_quantification.csv` in `results/<section>/` for VG4, VG9 and VG10.
- For image analysis, supply TIFFs in `data/` and matching masks, measurements and candidate labels in `curated_segmentation/<section>/`. See [samples.py](scripts/samples.py) for filenames and ID-based corrections.

**Run** from `Fig5c/`

```bash
# Plot from tables
python scripts/plot_ion_channels_by_subtype.py

# Alternatively, run from images and curated segmentation
python scripts/hiplex_workflow.py
```

**Output** — Heatmap (PNG, PDF) and per-neuron and subtype tables (CSV) in `results/figures/ion_channels_by_subtype/`.
