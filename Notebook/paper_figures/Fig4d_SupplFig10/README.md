# Fig. 4d and Suppl. Fig. 10 — Spatial distribution of VGN subtypes

**Input**
- ZEN TIFF or CZI images in `../raw/`. See [config.py](vgn/config.py) for staining panels and marker thresholds.
- Reviewed calls use section and mask IDs from external CSVs in `manual_review/<dataset>/`. Without these tables, [calls.py](vgn/calls.py) uses automated calls.

**Run** from `Fig4d_SupplFig10/`

```bash
python 01_load_images.py all ../raw ../work
python 02_segment_and_measure.py all ../work
python 03_call_cells.py all ../work
python 04_spatial_maps.py ../work ../figures/Fig. 4d and Suppl. Fig. 10
```

**Output** — 16 pooled maps with superior–inferior enrichment, shown with white dots or animal-specific symbols (PNG, PDF).
