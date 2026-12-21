# Suppl. Fig. 8d — 3D reconstruction of Lypd1+ somata

**Input**
- Six consecutive 14 µm sections from one ganglion, `../czi/Lypd1Cy5_a1.czi` through `Lypd1Cy5_a6.czi`.
- Lypd1 Cy5 (channel 0) and DAPI (channel 1), 0.312 µm/pixel, superior side up.

**Run** from `SupplFig8d/`

```bash
python 01_register.py ../czi ../registration
python 02_segment_lypd1.py ../czi ../segmentation
python 03_model.py ../segmentation ../registration ../figures/Suppl. Fig. 8d
```

**Output**
- Interactive 3D model (HTML) and static views with 3× depth scaling (PNG, PDF).
- Object coordinates and section summaries (CSV). Density is the count of all Lypd1+ objects on each side (including those outside the outline) divided by the DAPI-defined area on that side.
