"""Neuron segmentation of a HiPlex RNAscope section of the vestibular ganglion.

Pipeline
1. PV image -> CLAHE contrast equalisation -> Cellpose-SAM (Cellpose >= 4.2, model cpsam_v2),
   diameter 110 px, cellprob_threshold -1, flow_threshold 0.6, min_size 1500 px.
2. Discard PV objects with mean raw PV intensity < 50 (dim objects outside the ganglion).
3. Calb1 image -> Cellpose-SAM, diameter 110 px, default thresholds.
4. Refinement: every Calb1 mask that overlaps a PV mask (IoU >= 0.2 or >= 30 % of the PV
   mask inside it) replaces that PV mask. Calb1 masks without a PV partner are added.
   Remaining PV masks lose any pixels claimed by a Calb1 mask; fragments < 3000 px dropped.
5. DAPI coverage is recorded per mask: fraction of each mask covered by DAPI signal (nucleus in plane).

Usage:  python scripts/segment_neurons.py [VG4|VG9|VG10]
(section paths and settings in samples.py; the PV mean filter is scaled by the section's PV
99th percentile relative to VG4). Outputs in results/<section>/.

Note: the manual curation in samples.py (removed masks, subtype corrections) refers to the mask
IDs of the curated segmentation in curated_segmentation/. A new segmentation run may number
the masks differently; hiplex_workflow.py therefore uses the curated masks unless --resegment
is given.
"""
import json
from pathlib import Path
import numpy as np, pandas as pd, tifffile, roifile
from skimage import exposure, filters, measure
import samples
from cellpose_seg import segment

cfg = samples.get()
OUT = cfg["out"]
load = lambda k: samples.load(cfg, k)

pv, calb, dapi = load("PV"), load("Calb1"), load("DAPI")
PV_MIN_MEAN = 50 * samples.scale(cfg, "PV", pv)
print(f"{cfg['name']}: PV mean filter {PV_MIN_MEAN:.1f}")

# 1-2 PV segmentation
pv_eq = (exposure.equalize_adapthist(pv, kernel_size=256, clip_limit=0.01) * 255).astype(np.uint8)
pvm = segment(pv_eq, cellprob_threshold=-1, flow_threshold=0.6)
n_pv_raw = len(np.unique(pvm)) - 1
for r in measure.regionprops(pvm, intensity_image=pv):
    if r.intensity_mean < PV_MIN_MEAN:
        pvm[pvm == r.label] = 0

# 3 Calb1 segmentation
cm = segment(calb)

# 4 merge
final = np.zeros_like(pvm)
source = {}
replaced = set()
nid = 1
for r in measure.regionprops(cm):
    C = cm == r.label
    matched = False
    for l, n in zip(*np.unique(pvm[C], return_counts=True)):
        if l == 0:
            continue
        P = pvm == l
        if n / np.logical_or(P, C).sum() >= 0.2 or n / P.sum() >= 0.3:
            replaced.add(l)
            matched = True
    final[C] = nid
    source[nid] = "Calb1-refined" if matched else "Calb1-only"
    nid += 1
calb_px = final > 0
for r in measure.regionprops(pvm):
    if r.label in replaced:
        continue
    P = (pvm == r.label) & ~calb_px
    if P.sum() < 3000:
        continue
    final[P] = nid
    source[nid] = "PV"
    nid += 1

# 5 measurements
dapi_pos = dapi > filters.threshold_otsu(dapi)
chan = {
    k: load(k) for k in cfg["files"] if k not in ("DAPI", "CR")
}  # CR is unregistered here; measured in quantify_rnascope.py
rows = []
H, W = final.shape
for r in measure.regionprops(final):
    y0, x0, y1, x1 = r.bbox
    m = final == r.label
    row = dict(
        neuron_id=r.label,
        mask_source=source[r.label],
        area_px=r.area,
        centroid_x=round(r.centroid[1], 1),
        centroid_y=round(r.centroid[0], 1),
        equiv_diameter_px=round(r.equivalent_diameter_area, 1),
        solidity=round(r.solidity, 3),
        touches_border=bool(y0 == 0 or x0 == 0 or y1 == H or x1 == W),
        dapi_fraction=round(dapi_pos[m].mean(), 3),
    )
    for k, im in chan.items():
        row[f"mean_{k}"] = round(float(im[m].mean()), 2)
    rows.append(row)
df = pd.DataFrame(rows)
df.to_csv(OUT / "neuron_measurements.csv", index=False)

tifffile.imwrite(OUT / "neuron_masks.tif", final.astype(np.uint16), compression="zlib")
rois = []
for r in measure.regionprops(final):
    cont = max(measure.find_contours(np.pad(final == r.label, 1), 0.5), key=len)[:, ::-1] - 1
    roi = roifile.ImagejRoi.frompoints(cont[::2])
    roi.name = f"N{r.label:03d}_{source[r.label]}"
    rois.append(roi)
(OUT / "neuron_ROIs.zip").unlink(missing_ok=True)
roifile.roiwrite(OUT / "neuron_ROIs.zip", rois)

summary = dict(
    section=cfg["name"],
    pv_min_mean=round(PV_MIN_MEAN, 2),
    n_pv_objects_raw=n_pv_raw,
    n_pv_after_intensity_filter=int(len(np.unique(pvm)) - 1),
    n_calb1_objects=int(cm.max() and len(np.unique(cm)) - 1),
    n_final=len(source),
    by_source=df.mask_source.value_counts().to_dict(),
    n_touching_border=int(df.touches_border.sum()),
)
json.dump(summary, open(OUT / "summary.json", "w"), indent=1)
print(json.dumps(summary, indent=1))
