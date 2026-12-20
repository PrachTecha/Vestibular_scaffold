"""Mask refinement with RNAscope probe signal, puncta quantification and cell-type calling.

Usage, after segment_neurons.py (or with the curated masks in results/<section>/):
    python scripts/quantify_rnascope.py [VG4|VG9|VG10]
Section paths, manual exclusions and corrections are in samples.py. The intensity thresholds
marked "VG4 scale" are multiplied by the section's 99th-percentile ratio to VG4 (PV or CR).

1. Mask refinement. A probe-density image (sum of the 8 RNAscope channels, each Gaussian-
   smoothed (sigma 2) and scaled to its 99.5th percentile, then smoothed again at sigma 8)
   is segmented together with CLAHE-equalised PV by Cellpose-SAM (diameter 110,
   cellprob -1, flow 0.6). Objects overlapping existing masks by < 25 % are added if
   area >= 3500 px, mean probe density >= 30 (0-255 scale) and mean PV >= 60.
   Masks in NOT_NEURONS (judged non-neuronal on inspection) are removed afterwards.
   Objects listed in MANUAL_EXCLUDE (myelinated nerve bundle autofluorescence at the
   top edge, checked by eye) are not added.
2. Puncta: each probe image is smoothed (sigma 1.5) and local maxima >= 15 with a
   minimum separation of 3 px are counted per mask. A cluster-corrected estimate
   (integrated signal above threshold / median integrated signal of an isolated punctum)
   is also reported.
3. Cell types: Fxyd7 and Slc2a4 positive at >= 10 puncta, Meis2 at >= 7 (chosen on inspection). Calb1 and calretinin (CR)
   are immunostainings (the CR image, from round R4, is first registered to PV by phase
   correlation). Calb1+: mean intensity above a two-class Otsu threshold on log1p(mean).
   CR+: soma-to-surround contrast (log2) >= 0.5 and mean intensity >= 25 (see code).
   Subtypes: the immunostainings take precedence (the staining is clean):
   Calb1+CR+ = CR and Calb1+CR- = Calb1 regardless of probe calls; CR outside Calb1+ is
   ignored. In Calb1- cells, Meis2+ together with Fxyd7 and/or Slc2a4 = Meis2. The raw combination is kept in `marker_profile`.
4. Outputs (results/<section>/): neuron_rnascope_quantification.csv (one row per neuron),
   neuron_masks_refined.tif, neuron_ROIs_refined.zip (Fiji) and quantification_summary.json.
"""
import json
from pathlib import Path
import numpy as np, pandas as pd, tifffile, roifile
from scipy import ndimage as ndi
from skimage import exposure, filters, measure
from skimage.feature import peak_local_max
import samples
from cellpose_seg import segment

cfg = samples.get()
OUT = cfg["out"]
(OUT / "intermediate").mkdir(exist_ok=True)
MARKER_PROBES = ["fxyd7", "Slc2a4", "Meis2"]
CHANNEL_PROBES = ["Kcnab1", "Kcnq3", "kcnc4", "kcnd3", "kcnh5"]
PROBES = MARKER_PROBES + CHANNEL_PROBES
EXTRA_PROBES = list(cfg["extra_probes"])  # quantified only
QUANT_PROBES = PROBES + EXTRA_PROBES
SPOT_THR, SPOT_SIGMA, SPOT_MINDIST, PUNCTA_CUTOFF = 15, 1.5, 3, 10
PROBE_CUTOFF = {"Meis2": 7}  # per-probe override of PUNCTA_CUTOFF (chosen on inspection)
# candidate labels in the Cellpose run below, rejected by eye: 2, 3 = myelinated nerve bundle
# autofluorescence at the top edge; 130, 143 = small dim objects among nerve fibres, no soma visible
MANUAL_EXCLUDE = cfg["manual_exclude"]

load = lambda k: samples.load(cfg, k)

masks = tifffile.imread(OUT / "neuron_masks.tif").astype(np.int32)
n_before = int(masks.max())
pv = load("PV")
img = {p: load(p) for p in QUANT_PROBES}
img["Calb1"], img["DAPI"] = load("Calb1"), load("DAPI")
PV_SCALE = samples.scale(cfg, "PV", pv)
# The CR image (imaging round R4) is not registered to the other channels: estimate the
# translation against PV by phase correlation and shift it; pixels shifted in from outside are NaN.
from skimage.registration import phase_cross_correlation

_cr = load("CR").astype(float)
CR_SCALE = samples.scale(cfg, "CR", _cr)
CR_SHIFT, _, _ = phase_cross_correlation(
    ndi.gaussian_filter(pv.astype(float), 2),
    ndi.gaussian_filter(_cr, 2),
    upsample_factor=4,
    normalization=None,
)
img["CR"] = ndi.shift(_cr, CR_SHIFT, order=1, cval=np.nan)
print(f"CR registered with shift (y, x) = {CR_SHIFT}")

# ---- 1. refinement with probe density -------------------------------------------------
comp = sum(
    ndi.gaussian_filter(img[p].astype(float), 2) / np.percentile(img[p], 99.5) for p in PROBES
)
dens = ndi.gaussian_filter(comp, 8)
dens = (np.clip(dens / np.percentile(dens, 99.5), 0, 1) * 255).astype(np.uint8)
pv_eq = (exposure.equalize_adapthist(pv, kernel_size=256, clip_limit=0.01) * 255).astype(np.uint8)
cand_path = (
    OUT / "intermediate/probe_density_candidates.tif"
)  # cached Cellpose result (labels referenced by MANUAL_EXCLUDE)
cand = (
    tifffile.imread(cand_path).astype(np.int32)
    if cand_path.exists()
    else segment(np.stack([pv_eq, dens]), channel_axis=0, cellprob_threshold=-1, flow_threshold=0.6)
)
if not cand_path.exists():  # keep the candidates so that later runs reuse the same labels
    tifffile.imwrite(cand_path, cand.astype(np.uint16), compression="zlib")
added = []
nid = n_before + 1
source = {}
for r in measure.regionprops(cand, intensity_image=np.stack([dens, pv], -1)):
    C = cand == r.label
    if (masks[C] > 0).mean() >= 0.25 or r.label in MANUAL_EXCLUDE:
        continue
    if r.area < 3500 or r.intensity_mean[0] < 30 or r.intensity_mean[1] < 60 * PV_SCALE:
        continue  # VG4 scale
    C &= masks == 0
    masks[C] = nid
    source[nid] = "probe-density"
    added.append(int(r.label))
    nid += 1
print(f"added {len(added)} neurons from probe density (candidate labels {added})")
# Masks judged non-neuronal on inspection as not neurons (IDs as in the refined masks;
# the remaining IDs are left unchanged, so the numbering has gaps).
NOT_NEURONS = cfg["not_neurons"]
masks[np.isin(masks, list(NOT_NEURONS))] = 0
print(f"removed {len(NOT_NEURONS)} non-neuronal masks: {sorted(NOT_NEURONS)}")
# Masks found on inspection to include fibres: keep only the soma, defined as the convex
# hull (dilated 10 px, within the original mask) of the largest DBSCAN cluster (eps 30 px) of
# probe puncta detected in the mask.
from sklearn.cluster import DBSCAN
from skimage.morphology import convex_hull_image, disk

TRIMMED = {}
for t in sorted(cfg.get("trim_to_puncta", ())):
    M = masks == t
    pts = np.array(
        [
            q
            for p in PROBES
            for q in peak_local_max(
                ndi.gaussian_filter(img[p].astype(float), 1.5), min_distance=3, threshold_abs=15
            )
            if M[q[0], q[1]]
        ]
    )
    lab = DBSCAN(eps=30, min_samples=4).fit_predict(pts)
    P = pts[lab == np.argmax(np.bincount(lab[lab >= 0]))]
    hull = np.zeros_like(M)
    hull[P[:, 0], P[:, 1]] = True
    R = ndi.binary_dilation(convex_hull_image(hull), disk(10)) & M
    masks[M & ~R] = 0
    TRIMMED[int(t)] = [int(M.sum()), int(R.sum())]
    print(f"trimmed mask {t} to its puncta cluster: {M.sum()} -> {R.sum()} px")

prev = pd.read_csv(OUT / "neuron_measurements.csv").set_index("neuron_id")["mask_source"].to_dict()
source.update(prev)

# ---- 2. puncta -------------------------------------------------------------------------
spots, single = {}, {}
for p in QUANT_PROBES:
    g = ndi.gaussian_filter(img[p].astype(float), SPOT_SIGMA)
    pk = peak_local_max(g, min_distance=SPOT_MINDIST, threshold_abs=SPOT_THR, exclude_border=False)
    spots[p] = pk
    # isolated puncta: connected components above threshold containing exactly one peak
    lab, _ = ndi.label(g >= SPOT_THR)
    npk = np.bincount(lab[pk[:, 0], pk[:, 1]], minlength=lab.max() + 1)
    integ = ndi.sum(g, lab, index=np.arange(lab.max() + 1))
    single[p] = float(np.median(integ[1:][npk[1:] == 1]))
    img[p + "_sm"] = g

rows = []
for r in measure.regionprops(masks):
    m = masks == r.label
    y0, x0, y1, x1 = r.bbox
    row = dict(
        neuron_id=r.label,
        mask_source=source.get(r.label, "?"),
        area_px=int(r.area),
        centroid_x=round(r.centroid[1], 1),
        centroid_y=round(r.centroid[0], 1),
        touches_border=bool(y0 == 0 or x0 == 0 or y1 == masks.shape[0] or x1 == masks.shape[1]),
    )
    for p in QUANT_PROBES:
        pk = spots[p]
        row[f"{p}_puncta"] = int(m[pk[:, 0], pk[:, 1]].sum())
        g = img[p + "_sm"][m]
        row[f"{p}_est_transcripts"] = round(float(g[g >= SPOT_THR].sum()) / single[p], 1)
    for k in ["Calb1", "CR", "PV_"]:
        src = pv if k == "PV_" else img[k]
        v = src[m].astype(float)
        row[f"{k.strip('_')}_mean_intensity"] = (
            round(float(np.nanmean(v)), 2) if np.isfinite(v).mean() >= 0.5 else np.nan
        )
    rows.append(row)
df = pd.DataFrame(rows)

# ---- 3. cell types -----------------------------------------------------------------------
thr = {}
# Calb1: clearly bimodal -> Otsu on log1p(mean intensity)
v = np.log1p(df["Calb1_mean_intensity"].dropna().values)
thr["Calb1"] = float(np.expm1(filters.threshold_otsu(v)))
df["Calb1_pos"] = df["Calb1_mean_intensity"] > thr["Calb1"]
# CR: the stain is uneven (bright stroma and satellite-glia rims) and per-cell means are not
# bimodal, so use soma contrast: log2((median of soma interior, mask eroded 8 px + 1) /
# (median of a 8-25 px ring outside the mask, excluding other neurons + 1)).
# Positive at contrast >= 0.5 and mean CR >= 25, chosen by inspecting all cells ranked by contrast.
from skimage.morphology import disk, dilation, erosion

CR_CONTRAST_MIN, CR_MEAN_MIN = 0.5, 25 * CR_SCALE  # mean: VG4 scale
contrast = {}
for r in measure.regionprops(masks):
    y0, x0, y1, x1 = r.bbox
    y0, x0 = max(y0 - 40, 0), max(x0 - 40, 0)
    y1, x1 = y1 + 40, x1 + 40
    sub = masks[y0:y1, x0:x1] == r.label
    inner = erosion(sub, disk(8))
    ring = dilation(sub, disk(25)) & ~dilation(sub, disk(8)) & (masks[y0:y1, x0:x1] == 0)
    s = img["CR"][y0:y1, x0:x1]
    contrast[r.label] = float(np.log2((np.nanmedian(s[inner]) + 1) / (np.nanmedian(s[ring]) + 1)))
df["CR_soma_contrast_log2"] = df["neuron_id"].map(contrast).round(3)
df["CR_pos"] = (df["CR_soma_contrast_log2"] >= CR_CONTRAST_MIN) & (
    df["CR_mean_intensity"] >= CR_MEAN_MIN
)
thr["CR"] = dict(soma_contrast_log2_min=CR_CONTRAST_MIN, mean_intensity_min=CR_MEAN_MIN)
for p in MARKER_PROBES:
    df[f"{p}_pos"] = df[f"{p}_puncta"] >= PROBE_CUTOFF.get(p, PUNCTA_CUTOFF)
# extra probes (VG9 Ptgfr): low expression, positive at >= 5 puncta (chosen on inspection);
# reported in the CSV only, not used for subtypes or the figure
EXTRA_CUTOFF = 5
for p in EXTRA_PROBES:
    df[f"{p}_pos"] = df[f"{p}_puncta"] >= EXTRA_CUTOFF
MARKERS = ["Calb1", "CR", "fxyd7", "Slc2a4", "Meis2"]
NICE = {"Calb1": "Calb1", "CR": "CR", "fxyd7": "Fxyd7", "Slc2a4": "Slc2a4", "Meis2": "Meis2"}
# raw combination of all positive calls
df["marker_profile"] = df.apply(
    lambda r: "+".join(NICE[m] for m in MARKERS if r[f"{m}_pos"]) or "marker-negative", axis=1
)
# Subtype rules:
#  - CR is expressed only within Calb1+ neurons: CR is counted only in Calb1+ cells.
#    Calb1+CR+ = "CR" subtype, Calb1+CR- = "Calb1" subtype; CR outside Calb1 is ignored.
#  - The immunostainings are clean and take precedence: Calb1+ cells are CR or Calb1 whatever
#    their probe calls.
#  - In Calb1- cells, Meis2 wins: Fxyd7+Meis2+, Slc2a4+Meis2+ and Fxyd7+Slc2a4+Meis2+ = "Meis2".
#  - Any other remaining combination (Fxyd7+Slc2a4) is unresolved.
df["CR_pos_in_Calb1"] = df["CR_pos"] & df["Calb1_pos"]


def subtype(r):
    if r["Calb1_pos"]:
        return "CR" if r["CR_pos"] else "Calb1"
    probes = [NICE[p] for p in ["fxyd7", "Slc2a4", "Meis2"] if r[f"{p}_pos"]]
    if "Meis2" in probes:
        return "Meis2"
    return "+".join(probes) or "marker-negative"


df["cell_type"] = df.apply(subtype, axis=1)
# Marker-negative cells and unresolved single-cell combinations are labelled "undefined"
# (their full marker combination stays in `marker_profile`).
SUBTYPES = ["CR", "Calb1", "Slc2a4", "Fxyd7", "Meis2"]
df.loc[~df["cell_type"].isin(SUBTYPES), "cell_type"] = "undefined"
df["cell_type_auto"] = df["cell_type"]
# Manual corrections after inspection of the images (override the automatic call).
# N20 "not CR" -> Calb1 (it remains Calb1+); N94 "not Calb1" -> undefined (no other marker).
MANUAL_SUBTYPE = cfg["manual_subtype"]
for nid, t in MANUAL_SUBTYPE.items():
    df.loc[df["neuron_id"] == nid, "cell_type"] = t
df["manual_correction"] = df["neuron_id"].isin(list(MANUAL_SUBTYPE))
# Final marker calls: automatic calls, replaced for manually corrected cells by the
# markers that define the assigned subtype (automatic calls stay in *_pos and CR_pos_in_Calb1).
SUB_MARKERS = {
    "CR": {"Calb1", "CR"},
    "Calb1": {"Calb1"},
    "Slc2a4": {"Slc2a4"},
    "Meis2": {"Meis2"},
    "Fxyd7": {"fxyd7"},
    "undefined": set(),
}
for m in MARKERS:
    auto = df["CR_pos_in_Calb1"] if m == "CR" else df[f"{m}_pos"]
    man = df["cell_type"].map(lambda t: m in SUB_MARKERS[t])
    if m not in ("Calb1", "CR"):  # probe calls are not shown for Calb1+ (immunostain-defined) cells
        auto = auto & ~df["Calb1_pos"]
    df[f"{m}_final"] = np.where(df["manual_correction"], man, auto)

# ---- 4. outputs ----------------------------------------------------------------------------
df.to_csv(OUT / "neuron_rnascope_quantification.csv", index=False)
tifffile.imwrite(OUT / "neuron_masks_refined.tif", masks.astype(np.uint16), compression="zlib")
rois = []
for r in measure.regionprops(masks):
    cont = max(measure.find_contours(np.pad(masks == r.label, 1), 0.5), key=len)[:, ::-1] - 1
    roi = roifile.ImagejRoi.frompoints(cont[::2])
    roi.name = f"N{r.label:03d}_{df.set_index('neuron_id').at[r.label, 'cell_type']}"
    rois.append(roi)
(OUT / "neuron_ROIs_refined.zip").unlink(missing_ok=True)
roifile.roiwrite(OUT / "neuron_ROIs_refined.zip", rois)

summary = dict(
    section=cfg["name"],
    intensity_scale=dict(PV=round(PV_SCALE, 3), CR=round(CR_SCALE, 3)),
    CR_shift_yx=[float(v) for v in CR_SHIFT],
    n_neurons=len(df),
    n_added_from_probes=len(added),
    removed_not_neurons=sorted(NOT_NEURONS),
    trimmed_masks_px=TRIMMED,
    single_punctum_integrated_signal=single,
    immunostain_thresholds_mean_intensity=thr,
    n_positive={m: int(df[f"{m}_pos"].sum()) for m in MARKERS},
    n_CR_pos_within_Calb1=int(df["CR_pos_in_Calb1"].sum()),
    marker_profile_counts=df["marker_profile"].value_counts().to_dict(),
    manual_subtype_corrections={int(k): v for k, v in MANUAL_SUBTYPE.items()},
    cell_type_counts=df["cell_type"].value_counts().to_dict(),
)
json.dump(summary, open(OUT / "quantification_summary.json", "w"), indent=1)
print(json.dumps(summary, indent=1))
