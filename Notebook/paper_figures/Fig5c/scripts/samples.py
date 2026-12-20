"""Per-section configuration and image loading shared by all scripts.

Paths
-----
Raw images are read from DATA_DIR/<section folder>/ (default: <repo>/data, override with the
environment variable HIPLEX_DATA_DIR). All outputs are written below RESULTS_DIR (default:
<repo>/results, override with HIPLEX_RESULTS_DIR):
    RESULTS_DIR/<section>/      per-section registered images, masks and tables
    RESULTS_DIR/figures/        the figure and its source data
The curated segmentation used in the paper is in <repo>/curated_segmentation/<section>/.

Every per-section script takes the section as its first argument (default VG4), e.g.
    python scripts/quantify_rnascope.py VG9
Channel keys are the names used in the scripts and CSV columns (fxyd7, kcnc4, kcnd3 and kcnh5
are lower case for historical reasons; they are capitalised in the figure).
"""
import os
import sys
from pathlib import Path

import numpy as np
import tifffile

REPO = Path(__file__).resolve().parents[1]
DATA_DIR = Path(os.environ.get("HIPLEX_DATA_DIR", REPO / "data"))
RESULTS_DIR = Path(os.environ.get("HIPLEX_RESULTS_DIR", REPO / "results"))
CURATED_DIR = REPO / "curated_segmentation"
FIGURES_DIR = RESULTS_DIR / "figures"

CR4 = (
    "2023-02-17 C57 P30 HiPlex RNAscope T1 T12 5min antig retrieval and 5%FFPE reagent slide b "
    "R4 VG4_h0t0z0c1x0-2048y0-2048.tif"
)

SAMPLES = {
    "VG4": dict(
        raw="VG 4 slide b",
        files={
            "PV": "PV.tif",
            "DAPI": "dapi.tif",
            "Calb1": "Calb1.tif",
            "CR": CR4,
            "fxyd7": "fxyd7.tif",
            "Slc2a4": "Slc2a4.tif",
            "Meis2": "Meis2.tif",
            "Kcnab1": "Kcnab1.tif",
            "Kcnq3": "Kcnq3.tif",
            "kcnc4": "kcnc4.tif",
            "kcnd3": "kcnd3.tif",
            "kcnh5": "kcnh5.tif",
        },
        extra_probes={},
        # probe-density candidate labels rejected on inspection (nerve-bundle autofluorescence, no soma)
        manual_exclude={2, 3, 130, 143},
        # refined-mask IDs judged non-neuronal on inspection
        not_neurons={23, 24, 28, 29, 30, 86, 96, 99, 101, 102},
        # subtype corrections after inspection of the images. N20: not CR -> Calb1 (Calb1+);
        # N94: not Calb1 -> undefined (no other marker)
        manual_subtype={
            58: "Meis2",
            74: "Meis2",
            103: "Meis2",
            104: "Meis2",
            4: "CR",
            6: "CR",
            11: "CR",
            20: "Calb1",
            22: "Calb1",
            94: "undefined",
            40: "Slc2a4",
        },
    ),
    "VG9": dict(
        raw="VG 9 slide b",
        files={
            "PV": "PV.tif",
            "DAPI": "Dapi R1.tif",
            "Calb1": "Calb1.tif",
            "CR": "CR.tif",
            "fxyd7": "Fxyd7.tif",
            "Slc2a4": "Slc2a4.tif",
            "Meis2": "Meis2.tif",
            "Kcnab1": "Kcnab1.tif",
            "Kcnq3": "Kcnq3.tif",
            "kcnc4": "Kcnc4.tif",
            "kcnd3": "Kcnd3.tif",
            "kcnh5": "Kcnh5.tif",
        },
        extra_probes={"Ptgfr": "Ptgfr.tif"},  # quantified only; not used for subtypes or the figure
        manual_exclude=set(),
        not_neurons={19, 90, 113, 114, 115, 116},
        manual_subtype={
            1: "CR",
            5: "CR",
            6: "CR",
            11: "Calb1",
            22: "Meis2",
            33: "Meis2",
            35: "Meis2",
            37: "Meis2",
            50: "Meis2",
            58: "Meis2",
            75: "Meis2",
            81: "Meis2",
            64: "Slc2a4",
        },
    ),
    "VG10": dict(
        raw="Slide b VG 10",
        files={
            "PV": "PV.tif",
            "DAPI": "dapi R1.tif",
            "Calb1": "Calb1.tif",
            "CR": "CR.tif",
            "fxyd7": "Fxyd7.tif",
            "Slc2a4": "Slc2a4.tif",
            "Meis2": "Meis2.tif",
            "Kcnab1": "Kcnab1.tif",
            "Kcnq3": "kcnq3.tif",
            "kcnc4": "Kcnc4.tif",
            "kcnd3": "kcnd3.tif",
            "kcnh5": "Kcnh5.tif",
        },
        extra_probes={"Ptgfr": "Ptgfr.tif"},
        # RGB exports with pseudocolour LUTs in different channels (PV blue, Calb1 green, ...):
        # take the brightest channel per pixel
        rgb="max",
        # Probe rounds are out of register with PV by ~70-140 px (HiPlex rounds of three probes).
        # One translation per round, estimated on the round's summed probe images and applied by
        # load(). CR and Calb1 are already in register with PV in this section.
        probe_rounds=[
            ["fxyd7", "Kcnab1", "kcnh5"],
            ["Slc2a4", "Kcnq3", "kcnd3"],
            ["Meis2", "kcnc4", "Ptgfr"],
        ],
        manual_exclude=set(),
        not_neurons={22, 29, 41},
        manual_subtype={
            16: "CR",
            9: "CR",
            118: "undefined",
            111: "undefined",
            4: "undefined",
            11: "Calb1",
            127: "Fxyd7",
            **{i: "Meis2" for i in (60, 57, 63, 65, 70, 71, 74, 77, 87, 98, 99, 128, 92)},
        },
        # masks that include fibres: trimmed to the convex hull of their main puncta cluster
        trim_to_puncta={105},
    ),
}
SECTIONS = list(SAMPLES)

# Intensity-based thresholds (PV mean filters, CR mean) were set on VG4. For other sections
# they are scaled by the ratio of the section's 99th-percentile intensity to VG4's.
REF_P99 = {"PV": 178.0, "CR": 158.0}


def get(argv=None):
    """Configuration of the section named in argv[1] (default VG4), with absolute paths."""
    argv = argv or sys.argv
    name = argv[1] if len(argv) > 1 else "VG4"
    if name not in SAMPLES:
        sys.exit(f"unknown section {name!r}; choose from {SECTIONS}")
    cfg = dict(SAMPLES[name])
    cfg["name"] = name
    cfg["raw"] = DATA_DIR / cfg["raw"]
    cfg["out"] = RESULTS_DIR / name
    cfg["curated"] = CURATED_DIR / name
    cfg["out"].mkdir(parents=True, exist_ok=True)
    return cfg


def _raw(cfg, key):
    f = cfg["files"].get(key) or cfg["extra_probes"][key]
    path = cfg["raw"] / f
    if not path.exists():
        sys.exit(f"missing raw image {path} (see data/README.md)")
    a = tifffile.imread(path)
    if (
        a.ndim == 3
    ):  # RGB exports: signal in the first channel, or in any channel for pseudocolour LUTs
        return a.max(-1) if cfg.get("rgb") == "max" else a[..., 0]
    return a


def probe_shifts(cfg):
    """(dy, dx) per probe key that registers it to PV, for sections with `probe_rounds`.
    Estimated once per round by phase correlation of the summed, smoothed probe images
    against PV, and cached in <out>/probe_round_shifts.json."""
    import json
    from scipy import ndimage as ndi
    from skimage.registration import phase_cross_correlation

    if not cfg.get("probe_rounds"):
        return {}
    cache = Path(cfg["out"]) / "probe_round_shifts.json"
    if cache.exists():
        return {k: tuple(v) for k, v in json.load(open(cache)).items()}
    g = lambda a: ndi.gaussian_filter(a.astype(np.float32), 2)
    pv = g(_raw(cfg, "PV"))
    out = {}
    for rnd in cfg["probe_rounds"]:
        sm = sum(g(_raw(cfg, k)) / max(np.percentile(_raw(cfg, k), 99.9), 1) for k in rnd)
        sh, _, _ = phase_cross_correlation(pv, sm, upsample_factor=4, normalization=None)
        for k in rnd:
            out[k] = (float(sh[0]), float(sh[1]))
    Path(cfg["out"]).mkdir(parents=True, exist_ok=True)
    json.dump(out, open(cache, "w"), indent=1)
    return out


def load(cfg, key):
    """Raw image of one channel, registered to PV if its probe round needs it."""
    a = _raw(cfg, key)
    sh = probe_shifts(cfg).get(key)
    if sh is not None:  # pixels shifted in from outside the image are 0
        from scipy import ndimage as ndi

        a = ndi.shift(a, sh, order=1, cval=0, prefilter=False).astype(a.dtype)
    return a


def scale(cfg, key, img=None):
    img = _raw(cfg, key) if img is None else img
    return float(np.percentile(img, 99)) / REF_P99[key]
