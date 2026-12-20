"""Segment somata and measure marker signals in retained neurons."""
import sys, os, json
import pandas as pd, tifffile
from vgn.config import DATASETS
from vgn.segment import cellpose_masks, objects, non_neuronal
from vgn.measure import measure

which, work = sys.argv[1:3]
reuse = "--reuse-masks" in sys.argv
for d in DATASETS if which == "all" else [which]:
    cfg = DATASETS[d]
    wd = f"{work}/{d}"
    meta = json.load(open(f"{wd}/meta.json"))
    rows = []
    secs = [t for a in cfg["animals"].values() for t in a]
    for t in secs:
        img = tifffile.imread(f"{wd}/sec_{t}.tif")
        px = meta[t]["px_um"]
        nissl = img[cfg["nissl"]]
        fm = f"{wd}/masks_{t}.tif"
        if reuse and os.path.exists(fm):
            m = tifffile.imread(fm)
        else:
            m = cellpose_masks(nissl, px, cfg)
            tifffile.imwrite(fm, m, compression="zlib")
        pr = objects(m, px, nissl if cfg["non_neuronal_filter"] else None)
        if cfg["non_neuronal_filter"]:
            pr = non_neuronal(pr, m, nissl, px)
        pr = measure(pr, img, m, px, cfg)
        pr.insert(0, "section", t)
        pr["px_um"] = px
        rows.append(pr)
        print(d, t, f"{m.max()} Cellpose objects, {len(pr)} neurons", flush=True)
    keep = ["section", "label", "x", "y", "area_um2", "px_um"]
    df = pd.concat(rows, ignore_index=True)
    df = df[keep + [c for c in df if c not in keep + ["area", "axis_minor_length"]]]
    df.to_csv(f"{wd}/neurons.csv", index=False)
