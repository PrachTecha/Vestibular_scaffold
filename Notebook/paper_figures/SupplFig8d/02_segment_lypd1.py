"""Segment Lypd1-labelled somata in the original Cy5 images."""
import sys, os, numpy as np, pandas as pd, tifffile
from pylibCZIrw import czi as pyczi
from cellpose import models, core
from skimage.measure import regionprops_table

src, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
PX = 0.312
SECS = [f"Lypd1Cy5_a{i}" for i in range(1, 7)]
model = models.CellposeModel(gpu=core.use_gpu())
rows = []  # CPU if no GPU
for f in SECS:
    with pyczi.open_czi(f"{src}/{f}.czi") as c:
        L = c.read(plane={"C": 0})[..., 0].astype(np.float32)
    m = model.eval(L.copy(), diameter=18 / PX, normalize={"percentile": [1, 99.5]})[0].astype(
        np.uint16
    )
    tifffile.imwrite(f"{out}/lypd1_masks_{f}.tif", m, compression="zlib")
    p = pd.DataFrame(
        regionprops_table(
            m,
            L,
            properties=(
                "label",
                "area",
                "mean_intensity",
                "centroid",
                "solidity",
                "eccentricity",
                "axis_minor_length",
            ),
        )
    )
    p = p.rename(columns={"centroid-0": "y", "centroid-1": "x"})
    p["area_um2"] = p.area * PX**2
    p["minor_um"] = p.axis_minor_length * PX
    p["bg"] = float(np.median(L[(m == 0) & (L > 0)]))
    p["animal"] = f[-2]
    p["section"] = f
    rows.append(p)
    print(f, len(p), flush=True)
pd.concat(rows).to_csv(f"{out}/lypd1_objects.csv", index=False)
