"""Apply marker rules and available review lists, then orient each section."""
import sys, os, pickle
import pandas as pd, tifffile
from vgn.config import DATASETS
from vgn.calls import call
from vgn.maps import orient

which, work = sys.argv[1:3]
od = f"{work}/calls"
os.makedirs(od, exist_ok=True)
for d in DATASETS if which == "all" else [which]:
    cfg = DATASETS[d]
    wd = f"{work}/{d}"
    df = pd.read_csv(f"{wd}/neurons.csv", dtype={"section": str})
    print("==", d, len(df), "neurons")
    df = call(d, df)
    sec = orient(df, cfg, lambda t: tifffile.imread(f"{wd}/masks_{t}.tif"))
    cells = pd.concat(
        [S["sub"].assign(animal=S["animal"]) for S in sec.values()], ignore_index=True
    )
    cells.to_csv(f"{od}/{d}_cells.csv", index=False)
    pickle.dump(sec, open(f"{od}/{d}_sections.pkl", "wb"))
