"""Ion channel expression by VGN subtype (HiPlex RNAscope, VG4 + VG9 + VG10).

Usage, after quantify_rnascope.py has been run for each section:

    python scripts/plot_ion_channels_by_subtype.py

Input: one table per section, results/<section>/neuron_rnascope_quantification.csv
(one row per neuron: puncta counts per probe and cell_type).

Steps
1. Keep the plotted neurons: those with a defined subtype (CR, Calb1, Slc2a4, Meis2, Fxyd7);
   undefined / marker-negative neurons are excluded.
2. Normalise: for each section and ion channel, divide each neuron's puncta count by the highest
   count for that channel among the plotted neurons of that section (0-1).
3. Average the normalised values over the neurons of each subtype, all sections pooled.
4. Plot the subtype x channel matrix as a heatmap and write the values (pooled and per section) to CSV.

Outputs in results/figures/ion_channels_by_subtype/:
    ion_channels_by_subtype.png / .pdf           the figure
    ion_channels_by_subtype_values.csv           mean normalised puncta per subtype (pooled + per section), with n
    ion_channels_by_subtype_cells.csv            the per-neuron normalised values used
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
import samples  # noqa: E402

SECTIONS = {
    s: samples.RESULTS_DIR / s / "neuron_rnascope_quantification.csv"
    for s in ["VG4", "VG9", "VG10"]
}
# column in the table -> name in the figure, in figure order
CHANNELS = {
    "kcnh5_puncta": "Kcnh5",
    "Kcnq3_puncta": "Kcnq3",
    "kcnd3_puncta": "Kcnd3",
    "kcnc4_puncta": "Kcnc4",
    "Kcnab1_puncta": "Kcnab1",
}
# subtype in the table -> (marker label, subtype label) shown in the figure, in figure order
SUBTYPES = {
    "CR": ("Calb1+\nCR+", "VGN-Calb2"),
    "Calb1": ("Calb1+\nCR−", "VGN-Calb1"),
    "Slc2a4": ("Slc2a4+", "VGN-Slc2a4\nVGN-Lmo3\nVGN-Nxph4"),
    "Meis2": ("Meis2+", "VGN-Meis2\nVGN-Gstm2"),
    "Fxyd7": ("Fxyd7+", "VGN-Fxyd7"),
}
OUT = samples.FIGURES_DIR / "ion_channels_by_subtype"
OUT.mkdir(parents=True, exist_ok=True)

# 1. plotted neurons from all sections
cells = []
for sec, path in SECTIONS.items():
    t = pd.read_csv(path)
    t = t[t["cell_type"].isin(SUBTYPES)].copy()
    t.insert(0, "section", sec)
    t.insert(1, "cell_id", sec + "_N" + t["neuron_id"].astype(str))
    cells.append(t)
d = pd.concat(cells, ignore_index=True)

# 2. normalise to the channel maximum within each section
norm = pd.DataFrame(
    {name: d[col] / d.groupby("section")[col].transform("max") for col, name in CHANNELS.items()}
)
cells_out = pd.concat(
    [
        d[["section", "cell_id", "neuron_id", "cell_type"]],
        d[list(CHANNELS)].rename(columns=lambda c: CHANNELS[c] + "_puncta"),
        norm.add_suffix("_norm"),
    ],
    axis=1,
)
cells_out.to_csv(OUT / "ion_channels_by_subtype_cells.csv", index=False)

# 3. mean per subtype, pooled and per section
rows = []
for st in SUBTYPES:
    for sec in ["pooled"] + list(SECTIONS):
        m = (d["cell_type"] == st) & ((d["section"] == sec) if sec != "pooled" else True)
        rows.append(
            {
                "subtype": st,
                "section": sec,
                "n_neurons": int(m.sum()),
                **norm[m].mean().round(3).to_dict(),
            }
        )
values = pd.DataFrame(rows)
values.to_csv(OUT / "ion_channels_by_subtype_values.csv", index=False)
H = (
    values[values["section"] == "pooled"]
    .set_index("subtype")
    .loc[list(SUBTYPES), list(CHANNELS.values())]
)
print(H.round(2).to_string())

# 4. figure: marker and subtype label columns, then the heatmap
nrow, ncol = H.shape
fig = plt.figure(figsize=(9, 4.2))
gs = fig.add_gridspec(1, 4, width_ratios=[1.1, 1.6, ncol * 1.15, 0.25], wspace=0.04)
ax_m, ax_s, ax_h, ax_c = (fig.add_subplot(gs[i]) for i in range(4))
for ax, j, title in [(ax_m, 0, "Marker"), (ax_s, 1, "Subtype")]:
    ax.set_xlim(0, 1)
    ax.set_ylim(nrow - 0.5, -0.5)
    ax.axis("off")
    ax.set_title(title, fontsize=11)
    for i, st in enumerate(SUBTYPES):
        ax.add_patch(plt.Rectangle((0.03, i - 0.46), 0.94, 0.92, color="#d9d9d9"))
        ax.text(0.5, i, SUBTYPES[st][j], ha="center", va="center", fontsize=9)
im = ax_h.imshow(
    H.values, cmap="viridis", vmin=0, vmax=np.ceil(H.values.max() * 10) / 10, aspect="auto"
)
for i in range(nrow):
    for j in range(ncol):
        v = H.values[i, j]
        ax_h.text(
            j,
            i,
            f"{v:.2f}",
            ha="center",
            va="center",
            fontsize=10,
            color="black" if v > 0.6 * im.norm.vmax else "white",
        )
ax_h.set_xticks(range(ncol))
ax_h.set_xticklabels(H.columns, style="italic", fontsize=11)
ax_h.xaxis.tick_top()
ax_h.set_yticks([])
ax_h.set_xticks(np.arange(-0.5, ncol), minor=True)
ax_h.set_yticks(np.arange(-0.5, nrow), minor=True)
ax_h.grid(which="minor", color="white", linewidth=3)
ax_h.tick_params(which="minor", length=0)
fig.colorbar(im, cax=ax_c, label="Normalised puncta")
fig.suptitle("Ion channel expression by VGN subtype", fontsize=13, y=1.02)
for ext in ["png", "pdf"]:
    fig.savefig(OUT / f"ion_channels_by_subtype.{ext}", dpi=300, bbox_inches="tight")
print(
    "n neurons per subtype:",
    values[values.section == "pooled"].set_index("subtype")["n_neurons"].to_dict(),
)
print("written to", OUT)
