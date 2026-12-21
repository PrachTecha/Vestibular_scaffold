"""Call Lypd1-positive objects and reconstruct the ganglion surface from DAPI."""
import sys, os, json, numpy as np, pandas as pd, tifffile
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42  # TrueType text: opens editable in Illustrator
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from skimage.filters import threshold_otsu
from skimage.measure import marching_cubes
from skimage.morphology import disk
import plotly.graph_objects as go

seg, reg, out = sys.argv[1:4]
os.makedirs(out, exist_ok=True)
PX, MIN_AREA = 0.312, 60.0
BW, GRID, HDR = 40.0, 4.0, [0.75, 0.50, 0.25]
T = json.load(open(f"{reg}/transforms.json"))
DS, RPX, ZUM = T["DS"], T["px_um"], T["z_um"]
FLIP = {"a": False}
T["transforms"] = {a: v for a, v in T["transforms"].items() if a in FLIP}

# ---- Lypd1+ calls
ob = pd.read_csv(f"{seg}/lypd1_objects.csv")
ob = ob[ob.section.str.match(r"Lypd1Cy5_a[1-6]$")].copy()
ob["ratio"] = np.log10(ob.mean_intensity / ob.bg)
ob = ob[ob.area_um2 >= MIN_AREA].copy()
thr = {s: threshold_otsu(g.ratio.values) for s, g in ob.groupby("section")}
ob["thr"] = ob.section.map(thr)
ob["Lypd1_pos"] = ob.ratio >= ob.thr


def rot_shift(im, ang, sh):  # identical to 01_register.py
    r = ndi.rotate(im, ang, axes=(-2, -1), reshape=False, order=1)
    return ndi.shift(r, (0,) * (im.ndim - 2) + tuple(sh), order=1)


def outline(D):
    g = ndi.gaussian_filter(D, 15 / RPX)
    m = ndi.binary_fill_holes(g > threshold_otsu(g[g > 0]))
    m = ndi.binary_opening(m, disk(int(round(11 / RPX))))
    lab, n = ndi.label(m)
    return lab == 1 + np.argmax(ndi.sum(m, lab, range(1, n + 1)))


cells, G = [], {}
for a, tr in T["transforms"].items():
    if a not in FLIP:
        continue
    st = tifffile.imread(f"{reg}/stack_{a}.tif").astype(np.float32)
    H, W = st.shape[-2:]
    G[a] = np.stack([outline(st[i, 0]) for i in range(len(st))])
    for z, t in enumerate(tr):
        s = t["section"]
        m = tifffile.imread(f"{seg}/lypd1_masks_{s}.tif")
        h, w = [int(np.ceil(n / DS)) for n in m.shape]
        # downsampled-image coordinates of each stack pixel: (padded, flipped) grid -> rotate/shift like the image
        yy, xx = np.mgrid[0:H, 0:W].astype(np.float32)
        y0, x0 = (H - h) // 2, (W - w) // 2
        sy, sx = yy - y0, xx - x0
        if FLIP[a]:
            sy, sx = h - 1 - sy, w - 1 - sx
        sy, sx = rot_shift(sy, t["angle"], t["shift"]), rot_shift(sx, t["angle"], t["shift"])
        valid = rot_shift(np.ones((H, W), np.float32), t["angle"], t["shift"]) > 0.99
        tree = cKDTree(np.c_[sy[valid], sx[valid]])
        oy, ox = np.nonzero(valid)
        c = ob[ob.section == s].copy()
        d_, i_ = tree.query(np.c_[(c.y + 0.5) / DS - 0.5, (c.x + 0.5) / DS - 0.5])
        c["Y"], c["X"], c["map_err_px"] = oy[i_], ox[i_], d_
        c["animal"], c["z"] = a, z
        c["in_ganglion"] = G[a][z][c.Y, c.X]
        cells.append(c)
cells = pd.concat(cells)
cells["x_um"], cells["y_um"], cells["z_um"] = cells.X * RPX, cells.Y * RPX, cells.z * ZUM
print("max mapping error (stack px):", cells.map_err_px.max().round(2))
cells.to_csv(f"{out}/lypd1_serial_cells.csv", index=False)
for a in G:
    tifffile.imwrite(
        f"{out}/ganglion_mask_{a}.tif",
        G[a].astype(np.uint8),
        compression="zlib",
        metadata={"axes": "ZYX", "px_um": RPX, "z_um": ZUM},
    )

# ---- per-animal summary: Lypd1+ cells and density in the upper (superior) and lower (inferior) half of the ganglion
rows = []
for a, g in G.items():
    ys = np.nonzero(g.any((0, 2)))[0]
    ymid = (ys.min() + ys.max()) / 2  # midpoint of the ganglion's superior-inferior extent
    for z in range(len(g)):
        c = cells[(cells.animal == a) & (cells.z == z) & cells.Lypd1_pos]
        Y = np.arange(g.shape[1])[:, None]
        sup_a = (g[z] & (Y < ymid)).sum() * RPX**2 / 1e6
        inf_a = (g[z] & (Y >= ymid)).sum() * RPX**2 / 1e6
        rows.append(
            dict(
                animal=a,
                section=c.section.iloc[0] if len(c) else "",
                z_um=z * ZUM,
                lypd1_pos=len(c),
                in_ganglion=int(c.in_ganglion.sum()),
                sup_cells=int((c.Y < ymid).sum()),
                inf_cells=int((c.Y >= ymid).sum()),
                sup_area_mm2=round(sup_a, 4),
                inf_area_mm2=round(inf_a, 4),
            )
        )
S = pd.DataFrame(rows)
S["sup_per_mm2"] = (S.sup_cells / S.sup_area_mm2).round(0)
S["inf_per_mm2"] = (S.inf_cells / S.inf_area_mm2).round(0)
S.to_csv(f"{out}/lypd1_serial_summary.csv", index=False)
print(S.to_string(index=False))

# ---- 3D model (interactive HTML + static views)
COLS = plt.cm.viridis
for a, g in G.items():
    n = len(g)
    f = 4  # interpolate 4 planes per section for a smooth surface; caps half a section beyond the ends
    sd = np.stack(
        [ndi.distance_transform_edt(m) - ndi.distance_transform_edt(~m) for m in g[:, ::2, ::2]]
    )
    sdz = np.concatenate(
        [np.full((1,) + sd.shape[1:], -20.0), sd, np.full((1,) + sd.shape[1:], -20.0)]
    )
    zi = np.linspace(0, n + 1, (n + 1) * f + 1)
    vol = ndi.map_coordinates(
        sdz, np.meshgrid(zi, np.arange(sd.shape[1]), np.arange(sd.shape[2]), indexing="ij"), order=1
    )
    v, fc, _, _ = marching_cubes(vol, 0, spacing=(ZUM / f, 2 * RPX, 2 * RPX))
    v[:, 0] -= ZUM  # z = 0 at the first section
    c = cells[(cells.animal == a) & cells.Lypd1_pos]
    fig = go.Figure(
        [
            go.Mesh3d(
                x=v[:, 2],
                y=v[:, 1],
                z=v[:, 0],
                i=fc[:, 0],
                j=fc[:, 1],
                k=fc[:, 2],
                color="lightgrey",
                opacity=0.18,
                name="ganglion (DAPI)",
                showlegend=True,
            )
        ]
    )
    for z in range(n):
        cz = c[c.z == z]
        fig.add_trace(
            go.Scatter3d(
                x=cz.x_um,
                y=cz.y_um,
                z=cz.z_um,
                mode="markers",
                name=f"{cz.section.iloc[0] if len(cz) else z}: {len(cz)} Lypd1+",
                marker=dict(
                    size=3.5, color=f"rgb{tuple(int(255*u) for u in COLS(z/max(n-1, 1))[:3])}"
                ),
            )
        )
    fig.update_layout(
        title=f"Animal {a}: Lypd1+ cells in {n} consecutive 14 µm sections (superior = top, y axis reversed)",
        scene=dict(
            xaxis_title="x (µm)",
            yaxis_title="superior → inferior (µm)",
            zaxis_title="section depth (µm)",
            aspectmode="data",
            yaxis=dict(autorange="reversed"),
        ),
    )
    fig.write_html(f"{out}/lypd1_3D_animal_{a}.html", include_plotlyjs="cdn")
    # static views; coordinates shifted so the ganglion starts at 0 µm in x and y (y measured downward from the
    # superior end, plotted upward-negative so superior is on top; tick labels show the positive distance)
    from matplotlib.ticker import MultipleLocator, FuncFormatter

    x0, y0 = v[:, 2].min(), v[:, 1].min()
    sx, sy, szd = v[:, 2] - x0, -(v[:, 1] - y0), v[:, 0]
    cx, cy = c.x_um - x0, -(c.y_um - y0)
    fig3 = plt.figure(figsize=(17, 6.2))
    views = [
        (90, -90, "top view (section plane)"),
        (8, -90, "side view (looking along the superior–inferior axis)"),
        (25, -55, "oblique view"),
    ]
    for j, (el, az, tt) in enumerate(views):
        ax = fig3.add_subplot(1, 3, j + 1, projection="3d")
        ax.plot_trisurf(sx, sy, fc, szd, color="0.7", alpha=0.08, lw=0, rasterized=True)
        ax.scatter(cx, cy, c.z_um, c=c.z, cmap="viridis", vmin=0, vmax=n - 1, s=6, depthshade=False)
        ax.view_init(el, az)
        ax.set_title(tt, fontsize=10, pad=2)
        ax.set_box_aspect((np.ptp(sx), np.ptp(sy), 3 * np.ptp(szd)))  # depth drawn 3x exaggerated
        ax.xaxis.set_major_locator(MultipleLocator(200))
        ax.yaxis.set_major_locator(MultipleLocator(200))
        ax.zaxis.set_major_locator(MultipleLocator(40))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda t, p: f"{abs(t):.0f}"))
        ax.tick_params(labelsize=7.5, pad=1)
        ax.set_xlabel("medial–lateral (µm)", fontsize=8.5, labelpad=4)
        ax.set_ylabel("from superior end (µm)", fontsize=8.5, labelpad=6)
        ax.set_zlabel("depth (µm)", fontsize=8.5, labelpad=2)
        if el == 90:
            ax.set_zticks([])
            ax.set_zlabel("")  # depth points at the viewer
        if az == -90 and el < 45:
            ax.set_yticks([])
            ax.set_ylabel("")  # superior-inferior axis points at the viewer
    fig3.suptitle(
        f"Animal {a}: ganglion surface (DAPI) and Lypd1+ cells, colour = section ({c.section.iloc[0]} → {c.section.iloc[-1]}); "
        "depth axis drawn 3× exaggerated",
        fontsize=10.5,
    )
    fig3.subplots_adjust(left=0.02, right=0.95, bottom=0.04, top=0.9, wspace=0.12)
    fig3.savefig(f"{out}/lypd1_3D_animal_{a}_views.png", dpi=150)
    fig3.savefig(f"{out}/lypd1_3D_animal_{a}_views.pdf", dpi=300)
    plt.close(fig3)
