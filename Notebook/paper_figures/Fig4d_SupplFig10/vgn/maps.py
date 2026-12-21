"""Section geometry (orientation, normalised frame), lobe counts, pooled density maps and the enrichment bar.

Per section (geometry()):
  ganglion outline  closing of all neuron masks with a 20 um disk, holes filled, pieces < 2 % of the area dropped
  long axis         first principal component of the neuron centroids (um)
  waist             minimum of the smoothed neuron density along the long axis within its middle 50 %
                    (histogram of 60 bins between the 1st and 99th percentile, Gaussian sigma 2 bins)
  superior lobe     in each animal's reference section, the side of the waist holding more neurons; the other
                    sections of the same animal take the orientation of the reference section (sections were cut
                    and imaged the same way); a manual setting (config override) is used where given
  normalised frame  SI (vn) = (v - 1st pct) / (99th - 1st pct of v); ML (hn) = (h - median h) / (99th - 1st pct of h),
                    over all neurons of the section; 0 = inferior, 1 = superior
Pooled maps (draw()): all sections of an image set together in the normalised frame.
  outline           sections' outlines rasterised on the frame grid, summed, Gaussian-smoothed (SMOOTH grid points),
                    contour at 0.5 sections
  colour            2-D Gaussian KDE (bandwidth BW_NORM) of the subtype cells, as % of pooled subtype cells per 1 % of
                    frame area, clipped to the outline (not normalised to neurons)
  enrichment bar    density_strip(): local fraction of neurons that are subtype-positive along SI, as fold over the
                    pooled fraction (1-D Gaussian KDEs, bandwidth BW_NORM, of subtype cells and of all neurons)
"""
import os
import numpy as np, pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.path import Path
from scipy import ndimage as ndi
from scipy.stats import binomtest
from skimage.measure import find_contours
from .config import BW_NORM, SMOOTH, FRAME_X as XL, FRAME_Y as YL, GRID_NX, GRID_NY, STYLE
from .segment import ganglion_body

matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42  # editable text in PDFs


def kde(pts, gx, gy, bw):
    z = np.zeros(gx.shape)
    for x, y in pts:
        z += np.exp(-((gx - x) ** 2 + (gy - y) ** 2) / (2 * bw**2))
    return z / max(len(pts), 1) / (2 * np.pi * bw**2)


def geometry(sub, m, override):
    px = sub.px_um.iloc[0]
    gm = ganglion_body(np.isin(m, sub.label.values), px)
    P = np.c_[sub.x * px, sub.y * px]
    mu = P.mean(0)
    w, V = np.linalg.eigh(np.cov((P - mu).T))
    al = V[:, np.argmax(w)]
    if al[1] > 0:
        al = -al
    ash = np.array([-al[1], al[0]])
    ash = ash if ash[0] >= 0 else -ash
    v = (P - mu) @ al
    h = (P - mu) @ ash
    lo, hi = np.percentile(v, [1, 99])
    bins = np.linspace(lo, hi, 61)
    dens = ndi.gaussian_filter1d(np.histogram(v, bins)[0].astype(float), 2)
    mid = (bins[:-1] + bins[1:]) / 2
    inner = (mid > lo + 0.25 * (hi - lo)) & (mid < hi - 0.25 * (hi - lo))
    waist = mid[inner][np.argmin(dens[inner])]
    sgn = 1 if (v > waist).sum() >= (v <= waist).sum() else -1
    if override:
        sgn = 1 if override == "top" else -1
    sub = sub.copy()
    sub["h"], sub["v"] = h * sgn, v * sgn
    sub["superior"] = sub.v > waist * sgn
    outl = []
    for c in find_contours(np.pad(gm, 1).astype(float), 0.5):
        Q = np.c_[(c[:, 1] - 1) * px, (c[:, 0] - 1) * px] - mu
        outl.append(np.c_[(Q @ ash) * sgn, (Q @ al) * sgn])
    lo2, hi2 = np.percentile(sub.v, [1, 99])
    hl, hh = np.percentile(sub.h, [1, 99])
    hm = sub.h.median()
    sub["vn"] = (sub.v - lo2) / (hi2 - lo2)
    sub["hn"] = (sub.h - hm) / (hh - hl)
    return dict(
        sub=sub,
        sgn=sgn,
        outl_n=[np.c_[(o[:, 0] - hm) / (hh - hl), (o[:, 1] - lo2) / (hi2 - lo2)] for o in outl],
    )


def orient(df, cfg, masks):
    """Geometry of every section of an image set; masks = function section -> mask array. Returns dict section -> info."""
    sec = {}
    for a, secs in cfg["animals"].items():
        ref = cfg["ref"].get(a, secs[0])
        tmp = {}
        for t in [ref] + [s for s in secs if s != ref]:
            ov = cfg["override"].get(t) or (
                None if t == ref else ("top" if tmp[ref]["sgn"] == 1 else "bottom")
            )
            S = geometry(df[df.section == t], masks(t), ov)
            how = (
                "manual"
                if t in cfg["override"]
                else "reference section (more neurons)"
                if t == ref
                else f"as reference section {ref}"
            )
            S.update(
                animal=cfg["label"].format(a=a),
                section=t,
                orientation=how,
                superior_in_image="top" if S["sgn"] == 1 else "bottom (rotated 180°)",
            )
            tmp[t] = S
        for t in secs:
            sec[t] = tmp[t]
    return sec


def lobe_table(sec, col):
    rows = []
    for t, S in sec.items():
        s = S["sub"]
        rows.append(
            dict(
                animal=S["animal"],
                section=t,
                superior_lobe_in_image=S["superior_in_image"],
                orientation=S["orientation"],
                neurons_superior=int(s.superior.sum()),
                neurons_inferior=int((~s.superior).sum()),
                pos_superior=int((s[col] & s.superior).sum()),
                pos_inferior=int((s[col] & ~s.superior).sum()),
            )
        )
    L = pd.DataFrame(rows)
    T = L[["neurons_superior", "neurons_inferior", "pos_superior", "pos_inferior"]].sum()
    L = pd.concat(
        [L, pd.DataFrame([dict(animal="pooled", section="all", **T.to_dict())])], ignore_index=True
    )
    L["pct_superior"] = (100 * L.pos_superior / L.neurons_superior).round(1)
    L["pct_inferior"] = (100 * L.pos_inferior / L.neurons_inferior).round(1)
    p = binomtest(
        int(T.pos_inferior),
        int(T.pos_superior + T.pos_inferior),
        T.neurons_inferior / (T.neurons_superior + T.neurons_inferior),
    ).pvalue
    return L, p


def pooled(sec, col):
    """Subtype points, all-neuron points, animal of each subtype point and section-coverage map in the normalised frame."""
    nx, ny = np.meshgrid(np.linspace(XL[0], XL[1], GRID_NX), np.linspace(YL[0], YL[1], GRID_NY))
    XY = np.c_[nx.ravel(), ny.ravel()]
    cov = np.zeros(nx.shape)
    allp, alln, ani = [], [], []
    for S in sec.values():
        sub = S["sub"]
        q = sub.loc[sub[col], ["hn", "vn"]].values
        allp.append(q)
        alln.append(sub[["hn", "vn"]].values)
        ani += [S["animal"]] * len(q)
        inside = np.zeros(len(XY), bool)
        for o in S["outl_n"]:
            inside |= Path(o).contains_points(XY)
        cov += inside.reshape(nx.shape)
    return nx, ny, np.vstack(allp), np.vstack(alln), np.array(ani), cov


def enrichment(pts, P_all, cov, ny):
    """Enrichment bar along the superior-inferior axis. Returns the table (rows inside the ganglion only) and the full
    fold profile with its mask."""
    yy = ny[:, 0]
    k1 = lambda v: np.exp(-((yy[:, None] - v[None, :]) ** 2) / (2 * BW_NORM**2)).sum(1) / (
        np.sqrt(2 * np.pi) * BW_NORM
    )
    ds, da = k1(pts[:, 1]), k1(P_all[:, 1])
    mean_frac = len(pts) / len(P_all)
    local = ds / np.maximum(da, 1e-12)
    fold = local / mean_frac
    rows_in = (ndi.gaussian_filter(cov, SMOOTH) >= 0.5).any(1) & (
        da >= 0.15 * da.max()
    )  # inside VG, enough neurons
    E = pd.DataFrame(
        {
            "position_sup_inf_normalised": yy[rows_in].round(3),
            "pct_of_neurons_subtype_pos": (100 * local[rows_in]).round(2),
            "fold_over_pooled_average": fold[rows_in].round(3),
        }
    )
    return E, fold, rows_in, mean_frac


def density_strip(ax, pts, cov, ny, name, P_all):
    yy = ny[:, 0]
    E, fold, rows_in, mean_frac = enrichment(pts, P_all, cov, ny)
    D1 = np.ma.masked_where(~rows_in, fold)[:, None]
    sax = ax.inset_axes([-0.09, 0, 0.045, 1], sharey=ax)
    im = sax.imshow(
        D1,
        cmap="viridis",
        aspect="auto",
        origin="lower",
        extent=(0, 1, yy[0], yy[-1]),
        vmin=0,
        vmax=max(2.0, float(D1.max())),
    )
    sax.set_xticks([])
    sax.tick_params(axis="y", left=False, labelleft=False)
    for s_ in sax.spines.values():
        s_.set_visible(False)
    dcax = ax.inset_axes([-0.17, 0.12, 0.035, 0.4])
    dcb = plt.colorbar(im, cax=dcax)
    dcb.ax.tick_params(labelsize=7.5, length=2)
    dcb.ax.yaxis.set_ticks_position("left")
    dcb.ax.axhline(1, c="w", lw=1.2)
    dcb.ax.set_title(
        f"{name}\nenrichment\n(fold over pooled\naverage, {100*mean_frac:.1f} %\nof neurons = 1×)",
        fontsize=8,
        loc="right",
        pad=6,
    )
    return E


# fixed panel geometry (inches): every file has the same canvas and the same map axes, so panels can be placed at 100 %
FIG_W, FIG_H = 7.0, 6.4
AX_W = 3.9
AX_H = AX_W * 1.3 * (YL[1] - YL[0]) / (XL[1] - XL[0])
AX_L, AX_B = 1.75, 1.55
WHITE = dict(s=10, c="w", marker="o", edgecolors="k", linewidths=0.3)


def draw(sec, col, name, stem, by_animal, out):
    """One pooled map (white dots or by animal). Writes <out>/<white|by_animal>/<stem>_pooled.png/.pdf and returns
    the enrichment table."""
    animals = list(dict.fromkeys(S["animal"] for S in sec.values()))
    assert len(animals) <= len(STYLE)
    L, _ = lobe_table(sec, col)
    T = L.iloc[-1]
    nx, ny, pts, P_all, ani, cov = pooled(sec, col)
    covs = ndi.gaussian_filter(cov, SMOOTH)
    fig = plt.figure(figsize=(FIG_W, FIG_H))
    ax = fig.add_axes([AX_L / FIG_W, AX_B / FIG_H, AX_W / FIG_W, AX_H / FIG_H])
    ax.set_xticks([])
    ax.set_yticks([])
    [s_.set_visible(False) for s_ in ax.spines.values()]
    ax.contour(nx, ny, covs, levels=[0.5], colors="0.15", linewidths=2.0, zorder=4)
    Zd = np.ma.masked_where(covs < 0.5, kde(pts, nx, ny, BW_NORM))
    Zd = 100 * Zd / Zd.sum() * (0.01 / ((nx[0, 1] - nx[0, 0]) * (ny[1, 0] - ny[0, 0])))
    pim = ax.pcolormesh(nx, ny, Zd, cmap="Blues", shading="gouraud", zorder=1, rasterized=True)
    pcax = ax.inset_axes([1.04, 0.12, 0.035, 0.4])
    pcb = plt.colorbar(pim, cax=pcax)
    pcb.ax.tick_params(labelsize=7.5, length=2)
    pcb.ax.set_title(
        f"% of pooled\n{name} cells\nper 1 % of\nframe area", fontsize=8, loc="left", pad=6
    )
    h = [Line2D([], [], color="0.15", lw=2, label="VG outline (area covered by any section)")]
    if by_animal:
        for a, (c, mk, ms) in zip(animals, STYLE):
            f = ani == a
            ax.scatter(
                pts[f, 0], pts[f, 1], s=ms, c=c, marker=mk, edgecolors="k", linewidths=0.6, zorder=5
            )
            h.append(
                Line2D(
                    [],
                    [],
                    marker=mk,
                    ls="",
                    mfc=c,
                    mec="k",
                    mew=0.6,
                    ms=ms**0.5,
                    label=f"{a} (n = {int(f.sum())})",
                )
            )
    else:
        ax.scatter(pts[:, 0], pts[:, 1], zorder=5, **WHITE)
        h.append(
            Line2D(
                [],
                [],
                marker="o",
                ls="",
                mfc="w",
                mec="k",
                mew=0.3,
                ms=WHITE["s"] ** 0.5,
                label=f"{name} cells",
            )
        )
    ax.set_xlim(*XL)
    ax.set_ylim(*YL)
    ax.set_aspect("auto")
    E = density_strip(ax, pts, cov, ny, name, P_all)
    ax.set_xlim(*XL)
    ax.set_ylim(*YL)
    ax.text(XL[0], YL[1], "superior", fontsize=8, style="italic", va="top")
    ax.text(XL[0], YL[0] + 0.02, "inferior", fontsize=8, style="italic", va="bottom")
    fig.legend(
        handles=h,
        loc="upper left",
        bbox_to_anchor=(AX_L / FIG_W, (AX_B - 0.1) / FIG_H),
        fontsize=8,
        frameon=False,
        ncol=1,
    )
    fig.text(
        0.5,
        1 - 0.25 / FIG_H,
        f"{name}" + (" (Fxyd7 < 5 puncta)" if "strict" in stem else ""),
        ha="center",
        va="top",
        fontsize=11,
        weight="bold",
    )
    fig.text(
        0.5,
        1 - 0.55 / FIG_H,
        f"{len(pts)} cells · {len(animals)} animals · {len(sec)} sections · sup {T.pos_superior}/{T.neurons_superior} "
        f"({T.pct_superior} %) · inf {T.pos_inferior}/{T.neurons_inferior} ({T.pct_inferior} %)",
        ha="center",
        va="top",
        fontsize=8.5,
    )
    bb = ax.get_position()
    assert abs(bb.width * FIG_W - AX_W) < 1e-6 and abs(bb.height * FIG_H - AX_H) < 1e-6
    v = "by_animal" if by_animal else "white"
    os.makedirs(f"{out}/{v}", exist_ok=True)
    fn = f"{out}/{v}/{stem}_pooled"
    fig.savefig(fn + ".png", dpi=300)
    fig.savefig(fn + ".pdf", dpi=300)
    plt.close(fig)
    return E, L, len(pts), len(animals)
