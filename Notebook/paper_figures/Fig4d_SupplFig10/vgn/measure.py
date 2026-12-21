"""Per-soma scores on the Cellpose masks (one row per neuron).

<probe>_posfrac  fraction of soma pixels >= 50/255 (x 257 for 16-bit images); _mean = mean soma intensity
<probe>_pf20     fraction of soma pixels >= 20/255 (dim immunostaining, Calb1/CR set)
<probe>_satfrac  fraction of soma pixels >= 200/255 (Fxyd7 fills positive somata, so its puncta merge)
<probe>_contrast mean soma intensity / max(mean of a 1-5 um ring outside the soma, 1); ring pixels belong to the
                 nearest soma (Euclidean distance transform) and pixels of other objects are excluded
<probe>_dots     RNAscope puncta in the soma: difference of Gaussians (sigma 0.35 um minus 4 x 0.35 um), threshold
                 median + 8 x MAD x 1.4826 of the DoG image over tissue (soma masks dilated by 10 px), with a floor
                 of 20/255 (x 257 for 16-bit; no floor for the 16-bit Gsg1l/Nxph4 CZIs), local maxima >= 0.6 um apart
                 inside soma masks; each maximum is assigned to the soma it lies in
Calb1_nuc_mean   Calb1 immunostain in the nucleus (Aldh1a3/Calb1 set): nucleus = soma core (distance from the soma
                 edge >= 1/3 of the maximum) with Nissl (Gaussian 0.5 um) <= the soma median (Nissl-poor nucleus);
                 the whole core if fewer than 5 such pixels
"""
import numpy as np, pandas as pd
from scipy import ndimage as ndi
from skimage.feature import peak_local_max
from .config import (
    POS_PX,
    DIM_PX,
    SAT_PX,
    DOG_SIGMA_UM,
    DOG_K_MAD,
    DOG_FLOOR,
    PUNCTA_MIN_DIST_UM,
    TISSUE_DILATION_PX,
    RING_UM,
)


def puncta(img, m, px, floor=True):
    """Coordinates (row, col) of RNAscope puncta inside soma masks."""
    sc = 1 if img.dtype == np.uint8 else 257
    s = img.astype(np.float32)
    sig = DOG_SIGMA_UM / px
    tissue = ndi.binary_dilation(m > 0, iterations=TISSUE_DILATION_PX)
    dog = ndi.gaussian_filter(s, sig) - ndi.gaussian_filter(s, 4 * sig)
    v = dog[tissue]
    med = np.median(v)
    thr = med + DOG_K_MAD * np.median(np.abs(v - med)) * 1.4826
    if floor:
        thr = max(thr, DOG_FLOOR * sc)
    return peak_local_max(
        dog,
        min_distance=max(2, int(round(PUNCTA_MIN_DIST_UM / px))),
        threshold_abs=thr,
        labels=(m > 0).astype(int),
    )


def measure(pr, img, m, px, cfg):
    sc = 1 if img.dtype == np.uint8 else 257
    L = pr.label.values
    for name, ch in cfg["channels"].items():
        s = img[ch]
        if name in cfg["posfrac"]:
            pr[f"{name}_posfrac"] = ndi.mean(s >= POS_PX * sc, labels=m, index=L)
            pr[f"{name}_mean"] = ndi.mean(s.astype(np.float32), labels=m, index=L)
        if name in cfg["pf20"]:
            pr[f"{name}_pf20"] = ndi.mean(s >= DIM_PX * sc, labels=m, index=L)
        if name in cfg["satfrac"]:
            pr[f"{name}_satfrac"] = ndi.mean(s >= SAT_PX * sc, labels=m, index=L)
        if name in cfg["dots"]:
            pk = puncta(s, m, px, cfg["dot_floor"])
            pr[f"{name}_dots"] = (
                pr.label.map(pd.Series(m[pk[:, 0], pk[:, 1]]).value_counts()).fillna(0).astype(int)
            )
    if cfg["contrast"]:
        dist, (iy, ix) = ndi.distance_transform_edt(m == 0, return_indices=True)
        ring = (m == 0) & (dist >= RING_UM[0] / px) & (dist <= RING_UM[1] / px)
        near = np.where(ring, m[iy, ix], 0)
        for name in cfg["contrast"]:
            s = img[cfg["channels"][name]].astype(float)
            pr[f"{name}_ring"] = ndi.mean(s, labels=near, index=L)
            pr[f"{name}_contrast"] = pr[f"{name}_mean"] / np.maximum(pr[f"{name}_ring"], 1)
    if cfg["calb1_nucleus"]:
        pr["Calb1_nuc_mean"] = calb1_nucleus(
            img[cfg["channels"]["Calb1"]], img[cfg["nissl"]], m, L, px
        )
    return pr


def calb1_nucleus(cal, nissl, m, labels, px):
    cal = cal.astype(float)
    nis = ndi.gaussian_filter(nissl.astype(float), 0.5 / px)
    objs = ndi.find_objects(m)
    out = []
    for l in labels:
        sl = objs[l - 1]
        mm = m[sl] == l
        dist = ndi.distance_transform_edt(np.pad(mm, 1))[1:-1, 1:-1]
        core = mm & (dist >= dist.max() / 3)
        n_ = nis[sl]
        nuc = core & (n_ <= np.median(n_[mm]))
        if nuc.sum() < 5:
            nuc = core
        out.append(float(cal[sl][nuc].mean()))
    return out
