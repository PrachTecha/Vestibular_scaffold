"""Cellpose soma segmentation on the neuronal (Nissl / 'DAPI') channel and selection of neurons.

Model: Cellpose 4 default model (Cellpose-SAM, 'cpsam'), run on the full section image.
  cellpose='diameter': diameter = 20 um / pixel size, normalisation to the 1st-99.5th intensity percentile,
                       computed in tiles (tile_norm_blocksize, config.DATASETS[...]['tile_norm']) to even out uneven
                       Nissl staining across the section.
  cellpose='auto'    : Calb1/CR set. Cellpose-SAM defaults (no diameter rescaling, default 1st-99th percentile
                       normalisation, no tiles). Tiled normalisation failed on section 3.3 (57 objects instead of ~790).
Neurons = objects >= 100 um2 (smaller objects are glial / Schwann-cell nuclei).
Lypd1 and Meis2/Gstm2 sets: in addition, non-neuronal objects are removed (non_neuronal(), see below).
"""
import numpy as np, pandas as pd
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from skimage.measure import regionprops_table
from .config import CELLPOSE_DIAMETER_UM, CELLPOSE_PERCENTILES, MIN_NEURON_AREA_UM2

_MODEL = None


def model():
    global _MODEL
    if _MODEL is None:
        from cellpose import models, core

        _MODEL = models.CellposeModel(
            gpu=core.use_gpu()
        )  # default pretrained model = cpsam (Cellpose 4)
    return _MODEL


def cellpose_masks(nissl, px, cfg):
    img = nissl.astype(np.float32).copy()
    if cfg["cellpose"] == "auto":
        m = model().eval(img, normalize=True)[0]
    else:
        norm = {"percentile": CELLPOSE_PERCENTILES}
        if cfg["tile_norm"]:
            kind, v = cfg["tile_norm"]
            norm["tile_norm_blocksize"] = v if kind == "px" else int(round(v / px))
        m = model().eval(img, diameter=CELLPOSE_DIAMETER_UM / px, normalize=norm)[0]
    return m.astype(np.uint16)


def closing_disk(mask, r):
    """Binary closing with a disk of radius r px, via Euclidean distance transforms (same result as
    ndi.binary_closing(np.pad(mask, r), skimage.morphology.disk(r))[r:-r, r:-r] but fast and memory-light).
    """
    p = np.pad(mask, r)
    dil = ndi.distance_transform_edt(~p) <= r
    clo = (ndi.distance_transform_edt(np.pad(dil, 1)) > r)[1:-1, 1:-1]
    return clo[r:-r, r:-r]


def ganglion_body(mask, px):
    """Ganglion body: closing of the soma masks with a 20 um disk, holes filled, pieces < 2 % of the area dropped."""
    gm = ndi.binary_fill_holes(closing_disk(mask, int(round(20 / px))))
    lab, n = ndi.label(gm)
    sizes = ndi.sum(gm, lab, range(1, n + 1))
    return np.isin(lab, 1 + np.flatnonzero(sizes >= 0.02 * sizes.sum()))


def objects(m, px, nissl=None):
    """One row per Cellpose object >= 100 um2: label, area (px), centroid y/x (px), area_um2."""
    props = ("label", "area", "centroid") + (("axis_minor_length",) if nissl is not None else ())
    pr = pd.DataFrame(regionprops_table(m, properties=props)).rename(
        columns={"centroid-0": "y", "centroid-1": "x"}
    )
    pr["area_um2"] = pr.area * px**2
    return pr[pr.area_um2 >= MIN_NEURON_AREA_UM2].copy()


def non_neuronal(pr, m, nissl, px):
    """Glial/Schwann nuclei and debris are dim in Nissl relative to their neighbours. nrel = Nissl mean of the object /
    75th percentile of the Nissl means of objects within 150 um. Removed: (nrel < 0.45 and area < 200 um2), nrel < 0.25,
    or minor axis < 8 um; then objects outside the ganglion body (ganglion_body() of the kept objects) are removed.
    """
    pr["nissl_mean"] = ndi.mean(nissl, labels=m, index=pr.label.values)
    pr["minor_um"] = pr.axis_minor_length * px
    P = np.c_[pr.x, pr.y] * px
    nb = cKDTree(P).query_ball_point(P, 150)
    nrel = pr.nissl_mean / np.array([np.percentile(pr.nissl_mean.values[i], 75) for i in nb])
    bad = ((nrel < 0.45) & (pr.area_um2 < 200)) | (nrel < 0.25) | (pr.minor_um < 8)
    body = ganglion_body(np.isin(m, pr.label.values[~bad]), px)
    bad |= ~body[pr.y.round().astype(int), pr.x.round().astype(int)]
    return pr[~bad].copy()
