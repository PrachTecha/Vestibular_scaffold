"""Cellpose-SAM segmentation with the settings used in this study.

Uses the public Cellpose package (https://github.com/MouseLand/cellpose, version >= 4.2) and its
built-in Cellpose-SAM model `cpsam_v2`; the weights are downloaded automatically on first use.
A GPU is used if PyTorch finds one, otherwise the CPU.

Settings that differ from the Cellpose defaults are passed explicitly by the callers
(diameter 110 px, min_size 1500 px, and cellprob/flow thresholds where stated); everything else
(normalize=True, resample=True, tile_overlap=0.1, max_size_fraction=0.4, augment=False,
batch_size=8) is the Cellpose default.
"""
from functools import lru_cache

import numpy as np

MODEL = "cpsam_v2"
DIAMETER = 110  # px
MIN_SIZE = 1500  # px


@lru_cache(maxsize=1)
def _model():
    from cellpose import core, models

    return models.CellposeModel(gpu=core.use_gpu(), pretrained_model=MODEL)


def segment(
    img,
    channel_axis=None,
    diameter=DIAMETER,
    min_size=MIN_SIZE,
    cellprob_threshold=0.0,
    flow_threshold=0.4,
):
    """Label image (int32, 0 = background) of the cells in a 2D image.

    img: (Y, X) single-channel image, or a multi-channel image with `channel_axis` giving the
    channel dimension (e.g. a (2, Y, X) stack with channel_axis=0)."""
    masks, _flows, _styles = _model().eval(
        img,
        channel_axis=channel_axis,
        diameter=diameter,
        min_size=min_size,
        cellprob_threshold=cellprob_threshold,
        flow_threshold=flow_threshold,
        batch_size=8,
        normalize=True,
        resample=True,
        augment=False,
        tile_overlap=0.1,
        max_size_fraction=0.4,
    )
    return np.asarray(masks).astype(np.int32)
