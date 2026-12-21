"""Register consecutive sections using smoothed DAPI masks."""
import sys, os, json, numpy as np, tifffile
from pylibCZIrw import czi as pyczi
from scipy import ndimage as ndi
from skimage.registration import phase_cross_correlation
from skimage.transform import rescale

src, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
DS, ROT = 6, 30  # 6 x 0.312 = 1.87 um/px
ANIMALS = {
    "a": ([f"Lypd1Cy5_a{i}" for i in range(1, 7)], False)
}  # (sections in cutting order, rotate 180 deg)


def load(f, flip):
    with pyczi.open_czi(f"{src}/{f}.czi") as c:
        im = np.stack([c.read(plane={"C": 1})[..., 0], c.read(plane={"C": 0})[..., 0]]).astype(
            np.float32
        )  # DAPI, Lypd1
    im = np.stack([rescale(ch, 1 / DS, anti_aliasing=True, preserve_range=True) for ch in im])
    return im[:, ::-1, ::-1].copy() if flip else im


def shape(
    d,
):  # tissue shape used for matching: tissue mask smoothed at ~15 um (single nuclei do not continue
    return ndi.gaussian_filter(
        tissue(d).astype(float), 8
    )  # between 14 um sections, so texture cannot be matched)


def tissue(d):  # tissue mask: smoothed DAPI above 2 x the median of non-empty background
    g = ndi.gaussian_filter(d, 3)
    return g > 2 * np.median(g[g > 0])


def pad_to(im, H, W):
    p = np.zeros(im.shape[:-2] + (H, W), im.dtype)
    h, w = im.shape[-2:]
    y0, x0 = (H - h) // 2, (W - w) // 2
    p[..., y0 : y0 + h, x0 : x0 + w] = im
    return p


def rot_shift(im, ang, sh):
    r = ndi.rotate(im, ang, axes=(-2, -1), reshape=False, order=1)
    return ndi.shift(r, (0,) * (im.ndim - 2) + tuple(sh), order=1)


T = {}
for a, (secs, flip) in ANIMALS.items():
    ims = [load(f, flip) for f in secs]
    H = int(max(i.shape[1] for i in ims) * 1.3)
    W = int(max(i.shape[2] for i in ims) * 1.3)
    ims = [pad_to(i, H, W) for i in ims]
    reg = [ims[0]]
    T[a] = [dict(section=secs[0], angle=0.0, shift=[0.0, 0.0], ncc=1.0)]
    for f, im in zip(secs[1:], ims[1:]):
        ref = shape(reg[-1][0])
        best = None
        for ang in np.arange(-ROT, ROT + 0.1, 1.0):
            mv = shape(ndi.rotate(im[0], ang, reshape=False, order=1))
            sh = phase_cross_correlation(ref, mv, normalization=None, upsample_factor=2)[0]
            m2 = ndi.shift(mv, sh, order=1)
            k = (ref > 0.05) | (m2 > 0.05)
            ncc = float(np.corrcoef(ref[k], m2[k])[0, 1])
            if best is None or ncc > best[0]:
                best = (ncc, ang, sh)
        ncc, ang, sh = best
        reg.append(rot_shift(im, ang, sh))
        T[a].append(
            dict(section=f, angle=float(ang), shift=[float(s) for s in sh], ncc=round(ncc, 3))
        )
        print(a, f, "angle", ang, "shift", np.round(sh, 1), "ncc", round(ncc, 3), flush=True)
    st = np.clip(np.stack(reg), 0, 65535).astype(np.uint16)
    tifffile.imwrite(
        f"{out}/stack_{a}.tif",
        st,
        compression="zlib",
        imagej=False,
        metadata={
            "axes": "ZCYX",
            "channels": "DAPI,Lypd1",
            "px_um": 0.312 * DS,
            "z_um": 14,
            "flipped_180": flip,
        },
    )
json.dump(
    dict(DS=DS, px_um=0.312 * DS, z_um=14, transforms=T),
    open(f"{out}/transforms.json", "w"),
    indent=1,
)
