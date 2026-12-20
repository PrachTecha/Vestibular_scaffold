"""Raw images -> one stacked image per section: <work>/<image set>/sec_<section>.tif (channels in the order of
config.DATASETS[set]['channels'], neuronal stain last) and meta.json (pixel size, z planes, source).

Two kinds of raw data were used:
  ZEN TIFF exports: 8-bit RGB pseudocolour, one file per channel ('..._z0c<k>x...tif' or '..._c<k>.tif');
                    the channel value is the maximum over R, G and B, so the pseudocolour does not matter.
  CZI files:        read with pylibCZIrw; channels selected by fluorophore name; for z-stacks the single plane with
                    the sharpest Nissl signal (variance of the Laplacian) is used (a maximum projection inflates
                    puncta counts).
Image-set specific steps (unmixing of merged exports, scale-bar blanking, channel maps) are documented per function.
"""
import glob, json, os, re
import xml.etree.ElementTree as ET
import numpy as np, tifffile
from scipy import ndimage as ndi
from .config import DATASETS


def _rgbmax(f):
    return tifffile.imread(f).max(-1)


def _channels_z0c(d):
    return {int(m.group(1)): f for f in glob.glob(f"{d}/*.tif") if (m := re.search(r"z0c(\d)x", f))}


def _save(out, t, s, meta, **info):
    tifffile.imwrite(f"{out}/sec_{t}.tif", s, compression="zlib")
    meta[t] = dict(shape=list(s.shape[1:]), **info)
    print(t, s.shape, s.dtype, info, flush=True)


def _czi_px_and_fluors(d):
    r = ET.fromstring(d.raw_metadata)
    px = float([s.findtext("Value") for s in r.iter("Distance") if s.get("Id") == "X"][0]) * 1e6
    fl = [c.findtext("Fluor") for c in r.find(".//Information/Image/Dimensions/Channels")]
    return px, fl


def _czi_sharpest_plane(f, fluors, nissl_fluor="DAPI"):
    """Read the channels named in `fluors` (in that order) from the z-plane with the sharpest Nissl signal."""
    from pylibCZIrw import czi as pyczi

    with pyczi.open_czi(f) as d:
        px, fl = _czi_px_and_fluors(d)
        bb = d.total_bounding_rectangle
        nz = d.total_bounding_box["Z"][1]
        nis = [
            d.read(plane={"C": fl.index(nissl_fluor), "Z": z, "T": 0}, roi=bb)[..., 0].astype(
                np.float32
            )
            for z in range(nz)
        ]
        zbest = int(np.argmax([ndi.laplace(ndi.gaussian_filter(x, 1)).var() for x in nis]))
        s = np.stack(
            [d.read(plane={"C": fl.index(c), "Z": zbest, "T": 0}, roi=bb)[..., 0] for c in fluors]
        )
    return s, px, int(nz), zbest


# ------------------------------------------------------------------------------------------------ image sets
def aldh1a3_calb1(src, out, meta):
    """ZEN exports; c0 Aldh1a3 (Cy5), c1 Slc17a7 (Cy3), c2 Calb1 IHC (rb 488), c3 Nissl. 0.606 um/px (ZEN scale bar:
    20 um = 33 px). Sections exported only as the merged c0-4 image (3.3) are unmixed: the merged image is the
    clipped sum of blue (Aldh1a3) + red (Slc17a7) + green/0.25 blue (Calb1) + white (Nissl), so Nissl = min(R, G, B),
    Slc17a7 = R - Nissl, Calb1 = G - Nissl, Aldh1a3 = B - Nissl - 0.25 Calb1."""
    PX = DATASETS["aldh1a3_calb1"]["px_um"]
    for d in sorted(glob.glob(f"{src}/{DATASETS['aldh1a3_calb1']['raw']}")):
        if not os.path.isdir(d):
            continue
        t = d.rsplit("_", 1)[-1]
        fs = _channels_z0c(d)
        if all(c in fs for c in (0, 1, 2, 3)):
            _save(
                out,
                t,
                np.stack([_rgbmax(fs[c]) for c in (0, 1, 2, 3)]),
                meta,
                px_um=PX,
                n_z=1,
                source="channels",
            )
    for f in sorted(glob.glob(f"{src}/260925_wt_Aldh1a3*Nissl_*_h0s0t0z0c0-4*.tif")):
        t = re.search(r"Nissl_([\d.]+)_h0", f).group(1)
        if t in meta:
            continue
        c = tifffile.imread(f).astype(float)
        R, G, B = c[..., 0], c[..., 1], c[..., 2]
        N = np.minimum(np.minimum(R, G), B)
        S = R - N
        C = G - N
        A = np.clip(B - N - 0.25 * C, 0, 255)
        _save(
            out,
            t,
            np.stack([A, S, C, N]).round().astype(np.uint8),
            meta,
            px_um=PX,
            n_z=1,
            source="merged_unmixed",
        )


def calb1_cr(src, out, meta):
    """ZEN exports; channel order differs between sections (assigned by pseudocolour): section 2: Calb1 c0, CR c2;
    section 2.1: Calb1 c2, CR c0; sections 3.2, 3.3: Calb1 c1, CR c2; Nissl c3. 0.442 um/px (20X ZEN export).
    """
    MAP = {"2": (0, 2, 3), "2.1": (2, 0, 3), "3.2": (1, 2, 3), "3.3": (1, 2, 3)}
    for d in sorted(glob.glob(f"{src}/{DATASETS['calb1_cr']['raw']}")):
        t = d.rsplit("_", 1)[-1]
        if t not in MAP:
            continue
        s = np.stack([_rgbmax(glob.glob(f"{d}/*z0c{c}x*.tif")[0]) for c in MAP[t]])
        _save(out, t, s, meta, px_um=DATASETS["calb1_cr"]["px_um"], n_z=1, channels_src=MAP[t])


def cr_vglut1(src, out, meta):
    """ZEN exports; c1 Vglut1 = Slc17a7 RNAscope (Cy5), c3 CR IHC (ms 488), c4 'DAPI' channel (stains neuronal somata,
    used as the neuronal stain). Pixel size from the burned-in ZEN scale bar (50 um, or 100 um in the larger images);
    the bar and its label are blanked in all channels."""
    for d in sorted(glob.glob(f"{src}/{DATASETS['cr_vglut1']['raw']}")):
        t = d.rsplit("_", 1)[-1]
        s = np.stack([_rgbmax(glob.glob(f"{d}/*_c{c}.tif")[0]) for c in (1, 3, 4)])
        H, W = s.shape[1:]
        bar = s.min(0) > 150
        bar[: int(H * 0.85)] = 0
        bar[:, : int(W * 0.6)] = 0
        lab, _ = ndi.label(bar)
        sl = max(ndi.find_objects(lab), key=lambda q: q[1].stop - q[1].start)
        PX = (50 if W < 1500 else 100) / (sl[1].stop - sl[1].start)
        s[
            :,
            max(sl[0].start - 60, 0) : sl[0].stop + 10,
            max(sl[1].start - 20, 0) : sl[1].stop + 20,
        ] = 0
        _save(out, t, s, meta, px_um=PX, n_z=1, bar_px=sl[1].stop - sl[1].start)


def gsg1l_nxph4(src, out, meta):
    """CZIs; Cy5 = Nxph4, Fluorescein = Gsg1l, DAPI-labelled channel = Nissl; sharpest Nissl plane of z-stacks."""
    for f in sorted(glob.glob(f"{src}/{DATASETS['gsg1l_nxph4']['raw']}")):
        t = f.split("_20X_")[1].replace(".czi", "")
        s, px, nz, z = _czi_sharpest_plane(f, ("Cy5", "Fluorescein", "DAPI"))
        _save(out, t, s, meta, px_um=px, n_z=nz, z_used=z)


def lmo3_fxyd7(src, out, meta):
    """ZEN exports; c0 Fxyd7 (Cy5), c1 Lmo3 (Cy3), c2 Nissl. 0.312 um/px (0.311963 um/px in the original CZIs)."""
    for d in sorted(glob.glob(f"{src}/{DATASETS['lmo3_fxyd7']['raw']}")):
        if not os.path.isdir(d):
            continue
        t = d.rsplit("_", 1)[-1]
        fs = _channels_z0c(d)
        _save(out, t, np.stack([_rgbmax(fs[c]) for c in (0, 1, 2)]), meta, px_um=0.312, n_z=1)


def lypd1(src, out, meta):
    """ZEN exports; c0 Slc17a7 (Cy5), c1 Calb1 IHC (rb 555), c2 Lypd1 (Fluo), c3 Nissl. 0.312 um/px. The burned-in
    scale bar (pixels equal in all four channels and > 60) is blanked with a 2 px margin."""
    for d in sorted(glob.glob(f"{src}/{DATASETS['lypd1']['raw']}")):
        if not os.path.isdir(d):
            continue
        t = d.rsplit("_", 1)[-1]
        fs = _channels_z0c(d)
        s = np.stack([_rgbmax(fs[c]) for c in (0, 1, 2, 3)])
        bar = ndi.binary_dilation((s.min(0) == s.max(0)) & (s[0] > 60), iterations=2)
        s[:, bar] = 0
        _save(out, t, s, meta, px_um=0.312, n_z=1)


def meis2_gstm2(src, out, meta):
    """CZIs (16-bit; Cy5 = Gstm2, Fluorescein = Meis2, DAPI-labelled = Nissl; sharpest Nissl plane). If a section has
    no CZI, the ZEN export (c1 Gstm2, c2 Meis2, c3 Nissl) is used. All sections in the paper were read from CZIs.
    """
    for t, px in DATASETS["meis2_gstm2"]["px_um"].items():
        czi = f"{src}/210725_PVcreAi14_VG_Meis2Fluo_Gstm2Cy5_DAPI_20X_{t}.czi"
        if os.path.exists(czi):
            s, px, nz, z = _czi_sharpest_plane(czi, ("Cy5", "Fluorescein", "DAPI"))
            info = dict(n_z=nz, z_used=z, source="czi")
        else:
            d = glob.glob(f"{src}/210725_PVcreAi14_VG_Meis2Fluo_Gstm2Cy5_DAPI_20X_{t}")[0]
            s = np.stack([_rgbmax(glob.glob(f"{d}/*_{t}_c{c}.tif")[0]) for c in (1, 2, 3)])
            info = dict(n_z=1, source="tiff8")
        _save(out, t, s, meta, px_um=round(px, 4), **info)


def ptgfr(src, out, meta):
    """ZEN exports; c1 Ptgfr (Fluo), c2 Nissl. Three layouts: single plane (_c1/_c2.tif); z-stack, one file per plane
    (_zNNc1/_zNNc2.tif) -> maximum projection; merged two-channel export (_c1-2.tif) -> Nissl = R, Ptgfr = G - R.
    0.312 um/px."""
    for d in sorted(glob.glob(f"{src}/{DATASETS['ptgfr']['raw']}")):
        if not os.path.isdir(d):
            continue
        t = d.rsplit("_", 1)[-1]
        fs = sorted(glob.glob(f"{d}/*.tif"))
        zs = [f for f in fs if re.search(r"_z\d+c\d\.tif$", f)]
        if zs:
            s = np.stack(
                [np.max([_rgbmax(f) for f in zs if f.endswith(f"c{c}.tif")], 0) for c in (1, 2)]
            )
            nz, how = len(zs) // 2, "z-stack, max projection"
        elif any(f.endswith("_c1-2.tif") for f in fs):
            a = tifffile.imread([f for f in fs if f.endswith("_c1-2.tif")][0]).astype(int)
            s = np.stack([np.clip(a[..., 1] - a[..., 0], 0, 255), a[..., 0]]).astype(np.uint8)
            nz, how = 1, "merged, unmixed"
        else:
            s = np.stack([_rgbmax([f for f in fs if f.endswith(f"_c{c}.tif")][0]) for c in (1, 2)])
            nz, how = 1, "single plane"
        _save(out, t, s, meta, px_um=0.312, n_z=nz, source=how)


def slc2a4_nxph4(src, out, meta):
    """ZEN exports; c0 Nxph4 (Cy5), c1 Gstm2 (Cy3), c2 Slc2a4 (Fluo), c3 Nissl. 0.312 um/px."""
    for d in sorted(glob.glob(f"{src}/{DATASETS['slc2a4_nxph4']['raw']}")):
        if not os.path.isdir(d):
            continue
        t = d.rsplit("_", 1)[-1]
        fs = _channels_z0c(d)
        _save(out, t, np.stack([_rgbmax(fs[c]) for c in (0, 1, 2, 3)]), meta, px_um=0.312, n_z=1)


def load(dataset, src, work):
    out = f"{work}/{dataset}"
    os.makedirs(out, exist_ok=True)
    meta = {}
    globals()[dataset](src, out, meta)
    if not meta:
        raise SystemExit(
            f'no raw images found for {dataset} in {src} (pattern {DATASETS[dataset]["raw"]})'
        )
    json.dump(meta, open(f"{out}/meta.json", "w"), indent=1)
    return meta
