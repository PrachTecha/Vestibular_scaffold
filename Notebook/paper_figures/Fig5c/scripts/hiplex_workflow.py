"""HiPlex RNAscope analysis of the mouse vestibular ganglion: raw images -> "Ion channel expression
by VGN subtype" figure and its source data.

Usage (from the repository root):

    python scripts/hiplex_workflow.py                       # all sections, all steps
    python scripts/hiplex_workflow.py --sections VG4        # one section (the figure needs all three)
    python scripts/hiplex_workflow.py --steps figure        # selected steps
    python scripts/hiplex_workflow.py --resegment           # new Cellpose segmentation (see step 2)

Section-specific settings (file names, registration groups, manual curation) are in samples.py.
Raw images are read from data/ and all outputs go to results/ (see samples.py).

Per-section steps
-----------------
1. register   Image registration (translation only; phase cross-correlation, upsampling 4,
              Gaussian-smoothed images sigma 2 px; shifts applied with linear interpolation).
              a. Probe rounds -> PV, for sections whose probe rounds were imaged out of register
                 (VG10: rounds Fxyd7/Kcnab1/Kcnh5, Slc2a4/Kcnq3/Kcnd3, Meis2/Kcnc4/Ptgfr). One shift
                 per round, estimated on the sum of the round's three probe images (each scaled to its
                 99.9th percentile). Cached in results/<section>/probe_round_shifts.json and applied by
                 samples.load() every time a probe image is read.
              b. CR (calretinin, separate imaging round R4) -> PV, in every section.
              Writes results/<section>/registered/: registered 8-bit TIFFs and registration_shifts.json,
              and prints the PV-CR pixel correlation before and after the shift.
2. segment    Neuron masks. By default the curated segmentation used in the paper is copied from
              curated_segmentation/<section>/ (neuron_masks.tif, neuron_measurements.csv and the
              probe-density candidate labels), because the manual curation in samples.py refers to
              its mask IDs. With --resegment, segment_neurons.py is run instead: Cellpose-SAM on
              CLAHE-equalised PV (diameter 110 px, cellprob -1, flow 0.6, min size 1500 px; dim objects
              outside the ganglion removed), Cellpose-SAM on Calb1, and merging of the two (Calb1 masks
              replace overlapping PV masks). A new segmentation may number the masks differently, so
              the curation in samples.py has to be checked against it.
3. quantify   Mask refinement, puncta counting and subtype calls (quantify_rnascope.py):
              - masks added from a probe-density image (Cellpose-SAM on PV + probe density; the
                curated candidate labels are reused unless --resegment), non-neuronal masks removed
                and fibre-containing masks trimmed (samples.py);
              - puncta: Gaussian sigma 1.5 px, local maxima >= 15 (8-bit), >= 3 px apart, counted per mask;
              - Calb1+: mean intensity above a per-section Otsu threshold on log(1 + mean);
                CR+: soma/surround contrast (log2) >= 0.5 and mean >= 25 (scaled per section);
              - subtypes: Calb1+CR+ = CR, Calb1+CR- = Calb1; in Calb1- cells Meis2+ (>= 7 puncta) = Meis2,
                otherwise Slc2a4+ (>= 10) = Slc2a4, Fxyd7+ (>= 10) = Fxyd7; Fxyd7+Slc2a4 and
                marker-negative = undefined; manual corrections from samples.py override.
              Output results/<section>/neuron_rnascope_quantification.csv (one row per neuron).

Pooled step (VG4 + VG9 + VG10)
------------------------------
4. figure     "Ion channel expression by VGN subtype" (plot_ion_channels_by_subtype.py): each ion
              channel's puncta divided by the highest count for that channel in the same section,
              averaged per subtype, sections pooled. Output results/figures/ion_channels_by_subtype/:
              the figure (PNG, PDF) and its source data (per-subtype values and per-neuron values, CSV).
"""
import argparse, json, subprocess, sys
from pathlib import Path
import numpy as np, tifffile
from scipy import ndimage as ndi
from skimage.registration import phase_cross_correlation

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import samples  # noqa: E402

SECTION_STEPS = ["register", "segment", "quantify"]
POOLED_STEPS = ["figure"]
ALL_STEPS = SECTION_STEPS + POOLED_STEPS
CURATED_FILES = {
    "neuron_masks.tif": "neuron_masks.tif",
    "neuron_measurements.csv": "neuron_measurements.csv",
    "probe_density_candidates.tif": "intermediate/probe_density_candidates.tif",
}


def run(script, *args):
    print(f"\n>>> {script} {' '.join(args)}", flush=True)
    subprocess.run([sys.executable, str(HERE / script), *args], cwd=samples.REPO, check=True)


def register(sec):
    """Probe-round and CR registration to PV; writes the registered images to <out>/registered/."""
    cfg = samples.get(["", sec])
    out = cfg["out"] / "registered"
    out.mkdir(exist_ok=True)
    # a. probe rounds (computed once and cached; samples.load applies them)
    probe_sh = samples.probe_shifts(cfg)
    # b. CR -> PV (same estimate as in quantify_rnascope.py)
    pv = samples.load(cfg, "PV").astype(float)
    cr = samples.load(cfg, "CR").astype(float)
    cr_sh, _, _ = phase_cross_correlation(
        ndi.gaussian_filter(pv, 2),
        ndi.gaussian_filter(cr, 2),
        upsample_factor=4,
        normalization=None,
    )
    cr_reg = ndi.shift(cr, cr_sh, order=1, cval=0)
    shifts = {"CR": [float(v) for v in cr_sh], **{k: list(v) for k, v in probe_sh.items()}}
    json.dump(shifts, open(out / "registration_shifts.json", "w"), indent=1)

    u8 = lambda a: np.clip(np.rint(a), 0, 255).astype(np.uint8)
    tifffile.imwrite(out / f"{sec}_CR_registered.tif", u8(cr_reg), compression="zlib")
    for k in probe_sh:  # registered probe images (only sections with probe-round shifts)
        tifffile.imwrite(
            out / f"{sec}_{k}_registered.tif", u8(samples.load(cfg, k)), compression="zlib"
        )

    # check: PV-CR pixel correlation before and after the shift (over the area with CR data)
    m = cr_reg > 0
    r_before = np.corrcoef(pv[m], cr[m])[0, 1]
    r_after = np.corrcoef(pv[m], cr_reg[m])[0, 1]
    print(
        f"{sec}: CR shift (y, x) = {tuple(round(float(v), 2) for v in cr_sh)}, PV-CR r {r_before:.2f} -> {r_after:.2f}; "
        f"probe-round shifts: {probe_sh or 'none (already in register)'}"
    )


def use_curated_segmentation(cfg):
    """Copy the curated masks and probe-density candidates of the paper into results/<section>/."""
    import shutil

    for src, dst in CURATED_FILES.items():
        d = cfg["out"] / dst
        d.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(cfg["curated"] / src, d)
    print(f"{cfg['name']}: curated segmentation copied from {cfg['curated']}")


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--sections", nargs="+", default=samples.SECTIONS, choices=samples.SECTIONS)
    ap.add_argument("--steps", nargs="+", default=ALL_STEPS, choices=ALL_STEPS)
    ap.add_argument(
        "--resegment",
        action="store_true",
        help="segment with Cellpose instead of using the curated masks (mask IDs may then "
        "no longer match the manual curation in samples.py)",
    )
    a = ap.parse_args()
    for sec in a.sections:
        cfg = samples.get(["", sec])
        print(f"\n===== {sec} =====")
        if "register" in a.steps:
            register(sec)
        if "segment" in a.steps:
            if a.resegment:
                (cfg["out"] / "intermediate/probe_density_candidates.tif").unlink(missing_ok=True)
                run("segment_neurons.py", sec)
            else:
                use_curated_segmentation(cfg)
        if "quantify" in a.steps:
            run("quantify_rnascope.py", sec)
            q = json.load(open(cfg["out"] / "quantification_summary.json"))
            reg = cfg["out"] / "registered" / "registration_shifts.json"
            if (
                reg.exists()
            ):  # the CR shift used for quantification must equal the registration step's
                assert np.allclose(
                    q["CR_shift_yx"], json.load(open(reg))["CR"]
                ), "CR shift mismatch"
    missing = [
        s
        for s in samples.SECTIONS
        if not (samples.RESULTS_DIR / s / "neuron_rnascope_quantification.csv").exists()
    ]
    if missing and any(s in a.steps for s in POOLED_STEPS):
        sys.exit(f"pooled steps need the quantification of every section; missing: {missing}")
    if "figure" in a.steps:
        run("plot_ion_channels_by_subtype.py")


if __name__ == "__main__":
    main()
