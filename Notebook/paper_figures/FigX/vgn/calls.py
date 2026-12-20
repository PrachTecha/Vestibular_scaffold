"""Marker and subtype calls per neuron (thresholds in config.T), followed by the manual review lists.

Manual review lists (manual_review/<image set>/<subtype>_manual_{exclusions,inclusions}.csv, columns section, label,
reason) were made by visual inspection of per-cell image galleries. An excluded cell is set negative for that subtype,
an included cell positive; reviewed cells always stay in the neuron denominator.
"""
import os
import pandas as pd
from .config import T

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REVIEW = f"{HERE}/manual_review"


def review(dataset, stem, kind):
    f = f"{REVIEW}/{dataset}/{stem}_manual_{kind}.csv"
    return pd.read_csv(f, dtype={"section": str}) if os.path.exists(f) else None


def _hits(df, r):
    hit = (
        pd.Series(list(zip(df.section, df.label)))
        .isin(set(zip(r.section, r.label.astype(int))))
        .values
    )
    assert hit.sum() == len(r), f"{len(r) - hit.sum()} reviewed cells not found"
    return hit


def apply_review(df, dataset, stem, col, other=None):
    """Exclusions first, then inclusions; an inclusion also removes the cell from the partner subtype `other`."""
    for kind, val in (("exclusions", False), ("inclusions", True)):
        r = review(dataset, stem, kind)
        if r is None:
            continue
        hit = _hits(df, r)
        df.loc[hit, col] = val
        if val and other:
            df.loc[hit, other] = False
        print(f"  {stem}: manual {kind} {int(hit.sum())}")
    return df


def call(dataset, df):
    t = T[dataset]
    df = df.copy()
    if dataset == "aldh1a3_calb1":
        df["Slc17a7_pos"] = df.Slc17a7_posfrac >= t["SLC"]
        df["Aldh1a3_pos"] = df.Aldh1a3_posfrac >= t["ALDH"]
        df["Calb1_bright"] = df.Calb1_posfrac >= t["CALB"]
        df["VGN_Aldh1a3"] = df.Aldh1a3_pos & df.Slc17a7_pos
        df["VGN_Aldh1a3_Calb1neg"] = df.VGN_Aldh1a3 & ~df.Calb1_bright
        # Slc17a7+ Calb1- Aldh1a3-: Aldh1a3- = < 5 puncta; Calb1- = < 20 % of soma >= 50/255 AND nucleus mean < 50/255
        df["Calb1_neg"] = (df.Calb1_posfrac < t["CALB_LOW"]) & (df.Calb1_nuc_mean < t["CALB_NUC"])
        df["Slc17a7_only"] = df.Slc17a7_pos & df.Calb1_neg & (df.Aldh1a3_dots < t["ALDH_DOTS"])
    elif dataset == "calb1_cr":
        df["Calb1_bright"] = (df.Calb1_posfrac >= t["CBT"]) & (df.Calb1_contrast >= t["CBC"])
        df["Calb1_dim"] = (
            ~df.Calb1_bright & (df.Calb1_pf20 >= t["DIMF"]) & (df.Calb1_contrast >= t["DIMC"])
        )
        df["CR_bright"] = df.CR_posfrac >= t["CRT"]
        df["CR_dim"] = ~df.CR_bright & (df.CR_pf20 >= t["DIMF"]) & (df.CR_contrast >= t["DIMC"])
        df["Calb1_pos"] = df.Calb1_bright | df.Calb1_dim
        df = apply_review(
            df, dataset, "Calb1+_CR-", "Calb1_pos"
        )  # the Calb1+CR- review acts on the Calb1 call
        df["CR_pos"] = df.CR_bright | df.CR_dim
        df["Calb1_CRneg"] = df.Calb1_pos & ~df.CR_pos
    elif dataset == "cr_vglut1":
        df["Vglut1_pos"] = df.Vglut1_posfrac >= t["VG"]
        df["CR_pos"] = df.CR_posfrac >= t["CRT"]
        df["CR_Vglut1"] = df.CR_pos & df.Vglut1_pos
        df = apply_review(df, dataset, "CR+_Vglut1+", "CR_Vglut1")
    elif dataset == "gsg1l_nxph4":
        df["Nxph4_pos"] = df.Nxph4_dots >= t["NXPH4_POS"]
        df["Gsg1l_pos"] = df.Gsg1l_dots >= t["GSG1L_POS"]
        df["VGN_Gsg1l_excl"] = df.Gsg1l_pos & ~df.Nxph4_pos
        df["VGN_Nxph4_excl"] = df.Nxph4_pos & ~df.Gsg1l_pos
    elif dataset == "lmo3_fxyd7":
        df["Fxyd7_pos"] = df.Fxyd7_satfrac >= t["FXYD7_FRAC"]
        df["Lmo3_pos"] = df.Lmo3_dots >= t["LMO3_POS"]
        df["VGN_Fxyd7"] = df.Fxyd7_pos & df.Lmo3_pos
        df["VGN_Lmo3"] = df.Lmo3_pos & ~df.Fxyd7_pos
        df = apply_review(df, dataset, "VGN-Fxyd7", "VGN_Fxyd7", other="VGN_Lmo3")
        df["VGN_Lmo3_strict"] = df.VGN_Lmo3 & (df.Fxyd7_dots < t["FXYD7_STRICT_DOTS"])
    elif dataset == "lypd1":
        df["Slc17a7_pos"] = (df.Slc17a7_posfrac >= t["SLC"]) | (df.Slc17a7_dots >= t["SLC_DOTS"])
        df["Lypd1_pos"] = df.Lypd1_posfrac >= t["LYP"]
        df["Calb1_bright"] = df.Calb1_posfrac >= t["CALB"]
        df["Lypd1_Slc_noCalb"] = df.Lypd1_pos & df.Slc17a7_pos & ~df.Calb1_bright
        df = apply_review(df, dataset, "Slc17a7+_Lypd1+_Calb1-", "Lypd1_Slc_noCalb")
    elif dataset == "meis2_gstm2":
        df["Gstm2_pos"] = df.Gstm2_dots >= t["K_GSTM"]
        df["Meis2_pos"] = df.Meis2_dots >= t["K_MEIS"]
        df["VGN_Gstm2"] = df.Gstm2_pos
        df["VGN_Meis2"] = df.Meis2_pos & ~df.VGN_Gstm2
        df = apply_review(df, dataset, "VGN-Gstm2", "VGN_Gstm2", other="VGN_Meis2")
        df = apply_review(df, dataset, "VGN-Meis2", "VGN_Meis2", other="VGN_Gstm2")
    elif dataset == "ptgfr":
        df["VGN_Ptgfr"] = df.Ptgfr_dots >= t["POS"]
    elif dataset == "slc2a4_nxph4":
        df["Nxph4_pos"] = df.Nxph4_dots >= t["POS"]
        df["Gstm2_pos"] = df.Gstm2_dots >= t["POS"]
        df["Slc2a4_pos"] = df.Slc2a4_dots >= t["POS"]
        df["VGN_Slc2a4"] = df.Slc2a4_pos & ~df.Nxph4_pos & ~df.Gstm2_pos
        df = apply_review(df, dataset, "VGN-Slc2a4", "VGN_Slc2a4")
    return df
