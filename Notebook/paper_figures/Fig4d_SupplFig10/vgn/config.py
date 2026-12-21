"""Parameters of every image set and every pooled map. All thresholds used to call cells are defined here.

Image sets (keys of DATASETS) are the RNAscope / immunostaining experiments; each is processed by
01_load_images.py -> 02_segment_and_measure.py -> 03_call_cells.py. SUBTYPES lists the pooled maps drawn by
04_spatial_maps.py (16 maps, each in a white-dot and a by-animal version, with the enrichment bar).
"""

# ---------------------------------------------------------------- shared segmentation / measurement parameters
CELLPOSE_DIAMETER_UM = (
    20.0  # expected soma diameter passed to Cellpose (diameter = 20 um / pixel size)
)
CELLPOSE_PERCENTILES = [1, 99.5]  # intensity normalisation of the Nissl image
MIN_NEURON_AREA_UM2 = 100.0  # Cellpose objects smaller than this are not counted as neurons
POS_PX = 50  # 'positive pixel' level (of 255) for the area-fraction scores
DIM_PX = 20  # low level (of 255) for the dim-staining score (Calb1/CR immunostaining)
SAT_PX = 200  # 'saturated pixel' level (of 255) for Fxyd7
DOG_SIGMA_UM = 0.35  # RNAscope puncta: difference of Gaussians, sigma and 4 x sigma
DOG_K_MAD = 8  # puncta threshold = median + 8 x MAD (x 1.4826) of the DoG image over tissue
DOG_FLOOR = 20  # minimum puncta threshold (levels of 255; x 257 for 16-bit images)
PUNCTA_MIN_DIST_UM = 0.6  # minimum distance between two puncta
TISSUE_DILATION_PX = 10  # tissue = soma masks dilated by 10 px (region used for the DoG statistics)
RING_UM = (1.0, 5.0)  # surround ring for the soma/surround contrast (Calb1/CR immunostaining)

# ---------------------------------------------------------------- map parameters (04_spatial_maps.py)
BW_NORM = 0.08  # KDE bandwidth in normalised frame units (map and enrichment bar)
SMOOTH = 4  # Gaussian smoothing (grid points) of the section-coverage map -> ganglion outline
FRAME_X, FRAME_Y = (-0.85, 0.85), (-0.15, 1.15)
GRID_NX, GRID_NY = 171, 261
ASPECT = 1.3

# ---------------------------------------------------------------- image sets
# raw: glob pattern(s) of the raw files, relative to the raw-data folder given to 01_load_images.py
# channels: name -> channel index in the stacked image sec_<section>.tif; nissl: index of the neuronal stain
# tile_norm: Cellpose tile normalisation block size, ('px', n) or ('um', x) -> round(x / pixel size); None = off
# cellpose: 'diameter' (20 um diameter + percentile normalisation) or 'auto' (cpsam defaults, see README)
# non_neuronal_filter: remove glia/debris by relative Nissl intensity, shape and position (see segment.py)
# posfrac / pf20 / satfrac / contrast / dots: which channels get which per-soma score (see measure.py)
# dot_floor: True = DoG threshold floor of 20/255 (x 257 for 16-bit), False = no floor
# animals: animal -> sections; ref: reference section per animal (orientation); override: manual orientation
# label: animal label in the maps ('{a}' = animal key)
DATASETS = {
    "aldh1a3_calb1": dict(
        title="Aldh1a3 / Slc17a7 RNAscope + Calb1 immunostaining (wild type)",
        raw="260925_wt_Aldh1a3*Slc17a7*Calb1*",
        channels={"Aldh1a3": 0, "Slc17a7": 1, "Calb1": 2},
        nissl=3,
        px_um=20 / 33,
        cellpose="diameter",
        tile_norm=("px", 75),
        non_neuronal_filter=False,
        posfrac=("Aldh1a3", "Slc17a7", "Calb1"),
        pf20=(),
        satfrac=(),
        contrast=(),
        dots=("Aldh1a3", "Slc17a7"),
        dot_floor=True,
        calb1_nucleus=True,
        set="WT",
        label="wild type {a}",
        animals={
            "A1": ["1", "1.2", "1.3"],
            "A2": ["2", "2.2", "2.3", "2.4"],
            "A3": ["3", "3.2", "3.3"],
        },
        ref={"A1": "1.2", "A2": "2.3", "A3": "3.2"},
        override={},
    ),
    "calb1_cr": dict(
        title="Calb1 / calretinin (CR) immunostaining",
        raw="*_20X_*",
        channels={"Calb1": 0, "CR": 1},
        nissl=2,
        px_um=0.442,
        cellpose="auto",
        tile_norm=None,
        non_neuronal_filter=False,
        posfrac=("Calb1", "CR"),
        pf20=("Calb1", "CR"),
        satfrac=(),
        contrast=("Calb1", "CR"),
        dots=(),
        dot_floor=True,
        calb1_nucleus=False,
        set="WT",
        label="{a}",
        animals={"Animal 2": ["2", "2.1"], "Animal 3": ["3.2", "3.3"]},
        ref={"Animal 2": "2", "Animal 3": "3.2"},
        override={"2": "bottom", "2.1": "bottom", "3.2": "top", "3.3": "top"},
    ),
    "cr_vglut1": dict(
        title="Vglut1 (Slc17a7) RNAscope + calretinin (CR) immunostaining (Vglut1cre;Ai14)",
        raw="310825_Vglut1creAi14_VG_*CR*",
        channels={"Vglut1": 0, "CR": 1},
        nissl=2,
        px_um=None,  # pixel size read from the burned-in scale bar
        cellpose="diameter",
        tile_norm=("um", 47),
        non_neuronal_filter=False,
        posfrac=("Vglut1", "CR"),
        pf20=(),
        satfrac=(),
        contrast=(),
        dots=("Vglut1",),
        dot_floor=True,
        calb1_nucleus=False,
        set="WT",
        label="Vglut1cre;Ai14 {a}",
        animals={"Animal 1": ["1", "2", "3"], "Animal 2": ["4", "5"]},
        ref={"Animal 1": "2", "Animal 2": "4"},
        override={},
    ),
    "gsg1l_nxph4": dict(
        title="Gsg1l / Nxph4 RNAscope (PVCre;Ai14)",
        raw="*Gsg1l*Nxph4*.czi",
        channels={"Nxph4": 0, "Gsg1l": 1},
        nissl=2,
        px_um=None,  # from the CZI metadata
        cellpose="diameter",
        tile_norm=("px", 150),
        non_neuronal_filter=False,
        posfrac=(),
        pf20=(),
        satfrac=(),
        contrast=(),
        dots=("Nxph4", "Gsg1l"),
        dot_floor=False,
        calb1_nucleus=False,
        set="PV",
        label="PVCre;Ai14 {a}",
        animals={"A1": ["1.2"], "A2": ["2", "2.2"], "A3": ["3"]},
        ref={"A2": "2"},
        override={},
    ),
    "lmo3_fxyd7": dict(
        title="Lmo3 / Fxyd7 RNAscope (wild type)",
        raw="011225_wt_VG_*Lmo3*Fxyd7*",
        channels={"Fxyd7": 0, "Lmo3": 1},
        nissl=2,
        px_um=0.312,
        cellpose="diameter",
        tile_norm=("px", 150),
        non_neuronal_filter=False,
        posfrac=(),
        pf20=(),
        satfrac=("Fxyd7", "Lmo3"),
        contrast=(),
        dots=("Fxyd7", "Lmo3"),
        dot_floor=True,
        calb1_nucleus=False,
        set="WT",
        label="wild type {a}",
        animals={"A1": ["1.2", "1.3"], "A2": ["2.2", "2.3", "2.4"]},
        ref={"A1": "1.2", "A2": "2.3"},
        override={},
    ),
    "lypd1": dict(
        title="Lypd1 / Slc17a7 RNAscope + Calb1 immunostaining (wild type)",
        raw="111025_wt_VG_*Lypd1*Slc17a7*Calb1*",
        channels={"Slc17a7": 0, "Calb1": 1, "Lypd1": 2},
        nissl=3,
        px_um=0.312,
        cellpose="diameter",
        tile_norm=("px", 150),
        non_neuronal_filter=True,
        posfrac=("Slc17a7", "Calb1", "Lypd1"),
        pf20=(),
        satfrac=(),
        contrast=(),
        dots=("Slc17a7", "Lypd1"),
        dot_floor=True,
        calb1_nucleus=False,
        set="WT",
        label="{a}",
        animals={
            "Animal 1": ["1.3", "1.4"],
            "Animal 2": ["2", "2.2", "2.3"],
            "Animal 3": ["3", "3.2"],
        },
        ref={"Animal 1": "1.4", "Animal 2": "2", "Animal 3": "3"},
        override={},
    ),
    "meis2_gstm2": dict(
        title="Meis2 / Gstm2 RNAscope (PVcre;Ai14)",
        raw="210725_PVcreAi14_VG_Meis2Fluo_Gstm2Cy5_DAPI_20X_*",
        channels={"Gstm2": 0, "Meis2": 1},
        nissl=2,
        px_um={"1": 0.39, "1.2": 0.39, "2": 0.39, "2.2": 0.39, "2.3": 0.312},
        cellpose="diameter",
        tile_norm=("um", 47),
        non_neuronal_filter=True,
        posfrac=("Gstm2", "Meis2"),
        pf20=(),
        satfrac=(),
        contrast=(),
        dots=("Gstm2", "Meis2"),
        dot_floor=True,
        calb1_nucleus=False,
        set="PV",
        label="{a}",
        animals={"Animal 1": ["1", "1.2"], "Animal 2": ["2", "2.2", "2.3"]},
        ref={"Animal 1": "1", "Animal 2": "2"},
        override={"1": "top"},
    ),
    "ptgfr": dict(
        title="Ptgfr RNAscope (wild type)",
        raw="111025_wt_VG_*Ptgfr*",
        channels={"Ptgfr": 0},
        nissl=1,
        px_um=0.312,
        cellpose="diameter",
        tile_norm=("px", 150),
        non_neuronal_filter=False,
        posfrac=(),
        pf20=(),
        satfrac=("Ptgfr",),
        contrast=(),
        dots=("Ptgfr",),
        dot_floor=True,
        calb1_nucleus=False,
        set="WT",
        label="wild type {a}",
        animals={"A1": ["1", "1.2"], "A2": ["2.1", "2.2"], "A3": ["3.2"]},
        ref={"A1": "1.2", "A2": "2.2"},
        override={},
    ),
    "slc2a4_nxph4": dict(
        title="Slc2a4 / Nxph4 / Gstm2 RNAscope (wild type)",
        raw="111025_wt_VG_*Slc2a4*Nxph4*Gstm2*",
        channels={"Nxph4": 0, "Gstm2": 1, "Slc2a4": 2},
        nissl=3,
        px_um=0.312,
        cellpose="diameter",
        tile_norm=("px", 150),
        non_neuronal_filter=False,
        posfrac=(),
        pf20=(),
        satfrac=("Nxph4", "Gstm2", "Slc2a4"),
        contrast=(),
        dots=("Nxph4", "Gstm2", "Slc2a4"),
        dot_floor=True,
        calb1_nucleus=False,
        set="WT",
        label="wild type {a}",
        animals={"A1": ["1.2", "1.3"], "A2": ["2"], "A3": ["3"], "A4": ["4.2"]},
        ref={"A1": "1.2"},
        override={"3": "bottom"},
    ),
}

# ---------------------------------------------------------------- calling thresholds (used in calls.py)
T = dict(
    aldh1a3_calb1=dict(SLC=0.2, ALDH=0.2, CALB=0.5, ALDH_DOTS=5, CALB_LOW=0.2, CALB_NUC=50),
    calb1_cr=dict(CBT=0.5, CRT=0.5, CBC=1.5, DIMF=0.3, DIMC=2.0),
    cr_vglut1=dict(VG=0.2, CRT=0.5),
    gsg1l_nxph4=dict(GSG1L_POS=6, NXPH4_POS=12),
    lmo3_fxyd7=dict(FXYD7_FRAC=0.10, LMO3_POS=5, FXYD7_STRICT_DOTS=5),
    lypd1=dict(SLC=0.2, SLC_DOTS=5, LYP=0.2, CALB=0.5),
    meis2_gstm2=dict(K_MEIS=8, K_GSTM=8),
    ptgfr=dict(POS=5),
    slc2a4_nxph4=dict(POS=12),
)

# ---------------------------------------------------------------- pooled maps (04_spatial_maps.py)
# (image set, call column, display name, file stem, rule)
SUBTYPES = [
    (
        "aldh1a3_calb1",
        "VGN_Aldh1a3_Calb1neg",
        "VGN-Aldh1a3",
        "VGN-Aldh1a3_Calb1-",
        "Aldh1a3 ≥20 % and Slc17a7 ≥20 % of soma ≥50/255; Calb1 IHC <50 % of soma ≥50/255",
    ),
    (
        "aldh1a3_calb1",
        "Slc17a7_only",
        "Slc17a7+ Calb1− Aldh1a3−",
        "Slc17a7+_Calb1-_Aldh1a3-",
        "Slc17a7 ≥20 % of soma ≥50/255; Aldh1a3 <5 puncta; Calb1 IHC <20 % of soma ≥50/255 and nucleus mean <50/255",
    ),
    (
        "calb1_cr",
        "Calb1_CRneg",
        "Calb1+ CR−",
        "Calb1+_CR-",
        "Calb1 IHC bright (≥50 % of soma ≥50/255, soma/surround ≥1.5) or dim (≥30 % of soma ≥20/255, soma/surround ≥2); "
        "CR negative by both the bright (≥50 % ≥50/255) and dim rules; manual review applied",
    ),
    (
        "cr_vglut1",
        "CR_Vglut1",
        "CR+ Vglut1+",
        "CR+_Vglut1+",
        "CR IHC ≥50 % and Vglut1 (Slc17a7) RNAscope ≥20 % of soma ≥50/255; manual review applied",
    ),
    (
        "gsg1l_nxph4",
        "VGN_Gsg1l_excl",
        "VGN-Gsg1l",
        "VGN-Gsg1l_Gsg1l+Nxph4-",
        "Gsg1l ≥6 puncta and Nxph4 <12 puncta (PVCre;Ai14 sections only)",
    ),
    (
        "gsg1l_nxph4",
        "VGN_Nxph4_excl",
        "VGN-Nxph4",
        "VGN-Nxph4_Nxph4+Gsg1l-",
        "Nxph4 ≥12 puncta and Gsg1l <6 puncta (PVCre;Ai14 sections only)",
    ),
    (
        "lmo3_fxyd7",
        "VGN_Fxyd7",
        "VGN-Fxyd7",
        "VGN-Fxyd7",
        "Fxyd7+ (≥10 % of soma ≥200/255) and Lmo3 ≥5 puncta; manual review applied",
    ),
    (
        "lmo3_fxyd7",
        "VGN_Lmo3",
        "VGN-Lmo3",
        "VGN-Lmo3",
        "Lmo3 ≥5 puncta and Fxyd7− (<10 % of soma ≥200/255); cells moved to VGN-Fxyd7 by review removed",
    ),
    (
        "lmo3_fxyd7",
        "VGN_Lmo3_strict",
        "VGN-Lmo3",
        "VGN-Lmo3_strict_Fxyd7below5puncta",
        "VGN-Lmo3 and <5 Fxyd7 puncta",
    ),
    ("lmo3_fxyd7", "Lmo3_pos", "Lmo3+ (all)", "Lmo3+_all", "Lmo3 ≥5 puncta, any Fxyd7"),
    (
        "lypd1",
        "Lypd1_Slc_noCalb",
        "Slc17a7+ Lypd1+ Calb1−",
        "Slc17a7+_Lypd1+_Calb1-",
        "Lypd1 ≥20 % of soma ≥50/255; Slc17a7 ≥20 % of soma ≥50/255 or ≥5 puncta; Calb1 IHC <50 % of soma ≥50/255; manual review applied",
    ),
    (
        "lypd1",
        "Lypd1_pos",
        "Lypd1+ (all)",
        "Lypd1+_all",
        "Lypd1 ≥20 % of soma ≥50/255, any Slc17a7 and Calb1",
    ),
    (
        "meis2_gstm2",
        "VGN_Meis2",
        "VGN-Meis2",
        "VGN-Meis2",
        "Meis2 ≥8 puncta and not VGN-Gstm2; manual review applied",
    ),
    (
        "meis2_gstm2",
        "VGN_Gstm2",
        "VGN-Gstm2",
        "VGN-Gstm2",
        "Gstm2 ≥8 puncta, any Meis2; manual review applied",
    ),
    ("ptgfr", "VGN_Ptgfr", "VGN-Ptgfr", "VGN-Ptgfr", "Ptgfr ≥5 puncta"),
    (
        "slc2a4_nxph4",
        "VGN_Slc2a4",
        "VGN-Slc2a4",
        "VGN-Slc2a4",
        "Slc2a4 ≥12, Nxph4 <12 and Gstm2 <12 puncta; manual review applied",
    ),
]

# animal markers of the by-animal maps: Okabe-Ito colours without blue (visible on the Blues map) + a shape each
STYLE = [
    ("#F0E442", "o", 30),
    ("#D55E00", "D", 24),
    ("#CC79A7", "s", 26),
    ("#000000", "^", 30),
    ("#E69F00", "v", 30),
    ("#009E73", "P", 34),
    ("#FFFFFF", "X", 34),
]
