"""SymPhoTime 64 fitted-map schema from the local MicroTime 100 HUVEC export."""

from pathlib import Path

import numpy as np
import tifffile as tf

CONDITIONS = ("P6_50P_00h", "P6_50P_18h", "P6_90P_00h", "P6_90P_18h")
CHANNELS = ("NADH", "FAD")
SCALES = {"high": ("HighRes_FLIM", 200, 25000), "low": ("LowRes_FLIM", 300, 3000)}
DESCRIPTIONS = {
    "A[1]": "A[1][a.u.]",
    "A[2]": "A[2][a.u.]",
    "A_Sum": "A_Sum[]",
    "A_rel(0)": "A_rel(0)[]",
    "A_rel(1)": "A_rel(1)[]",
    "Average life time": "Average life time[ns]",
    "Bkgr_Dec": "Bkgr_Dec[a.u.]",
    "Bkgr_IRF": "Bkgr_IRF[a.u.]",
    "Events": "Events[Cnts]",
    "I_Sum": "I_Sum[]",
    "Intensity 1": "Intensity 1[kCnts]",
    "Intensity 2": "Intensity 2[kCnts]",
    "Shift_IRF": "Shift_IRF[a.u.]",
    "Tau[1]": "Tau[1][ns]",
    "Tau[2]": "Tau[2][ns]",
    "Xi^2": "Xi^2[a.u.]",
    "tau_Av_Amp": "tau_Av_Amp[ns]",
    "tau_Av_Int": "tau_Av_Int[ns]",
}
SOFTWARE = "Metabolic-FLIM synthetic Poisson fitted maps v3"
DT_NS = 0.080
PROFILE = Path(__file__).with_name("huvec_v2.npz")
# Equal-mass interiors and finer tails for strongly skewed fitted quantities.
KNOTS = np.array(
    [
        0,
        0.001,
        0.005,
        0.015,
        0.035,
        0.075,
        0.125,
        0.2,
        0.3,
        0.4,
        0.5,
        0.6,
        0.7,
        0.8,
        0.875,
        0.925,
        0.965,
        0.985,
        0.995,
        0.999,
        1,
    ]
)
BANDS = np.array([0, 0.075, 0.175, 0.3, 0.45, 0.60, 0.725, 0.825, 0.90, 0.95, 0.98, 0.995, 1])
RANKS = np.unique(
    np.r_[
        np.linspace(0, 1, 501),
        10.0 ** np.arange(-5.0, -2.0, 0.1),
        1 - 10.0 ** np.arange(-5.0, -2.0, 0.1),
    ]
)
STRATA = 4
PARAMS = (
    "Tau[1]",
    "Tau[2]",
    "A_rel(0)",
    "I_Sum",
    "Xi^2",
    "Bkgr_Dec",
    "Bkgr_IRF",
    "Shift_IRF",
    "Average life time",
)


def sample_root(root, branch, condition):
    base = Path(root) / SCALES[branch][0] / "Sample_Datasets"
    return base / condition if branch == "high" else base


def get_maps(folder):
    return {k: tf.imread(folder / f"{folder.name}_{k}.tiff") for k in DESCRIPTIONS}


def write_maps(folder, maps, branch):
    folder.mkdir(parents=True, exist_ok=False)
    res = SCALES[branch][2]
    for token, desc in DESCRIPTIONS.items():
        tf.imwrite(
            folder / f"{folder.name}_{token}.tiff",
            np.asarray(maps[token], dtype="<f4"),
            byteorder="<",
            photometric="minisblack",
            metadata=None,
            description=desc,
            software=SOFTWARE,
            resolution=(res, res),
            resolutionunit="CENTIMETER",
            rowsperstrip=maps[token].shape[0],
            compression=None,
            datetime=False,
            extratags=[
                (254, "I", 1, 0, False),
                (286, "2I", 1, (0, 1), False),
                (287, "2I", 1, (0, 1), False),
            ],
        )
