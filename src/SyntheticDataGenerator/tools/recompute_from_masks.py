#!/usr/bin/env python3
"""Independent recomputation of per-cell values from exported masks.

Reads a pipeline run's exported label masks (<sample>/<sample>_*Labels/Mask.tif)
and the input fitted-map TIFFs, recomputes selected per-cell values with NumPy,
and compares them with the pipeline's per-cell table exported to CSV.

    python3 -I recompute_from_masks.py lowres  DATASET_ROOT RUN_ROOT CELLS_CSV
    python3 -I recompute_from_masks.py highres DATASET_ROOT RUN_ROOT CELLS_CSV

Definitions (manuscript Table 1): masked means over finite pixels; lifetimes
converted from seconds to ns when stored as ~1e-9; ORR = mean over valid pixels
of NAD(P)H I_Sum / FAD I_Sum (finite inputs, positive denominator); ratio of
sums = sum I_N / sum I_F over the same valid pixels; areas from pixel counts.
Prints the maximum relative difference per column and exits 1 above 1e-9.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile


def stem(label):
    s = re.sub(r"[^0-9A-Za-z_]", "_", label)
    if not s[0].isalpha():
        s = "x" + s
    return s[:63]


def read_map(root, channel, label, token):
    return tifffile.imread(Path(root) / channel / label / f"{label}_{token}.tiff").astype(np.float64)


def to_ns(a):
    pos = a[np.isfinite(a) & (a > 0)]
    return a * 1e9 if pos.size and np.median(pos) < 1e-6 else a


def pixel_size_um(path):
    """Pixel size from the TIFF resolution tags (pixels per centimetre)."""
    with tifffile.TiffFile(path) as tf:
        tags = tf.pages[0].tags
        num, den = tags["XResolution"].value
        unit = tags["ResolutionUnit"].value
    if int(unit) != 3:
        raise ValueError(f"{path}: resolution unit is not centimetre")
    return 1e4 / (num / den)


def rel(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    ok = np.isfinite(a) & np.isfinite(b)
    if not ok.any():
        return np.nan
    return float(np.max(np.abs(a[ok] - b[ok]) / np.maximum(np.abs(b[ok]), 1e-300)))


def main(mode, data_root, run_root, cells_csv):
    cells = pd.read_csv(cells_csv)
    results = {}
    for label in cells["ImageLabel"].unique():
        st = stem(label)
        labels = tifffile.imread(Path(run_root) / st / f"{st}_CellLabels.tif").astype(int)
        tau = to_ns(read_map(data_root, "NADH", label, "tau_Av_Amp"))
        sub = cells[cells["ImageLabel"] == label]
        if mode == "lowres":
            i_n = read_map(data_root, "NADH", label, "I_Sum")
            i_f = read_map(data_root, "FAD", label, "I_Sum")
            for _, row in sub.iterrows():
                k = int(re.search(r"_cell(\d+)$", row["CellID"]).group(1))
                m = labels == k
                t = tau[m]
                valid = np.isfinite(i_n[m]) & np.isfinite(i_f[m]) & (i_f[m] > 0)
                vals = {
                    "TauAvAmp_NADH": t[np.isfinite(t)].mean(),
                    "Area_px": m.sum(),
                    "ORR": (i_n[m][valid] / i_f[m][valid]).mean(),
                    "ORR_RatioOfSums": i_n[m][valid].sum() / i_f[m][valid].sum(),
                }
                for col, v in vals.items():
                    results.setdefault(col, []).append((v, row[col]))
        else:
            px = pixel_size_um(Path(run_root) / st / f"{st}_CellLabels.tif")
            cyto = tifffile.imread(Path(run_root) / st / f"{st}_CytoplasmMask.tif") > 0
            mito = tifffile.imread(Path(run_root) / st / f"{st}_MitoMask.tif") > 0
            for _, row in sub.iterrows():
                k = int(re.search(r"_Cell(\d+)$", row["CellID"]).group(1))
                m = labels == k
                c = tau[m & cyto]
                mi = tau[m & mito]
                vals = {
                    "NADH_Lifetime_Avg_Cyto_ns": c[np.isfinite(c)].mean(),
                    "NADH_Lifetime_Avg_Mito_ns": mi[np.isfinite(mi)].mean() if mi.size else np.nan,
                    "CellArea_um2": m.sum() * px * px,
                    "MitoArea_um2": (m & mito).sum() * px * px,
                }
                for col, v in vals.items():
                    results.setdefault(col, []).append((v, row[col]))
    worst = 0.0
    for col, pairs in results.items():
        mine, theirs = zip(*pairs)
        d = rel(mine, theirs)
        worst = max(worst, d if np.isfinite(d) else 0.0)
        print(f"{col:28s} n={len(pairs):4d} max relative difference {d:.3g}")
    print(f"WORST {worst:.3g}")
    return 0 if worst <= 1e-9 else 1


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:5]))
