"""Score the MATLAB outputs against latent controls, preserving empty fields."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image
from scipy import stats


def read_image(path):
    with Image.open(path) as image:
        return np.array(image)


def matches(ref, pred):
    """One-to-one decreasing IoU matching at 0.5, including unmatched references."""
    a = ref.astype(np.int64)
    b = pred.astype(np.int64)
    if a.shape != b.shape or min(a.min(), b.min()) < 0:
        raise ValueError("Incompatible label images")
    area, other = np.bincount(a.ravel()), np.bincount(b.ravel())
    mask = (a > 0) & (b > 0)
    both, n = np.unique(np.column_stack([a[mask], b[mask]]), axis=0, return_counts=True)
    iou = n / (area[both[:, 0]] + other[both[:, 1]] - n)
    seen = set()
    out = {}
    for k in np.argsort(-iou, kind="stable"):
        r, p = both[k]
        if iou[k] < 0.5:
            break
        if r in out or p in seen:
            continue
        out[r] = (p, iou[k])
        seen.add(p)
    return out, int(np.count_nonzero(other[1:]))


MEASURES = {
    "cell": "TauAvAmp_NADH",
    "cytoplasm": "NADH_Lifetime_Avg_Cyto_ns",
    "mito": "NADH_Lifetime_Avg_Mito_ns",
    "perinuclear": "NADH_Perinuclear_lifetime_ns",
    "peripheral": "NADH_Peripheral_lifetime_ns",
}


def score_fields(suite, runs):
    summary = pd.read_csv(runs / "run_summary.csv")
    required = {"Dish_low_reference"} | {
        f"{group}_{branch}_{route}"
        for group in ("Gallery", "Sweep")
        for branch in ("high", "low")
        for route in ("reference", "classical")
    }
    if summary.Route.eq("ai").any():
        required.update({"Gallery_high_ai", "Gallery_low_ai"})
    keys = summary.Scenario + "_" + summary.Scale + "_" + summary.Route
    if (
        set(summary.Name) != required
        or len(summary) != len(required)
        or not keys.eq(summary.Name).all()
        or not summary.Status.eq("completed").all()
    ):
        raise ValueError("Incomplete MATLAB run")
    fields, rows = [], []
    for job in summary.itertuples():
        group, branch, route = job.Scenario, job.Scale, job.Route
        run = runs / job.Name
        raw = pd.read_csv(run / "SingleCellTable.csv")
        measured = raw.set_index(["image_name", "mask_label"], verify_integrity=True)
        truth = pd.read_csv(suite / group / "cells.csv")
        for label, cells in truth[truth.branch == branch].groupby("label", sort=False):
            base = suite / group / "GroundTruthMasks" / branch
            ref = read_image(base / f"{label}_CellLabels.tif")
            pred = read_image(run / label / f"{label}_CellLabels.tif")
            if route == "reference":
                masks = ["CellLabels"] + (
                    []
                    if branch == "low"
                    else ["MitoMask", "NucleusMask", "CytoplasmMask"]
                )
                for token in masks:
                    f = f"{label}_{token}.tif"
                    a, b = read_image(base / f), read_image(run / label / f)
                    if token != "CellLabels":
                        a, b = a > 0, b > 0
                    if not np.array_equal(a, b):
                        raise ValueError(f"Reference mask mismatch in {job.Name} / {f}")
            pairs, npred = matches(ref, pred)
            nref = len(cells)
            if nref != np.count_nonzero(np.unique(ref)):
                raise ValueError("Truth label count mismatch")
            common = dict(
                scenario=group,
                branch=branch,
                route=route,
                label=label,
                scale=cells.scale.iloc[0],
            )
            fields.append(
                dict(
                    **common,
                    n_reference=nref,
                    n_predicted=npred,
                    n_matched=len(pairs),
                    f1=2 * len(pairs) / (nref + npred),
                    median_iou=np.median([v for _, v in pairs.values()])
                    if pairs
                    else np.nan,
                )
            )
            for record in cells.to_dict("records"):
                k = record["cell"]
                pred_id, iou = pairs.get(k, (0, np.nan))
                row = {
                    **record,
                    **common,
                    "predicted": pred_id,
                    "iou": iou,
                    "measured": False,
                }
                if (label, pred_id) in measured.index:
                    m = measured.loc[(label, pred_id)]
                    row["measured"] = True
                    for key in (
                        "qc_flagged",
                        "NADH_X2",
                        "FAD_X2",
                        "MitoNetworkLength_um",
                        "MitoFragmentCount",
                        "touches_image_border",
                        "CellArea_um2",
                    ):
                        row[key] = m.get(key, np.nan)
                    for region, col in MEASURES.items():
                        target = record.get(f"NADH_{region}_ns", np.nan)
                        value = m.get(col, np.nan)
                        row[region + "_observed_ns"] = value
                        row[region + "_error_ps"] = 1000 * (value - target)
                    # The standard high-resolution export only reports FAD for
                    # the cytoplasmic and mitochondrial compartments.
                    for region, col in (
                        ("cell", "TauAvAmp_FAD"),
                        ("cytoplasm", "FAD_Lifetime_Avg_Cyto_ns"),
                        ("mito", "FAD_Lifetime_Avg_Mito_ns"),
                    ):
                        target = record.get(f"FAD_{region}_ns", np.nan)
                        value = m.get(col, np.nan)
                        row[f"FAD_{region}_observed_ns"] = value
                        row[f"FAD_{region}_error_ps"] = 1000 * (value - target)
                rows.append(row)
    return pd.DataFrame(fields), pd.DataFrame(rows)


def dish_outputs(suite, runs):
    run = runs / "Dish_low_reference"
    results = pd.read_csv(run / "AcquisitionAwareStatistics.csv")
    primary = results[results.Variable.eq("TauAvAmp_NADH")]
    if len(primary) != 1:
        raise ValueError("Expected one NAD(P)H dish contrast")
    row = primary.iloc[0]
    fields = pd.read_csv(suite / "Dish" / "fields.csv")
    reg = pd.read_csv(run / "ChannelRegistrationQC.csv")
    if set(fields.label) != set(reg.ImageLabel):
        raise ValueError("Registration results do not cover the dish design")
    fields = fields.merge(
        reg, left_on="label", right_on="ImageLabel", validate="one_to_one", how="left"
    )
    t = pd.read_csv(run / "SingleCellTable.csv")
    med = t.groupby("image_name")["TauAvAmp_NADH"].median()
    if set(med.index) != set(fields.label) or med.isna().any():
        raise ValueError("Missing dish field medians")
    fields["field_median_ns"] = fields.label.map(med)
    fields["dish_mean_ns"] = fields.groupby(["arm", "dish"]).field_median_ns.transform(
        "mean"
    )
    values = fields.groupby(["arm", "dish"]).field_median_ns.mean()
    if min(len(values.loc["PBM"]), len(values.loc["Ctrl"])) >= 2:
        contrast = stats.ttest_ind(
            values.loc["PBM"], values.loc["Ctrl"], equal_var=True
        )
        ci = contrast.confidence_interval()
        calc = [
            values.loc["PBM"].mean() - values.loc["Ctrl"].mean(),
            ci.low,
            ci.high,
            contrast.df,
        ]
        np.testing.assert_allclose(
            calc,
            [row.DishEstimate, row.DishCILower, row.DishCIUpper, row.DishDF],
            rtol=0,
            atol=1e-8,
        )
    return primary, fields


def score(suite, runs, out):
    fields, cells = score_fields(suite, runs)
    primary, registration = dish_outputs(suite, runs)
    qc = cells.query(
        "scenario=='Gallery' and branch=='low' and route=='reference'"
    ).copy()
    if not qc.measured.all():
        raise ValueError("Missing measured reference cells for QC")
    qc["injected"] = qc.low_photon.astype(bool) | qc.failed_fit.astype(bool)
    qc["flagged"] = qc.qc_flagged.eq(1)
    qc["xi_failed"] = qc[["NADH_X2", "FAD_X2"]].max(axis=1).ge(3)
    summary = dict(
        analysis_jobs=int(len(pd.read_csv(runs / "run_summary.csv"))),
        qc_reference_cells=len(qc),
        low_cells=int(qc.low_photon.sum()),
        failed_cells=int(qc.failed_fit.sum()),
        flagged=int(qc.flagged.sum()),
        false_positive=int((~qc.injected & qc.flagged).sum()),
        false_negative=int((qc.injected & ~qc.flagged).sum()),
        registration_determined=int(registration.Determined.eq(1).sum()),
        registration_total=len(registration),
        registration_max_error_px=float(
            np.hypot(
                registration.shift_cols - registration.ShiftX_px,
                registration.shift_rows - registration.ShiftY_px,
            ).max()
        ),
    )
    out.mkdir(parents=True, exist_ok=False)
    for name, table in [
        ("field_scores", fields),
        ("cell_scores", cells),
        ("qc", qc),
        ("dish_statistics", primary),
        ("registration", registration),
    ]:
        table.to_csv(out / f"{name}.csv", index=False)
    if (runs / "Closing").exists():
        report = pd.read_csv(runs / "Closing" / "summary.csv")
        report.drop(columns=["pipelineDir", "eventsPath", "referencePath"]).to_csv(
            out / "closing.csv", index=False
        )
    if (runs / "preflight.csv").is_file():
        pd.read_csv(runs / "preflight.csv").to_csv(out / "preflight.csv", index=False)
    (out / "summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )
    return summary


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("suite", "runs", "out"):
        cli.add_argument(name, type=Path)
    print(json.dumps(score(**vars(cli.parse_args())), indent=2))
