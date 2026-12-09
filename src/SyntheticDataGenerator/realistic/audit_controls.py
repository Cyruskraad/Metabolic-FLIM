"""Audit a completed controlled FLIM export without importing its generator.

Usage: python audit_controls.py DATASET_ROOT

All listed fields and channel TIFFs are checked. Optional TCSPC cubes are
summed over every bin and pixel. Intentionally invalid inputs are reported
separately and are not treated as valid fields. A JSON summary is printed only
after every applicable check passes; any failure raises an exception.
"""

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy import ndimage
import tifffile


CHANNELS = ("NADH", "FAD")
TOKENS = (
    "A[1]",
    "A[2]",
    "A_Sum",
    "A_rel(0)",
    "A_rel(1)",
    "Average life time",
    "Bkgr_Dec",
    "Bkgr_IRF",
    "Events",
    "I_Sum",
    "Intensity 1",
    "Intensity 2",
    "Shift_IRF",
    "Tau[1]",
    "Tau[2]",
    "Xi^2",
    "tau_Av_Amp",
    "tau_Av_Int",
)
LEVELS = (1.0, 0.5, 0.25, 0.1)
PIXELS_PER_CM = {"high": 25000, "low": 3000}
SHAPES = {"high": (200, 200), "low": (300, 300)}


class AuditError(RuntimeError):
    """The export does not satisfy its documented contract."""


def require(condition, message):
    if not condition:
        raise AuditError(message)


def same(actual, expected, where):
    if not np.array_equal(actual, expected):
        raise AuditError(f"{where}: arrays differ")


def near(actual, expected, where, *, rtol=2e-6, atol=1e-8):
    a, b = np.asarray(actual), np.asarray(expected)
    if a.shape != b.shape or not np.allclose(
        a, b, rtol=rtol, atol=atol, equal_nan=True
    ):
        if a.shape == b.shape and a.size:
            with np.errstate(invalid="ignore"):
                differences = np.abs(a - b)
                finite = differences[np.isfinite(differences)]
                detail = (
                    f"; maximum finite absolute difference {finite.max():.9g}"
                    if finite.size
                    else ""
                )
        else:
            detail = f"; shapes {a.shape} and {b.shape}"
        raise AuditError(f"{where}: values differ{detail}")


def scalar(actual, expected, where, *, rtol=1e-9, atol=1e-9):
    try:
        a, b = float(actual), float(expected)
    except (ValueError, TypeError) as exc:
        raise AuditError(f"{where}: invalid numeric value") from exc
    if math.isnan(a) and math.isnan(b):
        return
    if not (
        math.isfinite(a)
        and math.isfinite(b)
        and math.isclose(a, b, rel_tol=rtol, abs_tol=atol)
    ):
        raise AuditError(f"{where}: {a!r} != {b!r}")


def stream(*parts):
    payload = "|".join(map(str, parts)).encode()
    return int.from_bytes(hashlib.sha256(payload).digest()[:8], "little")


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def check_plan(manifest):
    design = manifest["design"]
    sets = manifest["sets"]
    preset = manifest["preset"]
    require(preset in ("all", "gallery", "dish", "sweep"), "unknown preset")
    expected_sets = (
        {"Gallery", "Dish", "Sweep"} if preset == "all" else {preset.title()}
    )
    require(set(sets) == expected_sets, "manifest sets do not match preset")
    plans = {}
    if "Gallery" in sets:
        plans["Gallery"] = [
            (b, arm, d, 1, 1.0)
            for b, nd in (("high", 2), ("low", 1))
            for arm in ("Ctrl", "PBM")
            for d in range(1, nd + 1)
        ]
    if "Dish" in sets:
        plans["Dish"] = [
            ("low", arm, d, f, 1.0)
            for arm in ("Ctrl", "PBM")
            for d in range(1, int(design["dishes"]) + 1)
            for f in range(1, int(design["fields"]) + 1)
        ]
    if "Sweep" in sets:
        plans["Sweep"] = [
            (b, "Ctrl", 1, i, level)
            for b in ("high", "low")
            for i, level in enumerate(LEVELS, 1)
        ]
    for suite, plan in plans.items():
        records = sets[suite]
        require(len(records) == len(plan), f"{suite}: wrong number of fields")
        dish_offsets = {}
        for i, (rec, (branch, arm, dish, field, level)) in enumerate(
            zip(records, plan), 1
        ):
            where = f"{suite} field {i}"
            label = f"{arm}_{design['condition']}_PD{dish}_{field:02d}"
            require(
                (
                    rec["index"],
                    rec["branch"],
                    rec["arm"],
                    rec["dish"],
                    rec["field"],
                    rec["label"],
                )
                == (i, branch, arm, dish, field, label),
                f"{where}: layout or label mismatch",
            )
            scalar(rec["scale"], level, where + " scale")
            scene_key = "same" if suite == "Sweep" else label
            require(
                rec["scene_seed"] == stream(design["seed"], suite, branch, scene_key),
                where + ": scene seed",
            )
            require(
                rec["count_seed"]
                == stream(design["seed"], suite, branch, label, "counts"),
                where + ": count seed",
            )
            effect = (
                (
                    design["effect_ns"]
                    if suite == "Dish"
                    else design["gallery_effect_ns"]
                )
                if arm == "PBM"
                else 0
            )
            scalar(rec["effect_ns"], effect, where + " effect")
            scalar(
                rec["delta_ns"],
                rec["effect_ns"] + rec["dish_offset_ns"] + rec["field_offset_ns"],
                where + " delta",
            )
            if suite == "Dish":
                key = (arm, dish)
                dish_offsets.setdefault(key, rec["dish_offset_ns"])
                scalar(rec["dish_offset_ns"], dish_offsets[key], where + " dish offset")
            else:
                scalar(rec["dish_offset_ns"], 0, where + " dish offset")
                scalar(rec["field_offset_ns"], 0, where + " field offset")
            wanted_shift = (
                (design["shift_rows"], design["shift_cols"])
                if suite == "Dish" and i == design["shift_field"]
                else (0, 0)
            )
            require(
                (rec["shift_rows"], rec["shift_cols"]) == wanted_shift,
                where + ": unexpected shift",
            )
            gap = (
                design["gap"]
                if suite == "Gallery"
                and branch == "low"
                and arm == "Ctrl"
                and design["layout"] == "spaced"
                else None
            )
            require(rec["gap_px"] == gap, where + ": gap record")
    return plans


def compare_field_csv(path, records):
    rows = read_csv(path)
    require(len(rows) == len(records), f"{path}: field count differs from manifest")
    for row, rec in zip(rows, records):
        require(set(row) == set(rec), f"{path}: field columns differ from manifest")
        for key, value in rec.items():
            where = f"{path} / {rec['label']} / {key}"
            if value is None:
                require(row[key] == "", where + ": expected empty value")
            elif isinstance(value, str):
                require(row[key] == value, where + ": text mismatch")
            elif isinstance(value, int):
                require(int(row[key]) == value, where + ": integer mismatch")
            else:
                scalar(row[key], value, where, rtol=1e-12, atol=1e-12)


def check_layout(root, suite, records, condition):
    base = root / suite
    for branch in ("high", "low"):
        labels = {r["label"] for r in records if r["branch"] == branch}
        sample = (
            base
            / ("HighRes_FLIM" if branch == "high" else "LowRes_FLIM")
            / "Sample_Datasets"
        )
        if branch == "high":
            sample /= condition
        for ch in CHANNELS:
            parent = sample / ch
            found = (
                {p.name for p in parent.iterdir() if p.is_dir()}
                if parent.is_dir()
                else set()
            )
            require(
                found == labels,
                f"{suite}/{branch}/{ch}: sample folders differ from manifest",
            )
        parent = base / "Reference" / branch
        found = (
            {p.name for p in parent.iterdir() if p.is_dir()}
            if parent.is_dir()
            else set()
        )
        require(
            found == labels, f"{suite}/{branch}: reference folders differ from manifest"
        )


def pixel_means(labels, values, mask, n):
    ids = labels[mask]
    count = np.bincount(ids, minlength=n + 1)
    weights = np.bincount(ids, weights=np.asarray(values)[mask], minlength=n + 1)
    return np.divide(weights, count, out=np.full(n + 1, np.nan), where=count > 0)


def verify_geometry(scene, rec, design, base):
    branch, label = rec["branch"], rec["label"]
    where = f"{base.name}/{branch}/{label}"
    labels = scene["labels"]
    require(
        labels.shape == SHAPES[branch] and labels.dtype == np.uint16,
        where + ": label shape or dtype",
    )
    ids = np.unique(labels)
    require(
        ids.size > 1 and ids[0] == 0 and np.array_equal(ids, np.arange(ids[-1] + 1)),
        where + ": labels not contiguous",
    )
    n = int(ids[-1])
    require(rec["cells"] == n, where + ": recorded cell count")
    same(
        tifffile.imread(base / "GroundTruthMasks" / branch / f"{label}_CellLabels.tif"),
        labels,
        where + " cell label TIFF",
    )
    inside = labels > 0
    flags = []
    for key in ("low_photon", "failed_fit"):
        flag = scene[key]
        require(
            flag.dtype == np.bool_ and flag.shape == labels.shape,
            where + f": {key} shape or dtype",
        )
        require(not np.any(flag & ~inside), where + f": {key} outside cells")
        total = np.bincount(labels.ravel(), minlength=n + 1)
        flagged = np.bincount(labels[flag], minlength=n + 1)
        require(
            np.all((flagged[1:] == 0) | (flagged[1:] == total[1:])),
            where + f": {key} is not cellwise",
        )
        flags.append(flag)
    low, failed = flags
    require(not np.any(low & failed), where + ": overlapping QC injections")
    if base.name != "Gallery" or branch != "low":
        require(not np.any(low | failed), where + ": unexpected QC injection")
    if rec["gap_px"] is not None:
        require(
            not np.any((low | failed) & np.isin(labels, (1, 2))),
            where + ": selected pair has injected QC",
        )
        one, two = labels == 1, labels == 2
        require(one.any() and two.any(), where + ": missing gap-pair labels")
        # Pixel-centre gap of g empty columns for the deliberately horizontal pair.
        measured_gap = np.where(two)[1].min() - np.where(one)[1].max() - 1
        require(
            measured_gap == rec["gap_px"],
            where + f": requested gap {rec['gap_px']} != {measured_gap}",
        )

    masks = {"cell": inside}
    tubes = None
    if branch == "high":
        nuc, net = scene["nuclei"], scene["network"]
        require(
            nuc.dtype == np.bool_
            and net.dtype == np.bool_
            and nuc.shape == labels.shape
            and net.shape == labels.shape,
            where + ": invalid compartment masks",
        )
        require(
            not np.any((nuc | net) & ~inside) and not np.any(nuc & net),
            where + ": compartment overlap or outside cell",
        )
        cyto = inside & ~nuc
        for name, mask in (("Nucleus", nuc), ("Cytoplasm", cyto), ("Mito", net)):
            out = tifffile.imread(
                base / "GroundTruthMasks" / branch / f"{label}_{name}Mask.tif"
            )
            same(out, mask.astype(np.uint8) * 255, where + f" {name} TIFF")
        peri, rim = np.zeros_like(cyto), np.zeros_like(cyto)
        for k in range(1, n + 1):
            cell = labels == k
            if np.any(cell & nuc):
                peri |= (
                    cell & cyto & (ndimage.distance_transform_edt(~(cell & nuc)) <= 8)
                )
            rim |= cell & cyto & (ndimage.distance_transform_edt(cell) <= 8)
        masks.update(
            cytoplasm=cyto, nucleus=nuc, mito=net, perinuclear=peri, peripheral=rim
        )
        if "tube_labels" in scene or "centerlines_yx_px" in scene:
            require(
                "tube_labels" in scene and "centerlines_yx_px" in scene,
                where + ": incomplete tube geometry",
            )
            tube, tracks = scene["tube_labels"], scene["centerlines_yx_px"]
            require(
                tube.shape == labels.shape
                and tracks.ndim == 3
                and tracks.shape[1:] == (49, 2),
                where + ": tube array shape",
            )
            same(tube > 0, net, where + " tube/network mask")
            points = np.rint(tracks).astype(int)
            require(
                not points.size
                or (
                    points.min() >= 0
                    and points[..., 0].max() < labels.shape[0]
                    and points[..., 1].max() < labels.shape[1]
                ),
                where + ": centreline outside field",
            )
            if len(tracks):
                expected_ids = np.broadcast_to(
                    np.arange(1, len(tracks) + 1)[:, None], points.shape[:2]
                )
                same(
                    tube[points[..., 0], points[..., 1]],
                    expected_ids,
                    where + " centreline IDs",
                )
                owners = labels[points[:, 0, 0], points[:, 0, 1]]
                require(np.all(owners > 0), where + ": centreline starts outside cells")
                lengths = (
                    np.linalg.norm(np.diff(tracks, axis=1), axis=2).sum(axis=1) * 0.4
                )
                tubes = (
                    np.bincount(owners, minlength=n + 1),
                    np.bincount(owners, weights=lengths, minlength=n + 1),
                )
            else:
                tubes = (np.zeros(n + 1), np.zeros(n + 1))
    return labels, masks, low, failed, tubes


def expected_rates(scene, channel, design, rec, s1):
    raw = scene[channel + "_rate"]
    labels = scene["labels"]
    inside = labels > 0
    low = scene["low_photon"]
    require(np.isfinite(raw).all() and np.all(raw >= 0), channel + ": invalid raw rate")
    if s1:
        rate = np.empty_like(raw, dtype=float)
        if "nuclei" in scene:
            nuc, mito = scene["nuclei"], scene["network"]
            groups = (
                (~inside, 150),
                (nuc, 260),
                (mito, 900),
                (inside & ~(nuc | mito), 380),
            )
        else:
            groups = ((~inside, 200), (inside, 620))
        for mask, target in groups:
            if np.any(mask):
                require(raw[mask].mean() > 0, channel + ": zero raw compartment rate")
                rate[mask] = raw[mask] * target / raw[mask].mean()
    else:
        rate = raw.copy()
        if np.any(low):
            ids = labels[low]
            counts = np.bincount(ids)
            totals = np.bincount(ids, weights=raw[low])
            averages = np.divide(
                totals, counts, out=np.zeros_like(totals), where=counts > 0
            )
            require(np.all(averages[ids] > 0), channel + ": zero low-photon raw rate")
            rate[low] = float(design["low_photons"]) * raw[low] / averages[ids]
        budget = float(design["mean_photons"]) * rate.size - rate[low].sum()
        require(
            budget > 0 and np.any(~low) and rate[~low].sum() > 0,
            channel + ": invalid photon budget",
        )
        rate[~low] *= budget / rate[~low].sum()
    return rate * float(rec["scale"])


def load_maps(folder, label, branch, where):
    expected = {f"{label}_{key}.tiff" for key in TOKENS}
    require(
        {p.name for p in folder.glob("*.tiff")} == expected, where + ": TIFF token set"
    )
    images = {}
    for key in TOKENS:
        path = folder / f"{label}_{key}.tiff"
        with tifffile.TiffFile(path) as tif:
            require(len(tif.pages) == 1, f"{path}: expected one TIFF page")
            page = tif.pages[0]
            require(
                page.shape == SHAPES[branch] and page.dtype == np.dtype("float32"),
                f"{path}: shape or dtype",
            )
            for axis in ("XResolution", "YResolution"):
                num, den = page.tags[axis].value
                scalar(
                    num / den,
                    PIXELS_PER_CM[branch],
                    f"{path}: {axis}",
                    rtol=1e-12,
                    atol=1e-12,
                )
            require(
                int(page.tags["ResolutionUnit"].value) == 3,
                f"{path}: resolution unit is not centimetres",
            )
            image = page.asarray()
        require(np.isfinite(image).all(), f"{path}: non-finite pixels")
        images[key] = image
    return images


def check_channel(scene, images, channel, rec, design, suite):
    where = f"{suite}/{rec['branch']}/{rec['label']}/{channel}"
    shift = (rec["shift_rows"], rec["shift_cols"]) if channel == "FAD" else (0, 0)

    def roll(x):
        return np.roll(x, shift, axis=(0, 1))

    labels = scene["labels"]
    t1, t2 = scene[channel + "_short_ns"], scene[channel + "_long_ns"]
    alpha0 = scene[channel + "_baseline_alpha"]
    require(
        np.isfinite(t1).all()
        and np.isfinite(t2).all()
        and np.all(t1 > 0)
        and np.all(t2 > t1),
        where + ": invalid component lifetimes",
    )
    alpha = (
        alpha0 - rec["delta_ns"] * (labels > 0) / (t2 - t1)
        if channel == "NADH"
        else alpha0
    )
    require(
        np.isfinite(alpha).all() and np.all((alpha >= 0) & (alpha <= 1)),
        where + ": invalid true amplitude",
    )
    near(
        scene[channel + "_true_alpha"],
        alpha,
        where + " specimen-frame alpha",
        rtol=1e-12,
        atol=1e-12,
    )
    tau_truth = alpha * t1 + (1 - alpha) * t2
    near(
        scene[channel + "_true_tau_ns"],
        tau_truth,
        where + " specimen-frame lifetime",
        rtol=1e-12,
        atol=1e-12,
    )
    s1 = suite == "Sweep" and design["sweep_profile"] == "s1"
    rate = expected_rates(scene, channel, design, rec, s1)
    near(
        scene[channel + "_expected_events"],
        roll(rate),
        where + " detector-frame expected events",
        rtol=1e-12,
        atol=1e-9,
    )
    scalar(
        rec[channel + "_expected_mean"],
        rate.mean(),
        where + " manifest expected mean",
        rtol=1e-12,
        atol=1e-9,
    )
    if not s1:
        scalar(
            rate.mean(),
            float(design["mean_photons"]) * rec["scale"],
            where + " photon target",
            rtol=1e-12,
            atol=1e-9,
        )

    # Reproduce the two documented random draws in specimen coordinates,
    # then apply the stated registration exactly once in the forward direction.
    rng = np.random.default_rng(stream(rec["count_seed"], channel))
    counts = rng.poisson(rate)
    short = rng.binomial(counts, np.clip(alpha * t1 / tau_truth, 0, 1))
    events = images["Events"]
    require(
        np.all(events >= 0) and np.all(events == np.floor(events)),
        where + ": non-integer photon counts",
    )
    same(events, roll(counts), where + " seeded Poisson counts")
    same(images["Intensity 1"], roll(short), where + " seeded short counts")
    same(images["Intensity 2"], roll(counts - short), where + " long counts")
    same(images["I_Sum"], events, where + " intensity sum")
    scalar(
        rec[channel + "_observed_mean"],
        events.mean(dtype=float),
        where + " manifest observed mean",
        rtol=1e-12,
        atol=1e-9,
    )
    valid = events > 0
    for token in TOKENS:
        require(
            np.all(images[token][~valid] == 0),
            where + f": {token} is nonzero where Events is zero",
        )
    for token in ("Bkgr_Dec", "Bkgr_IRF", "Shift_IRF"):
        require(np.all(images[token] == 0), where + f": {token} is nonzero")
    # Independently calculate each fit-map identity from replayed integer
    # component counts and unrounded scene lifetimes. Cast the prediction
    # once to the on-disk float32 representation, then compare pixelwise.
    a1 = short * 0.08 / t1
    a2 = (counts - short) * 0.08 / t2
    amplitude = a1 + a2
    fraction = np.divide(a1, amplitude, out=np.zeros_like(a1), where=amplitude > 0)
    amp_lifetime = fraction * t1 + (1 - fraction) * t2
    int_lifetime = (fraction * t1**2 + (1 - fraction) * t2**2) / amp_lifetime
    predictions = {
        "A[1]": a1,
        "A[2]": a2,
        "A_Sum": amplitude,
        "A_rel(0)": fraction,
        "A_rel(1)": 1 - fraction,
        "Tau[1]": t1 * 1e-9,
        "Tau[2]": t2 * 1e-9,
        "Xi^2": scene[channel + "_chi2"],
        "tau_Av_Amp": amp_lifetime * 1e-9,
        "tau_Av_Int": int_lifetime * 1e-9,
        "Average life time": (2.0 + int_lifetime) * 1e-9,
    }
    for token, prediction in predictions.items():
        expected = roll(np.where(counts > 0, prediction, 0).astype(np.float32))
        same(images[token], expected, where + " analytic " + token)
    return rate


def check_decay(path, events, timing, where):
    require(path.is_file(), where + ": missing TCSPC cube")
    with np.load(path, allow_pickle=False) as data:
        require(
            set(data.files) == {"time_ns", "counts"}, where + ": unexpected cube arrays"
        )
        time, cube = data["time_ns"], data["counts"]
        n_bins = int(np.ceil(np.nextafter(timing["period_ns"] / timing["bin_ns"], 0)))
        edges = np.r_[np.arange(n_bins) * timing["bin_ns"], timing["period_ns"]]
        require(
            cube.shape == (*events.shape, n_bins) and cube.dtype == np.uint32,
            where + ": cube shape or dtype",
        )
        near(
            time,
            (edges[1:] + edges[:-1]) / 2,
            where + " bin centers",
            rtol=1e-12,
            atol=1e-12,
        )
        same(cube.sum(axis=2, dtype=np.uint64), events, where + " full cube sums")


def check_cells(rows, scene, rec, masks, tubes, where):
    labels = scene["labels"]
    n = int(labels.max())
    require(len(rows) == n, where + ": cell CSV count")
    by_id = {int(r["cell"]): r for r in rows}
    require(set(by_id) == set(range(1, n + 1)), where + ": cell CSV labels")
    area = np.bincount(labels.ravel(), minlength=n + 1)
    border = set(np.unique(np.r_[labels[0], labels[-1], labels[:, 0], labels[:, -1]]))
    summaries = {}
    for ch in CHANNELS:
        summaries[ch + "_observed_frame_expected_counts"] = pixel_means(
            labels, scene[ch + "_expected_events"], labels > 0, n
        )
        rate = scene[ch + "_expected_events"]
        if ch == "FAD":
            # Sample detector values at each translated specimen coordinate.
            r, c = np.indices(labels.shape)
            rate = rate[
                (r + rec["shift_rows"]) % r.shape[0],
                (c + rec["shift_cols"]) % r.shape[1],
            ]
        summaries[ch + "_specimen_expected_counts"] = pixel_means(
            labels, rate, labels > 0, n
        )
        for kind, mask in masks.items():
            summaries[ch + "_" + kind + "_ns"] = pixel_means(
                labels, scene[ch + "_true_tau_ns"], mask, n
            )
    for k, row in by_id.items():
        w = where + f" cell {k}"
        for key in ("branch", "label", "arm"):
            require(row[key] == str(rec[key]), w + f": {key}")
        for key in ("dish", "field", "scale", "delta_ns"):
            scalar(row[key], rec[key], w + f" {key}")
        scalar(row["area_px"], area[k], w + " area")
        scalar(row["edge"], int(k in border), w + " edge")
        scalar(
            row["low_photon"],
            int(np.any(scene["low_photon"] & (labels == k))),
            w + " low-photon flag",
        )
        scalar(
            row["failed_fit"],
            int(np.any(scene["failed_fit"] & (labels == k))),
            w + " failed-fit flag",
        )
        for key, values in summaries.items():
            scalar(row[key], values[k], w + " " + key, rtol=1e-10, atol=1e-9)
        if tubes is not None:
            scalar(row["tubes"], tubes[0][k], w + " tube count")
            scalar(
                row["placed_um"],
                tubes[1][k],
                w + " centreline length",
                rtol=1e-10,
                atol=1e-9,
            )


def check_negative_fixtures(root, manifest):
    sources = manifest.get("invalid_source")
    if sources is None:
        require(not (root / "Invalid").exists(), "Undeclared Invalid folder")
        return 0
    require(
        set(sources) == {"ScaleMismatch", "MixedUnits"},
        "Unexpected invalid fixture names",
    )
    require(
        {p.name for p in (root / "Invalid").iterdir() if p.is_dir()} == set(sources),
        "Invalid fixture folders differ from manifest",
    )
    checked = 0
    for kind, source in sources.items():
        branch, label = source["branch"], source["label"]
        require(
            branch == ("high" if kind == "ScaleMismatch" else "low"),
            kind + ": wrong source branch",
        )
        require(
            any(
                r["branch"] == branch and r["label"] == label
                for r in manifest["sets"]["Gallery"]
            ),
            kind + ": source is not a Gallery field",
        )
        original = (
            root
            / "Gallery"
            / ("HighRes_FLIM" if branch == "high" else "LowRes_FLIM")
            / "Sample_Datasets"
        )
        if branch == "high":
            original /= manifest["design"]["condition"]
        for channel in CHANNELS:
            source_dir = original / channel / label
            invalid_dir = root / "Invalid" / kind / channel / label
            wanted = {f"{label}_{token}.tiff" for token in TOKENS}
            require(
                {p.name for p in invalid_dir.glob("*.tiff")} == wanted,
                kind + ": invalid TIFF token set",
            )
            for token in TOKENS:
                name = f"{label}_{token}.tiff"
                with (
                    tifffile.TiffFile(source_dir / name) as source_tif,
                    tifffile.TiffFile(invalid_dir / name) as bad_tif,
                ):
                    a, b = source_tif.pages[0], bad_tif.pages[0]
                    require(
                        a.shape == b.shape and a.dtype == b.dtype,
                        kind + ": copied TIFF shape or dtype",
                    )
                    resolution = (
                        20000
                        if kind == "ScaleMismatch" and channel == "FAD"
                        else PIXELS_PER_CM[branch]
                    )
                    for axis in ("XResolution", "YResolution"):
                        num, den = b.tags[axis].value
                        scalar(num / den, resolution, kind + " " + channel + " " + axis)
                    require(
                        int(b.tags["ResolutionUnit"].value) == 3,
                        kind + ": resolution unit",
                    )
                    ref, actual = a.asarray(), b.asarray()
                if kind == "MixedUnits" and channel == "NADH" and token == "tau_Av_Amp":
                    ref = (ref * np.float32(1e9)).astype(np.float32)
                same(actual, ref, kind + "/" + channel + "/" + token)
                checked += 1
    return checked


def audit(root):
    root = Path(root).expanduser().resolve()
    require(root.is_dir(), f"Dataset root not found: {root}")
    require(
        not (root / "SYNTHETIC_INCOMPLETE.txt").exists(),
        f"Incomplete generation: {root}",
    )
    with (root / "SYNTHETIC.json").open(encoding="utf-8") as handle:
        manifest = json.load(handle)
    require(
        manifest.get("schema") == "huvec-controls/1"
        and manifest.get("synthetic") is True,
        "Unexpected or nonsynthetic manifest",
    )
    require(manifest.get("lifetime_storage") == "s", "Unexpected lifetime storage unit")
    plans = check_plan(manifest)
    design = manifest["design"]
    totals = Counter()
    sweep_reference = {}
    for suite in plans:
        records = manifest["sets"][suite]
        base = root / suite
        compare_field_csv(base / "fields.csv", records)
        check_layout(root, suite, records, design["condition"])
        cell_rows = defaultdict(list)
        for row in read_csv(base / "cells.csv"):
            cell_rows[(row["branch"], row["label"])].append(row)
        require(
            set(cell_rows) == {(r["branch"], r["label"]) for r in records},
            f"{suite}: cell CSV field set",
        )
        for rec in records:
            branch, label = rec["branch"], rec["label"]
            where = f"{suite}/{branch}/{label}"
            ref = base / "Reference" / branch / label
            with np.load(ref / "scene.npz", allow_pickle=False) as archive:
                scene = {key: archive[key] for key in archive.files}
            labels, masks, _, _, tubes = verify_geometry(scene, rec, design, base)
            check_cells(cell_rows[(branch, label)], scene, rec, masks, tubes, where)
            if suite == "Sweep":
                invariant = {
                    k: v for k, v in scene.items() if not k.endswith("_expected_events")
                }
                if branch not in sweep_reference:
                    sweep_reference[branch] = invariant
                else:
                    require(
                        set(invariant) == set(sweep_reference[branch]),
                        where + ": sweep keys differ",
                    )
                    for key in invariant:
                        same(
                            invariant[key],
                            sweep_reference[branch][key],
                            where + " fixed sweep " + key,
                        )
            for channel in CHANNELS:
                sample = (
                    base
                    / ("HighRes_FLIM" if branch == "high" else "LowRes_FLIM")
                    / "Sample_Datasets"
                )
                if branch == "high":
                    sample /= design["condition"]
                maps = load_maps(
                    sample / channel / label, label, branch, where + "/" + channel
                )
                check_channel(scene, maps, channel, rec, design, suite)
                decay_path = ref / f"{channel}_tcspc.npz"
                if manifest["decays"]:
                    check_decay(
                        decay_path,
                        maps["Events"],
                        manifest["timing"],
                        where + "/" + channel,
                    )
                    totals["decay_cubes"] += 1
                else:
                    require(not decay_path.exists(), where + ": undeclared TCSPC cube")
                totals["channel_images"] += 1
                totals["tiff_maps"] += len(TOKENS)
            totals["fields"] += 1
            totals["cells"] += int(labels.max())
        totals[suite.lower() + "_fields"] = len(records)
    invalid_count = check_negative_fixtures(root, manifest)
    if invalid_count:
        totals["negative_fixture_tiffs"] = invalid_count
    return {
        "status": "pass",
        "root": str(root),
        "schema": manifest["schema"],
        "preset": manifest["preset"],
        "layout": design["layout"],
        "sweep_profile": design["sweep_profile"],
        "decays": manifest["decays"],
        "negative_fixtures": "audited separately" if invalid_count else "none",
        "numpy_version": np.__version__,
        "seeded_counts_replayed": True,
        "checked": dict(totals),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset_root", type=Path)
    result = audit(parser.parse_args().dataset_root)
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
