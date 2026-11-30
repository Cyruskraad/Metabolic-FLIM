#!/usr/bin/env python3
"""Verify two locally supplied FLIM examples without running MATLAB.

Requires Python 3, NumPy, and tifffile. It checks the local sample manifest,
SHA-256 hashes, paired-channel token contracts, TIFF dimensions/calibration,
finite pixel data, lifetime-unit ranges, and a few fixed pixel-level summaries.
This does not execute MATLAB segmentation, per-cell metrics, statistics, or the
MATLAB run manifest; see the project README for the authoritative MATLAB runs.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import tifffile


HERE = Path(__file__).resolve().parent
DATA_ROOT = HERE / "private_figure_example_dataset"
MANIFEST = DATA_ROOT / "sample_manifest.csv"

LOW_TOKENS = {
    "Events", "I_Sum", "A_rel(0)", "A_rel(1)", "Tau[1]", "Tau[2]",
    "tau_Av_Int", "tau_Av_Amp", "Xi^2",
}
HIGH_CORE_TOKENS = {"Events", "I_Sum", "A_rel(0)", "A_rel(1)", "tau_Av_Amp"}
HIGH_AUXILIARY_TOKENS = {"Tau[1]", "Tau[2]", "tau_Av_Int", "Xi^2"}
LIFETIME_TOKENS = {"Tau[1]", "Tau[2]", "tau_Av_Int", "tau_Av_Amp"}
EXPECTED = {
    "lowres": {
        "root": "lowres",
        "label": "PBM-PD2-50%-18h_5",
        "historical_label": "PBM-PD2-50%-20h_5",
        "shape": (300, 300),
        "pixel_um": 10_000 / 3000,
        "tokens": LOW_TOKENS,
        "consumed_tokens": LOW_TOKENS,
    },
    "highres_50P_18h": {
        "root": "highres_50P_18h",
        "label": "HUVEC_PBM2",
        "historical_label": "HUVEC_PBM2",
        "shape": (200, 200),
        "pixel_um": 10_000 / 25000,
        "tokens": HIGH_CORE_TOKENS | HIGH_AUXILIARY_TOKENS,
        "consumed_tokens": HIGH_CORE_TOKENS,
    },
}


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def resolution_value(page: tifffile.TiffPage, name: str) -> float:
    tag = page.tags.get(name)
    require(tag is not None, f"Missing TIFF {name} tag")
    value = tag.value
    if isinstance(value, (tuple, list)):
        require(len(value) == 2 and value[1] != 0, f"Invalid TIFF {name}: {value}")
        return float(value[0]) / float(value[1])
    return float(value)


def pixel_size_um(page: tifffile.TiffPage) -> tuple[float, float]:
    unit_tag = page.tags.get("ResolutionUnit")
    require(unit_tag is not None, "Missing TIFF ResolutionUnit tag")
    unit_value = getattr(unit_tag.value, "value", unit_tag.value)
    unit_name = str(unit_tag.value).lower()
    if unit_value == 3 or "centimeter" in unit_name:
        um_per_unit = 10_000.0
    elif unit_value == 2 or "inch" in unit_name:
        um_per_unit = 25_400.0
    else:
        raise AssertionError(f"TIFF resolution unit is not physical: {unit_tag.value}")
    x_size = um_per_unit / resolution_value(page, "XResolution")
    y_size = um_per_unit / resolution_value(page, "YResolution")
    return x_size, y_size


def image_stats(path: Path) -> tuple[np.ndarray, dict[str, float | int]]:
    array = tifffile.imread(path)
    require(array.ndim == 2, f"Expected a 2-D TIFF: {path.name}")
    require(np.issubdtype(array.dtype, np.number), f"Non-numeric TIFF: {path.name}")
    require(np.isfinite(array).all(), f"Non-finite pixels in {path.name}")
    values = array.astype(np.float64, copy=False)
    require((values >= 0).all(), f"Negative pixels in {path.name}")
    return array, {
        "finite_pixels": int(values.size),
        "min": float(values.min()),
        "median": float(np.median(values)),
        "max": float(values.max()),
    }


def main() -> None:
    require(MANIFEST.is_file(), f"Sample manifest not found: {MANIFEST}")
    # Compare against a separate, trusted reference stored with the private inputs.
    ref_path = DATA_ROOT / "expected_medians.json"
    require(ref_path.is_file(), f"Local reference file required: {ref_path}")
    reference = json.loads(ref_path.read_text(encoding="utf-8"))
    require(set(reference) == set(EXPECTED), "Unexpected reference branches")
    for branch, values in reference.items():
        pixels = values["pixel_medians"]
        require(set(pixels) == {"NADH", "FAD"}, "Reference must cover both channels")
        for channel in pixels.values():
            require(set(channel) == {"Events", "I_Sum", "tau_Av_Amp"},
                    "Reference must contain all three pixel medians")
    with MANIFEST.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    require(len(rows) == 36, f"Expected 36 manifest entries, found {len(rows)}")
    require(not any("source_path" in row for row in rows),
            "Manifest must not contain private absolute source paths")

    by_branch_channel: dict[tuple[str, str], list[dict[str, str]]] = {}
    seen_paths: set[str] = set()
    checked_hashes = 0
    for row in rows:
        branch = row["source_run"]
        require(branch in EXPECTED, f"Unexpected manifest source run: {branch}")
        rel = row["archive_relative_path"]
        require(rel not in seen_paths, f"Duplicate archive path: {rel}")
        seen_paths.add(rel)
        path = DATA_ROOT / rel
        require(path.is_file(), f"Sample TIFF missing: {rel}")
        require(path.stat().st_size == int(row["source_bytes"]),
                f"Byte count mismatch: {rel}")
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        require(digest == row["source_sha256"], f"SHA-256 mismatch: {rel}")
        checked_hashes += 1
        by_branch_channel.setdefault((branch, row["channel"]), []).append(row)

    report: dict[str, object] = {
        "status": "PASS",
        "scope": "independent sample-file verification; MATLAB pipeline not executed",
        "manifest_entries": len(rows),
        "sha256_verified": checked_hashes,
        "branches": {},
        "not_executed": [
            "MATLAB preflightFlimAnalysis/runFlimAnalysis and RunManifest creation",
            "Cellpose/U-Net segmentation and segmentation provenance",
            "per-cell or per-field biological metrics and statistical analysis",
        ],
    }

    for branch, expected in EXPECTED.items():
        branch_summary: dict[str, object] = {
            "sample_label": expected["label"],
            "recorded_label": expected["historical_label"],
            "shape_px": list(expected["shape"]),
            "calibrated_pixel_um": expected["pixel_um"],
            "channels": {},
        }
        intensity_maps: dict[str, np.ndarray] = {}
        for channel in ("NADH", "FAD"):
            channel_rows = by_branch_channel.get((branch, channel), [])
            token_rows = {row["token"]: row for row in channel_rows}
            require(len(token_rows) == len(channel_rows),
                    f"Duplicate token for {branch}/{channel}")
            require(set(token_rows) == expected["tokens"],
                    f"Token set mismatch for {branch}/{channel}: {sorted(token_rows)}")
            channel_dir = DATA_ROOT / expected["root"] / channel
            sample_dirs = [entry for entry in channel_dir.iterdir() if entry.is_dir()]
            require(len(sample_dirs) == 1 and sample_dirs[0].name == expected["label"],
                    f"Unexpected sample directory under {channel_dir}")

            images: dict[str, np.ndarray] = {}
            for token, row in token_rows.items():
                require(row["canonical_sample_label"] == expected["label"],
                        f"Incorrect canonical label for {branch}/{channel}/{token}")
                require(row["recorded_sample_label"] == expected["historical_label"],
                        f"Incorrect recorded label for {branch}/{channel}/{token}")
                consumed = row["consumed_by_frozen_run"].lower() == "true"
                require(consumed == (token in expected["consumed_tokens"]),
                        f"Unexpected frozen-run consumed flag for {branch}/{channel}/{token}")
                path = DATA_ROOT / row["archive_relative_path"]
                with tifffile.TiffFile(path) as tif:
                    require(len(tif.pages) == 1, f"Expected single-page TIFF: {path.name}")
                    page = tif.pages[0]
                    require(tuple(page.shape) == expected["shape"],
                            f"Wrong TIFF grid for {path.name}: {page.shape}")
                    require((page.dtype == np.dtype("float32")),
                            f"Expected float32 TIFF pixels: {path.name} ({page.dtype})")
                    x_um, y_um = pixel_size_um(page)
                    require(math.isclose(x_um, expected["pixel_um"], rel_tol=1e-10),
                            f"X calibration mismatch for {path.name}: {x_um}")
                    require(math.isclose(y_um, expected["pixel_um"], rel_tol=1e-10),
                            f"Y calibration mismatch for {path.name}: {y_um}")
                array, _ = image_stats(path)
                images[token] = array
            intensity_maps[channel] = images["I_Sum"].astype(np.float64)

            fraction_sum = images["A_rel(0)"].astype(np.float64) + images["A_rel(1)"].astype(np.float64)
            max_fraction_error = float(np.max(np.abs(fraction_sum - 1.0)))
            require(max_fraction_error <= 5e-7,
                    f"Fitted amplitude fractions do not sum to one: {branch}/{channel}")

            lifetime_medians_ns: dict[str, float] = {}
            for token in LIFETIME_TOKENS & set(images):
                values = images[token].astype(np.float64, copy=False)
                positive = values[np.isfinite(values) & (values > 0)]
                require(positive.size > 0, f"No positive lifetime support: {branch}/{channel}/{token}")
                raw_median = float(np.median(positive))
                if raw_median <= 1e-6:
                    unit, factor = "seconds", 1e9
                elif 1e-3 <= raw_median <= 1e3:
                    unit, factor = "nanoseconds", 1.0
                else:
                    raise AssertionError(
                        f"Lifetime median is outside the pipeline's auto-unit ranges: "
                        f"{branch}/{channel}/{token}={raw_median}"
                    )
                require(unit == "seconds", f"Unexpected lifetime unit for {branch}/{channel}/{token}: {unit}")
                lifetime_medians_ns[token] = float(np.median(positive) * factor)

            channel_medians: dict[str, float] = {}
            for token, expected_median in reference[branch]["pixel_medians"][channel].items():
                actual_median = float(np.median(images[token]))
                require(math.isclose(actual_median, expected_median,
                                     rel_tol=2e-6, abs_tol=1e-12),
                        f"Pixel median changed for {branch}/{channel}/{token}: {actual_median}")
                channel_medians[token] = actual_median
            branch_summary["channels"][channel] = {
                "tokens": sorted(token_rows),
                "files": len(token_rows),
                "consumed_tokens": sorted(expected["consumed_tokens"]),
                "auxiliary_tokens": sorted(expected["tokens"] - expected["consumed_tokens"]),
                "pixel_medians": channel_medians,
                "tau_Av_Amp_median_ns": lifetime_medians_ns["tau_Av_Amp"],
                "all_lifetime_tokens_resolve_to": "seconds",
                "A_rel_fraction_sum_max_abs_error": max_fraction_error,
                "event_min_max": [float(images["Events"].min()), float(images["Events"].max())],
            }
        nadh_intensity = intensity_maps["NADH"]
        fad_intensity = intensity_maps["FAD"]
        supported = np.isfinite(nadh_intensity) & np.isfinite(fad_intensity) & (fad_intensity > 0)
        require(supported.any(), f"No supported ORR pixels for {branch}")
        orr_median = float(np.median(nadh_intensity[supported] / fad_intensity[supported]))
        require(math.isclose(orr_median, reference[branch]["orr_pixel_median"], rel_tol=2e-6),
                f"Pixelwise NAD(P)H/FAD ORR changed for {branch}: {orr_median}")
        branch_summary["pixelwise_orr"] = {
            "formula": "NAD(P)H I_Sum / FAD I_Sum", "median": orr_median,
            "scope": "full input grid; not a segmented-cell measurement",
        }
        report["branches"][branch] = branch_summary

    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
