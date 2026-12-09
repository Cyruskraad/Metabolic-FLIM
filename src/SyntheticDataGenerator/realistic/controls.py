"""Opt-in calibrated controls for the paired metabolic FLIM generator."""

import argparse
import csv
from dataclasses import asdict, fields
import hashlib
import json
from pathlib import Path
import shutil

import numpy as np
from scipy import ndimage as ndi
import tifffile as tf

from controlled_model import Design, geometry, expose
from generate import load_profile, write_decay
from schema import CHANNELS, CONDITIONS, PROFILE, sample_root, write_maps


LEVELS = (1.0, 0.5, 0.25, 0.1)
SUITES = ("Gallery", "Dish", "Sweep")


def stream(seed, *parts):
    """Keyed streams keep an intervention independent of scene selection."""
    payload = "|".join(map(str, (seed, *parts))).encode()
    return int.from_bytes(hashlib.sha256(payload).digest()[:8], "little")


def plan(name, d):
    if name == "Gallery":
        for branch, dishes in (("high", 2), ("low", 1)):
            for arm in ("Ctrl", "PBM"):
                for dish in range(1, dishes + 1):
                    yield branch, arm, dish, 1, 1.0, 0.0, 0.0
    elif name == "Dish":
        for arm in ("Ctrl", "PBM"):
            for dish in range(1, d.dishes + 1):
                u = np.random.default_rng(stream(d.seed, "dish", arm, dish)).normal(
                    0, d.dish_sd_ns
                )
                for field in range(1, d.fields + 1):
                    v = np.random.default_rng(
                        stream(d.seed, "field", arm, dish, field)
                    ).normal(0, d.field_sd_ns)
                    yield "low", arm, dish, field, 1.0, u, v
    elif name == "Sweep":
        for branch in ("high", "low"):
            for field, level in enumerate(LEVELS, 1):
                yield branch, "Ctrl", 1, field, level, 0.0, 0.0
    else:
        raise ValueError("Unknown control set")


def masked_means(labels, values, keep):
    keys = labels[keep]
    n = int(labels.max()) + 1
    weights = np.bincount(keys, weights=values[keep], minlength=n)
    counts = np.bincount(keys, minlength=n)
    return np.divide(
        weights,
        counts,
        out=np.full(n, np.nan),
        where=counts > 0,
    )


def cell_rows(scene, truth, rec):
    labels = scene["labels"]
    n = int(labels.max())
    ids = np.arange(1, n + 1)
    inside = labels > 0
    masks = {"cell": inside}
    if "nuclei" in scene:
        nuc = scene["nuclei"]
        cyto = inside & ~nuc
        # Match MATLAB round(3 um / 0.4 um) = 8, independent bands.
        peri = np.zeros_like(cyto)
        rim = np.zeros_like(cyto)
        for k in ids:
            cell = labels == k
            if (cell & nuc).any():
                peri |= cell & cyto & (ndi.distance_transform_edt(~(cell & nuc)) <= 8)
            rim |= cell & cyto & (ndi.distance_transform_edt(cell) <= 8)
        masks.update(
            cytoplasm=cyto,
            nucleus=nuc,
            mito=scene["network"],
            perinuclear=peri,
            peripheral=rim,
        )
    data = {
        "area_px": np.bincount(labels.ravel()),
        "low_photon": ndi.maximum(
            scene["low_photon"].astype(int), labels, range(n + 1)
        ),
        "failed_fit": ndi.maximum(
            scene["failed_fit"].astype(int), labels, range(n + 1)
        ),
    }
    edge = np.unique(np.r_[labels[[0, -1]].ravel(), labels[:, [0, -1]].ravel()])
    data["edge"] = np.isin(np.arange(n + 1), edge).astype(int)
    for ch in CHANNELS:
        rate = truth[ch + "_expected_events"]
        data[ch + "_observed_frame_expected_counts"] = masked_means(
            labels, rate, inside
        )
        if ch == "FAD":
            rate = np.roll(rate, (-rec["shift_rows"], -rec["shift_cols"]), axis=(0, 1))
        data[ch + "_specimen_expected_counts"] = masked_means(labels, rate, inside)
        for key, mask in masks.items():
            data[ch + "_" + key + "_ns"] = masked_means(
                labels, truth[ch + "_true_tau_ns"], mask
            )
    if "tube_labels" in scene:
        paths = scene["centerlines_yx_px"]
        length = np.linalg.norm(np.diff(paths, axis=1), axis=2).sum(axis=1) * 0.4
        owners = labels[tuple(np.rint(paths[:, 0]).astype(int).T)]
        data["tubes"] = np.bincount(owners, minlength=n + 1)
        data["placed_um"] = np.bincount(owners, weights=length, minlength=n + 1)
    for k in ids:
        row = {
            key: rec[key]
            for key in ("branch", "label", "arm", "dish", "field", "scale", "delta_ns")
        }
        row["cell"] = int(k)
        row.update({key: values[k] for key, values in data.items()})
        yield row


def write_csv(path, rows):
    names = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=names, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def write_reference(folder, scene, truth, rec):
    branch, label = rec["branch"], rec["label"]
    ref = folder / "Reference" / branch / label
    ref.mkdir(parents=True, exist_ok=False)
    np.savez_compressed(ref / "scene.npz", **scene, **truth)
    masks = folder / "GroundTruthMasks" / branch
    masks.mkdir(exist_ok=True, parents=True)
    tf.imwrite(masks / f"{label}_CellLabels.tif", scene["labels"], metadata=None)
    if branch == "high":
        for key, x in (
            ("Nucleus", scene["nuclei"]),
            ("Cytoplasm", (scene["labels"] > 0) & ~scene["nuclei"]),
            ("Mito", scene["network"]),
        ):
            tf.imwrite(
                masks / f"{label}_{key}Mask.tif", x.astype("u1") * 255, metadata=None
            )
    return ref


def build_set(folder, name, d, profile, decays):
    rows, records = [], []
    previous = None
    for index, (branch, arm, dish, field, level, u, v) in enumerate(plan(name, d), 1):
        label = f"{arm}_{d.condition}_PD{dish}_{field:02d}"
        scene_seed = stream(d.seed, name, branch, "same" if name == "Sweep" else label)
        count_seed = stream(d.seed, name, branch, label, "counts")
        is_gallery = name == "Gallery"
        closing = (
            is_gallery and branch == "low" and arm == "Ctrl" and d.layout == "spaced"
        )
        if scene_seed != previous:
            scene, source = geometry(
                profile,
                branch,
                d,
                scene_seed,
                edge=is_gallery and arm == "Ctrl" and dish == 2,
                closing=closing,
                qc=is_gallery and branch == "low",
            )
            previous = scene_seed
        shift = (
            (d.shift_rows, d.shift_cols)
            if name == "Dish" and index == d.shift_field
            else (0, 0)
        )
        effect = (
            (d.effect_ns if name == "Dish" else d.gallery_effect_ns)
            if arm == "PBM"
            else 0.0
        )
        delta = effect + u + v
        rec = dict(
            index=index,
            branch=branch,
            label=label,
            arm=arm,
            dish=dish,
            field=field,
            scale=level,
            scene_seed=scene_seed,
            count_seed=count_seed,
            **source,
            effect_ns=effect,
            dish_offset_ns=u,
            field_offset_ns=v,
            delta_ns=delta,
            shift_rows=shift[0],
            shift_cols=shift[1],
            cells=int(scene["labels"].max()),
            gap_px=d.gap if closing else None,
        )
        images, truth = {}, {}
        for ch in CHANNELS:
            m, t = expose(
                scene,
                ch,
                d,
                stream(count_seed, ch),
                delta,
                level,
                name == "Sweep" and d.sweep_profile == "s1",
                shift if ch == "FAD" else (0, 0),
            )
            truth.update(t)
            images[ch] = m
            rec[ch + "_expected_mean"] = float(t[ch + "_expected_events"].mean())
            rec[ch + "_observed_mean"] = float(m["Events"].mean(dtype=float))
        ref = write_reference(folder, scene, truth, rec)
        for ch, m in images.items():
            write_maps(sample_root(folder, branch, d.condition) / ch / label, m, branch)
            if decays:
                write_decay(
                    ref / f"{ch}_tcspc.npz",
                    m,
                    ch,
                    stream(count_seed, ch, "decay"),
                    component_counts=True,
                )
        rows.extend(cell_rows(scene, truth, rec))
        records.append(rec)
    write_csv(folder / "cells.csv", rows)
    write_csv(folder / "fields.csv", records)
    return records


def negative_inputs(root, condition):
    """Make isolated single-field invalid copies, preserving every valid file."""
    sources = {}
    for name, branch in (("ScaleMismatch", "high"), ("MixedUnits", "low")):
        base = sample_root(root / "Gallery", branch, condition)
        field = sorted((base / "NADH").iterdir())[0].name
        sources[name] = dict(branch=branch, label=field)
        copy = root / "Invalid" / name
        for ch in CHANNELS:
            shutil.copytree(base / ch / field, copy / ch / field)
        if name == "ScaleMismatch":
            for path in (copy / "FAD" / field).glob("*.tiff"):
                with tf.TiffFile(path, mode="r+") as tif:
                    for key in ("XResolution", "YResolution"):
                        tif.pages[0].tags[key].overwrite((20000, 1))
        else:
            path = copy / "NADH" / field / f"{field}_tau_Av_Amp.tiff"
            values = tf.memmap(path, mode="r+")
            values *= 1e9
            values.flush()
            del values
    return sources


def generate_controls(
    output,
    design=Design(),
    preset="all",
    decays=False,
    profile=PROFILE,
    negatives=False,
):
    if preset not in ("all", "gallery", "dish", "sweep"):
        raise ValueError("Unknown preset")
    if negatives and preset not in ("all", "gallery"):
        raise ValueError("Invalid input checks require the gallery")
    design.check(preset in ("all", "dish"))
    root = Path(output).expanduser().resolve()
    p = load_profile(profile)
    root.mkdir(parents=True, exist_ok=False)
    marker = root / "SYNTHETIC_INCOMPLETE.txt"
    marker.write_text("Incomplete control set. Do not analyse.\n")
    manifest = dict(
        schema="huvec-controls/1",
        synthetic=True,
        design=asdict(design),
        preset=preset,
        profile_sha256=hashlib.sha256(Path(profile).read_bytes()).hexdigest(),
        decays=decays,
        lifetime_storage="s",
        reference_lifetimes="ns, specimen coordinates before FAD shift",
        mean_scope="Per complete channel image, scaled by the sweep level. The optional s1 sweep uses compartment means instead.",
        dish_pattern=r"PD\s*(\d+)",
        qc_injections="Gallery low only. Low and failed cells are disjoint. Labels 1 and 2 of the spaced Ctrl field are reserved for the gap.",
        timing={
            "period_ns": 25.0,
            "bin_ns": 0.08,
            "last_bin_ns": 0.04,
            "irf_center_ns": 2.0,
            "fwhm_ns": {"NADH": 0.16, "FAD": 0.24},
        }
        if decays
        else None,
        detector="Poisson photon total with binomial component assignment. Xi^2 is a controlled diagnostic.",
        registration="Circular translation of all FAD maps in (row,column) pixels. Expected rates are in detector coordinates.",
        sets={},
    )
    for name in SUITES if preset == "all" else (preset.title(),):
        manifest["sets"][name] = build_set(root / name, name, design, p, decays)
    if negatives:
        manifest["invalid_source"] = negative_inputs(root, design.condition)
    pending = root / ".SYNTHETIC.json.tmp"
    pending.write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n")
    pending.replace(root / "SYNTHETIC.json")
    marker.unlink()
    return manifest


def main(args=None):
    cli = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    cli.add_argument(
        "--output", required=True, type=Path, help="New destination, never overwritten"
    )
    cli.add_argument(
        "--preset",
        choices=("all", "gallery", "dish", "sweep"),
        default="all",
        help="Controlled set",
    )
    cli.add_argument(
        "--decays",
        action="store_true",
        help="Simulate component-consistent TCSPC histograms",
    )
    cli.add_argument(
        "--negatives",
        action="store_true",
        help="Include two deliberately invalid preflight inputs",
    )
    cli.add_argument(
        "--profile", type=Path, default=PROFILE, help="Calibration profile"
    )
    choices = {
        "sweep_profile": ["image", "s1"],
        "layout": ["spaced", "native"],
        "condition": CONDITIONS,
    }
    for spec in fields(Design):
        key = spec.name
        cli.add_argument(
            "--" + key.replace("_", "-"),
            default=spec.default,
            type=spec.type,
            choices=choices.get(key),
            help=key.replace("_", " "),
        )
    opts = vars(cli.parse_args(args))
    design = Design(**{k: opts.pop(k) for k in asdict(Design())})
    try:
        meta = generate_controls(design=design, **opts)
    except (FileExistsError, ValueError) as exc:
        cli.error(str(exc))
    print(
        "Generated",
        sum(len(v) for v in meta["sets"].values()),
        "paired control fields in",
        opts["output"],
    )


if __name__ == "__main__":
    main()
