"""Generate new HUVEC-style paired fitted maps. The optional decay cubes are forward simulations."""

import argparse
import hashlib
import json
from numbers import Real
from pathlib import Path
import re

import numpy as np
from scipy.special import ndtr

from tcspc import BACKGROUND_FRACTION, IRF_CENTER_NS, IRF_FWHM_NS

import morphology
from schema import (
    BANDS,
    CHANNELS,
    CONDITIONS,
    DT_NS,
    KNOTS,
    PARAMS,
    PROFILE,
    RANKS,
    SCALES,
    STRATA,
    sample_root,
    write_maps,
)


DEFAULT_MEAN_PHOTONS = 800.0


def validate_mean(mean_photons):
    """Accept one positive scalar, never a per-pixel exposure array."""
    if (
        isinstance(mean_photons, bool)
        or not isinstance(mean_photons, Real)
        or not 0 < mean_photons <= 2**24
    ):
        raise ValueError(
            "mean_photons must be a finite positive scalar within float32 exact integer range"
        )
    return float(mean_photons)


def load_profile(path=PROFILE):
    with np.load(path, allow_pickle=False) as z:
        p = dict(z)
    if int(p["version"]) != 2 or not all(
        np.array_equal(p[k], v)
        for k, v in [("bands", BANDS), ("knots", KNOTS), ("params", PARAMS), ("ranks", RANKS)]
    ):
        raise ValueError("Profile schema mismatch. Rebuild with calibrate.py.")
    return p


def spatial_means(score, quantiles):
    """Map the native exposure curve to structure, preserving flat backgrounds."""
    order = np.argsort(score.ravel(), kind="stable")
    sorted_scores = score.ravel()[order]
    rates = np.interp((np.arange(score.size) + 0.5) / score.size, RANKS, quantiles)
    # Assign the average rate of tied ranks to every pixel in the tie.
    # Otherwise a uniform patch would acquire a ramp from the raster order.
    starts = np.r_[0, np.flatnonzero(np.diff(sorted_scores)) + 1]
    lengths = np.diff(np.r_[starts, score.size])
    lam = np.empty(score.size)
    lam[order] = np.repeat(np.add.reduceat(rates, starts) / lengths, lengths)
    return lam.reshape(score.shape)


def native_rates(score, quantiles):
    """Keep the transition from uniform background to faint cell edges smooth."""
    native = spatial_means(score, quantiles)
    # A large tied background consumes a finite interval of the CDF. Ease
    # into the next quantile over weak signal to avoid an artificial step.
    edge = np.clip(score / 0.055, 0.0, 1.0)
    weight = edge * edge * (3 - 2 * edge)
    floor = native.min()
    rates = floor + (native - floor) * weight
    return rates * (native.mean() / rates.mean())


def fit_maps(rng, events, p, idx, channel, native_means=None):
    """Draw the calibrated parameter field independently of the exposure control."""
    e = events.ravel()
    native = e if native_means is None else native_means.ravel()
    band = np.searchsorted(p["edges"][idx, channel], native)
    stratum = band * STRATA + rng.integers(0, STRATA, e.size)
    q, L = p["quantiles"][idx, channel], p["factors"][idx, channel]
    # Only the first five marginals enter the background-free model.
    values = np.empty((5, e.size))
    # The short-amplitude residual has weak spatial correlation in the exports.
    # Keep its total marginal variance fixed and draw separate channel textures.
    local = morphology.texture(rng, events.shape, 2.5).ravel()
    weight = 0.29 if channel == 0 else 0.10
    order = np.argsort(stratum, kind="stable")
    groups = np.split(order, np.cumsum(np.bincount(stratum, minlength=len(L)))[:-1])
    for k, ix in enumerate(groups):
        if not len(ix):
            continue
        innovations = rng.standard_normal((len(values), len(ix)))
        innovations[2] = np.sqrt(1 - weight**2) * innovations[2] + weight * local[ix]
        uniform = ndtr(L[k, : len(values), : len(values)] @ innovations)
        for j, row in enumerate(uniform):
            values[j, ix] = np.interp(row, KNOTS, q[k, j])
    t1, t2, alpha, ratio, xi = values
    # SymPhoTime's fitted amplitudes have a common floor of 1 in this archive.
    # Apply that constraint only at the calibration exposure. Projecting
    # again at higher counts would spuriously shift the amplitude fraction.
    total = np.maximum(native * ratio, (t1 + t2) / DT_NS)
    a_sum = total * DT_NS / (alpha * t1 + (1 - alpha) * t2)
    a1 = np.minimum(np.maximum(1, alpha * a_sum), (total * DT_NS - t2) / t1)
    a1 = np.maximum(a1, 1)
    a2 = np.maximum(1, (total * DT_NS - a1 * t1) / t2)
    # A2=1 is a point mass, especially in dim large-field FAD fits. A
    # continuous copula smears it. Project the nearest solutions back onto
    # the floor at the calibrated frequency and conserve the fitted area.
    for k, ix in enumerate(groups):
        count = int(np.rint(p["floor2"][idx, channel, k] * len(ix)))
        if count:
            hit = ix[np.argpartition(a2[ix], count - 1)[:count]]
            a2[hit] = 1
            a1[hit] = np.maximum(1, (total[hit] * DT_NS - t2[hit]) / t1[hit])
    # The clean simulation has signal photons only. Preserve the sampled
    # fractions and lifetimes while normalizing the fitted area to Events.
    a_sum = a1 + a2
    f1, f2 = a1 / a_sum, a2 / a_sum
    tau_amp = f1 * t1 + f2 * t2
    tau_int = (f1 * t1**2 + f2 * t2**2) / tau_amp
    amplitude = e * DT_NS / tau_amp
    a1, a2 = amplitude * f1, amplitude * f2
    zero = np.zeros_like(e)
    maps = {
        "Events": e,
        "A[1]": a1,
        "A[2]": a2,
        "A_Sum": amplitude,
        "A_rel(0)": f1,
        "A_rel(1)": f2,
        "Tau[1]": t1 * 1e-9,
        "Tau[2]": t2 * 1e-9,
        "I_Sum": e,
        "Intensity 1": a1 * t1 / DT_NS,
        "Intensity 2": a2 * t2 / DT_NS,
        "tau_Av_Amp": tau_amp * 1e-9,
        "tau_Av_Int": tau_int * 1e-9,
        "Xi^2": np.expm1(xi),
        "Bkgr_Dec": zero,
        "Bkgr_IRF": zero,
        "Shift_IRF": zero,
        # Expected arrival before pulse-period folding, relative to the time origin.
        "Average life time": (IRF_CENTER_NS + tau_int) * 1e-9,
    }
    return {k: np.where(e > 0, v, 0).reshape(events.shape).astype("f4") for k, v in maps.items()}


def render(p, branch, condition, seed, profile_index=None, *, mean_photons=DEFAULT_MEAN_PHOTONS):
    """Draw one independent field. Identical parameters and software reproduce the arrays."""
    mean_photons = validate_mean(mean_photons)
    choice, geometry, photons_n, photons_f, fit_n, fit_f = [
        np.random.default_rng(child) for child in np.random.SeedSequence(seed).spawn(6)
    ]
    candidates = np.flatnonzero((p["branch"] == branch) & (p["condition"] == condition))
    if not len(candidates):
        raise ValueError(f"No matching profile for {branch} / {condition}")
    idx = int(choice.choice(candidates) if profile_index is None else profile_index)
    if idx not in candidates:
        raise ValueError("Mismatched profile index")
    # Use paired native exposure curves to preserve within-image contrast.
    # The final count target is applied separately to each channel.
    other = int(choice.choice(candidates))
    w = choice.uniform(0.06, 0.22)
    curves = (1 - w) * p["photons"][idx].astype(float) + w * p["photons"][other]
    if branch == "high":
        threshold = 1.6 * np.interp(0.1, RANKS, curves[0])
        scene = morphology.high(
            geometry, "90P" in condition, 1 - np.interp(threshold, curves[0], RANKS)
        )
    else:
        threshold = 1.85 * np.interp(0.15, RANKS, curves[0])
        scene = morphology.low(geometry, 1 - np.interp(threshold, curves[0], RANKS))
    n, f, labels, nuc, net = scene
    ids = np.union1d([0], np.unique(labels))
    labels = np.searchsorted(ids, labels).astype("uint16")
    out = {"labels": labels, "profile_index": idx, "secondary_index": other, "mix": w}
    if nuc is not None:
        out.update(nuclei=nuc, network=net)
    for j, (ch, score, pr, fr) in enumerate(
        zip(CHANNELS, (n, f), (photons_n, photons_f), (fit_n, fit_f))
    ):
        native = native_rates(score, curves[j])
        # Scale once before drawing counts. Renormalizing a noisy realization
        # would couple pixels and suppress genuine Poisson fluctuations.
        means = (native / native.mean()) * mean_photons
        if means.max() > 2**24:
            raise ValueError("mean_photons gives peaks outside the exact float32 integer range")
        events = pr.poisson(means)
        if events.max() > 2**24:
            raise ValueError("Sampled counts exceed the exact float32 integer range")
        out[ch] = fit_maps(fr, events, p, idx, j, native)
        out[ch + "_expected_events"] = means
    return out


def plan(mirror, fields, dishes):
    for branch in SCALES:
        for cond in CONDITIONS:
            if mirror is not None:
                parent = sample_root(mirror, branch, cond)
                groups = [
                    {f.name for f in (parent / ch).glob(f"*_{cond}_*") if f.is_dir()}
                    for ch in CHANNELS
                ]
                if not groups[0] or groups[0] != groups[1]:
                    raise ValueError(f"Missing paired labels in {parent}")
                for label in sorted(groups[0]):
                    if not re.fullmatch(r"(Ctrl|PBM)_" + cond + r"_PD[0-9]+_[0-9]+", label):
                        raise ValueError(f"Unexpected label {label!r}")
                    yield branch, cond, label
            else:
                for d in range(1, dishes + 1):
                    for field in range(1, fields + 1):
                        for arm in ("Ctrl", "PBM"):
                            yield branch, cond, f"{arm}_{cond}_PD{d}_{field:02d}"


def write_decay(path, maps, ch, seed, *, component_counts=False):
    from tcspc import simulate

    events = maps["Events"]
    valid = events > 0
    alpha = np.where(valid, maps["A_rel(0)"], 0.8)
    tau1 = np.where(valid, maps["Tau[1]"].astype(float) * 1e9, 0.4)
    tau2 = np.where(valid, maps["Tau[2]"].astype(float) * 1e9, 2.6)
    time, hist = simulate(events, alpha, tau1, tau2, ch, seed,
                          short_counts=maps["Intensity 1"] if component_counts else None)
    np.testing.assert_array_equal(hist.sum(axis=-1), events)
    np.savez_compressed(path, time_ns=time, counts=hist)


def schedule(p, tasks, seed):
    """Use each paired primary profile once per condition before reusing it."""
    pools = {}
    for branch, cond, label in tasks:
        # Stable, independent geometry seeds. Geometry is independent of the profile draws.
        key = f"{seed}|{branch}|{label}".encode()
        subseed = int.from_bytes(hashlib.sha256(key).digest()[:8], "little")
        group = (branch, cond)
        if group not in pools:
            ids = np.flatnonzero((p["branch"] == branch) & (p["condition"] == cond))
            stream = np.random.default_rng(
                [seed, list(SCALES).index(branch), CONDITIONS.index(cond)]
            )
            pools[group] = (ids, stream, [])
        ids, stream, bag = pools[group]
        if not bag:
            bag.extend(stream.permutation(ids).tolist())
        yield branch, cond, label, subseed, bag.pop()


def generate(
    output,
    seed=20261208,
    fields=1,
    dishes=1,
    decays=False,
    mirror=None,
    profile=PROFILE,
    *,
    mean_photons=DEFAULT_MEAN_PHOTONS,
):
    mean_photons = validate_mean(mean_photons)
    root = Path(output).expanduser().resolve()
    if fields < 1 or dishes < 1 or seed < 0:
        raise ValueError("Use positive field and dish counts and a nonnegative seed.")
    if root.exists():
        raise FileExistsError(f"Choose a new output directory. Already exists: {root}")
    if mirror is not None and root.is_relative_to(Path(mirror).resolve()):
        raise ValueError("Output must be outside the reference dataset.")
    p = load_profile(profile)
    tasks = list(plan(mirror, fields, dishes))
    root.mkdir(parents=True, exist_ok=False)
    marker = root / "SYNTHETIC_INCOMPLETE.txt"
    marker.write_text("Synthetic generation in progress. Discard partial results on failure.\n")
    meta = {
        "schema": "huvec-synthetic/3",
        "mean_photons": mean_photons,
        "mean_scope": "Expected photons per pixel across each entire channel image, including background.",
        "seed": seed,
        "synthetic": True,
        "lifetime_storage": "s",
        "profile_sha256": hashlib.sha256(Path(profile).read_bytes()).hexdigest(),
        "design": "Labels specify layout only. Both arms draw from the same model, without a PBM effect.",
        "photon_model": "Independent Poisson counts only. No scan bands, gain drift, debris or read noise.",
        "fit_model": (
            "Conditional empirical fractions, lifetimes and Xi^2 at native exposure. "
            "Signal-only I_Sum equals Events. Both amplitudes scale together. "
            "Backgrounds and shift are zero. Average life time is the expected unwrapped arrival."
        ),
        "decays": bool(decays),
        "fields": [],
    }
    if decays:
        meta["timing"] = {
            "background_fraction": BACKGROUND_FRACTION,
            "irf_center_ns": IRF_CENTER_NS,
            "irf_fwhm_ns": IRF_FWHM_NS,
        }
        meta["decay_model"] = (
            "Conditional forward draws given Events and simulated fit maps. "
            "25 ns period, 80 ps bins, partial final bin, nominal Gaussian IRF, no added background. "
            "The TIFFs are inputs to this separate simulation, not estimates from the generated histograms."
        )
    for branch, cond, label, subseed, index in schedule(p, tasks, seed):
        data = render(p, branch, cond, subseed, index, mean_photons=mean_photons)
        ref = root / "Reference" / branch / label
        ref.mkdir(parents=True)
        np.savez_compressed(
            ref / "scene.npz", **{k: v for k, v in data.items() if isinstance(v, np.ndarray)}
        )
        for j, ch in enumerate(CHANNELS):
            write_maps(sample_root(root, branch, cond) / ch / label, data[ch], branch)
            if decays:
                write_decay(ref / (ch + "_tcspc.npz"), data[ch], ch, subseed + j + 1)
        meta["fields"].append(
            dict(
                branch=branch,
                label=label,
                condition=cond,
                seed=subseed,
                n_labels=int(data["labels"].max()),
                profile_index=data["profile_index"],
                secondary_index=data["secondary_index"],
                mix=data["mix"],
                expected_mean_photons={
                    ch: float(data[ch + "_expected_events"].mean()) for ch in CHANNELS
                },
                observed_mean_photons={
                    ch: float(data[ch]["Events"].mean(dtype=np.float64)) for ch in CHANNELS
                },
            )
        )
    (root / "SYNTHETIC.json").write_text(json.dumps(meta, indent=2) + "\n")
    marker.unlink()
    return meta


if __name__ == "__main__":
    import sys

    if sys.argv[1:2] == ["controls"]:
        from controls import main

        main(sys.argv[2:])
        sys.exit(0)

    cli = argparse.ArgumentParser(
        description=__doc__,
        epilog="Use generate.py controls --help for dish, QC, registration and signal sweeps.",
    )
    cli.add_argument(
        "--output", required=True, type=Path, help="New output directory, never overwritten"
    )
    cli.add_argument("--seed", type=int, default=20261208)
    cli.add_argument(
        "--mean-photons",
        type=float,
        default=DEFAULT_MEAN_PHOTONS,
        help="Expected photons per pixel averaged across each channel image (default 800)",
    )
    cli.add_argument("--fields", type=int, default=1, help="Fields per arm, condition and dish")
    cli.add_argument("--dishes", type=int, default=1)
    cli.add_argument(
        "--decays", action="store_true", help="Also sample forward TCSPC cubes for every field"
    )
    cli.add_argument(
        "--mirror", type=Path, help="Use paired directory names and multiplicities from this export"
    )
    cli.add_argument("--profile", type=Path, default=PROFILE)
    args = cli.parse_args()
    if args.mirror and (args.fields != 1 or args.dishes != 1):
        cli.error("Use --mirror alone or --fields/--dishes")
    try:
        validate_mean(args.mean_photons)
    except ValueError as exc:
        cli.error(str(exc))
    manifest = generate(**vars(args))
    print(f"Wrote {len(manifest['fields'])} synthetic field pairs to {args.output}")
