"""Calibrated controlled fields. Truth is fixed before drawing any photons."""

from dataclasses import dataclass
import numpy as np
from scipy import ndimage as ndi

import morphology
from generate import fit_maps, native_rates, validate_mean
from schema import CHANNELS, DT_NS, RANKS
from tcspc import IRF_CENTER_NS


@dataclass(frozen=True)
class Design:
    seed: int = 20261208
    mean_photons: float = 800
    dishes: int = 4
    fields: int = 2
    effect_ns: float = 0.05
    gallery_effect_ns: float = 0.04
    dish_sd_ns: float = 0.020
    field_sd_ns: float = 0.015
    shift_rows: int = 1
    shift_cols: int = 0
    shift_field: int = 3  # one-based, in arm / dish / field order
    low_fraction: float = 0.04
    fail_fraction: float = 0.04
    low_photons: float = 74.4
    failed_chi2: float = 4.0
    gap: int = 2
    sweep_profile: str = "image"
    layout: str = "spaced"
    condition: str = "P6_50P_00h"

    def check(self, dish=True):
        from schema import CONDITIONS

        validate_mean(self.mean_photons)
        validate_mean(self.low_photons)
        for v in (
            self.seed,
            self.dishes,
            self.fields,
            self.shift_rows,
            self.shift_cols,
            self.shift_field,
            self.gap,
        ):
            if isinstance(v, bool) or not isinstance(v, int):
                raise ValueError(
                    "Seed, counts, shifts, field number and gap must be integers"
                )
        if (
            self.condition not in CONDITIONS
            or self.layout not in ("native", "spaced")
            or self.sweep_profile not in ("image", "s1")
        ):
            raise ValueError("Unknown condition, layout or sweep profile")
        if self.seed < 0 or min(self.dishes, self.fields) < 1 or not 1 <= self.gap <= 5:
            raise ValueError(
                "Use a nonnegative seed, positive counts and a gap of 1 to 5 pixels"
            )
        if dish and not 1 <= self.shift_field <= 2 * self.dishes * self.fields:
            raise ValueError("shift_field must name a field in the dish design")
        if max(abs(self.shift_rows), abs(self.shift_cols)) >= 300:
            raise ValueError("Shift must be smaller than the image")
        if not (0 <= self.low_fraction <= 1 and 0 <= self.fail_fraction <= 1):
            raise ValueError("QC probabilities must be in [0, 1]")
        if (
            not np.isfinite(
                [
                    self.failed_chi2,
                    self.dish_sd_ns,
                    self.field_sd_ns,
                    self.effect_ns,
                    self.gallery_effect_ns,
                ]
            ).all()
            or self.failed_chi2 < 3
            or min(self.dish_sd_ns, self.field_sd_ns) < 0
        ):
            raise ValueError(
                "Require finite effects, nonnegative SDs and failed chi-squared >= 3"
            )
        if self.low_photons >= 100:
            raise ValueError("low_photons must be below the 100-count QC threshold")


def tubes(rng, labels, nuclei):
    """Place separate curved 3-pixel tubes, retaining their pre-raster centerlines."""
    fibers = np.zeros(labels.shape, np.uint16)
    tracks = []
    for cell in range(1, int(labels.max()) + 1):
        good = (labels == cell) & ~nuclei
        space = ndi.distance_transform_edt(good) > 3
        y, x = np.where(space)
        if not len(y):
            continue
        near = ndi.distance_transform_edt(~nuclei)[y, x] < 14
        weights = (1 + 3 * near).astype(float)
        ids = rng.choice(len(y), size=12000, p=weights / weights.sum())
        target = int(rng.integers(26, 35))
        placed = 0
        for attempt, ix in enumerate(ids):
            cy, cx = y[ix], x[ix]
            if fibers[cy - 3 : cy + 4, cx - 3 : cx + 4].any():
                continue
            angle = rng.uniform(0, np.pi)
            length = rng.uniform(6, 14.5 if attempt < 800 else 8.5)
            t = np.linspace(-0.5, 0.5, 49)
            arc = rng.uniform(-0.9, 0.9) * np.cos(np.pi * t)
            xx = cx + t * length * np.cos(angle) - arc * np.sin(angle)
            yy = cy + t * length * np.sin(angle) + arc * np.cos(angle)
            iy, ixx = np.rint([yy, xx]).astype(int)
            if (
                min(iy.min(), ixx.min()) < 3
                or max(iy.max(), ixx.max()) >= labels.shape[0] - 3
                or not space[iy, ixx].all()
            ):
                continue
            sl = np.s_[iy.min() - 3 : iy.max() + 4, ixx.min() - 3 : ixx.max() + 4]
            line = np.zeros_like(space[sl])
            line[iy - iy.min() + 3, ixx - ixx.min() + 3] = True
            tube = ndi.binary_dilation(line, structure=ndi.generate_binary_structure(2, 1))
            if np.any(ndi.maximum_filter(tube, size=5) & (fibers[sl] > 0)):
                continue
            tracks.append(np.stack([yy, xx], axis=-1))
            fibers[sl][tube] = len(tracks)
            placed += 1
            if placed == target:
                break
    return fibers, np.asarray(tracks, dtype=float).reshape(-1, 49, 2)


def geometry(p, branch, design, seed, *, edge=False, closing=False, qc=False):
    """Generate morphology, paired rates and equilibrium parameters in specimen space."""
    pick, shape, placement, inject, cells, *fits = [
        np.random.default_rng(x) for x in np.random.SeedSequence(seed).spawn(7)
    ]
    choices = np.flatnonzero(
        (p["branch"] == branch) & (p["condition"] == design.condition)
    )
    idx, other = map(int, pick.choice(choices, 2))
    mix = pick.uniform(0.06, 0.22)
    curves = (1 - mix) * p["photons"][idx].astype(float) + mix * p["photons"][other]
    spaced = design.layout == "spaced" or closing
    high = branch == "high"
    threshold = (1.6 if high else 1.85) * np.interp(
        0.1 if high else 0.15, RANKS, curves[0]
    )
    active = 1 - np.interp(threshold, curves[0], RANKS)
    if high:
        pair = [(100, 19 if edge else 49), (97, 145)] if spaced else None
        n, f, labels, nuc, net = morphology.high(
            shape, "90P" in design.condition, active, pair=pair
        )
    else:
        n, f, labels, nuc, net = morphology.low(
            shape, active, spaced=spaced, gap=design.gap if closing else None
        )
    labels = np.searchsorted(np.union1d(0, np.unique(labels)), labels).astype("uint16")
    count = int(labels.max())
    if count == 0:
        raise ValueError("No visible cells")
    scene = {"labels": labels}
    if high:
        if spaced:
            fibers, tracks = tubes(placement, labels, nuc)
            net = fibers > 0
            scene.update(tube_labels=fibers, centerlines_yx_px=tracks)
            n += 0.65 * ndi.gaussian_filter(net.astype(float), 0.65)
            f += 0.15 * ndi.gaussian_filter(net.astype(float), 0.75)
        scene.update(nuclei=nuc, network=net)
    rolls = inject.random((count + 1, 2))
    eligible = (np.arange(count + 1) > (2 if closing else 0)) & qc
    low = eligible & (rolls[:, 0] < design.low_fraction)
    fail = eligible & ~low & (rolls[:, 1] < design.fail_fraction)
    scene.update(low_photon=low[labels], failed_fit=fail[labels])
    for j, (ch, score) in enumerate(zip(CHANNELS, (n, f))):
        native = native_rates(score, curves[j])
        # Query conditional fit texture at native exposure, independent of new counts.
        template = fit_maps(fits[j], np.ones_like(labels), p, idx, j, native)
        t1, t2, alpha = [
            template[k].astype(float) for k in ("Tau[1]", "Tau[2]", "A_rel(0)")
        ]
        t1 *= 1e9
        t2 *= 1e9
        inside = labels > 0
        if spaced:
            # Control object contrast but retain the calibrated rank texture inside cells.
            rank = np.clip(
                (native - np.min(native))
                / max(np.percentile(native, 98) - np.min(native), 1e-8),
                0,
                3,
            )
            weight = 0.75 + 0.45 * np.sqrt(rank)
            if high:
                weight *= np.where(nuc, 260 / 380, np.where(net, 900 / 380, 1.0))
            raw = np.where(
                inside, (380 if high else 620) * weight, 150 if high else 200
            )
        else:
            raw = native
        scene[ch + "_rate"] = raw
        # Cell-specific components and compartment offsets from Table S1.
        # Bounded residuals retain correlated texture without clipping an intervention.
        if ch == "NADH":
            base1 = cells.normal(0.45, 0.015, count + 1)[labels]
            base2 = cells.normal(3.2, 0.08, count + 1)[labels]
            a = np.where(nuc, 0.83, np.where(net, 0.73, 0.80)) if high else 0.79
            a = a + cells.normal(0, 0.015, count + 1)[labels]
        else:
            base1, base2 = 0.40, 2.60
            a = cells.normal(0.70, 0.03, count + 1)[labels]
        a = a + 0.047 * np.tanh((alpha - (0.79 if j == 0 else 0.70)) / 0.14)
        scene[ch + "_short_ns"] = np.where(
            inside, base1 + 0.035 * np.tanh((t1 - base1) / 0.16), t1
        )
        scene[ch + "_long_ns"] = np.where(
            inside, base2 + 0.13 * np.tanh((t2 - base2) / 0.75), t2
        )
        scene[ch + "_baseline_alpha"] = np.where(inside, a, alpha)
        chi = 1.05 + 0.12 * np.tanh(template["Xi^2"].astype(float) - 1.05)
        scene[ch + "_chi2"] = np.where(fail[labels], design.failed_chi2, chi)
    return scene, dict(profile_index=idx, secondary_index=other, mix=mix)


def rates(scene, ch, design, scale, s1=False):
    raw = scene[ch + "_rate"]
    cells = scene["labels"] > 0
    low = scene["low_photon"]
    if s1:
        rate = np.empty_like(raw, dtype=float)
        if "nuclei" in scene:
            nuc, mito = scene["nuclei"], scene["network"]
            parts = [
                (~cells, 150),
                (nuc, 260),
                (mito, 900),
                (cells & ~(nuc | mito), 380),
            ]
        else:
            parts = [(~cells, 200), (cells, 620)]
        for mask, mu in parts:
            if mask.any():
                rate[mask] = raw[mask] * (mu / raw[mask].mean())
    else:
        # Assign the challenge budget first. Each tagged cell gets the requested
        # mean even in dense fields. Scale all remaining rates together once.
        rate = raw.copy()
        if low.any():
            ids = scene["labels"][low]
            means = np.bincount(ids, weights=raw[low]) / np.maximum(1, np.bincount(ids))
            rate[low] = design.low_photons * raw[low] / means[ids]
        available = design.mean_photons * rate.size - rate[low].sum()
        if available <= 0 or low.all():
            raise ValueError(
                "Requested low-cell budget leaves no photons for the scene"
            )
        rate[~low] *= available / rate[~low].sum()
    rate *= scale
    if not np.isfinite(rate).all() or rate.min() < 0 or rate.max() > 2**24:
        raise ValueError("Rates outside supported float32 count range")
    return rate


def expose(scene, ch, design, seed, delta_ns=0.0, scale=1.0, s1=False, shift=(0, 0)):
    """Independent Poisson components. Keep the latent target separate from the observed maps."""
    t1 = scene[ch + "_short_ns"]
    t2 = scene[ch + "_long_ns"]
    base = scene[ch + "_baseline_alpha"]
    alpha = (
        base - delta_ns * (scene["labels"] > 0) / (t2 - t1) if ch == "NADH" else base
    )
    if not np.all((alpha >= 0) & (alpha <= 1) & (t1 > 0) & (t2 > t1)):
        raise ValueError(
            "Requested lifetime shift is outside the two-component mixture"
        )
    latent = alpha * t1 + (1 - alpha) * t2
    means = rates(scene, ch, design, scale, s1)
    rng = np.random.default_rng(seed)
    # Sample the count once, then assign photons to components by integrated area.
    n = rng.poisson(means)
    if n.max() > 2**24:
        raise ValueError("Counts outside exact float32 integer range")
    short = rng.binomial(n, np.clip(alpha * t1 / latent, 0, 1))
    long = n - short
    a1, a2 = short * DT_NS / t1, long * DT_NS / t2
    total = a1 + a2
    a = a1 / np.where(total > 0, total, 1)
    tau = a * t1 + (1 - a) * t2
    tau_i = (a * t1**2 + (1 - a) * t2**2) / tau
    zero = np.zeros_like(n)
    maps = {
        "Events": n,
        "I_Sum": n,
        "A[1]": a1,
        "A[2]": a2,
        "A_Sum": total,
        "A_rel(0)": a,
        "A_rel(1)": 1 - a,
        "Tau[1]": t1 * 1e-9,
        "Tau[2]": t2 * 1e-9,
        "tau_Av_Amp": tau * 1e-9,
        "tau_Av_Int": tau_i * 1e-9,
        "Intensity 1": short,
        "Intensity 2": long,
        "Average life time": (IRF_CENTER_NS + tau_i) * 1e-9,
        "Xi^2": scene[ch + "_chi2"],
        "Bkgr_Dec": zero,
        "Bkgr_IRF": zero,
        "Shift_IRF": zero,
    }

    def sensor(x):
        return np.roll(x, shift, axis=(0, 1)) if any(shift) else x

    maps = {k: sensor(np.where(n > 0, v, 0).astype("<f4")) for k, v in maps.items()}
    truth = {
        ch + "_expected_events": sensor(means),
        ch + "_true_alpha": alpha,
        ch + "_true_tau_ns": latent,
    }
    return maps, truth
