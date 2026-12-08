"""Build a portable statistical profile from paired fitted TIFFs. Exclude PD3 before loading pixels."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.special import ndtri
from scipy.stats import rankdata
import tifffile as tf

from schema import (
    CONDITIONS,
    CHANNELS,
    SCALES,
    DESCRIPTIONS,
    BANDS,
    KNOTS,
    STRATA,
    RANKS,
    PARAMS,
    PROFILE,
    sample_root,
    get_maps,
)


def photon_quantiles(events):
    """Approximate the distribution of Poisson means by deconvolving count noise.

    The Anscombe coordinate has approximately unit-variance shot noise at these
    exposures. A positive, lightly regularized Richardson-Lucy estimate avoids
    adding the experimental shot noise twice when sampling fresh photons.
    """
    dx = 0.20
    data = 2 * np.sqrt(events.astype(float) + 0.375)
    bins = np.arange(0, data.max() + 10, dx)
    hist = np.histogram(data, bins)[0].astype(float)

    def blur(x):
        return gaussian_filter1d(x, 1 / dx, mode="constant")

    x = gaussian_filter1d(hist, 2.0)
    for _ in range(15):
        x *= blur(hist / np.maximum(blur(x), 1e-10))
        x = gaussian_filter1d(x, 0.55)
    cdf = (x.cumsum() - 0.5 * x) / x.sum()
    keep = x > 1e-6
    z = np.interp(RANKS, cdf[keep], (bins[:-1] + 0.5 * dx)[keep])
    # E[2 sqrt(N+3/8)] ~= 2 sqrt(lambda+1/8)
    return np.maximum(0, z * z / 4 - 0.125)


def conditional_fit(m, rng):
    """Fit quantile marginals and rank dependence within photon and short-lifetime strata."""
    # Negative Xi^2 is a status sentinel, not a valid fit statistic.
    valid = (m["Events"] > 0) & (m["A_Sum"] > 0) & (m["Xi^2"] >= 0) & (m["Average life time"] > 0)
    e = m["Events"][valid].astype(float)
    params = np.stack([m[k][valid] for k in PARAMS], axis=1).astype(float)
    params[:, [0, 1, 7, 8]] *= 1e9
    params[:, 3] /= e
    params[:, 4:7] = np.log1p(params[:, 4:7])
    if (
        not np.isfinite(params).all()
        or (params[:, 0] <= 0).any()
        or (params[:, 0] >= params[:, 1]).any()
    ):
        raise ValueError("Unusable lifetime data in the calibration set")
    # Random ties avoid raster-order bias at fit limits. Only summaries are saved.
    order = rng.permutation(len(e))
    order = order[e[order].argsort(kind="stable")]
    q, factors, floor2 = [], [], []
    second_at_floor = m["A[2]"][valid] == 1
    for band in np.split(order, np.rint(BANDS[1:-1] * len(e)).astype(int)):
        band = band[params[band, 0].argsort(kind="stable")]
        for block in np.array_split(band, STRATA):
            y = params[block]
            floor2.append(second_at_floor[block].mean())
            q.append(np.quantile(y, KNOTS, axis=0).T)
            z = ndtri((rankdata(y, axis=0) - 0.5) / len(y))
            z -= z.mean(axis=0)
            z /= np.maximum(z.std(axis=0), 1e-8)
            c = z.T @ z / len(z)
            np.fill_diagonal(c, 1.0)
            factors.append(np.linalg.cholesky(0.997 * c + 0.003 * np.eye(len(PARAMS))))
    return (
        photon_quantiles(m["Events"][m["Events"] > 0]),
        np.quantile(e, BANDS[1:-1]),
        np.stack(q),
        np.stack(factors),
        np.array(floor2),
        np.array([np.sum(~valid), np.sum(m["Events"] == 0), np.sum(m["Xi^2"] < 0)]),
    )


def fit_pair(job):
    branch, cond, nadh, seed = job
    rng = np.random.default_rng(seed)
    features = []
    for ch in CHANNELS:
        folder = nadh.parent.parent / ch / nadh.name
        expected = {f"{folder.name}_{k}.tiff" for k in DESCRIPTIONS}
        if {p.name for p in folder.glob("*.tiff")} != expected:
            raise ValueError(f"Incomplete export in {folder}")
        maps = get_maps(folder)
        _, n, res = SCALES[branch]
        if any(
            v.dtype != np.float32 or v.shape != (n, n) or not np.isfinite(v).all()
            for v in maps.values()
        ):
            raise ValueError(f"Inconsistent map format in {folder}")
        with tf.TiffFile(folder / f"{folder.name}_Events.tiff") as tif:
            p = tif.pages[0]
            if p.tags["ResolutionUnit"].value != 3 or any(
                p.tags[axis + "Resolution"].value != (res, 1) for axis in "XY"
            ):
                raise ValueError(f"Unexpected pixel size in {folder}")
        for i in (1, 2):
            np.testing.assert_allclose(
                maps[f"Intensity {i}"], maps[f"A[{i}]"] * maps[f"Tau[{i}]"] / 80e-12, rtol=1e-6
            )
        features.append(conditional_fit(maps, rng))
    return [np.stack(x).astype("f4") for x in zip(*features)]


def select(root):
    for branch in SCALES:
        for condition in CONDITIONS:
            r = sample_root(root, branch, condition)
            folders = [
                sorted(
                    p.name
                    for p in (r / ch).glob(f"*_{condition}_PD*_*")
                    if p.is_dir() and "_PD3_" not in p.name
                )
                for ch in CHANNELS
            ]
            if not folders[0] or folders[0] != folders[1]:
                raise ValueError(f"Missing or unpaired calibration folders in {r}")
            for label in folders[0]:
                yield branch, condition, r / "NADH" / label


def build(root, output, workers=4):
    jobs = [(*v, i + 1827) for i, v in enumerate(select(root))]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = list(pool.map(fit_pair, jobs))
    profile = {
        k: np.stack(v)
        for k, v in zip(("photons", "edges", "quantiles", "factors", "floor2", "excluded"), zip(*rows))
    }
    profile.update(
        branch=np.array([j[0] for j in jobs]),
        condition=np.array([j[1] for j in jobs]),
        version=np.array(2),
        bands=BANDS,
        knots=KNOTS,
        ranks=RANKS,
        params=np.array(PARAMS),
    )
    with Path(output).open("xb") as f:
        np.savez_compressed(f, **profile)
    print(f"Calibrated {len(jobs)} paired fields, PD3 excluded. Wrote {output}")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("--output", type=Path, default=PROFILE)
    cli.add_argument("--workers", type=int, default=4)
    args = cli.parse_args()
    build(args.root, args.output, args.workers)
