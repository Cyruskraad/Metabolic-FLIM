"""Procedural specimen structure on native grids, before Poisson counting.

Random fields specify cell shapes, local orientation and organelle placement.
There is no spatial illumination, scanner gain, read noise or extraneous debris.
"""

import numpy as np
from scipy.ndimage import gaussian_filter as blur
from scipy.special import expit


def texture(rng, shape, sigma):
    z = blur(rng.standard_normal(shape), sigma)
    return (z - z.mean()) / max(z.std(), 1e-12)


def spot_field(rng, weight, count, width, spread):
    """A marked point process. The point weights, positions and PSF are random."""
    p = np.maximum(weight.ravel(), 0)
    idx = rng.choice(len(p), size=count, p=p / p.sum())
    points = np.bincount(idx, weights=rng.lognormal(0, spread, count), minlength=len(p))
    return blur(points.reshape(weight.shape), width) * 2 * np.pi * width**2


def network(rng, weight, x, y, angle):
    # Persistent curved filaments start near the nucleus. Some trajectories
    # branch from a previous one. A perinuclear tangent bias bends paths.
    n = len(x)
    count = int(np.clip(weight.sum() / 43, 65, 340) * rng.uniform(0.74, 1.4))
    idx = rng.choice(n * n, size=count, p=weight.ravel() / weight.sum())
    yy, xx = np.divmod(idx, n)
    yy, xx = yy.astype(float), xx.astype(float)
    drift = texture(rng, x.shape, 9)
    theta = rng.uniform(-np.pi, np.pi, count)
    bright = rng.lognormal(-0.12, 0.42, count)
    direction = rng.choice([-1, 1], count)
    length = rng.integers(9, 60, count)
    fiber = np.zeros_like(x, dtype=float)
    for j in range(60):
        if j == 11:
            subset = rng.choice(count, count // 5, replace=False)
            other = rng.integers(0, count, len(subset))
            xx[subset], yy[subset] = xx[other], yy[other]
            theta[subset] = theta[other] + rng.normal(1, 0.35, len(subset))
        ix, iy = xx.round().astype(int).clip(0, n - 1), yy.round().astype(int).clip(0, n - 1)
        rad = np.hypot(x[iy, ix], y[iy, ix])
        tangent = np.arctan2(y[iy, ix], x[iy, ix]) + direction * np.pi / 2
        theta += (
            0.16 * np.sin(2 * (tangent - theta)) * np.exp(-(((rad - 24) / 13) ** 2))
            + 0.058 * np.sin(2 * (angle - theta))
            + 0.07 * drift[iy, ix]
            + rng.normal(0, 0.22, count)
        )
        inside = (xx >= 0) & (xx < n - 1) & (yy >= 0) & (yy < n - 1) & (j < length)
        px, py = np.floor(xx[inside]).astype(int), np.floor(yy[inside]).astype(int)
        dx, dy = xx[inside] - px, yy[inside] - py
        for u, w in ((0, 1 - dx), (1, dx)):
            for v, h in ((0, 1 - dy), (1, dy)):
                np.add.at(fiber, (py + v, px + u), bright[inside] * w * h)
        xx += 0.82 * np.cos(theta)
        yy += 0.82 * np.sin(theta)
    return blur(fiber, rng.uniform(0.76, 1.12))


def high(rng, density, active_fraction, *, pair=None):
    n = 200
    yy, xx = np.mgrid[:n, :n]
    shape = xx.shape
    labels = np.zeros(shape, "uint16")
    nuclei = np.zeros(shape, bool)
    strength, fine = np.zeros(shape), np.zeros(shape)
    nad, fad = np.zeros(shape), np.zeros(shape)
    # Bright, nearly filled frames require more cellular support. Otherwise
    # a rank transform could inflate weak tails around isolated cells.
    coverage = np.clip((active_fraction - 0.22) / 0.36, 0.0, 1.0)
    centers = [rng.uniform(49, 151, 2)]
    for _ in range(rng.integers(1, 4) if density or coverage > 0.65 else rng.integers(0, 3)):
        for _ in range(45):
            c = rng.uniform(-38, 238, 2)
            if min(np.linalg.norm(c - z) for z in centers) > rng.uniform(92, 127):
                centers.append(c)
                break
    if pair is not None:
        centers = pair
    for cx, cy in centers:
        phi = rng.uniform(-np.pi, np.pi)
        cs, sn = np.cos(phi), np.sin(phi)
        if pair is not None:
            phi = rng.uniform(-0.20, 0.20)
            cs, sn = np.cos(phi), np.sin(phi)
        x, y = xx - cx, yy - cy
        u, v = x * cs + y * sn, y * cs - x * sn
        size = rng.uniform(0.81, 1.17) * (0.94 + 0.49 * coverage)
        a, b = rng.uniform(72, 115) * size, rng.uniform(34, 66) * size
        if pair is not None:
            a, b = rng.uniform(60, 67.5), rng.uniform(26, 27.5)
        radial = np.hypot(u / a, v / b)
        theta = np.arctan2(v / b, u / a)
        rough = (
            0.13 * np.cos(3 * theta + rng.uniform(-3, 3))
            + 0.10 * np.cos(5 * theta + rng.uniform(-3, 3))
            + 0.085 * texture(rng, shape, 17)
            + 0.027 * texture(rng, shape, 5)
        )
        rho = radial / (1 + rough).clip(0.48, 1.65)
        cell = expit((1 - rho) / 0.05)
        # Nuclear shadow with an irregular, smoothly varying rim.
        nu = (u + rng.uniform(-5, 5)) / rng.uniform(19, 27)
        nv = (v + rng.uniform(-4, 4)) / rng.uniform(13, 20)
        if pair is not None:
            nu *= 1.15
            nv *= 1.25
        nr = np.hypot(nu, nv) + 0.062 * texture(rng, shape, 8) + 0.018 * texture(rng, shape, 2)
        outside = expit((nr - 1) * 21)
        rim = np.exp(-(((nr - 1.06) / 0.17) ** 2))
        cyt = cell * outside
        w = cyt * np.exp(-1.55 * rho**2 + 0.36 * texture(rng, shape, 12))
        if w.sum() < 20:
            continue
        fil = network(rng, w, x, y, phi) * cyt
        fil *= 1.20
        vesicles = spot_field(
            rng,
            w * (0.36 + fil) * np.exp(0.54 * texture(rng, shape, 9)),
            max(6, int(w.sum() * rng.uniform(0.022, 0.049))),
            rng.uniform(0.90, 1.28),
            0.80,
        )
        core = cell * (0.48 + 0.52 * outside) * np.exp(-1.55 * rho**2)
        net = (fil + 0.37 * blur(fil, 2.7)) * (0.6 + 0.4 * core)
        factor = rng.uniform(0.70, 1.25)
        nad += factor * (0.26 * core + 0.47 * net + 0.17 * rim * cell + 0.32 * vesicles + 0.082 * w)
        fad += factor * (
            0.15 * core
            + 0.13 * net
            + 0.08 * rim * cell
            + 1.24 * vesicles
            + 0.095 * w
            + 0.32 * blur(vesicles, 4)
        )
        winner = (cell > 0.5) & (core > strength)
        if winner.any():
            labels[winner] = labels.max() + 1
            nuclei[winner] = nr[winner] < 1
            strength[winner] = core[winner]
            fine[winner] = net[winner]
    # Suppress vanishing logistic tails outside cells. Equal background
    # scores share one expected rate, with independent shot noise on top.
    nad = np.maximum(nad - 0.006, 0)
    fad = np.maximum(fad - 0.006, 0)
    return nad, fad, labels, nuclei, (fine > 0.21) & ~nuclei & (labels > 0)


def low(rng, active_fraction, *, spaced=False, gap=None):
    n = 300
    shape = (n, n)
    # Partial cells, variable spacing and local alignment are permitted.
    target = int(np.clip(90000 * active_fraction / rng.uniform(66, 94), 32, 545))
    density = texture(rng, shape, 41)
    direction = texture(rng, shape, 37)
    base = rng.uniform(-np.pi, np.pi)
    labels = np.zeros(shape, "uint16")
    best = np.zeros(shape)
    nad, fad = np.zeros(shape), np.zeros(shape)
    if spaced:
        target = int(rng.integers(125, 151))
    centers = np.empty((target, 2))
    count = 0
    for _ in range(28 * target):
        if count >= target:
            break
        cx, cy = rng.uniform(-3, n + 3, 2)
        if spaced:
            cx, cy = rng.uniform(11, n - 11, 2)
            if gap is not None and abs(cx - 150) < 24 and abs(cy - 150) < 21:
                continue
        i, j = int(np.clip(cy, 0, n - 1)), int(np.clip(cx, 0, n - 1))
        if rng.random() > expit(0.8 + 0.75 * density[i, j]):
            continue
        if (
            count
            and np.min(np.sum((centers[:count] - [cx, cy]) ** 2, axis=1)) < rng.uniform(8, 14) ** 2
        ):
            continue
        sl = np.s_[max(0, i - 19) : min(n, i + 20), max(0, j - 19) : min(n, j + 20)]
        y, x = np.mgrid[sl]
        angle = base + 0.8 * direction[i, j] + rng.normal(0, 0.76)
        cs, sn = np.cos(angle), np.sin(angle)
        u, v = (x - cx) * cs + (y - cy) * sn, (y - cy) * cs - (x - cx) * sn
        a = rng.uniform(5.1, 10.6)
        b = rng.uniform(3.3, 5.8)
        if spaced:
            a, b = rng.uniform(5.1, 6.7), rng.uniform(3.8, 5.0)
        t = np.arctan2(v / b, u / a)
        r = np.hypot(u / a, v / b)
        r /= (
            1
            + 0.18 * np.cos(3 * t + rng.uniform(0, 6))
            + 0.115 * np.cos(2 * t + rng.uniform(0, 6))
            + 0.075 * np.cos(5 * t + rng.uniform(0, 6))
        )
        nuc = np.hypot(
            (u + rng.normal(0, 0.65)) / rng.uniform(1.7, 3.0),
            (v + rng.normal(0, 0.47)) / rng.uniform(1.2, 2.0),
        )
        support = expit((1 - r) * 11)
        signal = support * (0.12 + 0.88 * expit((nuc - 1) * 6)) * np.exp(-0.99 * r * r)
        signal *= 1 + 0.4 * np.cos(t + rng.uniform(0, 6))
        ring = np.exp(-(((nuc - 1.17) / 0.42) ** 2)) * support
        cell = signal + 0.3 * ring
        take = (r < 1) & (support > best[sl])
        if spaced and np.any(labels[sl]):
            from scipy.ndimage import maximum_filter
            if np.any(maximum_filter(r < 1, size=5) & (labels[sl] != 0)):
                continue
        if take.sum() < 5:
            continue
        centers[count] = (cx, cy)
        count += 1
        labels[sl][take] = count
        best[sl][take] = support[take]
        br = rng.lognormal(0, 0.34)
        # Granules are finite cell-localized spots shared between channels.
        # Their centers and brightness belong to the specimen, not the detector.
        granules = spot_field(rng, signal, max(1, round(signal.sum() * 0.55)), 0.48, 0.72)
        nad[sl] += br * (cell + 0.36 * granules)
        fad[sl] += br * rng.lognormal(0, 0.55) * (0.32 * cell + 0.18 * ring + 0.80 * granules)
    if gap is not None:
        # Reserve the crop before placement so no neighbour can obscure the pair.
        labels[labels > 0] += 2
        yy, xx = np.mgrid[:n, :n]
        for k, cx in enumerate((144 - gap // 2, 155 + (gap + 1) // 2), start=1):
            r = ((xx - cx) / 5.45)**2 + ((yy - 150) / 5.15)**2
            inside = r <= 1
            labels[inside] = k
            nad[inside] = 0.85 - 0.22*r[inside]
            fad[inside] = 0.8 - 0.18*r[inside]
    nad = np.maximum(blur(nad, 0.54) - 0.004, 0)
    fad = np.maximum(blur(fad, 0.65) - 0.004, 0)
    return nad, fad, labels, None, None
