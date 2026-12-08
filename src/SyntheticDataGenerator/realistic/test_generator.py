"""Contract tests for the HUVEC-style, fitted-export simulator."""

import numpy as np
import pytest
import tifffile as tf

from generate import generate, render, load_profile
from schema import DESCRIPTIONS, CONDITIONS


@pytest.mark.parametrize("branch,n,resolution", [("high", 200, 25000), ("low", 300, 3000)])
def test_fields(branch, n, resolution):
    p = load_profile()
    a = render(p, branch, CONDITIONS[0], 54)
    b = render(p, branch, CONDITIONS[0], 54)
    c = render(p, branch, CONDITIONS[0], 55)
    assert np.array_equal(a["labels"], b["labels"])
    assert not np.array_equal(a["labels"], c["labels"])
    assert a["labels"].max() >= (1 if branch == "high" else 15)
    for ch in ("NADH", "FAD"):
        m = a[ch]
        assert len(m) == 18 and set(m) == set(DESCRIPTIONS)
        for k, v in m.items():
            assert v.shape == (n, n) and np.isfinite(v).all()
            np.testing.assert_array_equal(v, b[ch][k])
        e = m["Events"]
        assert np.all(e == np.floor(e)) and e.min() >= 0
        assert np.std(e) > 20 and np.std(e) ** 2 > np.mean(e)
        good = m["A_Sum"] > 0
        assert good.mean() > 0.90
        u, v, mix = (m[t][good].astype(float) for t in ["Tau[1]", "Tau[2]", "A_rel(0)"])
        assert np.all((u > 0) & (u < v) & (v < 8e-9))
        assert np.all((mix > 0) & (mix < 1))
        np.testing.assert_allclose(mix + m["A_rel(1)"][good], 1, rtol=2e-6)
        np.testing.assert_allclose(mix, m["A[1]"][good] / m["A_Sum"][good], rtol=2e-6)
        np.testing.assert_allclose(m["tau_Av_Amp"][good], mix * u + (1 - mix) * v, rtol=2e-5)
        np.testing.assert_allclose(
            m["tau_Av_Int"][good],
            (mix * u * u + (1 - mix) * v * v) / (mix * u + (1 - mix) * v),
            rtol=2e-5,
        )
        for i in (1, 2):
            np.testing.assert_allclose(
                m[f"Intensity {i}"], m[f"A[{i}]"] * m[f"Tau[{i}]"] / 80e-12, rtol=2e-6
            )
        np.testing.assert_allclose(m["I_Sum"], m["Intensity 1"] + m["Intensity 2"], rtol=2e-6)
        assert np.median(m["Average life time"][good]) != np.median(m["tau_Av_Int"][good])
    assert np.corrcoef(*[np.log1p(a[ch]["Events"].ravel()) for ch in ("NADH", "FAD")])[0, 1] > 0.4


def test_tree(tmp_path):
    out = tmp_path / "paired"
    meta = generate(out, seed=613, fields=1)
    assert meta["mean_photons"] == 800 and meta["schema"] == "huvec-synthetic/3"
    for record in meta["fields"]:
        for ch in ("NADH", "FAD"):
            assert record["expected_mean_photons"][ch] == pytest.approx(800)
            assert abs(record["observed_mean_photons"][ch] - 800) < 1
    for scale, n, res in [("High", 200, 25000), ("Low", 300, 3000)]:
        tree = out / (scale + "Res_FLIM") / "Sample_Datasets"
        assert len(list(tree.rglob("*.tiff"))) == 8 * 36
        for cond in CONDITIONS:
            root = tree / cond if scale == "High" else tree
            for arm in ("Ctrl", "PBM"):
                for ch in ("NADH", "FAD"):
                    label = f"{arm}_{cond}_PD1_01"
                    folder = root / ch / label
                    assert {f.name for f in folder.iterdir()} == {
                        f"{label}_{k}.tiff" for k in DESCRIPTIONS
                    }
                    with tf.TiffFile(folder / f"{label}_Events.tiff") as t:
                        p = t.pages[0]
                        assert (
                            p.shape == (n, n)
                            and p.dtype == np.float32
                            and p.description == "Events[Cnts]"
                        )
                        assert p.tags["XResolution"].value == (res, 1) and p.tags[
                            "YResolution"
                        ].value == (res, 1)
                        assert (
                            p.tags["ResolutionUnit"].value == 3
                            and "synthetic" in p.software.lower()
                        )
    with pytest.raises(FileExistsError):
        generate(out, seed=613, fields=1)
    with pytest.raises(ValueError):
        generate(tmp_path / "bad", seed=0, fields=0)


def test_schedule_mirrors_exact_multiplicity_and_rejects_unpaired(tmp_path):
    from schema import SCALES, sample_root
    from generate import plan
    import calibrate

    for scale in SCALES:
        for condition in CONDITIONS:
            for ch in ("NADH", "FAD"):
                for dish in (2, 3):
                    last = (
                        sample_root(tmp_path, scale, condition)
                        / ch
                        / f"Ctrl_{condition}_PD{dish}_07"
                    )
                    last.mkdir(parents=True)
    assert len(list(plan(tmp_path, 1, 1))) == 16
    training = list(calibrate.select(tmp_path))
    assert len(training) == 8 and all("_PD3_" not in f.name for _, _, f in training)
    last.rmdir()
    with pytest.raises(ValueError, match="paired"):
        list(plan(tmp_path, 1, 1))


def test_zero_event_pixel_is_not_a_fit():
    from generate import fit_maps

    p = load_profile()
    e = np.full((10, 10), 120)
    e[0, 0] = 0
    m = fit_maps(np.random.default_rng(42), e, p, 0, 0)
    assert all(x[0, 0] == 0 for x in m.values())


def test_reference_mean_independent_of_photon_draw():
    from generate import spatial_means
    from schema import RANKS

    # Known deterministic Poisson means, one draw per pixel.
    lam = spatial_means(np.arange(10000).reshape(100, 100), np.full(RANKS.shape, 135.0))
    assert np.all(lam == 135)
    e = np.random.default_rng(23).poisson(lam)
    assert abs(e.mean() - 135) < 0.6 and abs(e.var() / 135 - 1) < 0.05


def test_profile_schedule_cycles_per_condition():
    from generate import schedule

    profile = load_profile()
    tasks = []
    for b in ("high", "low"):
        for c in CONDITIONS:
            n = np.count_nonzero((profile["branch"] == b) & (profile["condition"] == c))
            tasks.extend((b, c, f"PBM_{c}_PD1_{k:02d}") for k in range(2 * n))
    result = list(schedule(profile, tasks, 723))
    assert result == list(schedule(profile, tasks, 723))
    assert len({r[3] for r in result}) == len(tasks)
    for b in ("high", "low"):
        for c in CONDITIONS:
            pool = set(np.flatnonzero((profile["branch"] == b) & (profile["condition"] == c)))
            draws = [r[4] for r in result if r[:2] == (b, c)]
            assert set(draws[: len(pool)]) == set(draws[len(pool) :]) == pool


def test_sweep_protects_existing_report(tmp_path, monkeypatch):
    import tcspc
    import sys

    output = tmp_path / "report.json"
    monkeypatch.setattr(tcspc, "validate", lambda *args: {"test": 1})
    monkeypatch.setattr(sys, "argv", ["tcspc.py", "validate", "--output", str(output)])
    tcspc.main()
    saved = output.read_bytes()
    with pytest.raises(FileExistsError):
        tcspc.main()
    assert output.read_bytes() == saved


@pytest.mark.parametrize("branch", ["high", "low"])
def test_exposure_changes_counts_only_and_preserves_poisson_snr(branch):
    p = load_profile()
    scenes = [render(p, branch, CONDITIONS[0], 710, mean_photons=mu) for mu in (200, 800, 1600)]
    default = render(p, branch, CONDITIONS[0], 710)
    for ch in ("NADH", "FAD"):
        key = ch + "_expected_events"
        np.testing.assert_array_equal(default[ch]["Events"], scenes[1][ch]["Events"])
        for scene, mu in zip(scenes, (200, 800, 1600)):
            np.testing.assert_array_equal(scene["labels"], default["labels"])
            lam = scene[key].astype(float)
            assert abs(lam.mean() - mu) < mu * 1e-6
            np.testing.assert_allclose(lam / mu, scenes[1][key] / 800, rtol=2e-6)
            m = scene[ch]
            e = m["Events"].astype(float)
            assert abs(e.mean() - mu) < 5 * np.sqrt(mu / e.size)
            # Replay the exact channel draw from the exported expectation.
            child = np.random.SeedSequence(710).spawn(6)[2 if ch == "NADH" else 3]
            np.testing.assert_array_equal(e, np.random.default_rng(child).poisson(lam))
            assert lam.std() > 0.15 * mu
            residual = (e - lam) / np.sqrt(lam)
            assert 0.96 < residual.var() < 1.04
            assert abs(np.corrcoef(residual[1:].ravel(), residual[:-1].ravel())[0, 1]) < 0.03
            assert abs(np.corrcoef(residual[:, 1:].ravel(), residual[:, :-1].ravel())[0, 1]) < 0.03
            for k in ["A_rel(0)", "A_rel(1)", "Tau[1]", "Tau[2]", "tau_Av_Amp", "tau_Av_Int"]:
                np.testing.assert_array_equal(m[k], default[ch][k])
            for k in ("Bkgr_Dec", "Bkgr_IRF", "Shift_IRF"):
                assert not m[k].any()
            np.testing.assert_array_equal(m["I_Sum"], m["Events"])


def test_uniform_background_has_no_raster_ramps():
    from generate import spatial_means
    from schema import RANKS

    score = np.zeros((70, 110))
    score[10:20, 30:55] = 1
    curve = 40 + 500 * RANKS
    result = spatial_means(score, curve)
    assert np.ptp(result[score == 0]) == 0
    assert np.ptp(result[score == 1]) == 0
    assert result[12, 35] > result[0, 0]
    assert result.mean() == pytest.approx(290.0)


@pytest.mark.parametrize("value", [0, -3, np.inf, np.nan, False, [800], np.ones((2, 2))])
def test_invalid_mean_rejected_before_output(tmp_path, value):
    path = tmp_path / "never"
    with pytest.raises(ValueError, match="mean_photons"):
        generate(path, mean_photons=value)
    assert not path.exists()


def test_clean_background_is_uniform_outside_sparse_cells():
    import morphology

    # The sparse field has large empty areas. A scanner pattern, gain texture,
    # random debris or independent read noise would break the common zero floor.
    a, b, labels, _, _ = morphology.low(np.random.default_rng(509), 0.02)
    assert np.any(labels)
    for score in [a, b]:
        assert (score == 0).mean() > 0.85
        assert np.all(score >= 0)
        assert score.max() > 0.2
    n, f, *_ = morphology.high(np.random.default_rng(509), False, 0.15)
    assert all((score == 0).mean() > 0.05 for score in (n, f))


def test_default_timing_has_no_background():
    from tcspc import BACKGROUND_FRACTION, simulate

    assert BACKGROUND_FRACTION == 0
    args = ([[800, 200]], 0.81, 0.45, 2.9, "NADH", 604)
    _, actual = simulate(*args)
    _, clean = simulate(*args, background_fraction=0.0)
    np.testing.assert_array_equal(actual, clean)
    np.testing.assert_array_equal(actual.sum(axis=-1), [[800, 200]])
