"""Scientific and file-contract regressions for the opt-in control fixtures."""

from collections import Counter
from dataclasses import replace
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest
from scipy import ndimage as ndi
import tifffile as tf

import controls
from controlled_model import Design, expose, geometry, rates
from generate import load_profile
from schema import CHANNELS, CONDITIONS, DESCRIPTIONS, DT_NS, PROFILE, sample_root
from tcspc import IRF_CENTER_NS, simulate


@pytest.fixture(scope="module")
def calibration():
    return load_profile()


def miniature_scene(branch="low", qc=False):
    """Small nonuniform specimen for exercising the real export and timing paths."""
    labels = np.zeros((9, 12), dtype=np.uint16)
    labels[2:5, 1:4] = 1
    labels[3:7, 6:9] = 2
    labels[6:9, 2:5] = 3
    rank = np.arange(labels.size).reshape(labels.shape)
    low = np.isin(labels, (1, 3)) & qc
    failed = (labels == 2) & qc
    scene = {"labels": labels, "low_photon": low, "failed_fit": failed}
    if branch == "high":
        nuclei = np.zeros_like(labels, dtype=bool)
        nuclei[[3, 4, 7], [2, 7, 3]] = True
        scene.update(nuclei=nuclei, network=np.roll(nuclei, 1, axis=1))
    for ch in CHANNELS:
        raw = (100 + rank * (1 if ch == "NADH" else 0.5)).astype(float)
        raw[0, 0] = 0
        scene[ch + "_rate"] = raw
        scene[ch + "_short_ns"] = 0.4 + rank / 1_000
        scene[ch + "_long_ns"] = 2.6 + rank / 500
        scene[ch + "_baseline_alpha"] = 0.75 + rank / 2_000
        scene[ch + "_chi2"] = np.where(failed, 4.0, 1.05)
    return scene


@pytest.fixture
def miniature_geometry(monkeypatch):
    """Keep file tests small while using unmodified planning and exposure code."""
    calls = []

    def place(profile, branch, design, seed, *, edge=False, closing=False, qc=False):
        calls.append((branch, seed, edge, closing, qc))
        selected = np.flatnonzero(
            (profile["branch"] == branch) & (profile["condition"] == design.condition)
        )
        source = dict(
            profile_index=int(selected[0]), secondary_index=int(selected[1]), mix=0.1
        )
        return miniature_scene(branch, qc), source

    monkeypatch.setattr(controls, "geometry", place)
    return calls


def read_scene(root, record):
    path = root / "Reference" / record["branch"] / record["label"] / "scene.npz"
    with np.load(path, allow_pickle=False) as data:
        return dict(data)


def analysis_maps(root, record, condition, ch):
    label = record["label"]
    directory = sample_root(root, record["branch"], condition) / ch / label
    return {key: tf.imread(directory / f"{label}_{key}.tiff") for key in DESCRIPTIONS}


def test_default_design_matches_controlled_experiments():
    design = Design()
    design.check()
    assert (design.mean_photons, design.dishes, design.fields) == (800, 4, 2)
    assert (design.effect_ns, design.gallery_effect_ns) == (0.050, 0.040)
    assert (design.dish_sd_ns, design.field_sd_ns) == (0.020, 0.015)
    assert (design.shift_rows, design.shift_cols, design.shift_field) == (1, 0, 3)
    assert (design.low_fraction, design.fail_fraction, design.low_photons) == (
        0.04,
        0.04,
        74.4,
    )
    assert design.failed_chi2 == 4

    gallery = list(controls.plan("Gallery", design))
    assert Counter((b, arm) for b, arm, *_ in gallery) == {
        ("high", "Ctrl"): 2,
        ("high", "PBM"): 2,
        ("low", "Ctrl"): 1,
        ("low", "PBM"): 1,
    }
    assert controls.LEVELS == (1, 0.5, 0.25, 0.1)
    dish = list(controls.plan("Dish", design))
    assert len(dish) == 16 and all(row[0] == "low" for row in dish)
    assert dish[2][1:4] == ("Ctrl", 2, 1)
    assert set(Counter((arm, d) for _, arm, d, *_ in dish).values()) == {2}
    for first, second in zip(dish[::2], dish[1::2]):
        assert first[-2] == second[-2] and first[-1] != second[-1]
    assert len({row[-2] for row in dish}) == 8


def test_qc_selectivity_and_per_cell_photon_budget(calibration):
    design = Design(low_fraction=0.30, fail_fraction=0.35)
    scene, _ = geometry(calibration, "low", design, 706, closing=True, qc=True)
    clean, _ = geometry(calibration, "low", design, 706, closing=True, qc=False)
    labels = scene["labels"]
    low, failed = scene["low_photon"], scene["failed_fit"]
    np.testing.assert_array_equal(labels, clean["labels"])
    assert low.any() and failed.any() and not np.any(low & failed)
    assert not (clean["low_photon"] | clean["failed_fit"]).any()
    assert np.all(labels[low | failed] > 2)  # includes protection of the closing pair
    for mask in (low, failed):
        np.testing.assert_array_equal(mask, np.isin(labels, np.unique(labels[mask])))
    for ch in CHANNELS:
        rate = rates(scene, ch, design, 1)
        assert rate.mean() == pytest.approx(design.mean_photons)
        for k in np.unique(labels[low]):
            assert rate[labels == k].mean() == pytest.approx(design.low_photons)
        np.testing.assert_array_equal(scene[ch + "_rate"], clean[ch + "_rate"])
        np.testing.assert_array_equal(
            scene[ch + "_chi2"][~failed], clean[ch + "_chi2"][~failed]
        )
        assert np.all(scene[ch + "_chi2"][failed] == design.failed_chi2)
        assert np.all(scene[ch + "_chi2"][~failed] < 3)


def test_bundled_calibration_and_high_resolution_truth(calibration):
    design = Design(condition=CONDITIONS[-1])
    scene, trace = geometry(calibration, "high", design, 137, edge=True)
    for index in (trace["profile_index"], trace["secondary_index"]):
        assert calibration["branch"][index] == "high"
        assert calibration["condition"][index] == design.condition
    assert 0.06 <= trace["mix"] <= 0.22
    labels = scene["labels"]
    nuclei, network = scene["nuclei"], scene["network"]
    assert labels.shape == (200, 200)
    assert set(np.unique(labels)) == {0, 1, 2}
    assert np.any(labels[[0, -1], :]) or np.any(labels[:, [0, -1]])
    assert not np.any(nuclei & network)
    assert set(labels[nuclei]) == set(labels[network]) == {1, 2}
    assert not np.any((nuclei | network) & (labels == 0))

    tracks = scene["centerlines_yx_px"]
    indices = np.rint(tracks).astype(int)
    tube_ids = scene["tube_labels"][indices[..., 0], indices[..., 1]]
    ids = np.broadcast_to(np.arange(1, len(tracks) + 1)[:, None], tube_ids.shape)
    np.testing.assert_array_equal(tube_ids, ids)
    assert ndi.label(network, structure=np.ones((3, 3), bool))[1] == len(tracks)
    assert np.all(np.linalg.norm(np.diff(tracks, axis=1), axis=2).sum(axis=1) > 0)

    for ch in CHANNELS:
        rate = rates(scene, ch, design, 0.25, s1=True)
        for mask, budget in (
            (labels == 0, 150),
            (nuclei, 260),
            (network, 900),
            ((labels > 0) & ~(nuclei | network), 380),
        ):
            assert rate[mask].mean() == pytest.approx(0.25 * budget)


@pytest.mark.parametrize("ch", CHANNELS)
def test_events_amplitudes_and_lifetimes_share_the_same_photons(ch):
    scene = miniature_scene(qc=True)
    maps, truth = expose(scene, ch, Design(), seed=23)
    counts = maps["Events"]
    mean = truth[ch + "_expected_events"]
    latent = truth[ch + "_true_tau_ns"]
    alpha = truth[ch + "_true_alpha"]
    t1, t2 = scene[ch + "_short_ns"], scene[ch + "_long_ns"]
    assert set(maps) == set(DESCRIPTIONS)
    assert all(m.shape == counts.shape and m.dtype == np.float32 for m in maps.values())
    valid = counts > 0
    assert not valid[0, 0] and np.all(valid[1:])
    assert all(np.all(m[~valid] == 0) for m in maps.values())
    rng = np.random.default_rng(23)
    np.testing.assert_array_equal(counts, rng.poisson(mean))
    np.testing.assert_allclose(latent, alpha * t1 + (1 - alpha) * t2, rtol=1e-13)
    short = rng.binomial(counts.astype(int), alpha * t1 / latent)
    np.testing.assert_array_equal(maps["Intensity 1"], short)
    np.testing.assert_array_equal(maps["Intensity 2"], counts - short)
    np.testing.assert_array_equal(maps["I_Sum"], counts)
    observed_amp = maps["A_rel(0)"][valid]
    observed_tau = observed_amp * t1[valid] + (1 - observed_amp) * t2[valid]
    intensity_tau = (
        short[valid] * t1[valid] + (counts[valid] - short[valid]) * t2[valid]
    ) / counts[valid]
    np.testing.assert_allclose(maps["tau_Av_Amp"][valid] * 1e9, observed_tau, rtol=2e-6)
    np.testing.assert_allclose(
        maps["tau_Av_Int"][valid] * 1e9, intensity_tau, rtol=2e-6
    )
    np.testing.assert_allclose(
        maps["Average life time"][valid] * 1e9, IRF_CENTER_NS + intensity_tau, rtol=2e-6
    )
    np.testing.assert_allclose(maps["A_Sum"], maps["A[1]"] + maps["A[2]"], rtol=2e-6)
    np.testing.assert_allclose(
        (maps["A_rel(0)"] + maps["A_rel(1)"])[valid], 1, rtol=2e-6
    )
    for i, tau in ((1, t1), (2, t2)):
        np.testing.assert_allclose(
            maps[f"A[{i}]"] * tau / DT_NS, maps[f"Intensity {i}"], rtol=2e-6
        )
    for key in ("Bkgr_Dec", "Bkgr_IRF", "Shift_IRF"):
        assert not maps[key].any()


def test_latent_lifetime_effect_and_registration_coordinates():
    scene = miniature_scene()
    design = Design()
    base, before = expose(scene, "NADH", design, 918)
    treated, after = expose(scene, "NADH", design, 918, delta_ns=0.05)
    inside = scene["labels"] > 0
    np.testing.assert_allclose(
        after["NADH_true_tau_ns"] - before["NADH_true_tau_ns"],
        0.05 * inside,
        atol=1e-13,
    )
    np.testing.assert_array_equal(
        before["NADH_expected_events"], after["NADH_expected_events"]
    )
    np.testing.assert_array_equal(base["Events"], treated["Events"])
    np.testing.assert_array_equal(base["I_Sum"], treated["I_Sum"])
    shift = (1, -2)
    fad, reference = expose(scene, "FAD", design, 919)
    shifted, detector = expose(scene, "FAD", design, 919, delta_ns=0.05, shift=shift)
    for key, image in fad.items():
        np.testing.assert_array_equal(shifted[key], np.roll(image, shift, axis=(0, 1)))
    np.testing.assert_array_equal(
        detector["FAD_expected_events"],
        np.roll(reference["FAD_expected_events"], shift, axis=(0, 1)),
    )
    for key in ("FAD_true_alpha", "FAD_true_tau_ns"):
        np.testing.assert_array_equal(detector[key], reference[key])
    with pytest.raises(ValueError, match="lifetime shift"):
        expose(scene, "NADH", design, 918, delta_ns=10)


def test_dish_records_preserve_allocation(tmp_path, miniature_geometry):
    root = tmp_path / "dish"
    design = replace(Design(), mean_photons=30)
    fields = controls.generate_controls(root, design, preset="dish")["sets"]["Dish"]
    assert len(fields) == len(miniature_geometry) == 16
    assert len({field["count_seed"] for field in fields}) == 16
    for field in fields:
        assert field["effect_ns"] == (design.effect_ns if field["arm"] == "PBM" else 0)
        assert field["delta_ns"] == pytest.approx(
            field["effect_ns"] + field["dish_offset_ns"] + field["field_offset_ns"]
        )
        assert (field["shift_rows"], field["shift_cols"]) == (
            (1, 0) if field["index"] == 3 else (0, 0)
        )
        scene = read_scene(root / "Dish", field)
        assert not (scene["low_photon"] | scene["failed_fit"]).any()
        for row in controls.cell_rows(scene, scene, field):
            mask = scene["labels"] == row["cell"]
            for ch in CHANNELS:
                detector = scene[ch + "_expected_events"]
                translated = (
                    np.roll(mask, field["shift_rows"], axis=0) if ch == "FAD" else mask
                )
                assert row[ch + "_observed_frame_expected_counts"] == pytest.approx(
                    detector[mask].mean()
                )
                assert row[ch + "_specimen_expected_counts"] == pytest.approx(
                    detector[translated].mean()
                )


def test_sweep_keeps_one_scene_and_uses_independent_exposures(
    tmp_path, miniature_geometry
):
    root = tmp_path / "sweep"
    design = replace(Design(), mean_photons=120)
    fields = controls.generate_controls(root, design, preset="sweep")["sets"]["Sweep"]
    assert len(fields) == 8 and len(miniature_geometry) == 2
    assert len({field["count_seed"] for field in fields}) == 8
    for branch in ("high", "low"):
        records = [field for field in fields if field["branch"] == branch]
        assert [field["scale"] for field in records] == list(controls.LEVELS)
        assert len({field["scene_seed"] for field in records}) == 1
        assert (
            len({(f["profile_index"], f["secondary_index"], f["mix"]) for f in records})
            == 1
        )
        reference = read_scene(root / "Sweep", records[0])
        for field in records:
            scene = read_scene(root / "Sweep", field)
            np.testing.assert_array_equal(scene["labels"], reference["labels"])
            for ch in CHANNELS:
                rate = scene[ch + "_expected_events"]
                np.testing.assert_allclose(
                    rate, reference[ch + "_expected_events"] * field["scale"]
                )
                np.testing.assert_array_equal(
                    scene[ch + "_true_tau_ns"], reference[ch + "_true_tau_ns"]
                )
                np.testing.assert_array_equal(
                    scene[ch + "_true_alpha"], reference[ch + "_true_alpha"]
                )
                maps = analysis_maps(root / "Sweep", field, design.condition, ch)
                count_seed = controls.stream(field["count_seed"], ch)
                np.testing.assert_array_equal(
                    maps["Events"], np.random.default_rng(count_seed).poisson(rate)
                )


def test_gallery_exports_timing_and_isolated_negative_inputs(
    tmp_path, miniature_geometry, monkeypatch
):
    design = replace(Design(), mean_photons=90)
    gallery = list(controls.plan("Gallery", design))
    sample = [
        next(row for row in gallery if row[0] == b and row[1] == "PBM")
        for b in ("high", "low")
    ]
    monkeypatch.setattr(controls, "plan", lambda *_: iter(sample))
    root = tmp_path / "gallery"
    meta = controls.generate_controls(
        root, design, preset="gallery", decays=True, negatives=True
    )
    manifest = root / "SYNTHETIC.json"
    assert json.loads(manifest.read_text()) == meta
    assert not (root / "SYNTHETIC_INCOMPLETE.txt").exists()
    assert meta["profile_sha256"] == hashlib.sha256(PROFILE.read_bytes()).hexdigest()

    for record in meta["sets"]["Gallery"]:
        scene = read_scene(root / "Gallery", record)
        ref = root / "Gallery" / "Reference" / record["branch"] / record["label"]
        for ch in CHANNELS:
            maps = analysis_maps(root / "Gallery", record, design.condition, ch)
            with np.load(ref / f"{ch}_tcspc.npz", allow_pickle=False) as decay:
                assert decay["counts"].dtype == np.uint32
                assert decay["counts"].shape == (*scene["labels"].shape, 313)
                np.testing.assert_array_equal(
                    decay["counts"].sum(axis=-1), maps["Events"]
                )
                valid = maps["Events"] > 0
                expected = simulate(
                    maps["Events"],
                    np.where(valid, maps["A_rel(0)"], 0.8),
                    np.where(valid, maps["Tau[1]"].astype(float) * 1e9, 0.4),
                    np.where(valid, maps["Tau[2]"].astype(float) * 1e9, 2.6),
                    ch,
                    controls.stream(record["count_seed"], ch, "decay"),
                    short_counts=maps["Intensity 1"],
                )[1]
                np.testing.assert_array_equal(decay["counts"], expected)

    for name, branch in (("ScaleMismatch", "high"), ("MixedUnits", "low")):
        record = next(r for r in meta["sets"]["Gallery"] if r["branch"] == branch)
        label = record["label"]
        assert meta["invalid_source"][name] == {"branch": branch, "label": label}
        for ch in CHANNELS:
            copied = root / "Invalid" / name / ch
            assert [path.name for path in copied.iterdir()] == [label]
            original = (
                sample_root(root / "Gallery", branch, design.condition) / ch / label
            )
            for src in sorted(original.glob("*.tiff")):
                dst = copied / label / src.name
                if name == "ScaleMismatch" and ch == "FAD":
                    with tf.TiffFile(src) as good, tf.TiffFile(dst) as bad:
                        for key in ("XResolution", "YResolution"):
                            assert good.pages[0].tags[key].value == (25000, 1)
                            assert bad.pages[0].tags[key].value == (20000, 1)
                    np.testing.assert_array_equal(tf.imread(dst), tf.imread(src))
                elif (
                    name == "MixedUnits"
                    and ch == "NADH"
                    and src.name.endswith("_tau_Av_Amp.tiff")
                ):
                    np.testing.assert_allclose(tf.imread(dst), tf.imread(src) * 1e9)
                else:
                    assert dst.read_bytes() == src.read_bytes()

    before = manifest.read_bytes()
    with pytest.raises(FileExistsError):
        controls.generate_controls(root, design, preset="gallery")
    assert manifest.read_bytes() == before


@pytest.mark.parametrize(
    "options",
    [
        {"preset": "unknown"},
        {"preset": "dish", "negatives": True},
        {"design": Design(shift_field=17)},
        {"design": Design(dishes=0)},
        {"design": Design(low_photons=100)},
        {"design": Design(mean_photons=float("nan"))},
    ],
)
def test_invalid_options_do_not_create_a_destination(tmp_path, options):
    root = tmp_path / "invalid"
    with pytest.raises(ValueError):
        controls.generate_controls(root, **options)
    assert not root.exists()


def test_interrupted_generation_does_not_publish_a_completed_dataset(
    tmp_path, monkeypatch
):
    root = tmp_path / "interrupted"

    def interrupted(folder, *_):
        folder.mkdir()
        (folder / "partial.tif").write_bytes(b"partial")
        raise OSError("simulated export interruption")

    monkeypatch.setattr(controls, "build_set", interrupted)
    with pytest.raises(OSError, match="export interruption"):
        controls.generate_controls(root, preset="gallery")
    assert not (root / "SYNTHETIC.json").exists()
    if root.exists():
        assert (root / "SYNTHETIC_INCOMPLETE.txt").is_file()
        with pytest.raises(FileExistsError):
            controls.generate_controls(root, preset="gallery")
        assert (root / "Gallery" / "partial.tif").read_bytes() == b"partial"


def test_partial_manifest_write_is_never_published(tmp_path, monkeypatch):
    root = tmp_path / "interrupted-manifest"
    write_text = Path.write_text

    def interrupt_manifest(path, data, *args, **kwargs):
        if "SYNTHETIC.json" in path.name:
            write_text(path, data[:12], *args, **kwargs)
            raise OSError("simulated manifest write interruption")
        return write_text(path, data, *args, **kwargs)

    monkeypatch.setattr(controls, "build_set", lambda *_: [])
    monkeypatch.setattr(Path, "write_text", interrupt_manifest)
    with pytest.raises(OSError, match="manifest write interruption"):
        controls.generate_controls(root, preset="gallery")
    assert not (root / "SYNTHETIC.json").exists()
    if root.exists():
        assert (root / "SYNTHETIC_INCOMPLETE.txt").is_file()


def test_explicit_tcspc_components_survive_chunk_boundaries(monkeypatch):
    class FixedArrivals:
        def exponential(self, lifetimes):
            return lifetimes

        def normal(self, center, sigma, size):
            return np.full(size, center)

    events = np.array([[0, 7, 3], [5, 0, 6]])
    short = np.array([[0, 2, 3], [0, 0, 4]])
    monkeypatch.setattr(np.random, "default_rng", lambda *_: FixedArrivals())
    time, hist = simulate(
        events,
        0.0,
        0.5,
        1.5,
        "NADH",
        18,
        period_ns=10,
        bin_width_ns=0.5,
        chunk_events=4,
        short_counts=short,
    )
    expected = np.zeros(hist.shape, dtype=np.uint32)
    expected[..., 5] = short  # 2 ns IRF center plus 0.5 ns
    expected[..., 7] = events - short  # 2 ns IRF center plus 1.5 ns
    np.testing.assert_array_equal(hist, expected)
    np.testing.assert_allclose(time[[5, 7]], [2.75, 3.75])


@pytest.mark.parametrize("short, background", [([[3]], 0), ([[0.5]], 0), ([[1]], 0.08)])
def test_tcspc_rejects_inconsistent_component_counts(short, background):
    with pytest.raises(ValueError, match="short counts"):
        simulate([[2]], 0.8, 0.45, 3.2, "NADH", 17, background, short_counts=short)


def test_cli_accepts_fractional_photon_budget(tmp_path, monkeypatch):
    output = tmp_path / "fractional"
    received = {}

    def capture(**kwargs):
        received.update(kwargs)
        return {"sets": {}}

    monkeypatch.setattr(controls, "generate_controls", capture)
    controls.main(
        ["--output", str(output), "--preset", "sweep", "--mean-photons=437.5"]
    )
    assert received["design"].mean_photons == 437.5
    assert received["output"] == output and received["preset"] == "sweep"


def test_export_audit_detects_a_silent_count_edit(tmp_path):
    """Exercise the independent auditor on real 200 and 300 pixel images."""
    from audit_controls import audit, AuditError

    root = tmp_path / "audit"
    controls.generate_controls(root, preset="gallery", negatives=True)
    report = audit(root)
    assert report["checked"]["fields"] == 6
    assert report["checked"]["negative_fixture_tiffs"] == 72
    file = next((root / "Gallery" / "LowRes_FLIM").rglob("*_Events.tiff"))
    image = tf.memmap(file, mode="r+")
    image[0, 0] += 1
    image.flush()
    del image
    with pytest.raises(AuditError, match="seeded Poisson counts"):
        audit(root)
