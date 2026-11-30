"""Compare the shipped MATLAB numerical functions with NumPy on both sample acquisitions.

Run with Python, NumPy, SciPy, tifffile and octave-cli on the executable path.
The optional argument is the src/FLIM_Pipeline directory of the checkout.
"""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.io import loadmat, savemat
import tifffile

TOKENS = {
    "I_Sum": "iSum",
    "A_rel(0)": "aRel0",
    "A_rel(1)": "aRel1",
    "Tau[1]": "tau1",
    "Tau[2]": "tau2",
    "tau_Av_Int": "tauAvInt",
    "tau_Av_Amp": "tauAvAmp",
}
LIFETIMES = ("tau1", "tau2", "tauAvInt", "tauAvAmp")
OCTAVE_DRIVER = r"""
root = getenv('FLIM_EXAMPLE_PIPELINE');
addpath(root, genpath(fullfile(root, 'functions')));
load('input.mat');
dataset = discoverDataset(fullfile(root, 'examples', 'private_figure_example_dataset', folder));
assert(numel(dataset.labels) == 1 && strcmp(dataset.labels{1}, sample_label));
config = getDefaultConfig();
assert(strcmp(config.qc.declaredOrrConvention, 'NAD(P)H/FAD'));
modeInfo = detectResolutionMode(pixel_size_um, 'ThresholdUm', config.resolutionModeThresholdUm);
assert(strcmp(modeInfo.mode, expected_mode));
assert(strcmp(modeInfo.source, 'pixel-size-threshold'));
maps = computeMetabolicFormulaImages(nadh, fad);
assert(~isfield(maps, 'ORR_0'));
maps.FLIRR2 = safeRatio(nadh.aRel1, fad.aRel1);
% Programmed cytoplasm: check the shared map against independently defined
% pixelwise N/F ratios and verify that increasing NADH increases the ratio.
probeN = struct('iSum', [4, 2, 6; 6, 0, 8], 'aRel0', ones(2, 3), 'aRel1', ones(2, 3));
probeF = struct('iSum', [2, 1, 3; 3, 2, 4], 'aRel0', ones(2, 3));
cellMask = logical([1, 1, 1; 1, 1, 0]);
nucleusMask = logical([0, 1, 0; 0, 0, 0]);
cytoplasmMask = cellMask & ~nucleusMask;
probe = computeMetabolicFormulaImages(probeN, probeF);
expectedProbe = [2, 2, 2; 2, 0, 2];
assert(isequal(probe.ORR(cytoplasmMask), expectedProbe(cytoplasmMask)));
probeN.iSum(cytoplasmMask) = probeN.iSum(cytoplasmMask) + 2;
shifted = computeMetabolicFormulaImages(probeN, probeF);
assert(all(shifted.ORR(cytoplasmMask) > probe.ORR(cytoplasmMask)));
% Test the actual low-res per-cell export and OMI inputs on a tiny mask.
fields = {'events', 'iSum', 'aRel0', 'aRel1', 'tau1', 'tau2', 'tauAvInt', 'tauAvAmp', 'xi2'};
lowN = struct(); lowF = struct();
for k = 1:numel(fields)
    lowN.(fields{k}) = ones(2, 2); lowF.(fields{k}) = ones(2, 2);
end
lowN.iSum = [2, 8; 4, 0]; lowF.iSum = [1, 2; 2, 4];
lowN.tauAvAmp = [1, 2; 3, 4]; lowF.tauAvAmp = [0.5, 0.5; 1, 1];
seg = struct('labeledMask', [1, 1; 2, 2], 'numCells', 2, 'areas_px', [2, 2], ...
    'eccentricity', [0, 0], 'circularity', [1, 1], 'cellIDs', {{'c1', 'c2'}});
metrics = computeLowResMetrics(lowN, lowF, seg, config);
assert(isequal(metrics.ORR, [3, 1]));
assert(~isfield(metrics, 'ORR_0'));
legacy_omi = calculateOMIIndex([3, 1], [1.5, 3.5], [0.5, 1]);
assert(isequaln(metrics.OMI_Index, legacy_omi));
% Exercise actual zonal functions with a tiny programmed mask and confirm
% the historical bounded derivatives are absent, while other metrics remain.
tinyCell = logical([1, 1, 1; 0, 1, 1]);
tinyNucleus = logical([0, 1, 0; 0, 0, 0]);
tinyMito = logical([1, 0, 1; 0, 1, 0]);
zonal = analyzeZonalMetabolism(probeN.iSum, ones(2, 3), probeF.iSum, ...
    ones(2, 3), ones(2, 3), ones(2, 3), tinyCell, tinyNucleus, 1, config);
assert(~isfield(zonal, 'perinuclearORR') && ~isfield(zonal, 'redoxRatioZonalIndex'));
assert(isfield(zonal, 'NADHLifetimeRatio') && isfield(zonal, 'FLIRRRatio'));
mito = analyzeMitoZonalDistribution(probeN.iSum, ones(2, 3), probeF.iSum, ...
    ones(2, 3), tinyMito, tinyCell, tinyNucleus, 1, config);
assert(~isfield(mito, 'RedoxRatio_Mito_Perinuclear'));
assert(isfield(mito, 'NADH_Mito_Peripheral_lifetime_ns'));
assert(isequal(resolveOrrDisplayRange([0, 2; 5, NaN], true(2, 2)), [0, 5]));
assert(isequal(resolveOrrDisplayRange([2, 2], [1, 1]), [1.5, 2.5]));
assert(isempty(resolveOrrDisplayRange([NaN, 2], [1, 0])));
names = {'tau1', 'tau2', 'tauAvInt', 'tauAvAmp'};
for i = 1:numel(names)
    key = names{i};
    [maps.(['N_' key]), ninfo] = convertLifetimeImageToNanoseconds(nadh.(key), 'auto');
    [maps.(['F_' key]), finfo] = convertLifetimeImageToNanoseconds(fad.(key), 'auto');
    assert(strcmp(ninfo.resolvedInputUnit, 'seconds') && ninfo.scaleToNanoseconds == 1e9);
    assert(strcmp(finfo.resolvedInputUnit, 'seconds') && finfo.scaleToNanoseconds == 1e9);
end
edge = safeRatio([0, 3, 1, Inf, NaN, 6], [1, 0, -2, 3, 4, 2]);
assert(isequaln(edge, [0, NaN, NaN, NaN, NaN, 3]));
assert(isequal(safeRatio([2, 4], 2), [1, 2]));
assert(isequal(safeRatio(6, [1, 2]), [6, 3]));
assert(strcmp(detectResolutionMode(1).mode,'lowres'));
try
    convertLifetimeImageToNanoseconds([1e-5, 1e-5], 'auto');
    error('example:AmbiguousUnitAccepted', 'Ambiguous auto units should fail');
catch err
    assert(strcmp(err.identifier, 'convertLifetimeImageToNanoseconds:AmbiguousAutoUnit'));
end
save('-mat7-binary', 'output.mat', '-struct', 'maps');
"""

# Octave may lack the MATLAB Image Processing Toolbox. This tiny test-only
# adapter supplies centroids for the two programmed cells; ORR and OMI are
# still calculated by the shipped MATLAB functions without replacement.
REGIONPROPS_STUB = r"""
function result = regionprops(labels, property)
assert(strcmp(property, 'Centroid'));
ids = unique(labels(:)); ids(ids == 0) = [];
result = repmat(struct('Centroid', []), numel(ids), 1);
for i = 1:numel(ids)
    [y, x] = find(labels == ids(i));
    result(i).Centroid = [mean(x), mean(y)];
end
end
"""

# Exact Euclidean distance on a tiny fixture, used only to exercise the
# unchanged region geometry when Octave lacks Image Processing Toolbox.
BWDIST_STUB = r"""
function out = bwdist(mask)
[yy, xx] = ndgrid(1:size(mask, 1), 1:size(mask, 2));
[y, x] = find(mask); out = inf(size(mask));
for k = 1:numel(y)
    out = min(out, sqrt((yy - y(k)).^2 + (xx - x(k)).^2));
end
end
"""


def reference_ratio(a, b):
    valid = np.isfinite(a) & np.isfinite(b) & (b > 0)
    return np.divide(a, b, out=np.full(a.shape, np.nan), where=valid)


def read_acquisition(sample_root, rows):
    channels = {"NADH": {}, "FAD": {}}
    size_um = None
    for row in rows:
        path = sample_root / row["archive_relative_path"]
        if hashlib.sha256(path.read_bytes()).hexdigest() != row["source_sha256"]:
            raise ValueError(f"Checksum mismatch for {path}")
        with tifffile.TiffFile(path) as tf:
            page = tf.pages[0]
            unit = int(page.tags["ResolutionUnit"].value)
            numerator, denominator = page.tags["XResolution"].value
            y_numerator, y_denominator = page.tags["YResolution"].value
            if (
                unit not in (2, 3)
                or numerator * y_denominator != y_numerator * denominator
            ):
                raise ValueError(f"Unsupported calibration in {path}")
            pitch = (25400.0 if unit == 2 else 10000.0) * denominator / numerator
            if size_um is not None and not np.isclose(pitch, size_um, rtol=1e-10):
                raise ValueError(f"Inconsistent pixel size in {path}")
            size_um = pitch
            if row["token"] in TOKENS:
                channels[row["channel"]][TOKENS[row["token"]]] = page.asarray().astype(
                    np.float64
                )
    return channels["NADH"], channels["FAD"], size_um


def verify(pipeline):
    sample = pipeline / "examples/private_figure_example_dataset"
    with (sample / "sample_manifest.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    octave = shutil.which("octave-cli")
    if octave is None:
        raise RuntimeError("Install GNU Octave and add octave-cli to PATH")
    report = []
    for run, mode in (("lowres", "lowres"), ("highres_50P_18h", "highres")):
        batch = [r for r in rows if r["source_run"] == run]
        if len(batch) != 18:
            raise ValueError(f"Expected 18 maps for {run}, found {len(batch)}")
        n, f, pitch = read_acquisition(sample, batch)
        expected = {
            "ORR": reference_ratio(n["iSum"], f["iSum"]),
            "NADH_MetInd": reference_ratio(n["aRel0"], n["aRel1"]),
            "FLIRR": reference_ratio(n["aRel1"], f["aRel0"]),
            "FLIRR2": reference_ratio(n["aRel1"], f["aRel1"]),
        }
        for prefix, channel in (("N", n), ("F", f)):
            for key in LIFETIMES:
                expected[prefix + "_" + key] = channel[key] * 1e9
        with TemporaryDirectory(prefix="flim-octave-") as tmp:
            work = Path(tmp)
            savemat(
                work / "input.mat",
                {
                    "nadh": n,
                    "fad": f,
                    "pixel_size_um": pitch,
                    "expected_mode": mode,
                    "folder": run,
                    "sample_label": batch[0]["canonical_sample_label"],
                },
            )
            (work / "verify.m").write_text(OCTAVE_DRIVER)
            (work / "regionprops.m").write_text(REGIONPROPS_STUB)
            (work / "bwdist.m").write_text(BWDIST_STUB)
            subprocess.run(
                [octave, "--no-init-file", "--quiet", "verify.m"],
                cwd=work,
                check=True,
                env={**os.environ, "FLIM_EXAMPLE_PIPELINE": str(pipeline)},
            )
            observed = loadmat(work / "output.mat")
        max_error = 0.0
        for key, arr in expected.items():
            other = observed[key]
            np.testing.assert_array_equal(
                np.isfinite(other), np.isfinite(arr), err_msg=key
            )
            np.testing.assert_allclose(
                other, arr, rtol=1e-12, atol=0, equal_nan=True, err_msg=key
            )
            max_error = max(max_error, float(np.nanmax(np.abs(other - arr))))
        report.append(
            dict(
                acquisition=run,
                mode=mode,
                pixel_size_um=pitch,
                input_tiffs=len(batch),
                output_maps=len(expected),
                pixels_per_map=expected["ORR"].size,
                values_compared=sum(a.size for a in expected.values()),
                max_absolute_error=max_error,
            )
        )
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "pipeline", nargs="?", type=Path, default=Path(__file__).resolve().parents[1]
    )
    print(json.dumps(verify(parser.parse_args().pipeline.resolve()), indent=2))
