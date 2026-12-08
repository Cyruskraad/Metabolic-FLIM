# Metabolic FLIM Pipeline

This MATLAB backend reads paired NAD(P)H and flavin-channel fitted TIFF maps
and extracts whole-cell or subcellular optical measurements. Spatial
calibration routes the acquisition to its analysis branch. The run manifest
records the effective configuration, input inventory and resulting files.

## Large_FOV classical masks

The built-in classical adapter version 1.1.0 thresholds the preprocessed
NADH Events image with Otsu's method and opens the mask with a disk of
radius two pixels. Version 1.0.0 also closed the mask, which could bridge
gaps between distinct cells. The shared watershed, hole filling, area and
signal filters are unchanged. This affects explicit classical runs and
automatic fallback to that route. Check the adapter version in saved results
before comparing cell labels across runs. For exact historical reproduction
use backend `811d264` with the original settings. Retain the original masks.

## Requirements and entry points

The December 2026 verification used MATLAB R2025b Update 4 (the archived
engineering verification of August 2026 used Update 5). The main dependencies
are Image Processing Toolbox, Statistics and Machine Learning Toolbox, and the
branch-specific Cellpose or U-Net dependencies. High-resolution AI segmentation
needs separately supplied adapter code and a trained model; `selfTest` reports
it as missing until `config.segmentationDependencyDir` points to it. Wavelet
Toolbox is needed only for the optional photon-count overlay backgrounds
(`display.channelIntensityViews = true`).

```matlab
pipelineDir = fullfile(pwd, 'src', 'FLIM_Pipeline');
addpath(pipelineDir);
addpath(genpath(fullfile(pipelineDir, 'functions')));

config = getDefaultConfig();
datasetRoot = '/path/to/paired-fitted-tiffs';
preflight = preflightFlimAnalysis(datasetRoot, config);
run = runFlimAnalysis(datasetRoot, config);
```

The dataset root contains the existing `NADH/<sample-label>/` and
`FAD/<sample-label>/` directory structure. Run `selfTest.m` to inspect
dependency readiness. Use the adjacent synthetic fixture generator and
`runtests(fullfile(pipelineDir, 'tests'))` for source-level checks.

## Outputs added in December 2026

Every run now also writes the following. None of them changes an existing per-cell value or the legacy statistics; on the full 214-acquisition study, all 9,614 cells and every legacy statistic were bit-identical with and without these additions.

| Output | What it contains | Configuration |
|---|---|---|
| `<sample>/<sample>_CellLabels.tif` and, at high resolution, `_NucleusMask.tif`, `_CytoplasmMask.tif`, `_MitoMask.tif` | The masks used for measurement as lossless LZW TIFFs (16-bit labels, 8-bit masks) with physical resolution tags, plus `_LabelMasks.json` with SHA-256 digests. `SingleCellTable.csv` links each measured cell to its label and field image; custom cell IDs need not encode the label. | `output.saveLabelMasks` (default `true`) |
| `AcquisitionAwareStatistics.csv/.mat` | For every endpoint and Control/treatment pair: a random-intercept mixed model with the acquisition as the cluster (REML, Satterthwaite df), a Welch test on acquisition medians, an acquisition-cluster bootstrap interval, the intraclass correlation and the design effect. A repetition-rate label (for example `80 MHz`) that varies within a pair is added as a blocking effect. | `stats.acquisitionAware.*` |
| `ChannelRegistrationQC.csv/.mat` | Per acquisition, the sub-pixel NAD(P)H-to-FAD shift estimated by cross-correlation, its peak correlation, whether it is determined (correlation at least 0.2) and whether it is within tolerance (0.5 pixel). An image-based consistency check, not a calibration. | `registration.*` |
| `ORR_RatioOfSums` (Large_FOV), `MitoNetworkLength_perCellArea_um_inv`, `MitoNetworkLength_perMitoArea_um_inv` (high resolution), `TouchesImageBorder` (both) | Ratio of summed intensities as an ORR sensitivity output, size-normalized network length, and an edge-contact flag. Kept out of the legacy statistics panel; analysed by the acquisition-aware statistics. | always on |

Opt-in options: `highRes.zonePartition = 'exclusive'` assigns pixels shared by the perinuclear and peripheral bands to the strictly nearer boundary, so paired zonal comparisons use disjoint pixels; `lowRes.preserveSegmenterInstances = true` keeps Cellpose instance labels separate instead of merging touching instances through binarization.

Why the acquisition-aware output matters: cells imaged in one field share preparation and imaging conditions. In simulations of the Large_FOV design without a true effect, a cell-level Mann–Whitney test rejected in 57–85% of datasets when fields explained 5–50% of the variance; the mixed model rejected in 3.0–5.5%.

### Display and reporting defaults (December 2026 revision)

New configurations from `getDefaultConfig` change what the ordinary outputs show. No measurement changes.

| Output | Default now | Setting that restores the earlier behaviour |
|---|---|---|
| `<sample>_Masks.tiff` (high resolution) | Left: NAD(P)H amplitude-weighted lifetime (`tau_Av_Amp`, ns) inside the segmented cells, fixed colour range. Right: cell outline, cytoplasm, nucleus and mitochondrial masks. | `display.channelIntensityViews = true` (masks over the processed NAD(P)H photon-count image, now titled as photon counts) |
| `<sample>_Segmented_area.tiff` (Large_FOV) | Cell outlines over the NAD(P)H lifetime map; cells touching the field edge in magenta. | `display.channelIntensityViews = true` |
| `<sample>_ORR.tiff`, `<sample>_OMI_Index.tiff` (Large_FOV) | Same colours on a neutral background. | `display.channelIntensityViews = true` (NAD(P)H + FAD photon-count background) |
| Statistics panels, acquisition-aware statistics, `Mean_Grouped*.xlsx` | Per-channel fitted-intensity and photon-count columns (`channelIntensityEndpointNames`) are left out. | `stats.includeChannelIntensityEndpoints = true` |
| `<sample>_Overlay_display.json` (new) | For every saved overlay: image source, colour range, masks drawn and the segmentation input. | always written with overlays |

Kept unchanged: the inputs (`Events` and `I_Sum` are both still read), the per-cell tables `MainTable.mat` and `CellNetworkTable.mat/.xlsx` with every column, the opt-in QC report (`qc.enabled`) with its photon-count and fit-quality summaries, the ORR (`NAD(P)H I_Sum / FAD I_Sum`, pixelwise mean) and its ratio of sums.

`Events` (photon counts) and the fitted `I_Sum` are different maps. The built-in segmenters receive `nadh.events`, and custom adapters receive `context.segmentationImage = nadh.events`. ORR and the intensity-weighted colocalization use `I_Sum`.

Compatibility: a configuration saved before these settings existed, for example the effective configuration in an older run manifest, has neither field and resolves to the earlier behaviour (`resolveReportingPolicy`). Replaying it reproduces that run's overlays and statistics panel.

### Dish-level contrasts

When treatment is assigned to dishes and several fields are imaged per dish, the dish is the independent unit. Set `stats.acquisitionAware.dishPattern` to a regular expression whose first token names the dish in the image label, for example:

- `'PD\s*(\d+)'` for labels like `Ctrl-PD1-50%-00h_3`;
- `'(1st|2nd|3rd|4th)'` for labels like `Control_2nd PD_40 MHz_7`.

The dish ID is the condition group plus the token, so the same token in two arms names two different dishes. Labels without a match form one `unlabelled` dish per group, and a warning is issued if the pattern matches no label at all.

`AcquisitionAwareStatistics.csv` then gains `Dish*` columns from `runDishLevelContrast`:
- **Summary chain:** cell values → field median → dish mean.
- **Test:** a pooled-variance t-test on dish means (df = dishes − 2), adjusted into `DishPAdjusted`.
- **Not testable:** `DishStatus = single_dish_in_arm` when an arm has a single dish.
- **Cross-check:** a nested mixed model, `(1|dish) + (1|acquisition)`. With very few dishes it can estimate the dish variance at zero and then repeat the field-level answer; `NestedDishVarianceAtBoundary` flags this, and the dish-mean test is then the conservative summary.

The option is off by default, and the existing columns are unchanged when it is set. On the 214-acquisition study, `runDishLevelContrast` reproduced an independent Python computation for all 260 comparisons: estimates to 1e-12 relative and p-values to 1e-14.

### Single-cell table for other software

Every completed run also writes `SingleCellTable.csv`, one row per cell, and `SingleCellTable_dictionary.csv`, which gives the role, unit and definition of each column. Use them to continue an analysis in R, Python, a spreadsheet or a table-based single-cell FLIM tool.

| Columns | Content |
|---|---|
| `cell_id`, `image_name` | The cell identifier of the canonical table (label *k* of the exported mask) and the field label. |
| `group`, `dish`, `repetition_rate_MHz` | The condition group of the field; the dish, when `stats.acquisitionAware.dishPattern` is set (the same `DishID` as the acquisition-aware statistics); the repetition rate, when the labels carry one. |
| `branch`, `pixel_size_um`, `centroid_x_um`, `centroid_y_um`, `touches_image_border` | Branch, validated pixel size, cell centroid and edge flag. |
| `qc_flagged` | The fit-quality flag of each cell, when `qc.enabled` is true. |
| `mask_label`, `mask_path` | The measured cell's positive instance label and the label TIFF path relative to the output root. Links are captured during segmentation and matched by field and cell ID. The path is empty when mask export is disabled; an unavailable or ambiguous mapping is left missing. High-resolution masks can include labels for instances excluded from the per-cell table. |
| measurements | Every per-cell measurement of `MainTable` or `CellNetworkTable`, in the canonical order. Per-channel intensity and photon-count columns follow `stats.includeChannelIntensityEndpoints`, as in the statistics panels. |
| `NormalizedRedoxRatio` (Large_FOV) | FAD/(NAD(P)H+FAD) from summed intensities, `1/(1 + ORR_RatioOfSums)`, between 0 and 1 and opposite in direction to `ORR`. Written to this table only; the statistics of the run do not use it. |

The table only reshapes values the run has already computed; `MainTable.mat`, `CellNetworkTable.mat/.xlsx` and the statistics are unchanged. The manifest records the file names, the numbers of cells, fields and columns, and the SHA-256 digest of both files under `singleCellTable`.

The manifest records a Git commit only when `run_flim_analysis.m` is tracked
in the containing repository and exists in that commit. Otherwise `gitCommit`
is empty. This prevents an extracted copy inside an unrelated repository from
inheriting its ancestor's commit; `sourceProvenance.sourceTreeSHA256` records
the executable source fingerprint independently of Git.

## Mitochondrial mask and network descriptors

The high-resolution U-Net segments cells, nuclei and cytoplasm. The
mitochondrial mask is not a learned class: `segmentCellsEnhanced.m` filters
the NAD(P)H photon-count (`Events`) image with a Hessian ridge (weight 0.8)
and top-hat (weight 0.2) filter, keeps cytoplasmic pixels above half the
Otsu level, then applies a one-pixel closing, `bridge` and `spur`. It marks
bright NAD(P)H ridges, not an organelle-specific label. At 0.4 um/pixel the
sampling does not resolve tubule width or junction topology. Report the
network as projected NAD(P)H ridge length and area (`MitoNetworkLength_um`,
`MitoArea_um2`, `MitoDensity_cellArea` and the two length-per-area columns).
Branch, junction, endpoint and fragment counts are exported for completeness;
they change strongly with mask construction (the `bridge` step alone changed
one example cell's length by about 30%) and should not be interpreted as
mitochondrial topology. Use a validated mitochondrial label or a custom
adapter if organelle identity matters.

## Optional modules (experimental)

`config.phasor`, `config.clustering` and `config.classification` are off by
default, unit-tested and not validated for publication use. They were not used
in the software paper. Known limits:

- Phasor coordinates are computed from the fitted biexponential parameters,
  so they re-express the fit; they are not an independent decay analysis.
- Clustering standardizes all retained cells together and, with an empty
  `metricPanel`, uses every numeric per-cell column. At high resolution that
  includes centroid coordinates, flags, pixel counts, legacy duplicates and
  per-channel intensity columns that the reporting policy hides elsewhere.
  Always set `config.clustering.metricPanel`. Cluster count and membership
  can change with the random seed; a fixed seed makes a run repeatable, not
  stable. Composition tests aggregate to the image, not the dish.
- Classification folds keep each image intact but do not group fields by
  dish, so fields from one dish can fall on both sides of a split.

## Synthetic example datasets

`src/SyntheticDataGenerator/examples/` holds two compact fitted-TIFF
datasets that run without private data or trained weights (classical,
model-free segmentation). See that folder's README for the seeds, reference
masks, known values, tolerances and regeneration commands. They are
simulations of fitted-map processing: they test the input contract, scale
routing, segmentation overlap, lifetime recovery and QC flags, not the
fitting of decays.

## Selected real-data examples

This candidate includes one paired acquisition at each supported spatial
scale under
`examples/private_figure_example_dataset/`. The branches are separate dataset
roots because automatic scale detection is defined per dataset:

| Branch | Dataset root | Sample | TIFF grid and calibrated pixel size |
| --- | --- | --- | --- |
| Low resolution | `examples/private_figure_example_dataset/lowres` | `PBM-PD2-50%-18h_5` | 300 × 300 pixels, 3.3333 µm/pixel |
| High resolution | `examples/private_figure_example_dataset/highres_50P_18h` | `HUVEC_PBM2` (PBM, 50% confluency, nominal 18 h) | 200 × 200 pixels, 0.4 µm/pixel |

These are individual PBM examples for exercising the pipeline, not a
representative cohort or a basis for a treatment comparison. Their provenance
and redistribution status are in that folder's README (no redistribution
licence is recorded yet). The low-resolution
acquisition's frozen historical identifier was `PBM-PD2-50%-20h_5`; the author
confirmed that the 17 h and 20 h labels in the dataset were typographical errors
for a unified nominal 18 h timepoint. Files use the corrected `18h` identifier;
`sample_manifest.csv` retains the historical identifier, corrected path, SHA-256,
dimensions, calibration, and whether the file was consumed by the frozen analysis.
The manifest deliberately omits private absolute source paths. The sample has 36
TIFFs total: 18 low-resolution inputs, 10 high-resolution inputs consumed by the
frozen run, and 8 additional high-resolution fitted-map exports recorded as
auxiliary inputs in the frozen TIFF inventory.

Run the independent sample-file checks from the repository root with Python,
NumPy, and tifffile:

```sh
python src/FLIM_Pipeline/examples/verify_private_sample.py
```

This checks all 36 hashes, channel/token contracts, TIFF dimensions and physical
calibration, pixel ranges, lifetime-unit ranges, the fitted-amplitude fraction
sum, and fixed pixel-level medians. It does not run MATLAB segmentation or
per-cell/statistical analysis. To compare the shipped MATLAB numerical functions
with NumPy using GNU Octave (Python, NumPy, SciPy, tifffile, and `octave-cli`):

```sh
python src/FLIM_Pipeline/tests/verify_example_octave.py
```

That parity check exercises the `.m` scale-routing, ratio, fitted-map, and
lifetime-conversion functions on both sample acquisitions. It is a GNU Octave
check, not a MATLAB execution of the complete segmentation pipeline.

## ORR convention and historical migration

This candidate reports **ORR = NAD(P)H fitted intensity / FAD fitted
intensity**. The low-resolution per-cell value is the mean of the supported
pixelwise ratios inside that cell, not the ratio of two cell-mean intensities.
Zero or nonfinite FAD denominators are missing. The OMI calculation uses this
same per-cell ratio and retains its previous within-image normalization.

In the frozen August manuscript run, this same numerical endpoint was named
`ORR_0`; the historical field named `ORR` was the distinct bounded
NAD(P)H/(NAD(P)H + FAD) fraction. The historical comparator therefore maps
**historical `ORR_0` → current `ORR`**, and does not compare the historical
bounded `ORR` with the current endpoint. Historical files and their labels are
not rewritten. Bounded high-resolution and zonal redox derivatives are retired
from this candidate, rather than silently reassigned the new formula. Other
compartment, lifetime, NMI and FLIRR measurements are retained.
Custom metric panels and downstream scripts that name retired fields must be
updated; they are not automatically mapped to a different calculation.

The `*_ORR.tiff` QC view uses a per-field finite-cell display range recorded
in `*_ORR_display.json`; its colors are qualitative and not cross-field
calibrated. The overlay renderer may additionally clip display outliers, but
the numerical ORR data are not clipped.

The manuscript's primary BH-adjusted q-values remain those from its original
296 registered comparisons. A new run of this candidate has fewer exported
high-resolution redox fields and can therefore define different multiple-test
families; it must not be presented as a reproduction of those q-values without
the original family definition. No full-study recalculation is claimed here.

### Run the low-resolution example

Cellpose is the strict default for this branch
(`config.lowRes.segmentationMethod = 'ai'`) and requires Medical Imaging
Toolbox. Image Processing Toolbox, Statistics and Machine Learning Toolbox,
and Wavelet Toolbox are also listed by the project self-test. This command uses
the repository's authoritative callable entry points and asserts the expected
preflight and completion state:

```matlab
pipelineDir = fullfile(pwd, 'src', 'FLIM_Pipeline');
addpath(pipelineDir);
addpath(genpath(fullfile(pipelineDir, 'functions')));

datasetRoot = fullfile(pipelineDir, 'examples', ...
    'private_figure_example_dataset', 'lowres');
config = getDefaultConfig();
config.lowRes.segmentationMethod = 'ai';
config.outputRoot = [tempname, '_flim_lowres_example'];

preflight = preflightFlimAnalysis(datasetRoot, config);
assert(strcmp(preflight.mode, 'lowres'));
assert(preflight.nSamples == 1);
assert(strcmp(preflight.sampleLabels{1}, 'PBM-PD2-50%-18h_5'));
assert(abs(preflight.scaleInfo.pixelSize_um - 3.3333333333) < 1e-6);
assert(preflight.inputReport.ok);

run = runFlimAnalysis(datasetRoot, config);
assert(strcmp(run.status, 'completed'));
assert(strcmp(run.mode, 'lowres'));
[loadedRun, manifest] = loadFlimRun(run.outputRoot);
assert(strcmp(loadedRun.status, 'completed'));
assert(strcmp(manifest.resolutionMode, 'lowres'));
```

### Run the high-resolution example

Strict high-resolution AI segmentation requires the U-Net source files
`segmentFLIMImagesPro.m`, `segmentCellsEnhanced.m`, and `segmentUnet.m`, plus a
`trained_*unet*.mat` model in the resolved dependency directory. The MATLAB
source files are included under `src/Matlab Segmentation models and codes/`,
but the trained weights are not. Point `config.segmentationDependencyDir` to a
validated local directory containing the required source files and model; the
strict `ai` mode fails closed if the complete dependency is missing.
Deep Learning Toolbox, Image Processing Toolbox, and Statistics and Machine
Learning Toolbox are required by the AI branch. The project self-test also
checks the complete set of branch dependencies.

```matlab
pipelineDir = fullfile(pwd, 'src', 'FLIM_Pipeline');
addpath(pipelineDir);
addpath(genpath(fullfile(pipelineDir, 'functions')));

datasetRoot = fullfile(pipelineDir, 'examples', ...
    'private_figure_example_dataset', 'highres_50P_18h');
config = getDefaultConfig();
config.highRes.segmentationMethod = 'ai';
config.segmentationDependencyDir = '/absolute/path/to/validated/U-Net/model-and-code';
config.outputRoot = [tempname, '_flim_highres_example'];

preflight = preflightFlimAnalysis(datasetRoot, config);
assert(strcmp(preflight.mode, 'highres'));
assert(preflight.nSamples == 1);
assert(strcmp(preflight.sampleLabels{1}, 'HUVEC_PBM2'));
assert(abs(preflight.scaleInfo.pixelSize_um - 0.4) < 1e-6);
assert(preflight.inputReport.ok);
assert(~isempty(preflight.segmentationDependencyDir));

run = runFlimAnalysis(datasetRoot, config);
assert(strcmp(run.status, 'completed'));
assert(strcmp(run.mode, 'highres'));
[loadedRun, manifest] = loadFlimRun(run.outputRoot);
assert(strcmp(loadedRun.status, 'completed'));
assert(strcmp(manifest.resolutionMode, 'highres'));
```

The high-resolution model path must be set to the directory containing the
validated dependency, not to the `.mat` file itself. Setting either branch's
segmentation method to `classical` runs the explicitly named classical method
for a smoke exercise; its segmentation output is not equivalent to the AI
reference method. Do not use `auto` when a strict AI run is intended, because
`auto` is allowed to use the documented provenance-recorded classical fallback.

## Source and experimental lineage

This review candidate imports the modular CLI from the 14 September 2026
engineering snapshot. The API reports version 1.0.0 and manifest schema 3.
The evidence for the manuscript was generated earlier, from source archive
SHA-256 `29c7f6f22010944a5bb2acb580fa0e42f8d6a0b63642169f05e7811a393beb0b`
and statistical release `statistics_release_20260901` (schema 4).
Use the exact Git commit when citing this candidate. A release tag and
archive DOI are pending.

The candidate contains source, generated-input tests, synthetic examples, and
the selected two-acquisition real-data sample described above. The remaining
experimental population, derived analysis, trained model, private-data tests,
manuscript files, and GUI are held separately.
