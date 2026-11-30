# Metabolic FLIM Pipeline

This MATLAB backend reads paired NAD(P)H and flavin-channel fitted TIFF maps
and extracts whole-cell or subcellular optical measurements. Spatial
calibration routes the acquisition to its analysis branch. The run manifest
records the effective configuration, input inventory and resulting files.

## Requirements and entry points

The archived engineering verification used MATLAB R2025b Update 5.
The main dependencies are Image Processing Toolbox, Statistics and Machine
Learning Toolbox, and the branch-specific Cellpose or U-Net dependencies.
High-resolution AI segmentation needs separately supplied adapter code and a
trained model. The low-resolution overlay path also uses Wavelet Toolbox.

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

## Source and experimental lineage

This review candidate imports the modular CLI from the 14 September 2026
engineering snapshot. The API reports version 1.0.0 and manifest schema 3.
The evidence for the manuscript was generated earlier, from source archive
SHA-256 `29c7f6f22010944a5bb2acb580fa0e42f8d6a0b63642169f05e7811a393beb0b`
and statistical release `statistics_release_20260901` (schema 4).
Use the exact Git commit when citing this candidate. A release tag and
archive DOI are pending.

The candidate contains source, generated-input tests and examples. The
experimental images, derived analysis, trained model, private-data tests,
manuscript files and GUI are held separately.
