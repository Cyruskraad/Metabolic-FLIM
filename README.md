# Metabolic-FLIM

MATLAB source and compact execution traces for metabolic FLIM analysis and
cell segmentation. This directory is also the local working project for the
private GitHub repository:

<https://github.com/Cyruskraad/Metabolic-FLIM>

Handoff of the December 2026 revision (state, how to run and verify, open
decisions): [`src/HANDOFF.md`](src/HANDOFF.md).

## Repository scope

The tracked repository contains the `src/` source snapshot, two small paired
real example acquisitions, two synthetic example datasets with reference masks
and known values (`src/SyntheticDataGenerator/examples/`), and text-based
`traces/` provenance. Large microscopy datasets, generated
results, trained model weights, MATLAB workspaces, rendered figures,
spreadsheets, PDFs, and other binary artifacts remain in the controlled local
project storage and are excluded by `.gitignore`.

## Layout

- `src/` — MATLAB source, retaining source-relative paths where practical.
- `traces/` — compact logs, metrics, and selected configuration records.
- `HighRes_FLIM/`, `LowRes_FLIM/` — local data and result storage; not tracked.

Scripts may require MATLAB Image Processing, Deep Learning, or other toolbox
dependencies, plus local raw data and model files. Review each script header
and configure paths before running a new analysis. Historical traces are
provenance records, not independent biological validation.

## Local project use

The root folder intentionally remains a usable project directory even though
only the lightweight publication/archive snapshot is synchronized to GitHub.
Use `git status --short --ignored` to distinguish tracked source from local
data and generated artifacts.

## Modular pipeline review candidate

The current MATLAB command-line pipeline is in
[`src/FLIM_Pipeline`](src/FLIM_Pipeline/README.md). Its programmatic API
defaults to scale-aware segmentation and records run provenance. The
[synthetic fixture generator](src/SyntheticDataGenerator/) supplies
an independent way to exercise the fitted-TIFF input contract.

The software paper's current measurement series uses backend commit `f963f80`
(branch `codex/traceable-workflow`), which removed the morphological closing
from the Large_FOV classical segmentation route. Later commits on the submission
branch change documentation, the synthetic verifier's repeat-run comparison and
the manifest's artifact index for output folders reached through a symbolic
link; they do not change the measurements. `sourceProvenance.sourceTreeSHA256` in each
run manifest identifies the executable source. The earlier December 2026 series
used `bda7076`, and `df3b921` added explicit cell-to-mask links to the exported
single-cell table. Earlier manuscript versions referenced an archived source
freeze from 31 August 2026.
See the pipeline README for requirements, and
[`src/SyntheticDataGenerator/examples`](src/SyntheticDataGenerator/examples/README.md)
for the synthetic datasets and how to verify the pipeline on them.
