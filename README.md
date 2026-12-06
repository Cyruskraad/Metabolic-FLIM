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

The earlier December 2026 measurement and verification series used backend
commit `bda7076` on `claude/workflow-display-revision`. The later traceability
revision `df3b921` adds explicit cell-to-mask links to the exported single-cell
table without changing the intended measurements. Its new validation is recorded
separately from that earlier series. Earlier manuscript versions referenced an
archived source freeze from 31 August 2026.
See the pipeline README for requirements, and
[`src/SyntheticDataGenerator/examples`](src/SyntheticDataGenerator/examples/README.md)
for the synthetic datasets and how to verify the pipeline on them.
