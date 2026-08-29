# SEGMENTfine

Private archival repository for the MATLAB source code and compact execution
traces used in SEGMENTfine FLIM analysis and cell-segmentation work.

## Scope

This repository deliberately stores code and lightweight, human-readable
provenance only. It does **not** contain raw microscopy data, trained model
weights, MATLAB binary workspaces, rendered figures, PDFs, spreadsheets, or
other bulky/generated artifacts. Those materials remain in the controlled
project storage from which this snapshot was prepared.

## Repository layout

- `src/` — MATLAB source snapshot, retaining the original project-relative
  directory structure.
- `traces/` — small training logs, CSV metrics, selected input/configuration
  records, and one processing log. These capture what was run without copying
  the underlying image data or model binaries.

## Working with the code

1. Clone this private repository.
2. Obtain the raw data and trained models through the project’s approved
   storage and access process; they are intentionally excluded here.
3. Configure the input paths and output location in the chosen MATLAB entry
   script before execution. Several scripts retain their original sibling-data
   assumptions, so a local data checkout is required.
4. Use the records in `traces/` as provenance and diagnostic context, not as a
   substitute for raw data, model weights, or independent validation.

The scripts use MATLAB image-analysis and deep-learning functionality. The
exact toolbox and external-model requirements depend on the selected entry
point; review the script header and any local MATLAB diagnostics before a new
run.

## Data and artifact policy

The `.gitignore` blocks raw FLIM images, model/workspace binaries, rendered
figures, documents, spreadsheets, and generated result directories. Do not
override these rules or use Git LFS for such material without an explicit data
governance decision.

No license is granted or implied by this private archival snapshot.
