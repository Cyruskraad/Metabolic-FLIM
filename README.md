# Metabolic-FLIM

MATLAB source and synthetic examples for metabolic FLIM analysis and
cell segmentation. This directory is also the local working project for the
GitHub repository:

<https://github.com/Cyruskraad/Metabolic-FLIM>

Handoff of the December 2026 revision (state, how to run and verify, open
decisions): [`src/HANDOFF.md`](src/HANDOFF.md).

## Repository scope

The [synthetic generator](src/SyntheticDataGenerator/README.md) produces paired NAD(P)H and FAD maps with adjustable Poisson counts. The [16 sample fields](src/SyntheticDataGenerator/examples/README.md) include simulated decay cubes at both scales. The [original regression fixtures](src/SyntheticDataGenerator/tests/fixtures/README.md) preserve the verification benchmarks. The [controlled experiments](src/SyntheticDataGenerator/CONTROLS.md) add planted effects, registration shifts, QC failures and signal sweeps. See the [paired galleries and measured results](src/SyntheticDataGenerator/examples/controls/). Experimental inputs, full run records and weights are held separately. Configure local paths before using any script that requires them.

## Local project use

The root folder intentionally remains a usable project directory even though
only source, documentation and selected synthetic data are synchronized to GitHub.
Use `git status --short --ignored` to distinguish tracked source from local
data and generated artifacts.

## Modular pipeline review candidate

The current MATLAB command-line pipeline is in
[`src/FLIM_Pipeline`](src/FLIM_Pipeline/README.md). Its programmatic API
defaults to scale-aware segmentation and records run provenance. The
[synthetic generator](src/SyntheticDataGenerator/) supplies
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
for the synthetic datasets and how to load them.

## Licence and citation

`src/FLIM_Pipeline` and `src/SyntheticDataGenerator` (including the synthetic examples) are under the MIT licence. See the `LICENSE` file in each folder. The legacy scripts elsewhere in `src/` carry no licence. Cite the software with [`CITATION.cff`](CITATION.cff), giving the
release tag (`v1.0.0`) or commit you used, together with the associated
article when it is published.
