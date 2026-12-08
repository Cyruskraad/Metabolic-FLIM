# Handoff: Metabolic FLIM Pipeline (backend)

> **State on 8 December 2026.** The software paper cites branch
> `submission/20261208`. Its pipeline measurements equal those of `f963f80`
> (Large_FOV classical adapter 1.1.0). Commits after `f963f80` change
> documentation, fix the synthetic verifier's repeat-run comparison for
> symlinked paths (`canonicalRunsIdentical.m`) and fix the run manifest's
> artifact index, which omitted every produced file (including
> `SingleCellTable.csv` and the label masks) when a parent folder of the
> output root was a symbolic link (`buildRunArtifactIndex.m`, regression test
> `testRunManifest/testArtifactIndexKeepsFilesBelowASymlinkedParent`). The
> latter changes the pipeline source fingerprint. The current revision record is `REVISION_LOG.md` in the
> manuscript repository. The sections below describe the 6 December state and
> are kept for history.

Repository `Cyruskraad/Metabolic-FLIM`, private. State on 6 December 2026.

## Where things stand

| | |
|---|---|
| Working branch | `claude/workflow-display-revision` |
| Last code commit | `bda7076`, the commit cited in the paper. Any later commit on this branch, such as the one adding this file, is documentation only. |
| Open pull requests (stacked) | #1 `codex/modular-flim-cli-review` → `main`; #2 `claude/acquisition-aware-validation` (`712a6a0`) → #1; #3 `claude/workflow-display-revision` → #2 |
| Merge order | #1, then #2, then #3. Nothing has been merged. |
| MATLAB | R2025b Update 4 (macOS, Apple M3 Max) for all December results |

## What PR #3 adds

None of these changes alters a per-cell value or a statistic. Every commit
was checked against the synthetic datasets and the two real example fields.

- **Displays.** Saved overlays show NAD(P)H `tau_Av_Amp` inside the
  segmented cells (`renderLifetimeMaskFigure`). Each sample has a
  `<sample>_Overlay_display.json` record. The default OMI overlay is drawn
  off screen at a fixed size.
- **Reporting policy.** Per-channel intensity and photon-count columns stay
  in the canonical tables but are kept out of the comparisons unless
  `stats.includeChannelIntensityEndpoints = true`. The manifest records the
  policy under `reporting`.
- **Single-cell table** (`bda7076`). Each run also writes:
  - `SingleCellTable.csv`, one row per cell;
  - `SingleCellTable_dictionary.csv`, the role, unit and definition of each column;
  - at Large_FOV, a `NormalizedRedoxRatio` column, FAD/(NAD(P)H+FAD) = 1/(1 + `ORR_RatioOfSums`).

  The code is in `functions/io/buildSingleCellTable.m`,
  `describeSingleCellColumn.m` and `writeSingleCellTable.m`, called from
  `run_flim_analysis.m`. The manifest records the digests under `singleCellTable`.
- **Statistics.** `fitlme` warnings are recorded in the `Message` and
  `NestedMessage` columns instead of being printed. Endpoints with no spread
  get the status `constant`; endpoints with no values get `no_data`.
- **Synthetic examples.** `src/SyntheticDataGenerator` contains:
  - the generator;
  - two shipped datasets with reference masks and known values;
  - acceptance criteria committed before the first run (`config/syntheticAcceptanceCriteria.m`);
  - `verify_example_datasets.m`;
  - a reference-mask adapter;
  - `tools/recompute_from_masks.py`.

Details: `src/FLIM_Pipeline/README.md` and the PR #3 description.

## How to run and check

```matlab
% run from the repository root
p = fullfile(pwd, 'src', 'FLIM_Pipeline');
addpath(p); addpath(genpath(fullfile(p, 'functions')));
config = getDefaultConfig();
pf  = preflightFlimAnalysis(datasetRoot, config);   % checks only, writes nothing
run = runFlimAnalysis(datasetRoot, config);
r1 = runtests(fullfile(p, 'tests'));                                   % 327 tests at bda7076
r2 = runtests(fullfile(pwd, 'src', 'SyntheticDataGenerator', 'tests')); % 18 tests
```

To run the synthetic verification, add `src/SyntheticDataGenerator` to the
path, then call `verify_example_datasets(outDir, opts)`.
- `opts.segmentationDependencyDir` is the U-Net folder.
- `opts.runCellpose = true` adds the Cellpose route.
- Expected result: 23 pass, 1 fail (B1, see below), 4 descriptive.

The manuscript repository's `scripts/matlab/` holds the exact run scripts
(`run_final.sh`, `run_all.m`, `run_walkthrough.m`, `compare_with_4d7bea3.m`).

## Evidence

The results live on the author's laptop, under
`~/Documents/Claude Projects/Metabolic FLIM pipeline/revision_20261205/validation/`:

- `rev_bda7076/` holds the suite CSVs, the synthetic checks and runs,
  `comparison_with_4d7bea3.csv` (every file identical apart from the
  manifest and the two new files) and `single_cell_table_checks.csv`.
- `walkthrough_bda7076/` holds the two real example fields.
- Earlier commits each have a folder (`rev_*`, `walkthrough_*`).
  `superseded_rev_3a46f53` is kept as a record: that commit was amended to
  `bda7076` before it was pushed.

The machine-readable record of the paper is in the manuscript repository,
`supplementary/tables/` (Tables S2–S4).

## Known limitations

- **B1 fails.** The model-free Large_FOV segmentation merges cells about two
  pixels apart and drops low-photon cells, reaching F1 0.87–0.90 against a
  declared 0.90.
- **High-resolution model-free route.** It returns whole-cell masks only, so
  compartment, zone and network values are missing.
- **U-Net weights.** High-resolution AI segmentation needs weights that are
  not in the repository; `selfTest` reports them as missing until
  `config.segmentationDependencyDir` is set.
- **Input contract.** It follows SymPhoTime 64 export names. Maps from other
  fitting software must be converted to that layout; there is no input
  adapter, only segmentation adapters.
- **Normalized redox ratio.** It is written to the single-cell table only.
  The statistics do not use it.

## Decisions left to the authors

- Resolved 8 December 2026: `src/SyntheticDataGenerator` has an MIT licence
  like `src/FLIM_Pipeline`, and the authors released the two real example
  fields in `src/FLIM_Pipeline/examples/private_figure_example_dataset` as
  test files under the pipeline's MIT licence.
- `stats.acquisitionAware.blockOnRepetitionRate` defaults to `true`.
- Commit `3c9ce32` carries the author's name rather than Claude's. Fixing it
  needs a history rewrite and force-push, which was not done.
- Public release, archive DOI and merging the PR stack.

## If you continue

- Keep the rule that no change alters a canonical per-cell value unless that
  is the stated purpose. Verify each change by rerunning `compare_with_4d7bea3.m`,
  adapted to the new commit, and the two suites.
- Give each new per-cell column a dictionary entry in
  `describeSingleCellColumn.m`. Without one, its definition falls back to
  the generic text "Per-cell value from the canonical per-cell table of the
  run."
- Pin any new backend commit in the Workbench README
  (`Metabolic-FLIM-GUI`), and update the commit macros and Table S4 in the
  manuscript.
