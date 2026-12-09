# Controlled synthetic FLIM experiments

Use `generate.py controls` to plant a known difference, measure registration and QC performance, or follow the same cells as the signal falls. The usual `generate.py` command still produces the original no-effect fields.

## Generate and check a suite

Run from the repository root with Python 3.13 in a virtual environment. Each output path must be new. The examples use the bundled statistical profile and seed 20261208.

```sh
g=src/SyntheticDataGenerator/realistic
python -m pip install -r "$g/requirements-review.txt"
python "$g/generate.py" controls --output ../native --layout native
python "$g/generate.py" controls --output ../spaced --layout spaced --sweep-profile s1 --negatives --decays
python "$g/audit_controls.py" ../native
python "$g/audit_controls.py" ../spaced
python "$g/generate.py" controls --help
```

For generation and audit alone, install `requirements.txt`. The review requirements add plotting and scoring. The audit independently replays the seeded photon draws, checks the paired TIFFs, masks, interventions and CSVs, and sums every optional histogram. Ignore incomplete directories marked `SYNTHETIC_INCOMPLETE.txt`.

**Native** keeps the calibrated scene geometry and intensity contrast, including crowded fields. **Spaced** is the default control layout. It separates objects, places a close pair in the first large field and adds individually tracked curved mitochondrial paths at high resolution. The two layouts share the same experimental design. They have different cells and can yield different measurements.

| Preset | Default fields | What to inspect |
| --- | ---: | --- |
| `gallery` | 4 high resolution and 2 large | Reference masks, compartment lifetimes, injected QC failures and a 40 ps PBM offset. The spaced gallery includes an edge cell and a two-pixel gap. |
| `dish` | 16 large | Two arms, four dishes per arm, two fields per dish. The expected NAD(P)H difference is +50 ps. Random dish and field SDs are 20 and 15 ps. FAD in field 3 moves down one pixel. |
| `sweep` | 4 per scale | One fixed scene per scale. Independent exposures at 1, 0.5, 0.25 and 0.1 preserve masks and underlying lifetimes. |
| `all` | 30 paired fields | All three sets, suitable for the MATLAB evaluation below. |

Select a subset with `--preset`. Change `--mean-photons 800` to set the expected mean over each complete channel image, background included. The default sweep scales that mean to 800, 400, 200 and 80. Only `--sweep-profile s1` overrides the sweep means. It sets background, cytoplasm outside the network, network and nucleus to 150, 380, 900 and 260 at full high-resolution exposure. Large-field background and cell means start at 200 and 620. At 0.1 the latter is 62, below the default signal filter.

## Controls and interpretation

- **Dish design.** Set `--dishes`, `--fields`, `--effect-ns`, `--dish-sd-ns` and `--field-sd-ns`. The label encodes arm, condition, dish and field. Dish IDs are nested in arm. Only the PBM arm receives the specified difference. Use `--effect-ns 0 --gallery-effect-ns 0` for null contrasts. Dishes are the independent units.
- **Registration.** `--shift-field` counts from one in arm, dish and field order. `--shift-rows` and `--shift-cols` translate every FAD map circularly. Positive values move down and right. Set both to zero to disable translation. Choose a valid field if reducing the design.
- **QC.** In large gallery fields, `--low-fraction 0.04` assigns a cell mean of `--low-photons 74.4`. Among the remaining eligible cells, `--fail-fraction 0.04` sets both channels to `--failed-chi2 4`. These groups are disjoint, following the original executable benchmark. The supplement describes independent injections. Realized counts vary. The spaced close pair is reserved. Change `--gap` from 1 to 5 pixels to test separation.
- **Input validation.** `--negatives` creates isolated copies in `Invalid/` with a conflicting FAD pixel size or one lifetime map in the wrong units. Keep these separate from valid analyses.
- **Photon statistics.** Each pixel gets one Poisson count and a binomial split by integrated component weight. No stripes, read noise or gain drift are added. The short pre-exponential fraction is α and the expected amplitude-weighted lifetime is ατ₁ + (1 − α)τ₂. A shift Δ changes α by −Δ/(τ₂ − τ₁) inside NAD(P)H cells. Impossible mixtures fail explicitly. The short photon fraction is ατ₁ divided by the expected lifetime. The maps estimate amplitudes using the simulated component assignments and known component lifetimes. These idealized estimates and injected χ² values cannot establish the accuracy of an experimental decay fit. The channels are scaled independently, so the global intensity ratio is not a calibrated metabolic readout.
- **Timing.** `--decays` writes per-pixel histograms using the same component counts. The nominal period is 25 ns with 80 ps bins, a final 40 ps bin and Gaussian responses of 160 ps for NAD(P)H and 240 ps for FAD. The origin is 2 ns. The timing response is simulated.

## Read the output

For Workbench, select the folder directly containing `NADH` and `FAD`, such as `Gallery/LowRes_FLIM/Sample_Datasets` or `Gallery/HighRes_FLIM/Sample_Datasets/P6_50P_00h`. Each field has 18 maps per channel. Lifetime TIFFs store seconds. References use nanoseconds. `Events` equals `I_Sum`.

`SYNTHETIC.json` records the design and seeds. Each set has `fields.csv`, `cells.csv`, `GroundTruthMasks/` and `Reference/<scale>/<field>/scene.npz`. Masks and true lifetimes stay in specimen coordinates. Expected event maps use detector coordinates. The two count columns compare the uncorrected detector image sampled under the masks with the aligned specimen mean. For shifted FAD fields the uncorrected measurement includes registration error. Keep reference data separate from the image inputs for segmentation.

## Run MATLAB and plot the results

For macOS or Linux, the MATLAB wrapper accepts the same options in name-value form. Use either the Python or MATLAB command to create a particular suite. The following example creates a separate suite and runs the reference and classical routes. Use an absolute Python executable if needed.

```matlab
generator = fullfile(pwd,'src','SyntheticDataGenerator');
pipeline = fullfile(pwd,'src','FLIM_Pipeline');
addpath(generator)
data = fullfile(pwd,'..','experiment');
runs = fullfile(pwd,'..','analysis');
generate_controlled_datasets(data,fullfile(pwd,'.venv','bin','python'), ...
    Layout="spaced", SweepProfile="s1", MeanPhotons=800, Negatives=true);
run_controlled_analysis(data,runs,pipeline,generator);
```

For a suite already generated in Python, set `data` to its path and skip the generation call. Add a fifth argument to the analysis function for a local U-Net model directory with its helpers and weights. Those two optional gallery jobs also require Cellpose. The model files are external. The closing comparison checks that the unchanged implementation gives pixel-identical labels before inserting the radius-two closing operation.

```sh
python "$g/score_controls.py" ../experiment ../analysis ../scores
python "$g/plot_controls.py" ../experiment ../analysis ../scores ../plots
python -m pytest -q "$g"
```

The analysis runner expects the complete preset. Scoring checks reference masks exactly, matches objects one-to-one by descending IoU at 0.5 or higher, retains empty fields, and cross-checks the dish estimate and interval from field medians. The output includes missing measurements, registration, QC, lifetime errors and the paired closing comparison when applicable. A completed run records what the analysis measured. Inspect the scores separately from the export audit.
