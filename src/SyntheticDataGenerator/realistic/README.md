# Synthetic HUVEC FLIM exports with Poisson counting

Generate paired NAD(P)H and FAD fields at two acquisition scales. The default run creates 16 field pairs and 576 parameter TIFFs. A separate option adds a photon arrival histogram at each pixel. Everything needed to generate new scenes is in this folder, including the calibrated statistical profile. No source images are needed at runtime.

This is an opt-in companion to the existing MATLAB generators. Keep the original examples for their prescribed treatment effects, segmentation targets and established tests. This version uses the calibrated HUVEC structures and relative brightness distributions with a controlled photon budget. The original archive has widely varying exposures. It has no prescribed treatment effect or validated organelle masks.

For planted effects, registration shifts, QC failures, photon sweeps and the
spaced layout with a known gap and tracked mitochondrial paths, use
`generate.py controls` ([guide](../CONTROLS.md)).

## Start in Python

From this `realistic` folder, use the existing Anaconda installation on the development Mac or install [the tested versions](requirements.txt) in a Python 3.13 environment. NumPy, SciPy and tifffile are the runtime dependencies. Pytest runs the checks.

```sh
python -m pip install -r requirements.txt
python -m pytest -q -p no:cacheprovider
python generate.py --output ./HUVEC_preview --seed 20261208 --mean-photons 800 --decays
```

## Set the photon budget

**One number controls the distribution across each whole channel image.** The default is 800 expected photons per pixel, including the dim background. For a dimmer or brighter run, change `--mean-photons` to a positive finite value, such as 200 or 1600. An image may contain pixels much brighter or dimmer than its mean. The realized mean fluctuates slightly.

```sh
python generate.py --output ./dim --seed 42 --mean-photons 200
python generate.py --output ./bright --seed 42 --mean-photons 1600
```

For Python callers, use `generate(Path("my_run"), seed=42, mean_photons=800)` after importing `Path` and `generate` from their respective modules. The same keyword is available in `render`. MATLAB accepts the same target as the seventh argument, `meanPhotons`. Omit it for 800. Each value applies separately to every NAD(P)H and FAD image at both scales. This equalizes the expected channel totals within each pair. Whole-image intensity ratios from this mode should not be used to estimate metabolic effects.

The detector model takes the native expected signal r, sets `λ = r × target / mean(r)`, and draws one independent Poisson count per pixel. There is no adjustment after sampling. Thus conditional count variance is λ and the shot-noise-limited local SNR is √λ. At λ = 800 this is about 28.3. The overall image variance also includes spatial variation in the specimen. Keep the seed and sample list fixed to compare the same scene across exposures. Calibrated fractions and lifetimes remain fixed wherever both samples have positive counts. The uncertainty of a refit can be studied with the optional decay cubes.

`SYNTHETIC.json` stores `mean_photons`, the spatial model and each field's `expected_mean_photons` and `observed_mean_photons` by channel. `scene.npz` stores the full expected rates. Counts are checked for exact integer representation in the float32 export. Targets so high that individual peaks exceed this range are rejected.

Use a **new destination outside the experimental archive**. The program refuses existing destinations. `SYNTHETIC_INCOMPLETE.txt` indicates an unfinished run. Use only completed data with a `SYNTHETIC.json` manifest and no incomplete marker. Omitting `--decays` produces the same fitted maps and saves time and disk space.

- `--fields N --dishes M` creates N acquisitions for each arm, condition, dish and scale. There are four conditions, two arms and two scales, giving 16 × N × M paired fields.
- `--mirror "/path/to/HUVEC_PBM-FLIM_Dataset"` reads paired acquisition directory names and uses their exact multiplicities. This option replaces the field and dish options. It does not read the TIFF pixels. The supplied export corresponds to 166 high-resolution and 48 large-field pairs. Only the 16-pair pilot has been generated for review.
- `--profile other.npz` selects an alternative profile built using [calibrate.py](calibrate.py). Seed, profile digest, per-field seeds and selected exposure profiles are in the manifest. The primary profiles cycle in a shuffled order within each scale and condition. Changing the requested sample list can change profile assignments.

## Start in MATLAB

Add the parent `SyntheticDataGenerator` folder to the MATLAB path. On the development Mac, run the following from that folder. The optional sixth argument enables the original pipeline's import checks. They require `FLIM_Pipeline/functions` alongside `SyntheticDataGenerator` in the repository. In the standalone ZIP, set this last argument to `false` or run the Python command directly.

```matlab
addpath(pwd)
out = [tempname '_HUVEC_preview'];
report = generate_realistic_datasets(out, '/opt/anaconda3/bin/python3', ...
    20261208, 1, true, true, 800);
disp(report.outputDir)
```

The [MATLAB wrapper](../generate_realistic_datasets.m) uses a POSIX shell and was exercised with R2025b on macOS. It visits each of the four high-resolution condition roots and the shared large-field root, checks the input contract and reads both channels for every label. It does not perform segmentation or treatment analysis.

## Read the exported files

| Branch | Folder below the output root | Dimensions | TIFF calibration | Nominal field |
| --- | --- | --- | --- | --- |
| High resolution | `HighRes_FLIM/Sample_Datasets/<condition>/{NADH,FAD}/<label>/` | 200 × 200 | 25,000 px/cm, 0.4 µm/px | 80 × 80 µm |
| Large FOV | `LowRes_FLIM/Sample_Datasets/{NADH,FAD}/<label>/` | 300 × 300 | 3,000 px/cm, 3⅓ µm/px | 1 × 1 mm |

The high-resolution condition is one of `P6_50P_00h`, `P6_50P_18h`, `P6_90P_00h` and `P6_90P_18h`. For example, `PBM_P6_50P_00h_PD1_01_Events.tiff` is the photon map inside `PBM_P6_50P_00h_PD1_01`. Point the pipeline at the folder directly above `NADH` and `FAD`. Equal labels at different scales describe separate fields. Ctrl and PBM draw from the same condition-specific distribution. Dish and field numbers specify the layout only.

Each channel has 18 single-plane, little-endian float32 TIFFs. [schema.py](schema.py) defines exact tokens, descriptions and calibration. The software tag identifies synthetic output. Stage coordinates and acquisition times are not reproduced. The archive's `Seperate_files.m` sorting utility is unnecessary because files are written in place.

**Units matter.** To match this export, `Tau[1]`, `Tau[2]`, `tau_Av_Amp`, `tau_Av_Int`, `Average life time` and `Shift_IRF` use seconds numerically, even where the original description reads `[ns]`. Multiply by 10⁹ to plot nanoseconds. `Events` is an integer count stored as float32. In this zero-background simulation the components are normalized to the registered total, so `I_Sum` equals `Events`. In the original experimental exports the fitted area can differ from the registered count.

Each `Reference/<high or low>/<label>/scene.npz` contains `labels`, `NADH_expected_events` and `FAD_expected_events`. High-resolution fields also contain `nuclei` and `network`. These arrays describe the procedural scene before photon sampling. They do not establish biochemical identity, compartment-specific lifetime truth or segmentation performance. Keep this folder separate from analysis inputs.

## Model and interpretation

1. [morphology.py](morphology.py) creates spatial structure procedurally. High-resolution fields have irregular nuclear shadows, curved networks, puncta and cropped cells. Large fields use populations of differently shaped cells, local orientation, uneven occupancy and localized granules. No spatial gain variations, line offsets, periodic bands, extraneous specks or independent read-noise terms are added. Tied background pixels share one expected rate. The finite baseline retains shot noise.
2. [calibrate.py](calibrate.py) uses 142 high-resolution and 44 large-field pairs. It excludes labels containing `_PD3_` before reading calibration pixels. The bundled `huvec_v2.npz` contains summary quantiles and dependence factors without image patches or pixel coordinates. A regularized deconvolution in Anscombe coordinates estimates positive Poisson means. This approximates the removal of count noise before new sampling.
3. [generate.py](generate.py) mixes two paired exposure distributions within a condition, maps their quantiles onto the new scene and draws Poisson counts independently for each channel. It models fitted parameters using conditional quantiles and correlated Gaussian ranks in 12 count bands and four short-lifetime strata. Band selection uses the native rate before exposure scaling, so raising the target cannot force the whole field into the highest calibration band. Calibration retains positive counts, positive amplitude sums, nonnegative `Xi^2` and positive `Average life time`. Zero-count synthetic pixels have zeroed fields. Rare invalid-fit status values are excluded from this version.
4. The fast amplitude fraction is `a₁ = A[1] / A_Sum` and `a₂ = 1 − a₁`. The intensity components obey `Iᵢ = A[i] τᵢ / (80 ps)`. The code computes `I_Sum = I₁ + I₂`, `τAmp = Σ aᵢτᵢ` and `τInt = Σ aᵢτᵢ² / τAmp`. The measured amplitude floor of 1 is applied at the native calibration exposure. Both amplitudes then scale together to the realized count, so that floor need not hold after exposure changes. The fast component is commonly associated with free NAD(P)H and quenched, bound FAD. Amplitude fractions do not directly measure molecular proportions.
5. `Bkgr_Dec`, `Bkgr_IRF` and `Shift_IRF` are zero. `Average life time` represents the expected unwrapped arrival time (IRF center plus τInt) in this simulation. Its exact time origin in the source exports is unresolved. `Xi^2` is an empirical diagnostic from the profile. The modeled fit fields retain population variation and do not measure the fitting uncertainty of an individual synthetic decay.

## Optional timing simulation and refitting

With `--decays`, [tcspc.py](tcspc.py) takes the generated `Events`, `A_rel(0)` and two lifetime maps as inputs. For each signal photon it selects component i with probability `aᵢτᵢ / Σ aⱼτⱼ`, samples a decay time, adds Gaussian timing jitter, folds the arrival into one period and bins it. The default simulation has zero uniform timing background. Gaussian response describes temporal resolution and leaves the spatial count map unchanged. Summing over bins exactly reproduces the integer count at each pixel.

The synthetic preset uses 40 MHz, a 25 ns period, 312 full 80 ps bins and a final 40 ps bin. Gaussian full widths at half maximum are 160 ps for NAD(P)H and 240 ps for FAD, with a 2 ns center and no added background. These are assumed settings. Measured per-channel IRFs and raw PTU events were absent from the reference tree. The model omits afterpulsing, pile-up and dead time. Use the timing and background keyword arguments of `simulate` and `fit` for other presets.

Each `<channel>_tcspc.npz` in the reference folder contains `time_ns` and `counts[row, column, bin]` as uint32 counts. This is a conditional forward simulation. The TIFF maps come from the statistical model and precede the histograms. In particular, the TIFF fit quality, shifts and backgrounds are not derived from the simulated histograms. These NPZs are synthetic inputs for refitting tests and carry no claim of PicoQuant PTU compatibility.

```python
from pathlib import Path
import numpy as np
from tcspc import fit

root = Path("HUVEC_preview")
cube = root / "Reference/low/PBM_P6_50P_00h_PD1_01/FAD_tcspc.npz"
with np.load(cube, allow_pickle=False) as data:
    h = data["counts"][150, 150]
if h.sum():
    result = fit(h, "FAD")
    print(result.events, result.tau_amp_ns, result.converged, result.at_bound)
```

The fitter integrates the periodic, Gaussian-convolved decay over the time bins and maximizes the conditional multinomial likelihood. Timing and background are supplied. `fixed_lifetimes_ns=(short, long)` estimates just the mixture weight. Even a converged free fit may have large uncertainty or rest on a bound, especially for short FAD components and sparse decays.

## Rebuild or test separately

The first command reads the experimental files and excludes PD3. The second simulates and refits homogeneous decays using known timing. Both commands require unused output filenames. The packaged profile is ready to use.

```sh
python calibrate.py "/path/to/HUVEC_PBM-FLIM_Dataset" --output ./rebuilt.npz --workers 4
python tcspc.py validate --counts 70 200 700 2000 10000 --replicates 48 --seed 20261208 --output ./sweep.json
```

The bundled calibration profile has SHA-256 `ddc4b9eda33f7c340fa6b1309ddc6532e0ad5ee78e0eae2a896fb8a33ec92bce`. It derives from the local HUVEC export. Review the data owner's sharing permissions before distributing the profile externally.
