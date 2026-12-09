# Synthetic metabolic FLIM

Generate paired NAD(P)H and FAD fields with the fitted-TIFF layout of a PicoQuant MicroTime 100 / SymPhoTime 64 export. The [samples](examples/) include eight high-resolution and eight large-field pairs. The bundled statistical profile lets you generate fresh scenes without experimental files.

## Add a known intervention

The [controlled experiments](CONTROLS.md) include dish effects, FAD shifts, low counts, failed fits, a four-level sweep and an optional closing test. See the [native and spaced samples](examples/controls/) for paired images, masks, scores and plots. The commands below describe the original no-effect mode.

## Generate a dataset

From the repository root, use a Python 3.13 virtual environment and choose a new output directory.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r src/SyntheticDataGenerator/realistic/requirements.txt
python src/SyntheticDataGenerator/realistic/generate.py \
  --output ../synthetic-flim --mean-photons 800 --seed 20261208 --decays
```

This reproduces the shipped design. Omit `--decays` to save space. Use `--fields` and `--dishes` for more replicates, or `--mirror PATH` to follow a compatible export's paired directory names. The generator refuses an existing destination.

In MATLAB on macOS or Linux, the last argument sets the same exposure. The two logical arguments enable decay cubes and the pipeline import check, respectively.

```matlab
addpath('src/SyntheticDataGenerator');
pythonExe = fullfile(pwd, '.venv', 'bin', 'python');
report = generate_synthetic_datasets(tempname, pythonExe, 20261208, 1, true, true, 800);
```

## Interpret the maps

- **Exposure** scales the expected spatial distribution to 800 photons per pixel by default, independently for each full channel image including background. Counts vary by pixel and draw. Poisson shot noise determines SNR. There are no added stripes, gain drift or read noise. Independent scaling removes global channel brightness differences.
- **Biexponential maps** use conditional distributions of fitted parameters. Both amplitudes scale together. `A_rel(0)` is the short pre-exponential fraction. Lifetime TIFFs store **seconds** despite the exported `[ns]` descriptions. `I_Sum` equals `Events`.
- **Decays** are generated from the simulated maps with nominal Gaussian instrument responses. Component photon weights scale with amplitude times lifetime. Each histogram sums to the registered pixel count. The maps precede this simulation and are unsuitable as evidence of fit recovery.
- **Ctrl and PBM** identify folders only. The simulation imposes no treatment effect. Scene labels describe generated geometry.

Run `python -m pytest -q src/SyntheticDataGenerator/realistic` for the Python checks. The [original regression fixtures](tests/fixtures/) retain their fixed scores and MATLAB verifier. The former effect and QC script is now `generate_validation_datasets.m`.
