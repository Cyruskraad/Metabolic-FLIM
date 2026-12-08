# Fitted-TIFF regression fixtures

These fixed benchmarks support the original verification scores. For new images, see [the Poisson generator](../../README.md).

Two compact datasets that simulate the **fitted maps** exported by SymPhoTime 64,
for running and checking the Metabolic FLIM Pipeline without private data or
trained weights. No fluorescence decay was simulated or fitted. They are not
biological data and carry no biological effect.

| Dataset | Fields | Grid and pixel size | Cells | Use |
|---|---|---|---|---|
| `Synthetic_HighRes` | 4 (Control PD1, PD2; PBM PD1, PD2) | 200 × 200 pixels, 0.4 µm/pixel (80 µm) | 2 per field, each with nucleus and 26–34 tubular mitochondria; one field has a cell cut by the field edge | high-resolution branch: compartments, zones, network, edge flag |
| `Synthetic_LargeFOV` | 2 (Ctrl PD1, PBM PD1) | 300 × 300 pixels, 3.33 µm/pixel (1 mm) | 132 and 146 cells of 28–44 µm; ~7% injected low-photon and ~3% failing-fit cells | Large_FOV branch: whole cells, QC flags |

## Layout

```
<dataset>/RawData/NADH/<field>/<field>_<token>.tiff   dataset root for the pipeline
<dataset>/RawData/FAD/<field>/<field>_<token>.tiff
<dataset>/GroundTruth/Masks/<field>_CellLabels.tif     reference masks
                         <field>_NucleusMask.tif, _CytoplasmMask.tif, _MitoMask.tif (high resolution)
<dataset>/GroundTruth/cells.csv                        known per-cell values
<dataset>/GroundTruth/fields.csv                       design and effects per field
<dataset>/GroundTruth/ground_truth.json                settings, seeds, SHA-256 of every TIFF
```

Each channel folder holds the nine tokens of the real exports: `Events`,
`I_Sum`, `A_rel(0)`, `A_rel(1)`, `Tau[1]`, `Tau[2]`, `tau_Av_Amp`, `tau_Av_Int`
and `Xi^2`. As in the real files, maps are 32-bit floats, the pixel size is in
the TIFF resolution tags (pixels per centimetre) and lifetimes are stored in
seconds (~1e-9). The TIFF `Software` tag names this generator, so a synthetic
file cannot be mistaken for an instrument export. Labels follow the
`<prefix>-<Ctrl|Control|PBM>-PD<dish>_<field>` pattern, so
`stats.acquisitionAware.dishPattern = 'PD\s*(\d+)'` recovers the dish.

## Known values

`cells.csv` gives, for every reference cell: area, edge contact, expected
photon counts, the free NAD(P)H amplitude fraction(s), the lifetime components
and the expected NAD(P)H `tau_Av_Amp` of the cell and, at high resolution, of
the cytoplasm, mitochondria, nucleus and the perinuclear and peripheral 3-µm
bands (independent bands, computed from the reference masks by the generator's
own code); nucleus, cytoplasm and mitochondrial areas, the number of placed
mitochondrial tubes (each one 8-connected fragment) and their centreline
length; and whether low photon counts or a failing fit were injected.

Pixel values are drawn around these truths with noise that shrinks as
1/sqrt(photons) (`config.noise` in `getSyntheticExampleConfig.m`), so a
masked mean recovers the expected value to within the noise.

## Regenerate

From the repository root in MATLAB R2025b (Image Processing and Statistics and
Machine Learning Toolboxes):

```matlab
addpath('src/SyntheticDataGenerator');
generate_example_datasets(tempname, 'example', {'highres', 'lowres'});
```

The seeds (20261205 high resolution, 20261206 Large_FOV) reproduce the TIFFs
byte for byte; compare the digests in `GroundTruth/ground_truth.json`.

## Verify the pipeline against them

```matlab
addpath('src/SyntheticDataGenerator');
opts.segmentationDependencyDir = '';   % or the U-Net folder, for the AI route
opts.runCellpose = false;              % true needs the Cellpose support package
report = verify_example_datasets('/tmp/flim-synthetic-check', opts);
```

This also generates, on demand, a dish-design dataset (2 arms × 4 dishes × 2
fields, designed difference 0.05 ns, one field with a known 1-pixel FAD shift)
and signal sweeps (photon scale 1, 0.5, 0.25, 0.1 with geometry and true
lifetimes fixed), and scores every run with the tolerances in
`config/syntheticAcceptanceCriteria.m`, which were committed before the first
run. Results go to `report.md`, `report.json`, `checks.csv` and per-run
`cells_<run>.csv`. `tools/recompute_from_masks.py` recomputes per-cell values
from a run's exported masks with NumPy as an independent check.
