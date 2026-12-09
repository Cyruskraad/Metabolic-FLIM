# Paired synthetic FLIM samples

The [controlled galleries](controls/) add twelve field pairs with known interventions. The original no-effect samples are listed below.

Select a folder containing both `NADH` and `FAD` in the [pipeline](../../FLIM_Pipeline/README.md#run-the-synthetic-examples) or Workbench. Each field has 18 TIFF maps per channel.

| Scale | Example dataset root | Sampling | Field pairs |
| --- | --- | --- | --- |
| High resolution | [HighRes_FLIM/Sample_Datasets/P6_50P_00h](HighRes_FLIM/Sample_Datasets/P6_50P_00h/) | 200 × 200 at 0.4 µm | 2 per condition, 8 total |
| Large field | [LowRes_FLIM/Sample_Datasets](LowRes_FLIM/Sample_Datasets/) | 300 × 300 at 3.33 µm | 8 together |

[SYNTHETIC.json](SYNTHETIC.json) records seeds and expected and measured means. At the 800-photon setting, the 32 image means span 799.80 to 800.21 photons per pixel. Each [Reference](Reference/) folder holds scene arrays and two simulated `*_tcspc.npz` files. Sum `counts` along the last axis to recover `Events`. The time axis is `time_ns`.

See the [generator guide](../README.md) for regeneration, units and model limits.
