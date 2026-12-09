# Controlled synthetic samples

Each folder contains six complete paired fields with reference masks, 216 fitted TIFFs, latent lifetime maps and an audit record. Select the directory that directly contains both channel folders.

| Layout | High resolution | Large field | View |
| --- | --- | --- | --- |
| Native | [Four fields](Native/Gallery/HighRes_FLIM/Sample_Datasets/P6_50P_00h/) | [Two fields](Native/Gallery/LowRes_FLIM/Sample_Datasets/) | [Photons](Native/Review/photons.png) · [Lifetime gallery](Native/Review/gallery.png) |
| Spaced | [Four fields](Spaced/Gallery/HighRes_FLIM/Sample_Datasets/P6_50P_00h/) | [Two fields](Spaced/Gallery/LowRes_FLIM/Sample_Datasets/) | [Photons](Spaced/Review/photons.png) · [Lifetime gallery](Spaced/Review/gallery.png) |

The review figures and result tables come from two complete 30-field suites. The galleries here match those suites. Follow the [generation and analysis guide](../../CONTROLS.md) to regenerate the dish and signal sweeps, optional histograms and invalid inputs. To regenerate just the samples here, add `--preset gallery` to each generation command and omit `--negatives` and `--decays`.

## Measurements from the complete suites

MATLAB R2025b ran the reference, classical, Cellpose and U-Net routes with analysis backend 1.0.1. Backend 1.0.0 in this repository also completed the nine reference and classical jobs on the spaced suite. Synthetic targets describe the simulator. These estimates do not measure a biological treatment response.

| Check | Native | Spaced |
| --- | ---: | ---: |
| Dish estimate of a +50 ps target, 95% interval | 48.64 [7.60, 89.69] ps | 43.77 [−0.24, 87.79] ps |
| Measured FAD displacement for +1 row | 0.95 px | 1.00 px |
| Reference-mask QC flags, false flags | 22 of 22, 0 | 16 of 16, 0 |
| Large-field median absolute NAD(P)H error with reference masks | 1.94 ps | 1.82 ps |
| Median large-field F1, classical / Cellpose | 0.058 / 0.695 | 0.984 / 0.984 |
| Median high-resolution F1, classical / U-Net | 0.000 / 0.500 | 1.000 / 1.000 |

The native masks yielded measurable high-resolution compartments in 6 of 10 cells. The spaced classical route detected all 8 high-resolution cells, with a minimum matched IoU of 0.743. That falls below the 0.80 criterion used for the original controlled benchmark. Its regression fixtures and acceptance criteria remain unchanged. The simulations use a single seed and known component lifetimes.

- Compare the dish estimates and signal sweeps in the [native](Native/Review/dish_and_sweep.png) and [spaced](Spaced/Review/dish_and_sweep.png) plots. The independent units are four dishes per arm.
- Inspect [spaced lifetime errors](Spaced/Review/lifetime_error.png) and the [closing test](Spaced/Review/closing.png). Adding closing reduced large-field F1 from 0.976 to 0.926 and joined the selected pair.
- Review [native](Native/Review/verification.png) and [spaced](Spaced/Review/verification.png) segmentation and reference checks. The [native](Native/Review/) and [spaced](Spaced/Review/) tables retain fields where no object passed the filter.
