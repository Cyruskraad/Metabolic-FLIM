# Real example fields (private)

Two fitted-map acquisitions from the human umbilical vein endothelial cell
(HUVEC) photobiomodulation (PBM) experiment described in the companion
platform manuscript (Kazemiraad and Wagnières, unpublished). One field per
spatial scale; both are PBM-treated, 50% confluency, nominal 18 h after
exposure. They exercise the two analysis branches; they are not a cohort and
support no treatment comparison.

| Dataset root | Field label | Grid | Pixel size | Imaging |
|---|---|---|---|---|
| `lowres/` | `PBM-PD2-50%-18h_5` | 300 × 300 | 3.333 µm/pixel (1 mm field, motorized stage) | Large_FOV branch |
| `highres_50P_18h/` | `HUVEC_PBM2` | 200 × 200 | 0.4 µm/pixel (80 µm field, piezo scanner) | high-resolution branch |

Acquisition (companion manuscript): PicoQuant MicroTime 100, picosecond
excitation at 375 nm (NAD(P)H) and 440 nm (FAD) at a 40-MHz repetition rate,
hybrid photomultiplier detection behind 473/24-nm and 545/40-nm filters,
40×/0.8-NA water-immersion objective; pixelwise biexponential reconvolution
fits in SymPhoTime 64 (version tag 2.6.5549 in the TIFFs). Treatment was
assigned to 35-mm dishes; the two fields come from different acquisitions and
are not paired.

## Provenance

`sample_manifest.csv` lists every TIFF with its historical and corrected label
and path, byte size, SHA-256, dimensions, calibration and whether the frozen
August 2026 analysis consumed it. The low-resolution field's historical label
was `PBM-PD2-50%-20h_5`; the authors confirmed that 17 h and 20 h labels were
typographical errors for the nominal 18 h time point. Absolute source paths are
omitted. `../verify_private_sample.py` checks the hashes, tokens, dimensions,
calibration, value ranges and lifetime units with Python.

## Redistribution

No licence or permission to redistribute these fitted maps outside this
private repository has been recorded. Until the authors record one, treat them
as private examples. The synthetic datasets in
`src/SyntheticDataGenerator/examples/` are the redistributable examples.
