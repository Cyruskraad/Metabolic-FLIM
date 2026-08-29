# Publication copy: MATLAB segmentation utilities

This folder contains a publication-ready copy of the multiclass FLIM segmentation
pipeline with explicit class-channel mapping and a documented legacy fallback.

## Files

- `segmentUnet.m`
  - Maps channels by semantic names (`background`, `cytoplasm`, `nucleus`) when
    present in `classNames`.
  - Keeps `ForceLegacySwap` configurable (`true` by default in this publication copy)
    for legacy models where U-Net outputs were observed inverted.
- `segmentCellsEnhanced.m`
  - Unmodified wrapper structure, now forwarding `ForceLegacySwap` to
    `segmentUnet` so legacy toggle is explicit end-to-end.
- `segmentFLIMImagesPro.m`
  - Convenience wrapper used by high-resolution analysis, forwarding
    `ForceLegacySwap` to `segmentCellsEnhanced`.
- `trained_unet_enhanced_1.mat`
  - Trained network bundle used by default.

## Validation notes

- MATLAB execution in this environment is currently blocked at startup by MATLAB
  preference/crash-report permission errors, so full runtime execution was not
  possible here.
- A syntax/smoke pass was done via diff and static inspection of the edited files.
- Runtime verification of actual segmentation outputs against ground-truth masks could
  not be completed in this environment without MATLAB access.
