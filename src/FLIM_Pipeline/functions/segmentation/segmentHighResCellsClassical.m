function result = segmentHighResCellsClassical(nadhIntensityImage, segConfig)
%SEGMENTHIGHRESCELLSCLASSICAL Non-AI (Otsu + morphology) whole-cell-only fallback.
%
%   result = segmentHighResCellsClassical(nadhIntensityImage, segConfig)
%
%   Classical fallback for the high-res branch, used automatically by
%   SEGMENTHIGHRESCELLS.m when the U-Net segmentation dependency is
%   unavailable or errors (see its header), or on request via
%   config.highRes.segmentationMethod = 'classical'.
%
%   DELIBERATELY CELL-MASK ONLY (not a partial nucleus/mito guess): the
%   U-Net model segments 4 classes (cell/nucleus/mito/cytoplasm) using
%   features learned from real labeled training data. A classical method
%   has only the single raw NADH intensity image to work with - no
%   dedicated nuclear stain, no mitochondrial marker - so any attempt to
%   guess nucleus/mito boundaries from intensity alone would be an
%   unreliable guess presented as if it were real segmented data. Instead,
%   this fallback honestly reports only what it can actually measure (a
%   whole-cell mask via `capabilities = {'cell'}`), and every downstream
%   mito/nucleus-dependent metric is cleanly NaN-flagged rather than
%   silently wrong - see COMPUTEHIGHRESMETRICS.m's capability-aware
%   guards and the new MitoDataAvailable/ZonalDataAvailable output columns.
%
%   Inputs:
%       nadhIntensityImage - 2-D numeric image (raw NADH intensity).
%       segConfig           - config.highRes struct (see GETDEFAULTCONFIG)
%                              with field minCellArea_px.
%
%   Output RESULT fields:
%       cellMask      - logical, same size as the input image.
%       nucleiMask, mitoMask, cytoplasmMask - logical, same size, all-false
%                       (not measured by this method - see header).
%       capabilities  - cellstr, always {'cell'}.
%
%   See also SEGMENTHIGHRESCELLS, COMPUTEHIGHRESMETRICS, GETDEFAULTCONFIG.

I = mat2gray(nadhIntensityImage);
I = imgaussfilt(I, 1);
level = graythresh(I);
binaryMask = imbinarize(I, level);
binaryMask = imopen(binaryMask, strel('disk', 2));
binaryMask = imclose(binaryMask, strel('disk', 3));
binaryMask = imfill(binaryMask, 'holes');
cellMask = bwareaopen(binaryMask, round(segConfig.minCellArea_px));

result = struct();
result.cellMask      = cellMask;
result.nucleiMask    = false(size(cellMask));
result.mitoMask       = false(size(cellMask));
result.cytoplasmMask  = false(size(cellMask));
result.capabilities   = {'cell'};

end
