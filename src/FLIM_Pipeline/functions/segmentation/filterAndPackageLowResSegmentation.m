function result = filterAndPackageLowResSegmentation(rawLabeledMask, ...
    intensityImage, cleanedImage, imageID, pixelSize_um, segConfig)
%FILTERANDPACKAGELOWRESSEGMENTATION Post-filter a raw cell mask and build
%the standard low-res segmentation RESULT struct.
%
%   result = filterAndPackageLowResSegmentation(rawLabeledMask, ...
%       intensityImage, cleanedImage, imageID, pixelSize_um, segConfig)
%
%   Extracted from SEGMENTLOWRESCELLS.m's original inline post-filtering
%   and output-assembly so every low-res segmentation method - the
%   Cellpose-based adapter, the classical (Otsu+morphology) fallback, or a
%   researcher's own custom SEGMENTATIONFCN - runs through the exact same
%   verified filtering and produces the exact same RESULT contract. This
%   is a factoring-out, not a behavior change: the filtering logic itself
%   is unchanged from the original SEGMENTLOWRESCELLS.m.
%
%   Order: OPTIONAL touching-cell watershed split (new, 2026-08-30 - see
%   below) -> min-size open -> optional erosion -> fill holes -> relabel
%   -> two-stage filter (area in pixels, then raw mean intensity - both
%   from SEGCONFIG). The min-size-open-through-two-stage-filter sequence
%   is preserved exactly as before.
%
%   TOUCHING-CELL SPLITTING (2026-08-30): the ORIGINAL
%   Low_resolution_FLIM_Analysis_Code.m contains this exact watershed
%   algorithm written but commented out, identically at two call sites,
%   immediately after its Cellpose call - the author's own comment
%   ("Suppress shallow minima (adjust value if needed)") shows it was
%   never finished/validated. Restored and tuned here (real execution
%   found real over-segmentation with the original's literal placeholder
%   value - see SEGCONFIG.watershedHMinima's default and
%   VALIDATION_REPORT.md for the tuning evidence), gated behind
%   SEGCONFIG.enableWatershedSplit so the untuned/disabled behavior
%   remains exactly reachable (default true; set false to reproduce the
%   pre-2026-08-30 behavior bit-for-bit). Applied on the RAW mask, before
%   any other filtering - note this means whatever per-pixel instance
%   labels the segmentation method itself assigned (e.g. Cellpose's own)
%   are not specially preserved through this step: BWAREAOPEN/BWLABEL
%   immediately below already collapse any per-instance label information
%   into a single binary mask before relabeling from scratch, an existing
%   property of this pipeline (and the original script) unrelated to
%   watershed - so re-deriving instance boundaries from mask GEOMETRY via
%   watershed is the correct fix regardless of what the upstream
%   segmentation method's own per-pixel labels were, not a regression
%   against them.
%
%   Inputs:
%       rawLabeledMask - labeled or logical mask, background = 0/false,
%                        straight from whichever segmentation method just
%                        ran (Cellpose, classical threshold, or custom).
%       intensityImage - 2-D numeric, the ORIGINAL (not preprocessed) NADH
%                        Events channel - used for the raw-intensity
%                        post-filter, matching the original's behavior of
%                        filtering on raw, not enhanced, intensity.
%       cleanedImage   - 2-D numeric, the preprocessed image (see
%                        PREPROCESSLOWRESIMAGE), used only to build the QC
%                        overlay visualization.
%       imageID        - string, used to build cell ID labels.
%       pixelSize_um   - scalar, physical pixel size (um/pixel). Unused by
%                        the filtering itself but accepted for interface
%                        consistency with callers that already have it on
%                        hand.
%       segConfig      - config.lowRes struct (see GETDEFAULTCONFIG) with
%                        fields cellposeMinSize_um, erosionDiskSize_px,
%                        minCellArea_px, maxCellArea_px,
%                        minCellIntensity_au, maxCellIntensity_au,
%                        enableWatershedSplit, watershedHMinima,
%                        watershedMinSplitArea_px (2026-08-30).
%
%   Output RESULT fields (the standard low-res segmentation contract,
%   documented in full in SEGMENTLOWRESCELLS.m and README.md's "Custom or
%   fallback segmentation" section):
%       labeledMask, overlay, numCells, areas_px, cellIDs, eccentricity,
%       circularity, capabilities (= {'cell'} - the low-res branch is
%       whole-cell-only regardless of segmentation method).
%
%   See also SEGMENTLOWRESCELLS, SEGMENTLOWRESCELLSCLASSICAL,
%   PREPROCESSLOWRESIMAGE.

if isfield(segConfig, 'preserveSegmenterInstances') && segConfig.preserveSegmenterInstances
    result = packagePreservingInstances(rawLabeledMask, intensityImage, cleanedImage, ...
        imageID, pixelSize_um, segConfig);
    return;
end

labeledMask = rawLabeledMask;

if isfield(segConfig, 'enableWatershedSplit') && segConfig.enableWatershedSplit
    labeledMask = splitTouchingCellsWatershed(labeledMask, segConfig.watershedHMinima, ...
        segConfig.watershedMinSplitArea_px);
end

minSizeInPixels = round(segConfig.cellposeMinSize_um / pixelSize_um);
labeledMask = bwareaopen(labeledMask, minSizeInPixels);
if segConfig.erosionDiskSize_px > 0
    labeledMask = imerode(labeledMask, strel('disk', segConfig.erosionDiskSize_px));
end
labeledMask = imfill(labeledMask, 'holes');
labeledMask = bwlabel(labeledMask);

%% Two-stage filter: area (pixels), then raw mean intensity
CC = bwconncomp(labeledMask);
cellAreas = cellfun(@numel, CC.PixelIdxList);
validByArea = cellAreas >= segConfig.minCellArea_px & cellAreas <= segConfig.maxCellArea_px;
areaFilteredMask = ismember(labelmatrix(CC), find(validByArea));

areaCC = bwconncomp(areaFilteredMask);
if areaCC.NumObjects > 0
    meanIntensities = [regionprops(areaCC, intensityImage, 'MeanIntensity').MeanIntensity];
    validByIntensity = meanIntensities >= segConfig.minCellIntensity_au & ...
                        meanIntensities <= segConfig.maxCellIntensity_au;
    finalMask = ismember(labelmatrix(areaCC), find(validByIntensity));
else
    finalMask = areaFilteredMask;  % empty; nothing to filter further
end

finalCC = bwconncomp(finalMask);
labeledMask = labelmatrix(finalCC);

%% Outputs
overlay = rgbLabelOverlay(cleanedImage, labeledMask);
roi = regionprops(labeledMask, 'Area', 'Eccentricity', 'Circularity');
numCells = finalCC.NumObjects;

result = struct();
result.labeledMask  = labeledMask;
result.overlay      = overlay;
result.numCells      = numCells;
result.areas_px      = single([roi.Area]);
result.eccentricity  = single([roi.Eccentricity]);
result.circularity   = single([roi.Circularity]);
result.cellIDs       = arrayfun(@(k) sprintf('%s_cell%d', imageID, k), 1:numCells, 'UniformOutput', false);
result.capabilities  = {'cell'};

end

% -------------------------------------------------------------------
function result = packagePreservingInstances(rawLabeledMask, intensityImage, ...
    cleanedImage, imageID, pixelSize_um, segConfig)
%PACKAGEPRESERVINGINSTANCES Apply the same size, hole, erosion, area and
%intensity rules as the legacy path, but to each segmenter instance
%separately, so touching cells returned as distinct labels stay distinct.
%The legacy path binarises the label image and relabels connected
%components, which merges touching instances before the watershed step.
L = double(rawLabeledMask);
L(~isfinite(L)) = 0;
labels = unique(L(:));
labels(labels <= 0) = [];
minSizeInPixels = round(segConfig.cellposeMinSize_um / pixelSize_um);
out = zeros(size(L));
next = 0;
se = [];
if segConfig.erosionDiskSize_px > 0
    se = strel('disk', segConfig.erosionDiskSize_px);
end
for k = 1:numel(labels)
    mask = L == labels(k);
    mask = imfill(mask, 'holes');
    if ~isempty(se)
        mask = imerode(mask, se);
    end
    % An instance is one connected object: keep its largest 8-connected
    % piece if erosion or the segmenter left fragments.
    cc = bwconncomp(mask, 8);
    if cc.NumObjects == 0
        continue;
    elseif cc.NumObjects > 1
        [~, largest] = max(cellfun(@numel, cc.PixelIdxList));
        mask = false(size(mask));
        mask(cc.PixelIdxList{largest}) = true;
    end
    % A filled hole never overwrites an instance already kept.
    mask = mask & out == 0;
    area = nnz(mask);
    if area < minSizeInPixels || area < segConfig.minCellArea_px || area > segConfig.maxCellArea_px
        continue;
    end
    meanIntensity = mean(double(intensityImage(mask)), 'omitnan');
    if meanIntensity < segConfig.minCellIntensity_au || meanIntensity > segConfig.maxCellIntensity_au
        continue;
    end
    next = next + 1;
    out(mask) = next;
end
labeledMask = out;
overlay = rgbLabelOverlay(cleanedImage, labeledMask);
roi = regionprops(labeledMask, 'Area', 'Eccentricity', 'Circularity');
numCells = next;
result = struct();
result.labeledMask  = labeledMask;
result.overlay      = overlay;
result.numCells     = numCells;
result.areas_px     = single([roi.Area]);
result.eccentricity = single([roi.Eccentricity]);
result.circularity  = single([roi.Circularity]);
result.cellIDs      = arrayfun(@(k) sprintf('%s_cell%d', imageID, k), 1:numCells, 'UniformOutput', false);
result.capabilities = {'cell'};
end

function labeledMask = splitTouchingCellsWatershed(rawMask, hMinima, minSplitArea_px)
%SPLITTOUCHINGCELLSWATERSHED Marker-free (distance-transform) watershed
%split of touching/merged blobs into separate instances - restores the
%original low-res script's own watershed algorithm (see this file's
%header for provenance and tuning notes).
%
%   labeledMask = splitTouchingCellsWatershed(rawMask, hMinima, minSplitArea_px)
%
%   Method: negative distance transform of the binarized mask, h-minima
%   suppression (HMINIMA controls how deep a "neck" between two touching
%   cells must be before it is treated as a real boundary rather than
%   shape noise - too small over-segments single irregular cells, too
%   large under-segments genuinely touching ones; tuned via real
%   execution, see VALIDATION_REPORT.md), then watershed.
%
%   IMPLEMENTATION NOTE (found via real testing, not assumed): naively
%   zeroing out every watershed ridge-line pixel (Ld==0) from the mask -
%   the literal reading of the original script's own commented-out code -
%   erodes the mask's TRUE OUTER BOUNDARY too, not just the true internal
%   split: MATLAB's WATERSHED draws a ridge at every basin-to-basin
%   transition, including the transition from a foreground basin to the
%   background "basin," so most of a blob's own perimeter gets flagged
%   the same way as a genuine internal neck. Confirmed on a synthetic
%   two-touching-circles test: the naive approach eroded ~11% of total
%   mask area and left several spurious single-pixel fragments regardless
%   of HMINIMA. Fixed here by (1) nearest-neighbor label propagation to
%   fill ridge pixels back in from their closest labeled basin (restores
%   the true outer boundary), (2) then clearing only pixels that are
%   adjacent to a DIFFERENT nonzero label (a true internal seam - never
%   true at the outer boundary, which is only ever adjacent to
%   background), and (3) a small stray-fragment cleanup independent of
%   the caller's own CELLPOSEMINSIZE_UM-derived threshold. Re-verified on
%   the same synthetic test: touching cells correctly split into 2
%   (98% area preserved, no stray fragments) across HMINIMA 1-8, and a
%   single irregular blob correctly stays unsplit across the same range -
%   see VALIDATION_REPORT.md for the full tuning evidence and real-data
%   results.
%
%   GUARD (MINSPLITAREA_PX): the watershed split is only ACCEPTED for an
%   original connected component at least this many pixels - a component
%   smaller than this is left completely untouched even if the distance
%   transform happens to find a ridge in it, since a component this small
%   is far more likely to be one genuinely irregular cell than two merged
%   ones, and accepting a spurious split there would fragment real cells
%   instead of fixing merged ones (the dominant failure mode for this
%   class of technique - a real risk observed during tuning, not a
%   hypothetical one).
%
%   Inputs:
%       rawMask         - labeled or logical mask, background = 0/false.
%       hMinima         - scalar, h-minima suppression depth passed to
%                         IMHMIN (see config.lowRes.watershedHMinima).
%       minSplitArea_px - scalar, minimum original-component size (in
%                         pixels) for the split to be accepted (see
%                         config.lowRes.watershedMinSplitArea_px).
%
%   Output:
%       labeledMask - logical mask (background = false), NOT yet relabeled
%                     into sequential instance numbers - the caller
%                     (FILTERANDPACKAGELOWRESSEGMENTATION.m) relabels via
%                     BWLABEL as part of its existing pipeline.
%
%   See also FILTERANDPACKAGELOWRESSEGMENTATION, GETDEFAULTCONFIG.

binaryMask = rawMask > 0;
if ~any(binaryMask(:))
    labeledMask = binaryMask;
    return;
end

D = -bwdist(~binaryMask);
D(~binaryMask) = -Inf;
D = imhmin(D, hMinima);
Ld = watershed(D);
Ld(~binaryMask) = 0;   % background is not a real basin for our purposes

% Fill ridge-line/boundary pixels back in from their nearest labeled
% basin - restores the TRUE outer boundary (see IMPLEMENTATION NOTE
% above; without this, most of the mask's own perimeter gets eroded, not
% just the true internal split).
[~, nearestIdx] = bwdist(Ld > 0);
propagated = zeros(size(binaryMask));
propagated(binaryMask) = Ld(nearestIdx(binaryMask));

% A true internal seam is a pixel adjacent to a DIFFERENT nonzero label
% (never true at the outer boundary, which is only ever adjacent to
% background/0) - clear only those pixels, splitting merged blobs apart
% without eroding the true outer boundary.
up    = [propagated(1,:);   propagated(1:end-1,:)];
down  = [propagated(2:end,:); propagated(end,:)];
left  = [propagated(:,1),   propagated(:,1:end-1)];
right = [propagated(:,2:end), propagated(:,end)];
isSeam = (propagated > 0) & ( ...
    (up    > 0 & up    ~= propagated) | ...
    (down  > 0 & down  ~= propagated) | ...
    (left  > 0 & left  ~= propagated) | ...
    (right > 0 & right ~= propagated));
splitMask = propagated;
splitMask(isSeam) = 0;

% Small stray-fragment cleanup (watershed-boundary noise, well below any
% real cell size) - independent of the caller's own
% CELLPOSEMINSIZE_UM-derived threshold, which may be too permissive to
% catch this class of artifact on real data (see IMPLEMENTATION NOTE).
splitMask(~bwareaopen(splitMask > 0, 4)) = 0;

origCC = bwconncomp(binaryMask);
origAreas = cellfun(@numel, origCC.PixelIdxList);
labeledMask = false(size(binaryMask));
for k = 1:origCC.NumObjects
    idx = origCC.PixelIdxList{k};
    if origAreas(k) >= minSplitArea_px
        labeledMask(idx) = splitMask(idx) > 0;
    else
        labeledMask(idx) = true;
    end
end

end

function overlay = rgbLabelOverlay(cleanedImage, labeledMask)
% LABELOVERLAY returns the unchanged grey image when no label survives the
% filters; replicate it to RGB so a field with zero valid cells is reported
% as an empty result instead of failing validateSegmentationResult's RGB
% check (found with a synthetic low-signal field, December 2026).
overlay = labeloverlay(rescale(cleanedImage), labeledMask, 'Transparency', 0.6);
if ndims(overlay) == 2
    overlay = repmat(overlay, 1, 1, 3);
end
end
