function metricsRow = computeLowResMetrics(nadh, fad, segResult, config) %#ok<INUSD>
%COMPUTELOWRESMETRICS Per-cell FLIM metric extraction for the low-res branch.
%
%   METRICSROW = COMPUTELOWRESMETRICS(NADH, FAD, SEGRESULT, CONFIG) computes
%   one scalar value per segmented cell for each metric in the low-res
%   FLIM redox/metabolic panel, matching the original
%   Low_resolution_FLIM_Analysis_Code.m's per-cell formula-extraction
%   pattern: build a 2-D "formula image" from the whole NADH/FAD parameter
%   images, then take REGIONPROPS(..., 'MeanIntensity') over SEGRESULT's
%   labeled cell mask to reduce it to one value per cell - the same
%   reduction the original performed inside its processAndSaveImage/
%   FColor helpers (Category A port; see ENGINEERING_LOG.md).
%
%   Confirmed bug fixes applied here (documented, not silent):
%     - Unsafe denominator handling. The original divided formula
%       numerators by raw denominator images (and, for ORR, by
%       (NADH+FAD) with no guard at all). Earlier refactor revisions added
%       EPS, which avoided Inf but converted unsupported positive/zero
%       measurements into huge finite values. Every ratio below now uses
%       SAFERATIO: an unsupported pixel is NaN, while 0/positive remains a
%       measured zero.
%     - FLIRR2 restored. The original script documented the FLIRR2
%       formula (NADH{4} ./ FAD{4}) in a comment but never executed or
%       stored it - a declared-but-dead output column. It is computed and
%       stored here using exactly the formula the original comment
%       specified.
%     - Historical intensity endpoints restored as NADH_Intensity_au and
%       FAD_Intensity_au from the fitted I_Sum images. The original script
%       referenced undefined I_NADH/I_FAD variables at this point, but its
%       channel map and redox formulas identify I_Sum as fluorophore
%       intensity; Events is a photon-count/segmentation channel and is not
%       substituted here.
%
%   Scientific convention preserved exactly (NOT a bug - do not
%   "symmetrize" this): A_rel(0)/A_rel(1) and Tau[1]/Tau[2] are labeled in
%   OPPOSITE order between the NADH and FAD channels.
%     - NADH: aRel0 = free-NADH amplitude,  aRel1 = bound-NADH amplitude;
%              tau1 = free-NADH lifetime,    tau2 = bound-NADH lifetime.
%     - FAD:  aRel0 = bound-FAD amplitude,   aRel1 = free-FAD amplitude;
%              tau1 = bound-FAD lifetime,    tau2 = free-FAD lifetime.
%     (FAD free/bound uses tau2/tau1 and aRel1/aRel0 - the reverse index
%     order from NADH.)
%
%   Inputs:
%       nadh      - struct from LOADCHANNELIMAGES(labelDir, 'lowres') for
%                   the NADH channel; fields .events, .iSum, .aRel0,
%                   .aRel1, .tau1, .tau2, .tauAvInt, .tauAvAmp, .xi2, each
%                   a 2-D numeric image.
%       fad       - struct from LOADCHANNELIMAGES(labelDir, 'lowres') for
%                   the FAD channel; same fields as NADH.
%       segResult - struct from SEGMENTLOWRESCELLS; fields .labeledMask
%                   (labeled cell mask, background = 0), .numCells,
%                   .areas_px, .cellIDs (cellstr), .eccentricity,
%                   .circularity.
%       config    - full pipeline config struct from GETDEFAULTCONFIG.
%                   Not consulted by any formula below (every metric here
%                   is a fixed scientific formula with no tunable
%                   parameter); accepted for interface consistency with
%                   the rest of the pipeline.
%
%   Output METRICSROW is a struct where every field is a 1xN row vector
%   (N = segResult.numCells; N = 0 yields empty 1x0 rows, not an error -
%   an image with no valid segmented cells is a normal input), except
%   CellIDs which is a 1xN cellstr:
%
%       ORR             - nadh.iSum ./ fad.iSum, an unbounded fitted
%                          NAD(P)H-to-flavin intensity ratio.
%       NADH_MetInd     - nadh.aRel0 ./ nadh.aRel1. Free/bound
%                          NADH amplitude ratio.
%       FLIRR1          - nadh.aRel1 ./ fad.aRel0.
%       FLIRR2          - nadh.aRel1 ./ fad.aRel1. (restored; see
%                          above)
%       TauAvInt_NADH   - per-cell mean of nadh.tauAvInt.
%       TauAvAmp_NADH   - per-cell mean of nadh.tauAvAmp.
%       TauAvInt_FAD    - per-cell mean of fad.tauAvInt.
%       TauAvAmp_FAD    - per-cell mean of fad.tauAvAmp.
%       NADH_t_free     - per-cell mean of nadh.tau1.
%       NADH_t_bound    - per-cell mean of nadh.tau2.
%       FAD_t_free      - per-cell mean of fad.tau2.  (reversed index)
%       FAD_t_bound     - per-cell mean of fad.tau1.  (reversed index)
%       NADH_a_free     - per-cell mean of nadh.aRel0.
%       NADH_a_bound    - per-cell mean of nadh.aRel1.
%       FAD_a_free      - per-cell mean of fad.aRel1. (reversed index)
%       FAD_a_bound     - per-cell mean of fad.aRel0. (reversed index)
%       NADH_X2         - per-cell mean of nadh.xi2.
%       FAD_X2          - per-cell mean of fad.xi2.
%       CellNumber      - scalar, segResult.numCells for this image (NOT
%                          repeated per cell - see the BUG FIX comment
%                          at its assignment below for why, and how this
%                          differs slightly from the original's grouped
%                          SUM semantics).
%       Area_px         - segResult.areas_px, pixels.
%       Eccentricity    - segResult.eccentricity.
%       Circularity     - segResult.circularity.
%       CellIDs         - segResult.cellIDs (cellstr, 1xN), stored as-is.
%                          IDENTIFIER COLUMN - NEVER mean/average this
%                          field. Any downstream aggregation code that
%                          averages metricsRow fields across cells MUST
%                          explicitly skip 'CellIDs' by name (fix for a
%                          confirmed original bug where a CellIDs-like
%                          column was accidentally averaged into NaN).
%       OMI_Index       - CALCULATEOMIINDEX(metricsRow.ORR,
%                          metricsRow.TauAvAmp_NADH,
%                          metricsRow.TauAvAmp_FAD); per-image-normalized
%                          Optical Metabolic Imaging index (see
%                          CALCULATEOMIINDEX for the formula).
%
%   Method: every ratio metric is computed as a whole 2-D image first
%   (SAFERATIO), then reduced to one
%   value per cell via REGIONPROPS(segResult.labeledMask, formulaImage,
%   'MeanIntensity') - i.e. each cell's value is the mean of the formula
%   image over that cell's pixels, exactly matching the original script's
%   FColor/processAndSaveImage extraction.
%
%   Units: ORR/NADH_MetInd/FLIRR1/FLIRR2/OMI_Index are dimensionless
%   ratios; TauAvInt_*/TauAvAmp_*/*_t_free/*_t_bound are lifetimes in the
%   same units as the source TIFFs (typically nanoseconds); *_a_free/
%   *_a_bound are dimensionless relative amplitudes; *_X2 is a
%   dimensionless fit goodness (chi-squared); Area_px is in pixels;
%   Eccentricity/Circularity are dimensionless shape descriptors.
%
%   See also LOADCHANNELIMAGES, SEGMENTLOWRESCELLS, CALCULATEOMIINDEX,
%   GETDEFAULTCONFIG.

% NOTE: config is accepted for interface consistency with the rest of the
% pipeline; no field of it is needed by the fixed formulas below (see
% %#ok<INUSD> on the function signature line above).

labeledMask = segResult.labeledMask;
numCells    = segResult.numCells;

metricsRow = struct();

%% Intensity / redox ratios
nadhISum = double(nadh.iSum);
fadISum = double(fad.iSum);
nadhARel0 = double(nadh.aRel0);
nadhARel1 = double(nadh.aRel1);
fadARel0 = double(fad.aRel0);
fadARel1 = double(fad.aRel1);
% Historical fitted-intensity endpoints, restored with explicit arbitrary
% units after they were accidentally omitted by the refactor.
metricsRow.NADH_Intensity_au = extractPerCellMean(labeledMask, nadhISum);
metricsRow.FAD_Intensity_au = extractPerCellMean(labeledMask, fadISum);
metricsRow.ORR = extractPerCellMean(labeledMask, ...
    safeRatio(nadhISum, fadISum));
% Ratio of summed intensities over the same valid pixels (finite channels,
% positive FAD). Unlike the pixelwise mean above, it weights each pixel by
% its intensity, so dim boundary pixels with noisy ratios contribute less
% (Georgakoudi et al., J. Biomed. Opt. 30:S23901, 2025, section 2.4). It is
% exported for sensitivity analysis and kept out of the legacy statistics
% panel (see selectStatisticsVariableNames.m).
metricsRow.ORR_RatioOfSums = extractPerCellRatioOfSums(labeledMask, nadhISum, fadISum);

%% Amplitude ratios
metricsRow.NADH_MetInd = extractPerCellMean(labeledMask, ...
    safeRatio(nadhARel0, nadhARel1));

metricsRow.FLIRR1 = extractPerCellMean(labeledMask, ...
    safeRatio(nadhARel1, fadARel0));

% FLIRR2 (bug fix - restored; see function header).
metricsRow.FLIRR2 = extractPerCellMean(labeledMask, ...
    safeRatio(nadhARel1, fadARel1));

%% Lifetimes (direct per-cell means, no ratio)
metricsRow.TauAvInt_NADH = extractPerCellMean(labeledMask, nadh.tauAvInt);
metricsRow.TauAvAmp_NADH = extractPerCellMean(labeledMask, nadh.tauAvAmp);
metricsRow.TauAvInt_FAD  = extractPerCellMean(labeledMask, fad.tauAvInt);
metricsRow.TauAvAmp_FAD  = extractPerCellMean(labeledMask, fad.tauAvAmp);

metricsRow.NADH_t_free  = extractPerCellMean(labeledMask, nadh.tau1);
metricsRow.NADH_t_bound = extractPerCellMean(labeledMask, nadh.tau2);
% FAD free/bound uses the reversed tau index - see function header.
metricsRow.FAD_t_free  = extractPerCellMean(labeledMask, fad.tau2);
metricsRow.FAD_t_bound = extractPerCellMean(labeledMask, fad.tau1);

%% Relative amplitudes
metricsRow.NADH_a_free  = extractPerCellMean(labeledMask, nadh.aRel0);
metricsRow.NADH_a_bound = extractPerCellMean(labeledMask, nadh.aRel1);
% FAD free/bound uses the reversed aRel index - see function header.
metricsRow.FAD_a_free  = extractPerCellMean(labeledMask, fad.aRel1);
metricsRow.FAD_a_bound = extractPerCellMean(labeledMask, fad.aRel0);

%% Fit goodness
metricsRow.NADH_X2 = extractPerCellMean(labeledMask, nadh.xi2);
metricsRow.FAD_X2  = extractPerCellMean(labeledMask, fad.xi2);

%% Segmentation-derived / identifier columns
% BUG FIX (found via real MATLAB execution): CellNumber must be a SCALAR
% (one count per SAMPLE), not repeated once per cell. The original script
% stored it as exactly one scalar per sample row
% (MainTable{DataN{i},"CellNumber"} = {numCells}) and later specifically
% SUMMED it across a group's samples (via a name-checked sumFunc branch in
% calculateCellMeans) to get a group's total cell count - a materially
% different value from what a per-cell-repeated vector would produce once
% grouped/averaged. This pipeline's calculateGroupMeans.m aggregates all
% columns uniformly by MEAN (average cells/sample within a group) rather
% than replicating the original's one-column special-cased SUM (total
% cells in the group) - a disclosed, intentional simplification (avoids a
% fragile magic-string column-name check), not an attempt to reproduce
% the original's sum exactly. If a group's TOTAL cell count is needed,
% multiply the reported per-sample mean by the number of samples in that
% group, or compute it directly from segResult.numCells per sample.
metricsRow.CellNumber   = numCells;
metricsRow.Area_px      = reshape(segResult.areas_px, 1, []);
metricsRow.Eccentricity = reshape(segResult.eccentricity, 1, []);
metricsRow.Circularity  = reshape(segResult.circularity, 1, []);
% CellIDs is an identifier column - NEVER average/mean this field in any
% downstream aggregation (see function header).
% Cells cut by the field edge have truncated area and shape (2026-12 QC flag).
metricsRow.TouchesImageBorder = extractTouchesBorder(labeledMask);
metricsRow.CellIDs = reshape(segResult.cellIDs, 1, []);
metricsRow.LegacyCellIDs = cellfun(@matlab.lang.makeValidName, ...
    metricsRow.CellIDs, 'UniformOutput', false);
centroidRoi = regionprops(labeledMask, 'Centroid');
if isempty(centroidRoi)
    metricsRow.CentroidX_px = zeros(1, 0);
    metricsRow.CentroidY_px = zeros(1, 0);
else
    centroids = vertcat(centroidRoi.Centroid);
    metricsRow.CentroidX_px = reshape(centroids(:, 1), 1, []);
    metricsRow.CentroidY_px = reshape(centroids(:, 2), 1, []);
end

%% Derived composite index (per-image normalized - see CALCULATEOMIINDEX)
metricsRow.OMI_Index = calculateOMIIndex(metricsRow.ORR, ...
    metricsRow.TauAvAmp_NADH, metricsRow.TauAvAmp_FAD);
% Explicit semantic alias. OMI_Index is retained as the historical output
% contract; this name prevents accidental interpretation as a globally or
% control-reference normalized between-sample endpoint.
metricsRow.OMI_WithinImageNormalized = metricsRow.OMI_Index;

end

% -------------------------------------------------------------------
function flags = extractTouchesBorder(labeledMask)
labels = unique(labeledMask(:));
labels(labels == 0) = [];
edgeLabels = unique([labeledMask(1, :), labeledMask(end, :), labeledMask(:, 1).', labeledMask(:, end).']);
flags = ismember(labels(:).', edgeLabels);
end

function values = extractPerCellRatioOfSums(labeledMask, numeratorImage, denominatorImage)
labels = unique(labeledMask(:));
labels(labels == 0) = [];
values = NaN(1, numel(labels));
valid = isfinite(numeratorImage) & isfinite(denominatorImage) & denominatorImage > 0;
for i = 1:numel(labels)
    inCell = labeledMask == labels(i) & valid;
    denominator = sum(denominatorImage(inCell));
    if any(inCell(:)) && denominator > 0
        values(i) = sum(numeratorImage(inCell)) / denominator;
    end
end
end

function values = extractPerCellMean(labeledMask, formulaImage)
%EXTRACTPERCELLMEAN Per-cell mean of FORMULAIMAGE over LABELEDMASK.
%   Returns a 1xN double row vector (N = number of labeled cells).
%   Returns 1x0 empty when LABELEDMASK contains no labeled cells, instead
%   of erroring. Formula-image NaNs are unsupported pixels (for example,
%   a zero intensity denominator); they are omitted from a cell mean. A
%   cell with no finite supported pixels remains NaN rather than becoming
%   a fabricated finite value.

labels = unique(labeledMask(:));
labels(labels == 0) = [];
values = NaN(1, numel(labels));
for i = 1:numel(labels)
    pixelValues = formulaImage(labeledMask == labels(i));
    pixelValues = pixelValues(isfinite(pixelValues));
    if ~isempty(pixelValues)
        values(i) = mean(pixelValues);
    end
end

end
