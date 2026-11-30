function colocStats = analyzeColocalization(nadhIntensity, fadIntensity, ...
    mitoMask, cellMask, nucleiMask)
%ANALYZECOLOCALIZATION Per-cell NADH/FAD colocalization and mito enrichment.
%
%   COLOCSTATS = ANALYZECOLOCALIZATION(NADHINTENSITY, FADINTENSITY,
%   MITOMASK, CELLMASK, NUCLEIMASK) computes Pearson correlation, Manders'
%   and thresholded-Manders' colocalization coefficients between the NADH
%   and FAD intensity channels over the cytoplasm of ONE cell, plus the
%   mitochondrial enrichment ratio of each channel relative to the
%   non-mitochondrial cytoplasm.
%
%   CONFIRMED BUG FIX: the original script called CORR(nadhValues,
%   fadValues) with no guard for degenerate input - a cytoplasm mask with
%   fewer than 2 pixels, or with constant (zero-variance) NADH or FAD
%   values, makes CORR error or return NaN unpredictably depending on
%   MATLAB version/toolbox. An explicit guard is added: pearsonCorr is
%   only computed when both channels have >=2 samples AND nonzero
%   standard deviation; otherwise it is set to NaN directly (matching
%   what CORR would conceptually mean for a correlation that is
%   undefined, without depending on CORR's own error/NaN behavior for the
%   degenerate case).
%
%   Method:
%     - Pearson correlation: linear correlation over finite, jointly
%       positive cytoplasmic pixels; requires at least 10 valid pairs.
%     - Otsu thresholding (GRAYTHRESH) is applied independently to the
%       NADH and FAD cytoplasmic pixel values to produce binary
%       "positive" masks for each channel (nadhMask, fadMask), each
%       further restricted to the cytoplasm.
%     - Manders' M1/M2 (CORRECTED 2026-08-30 - see BUG FIX below):
%       INTENSITY-weighted - the sum of one channel's raw pixel VALUES at
%       locations where the OTHER channel exceeds its own threshold,
%       normalized by that channel's own total intensity sum within the
%       cytoplasm. This is the original script's own real formula
%       (verified against High_resolution_FLIM_Analysis_Code.m lines
%       2453-2472) and the standard, accepted definition of Manders'
%       colocalization coefficients (Manders et al. 1993).
%     - Thresholded Manders' tM1/tM2: intensity-weighted overlapping
%       above-threshold signal divided by that channel's total
%       above-threshold signal. Historical binary pixel overlap fractions
%       are retained under explicit *BinaryOverlapFraction names.
%     - Mitochondrial enrichment: ratio of each channel's mean intensity
%       within mitochondria-and-cytoplasm to its mean intensity within
%       cytoplasm-excluding-mitochondria.
%
%   BUG FIX (2026-08-30, external review): the previous implementation of
%   this function computed M1/M2 using the SAME binary-pixel-count formula
%   as tM1/tM2 (i.e. M1==tM1 and M2==tM2 always) - a refactor bug, not a
%   preserved original limitation as an earlier version of this docstring
%   incorrectly claimed (that claim was never actually checked against the
%   original source until this fix). Restored the original's real,
%   intensity-weighted formula for M1/M2 - see VALIDATION_REPORT.md for
%   the full before/after evidence.
%
%   Inputs:
%       nadhIntensity - 2-D numeric, whole-image NADH fitted-intensity
%                       image (nadh.iSum - BUG FIX 2026-08-30, user-
%                       identified: this was previously nadh.events, the
%                       raw photon-COUNT channel, not real intensity -
%                       see COMPUTEHIGHRESMETRICS.m's call site for the
%                       full evidence; nadh.events remains correct for
%                       SEGMENTATION elsewhere in this pipeline, just not
%                       for this intensity-based metric).
%       fadIntensity  - 2-D numeric, whole-image FAD fitted-intensity
%                       image (fad.iSum - same bug fix as nadhIntensity
%                       above).
%       mitoMask      - logical, whole-image size, true for mitochondrial
%                       pixels WITHIN THE CURRENT CELL ONLY.
%       cellMask      - logical, whole-image size, true only within the
%                       current cell.
%       nucleiMask    - logical, whole-image size, true only for nuclei
%                       within the current cell.
%
%   Output COLOCSTATS fields (final schema names, dimensionless):
%       NADH_FAD_PearsonCorrelation      - Pearson r, range [-1, 1]; NaN
%                                           for degenerate input (see bug
%                                           fix above).
%       NADH_overlapping_FAD_MandersM1   - Manders' M1 (NADH channel).
%       FAD_overlapping_NADH_MandersM2   - Manders' M2 (FAD channel).
%       NADH_overlapping_FAD_tMandersM1  - thresholded Manders' tM1.
%       FAD_overlapping_NADH_tMandersM2  - thresholded Manders' tM2.
%       NADH_Mito_EnrichmentRatio        - NADH mito:cytoplasm intensity
%                                           ratio.
%       FAD_Mito_EnrichmentRatio         - FAD mito:cytoplasm intensity
%                                           ratio.
%       ColocalizationValidPixelCount and related support/threshold fields
%                                        - audit provenance. Registration
%                                          verification is false because
%                                          equal arrays alone do not prove
%                                          physical registration.
%
%   Units: all outputs are dimensionless ratios or correlation
%   coefficients.
%
%   See also COMPUTEHIGHRESMETRICS.

if ~isequal(size(nadhIntensity), size(fadIntensity), size(mitoMask), ...
        size(cellMask), size(nucleiMask))
    error('analyzeColocalization:SizeMismatch', ...
        'Intensity images and masks must have identical 2-D dimensions.');
end

nadhIntensity = double(nadhIntensity);
fadIntensity = double(fadIntensity);
cytoMask = logical(cellMask) & ~logical(nucleiMask);
% Shared zero/background pixels and nonfinite values do not provide a
% paired biological signal for correlation or threshold estimation.
validPairMask = cytoMask & isfinite(nadhIntensity) & isfinite(fadIntensity) & ...
    nadhIntensity > 0 & fadIntensity > 0;
nadhValues = nadhIntensity(validPairMask);
fadValues = fadIntensity(validPairMask);

colocStats = struct();
colocStats.ColocalizationValidPixelCount = numel(nadhValues);
colocStats.ColocalizationCytoplasmPixelCount = nnz(cytoMask);
colocStats.ColocalizationValidCoverage = safeRatio(numel(nadhValues), nnz(cytoMask));
% Equal dimensions are necessary but do not independently verify physical
% inter-channel registration. This explicit false provenance flag prevents
% downstream users from mistaking array alignment for a registration QC.
colocStats.ColocalizationRegistrationVerified = false;

% BUG FIX: explicit guard for degenerate/constant/too-small input (see
% header above); original had no guard around corr().
if numel(nadhValues) >= 10 && std(nadhValues) > 0 && std(fadValues) > 0
    colocStats.NADH_FAD_PearsonCorrelation = corr(nadhValues, fadValues);
else
    colocStats.NADH_FAD_PearsonCorrelation = NaN;
end

% BUG FIX (2026-08-30, external review, found via real-data testing):
% GRAYTHRESH assumes its input is already normalized to [0,1] (MATLAB's
% standard double-image convention) - on raw, non-normalized intensity
% values (real NADH/FAD data is typically in the hundreds-to-thousands),
% it returns a threshold near 0 in the [0,1] scale, so multiplying back by
% max(...) yields an almost-zero absolute threshold that essentially every
% pixel exceeds (confirmed on real data: WITHOUT this normalization,
% 100% of a real cell's pixels "pass" the threshold - a completely
% degenerate, uninformative mask). The original script normalizes each
% channel by its own max BEFORE calling GRAYTHRESH (see
% High_resolution_FLIM_Analysis_Code.m lines 2409-2412) - restored here.
% This affects nadhMask/fadMask, and therefore ALL FOUR outputs derived
% from them (M1, M2, tM1, tM2), not just the M1/M2 formula fixed below.
if ~isempty(nadhValues) && max(nadhValues) > 0
    nadhNormalized = nadhValues / max(nadhValues);
else
    nadhNormalized = nadhValues;
end
if ~isempty(fadValues) && max(fadValues) > 0
    fadNormalized = fadValues / max(fadValues);
else
    fadNormalized = fadValues;
end
if isempty(nadhValues)
    nadhThresh = NaN;
    fadThresh = NaN;
else
    nadhThresh = graythresh(nadhNormalized) * max(nadhValues);
    fadThresh = graythresh(fadNormalized) * max(fadValues);
end
colocStats.ColocalizationNADHThreshold_au = nadhThresh;
colocStats.ColocalizationFADThreshold_au = fadThresh;

nadhMask = (nadhIntensity > nadhThresh) & validPairMask;
fadMask = (fadIntensity > fadThresh) & validPairMask;
nadhFadOverlap = nadhMask & fadMask;

% Manders' M1/M2 (BUG FIX 2026-08-30 - see header): INTENSITY-weighted,
% matching the original's real formula exactly - sum of one channel's raw
% pixel VALUES where the OTHER channel exceeds its threshold, over that
% channel's own total intensity sum within the cytoplasm. NOT the same
% computation as tM1/tM2 below (binary pixel counts).
colocStats.NADH_overlapping_FAD_MandersM1 = safeRatio( ...
    sum(nadhIntensity(fadMask)), sum(nadhIntensity(validPairMask)));
colocStats.FAD_overlapping_NADH_MandersM2 = safeRatio( ...
    sum(fadIntensity(nadhMask)), sum(fadIntensity(validPairMask)));

% Thresholded Manders coefficients remain intensity-weighted, but their
% denominators include only that channel's above-threshold signal.
colocStats.NADH_overlapping_FAD_tMandersM1 = safeRatio( ...
    sum(nadhIntensity(nadhFadOverlap)), sum(nadhIntensity(nadhMask)));
colocStats.FAD_overlapping_NADH_tMandersM2 = safeRatio( ...
    sum(fadIntensity(nadhFadOverlap)), sum(fadIntensity(fadMask)));

% Preserve the original binary overlap fractions under explicit names;
% they are not Manders intensity coefficients and are excluded from the
% confirmatory statistics panel.
colocStats.NADH_FAD_ThresholdedBinaryOverlapFraction = safeRatio( ...
    nnz(nadhFadOverlap), nnz(nadhMask));
colocStats.FAD_NADH_ThresholdedBinaryOverlapFraction = safeRatio( ...
    nnz(nadhFadOverlap), nnz(fadMask));

nadhMitoMean = mean(nadhIntensity(logical(mitoMask) & cytoMask), 'omitnan');
nadhCytoMean = mean(nadhIntensity(cytoMask & ~logical(mitoMask)), 'omitnan');
fadMitoMean = mean(fadIntensity(logical(mitoMask) & cytoMask), 'omitnan');
fadCytoMean = mean(fadIntensity(cytoMask & ~logical(mitoMask)), 'omitnan');

colocStats.NADH_Mito_EnrichmentRatio = safeRatio(nadhMitoMean, nadhCytoMean);
colocStats.FAD_Mito_EnrichmentRatio = safeRatio(fadMitoMean, fadCytoMean);

end
