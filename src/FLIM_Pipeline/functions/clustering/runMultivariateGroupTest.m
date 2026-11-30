function result = runMultivariateGroupTest(X, cellInfo, config)
%RUNMULTIVARIATEGROUPTEST Whole-panel multivariate group test (MANOVA) -
%Tier C of the clustering plan, a cheap add-on given the per-image
%aggregation machinery Tiers A/B already needed.
%
%   RESULT = RUNMULTIVARIATEGROUPTEST(X, CELLINFO, CONFIG)
%
%   Aggregates X to one row per IMAGE (mean vector - same
%   non-pseudoreplication pattern as the rest of this feature), then runs
%   MATLAB's manova1 across the condition groups (natively supports 2 or
%   more groups).
%
%   INPUTS
%       X        - nCells x nMetrics, standardized or original units (see
%                  BUILDMETRICMATRIX) - manova1's test statistics
%                  (Wilks' lambda, its chi-square approximation, and the
%                  resulting p-value) are invariant to a per-column
%                  linear rescaling, so either X or Xoriginal is valid
%                  here; X is used so the canonical-loading MAGNITUDES
%                  returned below are comparable across metrics with very
%                  different native units/scales.
%       cellInfo - table aligned row-for-row with X (see
%                  BUILDMETRICMATRIX): ImageLabel, CellID, GroupID.
%       config   - full pipeline config struct. Uses config.stats.alpha.
%
%   OUTPUT (RESULT struct)
%       testsPerformed  - false (with .note explaining why) if fewer than
%                         2 groups, or too few images relative to the
%                         number of metrics tested, are available.
%       dimensionsSignificant - manova1's d (number of significant
%                         canonical dimensions at config.stats.alpha).
%       pValue          - manova1's per-dimension p-value vector.
%       wilksLambda     - manova1 stats.lambda (Wilks' lambda per
%                         dimension test).
%       eigenvalues     - manova1 stats.eigenval.
%       canonicalLoadings - manova1 stats.eigenvec (nMetrics x nMetrics) -
%                         which metrics drive each canonical dimension of
%                         the multivariate group separation; a genuinely
%                         interpretable output, not just a p-value.
%       canonicalScores - manova1 stats.canon (nImages x nMetrics).
%       groupNames      - manova1 stats.gnames, the group label ORDER
%                         eigenvec/canon's rows/columns correspond to.
%       imageLabels     - the unique image labels aggregated (same row
%                         order as the perImageX manova1 was actually run
%                         on).
%
%   See also BUILDMETRICMATRIX, CALCULATEGROUPMEANS.

imageLabels = cellstr(cellInfo.ImageLabel);
groupIDs = cellstr(cellInfo.GroupID);
[uImages, ~, imgIdx] = unique(imageLabels, 'stable');
nImages = numel(uImages);
nMetrics = size(X, 2);

perImageX = zeros(nImages, nMetrics);
perImageGroup = cell(nImages, 1);
for im = 1:nImages
    rowsHere = (imgIdx == im);
    perImageX(im, :) = mean(X(rowsHere, :), 1);
    perImageGroup{im} = groupIDs{find(rowsHere, 1)};
end

result = struct();
uGroups = unique(perImageGroup);

% manova1 needs at least 2 groups and, for a numerically meaningful fit,
% more observations than metrics tested (a hard requirement of the
% underlying MANOVA - it errors on a rank-deficient within-group
% covariance otherwise) - checked here so this returns a clear
% testsPerformed=false instead of letting manova1's own error propagate.
if numel(uGroups) < 2 || nImages <= nMetrics
    result.testsPerformed = false;
    result.note = sprintf(['MANOVA skipped: needs >= 2 condition groups and more images than ' ...
        'metrics tested (got %d image(s), %d group(s), %d metric(s)).'], nImages, numel(uGroups), nMetrics);
    return;
end

[d, p, manovaStats] = manova1(perImageX, perImageGroup, config.stats.alpha);

result.testsPerformed = true;
result.dimensionsSignificant = d;
result.pValue = p;
result.wilksLambda = manovaStats.lambda;
result.eigenvalues = manovaStats.eigenval;
result.canonicalLoadings = manovaStats.eigenvec;
result.canonicalScores = manovaStats.canon;
result.groupNames = manovaStats.gnames;
result.imageLabels = uImages;

end
