function [medianXi2, fractionFailed] = summarizeCellChiSquare(cellMasks, xi2Image, failThreshold)
%SUMMARIZECELLCHISQUARE Robust per-cell summary of a chi-squared map.
%   [MEDIANXI2, FRACTIONFAILED] = SUMMARIZECELLCHISQUARE(CELLMASKS, XI2IMAGE,
%   FAILTHRESHOLD) returns, for every cell, the median chi-squared of its
%   finite pixels and the fraction of those pixels at or above FAILTHRESHOLD.
%
%   CELLMASKS is either a logical mask of one cell or a label matrix
%   (0 = background); in the latter case the cells are returned in
%   ascending label order, as in COMPUTELOWRESMETRICS. A cell without finite
%   chi-squared pixels returns NaN for both values.
%
%   Version 1.0.1 replaces the per-cell mean used in 1.0.0. A mean is
%   dominated by isolated failed pixel fits: in real high-resolution fields,
%   about 15 pixels per cell with chi-squared of 1e4 to 1e6 raised the cell
%   mean above the failure threshold although the pixel-median was about 1.07.
%   The median describes the cell's fits, and FRACTIONFAILED reports how many
%   pixels failed.

if islogical(cellMasks)
    masks = {cellMasks};
else
    labels = unique(cellMasks(:));
    labels(labels == 0) = [];
    masks = arrayfun(@(k) cellMasks == k, labels(:).', 'UniformOutput', false);
end
medianXi2 = NaN(1, numel(masks));
fractionFailed = NaN(1, numel(masks));
for i = 1:numel(masks)
    values = double(xi2Image(masks{i}));
    values = values(isfinite(values));
    if ~isempty(values)
        medianXi2(i) = median(values);
        fractionFailed(i) = mean(values >= failThreshold);
    end
end
end
