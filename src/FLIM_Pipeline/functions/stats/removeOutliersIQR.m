function [cleanedData, numOutliersRemoved, outlierIndices] = removeOutliersIQR(data, iqrMultiplier)
%REMOVEOUTLIERSIQR Tukey IQR-fence outlier detection/removal.
%
%   [cleanedData, numOutliersRemoved, outlierIndices] = removeOutliersIQR(data, iqrMultiplier)
%
%   Ported verbatim from the validated outlier-detection prototype
%   (confirmed sound by this project's audit).
%
%   INPUTS
%       data          - numeric vector, may contain NaNs.
%       iqrMultiplier - multiplier applied to the interquartile range to
%                        set the lower/upper Tukey fences (typically 1.5).
%
%   OUTPUTS
%       cleanedData        - same size as data; values identified as
%                             outliers are replaced with NaN. Outliers are
%                             NOT removed/compacted, so cleanedData stays
%                             index-aligned with data (and with any
%                             parallel arrays the caller maintains, e.g.
%                             cell IDs).
%       numOutliersRemoved  - count of values flagged as outliers.
%       outlierIndices      - linear indices (into data) of the flagged
%                             outliers.
%
%   METHOD
%       Classic Tukey fence method: outliers are values below
%       Q1 - iqrMultiplier*IQR or above Q3 + iqrMultiplier*IQR, where
%       Q1/Q3 are the 25th/75th percentiles of the non-NaN data and
%       IQR = Q3 - Q1.
%
%       Guard: if fewer than 4 valid (non-NaN) values are present, the
%       quartile estimates are considered unreliable and no outlier
%       removal is performed - the input is returned unchanged.
%
%   UNITS
%       Same units as the input data; fences are computed in those units.

    validData = data(~isnan(data));
    if length(validData) < 4
        cleanedData = data;
        numOutliersRemoved = 0;
        outlierIndices = [];
        return;
    end

    q1 = quantile(validData, 0.25);
    q3 = quantile(validData, 0.75);
    iqrVal = q3 - q1;
    lowerBound = q1 - iqrMultiplier * iqrVal;
    upperBound = q3 + iqrMultiplier * iqrVal;

    outlierIndices = find(~isnan(data) & (data < lowerBound | data > upperBound));
    numOutliersRemoved = length(outlierIndices);

    cleanedData = data;
    cleanedData(outlierIndices) = NaN;   % NaN-in-place, preserves array length/index alignment
end
