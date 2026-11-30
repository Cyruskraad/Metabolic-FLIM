function [isSignificant, stars] = computeSignificanceStars(pValue, alpha)
%COMPUTESIGNIFICANCESTARS Standard significance flag + star string from a p-value.
%
%   [isSignificant, stars] = computeSignificanceStars(pValue, alpha)
%
%   Factored out (2026-08-30, external review item 3) so the exact same
%   thresholds are used whether the caller is judging a RAW p-value
%   (runGroupComparison.m) or an ADJUSTED (multiple-comparison-corrected)
%   p-value (runStatisticalAnalysis.m) - previously this logic was only
%   inlined once, against the raw p-value, so an adjusted p-value never
%   actually drove significance/stars even when correction was enabled
%   (a confirmed gap: figures/tables keyed off .isSignificant/.significanceStars
%   would show the UNCORRECTED result regardless of
%   config.stats.multipleComparisonCorrection).
%
%   INPUTS
%       pValue - scalar p-value (raw or adjusted), in [0,1].
%       alpha  - significance threshold (e.g. config.stats.alpha).
%
%   OUTPUTS
%       isSignificant - logical, pValue < alpha.
%       stars         - '' | '*' | '**' | '***' (p<0.05 / p<0.01 / p<0.001).
%
%   See also RUNGROUPCOMPARISON, RUNSTATISTICALANALYSIS.

    isSignificant = pValue < alpha;
    stars = '';
    if pValue < 0.001
        stars = '***';
    elseif pValue < 0.01
        stars = '**';
    elseif pValue < 0.05
        stars = '*';
    end
end
