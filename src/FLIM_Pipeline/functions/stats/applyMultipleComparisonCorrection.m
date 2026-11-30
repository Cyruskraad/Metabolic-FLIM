function adjustedP = applyMultipleComparisonCorrection(pValues, method)
%APPLYMULTIPLECOMPARISONCORRECTION Adjust a vector of p-values for
%multiple hypothesis testing.
%
%   adjustedP = applyMultipleComparisonCorrection(pValues, method)
%
%   NEW in this refactor - config-gated, opt-in, additive feature. The
%   original pipeline scripts (Statsiscs_V2_C2.m and the companion
%   low-resolution script) applied NO multiple-comparison correction at
%   all. This project's original-compatible configuration defaults to
%   'none'; Bonferroni and Benjamini-Hochberg are selectable.
%
%   INPUTS
%       pValues - numeric vector of raw p-values from independent tests.
%       method  - one of:
%                   'none'               - pass-through, no correction
%                                          (default pipeline behavior).
%                   'bonferroni'         - Bonferroni correction: each
%                                          p-value multiplied by the
%                                          number of tests, capped at 1.
%                                          Simple and conservative;
%                                          controls family-wise error
%                                          rate (FWER).
%                   'benjamini-hochberg' - Benjamini-Hochberg step-up
%                                          procedure; controls the false
%                                          discovery rate (FDR), less
%                                          conservative than Bonferroni.
%
%   OUTPUTS
%       adjustedP - numeric vector, same size/order as pValues, containing
%                    the corrected p-values.
%
%   METHOD
%       All three methods here are standard, well-known multiple-testing
%       corrections widely used in the field; no novel statistical method
%       is introduced. See e.g. Benjamini & Hochberg (1995), "Controlling
%       the False Discovery Rate," J. R. Stat. Soc. B, 57(1), 289-300.
%
%   UNITS
%       Dimensionless (probabilities in [0,1]).

    originalSize = size(pValues);   % preserved for the final reshape - see fix below
    pValues = pValues(:);
    m = numel(pValues);

    switch lower(method)
        case 'none'
            adjustedP = pValues;

        case 'bonferroni'
            adjustedP = min(pValues * m, 1);

        case 'benjamini-hochberg'
            [pSorted, sortIdx] = sort(pValues, 'ascend');
            ranks = (1:m)';
            adjSorted = min(1, pSorted .* m ./ ranks);

            % Enforce monotonicity: each adjusted p >= the next one,
            % working from the largest rank down (standard BH step-up
            % cumulative-minimum enforcement).
            for i = (m-1):-1:1
                adjSorted(i) = min(adjSorted(i), adjSorted(i+1));
            end

            adjustedP = zeros(m, 1);
            adjustedP(sortIdx) = adjSorted;

        otherwise
            error('applyMultipleComparisonCorrection:UnknownMethod', ...
                'Unknown multiple comparison correction method: %s', method);
    end

    % BUG FIX (found via real execution, testCoreCalculations.m): pValues
    % was reassigned to a column vector above (pValues = pValues(:)) before
    % this reshape ran, so `size(pValues)` here was always [m,1] regardless
    % of the caller's original orientation - a row-vector input silently
    % came back as a column vector. Reshape to the ORIGINAL size instead.
    adjustedP = reshape(adjustedP, originalSize);
end
