function bootResult = runBootstrapCI(controlData, treatedData, nBootstrap)
%RUNBOOTSTRAPCI Bootstrap confidence intervals for mean diff, median diff,
%and Cohen's d effect size between a control and treated sample.
%
%   bootResult = runBootstrapCI(controlData, treatedData, nBootstrap)
%
%   Ported from the companion low-resolution statistics script.
%
%   INPUTS
%       controlData - numeric vector of control-group values (may contain
%                     NaNs; NaNs are stripped before resampling).
%       treatedData - numeric vector of treatment-group values (may
%                     contain NaNs; NaNs are stripped before resampling).
%       nBootstrap  - number of bootstrap resamples to draw (e.g. 1000).
%
%   OUTPUTS
%       bootResult - struct with fields:
%           .meanDiffCI   - [2.5th 97.5th] percentile CI of
%                            mean(treated) - mean(control) across
%                            bootstrap resamples.
%           .medianDiffCI - [2.5th 97.5th] percentile CI of
%                            median(treated) - median(control).
%           .effectSizeCI - [2.5th 97.5th] percentile CI of Cohen's d
%                            (pooled-SD effect size) computed per
%                            resample.
%
%   METHOD
%       Standard nonparametric percentile bootstrap: on each of
%       nBootstrap iterations, an independent random resample (with
%       replacement, same size as the original group) is drawn from each
%       group, and the statistic of interest is recomputed. The 2.5th and
%       97.5th percentiles of the resulting distribution form a 95%
%       percentile confidence interval.
%
%   REPRODUCIBILITY / RNG SEEDING
%       This function deliberately does NOT call rng() itself. The
%       caller (runStatisticalAnalysis.m) is responsible for calling
%       rng(config.stats.randomSeed) ONCE, at the very start of the whole
%       analysis run, before any resampling anywhere in the pipeline. This
%       is a bug fix vs. the original implementation, which had no RNG
%       seed at all anywhere in the stack, making every bootstrap result
%       non-reproducible run to run. Caller must call rng(seed) before
%       invoking this function for reproducible results; this function
%       deliberately does not seed the RNG itself so a caller running many
%       variables/pairs seeds once, not per-call.
%
%   GUARDS
%       If either group has fewer than 2 valid (non-NaN) samples,
%       bootstrap resampling is not meaningful; all three CI fields are
%       returned as [NaN NaN] rather than erroring.
%
%   UNITS
%       meanDiffCI/medianDiffCI are in the same units as the input data.
%       effectSizeCI is dimensionless (Cohen's d).

    controlData = controlData(isfinite(controlData));
    treatedData = treatedData(isfinite(treatedData));

    if numel(controlData) < 2 || numel(treatedData) < 2
        bootResult.meanDiffCI = [NaN NaN];
        bootResult.medianDiffCI = [NaN NaN];
        bootResult.effectSizeCI = [NaN NaN];
        return;
    end

    meanDiffs = zeros(nBootstrap, 1);
    medianDiffs = zeros(nBootstrap, 1);
    effectSizes = zeros(nBootstrap, 1);

    for i = 1:nBootstrap
        controlSample = datasample(controlData, numel(controlData));
        treatedSample = datasample(treatedData, numel(treatedData));
        meanDiffs(i) = mean(treatedSample) - mean(controlSample);
        medianDiffs(i) = median(treatedSample) - median(controlSample);
        effectSizes(i) = cohensD(controlSample, treatedSample);
    end

    bootResult.meanDiffCI = finitePercentileCI(meanDiffs);
    bootResult.medianDiffCI = finitePercentileCI(medianDiffs);
    bootResult.effectSizeCI = finitePercentileCI(effectSizes);
end

function d = cohensD(a, b)
%COHENSD Local helper: pooled-SD Cohen's d effect size between samples a
%and b, kept self-contained so runBootstrapCI.m has no external
%dependency (mirrors the pooled-SD formula used in runGroupComparison.m).
    n1 = numel(a);
    n2 = numel(b);
    std1 = std(a);
    std2 = std(b);
    pooledSD = sqrt(((n1-1)*std1^2 + (n2-1)*std2^2) / max(n1+n2-2, 1));
    if isfinite(pooledSD) && pooledSD > eps
        d = (mean(b) - mean(a)) / pooledSD;
    else
        d = NaN;
    end
end

function ci = finitePercentileCI(values)
%FINITEPERCENTILECI Ignore undefined zero-variance resamples.
    values = values(isfinite(values));
    if isempty(values)
        ci = [NaN NaN];
    else
        ci = prctile(values, [2.5, 97.5]);
    end
end
