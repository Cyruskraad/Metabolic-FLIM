function [stats, cleanedControl, cleanedTreatment] = runGroupComparison(controlData, treatmentData, config, varName)
%RUNGROUPCOMPARISON Core pairwise statistical comparison between one
%control group and one treatment group, for a single variable.
%
%   stats = runGroupComparison(controlData, treatmentData, config, varName)
%
%   Ports the canonical decision tree from Statsiscs_V2_C2.m (confirmed by
%   the project's audit to be the complete, historically-validated
%   version), plus a validated outlier-detection feature ported from a
%   separate incomplete prototype. Several confirmed bugs in the
%   originals are fixed here; see the "BUG FIXES" section below. No
%   statistical method beyond what is listed there has been changed.
%
%   INPUTS
%       controlData    - numeric vector of control-group sample values
%                        (may contain NaN).
%       treatmentData  - numeric vector of treatment-group sample values
%                        (may contain NaN).
%       config         - config struct (see getDefaultConfig.m). Uses
%                        config.stats.alpha, config.stats.removeOutliers,
%                        config.stats.outlierIqrMultiplier.
%       varName        - name of the variable being compared (string),
%                        stored on the output for traceability.
%
%   OUTPUTS
%       stats - struct with (depending on whether testsPerformed):
%           .variable               - varName, echoed back.
%           .testsPerformed         - logical; false if the constant-data
%                                      or empty-group guard triggered and
%                                      no test was run.
%           .outlierControlCount    - # outliers removed from control
%                                      group (0 if removeOutliers=false).
%           .outlierTreatmentCount  - # outliers removed from treatment
%                                      group (0 if removeOutliers=false).
%           .raw.<group>Mean/Std/Median/Iqr/N/Sem  - descriptive stats
%                                      computed on the PRE-outlier-removal
%                                      (but NaN-stripped) data.
%           .cleaned.<group>Mean/Std/Median/Iqr/N/Sem - descriptive stats
%                                      computed on the POST-outlier-removal
%                                      data actually fed into the test
%                                      machinery (identical to .raw when
%                                      removeOutliers=false).
%           .controlMean/.controlStd/.controlMedian/.controlIqr/.controlN/.controlSem
%           .treatmentMean/.treatmentStd/.treatmentMedian/.treatmentIqr/.treatmentN/.treatmentSem
%                                    - convenience aliases equal to the
%                                      .cleaned.* values (the data that
%                                      fed the actual test).
%           .absoluteChange         - treatmentMean - controlMean.
%           .percentChange          - percent change, or NaN if
%                                      controlMean ~ 0 (see BUG FIXES).
%           .percentChangeUndefined - true if percentChange is NaN due to
%                                      near-zero control mean.
%           .effectSize             - Cohen's d (pooled SD).
%           .controlIsNormal/.treatmentIsNormal/.isNormallyDistributed
%           .normalityTestFailed    - true if both Shapiro-Wilk and the
%                                      lillietest fallback failed for
%                                      either group; failure is handled
%                                      conservatively as non-normal.
%           .homogeneousVariances
%           .varianceTestFailed     - true if the variance test threw.
%           .levenetestFailed       - backward-compatible alias of
%                                      varianceTestFailed, always present.
%           .testUsed               - 'Student t-test' | 'Welch t-test' |
%                                      'Mann-Whitney U test'.
%           .pValue, .testStat, .df (NaN for the rank-sum test).
%           .isSignificant, .significanceStars
%           .power, .sampleSizeNeeded - APPROXIMATE, see step 10 notes.
%
%   BUG FIXES vs. the originals (documented so a reviewer can locate each)
%       1. percentChange guard: the original computed
%          (absoluteChange/controlMean)*100 with NO guard, silently
%          producing Inf/NaN with no flag when controlMean ~ 0. This
%          version guards with abs(controlMean) > eps, sets percentChange
%          to NaN and stats.percentChangeUndefined = true in that case, so
%          a silent Inf never leaks into a downstream results table.
%       2. normality-test failure: the original silently defaulted to
%          "assume normal" if both Shapiro-Wilk and the lillietest
%          fallback failed. This version records normalityTestFailed and
%          fails closed to the nonparametric path. Constant groups are
%          also explicitly non-normal; two distinct constant groups are
%          compared by Mann-Whitney rather than incorrectly discarded as
%          if they were one identical constant distribution.
%       3. Levene TestType harmonization: the project's audit found the
%          two original scripts disagreed on this. The low-resolution
%          script explicitly passed 'TestType','LeveneAbsolute' to
%          vartestn; the high-resolution canonical script omitted
%          'TestType' entirely, which means it actually ran MATLAB's
%          DEFAULT test type - Bartlett's test - despite being labeled
%          "Levene's test" throughout its code and comments. This
%          refactor STANDARDIZES on explicit 'TestType','LeveneAbsolute',
%          matching what both scripts' naming/intent clearly wanted. A
%          careful reviewer comparing outputs numerically against the
%          high-resolution original may see small differences here as a
%          direct, deliberate consequence of this fix.
%       4. Sample-size formula consistency: the original had a SEPARATE
%          fallback-on-exception branch using ceil(16/d^2), numerically
%          inconsistent with the primary formula ceil(2*(2.8/d)^2) which
%          is approx. 15.68/d^2. Since the primary formula is pure
%          closed-form arithmetic already guarded by max(d,eps), it
%          cannot throw, so there is no need for (and this version does
%          not implement) any fallback branch - eliminating the
%          inconsistency by construction.
%       5. Empty-group / constant-data guard: the original did not
%          explicitly guard empty groups after NaN removal, which could
%          throw an index-out-of-bounds error. This version treats an
%          empty cleaned group the same as the constant-data case:
%          stats.testsPerformed = false and all test-related fields are
%          left as NaN/empty, rather than erroring.
%       6. Outlier removal raw+cleaned retention: unlike the original
%          outlier-detection prototype (which only exposed
%          post-outlier-removal descriptive stats and discarded the raw
%          comparison, and which also recomputed outlier removal
%          redundantly up to 3x per variable), this function calls
%          removeOutliersIQR ONCE per group and retains BOTH the raw
%          (pre-removal) and cleaned (post-removal) descriptive
%          statistics side by side in stats.raw / stats.cleaned, so a
%          reviewer can see both.
%
%   Step 10 (power/sample-size) is a hand-rolled closed-form
%   APPROXIMATION preserved exactly from the canonical script - see the
%   comment directly above that code block. It is NOT a rigorous power
%   calculation (e.g. not MATLAB's sampsizepwr with a proper
%   noncentral-t distribution); report these numbers to readers as
%   approximate, not exact.
%
%   UNITS
%       Mean/std/median/iqr/sem/absoluteChange are in the same units as
%       the input data. percentChange is in percent. effectSize, power
%       are dimensionless. pValue is a probability in [0,1].

    stats = struct();
    stats.variable = varName;
    stats.requestedTestMethod = char(config.stats.testMethod);
    stats.selectedTestMethod = '';
    stats.testSelectionReason = '';
    stats.controlNormalityTest = '';
    stats.treatmentNormalityTest = '';
    stats.controlNormalityPValue = NaN;
    stats.treatmentNormalityPValue = NaN;
    stats.varianceTest = 'LeveneAbsolute';
    stats.variancePValue = NaN;
    stats.varianceTestFailed = false;
    stats.levenetestFailed = false;

    % ---- Step 1: remove non-finite values ----
    % NaN, +Inf and -Inf are invalid observations for these finite-valued
    % procedures. Retain counts so the changed N is auditable.
    stats.nonFiniteControlCount = sum(~isfinite(controlData));
    stats.nonFiniteTreatmentCount = sum(~isfinite(treatmentData));
    controlData = controlData(isfinite(controlData));
    treatmentData = treatmentData(isfinite(treatmentData));

    % ---- Step 2: optional outlier removal (raw + cleaned retained) ----
    rawControl = controlData;
    rawTreatment = treatmentData;

    if isfield(config, 'stats') && isfield(config.stats, 'removeOutliers') && config.stats.removeOutliers
        [cleanedControl, nOutControl, ~] = removeOutliersIQR(controlData, config.stats.outlierIqrMultiplier);
        [cleanedTreatment, nOutTreatment, ~] = removeOutliersIQR(treatmentData, config.stats.outlierIqrMultiplier);

        % Drop the NaN-flagged outliers so downstream stats operate on
        % genuinely valid data only (NaN-in-place was for index
        % alignment with parallel arrays upstream; here we compact).
        cleanedControl = cleanedControl(~isnan(cleanedControl));
        cleanedTreatment = cleanedTreatment(~isnan(cleanedTreatment));

        stats.outlierControlCount = nOutControl;
        stats.outlierTreatmentCount = nOutTreatment;
    else
        cleanedControl = controlData;
        cleanedTreatment = treatmentData;
        stats.outlierControlCount = 0;
        stats.outlierTreatmentCount = 0;
    end

    stats.raw = descriptiveStats(rawControl, rawTreatment);
    stats.cleaned = descriptiveStats(cleanedControl, cleanedTreatment);

    % Convenience aliases: everything from step 3 onward operates on the
    % CLEANED data (documented original prototype behavior).
    controlData = cleanedControl;
    treatmentData = cleanedTreatment;

    stats.controlMean = stats.cleaned.controlMean;
    stats.controlStd = stats.cleaned.controlStd;
    stats.controlMedian = stats.cleaned.controlMedian;
    stats.controlIqr = stats.cleaned.controlIqr;
    stats.controlN = stats.cleaned.controlN;
    stats.controlSem = stats.cleaned.controlSem;

    stats.treatmentMean = stats.cleaned.treatmentMean;
    stats.treatmentStd = stats.cleaned.treatmentStd;
    stats.treatmentMedian = stats.cleaned.treatmentMedian;
    stats.treatmentIqr = stats.cleaned.treatmentIqr;
    stats.treatmentN = stats.cleaned.treatmentN;
    stats.treatmentSem = stats.cleaned.treatmentSem;

    % ---- Step 3: constant-data / empty-group guard ----
    isEmptyGroup = isempty(controlData) || isempty(treatmentData);
    isIdenticalConstant = ~isEmptyGroup && ...
        isscalar(unique(controlData)) && isscalar(unique(treatmentData)) && ...
        controlData(1) == treatmentData(1);

    if isEmptyGroup || isIdenticalConstant
        stats.testsPerformed = false;
        stats.absoluteChange = NaN;
        stats.percentChange = NaN;
        stats.percentChangeUndefined = true;
        stats.effectSize = NaN;
        stats.controlIsNormal = NaN;
        stats.treatmentIsNormal = NaN;
        stats.isNormallyDistributed = NaN;
        stats.normalityTestFailed = false;
        stats.homogeneousVariances = NaN;
        stats.testSelectionReason = 'No test: at least one group was empty or both groups were the same constant value.';
        stats.testUsed = '';
        stats.pValue = NaN;
        stats.testStat = NaN;
        stats.df = NaN;
        stats.isSignificant = false;
        stats.significanceStars = '';
        stats.power = NaN;
        stats.sampleSizeNeeded = NaN;
        return;
    end

    stats.testsPerformed = true;

    % ---- Step 5: absolute/percent change ----
    controlMean = stats.controlMean;
    treatmentMean = stats.treatmentMean;
    absoluteChange = treatmentMean - controlMean;
    stats.absoluteChange = absoluteChange;
    if abs(controlMean) > eps
        stats.percentChange = (absoluteChange / controlMean) * 100;
        stats.percentChangeUndefined = false;
    else
        stats.percentChange = NaN;
        stats.percentChangeUndefined = true;
    end

    % ---- Step 6: Cohen's d (pooled SD) ----
    n1 = numel(controlData);
    n2 = numel(treatmentData);
    std1 = stats.controlStd;
    std2 = stats.treatmentStd;
    pooledSD = sqrt(((n1-1)*std1^2 + (n2-1)*std2^2) / max(n1+n2-2, 1));
    if isfinite(pooledSD) && pooledSD > eps
        % Signed treatment-minus-control Cohen's d. Direction is part of
        % the scientific result; power uses the magnitude explicitly.
        stats.effectSize = (treatmentMean - controlMean) / pooledSD;
    else
        stats.effectSize = NaN;
    end

    % ---- Step 7: normality ----
    alpha = config.stats.alpha;
    [stats.controlIsNormal, controlNormalityFailed, ...
        stats.controlNormalityPValue, stats.controlNormalityTest] = ...
        assessNormality(controlData, alpha);
    [stats.treatmentIsNormal, treatmentNormalityFailed, ...
        stats.treatmentNormalityPValue, stats.treatmentNormalityTest] = ...
        assessNormality(treatmentData, alpha);
    stats.normalityTestFailed = controlNormalityFailed || treatmentNormalityFailed;
    stats.isNormallyDistributed = stats.controlIsNormal && stats.treatmentIsNormal;

    % ---- Step 8: Levene's test for variance homogeneity ----
    try
        stats.variancePValue = vartestn([controlData(:); treatmentData(:)], ...
            [ones(numel(controlData),1); 2*ones(numel(treatmentData),1)], ...
            'Display', 'off', 'TestType', 'LeveneAbsolute');
        stats.homogeneousVariances = stats.variancePValue > alpha;
    catch
        % If the equality-of-variance assumption cannot be checked, do
        % not route automatic analysis to the equal-variance t-test.
        stats.homogeneousVariances = false;
        stats.varianceTestFailed = true;
        stats.levenetestFailed = true;
    end

    % ---- Step 9: test selection ----
    requestedMethod = char(config.stats.testMethod);
    if strcmp(requestedMethod, 'automatic')
        if stats.isNormallyDistributed && stats.homogeneousVariances
            selectedMethod = 'student-t';
            stats.testSelectionReason = ...
                'Both groups passed normality and LeveneAbsolute did not reject equal variances.';
        elseif stats.isNormallyDistributed
            selectedMethod = 'welch-t';
            stats.testSelectionReason = ...
                'Both groups passed normality, but equal variances were rejected or could not be verified.';
        else
            selectedMethod = 'mann-whitney';
            stats.testSelectionReason = ...
                'At least one group did not pass normality or normality could not be verified.';
        end
    else
        selectedMethod = requestedMethod;
        stats.testSelectionReason = sprintf( ...
            'Forced by config.stats.testMethod=''%s''; assumption evidence is reported but did not select the test.', ...
            requestedMethod);
    end
    stats.selectedTestMethod = selectedMethod;

    switch selectedMethod
    case 'student-t'
        [~, p, ~, testStats] = ttest2(controlData, treatmentData, 'Alpha', alpha, 'Vartype', 'equal');
        stats.testUsed = 'Student t-test';
        stats.testStat = testStats.tstat;
        stats.df = testStats.df;
    case 'welch-t'
        [~, p, ~, testStats] = ttest2(controlData, treatmentData, 'Alpha', alpha, 'Vartype', 'unequal');
        stats.testUsed = 'Welch t-test';
        stats.testStat = testStats.tstat;
        stats.df = testStats.df;
    case 'mann-whitney'
        [p, ~, testStats] = ranksum(controlData, treatmentData);
        stats.testUsed = 'Mann-Whitney U test';
        if isfield(testStats, 'zval')
            stats.testStat = testStats.zval;
        else
            stats.testStat = testStats.ranksum;
        end
        stats.df = NaN;
    case 'ks-two-sample'
        [~, p, stats.testStat] = kstest2(controlData, treatmentData, 'Alpha', alpha);
        stats.testUsed = 'Two-sample Kolmogorov-Smirnov test';
        stats.df = NaN;
    otherwise
        error('runGroupComparison:InvalidTestMethod', ...
            'Unsupported config.stats.testMethod: %s', selectedMethod);
    end

    stats.pValue = p;
    [stats.isSignificant, stats.significanceStars] = computeSignificanceStars(stats.pValue, alpha);

    % ---- Step 10: power / sample-size APPROXIMATIONS ----
    % NOTE: this is a hand-rolled closed-form APPROXIMATION for
    % illustrative post-hoc power/sample-size, NOT a rigorous power
    % calculation (e.g. not MATLAB's sampsizepwr with a proper
    % noncentral-t distribution). Preserved from the original canonical
    % script exactly (same formula), since replacing it with a different
    % method would be an unauthorized change to the pipeline's
    % statistical methodology. Report these numbers to readers as
    % approximate, not exact.
    d = max(abs(stats.effectSize), eps);
    if stats.isNormallyDistributed
        ncp = d * sqrt((n1*n2)/(n1+n2));
        beta = 0.8 * (1 - 0.5 * exp(-0.5 * ncp * ncp));
        stats.power = min(max(beta, 0), 0.95);
    else
        dAdj = d * 0.95;
        ncp = dAdj * sqrt((n1*n2)/(n1+n2));
        beta = 0.8 * (1 - 0.5 * exp(-0.5 * ncp * ncp));
        stats.power = min(max(beta, 0), 0.95);
    end
    stats.sampleSizeNeeded = ceil(2 * ((2.8 / d)^2));
    if ~stats.isNormallyDistributed
        stats.sampleSizeNeeded = ceil(2 * ((2.8 / (d*0.85))^2));
    end
end

function [isNormal, allTestsFailed, pValue, testName] = assessNormality(data, alpha)
%ASSESSNORMALITY Test one group independently and fail closed.
if isscalar(unique(data))
    isNormal = false;
    allTestsFailed = false;
    pValue = NaN;
    testName = 'constant-data guard';
    return;
end
try
    [h, pValue] = shapiroWilkTest(data, alpha);
    isNormal = ~h;
    allTestsFailed = false;
    testName = 'Shapiro-Wilk';
catch
    try
        [h, pValue] = lillietest(data, 'Alpha', alpha);
        isNormal = ~h;
        allTestsFailed = false;
        testName = 'Lilliefors';
    catch
        isNormal = false;
        allTestsFailed = true;
        pValue = NaN;
        testName = 'unavailable';
    end
end
end

function ds = descriptiveStats(controlData, treatmentData)
%DESCRIPTIVESTATS Local helper: mean/std/median/iqr/n/sem for a control
%and a treatment vector. n==0 guarded so sem is NaN, not a divide-by-zero
%crash.
    ds = struct();

    n1 = numel(controlData);
    if n1 > 0
        ds.controlMean = mean(controlData);
        ds.controlStd = std(controlData);
        ds.controlMedian = median(controlData);
        ds.controlIqr = iqr(controlData);
        ds.controlN = n1;
        ds.controlSem = ds.controlStd / sqrt(n1);
    else
        ds.controlMean = NaN;
        ds.controlStd = NaN;
        ds.controlMedian = NaN;
        ds.controlIqr = NaN;
        ds.controlN = 0;
        ds.controlSem = NaN;
    end

    n2 = numel(treatmentData);
    if n2 > 0
        ds.treatmentMean = mean(treatmentData);
        ds.treatmentStd = std(treatmentData);
        ds.treatmentMedian = median(treatmentData);
        ds.treatmentIqr = iqr(treatmentData);
        ds.treatmentN = n2;
        ds.treatmentSem = ds.treatmentStd / sqrt(n2);
    else
        ds.treatmentMean = NaN;
        ds.treatmentStd = NaN;
        ds.treatmentMedian = NaN;
        ds.treatmentIqr = NaN;
        ds.treatmentN = 0;
        ds.treatmentSem = NaN;
    end
end
