function results = runStatisticalAnalysis(groupedTable, variableNames, config)
%RUNSTATISTICALANALYSIS Top-level orchestrator for the FLIM statistics
%module: pairs up control/treatment groups, runs the full pairwise
%comparison decision tree for every (variable, pair), computes bootstrap
%confidence intervals, and optionally applies a multiple-comparison
%correction across all tests performed.
%
%   results = runStatisticalAnalysis(groupedTable, variableNames, config)
%
%   INPUTS
%       groupedTable  - MATLAB table produced by calculateGroupMeans.m.
%                       groupedTable.Properties.RowNames holds group
%                       identifiers (e.g. 'Ctrl-50%-00h', 'PBM-50%-00h').
%                       groupedTable{groupName, varName}{1} is a 1xN
%                       numeric vector of that group's concatenated
%                       per-sample values for that variable.
%                       IMPORTANT: row names are always accessed via
%                       groupedTable.Properties.RowNames - NEVER via
%                       groupedTable.Row (does not exist; was a
%                       confirmed bug in the original code that crashed
%                       the entire statistics stage with
%                       "Unrecognized table variable name 'Row'.").
%       variableNames - cellstr of variable/column names in groupedTable
%                       to run comparisons for (e.g. {'ORR', 'Tm', ...}).
%       config        - config struct (see getDefaultConfig.m). Uses
%                       config.stats.* (alpha, bootstrapIterations,
%                       randomSeed, removeOutliers, outlierIqrMultiplier,
%                       multipleComparisonCorrection) and
%                       config.grouping.* (controlKeyword,
%                       treatmentKeyword).
%
%   OUTPUTS
%       results - nested struct with the shape:
%           results.(validVarName).(validConditionLabel) = stats
%       where stats is the output of runGroupComparison.m (with a
%       .bootstrap field added when tests were performed, and possibly a
%       .pValueAdjusted field added after multiple-comparison
%       correction). validVarName/validConditionLabel are produced via
%       matlab.lang.makeValidName so they are legal struct field names.
%
%       Concrete example access path:
%           results.ORR.x50_00h.pValue
%           results.ORR.x50_00h.bootstrap.meanDiffCI
%
%       results.meta - top-level metadata struct:
%           .pairsFound        - the pairs struct array returned by
%                                 findComparisonPairs.
%           .unpairedControls  - cellstr of control-group names that
%                                 could not be paired (see
%                                 findComparisonPairs.m).
%           .correctionMethod  - config.stats.multipleComparisonCorrection
%                                 as used.
%           .randomSeed        - config.stats.randomSeed as used.
%
%   BUG FIXES vs. the originals (see also the per-function headers for
%   findComparisonPairs.m, runGroupComparison.m, runBootstrapCI.m,
%   applyMultipleComparisonCorrection.m for full detail on each fix)
%       - RNG seeding: when config.stats.randomSeed is nonempty, rng(seed)
%         is called exactly ONCE here before any resampling. The default
%         numeric seed fixes the originals' non-reproducibility; an
%         explicitly empty seed preserves the caller's current stream.
%       - Multiple-comparison correction: opt-in via
%         config.stats.multipleComparisonCorrection. The project default
%         'none' reproduces the original unadjusted comparison family;
%         Bonferroni and Benjamini-Hochberg are selectable.
%         When enabled, every pValue actually tested across all
%         (variable, pair) combinations is corrected together and written
%         back as stats.pValueAdjusted, WITHOUT overwriting the raw
%         stats.pValue - both remain visible to the caller/report.
%       - Unpaired-controls reporting: findComparisonPairs no longer
%         silently drops unmatched control rows; this function collects
%         them and issues a warning (rather than erroring) so the
%         analysis proceeds with whatever pairs were actually found.
%
%   NOTE: this function is pure/testable - it does NOT write any files,
%   figures, or tables to disk. Persisting results is the job of a
%   separate, later pipeline stage.
%
%   UNITS
%       See runGroupComparison.m and runBootstrapCI.m for units of the
%       individual fields inside each stats struct.

    assertNoSanitizedIdentifierCollisions(groupedTable.Properties.RowNames, ...
        'statistical condition labels');
    assertNoSanitizedIdentifierCollisions(variableNames, 'statistical variable names');

    % ---- Step 1: optionally seed RNG ONCE for the whole analysis run ----
    % validateConfiguration accepts [] as an explicit opt-out for callers
    % that manage a shared stream. The default numeric seed is deterministic.
    if ~isempty(config.stats.randomSeed)
        rng(config.stats.randomSeed);
    end

    % ---- Step 2: find comparison pairs ----
    [pairs, unpairedControls] = findComparisonPairs(groupedTable.Properties.RowNames, config);

    if ~isempty(unpairedControls)
        warning('runStatisticalAnalysis:UnpairedControls', ...
            'The following control-type groups had no matching treatment-type group and were skipped: %s', ...
            strjoin(unpairedControls, ', '));
    end

    results = struct();

    % Bookkeeping to support the post-hoc multiple-comparison correction:
    % parallel lists of raw p-values and where to write them back.
    pValueList = [];
    writeBackVar = {};
    writeBackCond = {};

    % ---- Step 3: run comparisons for every pair x variable ----
    for pIdx = 1:numel(pairs)
        pair = pairs(pIdx);
        validCond = matlab.lang.makeValidName(pair.conditionLabel);

        for vIdx = 1:numel(variableNames)
            varName = variableNames{vIdx};
            validVar = matlab.lang.makeValidName(varName);

            controlData = groupedTable{pair.controlName, varName}{1};
            treatmentData = groupedTable{pair.treatmentName, varName}{1};

            [stats, cleanedControl, cleanedTreatment] = ...
                runGroupComparison(controlData, treatmentData, config, varName);

            if isfield(stats, 'testsPerformed') && stats.testsPerformed
                % Resample the observations used for the point estimate
                % and test, not the pre-outlier-removal vectors.
                bootResult = runBootstrapCI(cleanedControl, cleanedTreatment, ...
                    config.stats.bootstrapIterations);
                stats.bootstrap = bootResult;

                if isfinite(stats.pValue)
                    pValueList(end+1) = stats.pValue; %#ok<AGROW>
                    writeBackVar{end+1} = validVar; %#ok<AGROW>
                    writeBackCond{end+1} = validCond; %#ok<AGROW>
                end
            end

            results.(validVar).(validCond) = stats;
        end
    end

    % ---- Step 4: optional multiple-comparison correction ----
    % BUG FIX (2026-08-30, external review item 3): previously
    % pValueAdjusted was written back but .isSignificant/.significanceStars
    % (set inside runGroupComparison.m from the RAW p-value, before
    % correction was even computed) were never recomputed - so any
    % downstream table/figure keyed off those two fields showed the
    % UNCORRECTED significance result regardless of
    % config.stats.multipleComparisonCorrection. Now recomputed from
    % pValueAdjusted via the same COMPUTESIGNIFICANCESTARS helper
    % runGroupComparison.m itself uses for the raw p-value, so both are
    % judged by identical thresholds.
    if isfield(config.stats, 'multipleComparisonCorrection') && ...
            ~strcmpi(config.stats.multipleComparisonCorrection, 'none')
        if ~isempty(pValueList)
            adjustedP = applyMultipleComparisonCorrection(pValueList, config.stats.multipleComparisonCorrection);
            for k = 1:numel(adjustedP)
                results.(writeBackVar{k}).(writeBackCond{k}).pValueAdjusted = adjustedP(k);
                [results.(writeBackVar{k}).(writeBackCond{k}).isSignificant, ...
                    results.(writeBackVar{k}).(writeBackCond{k}).significanceStars] = ...
                    computeSignificanceStars(adjustedP(k), config.stats.alpha);
            end
        end
    end

    % ---- Step 5: metadata ----
    results.meta.pairsFound = pairs;
    results.meta.unpairedControls = unpairedControls;
    results.meta.correctionMethod = config.stats.multipleComparisonCorrection;
    results.meta.randomSeed = config.stats.randomSeed;
    results.meta.statisticalUnit = config.stats.statisticalUnit;
    results.meta.testMethod = config.stats.testMethod;
    results.meta.multipleComparisonFamilySize = numel(pValueList);
    results.meta.multipleComparisonFamily = ...
        'all tested variable-by-condition comparisons in this run';
end
