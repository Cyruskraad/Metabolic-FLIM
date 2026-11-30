classdef testStatisticsOrchestration < matlab.unittest.TestCase
    %TESTSTATISTICSORCHESTRATION Tests for runGroupComparison.m,
    %findComparisonPairs.m, runBootstrapCI.m, and runStatisticalAnalysis.m.
    %
    %   Focuses on the guard conditions, bug-fix behaviors, and wiring
    %   documented in each function's own header (exact-suffix pairing,
    %   empty/constant-data guards, percentChange-undefined guard,
    %   hand-computable Cohen's d, RNG-seeded bootstrap reproducibility)
    %   rather than re-deriving MATLAB's own ttest2/ranksum/vartestn
    %   implementations.

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)

        %% findComparisonPairs.m

        function testExactSuffixMatchPairsCorrectly(testCase)
            groupRowNames = {'Ctrl-50%-00h', 'PBM-50%-00h'};
            config = getDefaultConfig();
            [pairs, unpaired] = findComparisonPairs(groupRowNames, config);

            testCase.verifyEqual(numel(pairs), 1);
            testCase.verifyEqual(pairs(1).controlName, 'Ctrl-50%-00h');
            testCase.verifyEqual(pairs(1).treatmentName, 'PBM-50%-00h');
            testCase.verifyEqual(pairs(1).conditionLabel, '50%-00h');
            testCase.verifyEqual(pairs(1).matchingRule, 'exact-condition-suffix');
            testCase.verifyEmpty(unpaired);
        end

        function testSharedControlPairsSeparatelyWithTreatmentWavelengths(testCase)
            groupRowNames = {'Ctrl-90%-00h', 'PBM-90%-808nm-00h', ...
                'PBM-90%-780nm-00h'};
            config = getDefaultConfig();
            [pairs, unpaired] = findComparisonPairs(groupRowNames, config);

            testCase.verifyEqual(numel(pairs), 2);
            testCase.verifyEmpty(unpaired);
            testCase.verifyEqual({pairs.treatmentName}, groupRowNames(2:3));
            testCase.verifyEqual({pairs.conditionLabel}, ...
                {'90%-808nm-00h', '90%-780nm-00h'});
            testCase.verifyEqual({pairs.matchingRule}, repmat( ...
                {'shared-control-treatment-only-token'}, 1, 2));
            testCase.verifyEqual(pairs(1).ignoredTreatmentTokens, {'808nm'});
            testCase.verifyEqual(pairs(2).ignoredTreatmentTokens, {'780nm'});
        end

        function testTreatmentOnlyComparatorRuleCanBeDisabled(testCase)
            groupRowNames = {'Ctrl-90%-00h', 'PBM-90%-808nm-00h'};
            config = getDefaultConfig();
            config.grouping.treatmentOnlyComparisonTokenPatterns = {};
            [pairs, unpaired] = findComparisonPairs(groupRowNames, config);

            testCase.verifyEmpty(pairs);
            testCase.verifyEqual(unpaired, {'Ctrl-90%-00h'});
        end

        function testWavelengthSpecificControlDoesNotCrossMatch(testCase)
            groupRowNames = {'Ctrl-90%-808nm-00h', ...
                'PBM-90%-660nm-00h'};
            config = getDefaultConfig();
            [pairs, unpaired] = findComparisonPairs(groupRowNames, config);

            testCase.verifyEmpty(pairs);
            testCase.verifyEqual(unpaired, {'Ctrl-90%-808nm-00h'});
        end

        function testSubstringCollisionIsNotFalselyMatched(testCase)
            % BUG FIX regression: '5%-00h' must NOT match '50%-00h' just
            % because the original used contains() instead of an exact
            % match. Only an unrelated PBM row exists, so Ctrl-5%-00h
            % must end up unpaired, not incorrectly paired to PBM-50%-00h.
            groupRowNames = {'Ctrl-5%-00h', 'PBM-50%-00h'};
            config = getDefaultConfig();
            [pairs, unpaired] = findComparisonPairs(groupRowNames, config);

            testCase.verifyEmpty(pairs);
            testCase.verifyEqual(unpaired, {'Ctrl-5%-00h'});
        end

        function testUnmatchedControlIsReportedNotSilentlyDropped(testCase)
            groupRowNames = {'Ctrl-50%-00h', 'PBM-50%-00h', 'Ctrl-90%-17h'};
            config = getDefaultConfig();
            [pairs, unpaired] = findComparisonPairs(groupRowNames, config);

            testCase.verifyEqual(numel(pairs), 1);
            testCase.verifyEqual(unpaired, {'Ctrl-90%-17h'});
        end

        %% runGroupComparison.m - guards

        function testEmptyGroupGuardSkipsTesting(testCase)
            config = getDefaultConfig();
            stats = runGroupComparison([], [1 2 3], config, 'TestVar');

            testCase.verifyFalse(stats.testsPerformed);
            testCase.verifyTrue(isnan(stats.pValue));
            testCase.verifyFalse(stats.isSignificant);
            testCase.verifyEqual(stats.testUsed, '');
        end

        function testConstantDataGuardSkipsTesting(testCase)
            config = getDefaultConfig();
            stats = runGroupComparison([5 5 5], [5 5 5], config, 'TestVar');

            testCase.verifyFalse(stats.testsPerformed);
            testCase.verifyTrue(isnan(stats.effectSize));
        end

        function testDifferentConstantGroupsUseNonparametricTest(testCase)
            config = getDefaultConfig();
            stats = runGroupComparison(ones(1, 6), 2 .* ones(1, 6), ...
                config, 'TestVar');

            testCase.verifyTrue(stats.testsPerformed, ...
                'Two distinct constant groups contain a directional difference and must not be treated as identical data.');
            testCase.verifyEqual(stats.testUsed, 'Mann-Whitney U test');
            testCase.verifyEqual(stats.absoluteChange, 1, 'AbsTol', 0);
            testCase.verifyTrue(isfinite(stats.pValue));
            testCase.verifyTrue(isnan(stats.effectSize), ...
                'Cohen''s d is undefined when the pooled standard deviation is zero.');
        end

        function testPercentChangeUndefinedNearZeroControlMean(testCase)
            % BUG FIX regression: original produced a silent Inf/NaN with
            % no flag when controlMean ~ 0. Verify the guard fires.
            config = getDefaultConfig();
            stats = runGroupComparison([-1, 1], [10, 12], config, 'TestVar');

            testCase.verifyTrue(stats.testsPerformed);
            testCase.verifyTrue(stats.percentChangeUndefined);
            testCase.verifyTrue(isnan(stats.percentChange));
            testCase.verifyEqual(stats.absoluteChange, 11 - 0, 'AbsTol', 1e-9);
        end

        function testCohensDMatchesHandComputedSignedValue(testCase)
            % control=[1..5] (mean 3, std sqrt(2.5)), treatment=[6..10]
            % (mean 8, same std) -> equal-variance pooled SD = sample std,
            % so treatment-minus-control Cohen's d = (8-3) / sample SD.
            config = getDefaultConfig();
            control = 1:5;
            treatment = 6:10;
            expectedD = (mean(treatment) - mean(control)) / std(control);

            stats = runGroupComparison(control, treatment, config, 'TestVar');
            testCase.verifyEqual(stats.effectSize, expectedD, 'AbsTol', 1e-9);

            reversed = runGroupComparison(treatment, control, config, 'TestVar');
            testCase.verifyEqual(reversed.effectSize, -expectedD, 'AbsTol', 1e-9, ...
                'Cohen''s d must retain the treatment-minus-control direction.');
        end

        function testNaNValuesAreStrippedBeforeTesting(testCase)
            config = getDefaultConfig();
            stats = runGroupComparison([1 2 NaN 3], [4 5 6 NaN], config, 'TestVar');

            testCase.verifyEqual(stats.controlN, 3);
            testCase.verifyEqual(stats.treatmentN, 3);
        end

        function testInfiniteValuesAreStrippedBeforeTesting(testCase)
            config = getDefaultConfig();
            stats = runGroupComparison([1 2 3 Inf], [4 5 6 -Inf], config, 'TestVar');

            testCase.verifyEqual(stats.controlN, 3);
            testCase.verifyEqual(stats.treatmentN, 3);
            testCase.verifyTrue(isfinite(stats.controlMean));
            testCase.verifyTrue(isfinite(stats.treatmentMean));
        end

        function testOneConstantGroupDoesNotDefaultToParametricNormality(testCase)
            config = getDefaultConfig();
            stats = runGroupComparison([5 5 5 5], [1 2 3 4], config, 'TestVar');

            testCase.verifyTrue(stats.testsPerformed);
            testCase.verifyFalse(stats.controlIsNormal);
            testCase.verifyFalse(stats.isNormallyDistributed);
            testCase.verifyFalse(stats.normalityTestFailed);
            testCase.verifyEqual(stats.testUsed, 'Mann-Whitney U test');
        end

        function testStudentTTestSelectedForNormalEqualVarianceData(testCase)
            % Deterministic given a fixed seed: two normal samples with
            % equal variance and equal N should clear both the normality
            % and homogeneous-variance checks and select the Student
            % t-test path (not Welch, not Mann-Whitney).
            rng(42);
            control = randn(40, 1) + 10;
            treatment = randn(40, 1) + 10.5;
            config = getDefaultConfig();

            stats = runGroupComparison(control, treatment, config, 'TestVar');

            testCase.verifyTrue(stats.testsPerformed);
            testCase.verifyEqual(stats.testUsed, 'Student t-test');
            testCase.verifyTrue(stats.pValue >= 0 && stats.pValue <= 1);
            testCase.verifyFalse(isnan(stats.df));
        end

        %% Task 1 statistics contract: defaults, assumption evidence, and dispatch

        function testStatisticsDefaultsUseAutomaticCellNoCorrectionAndLegacyOmi(testCase)
            config = getDefaultConfig();

            testCase.verifyEqual(config.stats.testMethod, 'automatic');
            testCase.verifyEqual(config.stats.statisticalUnit, 'cell');
            testCase.verifyEqual(config.stats.multipleComparisonCorrection, 'none');
            testCase.verifyTrue(config.stats.includeLegacyWithinImageOmiInInference);
        end

        function testAutomaticStudentSelectionReportsAssumptionEvidence(testCase)
            rng(42);
            control = randn(40, 1) + 10;
            treatment = randn(40, 1) + 10.5;
            config = getDefaultConfig();

            stats = runGroupComparison(control, treatment, config, 'TestVar');

            testCase.verifyEqual(stats.requestedTestMethod, 'automatic');
            testCase.verifyEqual(stats.selectedTestMethod, 'student-t');
            testCase.verifyEqual(stats.testUsed, 'Student t-test');
            testCase.verifyEqual(stats.controlNormalityTest, 'Shapiro-Wilk');
            testCase.verifyEqual(stats.treatmentNormalityTest, 'Shapiro-Wilk');
            testCase.verifyTrue(isfinite(stats.controlNormalityPValue));
            testCase.verifyTrue(isfinite(stats.treatmentNormalityPValue));
            testCase.verifyEqual(stats.varianceTest, 'LeveneAbsolute');
            testCase.verifyTrue(isfinite(stats.variancePValue));
            testCase.verifyTrue(stats.controlIsNormal);
            testCase.verifyTrue(stats.treatmentIsNormal);
            testCase.verifyTrue(stats.homogeneousVariances);
            testCase.verifyFalse(stats.normalityTestFailed);
            testCase.verifyFalse(stats.varianceTestFailed);
            testCase.verifyFalse(stats.levenetestFailed);
            testCase.verifyEqual(stats.levenetestFailed, stats.varianceTestFailed);
        end

        function testAutomaticWelchSelectionReportsHeterogeneousVariance(testCase)
            rng(123);
            control = randn(40, 1);
            treatment = 4 .* randn(40, 1) + 1;
            config = getDefaultConfig();

            stats = runGroupComparison(control, treatment, config, 'TestVar');

            testCase.verifyEqual(stats.requestedTestMethod, 'automatic');
            testCase.verifyEqual(stats.selectedTestMethod, 'welch-t');
            testCase.verifyEqual(stats.testUsed, 'Welch t-test');
            testCase.verifyTrue(stats.controlIsNormal);
            testCase.verifyTrue(stats.treatmentIsNormal);
            testCase.verifyFalse(stats.homogeneousVariances);
            testCase.verifyEqual(stats.varianceTest, 'LeveneAbsolute');
            testCase.verifyTrue(isfinite(stats.variancePValue));
        end

        function testAutomaticMannWhitneySelectionReportsNonNormality(testCase)
            % Hand-constructed zero-inflated, right-skewed samples. The
            % checked Shapiro-Wilk p-values are < 2e-12 for both groups.
            control = [zeros(1, 35), 1, 2, 12];
            treatment = [zeros(1, 30), ones(1, 5), 3, 5, 20];
            config = getDefaultConfig();

            stats = runGroupComparison(control, treatment, config, 'TestVar');

            testCase.verifyEqual(stats.requestedTestMethod, 'automatic');
            testCase.verifyEqual(stats.selectedTestMethod, 'mann-whitney');
            testCase.verifyEqual(stats.testUsed, 'Mann-Whitney U test');
            testCase.verifyFalse(stats.controlIsNormal);
            testCase.verifyFalse(stats.treatmentIsNormal);
            testCase.verifyTrue(stats.isNormallyDistributed == false);
            testCase.verifyTrue(isfinite(stats.controlNormalityPValue));
            testCase.verifyTrue(isfinite(stats.treatmentNormalityPValue));
        end

        function testForcedMethodsRemainVisibleAndStillReportAssumptions(testCase)
            methods = {'student-t', 'welch-t', 'mann-whitney', 'ks-two-sample'};
            expectedLabels = {'Student t-test', 'Welch t-test', ...
                'Mann-Whitney U test', 'Two-sample Kolmogorov-Smirnov test'};
            control = 1:10;
            treatment = 11:20;

            for k = 1:numel(methods)
                config = getDefaultConfig();
                config.stats.testMethod = methods{k};
                stats = runGroupComparison(control, treatment, config, 'TestVar');

                testCase.verifyEqual(stats.requestedTestMethod, methods{k});
                testCase.verifyEqual(stats.selectedTestMethod, methods{k});
                testCase.verifyEqual(stats.testUsed, expectedLabels{k});
                testCase.verifyTrue(isfinite(stats.controlNormalityPValue));
                testCase.verifyTrue(isfinite(stats.treatmentNormalityPValue));
                testCase.verifyTrue(isfinite(stats.variancePValue));
            end
        end

        function testRunStatisticalAnalysisRecordsRequestedMethodMetadata(testCase)
            dataTable = table( ...
                {[1 2 3 4 5 6 7 8]; [2 3 4 5 6 7 8 9]}, ...
                'VariableNames', {'ORR'}, ...
                'RowNames', {'Ctrl-50%-00h', 'PBM-50%-00h'});
            config = getDefaultConfig();
            config.stats.bootstrapIterations = 25;

            results = runStatisticalAnalysis(dataTable, {'ORR'}, config);

            testCase.verifyEqual(results.meta.testMethod, 'automatic');
            testCase.verifyEqual(results.meta.statisticalUnit, 'cell');
            testCase.verifyEqual(results.meta.correctionMethod, 'none');
            testCase.verifyEqual(results.ORR.x50__00h.requestedTestMethod, 'automatic');
        end

        function testEmptyRandomSeedPreservesCallerStreamAndDoesNotCrash(testCase)
            dataTable = table( ...
                {[1 2 3 4 5 6 7 8]; [2 3 4 5 6 7 8 9]}, ...
                'VariableNames', {'ORR'}, ...
                'RowNames', {'Ctrl-50%-00h', 'PBM-50%-00h'});
            config = getDefaultConfig();
            config.stats.randomSeed = [];
            config.stats.bootstrapIterations = 25;

            rng(991);
            results = runStatisticalAnalysis(dataTable, {'ORR'}, config);
            stateAfterFirstCallerStream = rng;

            rng(992);
            runStatisticalAnalysis(dataTable, {'ORR'}, config);
            stateAfterSecondCallerStream = rng;

            testCase.verifyEmpty(results.meta.randomSeed);
            testCase.verifyTrue(results.ORR.x50__00h.testsPerformed);
            testCase.verifySize(results.ORR.x50__00h.bootstrap.meanDiffCI, [1 2]);
            testCase.verifyNotEqual(stateAfterFirstCallerStream.State, ...
                stateAfterSecondCallerStream.State, ...
                'An empty seed must not reset distinct caller-managed streams to one fixed state.');
        end

        function testInvalidStatisticalMethodRejectedByConfiguration(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.stats.testMethod = 'not-a-real-test';

            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidTestMethod');
        end

        function testOutlierRemovalRetainsBothRawAndCleanedStats(testCase)
            config = getDefaultConfig();
            config.stats.removeOutliers = true;
            config.stats.outlierIqrMultiplier = 1.5;
            control = [10, 11, 9, 10, 12, 9, 100];  % 100 is an obvious outlier
            treatment = [20, 21, 19, 20, 22];

            stats = runGroupComparison(control, treatment, config, 'TestVar');

            testCase.verifyEqual(stats.outlierControlCount, 1);
            testCase.verifyEqual(stats.raw.controlN, 7);
            testCase.verifyEqual(stats.cleaned.controlN, 6);
            testCase.verifyEqual(stats.controlN, stats.cleaned.controlN, ...
                'Convenience aliases (controlN etc.) must reflect the CLEANED data.');
        end

        %% runBootstrapCI.m

        function testBootstrapGuardsSmallSample(testCase)
            bootResult = runBootstrapCI(1, [2 3], 100);
            testCase.verifyEqual(bootResult.meanDiffCI, [NaN NaN]);
            testCase.verifyEqual(bootResult.medianDiffCI, [NaN NaN]);
            testCase.verifyEqual(bootResult.effectSizeCI, [NaN NaN]);
        end

        function testBootstrapCICoversTrueMeanDifference(testCase)
            % Deterministic given a fixed seed. control/treatment are
            % drawn from distributions with a known true mean difference
            % of 2; a 95% percentile CI over 1000 resamples should
            % contain that true difference.
            rng(7);
            control = randn(1, 60) + 10;
            treatment = randn(1, 60) + 12;

            bootResult = runBootstrapCI(control, treatment, 1000);

            testCase.verifyLessThanOrEqual(bootResult.meanDiffCI(1), 2);
            testCase.verifyGreaterThanOrEqual(bootResult.meanDiffCI(2), 2);
        end

        function testBootstrapEffectSizeCIRetainsDirection(testCase)
            rng(11);
            bootResult = runBootstrapCI([10 11 12 13 14], [1 2 3 4 5], 500);

            testCase.verifyLessThan(bootResult.effectSizeCI(2), 0, ...
                'A lower treatment distribution must have a negative Cohen''s d CI.');
        end

        %% runStatisticalAnalysis.m - end-to-end orchestration

        function testEndToEndOrchestrationOnSyntheticGroupedTable(testCase)
            rng(3);
            dataTable = table( ...
                {randn(1, 20) + 10; randn(1, 20) + 15}, ...
                'VariableNames', {'ORR'}, ...
                'RowNames', {'Ctrl-50%-00h', 'PBM-50%-00h'});
            config = getDefaultConfig();
            config.stats.bootstrapIterations = 200;
            config.stats.randomSeed = 1;

            results = runStatisticalAnalysis(dataTable, {'ORR'}, config);

            testCase.verifyTrue(isfield(results, 'ORR'));
            testCase.verifyTrue(isfield(results.ORR, 'x50__00h'));
            testCase.verifyTrue(results.ORR.x50__00h.testsPerformed);
            testCase.verifyTrue(isfield(results.ORR.x50__00h, 'bootstrap'));
            testCase.verifyEqual(numel(results.meta.pairsFound), 1);
            testCase.verifyEmpty(results.meta.unpairedControls);
            testCase.verifyEqual(results.meta.randomSeed, 1);
        end

        function testBootstrapUsesTheSameOutlierCleanedDataAsTheTest(testCase)
            dataTable = table( ...
                {[9 9 10 10 11 12 100]; [19 20 20 21 22]}, ...
                'VariableNames', {'ORR'}, ...
                'RowNames', {'Ctrl-50%-00h', 'PBM-50%-00h'});
            config = getDefaultConfig();
            config.stats.removeOutliers = true;
            config.stats.bootstrapIterations = 250;
            config.stats.randomSeed = 17;

            results = runStatisticalAnalysis(dataTable, {'ORR'}, config);
            rng(config.stats.randomSeed);
            expected = runBootstrapCI([9 9 10 10 11 12], [19 20 20 21 22], ...
                config.stats.bootstrapIterations);

            testCase.verifyEqual(results.ORR.x50__00h.bootstrap, expected, ...
                'The confidence intervals must resample the cleaned vectors used by the test.');
        end

        function testMultipleComparisonCorrectionIsAppliedWhenEnabled(testCase)
            rng(3);
            dataTable = table( ...
                {randn(1, 20) + 10; randn(1, 20) + 15}, ...
                {randn(1, 20) + 5; randn(1, 20) + 5.2}, ...
                'VariableNames', {'ORR', 'FLIRR'}, ...
                'RowNames', {'Ctrl-50%-00h', 'PBM-50%-00h'});
            config = getDefaultConfig();
            config.stats.bootstrapIterations = 100;
            config.stats.multipleComparisonCorrection = 'bonferroni';

            results = runStatisticalAnalysis(dataTable, {'ORR', 'FLIRR'}, config);

            testCase.verifyTrue(isfield(results.ORR.x50__00h, 'pValueAdjusted'));
            testCase.verifyTrue(isfield(results.FLIRR.x50__00h, 'pValueAdjusted'));
            testCase.verifyGreaterThanOrEqual(results.ORR.x50__00h.pValueAdjusted, ...
                results.ORR.x50__00h.pValue);
            testCase.verifyEqual(results.meta.multipleComparisonFamilySize, 2);
            testCase.verifyEqual(results.meta.multipleComparisonFamily, ...
                'all tested variable-by-condition comparisons in this run');
        end


        function testDefaultUsesCellLevelExperimentalUnit(testCase)
            config = getDefaultConfig();
            testCase.verifyEqual(config.stats.statisticalUnit, 'cell');
        end

        function testLegacyWithinImageOmiIncludedInInferenceByDefault(testCase)
            config = getDefaultConfig();
            names = {'ORR', 'OMI_Index', 'OMI_WithinImageNormalized', 'TauAvAmp_NADH'};

            selected = selectStatisticsVariableNames(names, 'lowres', config);

            testCase.verifyEqual(selected, names);
        end

        function testLegacyWithinImageOmiCanBeExcludedWithExplicitOptOut(testCase)
            config = getDefaultConfig();
            config.stats.includeLegacyWithinImageOmiInInference = false;
            names = {'ORR', 'OMI_Index', 'OMI_WithinImageNormalized'};

            selected = selectStatisticsVariableNames(names, 'lowres', config);

            testCase.verifyEqual(selected, {'ORR'});
        end

        function testQcDiagnosticsDoNotReplaceColocalizationExclusions(testCase)
            config = getDefaultConfig();
            config.qc.enabled = true;
            names = {'ORR', 'NADH_X2', 'ColocalizationValidPixelCount', ...
                'NADH_FAD_ThresholdedBinaryOverlapFraction'};

            selected = selectStatisticsVariableNames(names, 'highres', config);

            testCase.verifyEqual(selected, {'ORR'}, ...
                ['Enabling QC must append its diagnostic exclusions; it must ' ...
                 'not erase the always-on colocalization diagnostic policy.']);
        end

    end

end
