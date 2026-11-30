classdef testCoreCalculations < matlab.unittest.TestCase
    %TESTCORECALCULATIONS Unit tests for individual formula/statistics functions.
    %
    %   Each function under test has an independently, hand-computable
    %   expected result for the small synthetic inputs used here - this
    %   is what "independently verified" means for these tests (Phase 13
    %   requirement), as opposed to testRealDataset.m's end-to-end check.
    %
    %   This class is intentionally synthetic and fast so formula changes
    %   can be independently checked before real-data integration runs.

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)

        function testCalculateOMIIndexKnownValues(testCase)
            % Two cells; hand-computed expected OMI values.
            orr0 = [1, 3];           % mean = 2
            tauN = [2, 6];           % mean = 4
            tauF = [1, 3];           % mean = 2
            omi = calculateOMIIndex(orr0, tauN, tauF);
            % cell1: (1/2) + (2/4) - (1/2) = 0.5
            % cell2: (3/2) + (6/4) - (3/2) = 1.5
            testCase.verifyEqual(omi, [0.5, 1.5], 'AbsTol', 1e-9);
        end

        function testCalculateOMIIndexGuardsZeroMean(testCase)
            % All-zero input must not error or produce Inf (eps guard fix).
            omi = calculateOMIIndex([0 0], [0 0], [0 0]);
            testCase.verifyFalse(any(isinf(omi)));
        end

        function testSafeRatioReturnsNaNForUnsupportedDenominators(testCase)
            % A zero, non-finite, or negative denominator is not a small
            % biological denominator. It is unsupported, and must never be
            % converted into a huge finite value by adding eps.
            numerator = [0, 5, 5, NaN, 5, 5];
            denominator = [0, 0, 2, 2, Inf, -1];

            ratio = safeRatio(numerator, denominator);

            testCase.verifyTrue(isnan(ratio(1))); % 0 / 0
            testCase.verifyTrue(isnan(ratio(2))); % positive / 0
            testCase.verifyEqual(ratio(3), 2.5, 'AbsTol', 1e-12);
            testCase.verifyTrue(isnan(ratio(4))); % non-finite numerator
            testCase.verifyTrue(isnan(ratio(5))); % non-finite denominator
            testCase.verifyTrue(isnan(ratio(6))); % unsupported denominator
        end

        function testComputeLowResMetricsMarksUnsupportedRatiosMissing(testCase)
            % One-pixel cells make each expected value independently
            % hand-computable. This guards the complete low-res redox/
            % FLIRR call path rather than only testing safeRatio in
            % isolation.
            sz = [2, 2];
            labeledMask = [1, 2; 3, 4];
            fields = {'events', 'iSum', 'aRel0', 'aRel1', 'tau1', 'tau2', ...
                'tauAvInt', 'tauAvAmp', 'xi2'};
            nadh = struct();
            fad = struct();
            for i = 1:numel(fields)
                nadh.(fields{i}) = ones(sz);
                fad.(fields{i}) = ones(sz);
            end
            nadh.iSum = [0, 3; 0, 3];
            fad.iSum = [0, 0; 4, 3];
            nadh.aRel0 = [0, 3; 0, 3];
            nadh.aRel1 = [0, 0; 4, 3];
            fad.aRel0 = [1, 0; 4, 3];
            fad.aRel1 = [1, 0; 4, 3];
            segResult = struct('labeledMask', labeledMask, 'numCells', 4, ...
                'areas_px', ones(1, 4), 'eccentricity', zeros(1, 4), ...
                'circularity', ones(1, 4), ...
                'cellIDs', {{'c1', 'c2', 'c3', 'c4'}});

            metrics = computeLowResMetrics(nadh, fad, segResult, getDefaultConfig());

            testCase.verifyFalse(isfield(metrics, 'ORR_0'));
            testCase.verifyTrue(all(isnan(metrics.ORR(1:2))));
            testCase.verifyEqual(metrics.ORR(3:4), [0, 1], 'AbsTol', 1e-12);
            testCase.verifyTrue(all(isnan(metrics.NADH_MetInd(1:2))));
            testCase.verifyEqual(metrics.NADH_MetInd(3:4), [0, 1], 'AbsTol', 1e-12);
            testCase.verifyEqual(metrics.FLIRR1(1), 0, 'AbsTol', 1e-12);
            testCase.verifyTrue(isnan(metrics.FLIRR1(2)));
            testCase.verifyEqual(metrics.FLIRR1(3:4), [1, 1], 'AbsTol', 1e-12);
        end

        function testComputeMetabolicFormulaImagesMarksUnsupportedRatiosMissing(testCase)
            % The high-res branch computes its formula images once per
            % field. Verify exactly the same 0/0, positive/0, valid-zero,
            % and valid-positive behavior as the low-res path.
            nadh = struct('iSum', [0, 3; 0, 3], ...
                'aRel0', [0, 3; 0, 3], 'aRel1', [0, 0; 4, 3]);
            fad = struct('iSum', [0, 0; 4, 3], ...
                'aRel0', [1, 0; 4, 3]);

            formulas = computeMetabolicFormulaImages(nadh, fad);

            testCase.verifyTrue(isnan(formulas.ORR(1, 1)));
            testCase.verifyTrue(isnan(formulas.ORR(1, 2)));
            testCase.verifyEqual(formulas.ORR(2, :), [0, 1], 'AbsTol', 1e-12);
            testCase.verifyTrue(isnan(formulas.NADH_MetInd(1, 1)));
            testCase.verifyTrue(isnan(formulas.NADH_MetInd(1, 2)));
            testCase.verifyEqual(formulas.NADH_MetInd(2, :), [0, 1], 'AbsTol', 1e-12);
            testCase.verifyEqual(formulas.FLIRR(1, 1), 0, 'AbsTol', 1e-12);
            testCase.verifyTrue(isnan(formulas.FLIRR(1, 2)));
            testCase.verifyEqual(formulas.FLIRR(2, :), [1, 1], 'AbsTol', 1e-12);
        end

        function testHistoricalComparisonMapsOrr0ToCurrentOrr(testCase)
            original = table({{'c1', 'c2'}}, {[2, 3]}, {[.66, .75]}, ...
                'VariableNames', {'CellIDs', 'ORR_0', 'ORR'}, 'RowNames', {'field'});
            candidate = table({{'c1', 'c2'}}, {[2, 3]}, ...
                'VariableNames', {'CellIDs', 'ORR'}, 'RowNames', {'field'});
            report = compareLowResHistoricalResults(original, candidate);
            comparisons = report.metricComparisons;
            selected = comparisons.OriginalVariable == "ORR_0" & comparisons.RefVariable == "ORR";
            testCase.verifyEqual(sum(selected), 1);
            testCase.verifyEqual(comparisons.NPairs(selected), 2);
            testCase.verifyEqual(comparisons.MeanAbsoluteError(selected), 0, 'AbsTol', 1e-12);
            testCase.verifyFalse(any(comparisons.OriginalVariable == "ORR" & comparisons.RefVariable == "ORR"));
        end

        function testRatioFormulasDoNotSaturateIntegerTiffValues(testCase)
            % Large integer inputs must produce the same unbounded ratio
            % without integer arithmetic or the previous bounded formula.
            nadh = struct('iSum', uint16(50000), 'aRel0', uint16(1), 'aRel1', uint16(1));
            fad = struct('iSum', uint16(50000), 'aRel0', uint16(1), 'aRel1', uint16(1));
            formulas = computeMetabolicFormulaImages(nadh, fad);
            testCase.verifyEqual(formulas.ORR, 1, 'AbsTol', 1e-12);

            fields = {'events', 'iSum', 'aRel0', 'aRel1', 'tau1', 'tau2', ...
                'tauAvInt', 'tauAvAmp', 'xi2'};
            for i = 1:numel(fields)
                if ~isfield(nadh, fields{i})
                    nadh.(fields{i}) = uint16(1);
                end
                if ~isfield(fad, fields{i})
                    fad.(fields{i}) = uint16(1);
                end
            end
            segResult = struct('labeledMask', 1, 'numCells', 1, 'areas_px', 1, ...
                'eccentricity', 0, 'circularity', 1, 'cellIDs', {{'c1'}});
            metrics = computeLowResMetrics(nadh, fad, segResult, getDefaultConfig());
            testCase.verifyEqual(metrics.ORR, 1, 'AbsTol', 1e-12);
        end

        function testAnalyzeZonalMetabolismReportsSupportAndValidRatio(testCase)
            % A 5x5 cell with a one-pixel central nucleus and 1-pixel
            % zones has disjoint perinuclear and peripheral supports. The
            % intensity is set to 4 and 2 in those zones, respectively,
            % so the expected perinuclear:peripheral ratio is exactly 2.
            sz = [9, 9];
            cellMask = false(sz);
            cellMask(3:7, 3:7) = true;
            nucleiMask = false(sz);
            nucleiMask(5, 5) = true;
            config = getDefaultConfig();
            config.highRes.perinuclearZoneWidth_um = 1;
            config.highRes.peripheralZoneWidth_um = 1;
            cytoplasmMask = cellMask & ~nucleiMask;
            perinuclearMask = (bwdist(nucleiMask) <= 1) & cytoplasmMask;
            peripheralMask = (bwdist(~cellMask) <= 1) & cytoplasmMask;

            nadhIntensity = ones(sz);
            nadhIntensity(perinuclearMask) = 4;
            nadhIntensity(peripheralMask) = 2;
            fadIntensity = nadhIntensity;
            nadhLifetime = nadhIntensity;
            fadLifetime = nadhIntensity;
            metabolicIndex = ones(sz);
            flirr = ones(sz);

            stats = analyzeZonalMetabolism(nadhIntensity, nadhLifetime, fadIntensity, ...
                metabolicIndex, flirr, fadLifetime, cellMask, nucleiMask, 1, config);

            testCase.verifyGreaterThan(stats.perinuclearPixelCount, 0);
            testCase.verifyGreaterThan(stats.peripheralPixelCount, 0);
            testCase.verifyEqual(stats.overlapPixelCount, 0);
            testCase.verifyTrue(stats.hasPerinuclearSupport);
            testCase.verifyTrue(stats.hasPeripheralSupport);
            testCase.verifyTrue(stats.hasNonOverlappingPairedSupport);
            testCase.verifyEqual(stats.NADHRatio, 2, 'AbsTol', 1e-12);
            testCase.verifyFalse(isfield(stats, 'perinuclearORR'));
            testCase.verifyFalse(isfield(stats, 'redoxRatioZonalIndex'));
        end

        function testAnalyzeZonalMetabolismMarksEmptyZonesMissing(testCase)
            % No nucleus means no perinuclear support. The output must
            % distinguish this from a measured zero and must not emit an
            % eps-inflated finite ratio.
            sz = [9, 9];
            cellMask = false(sz);
            cellMask(3:7, 3:7) = true;
            nucleiMask = false(sz);
            config = getDefaultConfig();
            config.highRes.perinuclearZoneWidth_um = 1;
            config.highRes.peripheralZoneWidth_um = 1;
            image = 2 * ones(sz);

            stats = analyzeZonalMetabolism(image, image, image, image, ...
                image, image, cellMask, nucleiMask, 1, config);

            testCase.verifyEqual(stats.perinuclearPixelCount, 0);
            testCase.verifyFalse(stats.hasPerinuclearSupport);
            testCase.verifyTrue(isnan(stats.perinuclearNADH));
            testCase.verifyTrue(isnan(stats.NADHRatio));
            testCase.verifyFalse(stats.hasNonOverlappingPairedSupport);
        end

        function testRemoveOutliersIQRDetectsObviousOutlier(testCase)
            data = [10, 11, 9, 10, 12, 9, 100];  % 100 is an obvious outlier
            [cleaned, nRemoved, idx] = removeOutliersIQR(data, 1.5);

            testCase.verifyEqual(nRemoved, 1);
            testCase.verifyEqual(idx, 7);
            testCase.verifyTrue(isnan(cleaned(7)));
            testCase.verifyEqual(cleaned(1:6), data(1:6));
        end

        function testRemoveOutliersIQRGuardsSmallSample(testCase)
            data = [1, 2, NaN];  % < 4 valid points -> guard, no removal
            [cleaned, nRemoved, idx] = removeOutliersIQR(data, 1.5);
            testCase.verifyEqual(nRemoved, 0);
            testCase.verifyEmpty(idx);
            testCase.verifyEqual(cleaned, data);
        end

        function testShapiroWilkOnClearlyNormalData(testCase)
            rng(1);
            x = randn(50, 1) * 2 + 10;
            [h, p, W] = shapiroWilkTest(x, 0.05);
            testCase.verifyFalse(h, 'Should not reject normality for genuinely normal data.');
            testCase.verifyGreaterThan(p, 0.05);
            testCase.verifyGreaterThan(W, 0);
            testCase.verifyLessThanOrEqual(W, 1);
        end

        function testShapiroWilkRejectsTooFewSamples(testCase)
            testCase.verifyError(@() shapiroWilkTest([1 2], 0.05), ...
                'shapiroWilkTest:TooFewSamples');
        end

        function testShapiroWilkMatchesScipyOnNormalSample(testCase)
            % Regression test for a confirmed bug (2026-08-30): the
            % previous implementation could produce W>1 (crashing
            % downstream via a complex log(1-W)) and disagreed materially
            % with scipy.stats.shapiro. This hardcodes one of the 80 real
            % scipy.stats.shapiro (SciPy 1.13.1) cross-check vectors used
            % to validate the rewrite - see VALIDATION_REPORT.md for the
            % full 80-case agreement evidence (max |W diff| = 0, max
            % |p diff| = 4e-8).
            x = [14.845414162557, 9.52456941931644, 9.241379964025223, ...
                 5.385537896493007, 10.846258098580643, 8.129163597164329, ...
                 13.3654667897166, 12.523663093044057, 7.672311698361538, ...
                 11.232149320511562];
            [~, p, W] = shapiroWilkTest(x, 0.05);
            testCase.verifyEqual(W, 0.9900636468359413, 'AbsTol', 1e-8);
            testCase.verifyEqual(p, 0.9968909471399354, 'AbsTol', 1e-6);
        end

        function testShapiroWilkMatchesScipyOnSkewedSample(testCase)
            % Same real scipy.stats.shapiro cross-check, on a clearly
            % non-normal (skewed) vector - confirms the test correctly
            % rejects, matching scipy's own W/p, not just "doesn't crash."
            x = [0.8758861751125947, 0.39316562029852165, 1.3130483057788322, ...
                 1.7342753331314251, 0.5365100039375001, 0.2614648098570488, ...
                 0.8753947195913749, 4.690596751672326, 8.421889004169532, ...
                 5.826057743332742];
            [h, p, W] = shapiroWilkTest(x, 0.05);
            testCase.verifyTrue(h, 'Should reject normality for a clearly skewed sample.');
            testCase.verifyEqual(W, 0.7829542773339451, 'AbsTol', 1e-8);
            testCase.verifyEqual(p, 0.008993685984472364, 'AbsTol', 1e-6);
        end

        function testShapiroWilkNeverProducesOutOfRangeValues(testCase)
            % Regression test for the confirmed W>1 / complex-log crash:
            % sweep many real-normal samples (the exact failure mode found
            % via direct execution) and assert W stays in (0,1] and p in
            % [0,1] for every one, never NaN/complex.
            rng(7);
            for n = [4, 5, 6, 10, 25, 60, 150]
                for trial = 1:5
                    x = randn(n, 1) * 3 + 10;
                    [~, p, W] = shapiroWilkTest(x, 0.05);
                    testCase.verifyTrue(isreal(W) && isreal(p));
                    testCase.verifyGreaterThan(W, 0);
                    testCase.verifyLessThanOrEqual(W, 1);
                    testCase.verifyGreaterThanOrEqual(p, 0);
                    testCase.verifyLessThanOrEqual(p, 1);
                end
            end
        end

        function testMandersM1M2AreIntensityWeightedNotBinary(testCase)
            % Regression test for a confirmed bug (2026-08-30, external
            % review): M1/M2 previously used the SAME binary-pixel-count
            % formula as tM1/tM2 (so M1==tM1, M2==tM2 always). Also
            % exercises the co-discovered GRAYTHRESH-normalization bug
            % (degenerate masks on non-[0,1]-scaled real intensity data).
            rng(11);
            sz = [40, 40];
            cellMask = true(sz);
            nucleiMask = false(sz);
            nucleiMask(1:5, 1:5) = true;
            cytoMask = cellMask & ~nucleiMask;

            nadhIntensity = 50 + 40*rand(sz);   % realistic non-[0,1] scale
            fadIntensity = 30 + 60*rand(sz);
            mitoMask = false(sz);
            mitoMask(10:20, 10:20) = true;

            colocStats = analyzeColocalization(nadhIntensity, fadIntensity, mitoMask, cellMask, nucleiMask);

            % Independently recompute M1/M2 via the intended (fixed)
            % formula, entirely outside the function under test.
            nadhValues = nadhIntensity(cytoMask);
            fadValues = fadIntensity(cytoMask);
            nadhThresh = graythresh(nadhValues / max(nadhValues)) * max(nadhValues);
            fadThresh = graythresh(fadValues / max(fadValues)) * max(fadValues);
            nadhMask = (nadhIntensity > nadhThresh) & cytoMask;
            fadMask = (fadIntensity > fadThresh) & cytoMask;
            expectedM1 = sum(nadhIntensity(fadMask)) / sum(nadhIntensity(cytoMask));
            expectedM2 = sum(fadIntensity(nadhMask)) / sum(fadIntensity(cytoMask));

            testCase.verifyEqual(colocStats.NADH_overlapping_FAD_MandersM1, expectedM1, 'AbsTol', 1e-10);
            testCase.verifyEqual(colocStats.FAD_overlapping_NADH_MandersM2, expectedM2, 'AbsTol', 1e-10);

            % M1/tM1 (and M2/tM2) must be genuinely distinct computations,
            % not accidentally identical (the confirmed bug).
            testCase.verifyNotEqual(colocStats.NADH_overlapping_FAD_MandersM1, ...
                colocStats.NADH_overlapping_FAD_tMandersM1);
            testCase.verifyNotEqual(colocStats.FAD_overlapping_NADH_MandersM2, ...
                colocStats.FAD_overlapping_NADH_tMandersM2);

            % Both must remain valid coefficients in [0,1].
            testCase.verifyGreaterThanOrEqual(colocStats.NADH_overlapping_FAD_MandersM1, 0);
            testCase.verifyLessThanOrEqual(colocStats.NADH_overlapping_FAD_MandersM1, 1);
            testCase.verifyGreaterThanOrEqual(colocStats.FAD_overlapping_NADH_MandersM2, 0);
            testCase.verifyLessThanOrEqual(colocStats.FAD_overlapping_NADH_MandersM2, 1);
        end

        function testColocalizationThresholdNotDegenerateOnRealScaleIntensity(testCase)
            % Regression test for the GRAYTHRESH-normalization bug: on
            % realistic (non-[0,1]) intensity magnitudes, the threshold
            % must not degenerate to ~0 (which would make ~100% of pixels
            % spuriously "positive," an uninformative mask).
            sz = [30, 30];
            [X, Y] = meshgrid(1:sz(2), 1:sz(1));
            nadhIntensity = 100 + 50 * (X > 15);   % clear bimodal split, real scale
            fadIntensity = 100 + 50 * (Y > 15);
            cellMask = true(sz);
            nucleiMask = false(sz);
            mitoMask = false(sz);

            colocStats = analyzeColocalization(nadhIntensity, fadIntensity, mitoMask, cellMask, nucleiMask);
            testCase.verifyGreaterThan(colocStats.NADH_overlapping_FAD_tMandersM1, 0);
            testCase.verifyLessThan(colocStats.NADH_overlapping_FAD_tMandersM1, 1, ...
                'A degenerate (all-pixels-pass) threshold would make this exactly 1.');
        end

        function testColocalizationExcludesBackgroundAndReportsSupport(testCase)
            % Ten jointly positive pixels have an exact negative Pearson
            % relationship. Shared zero background must not dilute it.
            nadhIntensity = reshape([1:10, zeros(1, 90)], 10, 10);
            fadIntensity = reshape([10:-1:1, zeros(1, 90)], 10, 10);
            cellMask = true(10, 10);
            nucleiMask = false(10, 10);
            mitoMask = false(10, 10);

            stats = analyzeColocalization(nadhIntensity, fadIntensity, ...
                mitoMask, cellMask, nucleiMask);

            testCase.verifyEqual(stats.ColocalizationValidPixelCount, 10);
            testCase.verifyEqual(stats.NADH_FAD_PearsonCorrelation, -1, 'AbsTol', 1e-12);
            testCase.verifyFalse(stats.ColocalizationRegistrationVerified);
        end

        function testColocalizationRequiresTenFinitePositivePairs(testCase)
            nadhIntensity = reshape([1:9, zeros(1, 91)], 10, 10);
            fadIntensity = reshape([9:-1:1, zeros(1, 91)], 10, 10);
            nadhIntensity(10, 10) = NaN;
            fadIntensity(10, 10) = Inf;

            stats = analyzeColocalization(nadhIntensity, fadIntensity, ...
                false(10), true(10), false(10));

            testCase.verifyEqual(stats.ColocalizationValidPixelCount, 9);
            testCase.verifyTrue(isnan(stats.NADH_FAD_PearsonCorrelation));
        end

        function testThresholdedMandersRemainsIntensityWeighted(testCase)
            rng(31);
            nadhIntensity = 1 + 20 * rand(20);
            fadIntensity = 1 + 20 * rand(20);
            stats = analyzeColocalization(nadhIntensity, fadIntensity, ...
                false(20), true(20), false(20));

            valid = nadhIntensity > 0 & fadIntensity > 0;
            nadhThreshold = graythresh(nadhIntensity(valid) / max(nadhIntensity(valid))) * max(nadhIntensity(valid));
            fadThreshold = graythresh(fadIntensity(valid) / max(fadIntensity(valid))) * max(fadIntensity(valid));
            nadhPositive = valid & nadhIntensity > nadhThreshold;
            fadPositive = valid & fadIntensity > fadThreshold;
            overlap = nadhPositive & fadPositive;
            expectedTM1 = sum(nadhIntensity(overlap)) / sum(nadhIntensity(nadhPositive));
            expectedTM2 = sum(fadIntensity(overlap)) / sum(fadIntensity(fadPositive));

            testCase.verifyEqual(stats.NADH_overlapping_FAD_tMandersM1, expectedTM1, 'AbsTol', 1e-12);
            testCase.verifyEqual(stats.FAD_overlapping_NADH_tMandersM2, expectedTM2, 'AbsTol', 1e-12);
            testCase.verifyTrue(isfield(stats, 'NADH_FAD_ThresholdedBinaryOverlapFraction'));
        end

        function testApplyMultipleComparisonCorrectionNonePassesThrough(testCase)
            p = [0.01, 0.02, 0.03];
            adjusted = applyMultipleComparisonCorrection(p, 'none');
            testCase.verifyEqual(adjusted, p);
        end

        function testApplyMultipleComparisonCorrectionBonferroni(testCase)
            p = [0.01, 0.02, 0.5];
            adjusted = applyMultipleComparisonCorrection(p, 'bonferroni');
            testCase.verifyEqual(adjusted, min(p * 3, 1), 'AbsTol', 1e-9);
        end

        function testApplyMultipleComparisonCorrectionBHIsMonotonicAndBounded(testCase)
            p = [0.001, 0.2, 0.03, 0.9, 0.04];
            adjusted = applyMultipleComparisonCorrection(p, 'benjamini-hochberg');
            testCase.verifyTrue(all(adjusted >= 0 & adjusted <= 1));
            [sortedP, order] = sort(p); %#ok<ASGLU>
            testCase.verifyTrue(all(diff(adjusted(order)) >= -1e-9), ...
                'BH-adjusted p-values must be monotonically non-decreasing in p-value rank order.');
        end

        function testComputeLowResMetricsOnSyntheticSample(testCase)
            % Bypasses real Cellpose segmentation - constructs a small
            % synthetic labeled mask directly, exercising
            % computeLowResMetrics.m in isolation with hand-verifiable
            % inputs, per the "independently verified expected outputs"
            % requirement for unit tests.
            sz = [10, 10];
            labeledMask = zeros(sz);
            labeledMask(1:5, 1:5) = 1;   % cell 1
            labeledMask(6:10, 6:10) = 2; % cell 2

            nadh = struct();
            fad = struct();
            fields = {'events', 'iSum', 'aRel0', 'aRel1', 'tau1', 'tau2', 'tauAvInt', 'tauAvAmp', 'xi2'};
            for i = 1:numel(fields)
                nadh.(fields{i}) = ones(sz) * i;
                fad.(fields{i})  = ones(sz) * (i + 0.5);
            end

            segResult = struct();
            segResult.labeledMask = labeledMask;
            segResult.numCells = 2;
            segResult.areas_px = [25, 25];
            segResult.eccentricity = [0.1, 0.2];
            segResult.circularity = [0.9, 0.8];
            segResult.cellIDs = {'test_cell1', 'test_cell2'};

            config = getDefaultConfig();
            metricsRow = computeLowResMetrics(nadh, fad, segResult, config);

            % nadh.iSum = 2 everywhere, fad.iSum = 2.5 everywhere (constant
            % images), so every per-cell mean must equal the constant value.
            testCase.verifyEqual(metricsRow.ORR, [2/2.5, 2/2.5], 'AbsTol', 1e-6);
            testCase.verifyEqual(numel(metricsRow.ORR), 2);
            testCase.verifyEqual(metricsRow.CellNumber, 2);
            testCase.verifyEqual(metricsRow.CellIDs, {'test_cell1', 'test_cell2'});
        end

        function testComputeLowResMetricsHandlesZeroCells(testCase)
            sz = [5, 5];
            nadh = struct(); fad = struct();
            fields = {'events', 'iSum', 'aRel0', 'aRel1', 'tau1', 'tau2', 'tauAvInt', 'tauAvAmp', 'xi2'};
            for i = 1:numel(fields)
                nadh.(fields{i}) = zeros(sz);
                fad.(fields{i}) = zeros(sz);
            end
            segResult = struct('labeledMask', zeros(sz), 'numCells', 0, ...
                'areas_px', [], 'eccentricity', [], 'circularity', [], 'cellIDs', {{}});
            config = getDefaultConfig();

            metricsRow = computeLowResMetrics(nadh, fad, segResult, config);
            testCase.verifyEmpty(metricsRow.ORR);
            testCase.verifyEqual(metricsRow.CellNumber, 0);
        end

        function testLowResMetricsExportsExplicitWithinImageOmiAlias(testCase)
            sz = [1, 2];
            labeledMask = [1, 2];
            fields = {'events', 'iSum', 'aRel0', 'aRel1', 'tau1', 'tau2', ...
                'tauAvInt', 'tauAvAmp', 'xi2'};
            nadh = struct();
            fad = struct();
            for i = 1:numel(fields)
                nadh.(fields{i}) = ones(sz);
                fad.(fields{i}) = ones(sz);
            end
            nadh.iSum = [1, 3]; fad.iSum = [1, 1];
            nadh.tauAvAmp = [2, 6]; fad.tauAvAmp = [1, 3];
            segResult = struct('labeledMask', labeledMask, 'numCells', 2, ...
                'areas_px', [1, 1], 'eccentricity', [0, 0], ...
                'circularity', [1, 1], 'cellIDs', {{'c1', 'c2'}});

            metrics = computeLowResMetrics(nadh, fad, segResult, getDefaultConfig());

            testCase.verifyEqual(metrics.OMI_WithinImageNormalized, metrics.OMI_Index);
            testCase.verifyEqual(metrics.NADH_Intensity_au, [1, 3]);
            testCase.verifyEqual(metrics.FAD_Intensity_au, [1, 1]);
            testCase.verifyEqual(metrics.CentroidX_px, [1, 2]);
            testCase.verifyEqual(metrics.CentroidY_px, [1, 1]);
            testCase.verifyEqual(metrics.LegacyCellIDs, {'c1', 'c2'});
        end

    end

end
