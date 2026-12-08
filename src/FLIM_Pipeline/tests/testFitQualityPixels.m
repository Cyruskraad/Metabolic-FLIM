classdef testFitQualityPixels < matlab.unittest.TestCase
    %TESTFITQUALITYPIXELS Version 1.0.1: robust per-cell chi-squared summary
    %and optional exclusion of failed pixel fits. Synthetic arrays with
    %hand-computable results, including negative controls.

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)
        function testMedianResistsIsolatedFailures(testCase)
            % 100 pixels at 1.05 and two failed pixels at 5e5: the 1.0.0 mean
            % exceeds the failure threshold, the median does not.
            mask = false(12); mask(2:11, 2:11) = true;
            xi2 = ones(12) * 1.05; xi2(3, 3) = 5e5; xi2(8, 9) = 5e5;
            [m, f] = summarizeCellChiSquare(mask, xi2, 3);
            testCase.verifyEqual(m, 1.05, 'AbsTol', 1e-12);
            testCase.verifyEqual(f, 2 / 100, 'AbsTol', 1e-12);
            testCase.verifyGreaterThan(mean(xi2(mask)), 3);
        end

        function testUniformlyPoorFitStillFails(testCase)
            % Negative control: a cell whose fits are all poor keeps a median
            % above the threshold, so it is still flagged.
            mask = true(5);
            [m, f] = summarizeCellChiSquare(mask, ones(5) * 4, 3);
            testCase.verifyEqual(m, 4);
            testCase.verifyEqual(f, 1);
        end

        function testLabelMatrixOrderAndMissing(testCase)
            labels = zeros(6); labels(1:2, 1:2) = 2; labels(4:6, 4:6) = 1;
            xi2 = ones(6); xi2(4:6, 4:6) = 2; xi2(1:2, 1:2) = NaN;
            [m, f] = summarizeCellChiSquare(labels, xi2, 3);
            testCase.verifyEqual(m, [2, NaN]);
            testCase.verifyEqual(f, [0, NaN]);
        end

        function testExclusionMasksFittedMapsOnly(testCase)
            nadh = struct('events', uint16(ones(4) * 200), 'tauAvAmp', ones(4), ...
                'iSum', uint16(ones(4) * 50), 'xi2', ones(4));
            fad = struct('events', uint16(ones(4) * 100), 'tauAvAmp', ones(4) * 0.6, ...
                'iSum', uint16(ones(4) * 30), 'xi2', ones(4));
            nadhXi2 = ones(4); nadhXi2(2, 3) = 1e6;
            fadXi2 = ones(4); fadXi2(4, 1) = 3;
            [n2, f2, info] = applyFitQualityPixelExclusion(nadh, fad, nadhXi2, fadXi2, 3);
            testCase.verifyTrue(isnan(n2.tauAvAmp(2, 3)) && isnan(n2.iSum(2, 3)));
            testCase.verifyEqual(nnz(isnan(n2.tauAvAmp)), 1);
            testCase.verifyTrue(isnan(f2.tauAvAmp(4, 1)));
            testCase.verifyFalse(isnan(f2.tauAvAmp(2, 3)));   % per-channel
            testCase.verifyEqual(n2.events, nadh.events);      % segmentation input
            testCase.verifyEqual(n2.xi2, nadh.xi2);
            testCase.verifyEqual([info.nadhExcludedPixels, info.fadExcludedPixels], [1, 1]);
        end

        function testNoFailuresLeavesMapsIdentical(testCase)
            nadh = struct('events', ones(3), 'tauAvAmp', ones(3) * 0.9);
            fad = struct('events', ones(3), 'tauAvAmp', ones(3) * 0.5);
            [n2, f2] = applyFitQualityPixelExclusion(nadh, fad, ones(3), ones(3), 3);
            testCase.verifyEqual(n2, nadh);
            testCase.verifyEqual(f2, fad);
        end

        function testDefaultOffAndValidation(testCase)
            config = getDefaultConfig();
            testCase.verifyFalse(config.qc.excludeFailedFitPixels);
            config.datasetRoot = tempdir;
            config.outputRoot = tempname;
            validateConfiguration(config);   % defaults are valid
            config.qc.excludeFailedFitPixels = true;
            config.qc.enabled = false;
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:ExclusionRequiresQc');
        end

        function testFractionsAreNotEndpoints(testCase)
            config = getDefaultConfig();
            names = {'TauAvAmp_NADH', 'NADH_X2_FracFail', 'FAD_X2_FracFail'};
            selected = selectStatisticsVariableNames(names, 'lowres', config);
            testCase.verifyEqual(selected, {'TauAvAmp_NADH'});
        end
    end
end
