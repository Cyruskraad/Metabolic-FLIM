classdef testEmptyLowResField < matlab.unittest.TestCase
    %TESTEMPTYLOWRESFIELD A Large_FOV field with no valid cell is an empty result.
    %   Found with a synthetic field at 10% of the usual photon count, where
    %   every object fell below lowRes.minCellIntensity_au: the grey overlay
    %   returned by LABELOVERLAY failed the RGB check and stopped the run.

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)
        function testZeroSurvivingObjectsGiveRgbOverlay(testCase)
            config = getDefaultConfig();
            raw = zeros(30, 30); raw(5:12, 5:12) = 1;          % one object
            intensity = 20 * ones(30, 30);                     % below minCellIntensity_au
            cleaned = rand(30, 30);
            result = filterAndPackageLowResSegmentation(raw, intensity, cleaned, ...
                'Empty_A', 3.3333, config.lowRes);
            testCase.verifyEqual(result.numCells, 0);
            testCase.verifySize(result.overlay, [30 30 3]);
            validated = validateSegmentationResult(result, 'lowres', [30 30]);
            testCase.verifyEqual(validated.numCells, 0);
        end
    end
end
