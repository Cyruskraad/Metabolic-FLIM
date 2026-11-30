classdef testWatershedSplitting < matlab.unittest.TestCase
    %TESTWATERSHEDSPLITTING Tests for the touching-cell watershed-splitting
    %step added to both resolution branches (2026-08-30 - user-authorized,
    %see ENGINEERING_LOG.md/VALIDATION_REPORT.md for the full provenance
    %and real-data tuning evidence).
    %
    %   Covers, on synthetic data only (no Cellpose/U-Net dependency
    %   required, so these tests run fast):
    %     - Low-res: FILTERANDPACKAGELOWRESSEGMENTATION.m's watershed step
    %       splits a synthetic merged two-touching-circles blob into 2
    %       when config.lowRes.enableWatershedSplit is true, and is a
    %       no-op (stays 1) when false - the pre-2026-08-30 behavior must
    %       remain exactly reachable.
    %     - Low-res: a single irregular (non-touching) blob must NOT be
    %       over-segmented by the watershed step - the dominant failure
    %       mode found and fixed during tuning (see
    %       FILTERANDPACKAGELOWRESSEGMENTATION.m's header).
    %     - High-res: SPLITTOUCHINGCELLSBYNUCLEUS.m splits a synthetic
    %       two-touching-cells-with-two-separate-nuclei blob into 2, each
    %       one anchored to its own nucleus, and leaves an already-single
    %       cell (or two already-separate cells) untouched.
    %     - VALIDATECONFIGURATION.m accepts/rejects the new config fields.

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)

        %% Low-res: filterAndPackageLowResSegmentation watershed step

        function testLowResWatershedSplitsTouchingCircles(testCase)
            rawMask = makeTouchingCirclesMask();
            [intensityImage, cleanedImage] = makeIntensityImages(rawMask);
            segConfig = makeLowResSegConfig(true);

            result = filterAndPackageLowResSegmentation(rawMask, intensityImage, ...
                cleanedImage, 'synthTouch', 1.0, segConfig);

            testCase.verifyEqual(result.numCells, 2, ...
                'Two touching circles with a clear neck must split into 2 cells.');
            testCase.verifyGreaterThan(sum(result.areas_px), 0.9 * nnz(rawMask), ...
                'Splitting must not erode more than ~10% of the original mask area.');
        end

        function testLowResWatershedDisabledIsNoOp(testCase)
            % Regression safety: enableWatershedSplit=false must reproduce
            % the pre-2026-08-30 behavior exactly (a single merged blob).
            rawMask = makeTouchingCirclesMask();
            [intensityImage, cleanedImage] = makeIntensityImages(rawMask);
            segConfig = makeLowResSegConfig(false);

            result = filterAndPackageLowResSegmentation(rawMask, intensityImage, ...
                cleanedImage, 'synthTouch', 1.0, segConfig);

            testCase.verifyEqual(result.numCells, 1, ...
                'enableWatershedSplit=false must leave the merged blob unsplit.');
        end

        function testLowResWatershedDoesNotOverSegmentSingleIrregularBlob(testCase)
            % The dominant failure mode found during tuning (see
            % FILTERANDPACKAGELOWRESSEGMENTATION.m header) - a single
            % irregular (but not touching another) cell must stay as 1.
            rawMask = makeIrregularSingleBlobMask();
            [intensityImage, cleanedImage] = makeIntensityImages(rawMask);
            segConfig = makeLowResSegConfig(true);

            result = filterAndPackageLowResSegmentation(rawMask, intensityImage, ...
                cleanedImage, 'synthIrregular', 1.0, segConfig);

            testCase.verifyEqual(result.numCells, 1, ...
                'A single irregular (non-touching) blob must not be over-segmented.');
        end

        function testLowResWatershedRespectsMinSplitAreaGuard(testCase)
            % A component smaller than watershedMinSplitArea_px must be
            % left completely untouched even if it contains a neck-like
            % shape, per the GUARD documented in
            % FILTERANDPACKAGELOWRESSEGMENTATION.m.
            rawMask = makeTouchingCirclesMask();
            [intensityImage, cleanedImage] = makeIntensityImages(rawMask);
            segConfig = makeLowResSegConfig(true);
            segConfig.watershedMinSplitArea_px = nnz(rawMask) + 1000;  % guard above actual size

            result = filterAndPackageLowResSegmentation(rawMask, intensityImage, ...
                cleanedImage, 'synthGuard', 1.0, segConfig);

            testCase.verifyEqual(result.numCells, 1, ...
                'A component below watershedMinSplitArea_px must not be split.');
        end

        function testLowResErosionSettingShrinksMask(testCase)
            % Regression for a literal operation/name mismatch: a positive
            % erosionDiskSize_px must remove boundary pixels, not add them.
            rawMask = false(80, 80);
            rawMask(21:60, 21:60) = true;
            [intensityImage, cleanedImage] = makeIntensityImages(rawMask);

            noErosionConfig = makeLowResSegConfig(false);
            noErosionConfig.erosionDiskSize_px = 0;
            noErosion = filterAndPackageLowResSegmentation(rawMask, ...
                intensityImage, cleanedImage, 'synthErosion0', 1.0, ...
                noErosionConfig);

            erosionConfig = noErosionConfig;
            erosionConfig.erosionDiskSize_px = 2;
            eroded = filterAndPackageLowResSegmentation(rawMask, ...
                intensityImage, cleanedImage, 'synthErosion2', 1.0, ...
                erosionConfig);

            testCase.verifyEqual(eroded.numCells, 1);
            testCase.verifyLessThan(sum(eroded.areas_px), ...
                sum(noErosion.areas_px), ...
                'Positive erosionDiskSize_px must shrink the segmented area.');
        end

        %% High-res: splitTouchingCellsByNucleus

        function testHighResSplitsTouchingCellsWithTwoNuclei(testCase)
            [cellMask, nucleiMask] = makeTouchingCellsWithTwoNuclei();

            result = splitTouchingCellsByNucleus(cellMask, nucleiMask);

            CC = bwconncomp(result);
            testCase.verifyEqual(CC.NumObjects, 2, ...
                'Two touching cells each with their own nucleus must split into 2.');
            testCase.verifyGreaterThan(sum(result(:)), 0.9 * nnz(cellMask), ...
                'Splitting must not erode more than ~10% of the original mask area.');
            for k = 1:CC.NumObjects
                thisComp = false(size(result));
                thisComp(CC.PixelIdxList{k}) = true;
                testCase.verifyEqual(bwconncomp(nucleiMask & thisComp).NumObjects, 1, ...
                    'Each split-off cell must contain exactly its own nucleus.');
            end
        end

        function testHighResSingleCellSingleNucleusUnaffected(testCase)
            sz = [150, 150];
            [X, Y] = meshgrid(1:sz(2), 1:sz(1));
            cellMask = (X-75).^2 + (Y-75).^2 <= 40^2;
            nucleiMask = (X-75).^2 + (Y-75).^2 <= 15^2;

            result = splitTouchingCellsByNucleus(cellMask, nucleiMask);

            testCase.verifyEqual(bwconncomp(result).NumObjects, 1, ...
                'A single cell with a single nucleus must not be split.');
            testCase.verifyEqual(nnz(result), nnz(cellMask), ...
                'A component with fewer than 2 nucleus markers must pass through unchanged.');
        end

        function testHighResAlreadySeparateCellsUnaffected(testCase)
            % Regression guard for the real cross-component interference
            % bug found during tuning (see SPLITTOUCHINGCELLSBYNUCLEUS.m
            % PER-COMPONENT PROCESSING note): two SEPARATE, non-touching
            % single-nucleus cells must both come back completely
            % unchanged - not spuriously merged into the background basin.
            sz = [150, 300];
            [X, Y] = meshgrid(1:sz(2), 1:sz(1));
            cell1 = (X-50).^2 + (Y-75).^2 <= 35^2;
            cell2 = (X-250).^2 + (Y-75).^2 <= 35^2;
            cellMask = cell1 | cell2;
            nucleus1 = (X-50).^2 + (Y-75).^2 <= 12^2;
            nucleus2 = (X-250).^2 + (Y-75).^2 <= 12^2;
            nucleiMask = nucleus1 | nucleus2;

            result = splitTouchingCellsByNucleus(cellMask, nucleiMask);

            testCase.verifyEqual(bwconncomp(result).NumObjects, 2, ...
                'Two already-separate single-nucleus cells must stay at 2, not merge or split further.');
            testCase.verifyEqual(nnz(result), nnz(cellMask), ...
                'Already-separate cells must be pixel-for-pixel unchanged.');
        end

        function testHighResEmptyMaskReturnsEmpty(testCase)
            sz = [50, 50];
            result = splitTouchingCellsByNucleus(false(sz), false(sz));
            testCase.verifyFalse(any(result(:)));
        end

        %% validateConfiguration - new fields

        function testLowResEnableWatershedSplitMustBeLogical(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.lowRes.enableWatershedSplit = 'yes';
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidLogicalScalar');
        end

        function testLowResWatershedHMinimaMustBeNonNegative(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.lowRes.watershedHMinima = -1;
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidNonNegativeScalar');
        end

        function testLowResWatershedMinSplitAreaMustBeNonNegative(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.lowRes.watershedMinSplitArea_px = -5;
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidNonNegativeScalar');
        end

        function testHighResEnableWatershedSplitMustBeLogical(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.highRes.enableWatershedSplit = 1;
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidLogicalScalar');
        end

        function testDefaultConfigPassesValidation(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            testCase.verifyWarningFree(@() validateConfiguration(config));
        end

    end

end

function rawMask = makeTouchingCirclesMask()
% Two circles overlapping just enough to be one connected blob with a
% clear neck - the canonical touching-cell test case used throughout
% tuning (see FILTERANDPACKAGELOWRESSEGMENTATION.m header).
sz = [150, 150];
[X, Y] = meshgrid(1:sz(2), 1:sz(1));
circle1 = (X-55).^2 + (Y-75).^2 <= 35^2;
circle2 = (X-95).^2 + (Y-75).^2 <= 35^2;
rawMask = circle1 | circle2;
end

function rawMask = makeIrregularSingleBlobMask()
% A single elongated, irregular (but not touching another) blob - the
% shape most likely to be spuriously over-segmented by a naive watershed.
sz = [150, 150];
[X, Y] = meshgrid(1:sz(2), 1:sz(1));
rawMask = false(sz);
rawMask((X-75).^2 / 50^2 + (Y-75).^2 / 20^2 <= 1) = true;
rawMask((X-40).^2 / 15^2 + (Y-60).^2 / 25^2 <= 1) = true;  % an irregular bulge
end

function [intensityImage, cleanedImage] = makeIntensityImages(mask)
rng(7);
sz = size(mask);
intensityImage = 200 * double(mask) + 20 * rand(sz);
cleanedImage = intensityImage;
end

function segConfig = makeLowResSegConfig(enableWatershedSplit)
config = getDefaultConfig();
segConfig = config.lowRes;
segConfig.enableWatershedSplit = enableWatershedSplit;
segConfig.watershedHMinima = 1;
segConfig.watershedMinSplitArea_px = 100;
segConfig.cellposeMinSize_um = 3;
segConfig.erosionDiskSize_px = 0;
segConfig.minCellArea_px = 12;
segConfig.maxCellArea_px = 100000;
segConfig.minCellIntensity_au = 0;
segConfig.maxCellIntensity_au = 100000;
end

function [cellMask, nucleiMask] = makeTouchingCellsWithTwoNuclei()
sz = [150, 150];
[X, Y] = meshgrid(1:sz(2), 1:sz(1));
touchCell1 = (X-55).^2 + (Y-75).^2 <= 35^2;
touchCell2 = (X-95).^2 + (Y-75).^2 <= 35^2;
cellMask = touchCell1 | touchCell2;
touchNuc1 = (X-50).^2 + (Y-75).^2 <= 12^2;
touchNuc2 = (X-100).^2 + (Y-75).^2 <= 12^2;
nucleiMask = touchNuc1 | touchNuc2;
end
