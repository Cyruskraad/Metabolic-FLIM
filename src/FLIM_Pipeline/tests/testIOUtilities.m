classdef testIOUtilities < matlab.unittest.TestCase
    %TESTIOUTILITIES Tests for validateConfiguration.m error paths and the
    %saveResults.m / exportTables.m / exportStatisticalResults.m
    %round-trip-to-disk behavior.
    %
    %   Each test file/folder is written under a unique tempname() folder
    %   and removed in the test's own teardown, so tests do not leave
    %   artifacts behind or interfere with each other.

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)

        %% validateConfiguration.m

        function testDefaultConfigWithValidDatasetRootPasses(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            testCase.verifyWarningFree(@() validateConfiguration(config));
        end

        function testMissingDatasetRootThrows(testCase)
            config = getDefaultConfig();
            config.datasetRoot = '';
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:MissingField');
        end

        function testNonexistentDatasetRootThrows(testCase)
            config = getDefaultConfig();
            config.datasetRoot = fullfile(tempdir, 'this_folder_should_not_exist_12345');
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:DatasetRootNotFound');
        end

        function testEmptySegmentationDependencyDirPasses(testCase)
            % Default ('') means "use run_flim_analysis.m's sibling-folder
            % fallback" - must not be rejected by validation itself.
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            testCase.verifyWarningFree(@() validateConfiguration(config));
        end

        function testNonexistentSegmentationDependencyDirThrows(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.segmentationDependencyDir = fullfile(tempdir, 'no_such_seg_dir_12345');
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:SegmentationDependencyDirNotFound');
        end

        function testInvalidResolutionModeThrows(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.resolutionMode = 'not-a-real-mode';
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidResolutionMode');
        end

        function testInvalidCellAreaRangeThrows(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.lowRes.minCellArea_px = 500;
            config.lowRes.maxCellArea_px = 100;  % max <= min: invalid
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidCellAreaRange');
        end

        function testInvalidClaheTileGridSizeThrows(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.lowRes.claheTileGridSize = [8, 8, 8];  % must be 2-element
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidClaheTileGridSize');
        end

        function testNegativeScaleBarLengthThrows(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.lowRes.scaleBarLength_um = -5;
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidPositiveScalar');
        end

        function testNonfiniteSpatialScaleConfigurationThrows(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.pixelSizeOverride_um = Inf;
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidPositiveScalar');

            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.resolutionModeThresholdUm = NaN;
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidPositiveScalar');
        end

        function testNaNPositiveScalarThrows(testCase)
            % Regression test for a confirmed bug (2026-08-30, external
            % review): every comparison against NaN is false in MATLAB,
            % so the original "val <= 0" guard never triggered for NaN -
            % it silently passed validation.
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.lowRes.cellposeDiameter_um = NaN;
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidPositiveScalar');
        end

        function testNaNNonNegativeScalarThrows(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.lowRes.erosionDiskSize_px = NaN;
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidNonNegativeScalar');
        end

        function testInfiniteOrdinaryPositiveScalarThrows(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.lowRes.cellposeDiameter_um = Inf;
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidPositiveScalar');
        end

        function testInfiniteOrdinaryNonNegativeScalarThrows(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.lowRes.erosionDiskSize_px = Inf;
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidNonNegativeScalar');
        end

        function testNaNAlphaThrows(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.stats.alpha = NaN;
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidAlpha');
        end

        function testInfiniteIntegerCountsAndSeedsThrow(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.stats.bootstrapIterations = Inf;
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidFiniteInteger');

            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.stats.randomSeed = Inf;
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidRandomSeed');

            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.classification.numTrees = Inf;
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidFiniteInteger');
        end

        function testNonfiniteClusteringParametersThrow(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.clustering.kRange = [2 Inf];
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidKRange');

            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.clustering.moduleEdgeThreshold = NaN;
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidModuleEdgeThreshold');

            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.phasor.referenceMonoLifetimes_ns = [0.4 Inf];
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidReferenceMonoLifetimes');
        end

        function testInfSentinelStillPermittedForMaxNucleusArea(testCase)
            % config.highRes.maxNucleusArea_px legitimately defaults to
            % Inf ("no upper bound") - confirms the NaN fix above did not
            % regress this real, intentional sentinel value (found via
            % real testing when an earlier, over-broad ISFINITE-based fix
            % attempt broke it).
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            testCase.verifyEqual(config.highRes.maxNucleusArea_px, Inf);
            testCase.verifyWarningFree(@() validateConfiguration(config));
        end

        function testInvalidAlphaThrows(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.stats.alpha = 1.5;  % must be in (0,1)
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidAlpha');
        end

        function testInvalidMultipleComparisonCorrectionThrows(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.stats.multipleComparisonCorrection = 'not-a-real-method';
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidCorrection');
        end

        function testNonLogicalOutputFlagThrows(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.output.verbose = 1;  % must be logical, not numeric
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidLogicalScalar');
        end

        function testEmptyGroupingKeywordThrows(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.grouping.controlKeyword = {};
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidCellstrOrChar');
        end

        %% saveResults.m

        function testSaveResultsStructSavesEachFieldAsVariable(testCase)
            outDir = testCase.createTempOutputDir();
            s = struct('alpha', 1.5, 'label', 'hello');

            saveResults(outDir, 'test_struct.mat', s);

            loaded = load(fullfile(outDir, 'test_struct.mat'));
            testCase.verifyEqual(loaded.alpha, 1.5);
            testCase.verifyEqual(loaded.label, 'hello');
        end

        function testSaveResultsNonStructUsesVariableNameOption(testCase)
            outDir = testCase.createTempOutputDir();

            saveResults(outDir, 'test_var.mat', [1 2 3], 'VariableName', 'myVar');

            loaded = load(fullfile(outDir, 'test_var.mat'));
            testCase.verifyTrue(isfield(loaded, 'myVar'));
            testCase.verifyEqual(loaded.myVar, [1 2 3]);
        end

        function testSaveResultsCreatesOutputDirIfMissing(testCase)
            parentDir = testCase.createTempOutputDir();
            nestedDir = fullfile(parentDir, 'nested', 'subfolder');
            testCase.verifyFalse(isfolder(nestedDir));

            saveResults(nestedDir, 'test.mat', struct('x', 1));

            testCase.verifyTrue(isfolder(nestedDir));
            testCase.verifyTrue(isfile(fullfile(nestedDir, 'test.mat')));
        end

        %% exportTables.m

        function testExportTablesWritesOneSheetPerField(testCase)
            outDir = testCase.createTempOutputDir();
            t1 = table([1; 2], {'a'; 'b'}, 'VariableNames', {'Num', 'Label'});
            t2 = table([10; 20; 30], 'VariableNames', {'Value'});

            exportTables(outDir, 'test_export.xlsx', struct('Sheet1', t1, 'Sheet2', t2));

            filePath = fullfile(outDir, 'test_export.xlsx');
            testCase.verifyTrue(isfile(filePath));

            readBack1 = readtable(filePath, 'Sheet', 'Sheet1');
            readBack2 = readtable(filePath, 'Sheet', 'Sheet2');
            testCase.verifyEqual(readBack1.Num, [1; 2]);
            testCase.verifyEqual(readBack2.Value, [10; 20; 30]);
        end

        function testExportTablesRejectsNonTableField(testCase)
            outDir = testCase.createTempOutputDir();
            badStruct = struct('NotATable', [1 2 3]);
            testCase.verifyError(@() exportTables(outDir, 'bad.xlsx', badStruct), ...
                'exportTables:InvalidField');
        end

        %% exportStatisticalResults.m - round trip on real runGroupComparison output

        function testExportStatisticalResultsRoundTrip(testCase)
            config = getDefaultConfig();
            statsPerformed = runGroupComparison([1 2 3 4 5], [10 11 12 13 14], config, 'ORR');
            statsSkipped = runGroupComparison([], [1 2 3], config, 'FLIRR');

            statsResults = struct();
            statsResults.ORR.x50_00h = statsPerformed;
            statsResults.FLIRR.x50_00h = statsSkipped;
            statsResults.meta = struct('note', 'test metadata - must be excluded from export rows');

            outDir = testCase.createTempOutputDir();
            exportStatisticalResults(outDir, statsResults);

            filePath = fullfile(outDir, 'Statistical_Results.xlsx');
            testCase.verifyTrue(isfile(filePath));

            summary = readtable(filePath, 'Sheet', 'Summary');
            testCase.verifyEqual(height(summary), 2, ...
                'One row per (variable, condition-pair); meta must not produce a row.');

            orrRow = summary(strcmp(summary.Variable, 'ORR'), :);
            testCase.verifyEqual(orrRow.TestsPerformed, true);
            testCase.verifyEqual(orrRow.ControlMean, mean([1 2 3 4 5]), 'AbsTol', 1e-9);
            testCase.verifyTrue(ismember('LeveneTestFailed', summary.Properties.VariableNames));
            testCase.verifyEqual(orrRow.LeveneTestFailed, orrRow.VarianceTestFailed);

            flirrRow = summary(strcmp(summary.Variable, 'FLIRR'), :);
            testCase.verifyEqual(flirrRow.TestsPerformed, false, ...
                'Skipped comparisons must be included with TestsPerformed=false, not dropped.');
        end

        function testLegacyOmiInferenceOptInMustBeLogical(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.stats.includeLegacyWithinImageOmiInInference = 1;
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidLogicalScalar');
        end

        function testDeclaredOrrConventionCannotDisagreeWithImplementation(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.qc.declaredOrrConvention = 'NADH/(NADH+FAD)';
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:OrrConventionMismatch');
        end

    end

    methods (Access = private)
        function outDir = createTempOutputDir(testCase)
            outDir = tempname();
            testCase.addTeardown(@() removeIfExists(outDir));
        end
    end

end

function removeIfExists(folderPath)
if isfolder(folderPath)
    rmdir(folderPath, 's');
end
end
