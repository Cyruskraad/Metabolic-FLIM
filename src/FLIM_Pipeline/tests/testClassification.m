classdef testClassification < matlab.unittest.TestCase
    %TESTCLASSIFICATION Tests for functions/classification/ (supervised
    %Ctrl-vs-treatment classification from the per-cell metric panel,
    %reusing buildMetricMatrix.m) - synthetic data with hand-computable
    %ground truth, always including a negative control, matching this
    %codebase's established testing convention (see e.g. testClustering.m).

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)

        %% --- 1. Perfectly separable synthetic groups -----------------------
        function testPerfectlySeparableGroupsClassifyAccurately(testCase)
            [X, cellInfo] = buildSyntheticCellInfo(150, 3, [6 6 6]);
            metricNames = {'m1', 'm2', 'm3'};
            config = getDefaultConfig();

            result = trainCellPhenotypeClassifier(X, cellInfo, metricNames, config);

            testCase.verifyTrue(result.testsPerformed);
            testCase.verifyGreaterThanOrEqual(result.meanAccuracy, 0.95);
            testCase.verifyGreaterThanOrEqual(result.meanAUC, 0.95);
        end

        %% --- 2. Negative control: identical/overlapping distributions ------
        function testIdenticalDistributionsClassifyAtChance(testCase)
            [X, cellInfo] = buildSyntheticCellInfo(150, 3, [0 0 0]);
            metricNames = {'m1', 'm2', 'm3'};
            config = getDefaultConfig();

            result = trainCellPhenotypeClassifier(X, cellInfo, metricNames, config);

            testCase.verifyTrue(result.testsPerformed);
            testCase.verifyGreaterThanOrEqual(result.meanAccuracy, 0.30);
            testCase.verifyLessThanOrEqual(result.meanAccuracy, 0.70);
            testCase.verifyGreaterThanOrEqual(result.meanAUC, 0.30);
            testCase.verifyLessThanOrEqual(result.meanAUC, 0.70);
        end

        %% --- 3. Feature-importance recovery ---------------------------------
        function testFeatureImportanceRecoversTheTrueInformativeFeature(testCase)
            rng(7);
            n = 150;
            informative = [randn(n, 1); randn(n, 1) + 8]; % huge, clean separation
            noise1 = randn(2 * n, 1);
            noise2 = randn(2 * n, 1);
            noise3 = randn(2 * n, 1);
            X = [informative, noise1, noise2, noise3];
            metricNames = {'InformativeMetric', 'Noise1', 'Noise2', 'Noise3'};
            groupIDs = [repmat({'Ctrl-HUVEC'}, n, 1); repmat({'PBM-HUVEC'}, n, 1)];
            cellInfo = table(string((1:2*n)'), string((1:2*n)'), groupIDs, ...
                'VariableNames', {'ImageLabel', 'CellID', 'GroupID'});
            config = getDefaultConfig();

            result = trainCellPhenotypeClassifier(X, cellInfo, metricNames, config);

            testCase.verifyTrue(result.testsPerformed);
            [~, topIdx] = max(result.featureImportance);
            testCase.verifyEqual(result.metricNames{topIdx}, 'InformativeMetric');
        end

        %% --- 4. minCellsPerGroup skip guard ---------------------------------
        function testTooFewCellsSkipsWithoutError(testCase)
            [X, cellInfo] = buildSyntheticCellInfo(5, 3, [6 6 6]);
            metricNames = {'m1', 'm2', 'm3'};
            config = getDefaultConfig();
            config.classification.minCellsPerGroup = 20;

            result = trainCellPhenotypeClassifier(X, cellInfo, metricNames, config);

            testCase.verifyFalse(result.testsPerformed);
            testCase.verifyNotEmpty(result.note);
        end

        %% --- Independent-image cross-validation / leakage prevention -----
        function testGroupAwareCVKeepsImagesIntactAndFitsScalingInTrainingOnly(testCase)
            % Several correlated cells from each image must be held out
            % together.  The reported fold scaling parameters must be fit
            % from the held-in cells only, never from a global matrix.
            [X, cellInfo] = buildGroupedSyntheticCellInfo(6, 10, 3, [2 0 -1]);
            metricNames = {'m1', 'm2', 'm3'};
            config = getDefaultConfig();
            config.classification.numTrees = 25;

            result = trainCellPhenotypeClassifier(X, cellInfo, metricNames, config);

            testCase.verifyTrue(result.testsPerformed);
            testCase.verifyEqual(result.requestedKFolds, 5);
            testCase.verifyEqual(result.effectiveKFolds, 5);

            % Each independent image is assigned to exactly one test fold.
            [imageLabels, ~, imageIdx] = unique(result.cellFoldAssignments.ImageLabel, 'stable');
            for iImage = 1:numel(imageLabels)
                imageFolds = unique(result.cellFoldAssignments.Fold(imageIdx == iImage));
                testCase.verifyEqual(numel(imageFolds), 1, ...
                    sprintf('Image %s appears in more than one fold.', imageLabels(iImage)));
            end

            % The center and scale saved for each fold must be calculated
            % from that fold's training rows, not from all cells.
            globalCenter = mean(X, 1);
            differsFromGlobal = false;
            for k = 1:result.effectiveKFolds
                isTest = result.cellFoldAssignments.Fold == k;
                expectedCenter = mean(X(~isTest, :), 1);
                expectedScale = std(X(~isTest, :), 0, 1);
                expectedScale(expectedScale < eps) = 1;

                testCase.verifyEqual(result.foldPreprocessing(k).trainingCenter, expectedCenter, 'AbsTol', 1e-12);
                testCase.verifyEqual(result.foldPreprocessing(k).trainingScale, expectedScale, 'AbsTol', 1e-12);
                differsFromGlobal = differsFromGlobal || any(abs(expectedCenter - globalCenter) > 1e-12);

                trainLabels = string(result.foldProvenance(k).trainImageLabels);
                testLabels = string(result.foldProvenance(k).testImageLabels);
                testCase.verifyEmpty(intersect(trainLabels, testLabels));
            end
            testCase.verifyTrue(differsFromGlobal, ...
                'Synthetic data should make at least one fold-local center differ from the global center.');
        end

        function testFoldCountIsBoundedByIndependentImagesPerClass(testCase)
            [X, cellInfo] = buildGroupedSyntheticCellInfo(3, 25, 3, [2 0 -1]);
            metricNames = {'m1', 'm2', 'm3'};
            config = getDefaultConfig();
            config.classification.numTrees = 25;
            config.classification.kFolds = 5;

            result = trainCellPhenotypeClassifier(X, cellInfo, metricNames, config);

            testCase.verifyTrue(result.testsPerformed);
            testCase.verifyEqual(result.requestedKFolds, 5);
            testCase.verifyEqual(result.effectiveKFolds, 3);
            testCase.verifyEqual(numel(result.cvAccuracy), 3);
            testCase.verifyTrue(contains(result.note, 'reduced'));
        end

        function testFixedSeedReproducesGroupFoldAssignments(testCase)
            [X, cellInfo] = buildGroupedSyntheticCellInfo(6, 10, 3, [2 0 -1]);
            metricNames = {'m1', 'm2', 'm3'};
            config = getDefaultConfig();
            config.classification.numTrees = 25;
            config.classification.randomSeed = 91;

            first = trainCellPhenotypeClassifier(X, cellInfo, metricNames, config);
            second = trainCellPhenotypeClassifier(X, cellInfo, metricNames, config);

            testCase.verifyTrue(first.testsPerformed);
            testCase.verifyEqual(first.foldAssignments, second.foldAssignments);
            testCase.verifyEqual(first.cellFoldAssignments, second.cellFoldAssignments);
        end

        function testOneIndependentImagePerClassSkipsDespiteManyCells(testCase)
            [X, cellInfo] = buildGroupedSyntheticCellInfo(1, 50, 3, [2 0 -1]);
            metricNames = {'m1', 'm2', 'm3'};
            config = getDefaultConfig();

            result = trainCellPhenotypeClassifier(X, cellInfo, metricNames, config);

            testCase.verifyFalse(result.testsPerformed);
            testCase.verifySubstring(result.note, 'independent images');
        end

        function testMixedTargetsWithinImageAreRejected(testCase)
            rng(41);
            nPerClass = 25;
            X = randn(2 * nPerClass, 3);
            cellInfo = table( ...
                repmat("shared_image", 2 * nPerClass, 1), ...
                string((1:2*nPerClass)'), ...
                [repmat({'Ctrl-HUVEC'}, nPerClass, 1); repmat({'PBM-HUVEC'}, nPerClass, 1)], ...
                'VariableNames', {'ImageLabel', 'CellID', 'GroupID'});
            config = getDefaultConfig();

            testCase.verifyError(@() trainCellPhenotypeClassifier(X, cellInfo, {'m1', 'm2', 'm3'}, config), ...
                'trainCellPhenotypeClassifier:MixedImageTargets');
        end

        %% --- fitcensemble method alternative ---------------------------------
        function testFitcensembleMethodAlsoWorks(testCase)
            [X, cellInfo] = buildSyntheticCellInfo(150, 3, [6 6 6]);
            metricNames = {'m1', 'm2', 'm3'};
            config = getDefaultConfig();
            config.classification.method = 'fitcensemble';

            result = trainCellPhenotypeClassifier(X, cellInfo, metricNames, config);

            testCase.verifyTrue(result.testsPerformed);
            testCase.verifyGreaterThanOrEqual(result.meanAccuracy, 0.90);
            testCase.verifyEqual(numel(result.featureImportance), 3);
        end

        %% --- runCellPhenotypeClassification orchestrator ---------------------
        function testRunCellPhenotypeClassificationProducesExpectedArtifacts(testCase)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            fixture = testCase.applyFixture(TemporaryFolderFixture);
            outputRoot = fixture.Folder;

            config = getDefaultConfig();
            rng(3);
            nImagesPerClass = 6;
            cellsPerImage = 25;
            n = nImagesPerClass * cellsPerImage;
            X1 = [randn(n, 4); randn(n, 4) + 5];
            cellNetworkTable = table();
            cellNetworkTable.CellID = string((1:2*n)');
            cellNetworkTable.ImageLabel = [ ...
                repelem("ctrl_" + string((1:nImagesPerClass)'), cellsPerImage, 1); ...
                repelem("treat_" + string((1:nImagesPerClass)'), cellsPerImage, 1)];
            cellNetworkTable.MetricA = X1(:, 1);
            cellNetworkTable.MetricB = X1(:, 2);
            cellNetworkTable.MetricC = X1(:, 3);
            cellNetworkTable.MetricD = X1(:, 4);
            cellNetworkTable.SegmentationMethodUsed = string(repmat({'ai'}, 2*n, 1));
            cellNetworkTable.SegmentationFallbackReason = string(repmat({''}, 2*n, 1));
            cellNetworkTable.MitoDataAvailable = true(2*n, 1);
            cellNetworkTable.ZonalDataAvailable = true(2*n, 1);
            groupIDs = [repmat({'Ctrl-HUVEC'}, n, 1); repmat({'PBM-HUVEC'}, n, 1)];

            runCellPhenotypeClassification(cellNetworkTable, 'highres', groupIDs, config, outputRoot);

            testCase.verifyTrue(isfile(fullfile(outputRoot, 'ClassificationReport.mat')));
            testCase.verifyTrue(isfile(fullfile(outputRoot, 'ClassificationReport.xlsx')));
            testCase.verifyTrue(isfile(fullfile(outputRoot, 'FeatureImportance.tiff')));

            loaded = load(fullfile(outputRoot, 'ClassificationReport.mat'));
            testCase.verifyTrue(loaded.classifierResult.testsPerformed);
            testCase.verifyGreaterThanOrEqual(loaded.classifierResult.meanAccuracy, 0.90);
        end

        function testOrchestratorPassesRawMetricsForFoldLocalScaling(testCase)
            % BUILDMETRICMATRIX returns both standardized and raw panels.
            % Classification must use the raw panel so each CV fold can fit
            % scaling using only its training data.
            import matlab.unittest.fixtures.TemporaryFolderFixture
            fixture = testCase.applyFixture(TemporaryFolderFixture);
            outputRoot = fixture.Folder;

            [Xraw, cellInfo] = buildGroupedSyntheticCellInfo(6, 10, 3, [20 5 -7]);
            Xraw = Xraw + [1000 2000 3000];
            cellNetworkTable = table();
            cellNetworkTable.CellID = cellInfo.CellID;
            cellNetworkTable.ImageLabel = cellInfo.ImageLabel;
            cellNetworkTable.MetricA = Xraw(:, 1);
            cellNetworkTable.MetricB = Xraw(:, 2);
            cellNetworkTable.MetricC = Xraw(:, 3);
            cellNetworkTable.SegmentationMethodUsed = repmat("ai", height(cellNetworkTable), 1);
            cellNetworkTable.SegmentationFallbackReason = strings(height(cellNetworkTable), 1);
            cellNetworkTable.MitoDataAvailable = true(height(cellNetworkTable), 1);
            cellNetworkTable.ZonalDataAvailable = true(height(cellNetworkTable), 1);

            config = getDefaultConfig();
            config.output.saveFigures = false;
            config.classification.numTrees = 25;
            runCellPhenotypeClassification(cellNetworkTable, 'highres', cellstr(cellInfo.GroupID), config, outputRoot);

            loaded = load(fullfile(outputRoot, 'ClassificationReport.mat'));
            result = loaded.classifierResult;
            isTestFold1 = result.cellFoldAssignments.Fold == 1;
            expectedCenter = mean(Xraw(~isTestFold1, :), 1);
            testCase.verifyEqual(result.foldPreprocessing(1).trainingCenter, expectedCenter, 'AbsTol', 1e-12);
            testCase.verifyGreaterThan(min(abs(result.foldPreprocessing(1).trainingCenter)), 100);
        end

    end

end

%% ======================================================================
%  Local helper functions.
%  ======================================================================

function [X, cellInfo] = buildSyntheticCellInfo(nPerGroup, nMetrics, groupOffset)
rng(5);
X = [randn(nPerGroup, nMetrics); randn(nPerGroup, nMetrics) + groupOffset];
groupIDs = [repmat({'Ctrl-HUVEC'}, nPerGroup, 1); repmat({'PBM-HUVEC'}, nPerGroup, 1)];
cellInfo = table(string((1:2*nPerGroup)'), string((1:2*nPerGroup)'), groupIDs, ...
    'VariableNames', {'ImageLabel', 'CellID', 'GroupID'});
end

function [X, cellInfo] = buildGroupedSyntheticCellInfo(nImagesPerClass, cellsPerImage, nMetrics, groupOffset)
%BUILDGROUPEDSYNTHETICCELLINFO Generate cell-level data with an explicit
%image/FOV hierarchy.  Every ImageLabel is exclusive to one class.
rng(17);
nPerClass = nImagesPerClass * cellsPerImage;
X = [randn(nPerClass, nMetrics); randn(nPerClass, nMetrics) + groupOffset];
controlLabels = repelem("ctrl_" + string((1:nImagesPerClass)'), cellsPerImage, 1);
treatmentLabels = repelem("treat_" + string((1:nImagesPerClass)'), cellsPerImage, 1);
groupIDs = [repmat({'Ctrl-HUVEC'}, nPerClass, 1); repmat({'PBM-HUVEC'}, nPerClass, 1)];
cellInfo = table([controlLabels; treatmentLabels], string((1:2*nPerClass)'), groupIDs, ...
    'VariableNames', {'ImageLabel', 'CellID', 'GroupID'});
end
