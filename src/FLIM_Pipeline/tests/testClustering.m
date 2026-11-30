classdef testClustering < matlab.unittest.TestCase
    %TESTCLUSTERING Tests for functions/clustering/ (cell-phenotype
    %clustering + metric-modularity analysis + MANOVA) - synthetic data
    %with hand-computable ground truth, including negative controls, not
    %just "does it run" (matching this codebase's established testing
    %convention - see e.g. testGrouping.m).

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)

        %% --- 1. Cluster recovery -------------------------------------------
        function testClusterRecoveryTwoWellSeparatedBlobs(testCase)
            rng(1);
            n = 100;
            Xoriginal = [randn(n, 3); randn(n, 3) + 6];
            X = (Xoriginal - mean(Xoriginal, 1)) ./ std(Xoriginal, 0, 1);
            metricNames = {'m1', 'm2', 'm3'};

            config = getDefaultConfig();
            config.clustering.kRange = [2 4];
            config.clustering.randomSeed = 1;

            result = clusterCellPhenotypes(X, Xoriginal, metricNames, config);

            testCase.verifyEqual(result.k, 2);

            trueLabels = [ones(n, 1); 2 * ones(n, 1)];
            accDirect = mean(result.labels == trueLabels);
            accSwapped = mean(result.labels == (3 - trueLabels));
            testCase.verifyGreaterThanOrEqual(max(accDirect, accSwapped), 0.98);

            testCase.verifyEqual(size(result.clusterProfiles, 1), 2);
            testCase.verifyEqual(size(result.embedding2D), [2 * n, 2]);
            testCase.verifyEqual(numel(result.silhouetteScores), 2 * n);
        end

        %% --- 2. Composition shift -------------------------------------------
        function testCompositionShiftSignificantWhenClustersTrackGroup(testCase)
            [clusterLabels, cellInfo] = buildSyntheticCompositionData(36, 4); % ~90/10 split
            config = getDefaultConfig();

            result = testClusterCompositionShift(clusterLabels, cellInfo, config);

            pStruct = result.imageLevel.Cluster1_Proportion;
            pairNames = fieldnames(pStruct);
            testCase.verifyNotEmpty(pairNames);
            testCase.verifyTrue(pStruct.(pairNames{1}).testsPerformed);
            testCase.verifyLessThan(pStruct.(pairNames{1}).pValue, 0.05);

            testCase.verifyTrue(contains(result.cellLevel.warning, 'EXPLORATORY', 'IgnoreCase', true));
        end

        function testCompositionShiftNotSignificantWhenBalanced(testCase)
            [clusterLabels, cellInfo] = buildSyntheticCompositionData(20, 20); % 50/50 split, both groups
            config = getDefaultConfig();

            result = testClusterCompositionShift(clusterLabels, cellInfo, config);

            pStruct = result.imageLevel.Cluster1_Proportion;
            pairNames = fieldnames(pStruct);
            testCase.verifyNotEmpty(pairNames);
            testCase.verifyGreaterThan(pStruct.(pairNames{1}).pValue, 0.05);
        end

        %% --- 3. Modularity recovery ------------------------------------------
        function testModularityRecoversTwoBlocks(testCase)
            rng(42);
            n = 300;
            latent1 = randn(n, 1);
            latent2 = randn(n, 1);
            block1 = latent1 + 0.35 * randn(n, 5);
            block2 = latent2 + 0.35 * randn(n, 5);
            X = [block1, block2];

            A = buildAbsCorrAdjacency(X);
            [communities, Q] = greedyModularityCommunities(A);

            testCase.verifyEqual(numel(unique(communities)), 2);
            block1Comm = communities(1:5);
            block2Comm = communities(6:10);
            testCase.verifyTrue(all(block1Comm == block1Comm(1)), ...
                'All block-1 metrics should land in the same community.');
            testCase.verifyTrue(all(block2Comm == block2Comm(1)), ...
                'All block-2 metrics should land in the same community.');
            testCase.verifyNotEqual(block1Comm(1), block2Comm(1));
            testCase.verifyGreaterThan(Q, 0.15);
        end

        function testModularityNearZeroForRandomData(testCase)
            rng(43);
            X = randn(300, 10);
            A = buildAbsCorrAdjacency(X);
            [~, Q] = greedyModularityCommunities(A);
            testCase.verifyLessThan(abs(Q), 0.15);
        end

        function testComputeMetricModulesEndToEnd(testCase)
            rng(44);
            n = 300;
            latent1 = randn(n, 1);
            latent2 = randn(n, 1);
            X = [latent1 + 0.35 * randn(n, 4), latent2 + 0.35 * randn(n, 4)];
            metricNames = arrayfun(@(i) sprintf('metric%d', i), 1:8, 'UniformOutput', false);

            config = getDefaultConfig();
            result = computeMetricModules(X, metricNames, config);

            testCase.verifyEqual(numel(unique(result.communities)), 2);
            testCase.verifyEqual(height(result.moduleTable), 8);
            testCase.verifyEqual(size(result.moduleEigenscores, 1), n);
            testCase.verifyTrue(all(result.moduleTable.IsReportable)); % both modules have 4 >= moduleMinSize(3) metrics
        end

        function testMetricModulesTreatUndefinedConstantCorrelationsAsNoEdge(testCase)
            % A constant metric has undefined correlations. It carries no
            % network edge information and must not poison otherwise valid
            % module weights or make the publication figure fail.
            x = linspace(-1, 1, 60)';
            X = [ones(size(x)), x, x + 0.02 * sin((1:numel(x))')];
            config = getDefaultConfig();

            result = computeMetricModules(X, {'Constant', 'TrendA', 'TrendB'}, config);

            testCase.verifyTrue(all(isfinite(result.A(:))));
            testCase.verifyEqual(result.A(1, :), zeros(1, 3), 'AbsTol', 0);
            testCase.verifyEqual(result.A(:, 1), zeros(3, 1), 'AbsTol', 0);
            testCase.verifyTrue(isfinite(result.Q));
            fig = plotMetricModuleNetwork(result.A, result.communities, ...
                {'Constant', 'TrendA', 'TrendB'});
            testCase.addTeardown(@() close(fig));
            testCase.verifyClass(fig, 'matlab.ui.Figure');
        end

        function testMetricModuleNetworkCanonicalizesAsymmetricAdjacency(testCase)
            % MATLAB's graph constructor requires an exactly symmetric
            % adjacency matrix.  Correlations assembled by callers can
            % differ at the last bit (or be genuinely asymmetric after a
            % custom thresholding step), so the plotting boundary must
            % canonicalize the matrix before constructing graph(A).
            A = [0, 1.0, 0.20; ...
                 0.90, 0.10, 0.50; ...
                 0.25, 0.40, 0.00];
            communities = [1; 1; 2];
            metricNames = {'m1', 'm2', 'm3'};

            [fig, canonicalA] = plotMetricModuleNetwork(A, communities, metricNames);
            testCase.addTeardown(@() close(fig));

            testCase.verifyClass(fig, 'matlab.ui.Figure');
            testCase.verifyEqual(canonicalA, canonicalA.', 'AbsTol', 0);
            testCase.verifyEqual(diag(canonicalA), zeros(3, 1), 'AbsTol', 0);
            testCase.verifyGreaterThan(canonicalA(1, 2), 0);
        end

        function testAutoClusterKRangeIsBoundedByAvailableRows(testCase)
            % The default [2 8] search range is larger than this small
            % matrix.  The implementation must restrict evalclusters to
            % feasible K values instead of passing an impossible KList and
            % surfacing an opaque kmeans/evalclusters failure.
            X = [0.0, 0.0; ...
                 0.1, 0.2; ...
                 0.2, 0.1; ...
                 4.0, 4.1; ...
                 4.2, 4.0];
            Xoriginal = X;
            config = getDefaultConfig();
            config.clustering.kRange = [2, 8];
            config.clustering.randomSeed = 19;

            testCase.verifyWarningFree(@() clusterCellPhenotypes( ...
                X, Xoriginal, {'m1', 'm2'}, config));
            result = clusterCellPhenotypes(X, Xoriginal, {'m1', 'm2'}, config);

            testCase.verifyGreaterThanOrEqual(result.k, 2);
            testCase.verifyLessThanOrEqual(result.k, size(X, 1) - 1);
            testCase.verifyLessThanOrEqual(max(result.inspectedK), size(X, 1) - 1);
            testCase.verifyEqual(result.inspectedK, 2:(size(X, 1) - 1));
        end

        function testImpossibleForcedKFailsWithDataSpecificError(testCase)
            % A forced K is an explicit scientific request: silently
            % replacing it with min(forcedK,n) would change the analysis.
            % It must therefore fail with an actionable, data-specific
            % identifier when K exceeds the number of rows.
            X = randn(4, 2);
            config = getDefaultConfig();
            config.clustering.forcedK = 5;

            testCase.verifyError(@() clusterCellPhenotypes(X, X, {'m1', 'm2'}, config), ...
                'clusterCellPhenotypes:InvalidForcedKForData');
        end

        function testFixedSeedProducesIdenticalClusterAssignments(testCase)
            rng(123);
            X = [randn(30, 2); randn(30, 2) + 4];
            config = getDefaultConfig();
            config.clustering.forcedK = 2;
            config.clustering.randomSeed = 77;

            first = clusterCellPhenotypes(X, X, {'m1', 'm2'}, config);
            second = clusterCellPhenotypes(X, X, {'m1', 'm2'}, config);

            testCase.verifyEqual(first.labels, second.labels);
            testCase.verifyEqual(first.clusterProfiles, second.clusterProfiles);
            testCase.verifyEqual(first.embedding2D, second.embedding2D, 'AbsTol', 0);
            testCase.verifyEqual(first.silhouetteScores, second.silhouetteScores, 'AbsTol', 0);
        end

        %% --- 4. MANOVA ---------------------------------------------------------
        function testManovaSignificantForSeparatedGroups(testCase)
            rng(10);
            [X, cellInfo] = buildSyntheticManovaData(10, 20, 3, [4 4 4]);
            config = getDefaultConfig();

            result = runMultivariateGroupTest(X, cellInfo, config);

            testCase.verifyTrue(result.testsPerformed);
            testCase.verifyLessThan(min(result.pValue), 0.05);
        end

        function testManovaNotSignificantForIdenticalGroups(testCase)
            rng(11);
            [X, cellInfo] = buildSyntheticManovaData(10, 20, 3, [0 0 0]);
            config = getDefaultConfig();

            result = runMultivariateGroupTest(X, cellInfo, config);

            testCase.verifyTrue(result.testsPerformed);
            testCase.verifyGreaterThan(min(result.pValue), 0.05);
        end

        %% --- 5. Low-res flattening -----------------------------------------
        function testFlattenLowResCellTableExactValues(testCase)
            mainTable = buildSyntheticMainTable();

            cellTable = flattenLowResCellTable(mainTable, {'ORR', 'FLIRR1'});

            % Sample 's1' has 3 cells, 's2' has 1 cell (the N=1 edge case
            % that a naive "unwrap once" implementation would corrupt).
            testCase.verifyEqual(height(cellTable), 4);

            testCase.verifyEqual(cellTable.ImageLabel, string({'s1'; 's1'; 's1'; 's2'}));
            testCase.verifyEqual(cellTable.CellID, string({'s1_c1'; 's1_c2'; 's1_c3'; 's2_c1'}));
            testCase.verifyEqual(cellTable.ORR, [0.1; 0.2; 0.3; 0.9], 'AbsTol', 1e-12);
            testCase.verifyEqual(cellTable.FLIRR1, [1.1; 1.2; 1.3; 1.9], 'AbsTol', 1e-12);
        end

        function testFlattenLowResCellTableLengthMismatchErrors(testCase)
            mainTable = buildSyntheticMainTable();
            mainTable.ORR{1} = [0.1, 0.2]; % now disagrees with CellIDs length (3) for sample 's1'

            testCase.verifyError(@() flattenLowResCellTable(mainTable, {'ORR', 'FLIRR1'}), ...
                'flattenLowResCellTable:LengthMismatch');
        end

        %% --- BuildMetricMatrix: complete-case filtering + z-scoring ----------
        function testBuildMetricMatrixExcludesNonFiniteRowsAndStandardizes(testCase)
            cellNetworkTable = table();
            cellNetworkTable.CellID = string({'c1'; 'c2'; 'c3'; 'c4'});
            cellNetworkTable.ImageLabel = string({'imgA'; 'imgA'; 'imgB'; 'imgB'});
            cellNetworkTable.MetricA = [1; 2; NaN; 4];
            cellNetworkTable.MetricB = [10; 20; 30; 40];
            cellNetworkTable.SegmentationMethodUsed = string({'auto'; 'auto'; 'auto'; 'auto'});
            cellNetworkTable.SegmentationFallbackReason = string({''; ''; ''; ''});
            cellNetworkTable.MitoDataAvailable = true(4, 1);
            cellNetworkTable.ZonalDataAvailable = true(4, 1);

            groupIDs = {'Ctrl'; 'Ctrl'; 'PBM'; 'PBM'};
            config = getDefaultConfig();

            [X, Xoriginal, metricNames, cellInfo, exclusionReport] = ...
                buildMetricMatrix(cellNetworkTable, 'highres', groupIDs, config);

            testCase.verifyEqual(sort(metricNames), sort({'MetricA', 'MetricB'}));
            testCase.verifyEqual(exclusionReport.nTotalRows, 4);
            testCase.verifyEqual(exclusionReport.nExcludedRows, 1);
            testCase.verifyEqual(size(X, 1), 3);
            testCase.verifyEqual(size(Xoriginal, 1), 3);
            testCase.verifyEqual(height(cellInfo), 3);
            testCase.verifyEqual(cellInfo.CellID, string({'c1'; 'c2'; 'c4'}));
            testCase.verifyEqual(cellInfo.GroupID, {'Ctrl'; 'Ctrl'; 'PBM'});

            metricACol = X(:, strcmp(metricNames, 'MetricA'));
            testCase.verifyEqual(mean(metricACol), 0, 'AbsTol', 1e-10);
        end

        function testLowResAutoMetricPanelExcludesSampleLevelNumericProvenance(testCase)
            % Run-level numeric provenance is stored once per sample, not
            % once per cell. Auto-selection must not treat those scalar
            % fields as biological per-cell clustering metrics.
            mainTable = buildSyntheticMainTable();
            mainTable.LifetimeScaleToNanoseconds = {1; 1};
            mainTable.SegmentationModelId = {NaN; NaN};
            groupIDs = {'Ctrl'; 'PBM'};
            config = getDefaultConfig();

            [X, Xoriginal, metricNames, cellInfo] = ...
                buildMetricMatrix(mainTable, 'lowres', groupIDs, config);

            testCase.verifyEqual(metricNames, {'ORR', 'FLIRR1'});
            testCase.verifyEqual(size(X), [4, 2]);
            testCase.verifyEqual(size(Xoriginal), [4, 2]);
            testCase.verifyEqual(height(cellInfo), 4);
        end

    end

end

%% ======================================================================
%  Local helper functions (synthetic-data builders shared across tests).
%  ======================================================================

function A = buildAbsCorrAdjacency(X)
n = size(X, 2);
corrMat = corr(X);
A = abs(corrMat);
A(1:n+1:end) = 0;
A = (A + A') / 2;
end

function [clusterLabels, cellInfo] = buildSyntheticCompositionData(nCluster1PerCtrl, nCluster1PerPBM)
% 6 images per group, 40 cells each. Ctrl images get nCluster1PerCtrl +/- a
% small per-image jitter of cluster-1 cells (rest cluster-2); PBM images
% get nCluster1PerPBM +/- jitter - real within-group variability, not an
% identical proportion on every image, so runGroupComparison.m's
% constant-data guard (both groups' cleaned data reduce to a single
% unique value -> testsPerformed=false) does not trivially fire and mask
% whether the actual test logic behaves as expected.
rng(7);
nImagesPerGroup = 6;
cellsPerImage = 40;
groups = {'Ctrl', 'PBM'};
splitByGroup = [nCluster1PerCtrl, nCluster1PerPBM];

imageLabels = {};
groupIDs = {};
clusterLabels = [];
for g = 1:2
    for im = 1:nImagesPerGroup
        imgName = sprintf('%s_Img%d', groups{g}, im);
        jitter = randi([-3, 3]);
        nCluster1 = min(max(splitByGroup(g) + jitter, 1), cellsPerImage - 1);
        c = [ones(nCluster1, 1); 2 * ones(cellsPerImage - nCluster1, 1)];
        clusterLabels = [clusterLabels; c]; %#ok<AGROW>
        imageLabels = [imageLabels; repmat({imgName}, cellsPerImage, 1)]; %#ok<AGROW>
        groupIDs = [groupIDs; repmat({groups{g}}, cellsPerImage, 1)]; %#ok<AGROW>
    end
end

cellInfo = table(string(imageLabels), string((1:numel(imageLabels))'), groupIDs, ...
    'VariableNames', {'ImageLabel', 'CellID', 'GroupID'});
end

function [X, cellInfo] = buildSyntheticManovaData(nImagesPerGroup, cellsPerImage, nMetrics, groupOffset)
groups = {'Ctrl', 'PBM'};
imageLabels = {};
groupIDs = {};
Xall = [];
for g = 1:2
    for im = 1:nImagesPerGroup
        imgName = sprintf('%s_Img%d', groups{g}, im);
        imageMean = (g - 1) * groupOffset + 0.3 * randn(1, nMetrics);
        cells = randn(cellsPerImage, nMetrics) + imageMean;
        Xall = [Xall; cells]; %#ok<AGROW>
        imageLabels = [imageLabels; repmat({imgName}, cellsPerImage, 1)]; %#ok<AGROW>
        groupIDs = [groupIDs; repmat({groups{g}}, cellsPerImage, 1)]; %#ok<AGROW>
    end
end
X = Xall;
cellInfo = table(string(imageLabels), string((1:size(Xall, 1))'), groupIDs, ...
    'VariableNames', {'ImageLabel', 'CellID', 'GroupID'});
end

function mainTable = buildSyntheticMainTable()
% Sample 's1' has 3 cells; sample 's2' has exactly 1 cell (the edge case
% a naive double-unwrap implementation would corrupt - see
% FLATTENLOWRESCELLTABLE's ACCESS NOTE).
fields = {'ORR', 'FLIRR1', 'CellIDs'};

row1 = struct('ORR', [0.1, 0.2, 0.3], 'FLIRR1', [1.1, 1.2, 1.3], 'CellIDs', {{'s1_c1', 's1_c2', 's1_c3'}});
row2 = struct('ORR', 0.9, 'FLIRR1', 1.9, 'CellIDs', {{'s2_c1'}});

mainTable = appendSyntheticRow(table(), 's1', row1, fields);
mainTable = appendSyntheticRow(mainTable, 's2', row2, fields);
end

function mainTable = appendSyntheticRow(mainTable, label, metricsRow, fields)
% Mirrors run_flim_analysis.m's local APPENDLOWRESROW exactly (same
% table-brace-assignment mechanism), so this test builds a mainTable in
% the SAME real storage shape the pipeline itself produces.
rowTable = table('Size', [1, numel(fields)], ...
    'VariableTypes', repmat({'cell'}, 1, numel(fields)), ...
    'VariableNames', fields, 'RowNames', {label});
for i = 1:numel(fields)
    rowTable{1, fields{i}} = {metricsRow.(fields{i})};
end
if isempty(mainTable)
    mainTable = rowTable;
else
    mainTable = [mainTable; rowTable];
end
end
