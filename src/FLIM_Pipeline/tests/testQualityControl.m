classdef testQualityControl < matlab.unittest.TestCase
    %TESTQUALITYCONTROL Tests for functions/qc/ and functions/reporting/
    %(fit-quality/photon-count QC + auto-generated methods-compliance
    %summary) - synthetic data with hand-computable ground truth, always
    %including a negative control, matching this codebase's established
    %testing convention (see e.g. testClustering.m).

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)

        %% --- 1. Xi^2 threshold flagging ----------------------------------
        function testXi2ThresholdFlagging(testCase)
            config = getDefaultConfig();
            config.qc.xi2WarnThreshold = 1.3;
            config.qc.xi2FailThreshold = 3.0;

            % 6 cells, 2 images: means straddle warn/fail explicitly.
            cellTable = table();
            cellTable.ImageLabel = string({'img1'; 'img1'; 'img1'; 'img2'; 'img2'; 'img2'});
            cellTable.CellID = string((1:6)');
            cellTable.NADH_X2 = [1.0; 1.5; 4.0; 1.1; 2.0; 3.5];
            cellTable.FAD_X2 = [1.0; 1.4; 3.5; 1.2; 1.8; 3.2];
            % Means: 1.0(ok), 1.45(warn), 3.75(fail), 1.15(ok), 1.9(warn), 3.35(fail)

            summary = computeFitQualitySummary(cellTable, 'highres', config);

            testCase.verifyTrue(summary.xi2DataAvailable);
            testCase.verifyEqual(summary.nCellsTotal, 6);
            testCase.verifyEqual(summary.nCellsFlaggedWarn, 2);
            testCase.verifyEqual(summary.nCellsFlaggedFail, 2);
            testCase.verifyEqual(summary.flagVector, logical([0; 0; 1; 0; 0; 1]));
            testCase.verifyEqual(height(summary.perSampleXi2Table), 2);
        end

        %% --- 2. Negative control: all-good fit quality -------------------
        function testAllGoodFitQualityFlagsNothing(testCase)
            config = getDefaultConfig();

            cellTable = table();
            cellTable.ImageLabel = string({'img1'; 'img1'; 'img1'});
            cellTable.CellID = string((1:3)');
            cellTable.NADH_X2 = [0.9; 1.0; 1.1];
            cellTable.FAD_X2 = [0.8; 0.9; 1.0];
            cellTable.NADH_Events_mean = [500; 600; 550];
            cellTable.FAD_Events_mean = [500; 600; 550];

            summary = computeFitQualitySummary(cellTable, 'highres', config);

            testCase.verifyEqual(summary.nCellsFlaggedWarn, 0);
            testCase.verifyEqual(summary.nCellsFlaggedFail, 0);
            testCase.verifyEqual(summary.nCellsBelowMinPhoton, 0);
            testCase.verifyTrue(all(~summary.flagVector));
        end

        %% --- Photon-count flagging ----------------------------------------
        function testPhotonCountFlagging(testCase)
            config = getDefaultConfig();
            config.qc.minPhotonCount = 100;

            cellTable = table();
            cellTable.ImageLabel = string({'img1'; 'img1'; 'img1'});
            cellTable.CellID = string((1:3)');
            cellTable.NADH_Events_mean = [50; 150; 40];
            cellTable.FAD_Events_mean = [60; 160; 30];
            % Means: 55(below), 155(ok), 35(below)

            summary = computeFitQualitySummary(cellTable, 'highres', config);

            testCase.verifyTrue(summary.photonDataAvailable);
            testCase.verifyFalse(summary.xi2DataAvailable);
            testCase.verifyEqual(summary.nCellsBelowMinPhoton, 2);
            testCase.verifyEqual(summary.flagVector, logical([1; 0; 1]));
        end

        function testOneBadChannelCannotBeHiddenByAveraging(testCase)
            config = getDefaultConfig();
            config.qc.xi2FailThreshold = 3;
            config.qc.minPhotonCount = 100;

            cellTable = table();
            cellTable.ImageLabel = "img1";
            cellTable.CellID = "c1";
            cellTable.NADH_X2 = 5;
            cellTable.FAD_X2 = 0.5;
            cellTable.NADH_Events_mean = 20;
            cellTable.FAD_Events_mean = 200;

            summary = computeFitQualitySummary(cellTable, 'highres', config);

            testCase.verifyEqual(summary.nCellsFlaggedFail, 1);
            testCase.verifyEqual(summary.nCellsBelowMinPhoton, 1);
            testCase.verifyTrue(summary.flagVector);
        end

        function testQcCoverageExcludesUnavailableRowsFromDenominator(testCase)
            config = getDefaultConfig();
            cellTable = table();
            cellTable.ImageLabel = string({'img1'; 'img1'});
            cellTable.CellID = string({'c1'; 'c2'});
            cellTable.NADH_X2 = [NaN; 4];
            cellTable.FAD_X2 = [NaN; 4];

            summary = computeFitQualitySummary(cellTable, 'highres', config);

            testCase.verifyEqual(summary.nCellsXi2Assessed, 1);
            testCase.verifyEqual(summary.nCellsXi2Unavailable, 1);
            testCase.verifyEqual(summary.nCellsFlaggedFail, 1);
            testCase.verifyEqual(summary.perSampleXi2Table.PctCellsFail, 100);
            testCase.verifyEqual(summary.perSampleXi2Table.PctCellsAssessed, 50);
        end

        %% --- Low-res branch (mainTable-shaped, real flattening path) ------
        function testLowResFlatteningPath(testCase)
            config = getDefaultConfig();
            config.qc.xi2WarnThreshold = 1.3;
            config.qc.xi2FailThreshold = 3.0;

            fields = {'NADH_X2', 'FAD_X2', 'CellIDs'};
            row1 = struct('NADH_X2', [1.0, 4.0], 'FAD_X2', [1.0, 3.8], 'CellIDs', {{'s1_c1', 's1_c2'}});
            mainTable = appendSyntheticRow(table(), 's1', row1, fields);

            summary = computeFitQualitySummary(mainTable, 'lowres', config);

            testCase.verifyTrue(summary.xi2DataAvailable);
            testCase.verifyEqual(summary.nCellsTotal, 2);
            testCase.verifyEqual(summary.nCellsFlaggedFail, 1);
        end

        %% --- 3. High-res graceful degradation -----------------------------
        function testHighResGracefulDegradationMissingTokens(testCase)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            fixture = testCase.applyFixture(TemporaryFolderFixture);
            root = fixture.Folder;
            nadhDir = fullfile(root, 'NADH', 's1');
            fadDir = fullfile(root, 'FAD', 's1');
            writeMinimalHighResSample(nadhDir, 'sample');
            writeMinimalHighResSample(fadDir, 'sample');

            labelDir = struct('nadhPath', nadhDir, 'fadPath', fadDir);
            config = getDefaultConfig();

            [hasXi2, hasTauForPhasor, xi2Images, tauImages] = loadOptionalHighResFitQualityTokens(labelDir, config);

            testCase.verifyFalse(hasXi2);
            testCase.verifyFalse(hasTauForPhasor);
            testCase.verifyEmpty(xi2Images.nadh);
            testCase.verifyEmpty(tauImages.nadhTau1);
        end

        function testHighResGracefulDegradationAllTokensPresent(testCase)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            fixture = testCase.applyFixture(TemporaryFolderFixture);
            root = fixture.Folder;
            nadhDir = fullfile(root, 'NADH', 's1');
            fadDir = fullfile(root, 'FAD', 's1');
            writeMinimalHighResSample(nadhDir, 'sample');
            writeMinimalHighResSample(fadDir, 'sample');
            % Add the optional Xi^2/Tau tokens on top of the required set.
            for tok = {'Xi^2', 'Tau[1]', 'Tau[2]'}
                imwrite(uint16(randi(65535, 8, 8)), fullfile(nadhDir, sprintf('sample_%s.tiff', tok{1})));
                imwrite(uint16(randi(65535, 8, 8)), fullfile(fadDir, sprintf('sample_%s.tiff', tok{1})));
            end

            labelDir = struct('nadhPath', nadhDir, 'fadPath', fadDir);
            config = getDefaultConfig();

            [hasXi2, hasTauForPhasor, xi2Images, tauImages] = loadOptionalHighResFitQualityTokens(labelDir, config);

            testCase.verifyTrue(hasXi2);
            testCase.verifyTrue(hasTauForPhasor);
            testCase.verifyEqual(size(xi2Images.nadh), [8 8]);
            testCase.verifyEqual(size(tauImages.fadTau2), [8 8]);
        end

        %% --- 4. Compliance-summary content check --------------------------
        function testComplianceSummaryContainsDeclaredConventionAndQcNumbers(testCase)
            config = getDefaultConfig();
            config.qc.declaredOrrConvention = 'NADH/(NADH+FAD)';

            qcSummary = struct();
            qcSummary.xi2DataAvailable = true;
            qcSummary.photonDataAvailable = true;
            qcSummary.nCellsTotal = 10;
            qcSummary.nCellsFlaggedWarn = 2;
            qcSummary.nCellsFlaggedFail = 1;
            qcSummary.nCellsBelowMinPhoton = 3;

            lines = generateMethodsComplianceSummary(config, 'highres', qcSummary);
            joined = strjoin(lines, ' ');

            testCase.verifyTrue(contains(joined, 'NADH/(NADH+FAD)'));
            testCase.verifyTrue(contains(joined, '10 cell'));
            testCase.verifyTrue(contains(joined, '2 (20.0%)'));
            testCase.verifyTrue(contains(joined, '1 (10.0%)'));
            testCase.verifyTrue(contains(joined, '3 (30.0%)'));
        end

        function testComplianceSummaryHandlesUnavailableData(testCase)
            config = getDefaultConfig();
            qcSummary = struct('xi2DataAvailable', false, 'photonDataAvailable', false, ...
                'nCellsTotal', 0, 'nCellsFlaggedWarn', 0, 'nCellsFlaggedFail', 0, 'nCellsBelowMinPhoton', 0);

            lines = generateMethodsComplianceSummary(config, 'lowres', qcSummary);
            joined = strjoin(lines, ' ');

            testCase.verifyTrue(contains(joined, 'not available', 'IgnoreCase', true));
        end

        function testHighResQcExclusionUsesExactFlagVector(testCase)
            cellTable = table();
            cellTable.ImageLabel = string({'img1'; 'img1'; 'img2'; 'img2'});
            cellTable.CellID = string({'c1'; 'c2'; 'c3'; 'c4'});
            cellTable.ORR = [0.1; 0.2; 0.3; 0.4];
            summary = struct('flagVector', logical([0; 1; 1; 0]));

            [filtered, details] = applyQcExclusions(cellTable, 'highres', summary);

            testCase.verifyEqual(filtered.CellID, string({'c1'; 'c4'}));
            testCase.verifyEqual(filtered.ORR, [0.1; 0.4]);
            testCase.verifyEqual(details.nCellsBefore, 4);
            testCase.verifyEqual(details.nCellsExcluded, 2);
            testCase.verifyEqual(details.nCellsAfter, 2);
        end

        function testLowResQcExclusionKeepsPerCellColumnsAligned(testCase)
            fields = {'ORR', 'Area_px', 'CellNumber', 'CellIDs', ...
                'SegmentationMethodUsed', 'SegmentationFallbackReason'};
            row1 = struct('ORR', [0.1, 0.2], 'Area_px', [10, 20], ...
                'CellNumber', 2, 'CellIDs', {{'s1_c1', 's1_c2'}}, ...
                'SegmentationMethodUsed', 'cellpose', ...
                'SegmentationFallbackReason', '');
            row2 = struct('ORR', [0.3, 0.4, 0.5], 'Area_px', [30, 40, 50], ...
                'CellNumber', 3, 'CellIDs', {{'s2_c1', 's2_c2', 's2_c3'}}, ...
                'SegmentationMethodUsed', 'classical', ...
                'SegmentationFallbackReason', 'AI unavailable');
            mainTable = appendSyntheticRow(table(), 's1', row1, fields);
            mainTable = appendSyntheticRow(mainTable, 's2', row2, fields);
            summary = struct('flagVector', logical([0; 1; 1; 0; 0]));

            [filtered, details] = applyQcExclusions(mainTable, 'lowres', summary);

            testCase.verifyEqual(filtered.ORR{1}, 0.1);
            testCase.verifyEqual(filtered.Area_px{1}, 10);
            testCase.verifyEqual(filtered.CellIDs{1}, {'s1_c1'});
            testCase.verifyEqual(filtered.CellNumber{1}, 1);
            testCase.verifyEqual(filtered.ORR{2}, [0.4, 0.5]);
            testCase.verifyEqual(filtered.Area_px{2}, [40, 50]);
            testCase.verifyEqual(filtered.CellIDs{2}, {'s2_c2', 's2_c3'});
            testCase.verifyEqual(filtered.CellNumber{2}, 2);
            testCase.verifyEqual(filtered.SegmentationMethodUsed{2}, 'classical');
            testCase.verifyEqual(details.nCellsExcluded, 2);
        end

        function testComplianceSummaryReportsOnlyActualExclusion(testCase)
            config = getDefaultConfig();
            config.qc.flagOnly = false;
            qcSummary = struct('xi2DataAvailable', true, 'photonDataAvailable', false, ...
                'nCellsTotal', 4, 'nCellsFlaggedWarn', 0, 'nCellsFlaggedFail', 2, ...
                'nCellsBelowMinPhoton', 0, 'exclusionApplied', false, ...
                'nCellsExcluded', 0);

            joined = strjoin(generateMethodsComplianceSummary(config, 'highres', qcSummary), ' ');
            testCase.verifyTrue(contains(joined, 'were NOT excluded'));

            qcSummary.exclusionApplied = true;
            qcSummary.nCellsExcluded = 2;
            joined = strjoin(generateMethodsComplianceSummary(config, 'highres', qcSummary), ' ');
            testCase.verifyTrue(contains(joined, '2 cell(s) were excluded'));
        end

    end

end

%% ======================================================================
%  Local helper functions.
%  ======================================================================

function writeMinimalHighResSample(dirPath, prefix)
if ~isfolder(dirPath)
    mkdir(dirPath);
end
tokens = getTokenList('highres');
for i = 1:numel(tokens)
    imwrite(uint16(randi(65535, 8, 8)), fullfile(dirPath, sprintf('%s_%s.tiff', prefix, tokens{i})));
end
end

function mainTable = appendSyntheticRow(mainTable, label, metricsRow, fields)
% Mirrors run_flim_analysis.m's local APPENDLOWRESROW exactly (same
% table-brace-assignment mechanism), matching testClustering.m's own
% synthetic mainTable-building convention.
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
