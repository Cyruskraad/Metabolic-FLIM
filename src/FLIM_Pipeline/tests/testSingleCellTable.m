classdef testSingleCellTable < matlab.unittest.TestCase
    %TESTSINGLECELLTABLE Tidy single-cell export (December 2026).
    %
    %   SingleCellTable.csv reshapes the canonical per-cell table into one
    %   row per cell with identifiers and metadata first. It follows the
    %   reporting policy for per-channel intensity columns, adds the
    %   normalized redox ratio FAD/(NAD(P)H+FAD) next to the ratio of sums,
    %   and describes every column in a data dictionary.

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)
        function testLowResMaskLabelsFollowCanonicalOrderForCustomCellIds(testCase)
            main = lowResMainTable();
            main.CellIDs = {{'custom-A', 'custom-B'}; {'custom-C'}};
            links = table(["Treat_80MHz_D2_f1"; "Ctrl_80MHz_D1_f1"; "Ctrl_80MHz_D1_f1"], ...
                ["custom-C"; "custom-B"; "custom-A"], [1; 2; 1], ...
                ["Treat_80MHz_D2_f1/Treat_80MHz_D2_f1_CellLabels.tif"; ...
                 "Ctrl_80MHz_D1_f1/Ctrl_80MHz_D1_f1_CellLabels.tif"; ...
                 "Ctrl_80MHz_D1_f1/Ctrl_80MHz_D1_f1_CellLabels.tif"], ...
                'VariableNames', {'image_name', 'cell_id', 'mask_label', 'mask_path'});
            [cells, dictionary] = buildSingleCellTable('lowres', main, ...
                {'Ctrl_80MHz_D1_f1', 'Treat_80MHz_D2_f1'}, {'Control', 'Treatment'}, ...
                3.33, getDefaultConfig(), [], links);
            testCase.verifyEqual(cells.mask_label, [1; 2; 1]);
            testCase.verifyEqual(cells.mask_path, ...
                ["Ctrl_80MHz_D1_f1/Ctrl_80MHz_D1_f1_CellLabels.tif"; ...
                 "Ctrl_80MHz_D1_f1/Ctrl_80MHz_D1_f1_CellLabels.tif"; ...
                 "Treat_80MHz_D2_f1/Treat_80MHz_D2_f1_CellLabels.tif"]);
            testCase.verifyTrue(all(ismember(["mask_label", "mask_path"], dictionary.column)));
        end

        function testHighResMaskLabelsPreserveSkippedInstances(testCase)
            cnt = table(["F1_Cell1"; "F1_Cell3"], ["F1"; "F1"], [1.1; 1.2], ...
                'VariableNames', {'CellID', 'ImageLabel', 'NADH_Lifetime_Avg_Cyto_ns'});
            links = table(["F1"; "F1"], ["F1_Cell3"; "F1_Cell1"], [3; 1], ...
                repmat("F1/F1_CellLabels.tif", 2, 1), ...
                'VariableNames', {'image_name', 'cell_id', 'mask_label', 'mask_path'});
            cells = buildSingleCellTable('highres', cnt, {'F1'}, {'Control'}, ...
                0.2, getDefaultConfig(), [], links);
            testCase.verifyEqual(cells.mask_label, [1; 3]);
            testCase.verifyEqual(cells.mask_path, repmat("F1/F1_CellLabels.tif", 2, 1));
        end

        function testMaskPathIsEmptyWhenExportDisabled(testCase)
            config = getDefaultConfig();
            config.output.saveLabelMasks = false;
            links = table(["Ctrl_80MHz_D1_f1"; "Ctrl_80MHz_D1_f1"; "Treat_80MHz_D2_f1"], ...
                ["Ctrl_80MHz_D1_f1_cell1"; "Ctrl_80MHz_D1_f1_cell2"; "Treat_80MHz_D2_f1_cell1"], ...
                [1; 2; 1], repmat("previously_saved.tif", 3, 1), ...
                'VariableNames', {'image_name', 'cell_id', 'mask_label', 'mask_path'});
            cells = buildSingleCellTable('lowres', lowResMainTable(), ...
                {'Ctrl_80MHz_D1_f1', 'Treat_80MHz_D2_f1'}, {'Control', 'Treatment'}, ...
                3.33, config, [], links);
            testCase.verifyEqual(cells.mask_label, [1; 2; 1]);
            testCase.verifyEqual(cells.mask_path, strings(3, 1));
        end

        function testHighResUnrecognizedCellIdDoesNotInventLabel(testCase)
            cnt = table("custom-id", "F1", 1.1, ...
                'VariableNames', {'CellID', 'ImageLabel', 'NADH_Lifetime_Avg_Cyto_ns'});
            cells = buildSingleCellTable('highres', cnt, {'F1'}, {'Control'}, ...
                0.2, getDefaultConfig());
            testCase.verifyTrue(isnan(cells.mask_label));
        end

        function testAmbiguousMaskLinksAreNotAssigned(testCase)
            cnt = table(["F1_Cell1"; "F1_Cell2"], ["F1"; "F1"], [1.1; 1.2], ...
                'VariableNames', {'CellID', 'ImageLabel', 'NADH_Lifetime_Avg_Cyto_ns'});
            links = table(["F1"; "F1"], ["F1_Cell1"; "F1_Cell1"], [1; 2], ...
                repmat("F1/F1_CellLabels.tif", 2, 1), ...
                'VariableNames', {'image_name', 'cell_id', 'mask_label', 'mask_path'});
            cells = buildSingleCellTable('highres', cnt, {'F1'}, {'Control'}, ...
                0.2, getDefaultConfig(), [], links);
            testCase.verifyTrue(all(isnan(cells.mask_label)));
            testCase.verifyEqual(cells.mask_path, strings(2, 1));
        end

        function testLowResRowsFollowCanonicalCellOrder(testCase)
            [cells, dictionary] = buildSingleCellTable('lowres', lowResMainTable(), ...
                {'Ctrl_80MHz_D1_f1', 'Treat_80MHz_D2_f1'}, {'Control', 'Treatment'}, ...
                3.33, getDefaultConfig());
            testCase.verifyEqual(cells.cell_id, ["Ctrl_80MHz_D1_f1_cell1"; ...
                "Ctrl_80MHz_D1_f1_cell2"; "Treat_80MHz_D2_f1_cell1"]);
            testCase.verifyEqual(cells.image_name, ["Ctrl_80MHz_D1_f1"; ...
                "Ctrl_80MHz_D1_f1"; "Treat_80MHz_D2_f1"]);
            testCase.verifyEqual(cells.group, ["Control"; "Control"; "Treatment"]);
            testCase.verifyEqual(cells.repetition_rate_MHz, [80; 80; 80]);
            testCase.verifyEqual(cells.branch, repmat("Large_FOV", 3, 1));
            testCase.verifyEqual(cells.pixel_size_um, repmat(3.33, 3, 1));
            testCase.verifyEqual(cells.centroid_x_um, [10; 20; 30]);
            testCase.verifyEqual(cells.touches_image_border, [false; true; false]);
            testCase.verifyEqual(cells.ORR, [2; 3; 4]);
            testCase.verifyEqual(cells.Properties.VariableNames(1:3), {'cell_id', 'image_name', 'group'});
            testCase.verifyEqual(dictionary.column, string(cells.Properties.VariableNames'));
        end

        function testFieldLevelAndProvenanceColumnsAreLeftOut(testCase)
            cells = buildSingleCellTable('lowres', lowResMainTable(), ...
                {'Ctrl_80MHz_D1_f1', 'Treat_80MHz_D2_f1'}, {'Control', 'Treatment'}, ...
                3.33, getDefaultConfig());
            names = cells.Properties.VariableNames;
            for leftOut = {'CellIDs', 'CellNumber', 'LifetimeScaleToNanoseconds', ...
                    'SegmentationMethodUsed', 'CentroidX_um', 'TouchesImageBorder'}
                testCase.verifyFalse(ismember(leftOut{1}, names), leftOut{1});
            end
        end

        function testChannelIntensityFollowsReportingPolicy(testCase)
            labels = {'Ctrl_80MHz_D1_f1', 'Treat_80MHz_D2_f1'};
            groups = {'Control', 'Treatment'};
            config = getDefaultConfig();
            cells = buildSingleCellTable('lowres', lowResMainTable(), labels, groups, 3.33, config);
            testCase.verifyFalse(ismember('NADH_Intensity_au', cells.Properties.VariableNames));
            config.stats.includeChannelIntensityEndpoints = true;
            cells = buildSingleCellTable('lowres', lowResMainTable(), labels, groups, 3.33, config);
            testCase.verifyEqual(cells.NADH_Intensity_au, [100; 150; 200]);
        end

        function testNormalizedRedoxRatioEqualsFadShareOfSummedIntensity(testCase)
            % Two cells with known summed intensities: (sum I_N, sum I_F) =
            % (300, 100) and (50, 150), so the ratio of sums is 3 and 1/3 and
            % FAD/(NAD(P)H+FAD) is 0.25 and 0.75.
            main = lowResMainTable();
            main.ORR_RatioOfSums{1} = [300/100, 50/150];
            main.ORR_RatioOfSums{2} = NaN;
            cells = buildSingleCellTable('lowres', main, {'Ctrl_80MHz_D1_f1', 'Treat_80MHz_D2_f1'}, ...
                {'Control', 'Treatment'}, 3.33, getDefaultConfig());
            testCase.verifyEqual(cells.NormalizedRedoxRatio, [100/400; 150/200; NaN], 'AbsTol', 1e-12);
            names = cells.Properties.VariableNames;
            testCase.verifyEqual(find(strcmp(names, 'NormalizedRedoxRatio')), ...
                find(strcmp(names, 'ORR_RatioOfSums')) + 1);
        end

        function testUnmatchedFieldHasEmptyGroupAndDishFollowsPattern(testCase)
            config = getDefaultConfig();
            config.stats.acquisitionAware.dishPattern = 'D(\d+)';
            cells = buildSingleCellTable('lowres', lowResMainTable(), ...
                {'Ctrl_80MHz_D1_f1', 'Treat_80MHz_D2_f1'}, {'Control', []}, 3.33, config);
            testCase.verifyEqual(cells.group, ["Control"; "Control"; ""]);
            testCase.verifyEqual(cells.dish, ["Control/1"; "Control/1"; ""]);
        end

        function testHighResTableKeepsMeasurementsAndQcFlags(testCase)
            cnt = table(["F1_Cell1"; "F1_Cell2"], ["F1"; "F1"], [1; 2], [3; 4], ...
                [1.1; 1.2], [5; 6], ["" ; "no_edges"], [true; false], [0.2; 0.3], ...
                'VariableNames', {'CellID', 'ImageLabel', 'CentroidX_um', 'CentroidY_um', ...
                'NADH_Lifetime_Avg_Cyto_ns', 'NADH_Perinuclear_intensity_au', ...
                'MitoNetworkInvalidReason', 'MitoDataAvailable', 'MitoDensity_cellArea'});
            [cells, dictionary] = buildSingleCellTable('highres', cnt, {'F1'}, {'Control'}, ...
                0.2, getDefaultConfig(), [false; true]);
            testCase.verifyEqual(cells.branch, ["highres"; "highres"]);
            testCase.verifyEqual(cells.qc_flagged, [false; true]);
            testCase.verifyEqual(cells.NADH_Lifetime_Avg_Cyto_ns, [1.1; 1.2]);
            testCase.verifyEqual(cells.MitoNetworkInvalidReason, [""; "no_edges"]);
            testCase.verifyFalse(ismember('NADH_Perinuclear_intensity_au', cells.Properties.VariableNames));
            testCase.verifyFalse(ismember('repetition_rate_MHz', cells.Properties.VariableNames));
            row = dictionary(dictionary.column == "NADH_Lifetime_Avg_Cyto_ns", :);
            testCase.verifyEqual(row.unit, "ns");
            testCase.verifyEqual(row.role, "measurement");
        end

        function testQcFlagsOfWrongLengthAreIgnored(testCase)
            cells = buildSingleCellTable('lowres', lowResMainTable(), ...
                {'Ctrl_80MHz_D1_f1', 'Treat_80MHz_D2_f1'}, {'Control', 'Treatment'}, ...
                3.33, getDefaultConfig(), [true; false]);
            testCase.verifyFalse(ismember('qc_flagged', cells.Properties.VariableNames));
        end

        function testEveryLowResColumnHasASpecificDefinition(testCase)
            config = getDefaultConfig();
            config.stats.includeChannelIntensityEndpoints = true;
            [~, dictionary] = buildSingleCellTable('lowres', lowResMainTable(), ...
                {'Ctrl_80MHz_D1_f1', 'Treat_80MHz_D2_f1'}, {'Control', 'Treatment'}, 3.33, config);
            generic = "Per-cell value from the canonical per-cell table of the run.";
            testCase.verifyFalse(any(dictionary.definition == generic));
            testCase.verifyTrue(all(ismember(dictionary.role, ...
                ["identifier", "metadata", "measurement", "quality", "support"])));
        end

        function testWrittenFilesRoundTripAndAreDigested(testCase)
            folder = tempname();
            testCase.addTeardown(@() rmdir(folder, 's'));
            [cells, dictionary] = buildSingleCellTable('lowres', lowResMainTable(), ...
                {'Ctrl_80MHz_D1_f1', 'Treat_80MHz_D2_f1'}, {'Control', 'Treatment'}, ...
                3.33, getDefaultConfig());
            info = writeSingleCellTable(folder, cells, dictionary);
            testCase.verifyEqual(info.nCells, 3);
            testCase.verifyEqual(info.nFields, 2);
            testCase.verifyEqual(strlength(string(info.sha256)), 64);
            back = readtable(fullfile(folder, info.file), 'TextType', 'string');
            testCase.verifyEqual(back.cell_id, cells.cell_id);
            testCase.verifyEqual(back.ORR, cells.ORR);
            dict = readtable(fullfile(folder, info.dictionaryFile), 'TextType', 'string', ...
                'Delimiter', ',');
            testCase.verifyEqual(dict.column, dictionary.column);
            testCase.verifyEqual(dict.definition, dictionary.definition);
        end
    end
end

function main = lowResMainTable()
% Two fields shaped like MainTable: one row per field, per-cell vectors in
% cell-valued columns, a field-level CellNumber and provenance values. The
% second field has a single cell.
labels = {'Ctrl_80MHz_D1_f1'; 'Treat_80MHz_D2_f1'};
main = table('Size', [2, 0], 'VariableTypes', {}, 'RowNames', labels);
main.CellIDs = {{'Ctrl_80MHz_D1_f1_cell1', 'Ctrl_80MHz_D1_f1_cell2'}; {'Treat_80MHz_D2_f1_cell1'}};
main.CellNumber = {2; 1};
main.NADH_Intensity_au = {[100, 150]; 200};
main.ORR = {[2, 3]; 4};
main.ORR_RatioOfSums = {[1.5, 2.5]; 3.5};
main.TauAvAmp_NADH = {[1.0, 1.1]; 1.2};
main.TouchesImageBorder = {[false, true]; false};
main.CentroidX_um = {[10, 20]; 30};
main.CentroidY_um = {[11, 21]; 31};
main.LifetimeScaleToNanoseconds = {1e9; 1e9};
main.SegmentationMethodUsed = {'ai'; 'ai'};
end
