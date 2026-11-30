classdef testGrouping < matlab.unittest.TestCase
    %TESTGROUPING Tests for groupSamplesByCondition.m and calculateGroupMeans.m.
    %
    %   Covers the 3 confirmed original bugs this module fixes: silent
    %   wavelength-token dropping, the delimiter/sanitization mismatch
    %   that broke high-res grouping entirely, and the ".Row" vs
    %   ".Properties.RowNames" bug that crashed the statistics stage.
    %
    %   Included in the final 256/256 clean audit run (2026-08-31).

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)

        function testLowResStyleLabelParsesCorrectly(testCase)
            config = getDefaultConfig();
            labels = {'Ctrl-PD1-50%-00h_1', 'PBM-PD2-90%-808nm-17h_1'};
            [groupIDs, warnings] = groupSamplesByCondition(labels, config);

            testCase.verifyEmpty(warnings);
            testCase.verifyEqual(groupIDs{1}, 'Ctrl-50%-00h');
            testCase.verifyEqual(groupIDs{2}, 'PBM-90%-808nm-17h');
        end

        function testWavelengthIsPreservedByDefault(testCase)
            % BUG FIX regression: the original silently dropped "808nm"
            % from the group key, which would have pooled two samples
            % differing only in wavelength into the same group. Verify
            % two labels differing ONLY in wavelength now land in
            % DIFFERENT groups.
            config = getDefaultConfig();
            labels = {'PBM-PD1-90%-808nm-17h_1', 'PBM-PD2-90%-660nm-17h_1'};
            groupIDs = groupSamplesByCondition(labels, config);

            testCase.verifyNotEqual(groupIDs{1}, groupIDs{2});
        end

        function testLegacyModeReproducesOriginalWavelengthBug(testCase)
            % config.grouping.preserveWavelength = false intentionally
            % reproduces the ORIGINAL buggy behavior, for regression
            % comparison against historical results only.
            config = getDefaultConfig();
            config.grouping.preserveWavelength = false;
            labels = {'PBM-PD1-90%-808nm-17h_1', 'PBM-PD2-90%-660nm-17h_1'};
            groupIDs = groupSamplesByCondition(labels, config);

            testCase.verifyEqual(groupIDs{1}, groupIDs{2}, ...
                'Legacy mode should reproduce the original wavelength-pooling bug exactly.');
        end

        function testHighResStyleLabelParsesCorrectly(testCase)
            % BUG FIX regression: sanitized high-res CellID-style labels
            % (underscores only, no hyphens) must still parse correctly -
            % the original's single-delimiter split silently failed here.
            % Also exercises Bug fix 4 ("Ctrl" vs "Control" terminology
            % mismatch): real high-res folder names use "Control", fused
            % directly with the replicate digit ("Control2"), not "Ctrl".
            config = getDefaultConfig();
            labels = {'ExampleCells_Control2', 'ExampleCells_PBM_2nd_PD8'};
            [groupIDs, warnings] = groupSamplesByCondition(labels, config);

            testCase.verifyEmpty(warnings);
            testCase.verifyEqual(groupIDs{1}, 'Ctrl-ExampleCells');
            testCase.verifyEqual(groupIDs{2}, 'PBM-ExampleCells');
        end

        function testFusedControlDigitTokenIsRecognized(testCase)
            % Bug fix 4 regression, isolated: "Control10" (no delimiter
            % between the word and the replicate number) must still be
            % classified as control-type via prefix matching.
            config = getDefaultConfig();
            groupIDs = groupSamplesByCondition({'ExampleCells_Control10'}, config);
            testCase.verifyEqual(groupIDs{1}, 'Ctrl-ExampleCells');
        end

        function testUnmatchedLabelIsFlaggedNotSilentlyGuessed(testCase)
            config = getDefaultConfig();
            labels = {'SomeUnrelatedLabel'};
            [groupIDs, warnings] = groupSamplesByCondition(labels, config);

            testCase.verifyEqual(groupIDs{1}, '');
            testCase.verifyNotEmpty(warnings);
        end

        function testEmptyInputHandledGracefully(testCase)
            config = getDefaultConfig();
            [groupIDs, warnings] = groupSamplesByCondition({}, config);
            testCase.verifyEmpty(groupIDs);
            testCase.verifyEmpty(warnings);
        end

        function testCalculateGroupMeansUsesPropertiesRowNames(testCase)
            % BUG FIX regression: the single highest-priority fix in the
            % whole project. Verify the produced table's group names are
            % accessible via .Properties.RowNames and that NO variable
            % literally named "Row" exists.
            dataTable = table({[1 2 3]; [4 5]}, {[10 20]; [30 40 50]}, ...
                'VariableNames', {'ORR', 'FLIRR1'}, 'RowNames', {'s1', 's2'});
            groupIDs = {'Ctrl-50%-00h', 'PBM-50%-00h'};

            [groupedTable, meanGroupedTable] = calculateGroupMeans(dataTable, groupIDs, {});

            testCase.verifyFalse(ismember('Row', groupedTable.Properties.VariableNames), ...
                'groupedTable must never contain a literal "Row" data column.');
            testCase.verifyEqual(sort(groupedTable.Properties.RowNames), ...
                sort({'Ctrl-50%-00h'; 'PBM-50%-00h'}));
            testCase.verifyEqual(meanGroupedTable{'Ctrl-50%-00h', 'ORR'}, mean([1 2 3]), 'AbsTol', 1e-9);
        end

        function testIdColumnsExcludedFromAveraging(testCase)
            % BUG FIX regression: an identifier column must never be
            % silently averaged into NaN (the original's fragile
            % '_CellIDs' substring-match bug).
            dataTable = table({[1 2]}, {{'cellA', 'cellB'}}, ...
                'VariableNames', {'ORR', 'CellIDs'}, 'RowNames', {'s1'});
            groupIDs = {'Ctrl-50%-00h'};

            [groupedTable, meanGroupedTable] = calculateGroupMeans(dataTable, groupIDs, {'CellIDs'});

            testCase.verifyFalse(ismember('CellIDs', groupedTable.Properties.VariableNames));
            testCase.verifyFalse(ismember('CellIDs', meanGroupedTable.Properties.VariableNames));
            testCase.verifyTrue(ismember('ORR', meanGroupedTable.Properties.VariableNames));
        end

    end

end
