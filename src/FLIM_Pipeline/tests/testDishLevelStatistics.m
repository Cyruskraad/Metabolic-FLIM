classdef testDishLevelStatistics < matlab.unittest.TestCase
    %TESTDISHLEVELSTATISTICS Contracts for dish-level contrasts (the dish as
    %the unit of treatment assignment) and their wiring through the config,
    %the per-cell table and the acquisition-aware statistics table.

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)
        function testDishMeanTestMatchesTTestOnDishMeans(testCase)
            rng(21);
            [values, acq, dish, trt] = simulateDishes([0 0.3 1.0 1.4], 5, 4, 0.2);
            r = runDishLevelContrast(values, acq, dish, trt);
            testCase.verifyEqual(r.status, 'ok');
            testCase.verifyEqual([r.nDishesControl, r.nDishesTreatment], [2 2]);
            testCase.verifyEqual([r.nFieldsControl, r.nFieldsTreatment], [10 10]);
            % Independent reference: field medians -> dish means -> ttest2.
            dm = referenceDishMeans(values, acq, dish);
            [~, p, ci] = ttest2(dm(3:4), dm(1:2));
            testCase.verifyEqual(r.dishEstimate, mean(dm(3:4)) - mean(dm(1:2)), 'AbsTol', 1e-12);
            testCase.verifyEqual(r.dishP, p, 'AbsTol', 1e-12);
            testCase.verifyEqual(r.dishCI, reshape(ci, 1, []), 'AbsTol', 1e-12);
            testCase.verifyEqual(r.dishDF, 2);
            testCase.verifyEqual(r.nestedStatus, 'ok');
            testCase.verifyEqual(r.nestedEstimate, r.dishEstimate, 'AbsTol', 0.05);
        end

        function testSingleDishInAnArmIsNotTested(testCase)
            rng(22);
            [values, acq, dish, trt] = simulateDishes([0 1.0 1.4], 4, 3, 0.2);  % one control dish
            r = runDishLevelContrast(values, acq, dish, trt);
            testCase.verifyEqual(r.status, 'single_dish_in_arm');
            testCase.verifyTrue(isnan(r.dishP));
            testCase.verifyTrue(all(isnan(r.dishCI)));
            testCase.verifyTrue(isfinite(r.dishEstimate), 'The descriptive difference is still reported.');
            testCase.verifyEqual(r.nestedStatus, 'not_run');
        end

        function testDishSpanningBothArmsIsRejected(testCase)
            values = (1:8)';
            acq = ["a1"; "a1"; "a2"; "a2"; "a3"; "a3"; "a4"; "a4"];
            dish = ["D1"; "D1"; "D1"; "D1"; "D2"; "D2"; "D2"; "D2"];
            trt = logical([0; 0; 1; 1; 1; 1; 1; 1]);
            testCase.verifyError(@() runDishLevelContrast(values, acq, dish, trt), 'runDishLevelContrast:MixedDish');
        end

        function testAcquisitionInTwoDishesIsRejected(testCase)
            values = (1:4)';
            acq = ["a1"; "a1"; "a2"; "a2"];
            dish = ["D1"; "D2"; "D3"; "D3"];
            trt = logical([0; 0; 1; 1]);
            testCase.verifyError(@() runDishLevelContrast(values, acq, dish, trt), ...
                'runDishLevelContrast:AcquisitionInSeveralDishes');
        end

        function testNestedModelFlagsZeroDishVariance(testCase)
            % Field effects of +-1 inside every dish make all dish means of an
            % arm identical, so REML puts the dish variance at zero and the
            % nested model falls back to the field-level answer.
            values = []; acq = strings(0, 1); dish = strings(0, 1); trt = false(0, 1);
            fieldEffect = [-1 1 -1 1];
            for d = 1:4
                for f = 1:4
                    v = (d > 2) * 0.5 + fieldEffect(f) + [-0.01; 0; 0.01];
                    values = [values; v]; %#ok<AGROW>
                    acq = [acq; repmat("D" + d + "F" + f, 3, 1)]; %#ok<AGROW>
                    dish = [dish; repmat("D" + d, 3, 1)]; %#ok<AGROW>
                    trt = [trt; repmat(d > 2, 3, 1)]; %#ok<AGROW>
                end
            end
            r = runDishLevelContrast(values, acq, dish, trt);
            testCase.verifyEqual(r.nestedStatus, 'ok');
            testCase.verifyTrue(r.nestedDishVarianceAtBoundary);
            testCase.verifyGreaterThan(r.nestedDF, r.dishDF, ...
                'At the boundary the nested model borrows field-level degrees of freedom.');
        end

        function testDishIDsComeFromLabelsWithinGroup(testCase)
            config = getDefaultConfig();
            config.stats.acquisitionAware.dishPattern = '(1st|2nd|3rd|4th)';
            labels = ["Control_2nd PD_40 MHz_1"; "Control_4th PD2_80 MHz_3"; "HUVEC_Control7"; "PBM_2nd PD_40 MHz_1"];
            t = table([1; 2; 3; 4], labels, 'VariableNames', {'X', 'ImageLabel'});
            cells = buildAcquisitionAwareCellTable('highres', t, ["Ctrl-90"; "Ctrl-90"; "Ctrl-90"; "PBM-90"], {'X'}, config);
            testCase.verifyEqual(cells.DishID, ["Ctrl-90/2nd"; "Ctrl-90/4th"; "Ctrl-90/unlabelled"; "PBM-90/2nd"]);
            config.stats.acquisitionAware.dishPattern = '';
            cells = buildAcquisitionAwareCellTable('highres', t, ["Ctrl-90"; "Ctrl-90"; "Ctrl-90"; "PBM-90"], {'X'}, config);
            testCase.verifyFalse(ismember('DishID', cells.Properties.VariableNames));
        end

        function testLowResDishTokenFromNumberedLabel(testCase)
            config = getDefaultConfig();
            config.stats.acquisitionAware.dishPattern = 'PD\s*(\d+)';
            t = table({[1 2]; [3 4]}, {{'a1', 'a2'}; {'b1', 'b2'}}, 'VariableNames', {'ORR', 'CellIDs'}, ...
                'RowNames', {'Ctrl-PD1-50%-00h_3', 'PBM-PD3-50%-00h_1'});
            cells = buildAcquisitionAwareCellTable('lowres', t, {'Ctrl-50', 'PBM-50'}, {'ORR'}, config);
            testCase.verifyEqual(cells.DishID, ["Ctrl-50/1"; "Ctrl-50/1"; "PBM-50/3"; "PBM-50/3"]);
        end

        function testStatisticsTableAddsDishColumnsOnlyWithDishIDs(testCase)
            rng(23);
            config = getDefaultConfig();
            config.stats.multipleComparisonCorrection = 'benjamini-hochberg';
            config.stats.acquisitionAware.bootstrapIterations = 100;
            [v, a, d, t] = simulateDishes([0 0.2 0.8 1.1], 5, 6, 0.3);
            g = repmat("Ctrl-50%-00h", numel(v), 1);
            g(t) = "PBM-50%-00h";
            cells = table(g, a, v, 'VariableNames', {'GroupID', 'AcquisitionID', 'ORR'});
            legacy = runAcquisitionAwareStatistics(cells, {'ORR'}, config);
            testCase.verifyFalse(ismember('DishP', legacy.Properties.VariableNames));
            cells.DishID = g + "/" + d;
            withDish = runAcquisitionAwareStatistics(cells, {'ORR'}, config);
            testCase.verifyEqual(withDish.DishStatus, "ok");
            testCase.verifyEqual([withDish.NDishesControl, withDish.NDishesTreatment], [2 2]);
            testCase.verifyTrue(withDish.DishPAdjusted >= withDish.DishP - 1e-12);
            % The acquisition-level columns are identical with and without dish IDs.
            shared = legacy.Properties.VariableNames;
            testCase.verifyEqual(withDish(:, shared), legacy);
        end

        function testPatternMatchingNoLabelWarns(testCase)
            config = getDefaultConfig();
            config.stats.acquisitionAware.dishPattern = 'Dish(\d+)';
            t = table([1; 2], ["Ctrl_1"; "PBM_1"], 'VariableNames', {'X', 'ImageLabel'});
            testCase.verifyWarning(@() buildAcquisitionAwareCellTable('highres', t, ["C"; "P"], {'X'}, config), ...
                'buildAcquisitionAwareCellTable:DishPatternMatchedNothing');
        end

        function testInvalidDishPatternIsRejected(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            testCase.verifyWarningFree(@() validateConfiguration(config));
            config.stats.acquisitionAware.dishPattern = '(1st|2nd|3rd|4th)';
            testCase.verifyWarningFree(@() validateConfiguration(config));
            config.stats.acquisitionAware.dishPattern = '(unclosed';
            testCase.verifyError(@() validateConfiguration(config), 'validateConfiguration:InvalidDishPattern');
        end
    end
end

function [values, acq, dish, trt] = simulateDishes(dishMeans, fieldsPerDish, cellsPerField, fieldSD)
% Dishes 1..k; the first numel(dishMeans)-2 are control when three dishes
% are given (one control dish), otherwise the first half are control.
nDish = numel(dishMeans);
if nDish == 3
    isTrtDish = [false true true];
else
    isTrtDish = (1:nDish) > nDish / 2;
end
values = []; acq = strings(0, 1); dish = strings(0, 1); trt = false(0, 1);
for k = 1:nDish
    for f = 1:fieldsPerDish
        fieldMean = dishMeans(k) + fieldSD * randn;
        v = fieldMean + 0.1 * randn(cellsPerField, 1);
        values = [values; v]; %#ok<AGROW>
        acq = [acq; repmat("D" + k + "F" + f, cellsPerField, 1)]; %#ok<AGROW>
        dish = [dish; repmat("D" + k, cellsPerField, 1)]; %#ok<AGROW>
        trt = [trt; repmat(isTrtDish(k), cellsPerField, 1)]; %#ok<AGROW>
    end
end
end

function dm = referenceDishMeans(values, acq, dish)
ud = unique(dish, 'stable');
dm = zeros(1, numel(ud));
for k = 1:numel(ud)
    fields = unique(acq(dish == ud(k)), 'stable');
    med = arrayfun(@(f) median(values(acq == f)), fields);
    dm(k) = mean(med);
end
end
