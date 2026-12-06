classdef testAcquisitionAwareStatistics < matlab.unittest.TestCase
    %TESTACQUISITIONAWARESTATISTICS Contracts for the cell-in-acquisition
    %contrast and its orchestration over comparison pairs.

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)
        function testRecoversKnownEffectAndIcc(testCase)
            rng(11);
            [values, acq, trt] = simulate(40, 60, 0.5, 1.0);
            r = runAcquisitionAwareContrast(values, acq, trt, struct('bootstrapIterations', 500));
            testCase.verifyEqual(r.status, 'ok');
            % Between-field SD 0.71 with 20 fields per arm gives SE ~0.22.
            testCase.verifyLessThan(abs(r.lmmEstimate - 1.0), 3 * r.lmmSE);
            testCase.verifyEqual(r.lmmSE, sqrt(0.5) * sqrt(2 / 20), 'RelTol', 0.5);
            testCase.verifyEqual(r.icc, 0.5, 'AbsTol', 0.25);
            testCase.verifyLessThan(r.lmmP, 0.01);
            testCase.verifyGreaterThan(r.designEffect, 10);
            testCase.verifyEqual(r.nAcqControl, 20);
            testCase.verifyEqual(r.nAcqTreatment, 20);
            testCase.verifyLessThan(r.clusterBootstrapCI(1), r.acqMedianDifference);
            testCase.verifyGreaterThan(r.clusterBootstrapCI(2), r.acqMedianDifference);
        end

        function testClusteredNullIsNotOverconfident(testCase)
            % With a strong field effect and no treatment effect, the
            % pooled-cell test is usually "significant"; the mixed model
            % should reject at about the nominal rate. 60 replicates keep
            % the test fast; the registered simulation uses 2,000.
            rng(5);
            nRep = 60;
            rejectLmm = 0;
            rejectCell = 0;
            for k = 1:nRep
                [values, acq, trt] = simulate(12, 100, 0.5, 0);
                r = runAcquisitionAwareContrast(values, acq, trt, struct('bootstrapIterations', 100));
                rejectLmm = rejectLmm + (r.lmmP < 0.05);
                rejectCell = rejectCell + (ranksum(values(trt), values(~trt)) < 0.05);
            end
            testCase.verifyLessThanOrEqual(rejectLmm / nRep, 0.15);
            testCase.verifyGreaterThan(rejectCell / nRep, 0.5);
        end

        function testNearPerfectFitWarningIsRecordedNotPrinted(testCase)
            % An endpoint with no spread within fields (here 0 in every
            % control cell and 1 in every treated cell) makes fitlme warn of
            % a nearly perfect fit and a singular matrix. The warnings go into
            % the result's message, not the command window.
            values = [0 0 0 0 1 1 1 1]';
            acq = [1 1 2 2 3 3 4 4]';
            trt = logical([0 0 0 0 1 1 1 1]');
            printed = evalc(['r = runAcquisitionAwareContrast(values, acq, trt, ' ...
                'struct(''bootstrapIterations'', 100));']);
            testCase.verifyEmpty(strtrim(printed));
            testCase.verifySubstring(r.message, 'fitlme warning:');
            testCase.verifySubstring(r.message, 'nearly perfect fit');
        end

        function testConstantEndpointIsReportedNotFitted(testCase)
            % An all-false availability flag made fitlme fail with an
            % internal error ("Unrecognized function or variable 'mp'").
            acq = [1 1 2 2 3 3 4 4]';
            trt = logical([0 0 0 0 1 1 1 1]');
            r = runAcquisitionAwareContrast(zeros(8, 1), acq, trt, struct('bootstrapIterations', 100));
            testCase.verifyEqual(r.status, 'constant');
            testCase.verifySubstring(r.message, 'All 8 values equal 0');
            testCase.verifyTrue(isnan(r.lmmEstimate));
            d = runDishLevelContrast(zeros(8, 1), acq, [1 1 2 2 3 3 4 4]', trt);
            testCase.verifyEqual(d.nestedStatus, 'constant');
            e = runAcquisitionAwareContrast(NaN(8, 1), acq, trt, struct('bootstrapIterations', 100));
            testCase.verifyEqual(e.status, 'no_data');
        end

        function testRejectsAcquisitionSpanningConditions(testCase)
            values = (1:6)';
            acq = ["a"; "a"; "b"; "b"; "c"; "c"];
            trt = logical([0; 1; 0; 0; 1; 1]);
            testCase.verifyError(@() runAcquisitionAwareContrast(values, acq, trt), ...
                'runAcquisitionAwareContrast:MixedAcquisition');
        end

        function testInsufficientAcquisitionsAreReportedNotFitted(testCase)
            values = randn(30, 1);
            acq = [repmat("a", 15, 1); repmat("b", 10, 1); repmat("c", 5, 1)];
            trt = [false(15, 1); true(15, 1)];
            r = runAcquisitionAwareContrast(values, acq, trt);
            testCase.verifyEqual(r.status, 'insufficient_acquisitions');
            testCase.verifyTrue(isnan(r.lmmP));
        end

        function testNonFiniteValuesAreIgnored(testCase)
            rng(2);
            [values, acq, trt] = simulate(8, 30, 0.2, 0.5);
            values(1:5) = NaN;
            values(6) = Inf;
            r = runAcquisitionAwareContrast(values, acq, trt, struct('bootstrapIterations', 200));
            testCase.verifyEqual(r.nCellsControl + r.nCellsTreatment, numel(values) - 6);
        end

        function testBlockingFactorIsUsedOnlyWhenItVaries(testCase)
            rng(9);
            [values, acq, trt] = simulate(16, 40, 0.3, 0.4);
            acqIndex = double(extractAfter(acq, "f"));
            block = 40 + 40 * double(mod(acqIndex, 2) == 0);
            values = values + 0.8 * (block == 80);
            r = runAcquisitionAwareContrast(values, acq, trt, ...
                struct('blockValues', block, 'bootstrapIterations', 200));
            testCase.verifyTrue(r.blockUsed);
            testCase.verifyEqual(r.blockLevels, "40;80");
            r2 = runAcquisitionAwareContrast(values, acq, trt, ...
                struct('blockValues', 40 * ones(size(values)), 'bootstrapIterations', 200));
            testCase.verifyFalse(r2.blockUsed);
        end

        function testOrchestratorPairsGroupsAndAdjusts(testCase)
            rng(4);
            config = getDefaultConfig();
            config.stats.multipleComparisonCorrection = 'benjamini-hochberg';
            config.stats.acquisitionAware.bootstrapIterations = 200;
            parts = {};
            for s = ["50%-00h", "90%-00h"]
                [v, a, t] = simulate(10, 25, 0.3, 0.6);
                g = repmat("Ctrl-" + s, numel(v), 1);
                g(t) = "PBM-" + s;
                parts{end+1} = table(g, s + "_" + a, v, 2 * v, ...
                    'VariableNames', {'GroupID', 'AcquisitionID', 'ORR', 'NMI'}); %#ok<AGROW>
            end
            cells = vertcat(parts{:});
            out = runAcquisitionAwareStatistics(cells, {'ORR', 'NMI', 'Missing'}, config);
            testCase.verifyEqual(height(out), 4);
            testCase.verifyEqual(sort(unique(out.Variable)), ["NMI"; "ORR"]);
            testCase.verifyTrue(all(out.LmmPAdjusted >= out.LmmP - 1e-12));
            testCase.verifyEqual(unique(out.CorrectionMethod), "benjamini-hochberg");
        end

        function testLowResLongTableExpandsPerCellVectors(testCase)
            config = getDefaultConfig();
            t = table({[1 2 3]; [4 5]}, {{'a1', 'a2', 'a3'}; {'b1', 'b2'}}, ...
                'VariableNames', {'ORR', 'CellIDs'}, 'RowNames', {'Ctrl-x_40 MHz_1', 'PBM-x_80 MHz_1'});
            cells = buildAcquisitionAwareCellTable('lowres', t, {'Ctrl-x', 'PBM-x'}, {'ORR'}, config);
            testCase.verifyEqual(height(cells), 5);
            testCase.verifyEqual(cells.ORR, (1:5)');
            testCase.verifyEqual(cells.AcquisitionID(4), "PBM-x_80 MHz_1");
            testCase.verifyEqual(cells.BlockValue, [40; 40; 40; 80; 80]);
        end
    end
end

function [values, acq, trt] = simulate(nAcq, cellsPerAcq, icc, effect)
values = [];
acq = strings(0, 1);
trt = false(0, 1);
for a = 1:nAcq
    isTrt = a > nAcq / 2;
    v = sqrt(icc) * randn + sqrt(1 - icc) * randn(cellsPerAcq, 1) + effect * isTrt;
    values = [values; v]; %#ok<AGROW>
    acq = [acq; repmat("f" + a, cellsPerAcq, 1)]; %#ok<AGROW>
    trt = [trt; repmat(isTrt, cellsPerAcq, 1)]; %#ok<AGROW>
end
end
