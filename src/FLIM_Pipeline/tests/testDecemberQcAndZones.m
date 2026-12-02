classdef testDecemberQcAndZones < matlab.unittest.TestCase
    %TESTDECEMBERQCANDZONES Zone partitions, channel registration, label-mask
    %persistence, instance-preserving low-resolution packaging, ratio-of-sums
    %ORR, border flags and the low-resolution QC-exclusion regression.

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)
        function testIndependentZonesMatchHistoricalFormula(testCase)
            [cellMask, nucleiMask] = elongatedCell();
            config = getDefaultConfig();
            zones = buildIntracellularZones(cellMask, nucleiMask, 0.4, config);
            w = round(3 / 0.4);
            cyto = cellMask & ~nucleiMask;
            testCase.verifyEqual(zones.perinuclearMask, (bwdist(nucleiMask) <= w) & cyto);
            testCase.verifyEqual(zones.peripheralMask, (bwdist(~cellMask) <= w) & cyto);
            testCase.verifyGreaterThan(nnz(zones.overlapMask), 0);
        end

        function testExclusiveZonesAreDisjointSubsets(testCase)
            [cellMask, nucleiMask] = elongatedCell();
            config = getDefaultConfig();
            independent = buildIntracellularZones(cellMask, nucleiMask, 0.4, config);
            config.highRes.zonePartition = 'exclusive';
            exclusive = buildIntracellularZones(cellMask, nucleiMask, 0.4, config);
            testCase.verifyEqual(nnz(exclusive.perinuclearMask & exclusive.peripheralMask), 0);
            testCase.verifyTrue(all(~exclusive.perinuclearMask | independent.perinuclearMask, 'all'));
            testCase.verifyTrue(all(~exclusive.peripheralMask | independent.peripheralMask, 'all'));
            dN = bwdist(nucleiMask);
            dB = bwdist(~cellMask);
            kept = exclusive.perinuclearMask & independent.overlapMask;
            testCase.verifyTrue(all(dN(kept) < dB(kept)));
            zs = analyzeZonalMetabolism(ones(size(cellMask)), ones(size(cellMask)), ...
                ones(size(cellMask)), ones(size(cellMask)), ones(size(cellMask)), ...
                ones(size(cellMask)), cellMask, nucleiMask, 0.4, config);
            testCase.verifyEqual(zs.overlapPixelCount, 0);
            testCase.verifyTrue(zs.hasNonOverlappingPairedSupport);
        end

        function testInvalidZonePartitionIsRejected(testCase)
            config = getDefaultConfig();
            config.highRes.zonePartition = 'nearest';
            testCase.verifyError(@() buildIntracellularZones(true(5), false(5), 0.4, config), ...
                'buildIntracellularZones:InvalidPartition');
        end

        function testRegistrationRecoversKnownShifts(testCase)
            rng(7);
            base = imgaussfilt(rand(160) * 100, 2.5) + 20;
            [X, Y] = meshgrid(1:160);
            for shift = [0.25, 0.5, 1, 2]
                moved = interp2(X, Y, base, X - shift, Y + shift / 2, 'cubic', NaN);
                moved = poissrnd(max(moved, 0) * 5) / 5;
                reg = estimateChannelRegistration(base, moved);
                testCase.verifyEqual(reg.dx_px, shift, 'AbsTol', 0.1);
                testCase.verifyEqual(reg.dy_px, -shift / 2, 'AbsTol', 0.1);
                testCase.verifyGreaterThan(reg.peakCorrelation, 0.5);
            end
        end

        function testRegistrationRowRespectsDisableAndTolerance(testCase)
            config = getDefaultConfig();
            img = imgaussfilt(rand(64) * 50, 2);
            channel = struct('iSum', img);
            row = buildChannelRegistrationRow("s", channel, channel, 0.4, config);
            testCase.verifyTrue(row.RegistrationConsistent);
            testCase.verifyEqual(row.ShiftMagnitude_px, 0, 'AbsTol', 1e-9);
            rng(8);
            noise = struct('iSum', rand(64));
            weak = buildChannelRegistrationRow("s", channel, noise, 0.4, config);
            testCase.verifyFalse(weak.Determined);
            testCase.verifyFalse(weak.RegistrationConsistent);
            testCase.verifyEqual(weak.Status, "undetermined_low_correlation");
            config.registration.estimate = false;
            testCase.verifyEmpty(buildChannelRegistrationRow("s", channel, channel, 0.4, config));
        end

        function testLabelMasksRoundTripWithScale(testCase)
            folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            labels = zeros(40, 30, 'uint16');
            labels(5:15, 5:12) = 1;
            labels(20:35, 10:25) = 300;
            seg = struct('instanceLabels', double(labels), 'nucleiMask', labels == 1, ...
                'cytoplasmMask', labels == 300, 'mitoMask', labels > 0);
            written = saveSegmentationLabelMasks(folder, 'Sample A', seg, 'highres', 0.4);
            testCase.verifyEqual(numel(written), 4);
            stem = matlab.lang.makeValidName('Sample A');
            readBack = imread(fullfile(folder, stem, [stem '_CellLabels.tif']));
            testCase.verifyClass(readBack, 'uint16');
            testCase.verifyEqual(readBack, labels);
            info = imfinfo(fullfile(folder, stem, [stem '_CellLabels.tif']));
            testCase.verifyEqual(1e4 / info.XResolution, 0.4, 'RelTol', 1e-6);
            sidecar = jsondecode(fileread(fullfile(folder, stem, [stem '_LabelMasks.json'])));
            testCase.verifyEqual(sidecar.instanceCount, 300);
            testCase.verifyEqual(numel(sidecar.files), 4);
            seg2 = struct('labeledMask', double(labels));
            saveSegmentationLabelMasks(folder, 'Low', seg2, 'lowres', 3.3);
            raw = fileread(fullfile(folder, 'Low', 'Low_LabelMasks.json'));
            testCase.verifyTrue(contains(raw, '"files": ['), 'files must be a JSON array');
        end

        function testPreserveInstancesKeepsTouchingCellsApart(testCase)
            raw = zeros(30, 40);
            raw(10:20, 5:19) = 1;
            raw(10:20, 20:34) = 2;   % touches instance 1 along a full column
            config = getDefaultConfig();
            seg = config.lowRes;
            seg.minCellArea_px = 10;
            seg.minCellIntensity_au = 0;
            seg.enableWatershedSplit = false;
            intensity = 500 * ones(size(raw));
            legacy = filterAndPackageLowResSegmentation(raw, intensity, intensity, 'img', 3.333, seg);
            seg.preserveSegmenterInstances = true;
            preserved = filterAndPackageLowResSegmentation(raw, intensity, intensity, 'img', 3.333, seg);
            testCase.verifyEqual(legacy.numCells, 1);
            testCase.verifyEqual(preserved.numCells, 2);
            testCase.verifyEqual(sort(double(preserved.areas_px)), [165 165]);
        end

        function testRatioOfSumsAndBorderFlags(testCase)
            seg = struct('labeledMask', [1 1 0 0; 0 0 0 0; 0 0 2 2; 0 0 2 0], 'numCells', 2, ...
                'areas_px', [2 3], 'eccentricity', [0 0], 'circularity', [1 1], ...
                'cellIDs', {{'c1', 'c2'}});
            n = [1 3 0 0; 0 0 0 0; 0 0 2 2; 0 0 4 0];
            f = [1 1 0 0; 0 0 0 0; 0 0 1 1; 0 0 2 0];
            ch = @(i) struct('iSum', i, 'aRel0', ones(4), 'aRel1', ones(4), 'tauAvInt', ones(4), ...
                'tauAvAmp', ones(4), 'tau1', ones(4), 'tau2', ones(4), 'xi2', ones(4));
            row = computeLowResMetrics(ch(n), ch(f), seg, getDefaultConfig());
            testCase.verifyEqual(row.ORR, [2, 2], 'AbsTol', 1e-12);              % mean of pixel ratios
            testCase.verifyEqual(row.ORR_RatioOfSums, [2, 2], 'AbsTol', 1e-12);
            n2 = n; n2(1, 2) = 9;
            row2 = computeLowResMetrics(ch(n2), ch(f), seg, getDefaultConfig());
            testCase.verifyEqual(row2.ORR(1), 5, 'AbsTol', 1e-12);               % (1 + 9) / 2
            testCase.verifyEqual(row2.ORR_RatioOfSums(1), 5, 'AbsTol', 1e-12);   % 10 / 2
            f2 = f; f2(1, 1) = 4;
            row3 = computeLowResMetrics(ch(n), ch(f2), seg, getDefaultConfig());
            testCase.verifyEqual(row3.ORR(1), (0.25 + 3) / 2, 'AbsTol', 1e-12);
            testCase.verifyEqual(row3.ORR_RatioOfSums(1), 4 / 5, 'AbsTol', 1e-12);
            testCase.verifyEqual(row.TouchesImageBorder, [true, true]);
        end

        function testLowResQcExclusionWithProvenanceColumns(testCase)
            % Regression for the real-data crash: per-sample provenance text
            % must not be treated as a per-cell vector.
            fields = {'ORR', 'CellNumber', 'CellIDs', 'SegmentationMethodUsed', ...
                'SegmentationFallbackReason', 'SegmentationAdapterName', ...
                'SegmentationAdapterVersion', 'SegmentationModelId', 'SegmentationModelSHA256'};
            values = {[0.1, 0.2, 0.3], 3, {{'c1', 'c2', 'c3'}}, 'ai', '', ...
                'builtin-lowres-cellpose', '1.0.0', 'cellpose:cyto', ''};
            row = table('Size', [1, numel(fields)], 'VariableTypes', repmat({'cell'}, 1, numel(fields)), ...
                'VariableNames', fields, 'RowNames', {'s1'});
            for k = 1:numel(fields)
                v = values{k};
                if iscell(v), v = v{1}; end
                row{1, fields{k}} = {v};
            end
            [filtered, details] = applyQcExclusions(row, 'lowres', struct('flagVector', logical([0; 1; 0])));
            testCase.verifyEqual(filtered.ORR{1}, [0.1, 0.3]);
            testCase.verifyEqual(filtered.SegmentationAdapterName{1}, 'builtin-lowres-cellpose');
            testCase.verifyEqual(details.nCellsExcluded, 1);
        end
    end
end

function [cellMask, nucleiMask] = elongatedCell()
[X, Y] = meshgrid(1:120, 1:60);
cellMask = ((X - 60) / 55) .^ 2 + ((Y - 30) / 18) .^ 2 <= 1;
nucleiMask = ((X - 45) / 12) .^ 2 + ((Y - 30) / 9) .^ 2 <= 1;
end
