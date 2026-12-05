classdef testSyntheticExamples < matlab.unittest.TestCase
    %TESTSYNTHETICEXAMPLES Contract of the synthetic example datasets.
    %   Folder layout, tokens, calibration, lifetime unit, cell density,
    %   reference masks, known values and byte-identical regeneration.

    properties (Constant)
        ToolDir = fileparts(fileparts(mfilename('fullpath')))
    end

    properties
        OutRoot
    end

    methods (TestClassSetup)
        function addPaths(testCase)
            addpath(fullfile(testCase.ToolDir, 'src'), fullfile(testCase.ToolDir, 'config'), testCase.ToolDir);
        end
    end

    methods (TestMethodSetup)
        function makeTemp(testCase)
            testCase.OutRoot = tempname;
            mkdir(testCase.OutRoot);
            testCase.addTeardown(@() rmdir(testCase.OutRoot, 's'));
        end
    end

    methods (Test)
        function testHighResContract(testCase)
            s = generate_example_datasets(testCase.OutRoot, 'example', {'highres'});
            root = fullfile(testCase.OutRoot, 'Synthetic_HighRes', 'RawData');
            testCase.verifyEqual(height(s.highres.fields), 4);
            label = char(s.highres.fields.fieldLabel(1));
            for c = {'NADH', 'FAD'}
                files = dir(fullfile(root, c{1}, label, '*.tiff'));
                testCase.verifyNumElements(files, 9);
            end
            info = imfinfo(fullfile(root, 'NADH', label, [label '_tau_Av_Amp.tiff']));
            testCase.verifyEqual([info.Height info.Width], [200 200]);
            testCase.verifyEqual(info.XResolution, 25000, 'AbsTol', 1e-6);  % pixels/cm = 0.4 um
            testCase.verifyEqual(info.ResolutionUnit, 'Centimeter');
            testCase.verifySubstring(info.Software, 'SyntheticDataGenerator');
            tau = imread(fullfile(root, 'NADH', label, [label '_tau_Av_Amp.tiff']));
            testCase.verifyLessThan(median(tau(:)), 1e-8, 'Lifetimes are stored in seconds.');
            testCase.verifyGreaterThan(median(tau(:)), 1e-10);
            cells = s.highres.cells;
            testCase.verifyTrue(all(cells.nucleusArea_px > 0 & cells.mitoArea_px > 0));
            testCase.verifyTrue(any(cells.touchesEdge), 'One field has an edge-truncated cell.');
            perField = splitapply(@numel, cells.cellLabel, findgroups(cells.fieldLabel));
            testCase.verifyEqual(perField(:)', [2 2 2 2]);
        end

        function testLowResContractAndDensity(testCase)
            s = generate_example_datasets(testCase.OutRoot, 'example', {'lowres'});
            root = fullfile(testCase.OutRoot, 'Synthetic_LargeFOV', 'RawData');
            label = char(s.lowres.fields.fieldLabel(1));
            info = imfinfo(fullfile(root, 'FAD', label, [label '_Events.tiff']));
            testCase.verifyEqual([info.Height info.Width], [300 300]);
            testCase.verifyEqual(info.XResolution, 3000, 'AbsTol', 1e-6);   % 3.333 um/pixel
            counts = s.lowres.fields.nCells;
            testCase.verifyTrue(all(counts >= 100 & counts <= 160));
            testCase.verifyTrue(any(s.lowres.cells.lowPhotonInjected));
            testCase.verifyTrue(any(s.lowres.cells.xi2FailInjected));
        end

        function testReferenceMasksMatchKnownAreas(testCase)
            s = generate_example_datasets(testCase.OutRoot, 'example', {'highres'});
            cells = s.highres.cells;
            label = char(cells.fieldLabel(1));
            maskDir = fullfile(testCase.OutRoot, 'Synthetic_HighRes', 'GroundTruth', 'Masks');
            labels = imread(fullfile(maskDir, [label '_CellLabels.tif']));
            mito = imread(fullfile(maskDir, [label '_MitoMask.tif'])) > 0;
            sub = cells(cells.fieldLabel == string(label), :);
            for i = 1:height(sub)
                testCase.verifyEqual(nnz(labels == sub.cellLabel(i)), sub.area_px(i));
                testCase.verifyEqual(nnz(mito & labels == sub.cellLabel(i)), sub.mitoArea_px(i));
                cc = bwconncomp(mito & labels == sub.cellLabel(i), 8);
                testCase.verifyEqual(cc.NumObjects, sub.mitoFragments(i), ...
                    'Each placed tube is one 8-connected fragment.');
            end
        end

        function testSameSeedIsByteIdentical(testCase)
            a = fullfile(testCase.OutRoot, 'a'); b = fullfile(testCase.OutRoot, 'b');
            generate_example_datasets(a, 'example', {'highres'});
            generate_example_datasets(b, 'example', {'highres'});
            ja = jsondecode(fileread(fullfile(a, 'Synthetic_HighRes', 'GroundTruth', 'ground_truth.json')));
            jb = jsondecode(fileread(fullfile(b, 'Synthetic_HighRes', 'GroundTruth', 'ground_truth.json')));
            testCase.verifyEqual({ja.files.sha256}, {jb.files.sha256});
        end

        function testSignalSweepKeepsGeometryAndTruth(testCase)
            s = generate_example_datasets(testCase.OutRoot, 'signalSweep', {'lowres'});
            cells = s.lowres.cells;
            [g, labels] = findgroups(cells.fieldLabel);
            testCase.verifyNumElements(labels, 4);
            first = cells(g == 1, :);
            for k = 2:4
                other = cells(g == k, :);
                testCase.verifyEqual(other.area_px, first.area_px);
                testCase.verifyEqual(other.nadhTauAvAmpCell_ns, first.nadhTauAvAmpCell_ns, 'AbsTol', 1e-12);
            end
            testCase.verifyEqual(unique(cells.photonScale)', [0.1 0.25 0.5 1]);
        end

        function testDishDesignLayout(testCase)
            config = getSyntheticExampleConfig('lowres', 'dishDesign');
            arms = string({config.fields.arm});
            testCase.verifyEqual(sum(arms == "Control"), 8);
            testCase.verifyEqual(sum(arms == "PBM"), 8);
            testCase.verifyEqual(numel(unique([config.fields(arms == "PBM").dish])), 4);
            testCase.verifyEqual(sum(cellfun(@(v) any(v ~= 0), {config.fields.fadShift})), 1);
            testCase.verifyEqual(config.designedDifference_ns, 0.05);
        end

        function testAcceptanceCriteriaAreDeclared(testCase)
            c = syntheticAcceptanceCriteria();
            testCase.verifyEqual(c.matchingIoU, 0.5);
            testCase.verifyEqual(c.B1_lowresOverlap.minF1, 0.90);
            testCase.verifyEqual(c.C1_lowresClassical.maxMedianAbsError_ns, 0.03);
            testCase.verifyEqual(c.H_statistics.designedDifference_ns, 0.05);
        end
    end
end
