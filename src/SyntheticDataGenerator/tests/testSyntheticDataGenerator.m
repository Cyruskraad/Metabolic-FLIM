classdef testSyntheticDataGenerator < matlab.unittest.TestCase
    %TESTSYNTHETICDATAGENERATOR Tests for the standalone synthetic FLIM
    %dataset generator (SyntheticDataGenerator/).
    %
    %   Covers the generator's own contract in isolation (folder/token
    %   completeness, TIFF tag round-trip, value-range sanity,
    %   reproducibility) without requiring FLIM_Pipeline to be present,
    %   plus one optional test that calls SELFCHECKAGAINSTPIPELINE and is
    %   skipped (not failed) if FLIM_Pipeline isn't found alongside this
    %   tool - mirroring FLIM_Pipeline's own tests/testRealDataset.m
    %   "skip if absent" convention for environment-dependent checks.

    methods (TestClassSetup)
        function addPaths(testCase)
            import matlab.unittest.fixtures.PathFixture
            toolDir = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(PathFixture(fullfile(toolDir, 'src')));
            testCase.applyFixture(PathFixture(fullfile(toolDir, 'config')));
        end
    end

    methods (Test)

        function testHistoricalSyntheticOrrIsNotComparedToCurrentRatio(testCase)
            root = tempname();
            mkdir(fullfile(root, 'GroundTruth'));
            mkdir(fullfile(root, 'PipelineOutput'));
            testCase.addTeardown(@() rmdir(root, 's'));
            config = getSyntheticConfig('lowres');
            config.effect = rmfield(config.effect, 'orrConvention');
            samples = struct('label', {'Control', 'PBM'}, 'condition', {'Control', 'Treated'}, 'numCells', {1, 1});
            save(fullfile(root, 'GroundTruth', 'ground_truth.mat'), 'config', 'samples');
            MainTable = table({.4; .5}, {[.7]; [1]}, {[1]; [1]}, {[1]; [1]}, ...
                'VariableNames', {'ORR', 'ORR_0', 'NADH_MetInd', 'OMI_Index'}, ...
                'RowNames', {'Control', 'PBM'});
            save(fullfile(root, 'PipelineOutput', 'MainTable.mat'), 'MainTable');
            report = evaluatePipelineOutput(root, fullfile(root, 'PipelineOutput'));
            index = find(strcmp({report.checks.name}, 'ORR'), 1);
            testCase.verifyEqual(report.checks(index).verdict, 'SKIP');
            testCase.verifyTrue(contains(report.checks(index).notes, 'Historical synthetic'));
            % Even with a current target marker, a legacy output table must
            % not be interpreted as current ORR values.
            config.effect.orrConvention = 'NAD(P)H/FAD';
            save(fullfile(root, 'GroundTruth', 'ground_truth.mat'), 'config', 'samples');
            report = evaluatePipelineOutput(root, fullfile(root, 'PipelineOutput'));
            index = find(strcmp({report.checks.name}, 'ORR'), 1);
            testCase.verifyEqual(report.checks(index).verdict, 'SKIP');
        end

        function testRequiredTokensOnlyWhenExtrasDisabled(testCase)
            config = testCase.smallConfig('highres');
            config.includeExtraAcquisitionTokens = false;
            summary = generateSyntheticDataset(config);

            label = summary.samples(1).label;
            maskPath = fullfile(config.outputRoot, summary.samples(1).cellMaskRelativePath);
            testCase.assertTrue(isfile(maskPath));
            testCase.verifyEqual(double(max(imread(maskPath), [], 'all')), summary.samples(1).numCells);
            nadhDir = fullfile(config.outputRoot, 'RawData', 'NADH', label);
            files = dir(fullfile(nadhDir, '*.tiff'));
            testCase.verifyEqual(numel(files), 5, ...
                'High-res with extras disabled must write exactly the 5 required tokens.');
        end

        function testFullSupersetWhenExtrasEnabled(testCase)
            config = testCase.smallConfig('lowres');
            config.includeExtraAcquisitionTokens = true;
            summary = generateSyntheticDataset(config);

            label = summary.samples(1).label;
            nadhDir = fullfile(config.outputRoot, 'RawData', 'NADH', label);
            fadDir = fullfile(config.outputRoot, 'RawData', 'FAD', label);
            testCase.verifyEqual(numel(dir(fullfile(nadhDir, '*.tiff'))), 18);
            testCase.verifyEqual(numel(dir(fullfile(fadDir, '*.tiff'))), 18);
        end

        function testPixelSizeTagRoundTrips(testCase)
            config = testCase.smallConfig('highres');
            summary = generateSyntheticDataset(config);

            label = summary.samples(1).label;
            eventsFile = dir(fullfile(config.outputRoot, 'RawData', 'NADH', label, '*_Events.tiff'));
            testCase.assertNotEmpty(eventsFile);
            info = imfinfo(fullfile(eventsFile(1).folder, eventsFile(1).name));

            % Same conversion FLIM_Pipeline's detectSpatialScale.m uses,
            % duplicated here deliberately (this generator is standalone -
            % see README.md) rather than depending on FLIM_Pipeline just
            % to check its own TIFF-writing contract.
            pixelsPerCm = info.XResolution;
            pixelSize_um = (1 / pixelsPerCm) * 1 * 1e4; % ResolutionUnit=Centimeter -> cmPerUnit=1
            testCase.verifyEqual(pixelSize_um, config.pixelSize_um, 'RelTol', 1e-6);
            testCase.verifyEqual(info.BitsPerSample, 32);
            testCase.verifyEqual(info.Width, config.imageSize_px(2));
            testCase.verifyEqual(info.Height, config.imageSize_px(1));
        end

        function testValueRangesAreSane(testCase)
            config = testCase.smallConfig('lowres');
            summary = generateSyntheticDataset(config);

            label = summary.samples(1).label;
            nadhDir = fullfile(config.outputRoot, 'RawData', 'NADH', label);
            events = imread(fullfile(nadhDir, sprintf('%s_Events.tiff', label)));
            aRel0 = imread(fullfile(nadhDir, sprintf('%s_A_rel(0).tiff', label)));
            aRel1 = imread(fullfile(nadhDir, sprintf('%s_A_rel(1).tiff', label)));

            testCase.verifyGreaterThanOrEqual(min(events(:)), 0);
            testCase.verifyEqual(double(aRel0) + double(aRel1), ones(size(aRel0)), 'AbsTol', 1e-4);
        end

        function testInjectedOutlierFractionsAreApproximatelyRight(testCase)
            config = testCase.smallConfig('lowres');
            config.numCellsRange = [40, 40]; % large fixed N so rounding noise is small
            config.qcOutlier.xi2FailFraction = 0.10;
            config.qcOutlier.xi2WarnFraction = 0.10;
            config.qcOutlier.lowPhotonFraction = 0.10;
            summary = generateSyntheticDataset(config);

            actualNumCells = summary.samples(1).numCells;
            truth = summary.samples(1).nadhCellTruth;
            nFail = sum(strcmp(truth.xi2Band, 'fail'));
            nWarn = sum(strcmp(truth.xi2Band, 'warn'));
            nLow  = sum(truth.eventBase < 100);

            testCase.verifyEqual(nFail, round(0.10 * actualNumCells));
            testCase.verifyEqual(nWarn, round(0.10 * actualNumCells));
            testCase.verifyEqual(nLow,  round(0.10 * actualNumCells));
        end

        function testSameSeedReproducesIdenticalOutput(testCase)
            config = testCase.smallConfig('highres');
            config.numReplicatesPerCondition = 1;

            config1 = config;
            config1.outputRoot = fullfile(config.outputRoot, 'run1');
            summary1 = generateSyntheticDataset(config1);

            config2 = config;
            config2.outputRoot = fullfile(config.outputRoot, 'run2');
            summary2 = generateSyntheticDataset(config2);

            label = summary1.samples(1).label;
            events1 = imread(fullfile(config1.outputRoot, 'RawData', 'NADH', label, sprintf('%s_Events.tiff', label)));
            events2 = imread(fullfile(config2.outputRoot, 'RawData', 'NADH', label, sprintf('%s_Events.tiff', label)));
            testCase.verifyEqual(events1, events2);
        end

        function testSelfCheckAgainstRealPipelineIfPresent(testCase)
            toolDir = fileparts(fileparts(mfilename('fullpath')));
            projectDataDir = fileparts(toolDir);
            flimPipelineDir = fullfile(projectDataDir, 'FLIM_Pipeline');
            testCase.assumeTrue(isfolder(fullfile(flimPipelineDir, 'functions')), ...
                'FLIM_Pipeline not found alongside this tool - skipping integration check.');

            config = testCase.smallConfig('highres');
            summary = generateSyntheticDataset(config); %#ok<NASGU>

            report = selfCheckAgainstPipeline(fullfile(config.outputRoot, 'RawData'), 'highres', flimPipelineDir);
            testCase.verifyTrue(report.ok);
            testCase.verifyTrue(report.branchMatchesExpected);
            testCase.verifyTrue(report.validationOk);
        end

        function testEvaluatePipelineOutputIfPresent(testCase)
            % End-to-end: generate a tiny dataset, run the REAL
            % FLIM_Pipeline against it, then run the evaluator against
            % that real output - the closest thing to a full integration
            % test this repo has. Skipped (not failed) if FLIM_Pipeline
            % isn't present, same convention as the self-check test above.
            toolDir = fileparts(fileparts(mfilename('fullpath')));
            projectDataDir = fileparts(toolDir);
            flimPipelineDir = fullfile(projectDataDir, 'FLIM_Pipeline');
            testCase.assumeTrue(isfolder(fullfile(flimPipelineDir, 'functions')), ...
                'FLIM_Pipeline not found alongside this tool - skipping integration check.');

            genConfig = testCase.smallConfig('lowres');
            genConfig.numCellsRange = [10, 12];
            % The low-res classical segmentation fallback's preprocessing
            % (imdiffuseest) requires at least a 64x64 image - smallConfig's
            % default 60x60 is fine for every other test (which don't run
            % real segmentation) but too small here.
            genConfig.imageSize_px = [80, 80];
            generateSyntheticDataset(genConfig);

            addpath(genpath(fullfile(flimPipelineDir, 'functions')));
            origDir = pwd();
            cleanupObj = onCleanup(@() cd(origDir)); %#ok<NASGU>
            cd(flimPipelineDir);

            % Variable names datasetRoot/config are read directly by the
            % run_flim_analysis SCRIPT below (executed in this method's
            % workspace) - deliberately NOT named the same as genConfig
            % above, which is this generator's own (differently-shaped)
            % config struct.
            datasetRoot = fullfile(genConfig.outputRoot, 'RawData'); %#ok<NASGU>
            config = getDefaultConfig();
            config.qc.enabled = true;
            config.outputRoot = fullfile(genConfig.outputRoot, 'PipelineOutput');

            run_flim_analysis

            evalReport = evaluatePipelineOutput(genConfig.outputRoot, config.outputRoot);
            testCase.verifyNotEmpty(evalReport.checks);
            testCase.verifyTrue(ismember(evalReport.overallVerdict, {'PASS', 'WARN', 'FAIL'}));

            evaluationDir = fullfile(genConfig.outputRoot, 'Evaluation');
            writeEvaluationReport(evalReport, evaluationDir);
            testCase.verifyTrue(isfile(fullfile(evaluationDir, 'EVALUATION_REPORT.md')));
            testCase.verifyTrue(isfile(fullfile(evaluationDir, 'evaluation_results.json')));
        end

        function testSkippedSyntheticChecksCannotProducePass(testCase)
            checks = struct('verdict', {'PASS', 'SKIP'});
            testCase.verifyEqual(determineSyntheticEvaluationVerdict(checks), 'WARN');
        end

        function testSyntheticVerdictPrecedence(testCase)
            testCase.verifyEqual(determineSyntheticEvaluationVerdict( ...
                struct('verdict', {'PASS', 'PASS'})), 'PASS');
            testCase.verifyEqual(determineSyntheticEvaluationVerdict( ...
                struct('verdict', {'PASS', 'WARN'})), 'WARN');
            testCase.verifyEqual(determineSyntheticEvaluationVerdict( ...
                struct('verdict', {'SKIP', 'FAIL'})), 'FAIL');
        end

    end

    methods
        function config = smallConfig(testCase, branch)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            fixture = testCase.applyFixture(TemporaryFolderFixture);

            config = getSyntheticConfig(branch);
            config.imageSize_px = [60, 60];
            config.numCellsRange = [4, 6];
            config.cellDiameterRange_um = config.cellDiameterRange_um / 4;
            config.numReplicatesPerCondition = 1;
            config.outputRoot = fixture.Folder;
        end
    end

end
