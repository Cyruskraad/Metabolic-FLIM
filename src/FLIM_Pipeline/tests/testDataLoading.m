classdef testDataLoading < matlab.unittest.TestCase
    %TESTDATALOADING Tests for getTokenList, loadChannelImages, discoverDataset,
    %detectResolutionMode, validateInputData.
    %
    %   Uses synthetic fixtures (small in-memory TIFFs written to a temp
    %   folder) so these tests do not depend on the real project datasets
    %   being present - contrast with testScaleDetection.m and
    %   testRealDataset.m, which specifically exercise real checked-in data.
    %
    %   Included in the final 256/256 clean audit run (2026-08-31).

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)

        function testGetTokenListContracts(testCase)
            lowTokens = getTokenList('lowres');
            highTokens = getTokenList('highres');
            testCase.verifyEqual(numel(lowTokens), 9);
            testCase.verifyEqual(numel(highTokens), 5);
            testCase.verifyTrue(all(ismember(highTokens, lowTokens)), ...
                'The high-res token set must be a strict subset of the low-res set.');
        end

        function testGetTokenListRejectsUnknownMode(testCase)
            testCase.verifyError(@() getTokenList('bogus'), 'getTokenList:UnknownMode');
        end

        function testLoadChannelImagesReturnsNamedFields(testCase)
            fixtureDir = testCase.makeHighResSampleFixture();
            channelData = loadChannelImages(fixtureDir, 'highres');

            testCase.verifyTrue(isfield(channelData, 'events'));
            testCase.verifyTrue(isfield(channelData, 'iSum'));
            testCase.verifyTrue(isfield(channelData, 'aRel0'));
            testCase.verifyTrue(isfield(channelData, 'aRel1'));
            testCase.verifyTrue(isfield(channelData, 'tauAvAmp'));
        end

        function testLoadChannelImagesErrorsOnMissingToken(testCase)
            fixtureDir = testCase.makeHighResSampleFixture();
            delete(fullfile(fixtureDir, '*I_Sum*'));

            testCase.verifyError(@() loadChannelImages(fixtureDir, 'highres'), ...
                'loadChannelImages:TokenNotFound');
        end

        function testLoadChannelImagesErrorsOnAmbiguousToken(testCase)
            % A missing-vs-shifted-index bug in the original scripts is
            % exactly what this replaces: an ambiguous token match must
            % error clearly, not silently pick the first match.
            fixtureDir = testCase.makeHighResSampleFixture();
            imwrite(uint8(zeros(4)), fullfile(fixtureDir, 'sample_I_Sum.tif'));

            testCase.verifyError(@() loadChannelImages(fixtureDir, 'highres'), ...
                'loadChannelImages:AmbiguousToken');
        end

        function testDiscoverDatasetRejectsLabelMismatch(testCase)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            fixture = testCase.applyFixture(TemporaryFolderFixture);
            root = fixture.Folder;
            mkdir(fullfile(root, 'NADH', 'sampleA'));
            mkdir(fullfile(root, 'FAD', 'sampleB'));  % deliberately mismatched

            testCase.verifyError(@() discoverDataset(root), 'discoverDataset:LabelMismatch');
        end

        function testDetectResolutionModeIdentifiesHighRes(testCase)
            % Branch selection is by PIXEL SIZE, not file tokens (design
            % correction found via real execution against real data -
            % both branches' raw folders contain the same full token
            % set, so token presence cannot distinguish them - see
            % detectResolutionMode.m header). 0.4 um/px is the verified
            % real high-res value.
            modeInfo = detectResolutionMode(0.4);
            testCase.verifyEqual(modeInfo.mode, 'highres');
        end

        function testDetectResolutionModeIdentifiesLowRes(testCase)
            % 3.3333 um/px is the verified real low-res value.
            modeInfo = detectResolutionMode(10000/3000);
            testCase.verifyEqual(modeInfo.mode, 'lowres');
        end

        function testDetectResolutionModeThresholdBoundary(testCase)
            modeInfo = detectResolutionMode(0.999, 'ThresholdUm', 1.0);
            testCase.verifyEqual(modeInfo.mode, 'highres');
            modeInfo = detectResolutionMode(1.0, 'ThresholdUm', 1.0);
            testCase.verifyEqual(modeInfo.mode, 'lowres');
        end

        function testDetectResolutionModeForceOverride(testCase)
            modeInfo = detectResolutionMode(0.4, 'ForceMode', 'lowres');
            testCase.verifyEqual(modeInfo.mode, 'lowres');
            testCase.verifyEqual(modeInfo.source, 'forced');
        end

        function testValidateInputDataCatchesMissingToken(testCase)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            fixture = testCase.applyFixture(TemporaryFolderFixture);
            root = fixture.Folder;
            nadhDir = fullfile(root, 'NADH', 's1');
            fadDir  = fullfile(root, 'FAD', 's1');
            testCase.writeMinimalSample(nadhDir, 'highres');
            testCase.writeMinimalSample(fadDir, 'highres');
            delete(fullfile(fadDir, '*Events*'));

            dataset = discoverDataset(root);
            report = validateInputData(dataset, 'highres');

            testCase.verifyFalse(report.ok);
            testCase.verifyGreaterThan(numel(report.issues), 0);
        end

        function testValidateInputDataCatchesMismatchOnNonFirstToken(testCase)
            % Regression test for a confirmed bug (2026-08-30, external
            % review - "preflight dimension validation checks only one
            % required image token"): the original CHECKDIMENSIONMATCH
            % only compared TOKENS{1} ('Events') between channels - a
            % dimension mismatch on any OTHER required token (here,
            % 'I_Sum', token index 2) would have silently passed
            % preflight and only surfaced as a cryptic crash deep inside
            % processing. 'Events' itself is left matching on purpose, so
            % this test can ONLY pass if every token is actually checked.
            import matlab.unittest.fixtures.TemporaryFolderFixture
            fixture = testCase.applyFixture(TemporaryFolderFixture);
            root = fixture.Folder;
            nadhDir = fullfile(root, 'NADH', 's1');
            fadDir  = fullfile(root, 'FAD', 's1');
            testCase.writeMinimalSample(nadhDir, 'highres');
            testCase.writeMinimalSample(fadDir, 'highres');
            % Overwrite FAD's I_Sum (token 2, not 1) with a mismatched size.
            delete(fullfile(fadDir, '*I_Sum*'));
            imwrite(uint16(randi(65535, 16, 16)), fullfile(fadDir, 's1_I_Sum.tiff'));

            dataset = discoverDataset(root);
            report = validateInputData(dataset, 'highres');

            testCase.verifyFalse(report.ok);
            dimIssues = report.issues(strcmp({report.issues.channel}, 'NADH/FAD'));
            testCase.verifyGreaterThan(numel(dimIssues), 0);
            testCase.verifyTrue(any(contains({dimIssues.problem}, 'I_Sum')), ...
                'The mismatch must be attributed to the I_Sum token specifically.');
        end

        function testValidateInputDataCatchesWithinChannelDimensionMismatch(testCase)
            % Both channels contain the same wrong-sized I_Sum, so a
            % between-channel-only comparison would incorrectly pass.
            import matlab.unittest.fixtures.TemporaryFolderFixture
            fixture = testCase.applyFixture(TemporaryFolderFixture);
            root = fixture.Folder;
            nadhDir = fullfile(root, 'NADH', 's1');
            fadDir  = fullfile(root, 'FAD', 's1');
            testCase.writeMinimalSample(nadhDir, 'highres');
            testCase.writeMinimalSample(fadDir, 'highres');
            delete(fullfile(nadhDir, '*I_Sum*'));
            delete(fullfile(fadDir, '*I_Sum*'));
            imwrite(uint16(zeros(16)), fullfile(nadhDir, 's1_I_Sum.tiff'));
            imwrite(uint16(zeros(16)), fullfile(fadDir, 's1_I_Sum.tiff'));

            report = validateInputData(discoverDataset(root), 'highres');

            testCase.verifyFalse(report.ok);
            testCase.verifyTrue(any(contains({report.issues.problem}, ...
                'within NADH')) || any(contains({report.issues.problem}, 'within FAD')));
        end

        function testTokenDiscoveryRequiresAConsistentPrefixAndTiffExtension(testCase)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            fixture = testCase.applyFixture(TemporaryFolderFixture);
            root = fixture.Folder;
            nadhDir = fullfile(root, 'NADH', 's1');
            fadDir  = fullfile(root, 'FAD', 's1');
            testCase.writeMinimalSample(nadhDir, 'highres');
            testCase.writeMinimalSample(fadDir, 'highres');
            delete(fullfile(nadhDir, 's1_Events.tiff'));
            imwrite(uint16(zeros(8)), fullfile(nadhDir, 'other_Events.tiff'));
            fid = fopen(fullfile(nadhDir, 's1_Events.txt'), 'w');
            fprintf(fid, 'not an image');
            fclose(fid);

            report = validateInputData(discoverDataset(root), 'highres');

            testCase.verifyFalse(report.ok);
            testCase.verifyTrue(any(contains({report.issues.problem}, ...
                'Inconsistent file prefix')));
        end

    end

    methods
        function fixtureDir = makeHighResSampleFixture(testCase)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            fixture = testCase.applyFixture(TemporaryFolderFixture);
            fixtureDir = fullfile(fixture.Folder, 'sample');
            testCase.writeMinimalSample(fixtureDir, 'highres', 'sample');
        end

        function writeMinimalSample(~, dirPath, mode, prefix)
            if nargin < 4
                [~, prefix] = fileparts(dirPath);
            end
            if ~isfolder(dirPath)
                mkdir(dirPath);
            end
            tokens = getTokenList(mode);
            for i = 1:numel(tokens)
                % uint16 (not single/float) so plain imwrite writes a
                % standard TIFF without needing the Tiff class - these
                % tests exercise file-discovery/loading logic, not the
                % pipeline's real 32-bit-float data precision.
                imwrite(uint16(randi(65535, 8, 8)), ...
                    fullfile(dirPath, sprintf('%s_%s.tiff', prefix, tokens{i})));
            end
        end
    end

end
