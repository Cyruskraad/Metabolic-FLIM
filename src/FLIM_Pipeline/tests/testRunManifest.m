classdef testRunManifest < matlab.unittest.TestCase
    %TESTRUNMANIFEST Regression tests for durable run provenance.

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)
        function testArtifactIndexAcceptsStringAndCharacterOutputPaths(testCase)
            outDir = testCase.createTempOutputDir();
            mkdir(fullfile(outDir, 'field'));
            fclose(fopen(fullfile(outDir, 'field', 'overlay.tif'), 'w'));
            config = getDefaultConfig();
            fromChar = buildRunArtifactIndex(outDir, 'lowres', config, "field");
            fromString = buildRunArtifactIndex(string(outDir), 'lowres', config, "field");
            testCase.verifyEqual(fromString, fromChar);
            testCase.verifyTrue(any(strcmp({fromString.file}, fullfile('field', 'overlay.tif'))));
        end

        function testArtifactIndexKeepsFilesBelowASymlinkedParent(testCase)
            % dir() may report resolved folders when a parent of the output
            % root is a symbolic link (for example /tmp on macOS). The produced
            % files, including SingleCellTable.csv, must still be indexed.
            testCase.assumeTrue(isunix, 'Symbolic links are created with ln -s.');
            realParent = testCase.createTempOutputDir();
            linkParent = [tempname, '_link'];
            [status, message] = system(sprintf('ln -s "%s" "%s"', realParent, linkParent));
            testCase.assumeEqual(status, 0, message);
            testCase.addTeardown(@() system(sprintf('rm -f "%s"', linkParent)));
            outDir = fullfile(linkParent, 'run');
            mkdir(fullfile(outDir, 'field'));
            fclose(fopen(fullfile(outDir, 'SingleCellTable.csv'), 'w'));
            fclose(fopen(fullfile(outDir, 'field', 'field_CellLabels.tif'), 'w'));
            artifacts = buildRunArtifactIndex(outDir, 'lowres', getDefaultConfig(), "field");
            files = {artifacts.file};
            testCase.verifyTrue(any(strcmp(files, 'SingleCellTable.csv')));
            testCase.verifyTrue(any(strcmp(files, fullfile('field', 'field_CellLabels.tif'))));
            viaRealPath = buildRunArtifactIndex(fullfile(realParent, 'run'), 'lowres', ...
                getDefaultConfig(), "field");
            testCase.verifyEqual(sort(files), sort({viaRealPath.file}));
        end

        function testAtomicManifestRoundTripLeavesNoTemporaryFile(testCase)
            outDir = testCase.createTempOutputDir();
            manifest = struct('status', 'started', 'callback', @sin, ...
                'sequence', 1);

            saveRunManifest(outDir, manifest);

            manifestPath = fullfile(outDir, 'RunManifest.json');
            testCase.verifyTrue(isfile(manifestPath));
            decoded = jsondecode(fileread(manifestPath));
            testCase.verifyEqual(decoded.status, 'started');
            testCase.verifyEqual(decoded.callback, 'sin');
            testCase.verifyEqual(decoded.sequence, 1);
            tempEntries = dir(fullfile(outDir, 'RunManifest.json.tmp-*'));
            testCase.verifyEmpty(tempEntries, ...
                'A successful atomic replacement must not leave a temporary JSON file behind.');
        end

        function testAtomicReplacementSupersedesAStaleCompletedState(testCase)
            outDir = testCase.createTempOutputDir();
            saveRunManifest(outDir, struct('status', 'completed', 'sequence', 1));

            saveRunManifest(outDir, struct('status', 'started', 'sequence', 2));

            decoded = jsondecode(fileread(fullfile(outDir, 'RunManifest.json')));
            testCase.verifyEqual(decoded.status, 'started');
            testCase.verifyEqual(decoded.sequence, 2);
            testCase.verifyEmpty(dir(fullfile(outDir, 'RunManifest.json.tmp-*')));
        end

        function testFailedEncodePreservesPreviousCompleteManifest(testCase)
            outDir = testCase.createTempOutputDir();
            saveRunManifest(outDir, struct('status', 'completed', 'sequence', 1));

            % containers.Map is intentionally not JSON serializable.  The
            % previous valid manifest must survive an encoding failure.
            badManifest = struct('status', 'started');
            badManifest.unsupported = containers.Map({'key'}, {1});
            testCase.verifyError(@() saveRunManifest(outDir, badManifest), ...
                'saveRunManifest:JsonEncodingFailed');

            decoded = jsondecode(fileread(fullfile(outDir, 'RunManifest.json')));
            testCase.verifyEqual(decoded.status, 'completed');
            testCase.verifyEqual(decoded.sequence, 1);
            testCase.verifyEmpty(dir(fullfile(outDir, 'RunManifest.json.tmp-*')));
        end

        function testInputInventoryRecordsExactTokenFilesAndHashes(testCase)
            datasetRoot = testCase.createSyntheticHighResDataset();
            dataset = discoverDataset(datasetRoot);

            inventory = buildRunInputInventory(dataset, 'highres');

            testCase.verifyEqual(numel(inventory), 2 * numel(getTokenList('highres')));
            first = inventory(1);
            testCase.verifyEqual(first.label, 'Sample_A');
            testCase.verifyEqual(first.channel, 'NADH');
            testCase.verifyEqual(first.token, 'Events');
            testCase.verifyEqual(first.relativePath, fullfile('NADH', 'Sample_A', 'export_Events.tiff'));
            testCase.verifyGreaterThan(first.bytes, 0);
            testCase.verifyTrue(isfinite(first.modifiedTimePosixSeconds));
            testCase.verifyTrue(first.sha256Available);
            testCase.verifyMatches(first.sha256, '^[0-9a-f]{64}$');

            expectedDigest = testCase.sha256OfFile(fullfile(datasetRoot, 'NADH', ...
                'Sample_A', 'export_Events.tiff'));
            testCase.verifyEqual(first.sha256, expectedDigest, ...
                'The inventory hash must cover the exact TIFF bytes, not a filename or image summary.');
        end

        function testEnvironmentProvenanceContainsMatlabAndToolboxes(testCase)
            environment = getRunEnvironmentProvenance();

            testCase.verifyEqual(environment.matlabVersion, version);
            testCase.verifyTrue(isfield(environment, 'matlabRelease'));
            testCase.verifyTrue(isfield(environment, 'toolboxes'));
            testCase.verifyNotEmpty(environment.toolboxes);
            testCase.verifyTrue(all(isfield(environment.toolboxes, {'name', 'version', 'release'})));
        end

        function testManifestAcceptsTheActualRunProvenanceShape(testCase)
            outDir = testCase.createTempOutputDir();
            datasetRoot = testCase.createSyntheticHighResDataset();
            dataset = discoverDataset(datasetRoot);
            config = getDefaultConfig();
            config.datasetRoot = datasetRoot;

            manifest = struct( ...
                'schemaVersion', 2, ...
                'status', 'running', ...
                'completionState', 'incomplete', ...
                'startTime', string(datetime('now')), ...
                'config', config, ...
                'environment', getRunEnvironmentProvenance(), ...
                'inputInventory', buildRunInputInventory(dataset, 'highres'), ...
                'segmentationModel', resolveSegmentationModelProvenance(''));
            saveRunManifest(outDir, manifest);

            decoded = jsondecode(fileread(fullfile(outDir, 'RunManifest.json')));
            testCase.verifyEqual(decoded.status, 'running');
            testCase.verifyEqual(decoded.environment.matlabVersion, version);
            testCase.verifyEqual(numel(decoded.inputInventory), 10);
        end

        function testResolvedSegmentationModelIsRecordedAndHashed(testCase)
            depDir = testCase.createTempOutputDir();
            model = single(magic(3));
            save(fullfile(depDir, 'trained_unet_test.mat'), 'model');

            modelInfo = resolveSegmentationModelProvenance(depDir);

            testCase.verifyTrue(modelInfo.resolved);
            testCase.verifyEqual(modelInfo.path, fullfile(depDir, 'trained_unet_test.mat'));
            testCase.verifyGreaterThan(modelInfo.bytes, 0);
            testCase.verifyTrue(modelInfo.sha256Available);
            testCase.verifyMatches(modelInfo.sha256, '^[0-9a-f]{64}$');
        end

        function testSegmentationSummaryIncludesCustomAdapterIdentity(testCase)
            summary = summarizeSegmentationProvenance( ...
                ["custom-adapter"; "custom-adapter"; "ai"], ...
                [""; ""; ""], ...
                ["lab-adapter"; "lab-adapter"; ""], ...
                ["2.1"; "2.1"; ""], ...
                ["weights-7"; "weights-7"; ""], ...
                ["abc123"; "abc123"; ""]);

            custom = summary(strcmp({summary.method}, 'custom-adapter'));
            testCase.verifyEqual(custom.count, 2);
            testCase.verifyEqual(custom.adapterNames, {'lab-adapter'});
            testCase.verifyEqual(custom.adapterVersions, {'2.1'});
            testCase.verifyEqual(custom.modelIds, {'weights-7'});
            testCase.verifyEqual(custom.modelSHA256s, {'abc123'});
        end

        function testQcGeneratedRequiresThisRunAttemptAndAllArtifacts(testCase)
            outDir = testCase.createTempOutputDir();
            fclose(fopen(fullfile(outDir, 'QCReport.mat'), 'w'));
            fclose(fopen(fullfile(outDir, 'QCReport.xlsx'), 'w'));
            fclose(fopen(fullfile(outDir, 'MethodsComplianceSummary.md'), 'w'));

            state = getQcReportManifestState(outDir, false);
            testCase.verifyFalse(state.generated, ...
                'Stale QC files in a reused output root must not be reported as generated by this run.');

            state = getQcReportManifestState(outDir, true);
            testCase.verifyTrue(state.generated);
            testCase.verifyTrue(state.artifacts.qcReportMat);
            testCase.verifyTrue(state.artifacts.qcReportXlsx);
            testCase.verifyTrue(state.artifacts.methodsComplianceSummary);

            delete(fullfile(outDir, 'QCReport.xlsx'));
            state = getQcReportManifestState(outDir, true);
            testCase.verifyFalse(state.generated);
        end

        function testCaughtPipelineErrorTransitionsManifestToFailed(testCase)
            outDir = testCase.createTempOutputDir();
            manifest = struct( ...
                'status', 'running', ...
                'completionState', 'incomplete', ...
                'startTime', string(datetime('now')));
            cause = MException('testRunManifest:DeliberateFailure', ...
                'Deliberate failure used to verify provenance finalization.');

            finalized = markRunManifestFailed(outDir, manifest, cause, datetime('now'));

            decoded = jsondecode(fileread(fullfile(outDir, 'RunManifest.json')));
            testCase.verifyEqual(finalized.status, 'failed');
            testCase.verifyEqual(decoded.status, 'failed');
            testCase.verifyEqual(decoded.completionState, 'failed');
            testCase.verifyEqual(decoded.error.identifier, 'testRunManifest:DeliberateFailure');
            testCase.verifyEqual(decoded.error.message, cause.message);
            testCase.verifyTrue(isfield(decoded, 'endTime'));
            testCase.verifyGreaterThanOrEqual(decoded.durationSeconds, 0);
        end

        function testEntrypointDiscoveryFailurePersistsFailedManifest(testCase)
            datasetRoot = testCase.createTempOutputDir();
            outputRoot = testCase.createTempOutputDir();
            mkdir(fullfile(datasetRoot, 'NADH', 'OnlyInNADH'));
            mkdir(fullfile(datasetRoot, 'FAD'));

            config = getDefaultConfig();
            config.datasetRoot = datasetRoot;
            config.outputRoot = outputRoot;
            try
                pipelineDir = fileparts(fileparts(mfilename('fullpath')));
                run(fullfile(pipelineDir, 'run_flim_analysis.m'));
                testCase.assertFail('The intentionally malformed dataset must fail discovery.');
            catch ME
                testCase.verifyEqual(ME.identifier, 'discoverDataset:LabelMismatch');
            end

            decoded = jsondecode(fileread(fullfile(outputRoot, 'RunManifest.json')));
            testCase.verifyEqual(decoded.status, 'failed');
            testCase.verifyEqual(decoded.completionState, 'failed');
            testCase.verifyEqual(decoded.error.identifier, 'discoverDataset:LabelMismatch');
            testCase.verifyNotEmpty(decoded.error.message);
        end
    end

    methods (Access = private)
        function folder = createTempOutputDir(testCase)
            folder = tempname();
            mkdir(folder);
            testCase.addTeardown(@() removeIfExists(folder));
        end

        function datasetRoot = createSyntheticHighResDataset(testCase)
            datasetRoot = testCase.createTempOutputDir();
            tokens = getTokenList('highres');
            channels = {'NADH', 'FAD'};
            for c = 1:numel(channels)
                labelDir = fullfile(datasetRoot, channels{c}, 'Sample_A');
                mkdir(labelDir);
                for t = 1:numel(tokens)
                    if strcmp(tokens{t}, 'Events') && strcmp(channels{c}, 'NADH')
                        imageData = reshape(uint8([1 2 3 4]), 2, 2);
                    else
                        imageData = uint8(ones(2, 2) * (10 * c + t));
                    end
                    imwrite(imageData, fullfile(labelDir, ['export_', tokens{t}, '.tiff']));
                end
            end
        end

        function digest = sha256OfFile(~, filePath)
            digest = java.security.MessageDigest.getInstance('SHA-256');
            stream = java.io.FileInputStream(filePath);
            cleanupObj = onCleanup(@() stream.close());
            while true
                nextByte = stream.read();
                if nextByte < 0
                    break;
                end
                digest.update(typecast(uint8(nextByte), 'int8'));
            end
            digest = lower(reshape(dec2hex(typecast(digest.digest(), 'uint8'), 2).', 1, []));
        end
    end
end

function removeIfExists(folderPath)
if isfolder(folderPath)
    rmdir(folderPath, 's');
end
end
