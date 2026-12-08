classdef testPublicApi < matlab.unittest.TestCase
    %TESTPUBLICAPI Contract tests for the stable GUI-facing CLI facade.

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)
        function testCapabilitiesAdvertiseVersionedAuthoritativeFacade(testCase)
            capabilities = getFlimPipelineCapabilities();

            testCase.verifyEqual(capabilities.apiMajor, 1);
            testCase.verifyMatches(capabilities.apiVersion, '^1\.\d+\.\d+$');
            testCase.verifyEqual(capabilities.manifestSchemaVersion, 3);
            testCase.verifyTrue(capabilities.features.authoritativePreflight);
            testCase.verifyTrue(capabilities.features.authoritativeBatchRun);
            testCase.verifyTrue(capabilities.features.executionHooks);
            testCase.verifyTrue(capabilities.features.cooperativeCancellation);
            testCase.verifyTrue(capabilities.features.runLoader);
            testCase.verifyTrue(isfield(capabilities, 'dependencies'));
            toolboxNames = string({capabilities.dependencies.toolboxes.name});
            testCase.verifyTrue(ismember("Image Processing Toolbox", toolboxNames));
            testCase.verifyTrue(ismember("Statistics and Machine Learning Toolbox", toolboxNames));
            testCase.verifyFalse(ismember("Parallel Computing Toolbox", toolboxNames), ...
                'The backend must not advertise an unused toolbox as a dependency.');
            testCase.verifyEqual(capabilities.dependencies.matlabVersion, version);
            installedToolboxes = ver;
            testCase.verifyEqual([capabilities.dependencies.toolboxes.available], ...
                arrayfun(@(item) any(strcmpi({installedToolboxes.Name}, item.name)), ...
                    capabilities.dependencies.toolboxes)');
            testCase.verifyTrue(startsWith(capabilities.pipelineRoot, ...
                fileparts(fileparts(mfilename('fullpath')))));
        end

        function testPreflightUsesAuthoritativeAllSampleContractWithoutWritingOutput(testCase)
            datasetRoot = testCase.createSyntheticHighResDataset();
            outputRoot = fullfile(testCase.createTempFolder(), 'must-not-exist');
            config = getDefaultConfig();
            config.outputRoot = outputRoot;
            config.pixelSizeOverride_um = 0.4;
            config.resolutionMode = 'highres';
            config.highRes.segmentationMethod = 'classical';

            preflight = preflightFlimAnalysis(datasetRoot, config);

            testCase.verifyEqual(preflight.mode, 'highres');
            testCase.verifyEqual(preflight.scaleInfo.pixelSize_um, 0.4);
            testCase.verifyEqual(preflight.nSamples, 1);
            testCase.verifyEqual(preflight.sampleLabels, {'Sample_A'});
            testCase.verifyEqual(preflight.lifetimeUnitValidation.resolvedInputUnit, 'nanoseconds');
            testCase.verifyFalse(isfolder(outputRoot), ...
                'Read-only preflight must never create the configured output folder.');
        end

        function testLoadCompletedRunPreservesCanonicalTableAndManifest(testCase)
            outputRoot = testCase.createTempFolder();
            MainTable = table({[1 2]}, {[3 4]}, 'VariableNames', {'CellIDs', 'Metric'}); %#ok<NASGU>
            save(fullfile(outputRoot, 'MainTable.mat'), 'MainTable');
            manifest = struct( ...
                'schemaVersion', 3, ...
                'backendApiVersion', '1.0.0', ...
                'status', 'completed', ...
                'completionState', 'complete', ...
                'resolutionMode', 'lowres', ...
                'config', struct('outputRoot', outputRoot), ...
                'artifacts', struct('id', 'mainTable', 'file', 'MainTable.mat', ...
                    'variable', 'MainTable', 'required', true, 'state', 'completed'));
            saveRunManifest(outputRoot, manifest);

            [run, loadedManifest] = loadFlimRun(outputRoot);

            testCase.verifyEqual(run.status, 'completed');
            testCase.verifyEqual(run.mode, 'lowres');
            testCase.verifyEqual(run.mainTable, MainTable);
            testCase.verifyEqual(run.outputRoot, outputRoot);
            testCase.verifyEqual(loadedManifest.backendApiVersion, '1.0.0');
        end

        function testLoadRunRejectsArtifactSymlinkEscapingOutputRoot(testCase)
            outputRoot = testCase.createTempFolder();
            outsideRoot = testCase.createTempFolder();
            outsideFile = fullfile(outsideRoot, 'OutsideTable.mat');
            MainTable = table(42, 'VariableNames', {'Metric'}); %#ok<NASGU>
            save(outsideFile, 'MainTable');

            declaredFile = fullfile(outputRoot, 'DeclaredTable.mat');
            testCase.createSymlink(outsideFile, declaredFile);
            manifest = struct( ...
                'schemaVersion', 3, ...
                'status', 'completed', ...
                'artifacts', struct('id', 'mainTable', 'file', 'DeclaredTable.mat', ...
                    'variable', 'MainTable', 'required', true, 'state', 'completed'));
            saveRunManifest(outputRoot, manifest);

            testCase.verifyError(@() loadFlimRun(outputRoot), ...
                'loadFlimRun:UnsafeArtifactPath');
        end

        function testLoadRunRejectsFailedManifestByDefault(testCase)
            outputRoot = testCase.createTempFolder();
            manifest = struct('schemaVersion', 3, 'backendApiVersion', '1.0.0', ...
                'status', 'failed', 'completionState', 'failed', ...
                'error', struct('identifier', 'example:Failure', 'message', 'broken'), ...
                'artifacts', struct([]));
            saveRunManifest(outputRoot, manifest);

            testCase.verifyError(@() loadFlimRun(outputRoot), ...
                'loadFlimRun:RunNotCompleted');
        end

        function testLoadRunRejectsCorruptUnsupportedAndUnsafeManifests(testCase)
            corruptRoot = testCase.createTempFolder();
            testCase.writeText(fullfile(corruptRoot, 'RunManifest.json'), '{not-json');
            testCase.verifyError(@() loadFlimRun(corruptRoot), ...
                'loadFlimRun:InvalidManifest');

            unsupportedRoot = testCase.createTempFolder();
            saveRunManifest(unsupportedRoot, struct( ...
                'schemaVersion', 99, 'status', 'completed'));
            testCase.verifyError(@() loadFlimRun(unsupportedRoot), ...
                'loadFlimRun:UnsupportedManifestSchema');

            unsafeRoot = testCase.createTempFolder();
            saveRunManifest(unsafeRoot, struct( ...
                'schemaVersion', 3, 'status', 'completed', ...
                'artifacts', struct('id', 'mainTable', 'file', '../MainTable.mat', ...
                    'variable', 'MainTable', 'required', true, 'state', 'completed')));
            testCase.verifyError(@() loadFlimRun(unsafeRoot), ...
                'loadFlimRun:UnsafeArtifactPath');
        end

        function testLoadRunRejectsMissingDeclaredVariable(testCase)
            outputRoot = testCase.createTempFolder();
            DifferentVariable = table(1); %#ok<NASGU>
            save(fullfile(outputRoot, 'MainTable.mat'), 'DifferentVariable');
            saveRunManifest(outputRoot, struct( ...
                'schemaVersion', 3, 'status', 'completed', ...
                'artifacts', struct('id', 'mainTable', 'file', 'MainTable.mat', ...
                    'variable', 'MainTable', 'required', true, 'state', 'completed')));

            testCase.verifyError(@() loadFlimRun(outputRoot), ...
                'loadFlimRun:MissingArtifactVariable');
        end

        function testLegacyRunRequiresExplicitOptIn(testCase)
            outputRoot = testCase.createTempFolder();
            MainTable = table(1, 'VariableNames', {'Metric'}); %#ok<NASGU>
            save(fullfile(outputRoot, 'MainTable.mat'), 'MainTable');
            groupedTable = table({1}, 'VariableNames', {'Metric'}, ...
                'RowNames', {'Ctrl'}); %#ok<NASGU>
            meanGroupedTable = table(1, 'VariableNames', {'Metric'}, ...
                'RowNames', {'Ctrl'}); %#ok<NASGU>
            save(fullfile(outputRoot, 'GroupedTable.mat'), ...
                'groupedTable', 'meanGroupedTable');
            saveRunManifest(outputRoot, struct( ...
                'schemaVersion', 2, 'status', 'completed', ...
                'resolutionMode', 'lowres'));

            testCase.verifyError(@() loadFlimRun(outputRoot), ...
                'loadFlimRun:LegacyManifestNotAllowed');
            loaded = loadFlimRun(outputRoot, AllowLegacy=true);
            testCase.verifyEqual(loaded.mainTable, MainTable);
            testCase.verifyEqual(loaded.groupedTable, groupedTable);
            testCase.verifyEqual(loaded.meanGroupedTable, meanGroupedTable);
        end

        function testArtifactIndexDistinguishesDisabledFromInsufficientClassification(testCase)
            outputRoot = testCase.createTempFolder();
            config = getDefaultConfig();
            config.classification.enabled = true;
            artifacts = buildRunArtifactIndex(outputRoot, 'lowres', config);
            ids = string({artifacts.id});
            classification = artifacts(ids == "classificationReport");
            testCase.verifyEqual(classification.state, 'skipped');
            testCase.verifyEqual(classification.reason, 'insufficient-cells-or-classes');

            config.classification.enabled = false;
            artifacts = buildRunArtifactIndex(outputRoot, 'lowres', config);
            classification = artifacts(string({artifacts.id}) == "classificationReport");
            testCase.verifyEqual(classification.state, 'disabled');
            testCase.verifyEqual(classification.reason, 'disabled-by-config');
        end

        function testArtifactIndexPublishesNestedCanonicalOverlays(testCase)
            outputRoot = testCase.createTempFolder();
            sampleFolder = fullfile(outputRoot, 'Sample_A');
            mkdir(sampleFolder);
            relativeOverlay = fullfile('Sample_A', 'Sample_A_OMI_Index.tiff');
            imwrite(uint8(magic(4)), fullfile(outputRoot, relativeOverlay));

            artifacts = buildRunArtifactIndex(outputRoot, 'lowres', getDefaultConfig(), "Sample_A");
            files = string({artifacts.file});
            overlay = artifacts(files == string(relativeOverlay));

            testCase.verifyNumElements(overlay, 1);
            testCase.verifyEqual(overlay.state, 'completed');
            testCase.verifyFalse(overlay.required);
            testCase.verifyEqual(overlay.reason, '');
            testCase.verifyEqual(overlay.kind, 'overlay');
            testCase.verifyEqual(overlay.sampleLabel, 'Sample_A');
        end

        function testCallableRunnerPreservesOriginalDiscoveryError(testCase)
            datasetRoot = testCase.createTempFolder();
            mkdir(fullfile(datasetRoot, 'NADH', 'OnlyNadh'));
            mkdir(fullfile(datasetRoot, 'FAD'));
            config = getDefaultConfig();
            config.outputRoot = fullfile(testCase.createTempFolder(), 'run');

            testCase.verifyError(@() runFlimAnalysis(datasetRoot, config), ...
                'discoverDataset:LabelMismatch');

            manifest = jsondecode(fileread(fullfile(config.outputRoot, 'RunManifest.json')));
            testCase.verifyEqual(manifest.schemaVersion, 3);
            testCase.verifyEqual(manifest.backendApiVersion, getFlimPipelineCapabilities().apiVersion);
            testCase.verifyEqual(manifest.status, 'failed');
            testCase.verifyEqual(manifest.error.identifier, 'discoverDataset:LabelMismatch');
            testCase.verifyTrue(isfield(manifest, 'artifacts'));
            testCase.verifyMatches(manifest.sourceProvenance.sourceTreeSHA256, ...
                '^[0-9a-f]{64}$');
            testCase.verifyGreaterThan(manifest.sourceProvenance.sourceFileCount, 0);
        end

        function testSourceTreeFingerprintIsStableAndContentSensitive(testCase)
            sourceRoot = testCase.createTempFolder();
            mkdir(fullfile(sourceRoot, 'functions'));
            testCase.writeText(fullfile(sourceRoot, 'entry.m'), 'function entry; x = 1; end');
            testCase.writeText(fullfile(sourceRoot, 'functions', 'worker.m'), ...
                'function worker; y = 2; end');

            first = computeBackendSourceFingerprint(sourceRoot);
            second = computeBackendSourceFingerprint(sourceRoot);
            testCase.verifyEqual(second, first);
            testCase.verifyMatches(first.sha256, '^[0-9a-f]{64}$');
            testCase.verifyEqual(first.fileCount, 2);

            testCase.writeText(fullfile(sourceRoot, 'functions', 'worker.m'), ...
                'function worker; y = 3; end');
            changed = computeBackendSourceFingerprint(sourceRoot);
            testCase.verifyNotEqual(changed.sha256, first.sha256);
        end

        function testCooperativeCancelBeforePreflightWritesPartialManifest(testCase)
            datasetRoot = testCase.createTempFolder();
            mkdir(fullfile(datasetRoot, 'NADH', 'OnlyNadh'));
            mkdir(fullfile(datasetRoot, 'FAD'));
            config = getDefaultConfig();
            config.outputRoot = fullfile(testCase.createTempFolder(), 'cancelled-run');
            hooks = struct('CancelFcn', @(checkpoint) ...
                strcmp(checkpoint.name, 'beforePreflight'));

            result = runFlimAnalysis(datasetRoot, config, 'Hooks', hooks);

            testCase.verifyEqual(result.status, 'cancelled');
            testCase.verifyTrue(result.cancelled);
            manifest = jsondecode(fileread(fullfile(config.outputRoot, 'RunManifest.json')));
            testCase.verifyEqual(manifest.schemaVersion, 3);
            testCase.verifyEqual(manifest.status, 'cancelled');
            testCase.verifyEqual(manifest.completionState, 'partial');
            testCase.verifyEqual(manifest.cancellation.checkpoint, 'beforePreflight');
            testCase.verifyEqual(manifest.cancellation.completedSampleCount, 0);
            testCase.verifyFalse(isfile(fullfile(config.outputRoot, 'MainTable.mat')));
            testCase.verifyFalse(isfile(fullfile(config.outputRoot, 'StatisticalResults.mat')));
        end

        function testCancelAfterCompletedSamplePersistsOnlyPartialRawArtifacts(testCase)
            datasetRoot = testCase.createSyntheticHighResDataset();
            config = getDefaultConfig();
            config.outputRoot = fullfile(testCase.createTempFolder(), 'cancelled-after-sample');
            config.pixelSizeOverride_um = 0.4;
            config.resolutionMode = 'highres';
            config.highRes.segmentationMethod = 'classical';
            config.highRes.minCellArea_px = 1;
            config.output.saveOverlays = false;
            config.output.saveFigures = false;
            hooks = struct('CancelFcn', @(checkpoint) ...
                startsWith(checkpoint.name, 'afterSample:'));
            pathBefore = path;

            result = runFlimAnalysis(datasetRoot, config, 'Hooks', hooks);

            testCase.verifyEqual(path, pathBefore, ...
                'The callable facade must restore the exact incoming MATLAB path.');
            testCase.verifyEqual(result.status, 'cancelled');
            testCase.verifyEqual(result.completedSampleLabels, {'Sample_A'});
            testCase.verifyTrue(isfile(fullfile(config.outputRoot, 'CellNetworkTable.mat')));
            testCase.verifyTrue(isfile(fullfile(config.outputRoot, 'ImageToCellMap.mat')));
            testCase.verifyFalse(isfile(fullfile(config.outputRoot, 'GroupAssignments.mat')));
            testCase.verifyFalse(isfile(fullfile(config.outputRoot, 'StatisticalResults.mat')));
            manifest = jsondecode(fileread(fullfile(config.outputRoot, 'RunManifest.json')));
            testCase.verifyEqual(manifest.status, 'cancelled');
            testCase.verifyEqual(manifest.cancellation.completedSampleCount, 1);
            testCase.verifyEqual(manifest.cancellation.completedSampleLabels, {'Sample_A'});
            artifactIDs = string({manifest.artifacts.id});
            rawArtifact = manifest.artifacts(artifactIDs == "cellNetworkTable");
            groupArtifact = manifest.artifacts(artifactIDs == "groupAssignments");
            testCase.verifyEqual(rawArtifact.state, 'completed');
            testCase.verifyEqual(groupArtifact.state, 'skipped');
        end
    end

    methods (Access = private)
        function folder = createTempFolder(testCase)
            folder = tempname();
            mkdir(folder);
            testCase.addTeardown(@() removeIfExists(folder));
        end

        function datasetRoot = createSyntheticHighResDataset(testCase)
            datasetRoot = testCase.createTempFolder();
            tokens = getTokenList('highres');
            channels = {'NADH', 'FAD'};
            for c = 1:numel(channels)
                labelDir = fullfile(datasetRoot, channels{c}, 'Sample_A');
                mkdir(labelDir);
                for t = 1:numel(tokens)
                    if contains(tokens{t}, 'tau')
                        imageData = uint16(ones(8, 8) * 2);
                    else
                        imageData = uint16(ones(8, 8) * (100 + 10 * c + t));
                    end
                    imwrite(imageData, fullfile(labelDir, ['export_', tokens{t}, '.tiff']));
                end
            end
        end

        function writeText(~, filePath, contents)
            fileId = fopen(filePath, 'w');
            if fileId == -1
                error('testPublicApi:CannotWriteFixture', 'Cannot write %s.', filePath);
            end
            cleaner = onCleanup(@() fclose(fileId)); %#ok<NASGU>
            fwrite(fileId, contents, 'char');
        end

        function createSymlink(testCase, targetPath, linkPath)
            linkFile = javaObject('java.io.File', linkPath);
            targetFile = javaObject('java.io.File', targetPath);
            javaMethod('createSymbolicLink', 'java.nio.file.Files', ...
                linkFile.toPath(), targetFile.toPath(), ...
                javaArray('java.nio.file.attribute.FileAttribute', 0));
            testCase.addTeardown(@() delete(linkPath));
        end
    end
end

function removeIfExists(folderPath)
if isfolder(folderPath)
    rmdir(folderPath, 's');
end
end
