classdef testSegmentationFallback < matlab.unittest.TestCase
    %TESTSEGMENTATIONFALLBACK Tests for the classical (non-AI) segmentation
    %fallback and the pluggable custom-segmentation-model architecture
    %(2026-08-30).
    %
    %   Covers: (a) the classical Otsu+morphology fallback produces a
    %   valid mask on synthetic data without touching Cellpose/U-Net, (b)
    %   COMPUTEHIGHRESMETRICS.m's capability-aware graceful degradation -
    %   a segmentation result missing 'mito'/'nucleus' produces NaN-flagged
    %   (never misleadingly zero) output for the affected metrics instead
    %   of crashing, (c) VALIDATECONFIGURATION.m rejects invalid
    %   segmentationMethod/segmentationFcn values for both branches.
    %
    %   Synthetic data only - no real Cellpose/U-Net dependency required,
    %   so these tests run fast and do not need real project datasets.

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)

        %% Classical fallback - low-res

        function testClassicalPreservesNarrowBackgroundGap(testCase)
            % Two separated objects with a two-pixel background corridor.
            % Neither a filled hole nor a touching-cell watershed problem.
            img = zeros(100);
            img(31:48, 31:44) = 500;
            img(31:48, 47:60) = 500;
            cfg = getDefaultConfig();
            cfg.lowRes.segmentationMethod = 'classical';
            result = segmentLowResCells(img, 'adjacent', 10/3, cfg);
            testCase.verifyEqual(result.numCells, 2);
            L = result.labeledMask;
            testCase.verifyTrue(all(L(40,[37 53]) > 0));
            testCase.verifyNotEqual(L(40,37), L(40,53));
            testCase.verifyFalse(any(L(:,45:46), 'all'));
        end

        function testLowResClassicalProducesValidMask(testCase)
            rng(1);
            img = zeros(80, 80);
            img(15:30, 15:30) = 200;   % one bright "cell" blob
            img(50:65, 50:65) = 180;   % a second blob
            img = img + 5 * randn(80, 80);

            config = getDefaultConfig();
            result = segmentLowResCellsClassical(img, 'synthTest', 1.0, config);

            testCase.verifyEqual(result.capabilities, {'cell'});
            testCase.verifyTrue(isfield(result, 'labeledMask'));
            testCase.verifyEqual(size(result.labeledMask), size(img));
            testCase.verifyGreaterThanOrEqual(result.numCells, 0);
        end

        function testLowResSegmentationMethodClassicalRoutesCorrectly(testCase)
            % segmentLowResCells.m with segmentationMethod='classical' must
            % not touch Cellpose at all - verified by forcing the method
            % and confirming a clean run with capabilities={'cell'}.
            rng(2);
            img = zeros(80, 80);
            img(20:40, 20:40) = 200;
            img = img + 5 * randn(80, 80);

            config = getDefaultConfig();
            config.lowRes.segmentationMethod = 'classical';
            result = segmentLowResCells(img, 'synthTest2', 1.0, config);

            testCase.verifyEqual(result.capabilities, {'cell'});
        end

        %% Custom segmentationFcn contract - high-res

        function testCommonAdapterContextExposesBothBranchesAndScale(testCase)
            config = getDefaultConfig();
            nadh = struct('events', ones(12), 'iSum', 2 .* ones(12));
            fad = struct('events', 3 .* ones(12), 'iSum', 4 .* ones(12));

            context = buildSegmentationAdapterContext('highres', 'sample-A', ...
                0.4, nadh, fad, config.highRes);

            testCase.verifyEqual(context.apiVersion, '1.0');
            testCase.verifyEqual(context.mode, 'highres');
            testCase.verifyEqual(context.sampleLabel, 'sample-A');
            testCase.verifyEqual(context.pixelSize_um, 0.4);
            testCase.verifyEqual(context.segmentationImage, nadh.events);
            testCase.verifyEqual(context.images.nadh, nadh);
            testCase.verifyEqual(context.images.fad, fad);
            testCase.verifyEqual(context.options, config.highRes.segmentationOptions);
            testCase.verifyEqual(context.coordinateFrame, ...
                'post-pipeline-crop input pixels');
        end

        function testLowResAdapterDerivesGeometryFromInstanceLabels(testCase)
            config = getDefaultConfig();
            nadh = struct('events', ones(20));
            fad = struct('events', ones(20));
            context = buildSegmentationAdapterContext('lowres', 'low-A', ...
                3.333333333, nadh, fad, config.lowRes);
            raw = validLowAdapterResult(context);

            result = normalizeSegmentationAdapterResult(raw, context);

            testCase.verifyEqual(result.numCells, 2);
            testCase.verifyEqual(unique(result.labeledMask(:))', [0 1 2]);
            testCase.verifyEqual(result.areas_px, [20 20]);
            testCase.verifyEqual(result.cellIDs, {'low-A_cell1', 'low-A_cell2'});
            testCase.verifyEqual(size(result.overlay), [20 20 3]);
            testCase.verifyEqual(result.segmentationMethodUsed, 'custom-adapter');
            testCase.verifyEqual(result.provenance.adapterName, 'unit-test-low');
        end

        function testHighResAdjacentAdapterInstancesRemainSeparate(testCase)
            config = getDefaultConfig();
            config.highRes.segmentationAdapter = @adjacentHighAdapter;
            labelDir = makeSyntheticHighResLabelDir(testCase);

            [rows, segResult] = processHighResSample(labelDir, 'adjacent', 1.0, config);

            testCase.verifyEqual(numel(rows), 2, ...
                'Adjacent instance labels must not be merged by binary connected components.');
            testCase.verifyEqual(unique(segResult.instanceLabels(:))', [0 1 2]);
            testCase.verifyEqual([rows.CellArea_um2], [20 20]);
            testCase.verifyEqual(string({rows.SegmentationAdapterName}), ...
                ["unit-test-high" "unit-test-high"]);
        end

        function testAdapterRejectsSemanticMaskOutsideCellInstances(testCase)
            config = getDefaultConfig();
            nadh = struct('events', ones(20));
            fad = struct('events', ones(20));
            context = buildSegmentationAdapterContext('highres', 'high-A', ...
                0.4, nadh, fad, config.highRes);
            raw = adjacentHighAdapter(context);
            raw.capabilities = {'cell', 'nucleus'};
            raw.nucleiMask = false(20);
            raw.nucleiMask(1, 1) = true;

            testCase.verifyError(@() normalizeSegmentationAdapterResult(raw, context), ...
                'normalizeSegmentationAdapterResult:MaskOutsideCell');
        end

        function testAdapterRequiresCompleteProvenance(testCase)
            config = getDefaultConfig();
            nadh = struct('events', ones(20));
            fad = struct('events', ones(20));
            context = buildSegmentationAdapterContext('lowres', 'low-A', ...
                3.333333333, nadh, fad, config.lowRes);
            raw = validLowAdapterResult(context);
            raw.provenance = rmfield(raw.provenance, 'modelId');

            testCase.verifyError(@() normalizeSegmentationAdapterResult(raw, context), ...
                'normalizeSegmentationAdapterResult:MissingProvenanceField');
        end

        function testAdapterAllowsEmptyModelIdentityForModelFreeMethod(testCase)
            config = getDefaultConfig();
            nadh = struct('events', ones(20));
            fad = struct('events', ones(20));
            context = buildSegmentationAdapterContext('lowres', 'low-A', ...
                3.333333333, nadh, fad, config.lowRes);
            raw = validLowAdapterResult(context);
            raw.provenance.modelId = '';
            raw.provenance.modelPath = '';
            raw.provenance.modelSHA256 = '';

            result = normalizeSegmentationAdapterResult(raw, context);

            testCase.verifyEmpty(result.provenance.modelId);
        end

        function testConfigurationRejectsBothAdapterApis(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.lowRes.segmentationAdapter = @validLowAdapterResult;
            config.lowRes.segmentationFcn = @(varargin) struct();

            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:ConflictingSegmentationCallbacks');
        end

        function testCommonHighResAdapterDoesNotRequireUnetDependency(testCase)
            config = getDefaultConfig();
            config.highRes.segmentationAdapter = @adjacentHighAdapter;

            testCase.verifyEqual(resolveHighResSegmentationDependency(config, tempdir), '');
        end

        function testBuiltinHighResProvenanceUsesResolvedModelFingerprint(testCase)
            config = getDefaultConfig();
            config.segmentationModelProvenance = struct( ...
                'resolved', true, ...
                'path', '/validated/models/trained_unet_enhanced_1.mat', ...
                'sha256', repmat('a', 1, 64));

            provenance = buildBuiltinSegmentationProvenance('highres', 'ai', config);

            testCase.verifyEqual(provenance.adapterName, 'builtin-highres-unet');
            testCase.verifyEqual(provenance.modelId, 'trained_unet_enhanced_1.mat');
            testCase.verifyEqual(provenance.modelPath, ...
                '/validated/models/trained_unet_enhanced_1.mat');
            testCase.verifyEqual(provenance.modelSHA256, repmat('a', 1, 64));
        end

        function testBuiltinClassicalProcessPersistsAdapterIdentity(testCase)
            config = getDefaultConfig();
            config.highRes.segmentationMethod = 'classical';
            labelDir = makeSyntheticHighResLabelDir(testCase);

            [rows, segResult] = processHighResSample(labelDir, 'classical', 1.0, config);

            testCase.verifyEqual(segResult.provenance.adapterName, ...
                'builtin-highres-classical');
            if ~isempty(rows)
                testCase.verifyEqual(unique(string({rows.SegmentationAdapterName})), ...
                    "builtin-highres-classical");
            end
        end

        function testDocumentedExampleAdaptersSatisfyPublicContract(testCase)
            pipelineDir = fileparts(fileparts(mfilename('fullpath')));
            examplesDir = fullfile(pipelineDir, 'examples');
            addpath(examplesDir);
            cleanupPath = onCleanup(@() rmpath(examplesDir)); %#ok<NASGU>

            image = zeros(40);
            image(5:14, 5:14) = 100;
            image(24:34, 24:34) = 120;
            nadh = struct('events', image);
            fad = struct('events', image);
            config = getDefaultConfig();

            lowContext = buildSegmentationAdapterContext('lowres', 'example-low', ...
                3.333333333, nadh, fad, config.lowRes);
            low = normalizeSegmentationAdapterResult( ...
                customLowResSegmentationAdapter(lowContext), lowContext);

            highContext = buildSegmentationAdapterContext('highres', 'example-high', ...
                0.4, nadh, fad, config.highRes);
            high = normalizeSegmentationAdapterResult( ...
                customHighResSegmentationAdapter(highContext), highContext);

            testCase.verifyEqual(low.numCells, 2);
            testCase.verifyEqual(max(high.instanceLabels(:)), 2);
            testCase.verifyEqual(high.capabilities, {'cell'});
        end

        function testProcessHighResSampleRejectsMissingCapabilities(testCase)
            config = getDefaultConfig();
            config.highRes.segmentationFcn = @stubMissingCapabilities;
            labelDir = makeSyntheticHighResLabelDir(testCase);

            testCase.verifyError(@() processHighResSample(labelDir, 'synth', 1.0, config), ...
                'validateSegmentationResult:MissingCapabilities');
        end

        function testLowResContractRejectsMismatchedCellCount(testCase)
            result = makeValidLowResSegmentationResult([20, 20]);
            result.numCells = 2;

            testCase.verifyError(@() validateSegmentationResult( ...
                result, 'lowres', [20, 20]), ...
                'validateSegmentationResult:InconsistentCellCount');
        end

        function testLowResContractRejectsFractionalLabels(testCase)
            result = makeValidLowResSegmentationResult([20, 20]);
            result.labeledMask(8, 8) = 1.5;

            testCase.verifyError(@() validateSegmentationResult( ...
                result, 'lowres', [20, 20]), ...
                'validateSegmentationResult:InvalidLabelMask');
        end

        function testHighResContractRejectsWrongMaskSize(testCase)
            result = makeValidHighResSegmentationResult([20, 20]);
            result.mitoMask = false(19, 20);

            testCase.verifyError(@() validateSegmentationResult( ...
                result, 'highres', [20, 20]), ...
                'validateSegmentationResult:MaskSizeMismatch');
        end

        function testHighResContractRejectsUnknownCapability(testCase)
            result = makeValidHighResSegmentationResult([20, 20]);
            result.capabilities{end+1} = 'unknown-mask-class';

            testCase.verifyError(@() validateSegmentationResult( ...
                result, 'highres', [20, 20]), ...
                'validateSegmentationResult:InvalidCapabilities');
        end

        function testHighResContractRequiresDeclaredMask(testCase)
            result = makeValidHighResSegmentationResult([20, 20]);
            result = rmfield(result, 'nucleiMask');

            testCase.verifyError(@() validateSegmentationResult( ...
                result, 'highres', [20, 20]), ...
                'validateSegmentationResult:MissingField');
        end

        function testComputeHighResMetricsDegradesGracefullyWithoutMitoOrNucleus(testCase)
            % A capability set of just {'cell'} (e.g. the classical
            % fallback, or a bare-bones custom model) must produce
            % NaN-flagged mito/zonal columns, not a crash and not a
            % misleading zero.
            sz = [40, 40];
            [nadh, fad] = makeSyntheticChannelStructs(sz);
            cellMask = false(sz);
            cellMask(5:35, 5:35) = true;
            nucleiMask = false(sz);   % capability absent - must stay unused
            mitoMask = false(sz);     % capability absent - must stay unused
            cytoplasmMask = false(sz);

            config = getDefaultConfig();
            wholeImageFormulas = makeWholeImageFormulas(nadh, fad);
            row = computeHighResMetrics(nadh, fad, cellMask, nucleiMask, mitoMask, ...
                cytoplasmMask, 'cell1', 'synth', 1.0, config, {'cell'}, wholeImageFormulas);

            testCase.verifyFalse(row.MitoDataAvailable);
            testCase.verifyFalse(row.ZonalDataAvailable);
            testCase.verifyTrue(isnan(row.MitoNetworkLength_um));
            testCase.verifyFalse(row.MitoNetworkValid);
            testCase.verifyFalse(row.MitoNetworkHasEdges);
            testCase.verifyEqual(row.MitoNetworkInvalidReason, ...
                "mitochondrial_segmentation_unavailable");
            testCase.verifyFalse(isfield(row, 'RedoxRatio_Mito_Perinuclear'));
            testCase.verifyFalse(isfield(row, 'RedoxRatio_Perinuclear'));
            testCase.verifyTrue(isnan(row.NADH_Mito_Perinuclear_lifetime_ns));
            testCase.verifyTrue(isnan(row.NADH_Perinuclear_lifetime_ns));
            testCase.verifyTrue(isnan(row.ZonalPerinuclearPixelCount));
            testCase.verifyFalse(row.ZonalHasPerinuclearSupport);
            testCase.verifyFalse(row.ZonalHasNonOverlappingPairedSupport);
            testCase.verifyTrue(isnan(row.NADHMetabolicIndex_Cyto), ...
                'Cyto-suffixed metrics must be NaN (not 0) when no cytoplasm data exists.');
            % CellArea_um2 does not depend on mito/nucleus - must still be
            % a real, non-NaN measurement.
            testCase.verifyEqual(row.CellArea_um2, sum(cellMask(:)) * 1.0^2, 'AbsTol', 1e-9);
        end

        function testComputeHighResMetricsUsesRealDataWhenCapabilitiesPresent(testCase)
            % The inverse check: full capabilities must produce real
            % (non-NaN) values for the same fields the previous test
            % confirmed are NaN without capabilities.
            sz = [40, 40];
            [nadh, fad] = makeSyntheticChannelStructs(sz);
            cellMask = false(sz);
            cellMask(5:35, 5:35) = true;
            nucleiMask = false(sz);
            nucleiMask(15:25, 15:25) = true;
            mitoMask = false(sz);
            mitoMask(8:12, 8:32) = true;
            cytoplasmMask = cellMask & ~nucleiMask;

            config = getDefaultConfig();
            wholeImageFormulas = makeWholeImageFormulas(nadh, fad);
            row = computeHighResMetrics(nadh, fad, cellMask, nucleiMask, mitoMask, ...
                cytoplasmMask, 'cell1', 'synth', 1.0, config, ...
                {'cell', 'nucleus', 'mito', 'cytoplasm'}, wholeImageFormulas);

            testCase.verifyTrue(row.MitoDataAvailable);
            testCase.verifyTrue(row.ZonalDataAvailable);
            testCase.verifyFalse(isnan(row.MitoNetworkLength_um));
            testCase.verifyTrue(row.MitoNetworkValid);
            testCase.verifyTrue(row.MitoNetworkHasEdges);
            testCase.verifyTrue(isfield(row, 'MitoFragmentCount'));
            testCase.verifyTrue(isfield(row, 'MitoNetworkLength_legacy_um'));
            testCase.verifyFalse(isfield(row, 'RedoxRatio_Cyto'));
            testCase.verifyFalse(isnan(row.NADHMetabolicIndex_Cyto));
        end

        %% validateConfiguration - new fields

        function testInvalidLowResSegmentationMethodThrows(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.lowRes.segmentationMethod = 'bogus';
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidSegmentationMethod');
        end

        function testInvalidLowResSegmentationFcnThrows(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.lowRes.segmentationFcn = 'not_a_handle';
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidSegmentationFcn');
        end

        function testInvalidHighResSegmentationMethodThrows(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.highRes.segmentationMethod = 'bogus';
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidSegmentationMethod');
        end

        function testValidSegmentationFcnPasses(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.highRes.segmentationFcn = @(x, c) x;
            testCase.verifyWarningFree(@() validateConfiguration(config));
        end

        function testAutoHighResAllowsMissingAIDependencyForFallback(testCase)
            config = getDefaultConfig();
            config.highRes.segmentationMethod = 'auto';
            resolved = resolveHighResSegmentationDependency(config, tempdir);
            testCase.verifyEqual(resolved, '');
        end

        function testClassicalAndCustomHighResDoNotRequireAIDependency(testCase)
            config = getDefaultConfig();
            config.highRes.segmentationMethod = 'classical';
            testCase.verifyEqual(resolveHighResSegmentationDependency(config, tempdir), '');

            config.highRes.segmentationFcn = @stubMissingCapabilities;
            testCase.verifyEqual(resolveHighResSegmentationDependency(config, tempdir), '');
        end

        function testForcedAIHighResRequiresDependency(testCase)
            config = getDefaultConfig();
            config.highRes.segmentationMethod = 'ai';
            testCase.verifyError( ...
                @() resolveHighResSegmentationDependency(config, tempdir), ...
                'resolveHighResSegmentationDependency:MissingDependency');
        end

        function testResolverFindsProjectHistoricalDependencyFallback(testCase)
            root = testCase.applyFixture( ...
                matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            pipelineDir = fullfile(root, 'Optimized', 'FLIM_Pipeline');
            historicalDir = fullfile(root, 'Original_FLIM_Codes', ...
                'Matlab Segmentation model and functions');
            mkdir(pipelineDir);
            mkdir(historicalDir);
            required = {'segmentFLIMImagesPro.m', 'segmentCellsEnhanced.m', ...
                'segmentUnet.m', 'trained_test_unet_model.mat'};
            for i = 1:numel(required)
                fid = fopen(fullfile(historicalDir, required{i}), 'w');
                testCase.assertGreaterThan(fid, 0);
                fclose(fid);
            end
            config = getDefaultConfig();
            config.highRes.segmentationMethod = 'ai';

            resolved = resolveHighResSegmentationDependency(config, pipelineDir);

            testCase.verifyEqual(resolved, historicalDir);
        end

    end

end

function result = stubMissingCapabilities(nadhIntensityImage, config) %#ok<INUSD>
result = struct();
result.cellMask = true(size(nadhIntensityImage));
result.nucleiMask = false(size(nadhIntensityImage));
result.mitoMask = false(size(nadhIntensityImage));
result.cytoplasmMask = false(size(nadhIntensityImage));
% capabilities intentionally omitted - contract violation under test.
end

function result = validLowAdapterResult(context)
labels = zeros(size(context.segmentationImage));
labels(3:6, 3:7) = 1;
labels(12:15, 12:16) = 2;
result = struct( ...
    'instanceLabels', labels, ...
    'capabilities', {{'cell'}}, ...
    'provenance', makeAdapterProvenance('unit-test-low'));
end

function result = adjacentHighAdapter(context)
labels = zeros(size(context.segmentationImage));
labels(5:8, 4:8) = 1;
labels(5:8, 9:13) = 2; % shares an edge with label 1
result = struct( ...
    'instanceLabels', labels, ...
    'capabilities', {{'cell'}}, ...
    'provenance', makeAdapterProvenance('unit-test-high'));
end

function provenance = makeAdapterProvenance(adapterName)
provenance = struct( ...
    'adapterName', adapterName, ...
    'adapterVersion', '1.0.0', ...
    'modelId', 'synthetic-test-model', ...
    'modelPath', '', ...
    'modelSHA256', '', ...
    'options', struct(), ...
    'preprocessing', 'none');
end

function result = makeValidLowResSegmentationResult(sz)
mask = zeros(sz);
mask(5:12, 6:13) = 1;
result = struct();
result.labeledMask = mask;
result.overlay = zeros([sz, 3], 'uint8');
result.numCells = 1;
result.areas_px = nnz(mask);
result.cellIDs = {'cell1'};
result.eccentricity = 0;
result.circularity = 1;
result.capabilities = {'cell'};
end

function result = makeValidHighResSegmentationResult(sz)
cellMask = false(sz);
cellMask(3:18, 3:18) = true;
nucleiMask = false(sz);
nucleiMask(8:12, 8:12) = true;
mitoMask = false(sz);
mitoMask(5:6, 5:16) = true;
result = struct();
result.cellMask = cellMask;
result.nucleiMask = nucleiMask;
result.mitoMask = mitoMask;
result.cytoplasmMask = cellMask & ~nucleiMask;
result.capabilities = {'cell', 'nucleus', 'mito', 'cytoplasm'};
end

function [nadh, fad] = makeSyntheticChannelStructs(sz)
rng(3);
fields = {'events', 'iSum', 'aRel0', 'aRel1', 'tauAvAmp'};
nadh = struct();
fad = struct();
for i = 1:numel(fields)
    nadh.(fields{i}) = 10 * rand(sz) + 1;
    fad.(fields{i}) = 10 * rand(sz) + 1;
end
end

function wholeImageFormulas = makeWholeImageFormulas(nadh, fad)
% Mirrors the once-per-image computation PROCESSHIGHRESSAMPLE.m now does
% before its per-cell loop (see COMPUTEHIGHRESMETRICS.m's PERFORMANCE
% note) - tests that call COMPUTEHIGHRESMETRICS directly must supply the
% same struct shape.
wholeImageFormulas = struct();
wholeImageFormulas.ORR = nadh.iSum ./ fad.iSum;
wholeImageFormulas.NADH_MetInd = nadh.aRel0 ./ (nadh.aRel1 + eps);
wholeImageFormulas.FLIRR = nadh.aRel1 ./ (fad.aRel0 + eps);
end

function labelDir = makeSyntheticHighResLabelDir(testCase)
% Writes minimal synthetic TIFFs for every token required by loadChannelImages
% ('highres' mode) into a fresh temp folder, returning a labelDir struct.
outDir = tempname();
mkdir(outDir);
testCase.addTeardown(@() rmdir(outDir, 's'));

tokens = getTokenList('highres');
sz = [20, 20];
for i = 1:numel(tokens)
    if ismember(tokens{i}, {'Tau[1]', 'Tau[2]', 'tau_Av_Int', 'tau_Av_Amp'})
        image = uint16(ones(sz) .* 2);
    else
        image = uint16(10 * rand(sz) * 1000);
    end
    imwrite(image, fullfile(outDir, ['synth_', tokens{i}, '.tiff']));
end
labelDir = struct('nadhPath', outDir, 'fadPath', outDir);
end
