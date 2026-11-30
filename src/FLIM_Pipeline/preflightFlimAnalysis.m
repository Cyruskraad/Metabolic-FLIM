function preflight = preflightFlimAnalysis(datasetRoot, config)
%PREFLIGHTFLIMANALYSIS Authoritative read-only dataset/configuration check.
%   PREFLIGHT = PREFLIGHTFLIMANALYSIS(DATASETROOT, CONFIG) performs the same
%   discovery, all-sample spatial/lifetime validation, resolution selection,
%   dependency resolution, and provenance capture required by execution. It
%   never creates or writes CONFIG.outputRoot.

arguments
    datasetRoot {mustBeTextScalar}
    config struct = struct([])
end

pipelineRoot = fileparts(mfilename('fullpath'));
incomingPath = path;
pathCleanup = onCleanup(@() path(incomingPath));
addpath(genpath(fullfile(pipelineRoot, 'functions')));

datasetRoot = char(datasetRoot);
if isempty(config)
    config = getDefaultConfig();
end
config.datasetRoot = datasetRoot;
validateConfiguration(config);

dataset = discoverDataset(datasetRoot);
assertNoSanitizedIdentifierCollisions(dataset.labels, 'sample labels');
[scaleInfo, scaleValidation] = validateDatasetSpatialScale(dataset, ...
    'OverridePixelSize_um', config.pixelSizeOverride_um);
modeInfo = detectResolutionMode(scaleInfo.pixelSize_um, ...
    'ForceMode', forceModeArgument(config.resolutionMode), ...
    'ThresholdUm', config.resolutionModeThresholdUm);
mode = modeInfo.mode;

inputReport = validateInputData(dataset, mode);
if ~inputReport.ok
    issueLines = arrayfun(@(issue) sprintf('  [%s / %s] %s', ...
        issue.label, issue.channel, issue.problem), inputReport.issues, ...
        'UniformOutput', false);
    error('run_flim_analysis:InvalidInputData', ...
        ['Input data validation failed for %d sample(s):\n%s\n' ...
         'Fix the dataset and re-run - the pipeline does not process a ' ...
         'partially-invalid dataset.'], numel(inputReport.issues), ...
        strjoin(issueLines, '\n'));
end

lifetimeUnitValidation = validateDatasetLifetimeUnits(dataset, mode, ...
    config.lifetimeInputUnit);
config.resolvedLifetimeInputUnit = lifetimeUnitValidation.resolvedInputUnit;
config.lifetimeScaleToNanoseconds = lifetimeUnitValidation.scaleToNanoseconds;

segmentationDependencyDir = '';
if strcmp(mode, 'highres')
    segmentationDependencyDir = resolveHighResSegmentationDependency(config, pipelineRoot);
end
inputInventory = buildRunInputInventory(dataset, mode);
segmentationModel = resolveSegmentationModelProvenance(segmentationDependencyDir);
config.segmentationModelProvenance = segmentationModel;

preflight = struct();
preflight.schemaVersion = 1;
preflight.backendApiVersion = getFlimPipelineCapabilities().apiVersion;
preflight.effectiveConfig = config;
preflight.dataset = dataset;
preflight.scaleInfo = scaleInfo;
preflight.spatialScaleValidation = scaleValidation;
preflight.modeInfo = modeInfo;
preflight.mode = mode;
preflight.inputReport = inputReport;
preflight.lifetimeUnitValidation = lifetimeUnitValidation;
preflight.segmentationDependencyDir = segmentationDependencyDir;
preflight.segmentationModel = segmentationModel;
preflight.inputInventory = inputInventory;
preflight.environment = getRunEnvironmentProvenance();
preflight.sampleLabels = dataset.labels;
preflight.nSamples = numel(dataset.labelDirs);
end

function modeArgument = forceModeArgument(configuredMode)
if strcmpi(char(configuredMode), 'auto')
    modeArgument = '';
else
    modeArgument = char(configuredMode);
end
end
