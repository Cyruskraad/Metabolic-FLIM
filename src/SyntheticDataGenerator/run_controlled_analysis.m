function summary = run_controlled_analysis(suiteRoot, outputDir, pipelineDir, generatorDir, modelDir)
%RUN_CONTROLLED_ANALYSIS Run the backend on the controlled HUVEC fixture suite.
%   PIPELINEDIR is src/FLIM_Pipeline. GENERATORDIR is src/SyntheticDataGenerator.
%   Each job writes to a named folder under OUTPUTDIR. run_summary.csv records
%   the actual backend output directory and any failures for subsequent scoring.
%   Supply MODELDIR to include both trained gallery routes, with no fallback.
%   It must contain the U-Net helpers and weights. Cellpose must be installed.

arguments
    suiteRoot (1,1) string {mustBeNonzeroLengthText}
    outputDir (1,1) string {mustBeNonzeroLengthText}
    pipelineDir (1,1) string {mustBeNonzeroLengthText}
    generatorDir (1,1) string {mustBeNonzeroLengthText}
    modelDir (1,1) string = ""
end

suiteRoot = existingFolder(suiteRoot);
manifest = jsondecode(fileread(fullfile(suiteRoot,'SYNTHETIC.json')));
if isfile(fullfile(suiteRoot,'SYNTHETIC_INCOMPLETE.txt')) || ...
        ~strcmp(manifest.schema,'huvec-controls/1') || ~strcmp(manifest.preset,'all')
    error('run_controlled_analysis:Suite', 'Use a completed all-preset control suite.');
end
pipelineDir = existingFolder(pipelineDir);
if strlength(modelDir)>0
    modelDir = existingFolder(modelDir);
end
adapterDir = existingFolder(fullfile(generatorDir, 'src'));
configDir = existingFolder(fullfile(pipelineDir, 'functions', 'io'));
if ~isfolder(outputDir)
    [created, message] = mkdir(outputDir);
    if ~created
        error('run_controlled_analysis:CannotCreateOutput', '%s', message);
    end
end
outputDir = existingFolder(outputDir);

jobs = [
    "Dish", "low", "reference";
    "Gallery", "low", "reference";
    "Gallery", "low", "classical";
    "Gallery", "high", "reference";
    "Gallery", "high", "classical";
    "Sweep", "low", "reference";
    "Sweep", "low", "classical";
    "Sweep", "high", "reference";
    "Sweep", "high", "classical"
];
if strlength(modelDir)>0
    jobs = [jobs; "Gallery","low","ai"; "Gallery","high","ai"];
end
names = join(jobs, '_', 2);
outputRoots = fullfile(outputDir, names);
summaryPath = fullfile(outputDir, 'run_summary.csv');
if isfile(summaryPath) || any(isfolder(outputRoots) | isfile(outputRoots))
    error('run_controlled_analysis:OutputExists', ...
        'Choose an output directory without an existing summary or named run: %s', outputDir);
end

previousDir = pwd;
previousPath = path;
restore = onCleanup(@() restoreEnvironment(previousDir, previousPath)); %#ok<NASGU>
addpath(pipelineDir, genpath(fullfile(pipelineDir,'functions')), adapterDir, '-begin');
requireResolved('runFlimAnalysis', fullfile(pipelineDir, 'runFlimAnalysis.m'));
requireResolved('getDefaultConfig', fullfile(configDir, 'getDefaultConfig.m'));
requireResolved('referenceMaskSegmentationAdapter', ...
    fullfile(adapterDir, 'referenceMaskSegmentationAdapter.m'));

if isfield(manifest,'invalid_source')
    verifyInvalidInputs(suiteRoot, outputDir);
end
if strcmp(manifest.design.layout,'spaced')
    compare_controlled_closing(fullfile(suiteRoot,'Gallery'),fullfile(outputDir,'Closing'),pipelineDir);
end
nJobs = size(jobs, 1);
summary = table(names, jobs(:, 1), jobs(:, 2), jobs(:, 3), strings(nJobs, 1), ...
    outputRoots, strings(nJobs, 1), repmat("pending", nJobs, 1), nan(nJobs, 1), ...
    strings(nJobs, 1), strings(nJobs, 1), 'VariableNames', ...
    {'Name', 'Scenario', 'Scale', 'Route', 'DatasetRoot', 'OutputRoot', ...
     'ManifestPath', 'Status', 'ElapsedSeconds', 'ErrorIdentifier', 'Message'});

for k = 1:nJobs
    scenario = summary.Scenario(k);
    scale = summary.Scale(k);
    scenarioRoot = fullfile(suiteRoot, scenario);
    if scale == "low"
        branch = 'lowRes';
        datasetRoot = fullfile(scenarioRoot, 'LowRes_FLIM', 'Sample_Datasets');
    else
        branch = 'highRes';
        datasetRoot = fullfile(scenarioRoot, 'HighRes_FLIM', 'Sample_Datasets', manifest.design.condition);
    end
    summary.DatasetRoot(k) = datasetRoot;

    started = tic;
    try
        config = getDefaultConfig();
        config.outputRoot = char(summary.OutputRoot(k));
        config.output.saveLabelMasks = true;
        config.output.saveFigures = false;
        config.output.saveOverlays = false;
        config.lowRes.segmentationMethod = 'classical';
        config.highRes.segmentationMethod = 'classical';
        config.qc.enabled = true;
        if isfield(config.qc, 'excludeFailedFitPixels')
            config.qc.excludeFailedFitPixels = false;
        end
        config.registration.estimate = true;
        config.stats.acquisitionAware.enabled = scenario == "Dish";
        config.stats.acquisitionAware.dishPattern = 'PD\s*(\d+)';
        if summary.Route(k) == "ai"
            config.(branch).segmentationMethod = 'ai';
            config.segmentationDependencyDir = char(modelDir);
        elseif summary.Route(k) == "reference"
            maskRoot = existingFolder(fullfile(scenarioRoot, 'GroundTruthMasks', scale));
            config.(branch).segmentationAdapter = @referenceMaskSegmentationAdapter;
            config.(branch).segmentationOptions = struct('referenceMaskRoot', char(maskRoot));
        end

        result = runFlimAnalysis(datasetRoot, config);
        summary.OutputRoot(k) = string(result.outputRoot);
        summary.ManifestPath(k) = string(result.manifestPath);
        if ~strcmp(result.status, 'completed')
            error('run_controlled_analysis:IncompleteRun', 'Backend returned %s.', result.status);
        end
        requireAnalysisOutputs(summary.OutputRoot(k), summary.ManifestPath(k), scenario);
        summary.Status(k) = "completed";
    catch exception
        summary.Status(k) = "failed";
        summary.ErrorIdentifier(k) = string(exception.identifier);
        summary.Message(k) = string(exception.message);
    end
    summary.ElapsedSeconds(k) = toc(started);
    writetable(summary, summaryPath);
    fprintf('%s  %s  %.1f s\n', summary.Name(k), summary.Status(k), summary.ElapsedSeconds(k));
end

failed = summary.Status == "failed";
if any(failed)
    error('run_controlled_analysis:SuiteFailed', 'Failed jobs: %s. Details in %s.', ...
        strjoin(summary.Name(failed), ', '), summaryPath);
end
end

function verifyInvalidInputs(suiteRoot, outputDir)
cases = ["ScaleMismatch"; "MixedUnits"];
reasons = {["validateDatasetSpatialScale:", "detectSpatialScale:"], ...
           ["validateDatasetLifetimeUnits:", "convertLifetimeImageToNanoseconds:"]};
identifiers = strings(2,1);
for i = 1:2
    cfg = getDefaultConfig();
    cfg.highRes.segmentationMethod = 'classical';
    cfg.lowRes.segmentationMethod = 'classical';
    cfg.outputRoot = tempname(outputDir);
    try
        preflightFlimAnalysis(fullfile(suiteRoot,'Invalid',cases(i)),cfg);
    catch err
        identifiers(i) = string(err.identifier);
        if ~startsWith(identifiers(i), reasons{i})
            rethrow(err);
        end
    end
    if strlength(identifiers(i)) == 0 || isfolder(cfg.outputRoot)
        error('run_controlled_analysis:Preflight','Invalid case %s was not stopped before output.',cases(i));
    end
end
writetable(table(cases,identifiers),fullfile(outputDir,'preflight.csv'));
end

function folder = existingFolder(folder)
[ok, attributes] = fileattrib(folder);
if ~ok || ~isscalar(attributes) || ~attributes.directory
    error('run_controlled_analysis:MissingFolder', 'Folder not found: %s', folder);
end
folder = string(attributes.Name);
end

function requireResolved(name, expected)
resolved = which(name);
if ~strcmp(resolved, expected)
    error('run_controlled_analysis:PathConflict', '%s resolves to "%s". Expected "%s".', ...
        name, resolved, expected);
end
end

function requireAnalysisOutputs(outputRoot, manifestPath, scenario)
required = [manifestPath, fullfile(outputRoot, ...
    ["SingleCellTable.csv", "QCReport.mat", "ChannelRegistrationQC.csv"])];
if scenario == "Dish"
    required(end + 1) = fullfile(outputRoot, 'AcquisitionAwareStatistics.csv');
end
missing = required(~isfile(required));
if ~isempty(missing)
    error('run_controlled_analysis:MissingOutputs', 'Backend outputs missing: %s', strjoin(missing, ', '));
end
if scenario == "Dish"
    contrasts = readtable(required(end), 'TextType', 'string');
    if nnz(contrasts.Variable == "TauAvAmp_NADH") ~= 1
        error('run_controlled_analysis:MissingDishContrast', ...
            'Expected one NAD(P)H amplitude-weighted lifetime contrast in %s.', required(end));
    end
end
end

function restoreEnvironment(previousDir, previousPath)
cd(previousDir);
path(previousPath);
end
