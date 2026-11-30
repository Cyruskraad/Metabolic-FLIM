function results = runFlimAnalysis(datasetRoot, config, options)
%RUNFLIMANALYSIS Callable authoritative FLIM execution facade.
%   RESULTS = RUNFLIMANALYSIS(DATASETROOT, CONFIG) executes the same legacy
%   entrypoint used by researchers, in a private function workspace. Optional
%   Hooks are consumed by the script at safe checkpoints and cannot replace
%   scientific functions.

arguments
    datasetRoot {mustBeTextScalar}
    config struct = struct([])
    options.Hooks struct = struct()
end

pipelineRoot = fileparts(mfilename('fullpath'));
incomingPath = path;
pathCleanup = onCleanup(@() path(incomingPath));
addpath(pipelineRoot, '-begin');
addpath(genpath(fullfile(pipelineRoot, 'functions')), '-begin');

datasetRoot = char(datasetRoot); %#ok<NASGU> % Consumed by the legacy script workspace.
if isempty(config)
    config = getDefaultConfig();
end
config.runtime = normalizeRuntimeHooks(options.Hooks);

results = struct(); % Populated by run_flim_analysis in this workspace.
run(fullfile(pipelineRoot, 'run_flim_analysis.m'));

if ~isfield(results, 'schemaVersion')
    results.schemaVersion = 1;
end
if ~isfield(results, 'status')
    results.status = 'completed';
end
if ~isfield(results, 'cancelled')
    results.cancelled = false;
end
if ~isfield(results, 'outputRoot')
    results.outputRoot = config.outputRoot;
end
if ~isfield(results, 'manifestPath')
    results.manifestPath = fullfile(config.outputRoot, 'RunManifest.json');
end
end

function runtime = normalizeRuntimeHooks(hooks)
runtime = struct('ProgressFcn', [], 'LogFcn', [], 'CancelFcn', []);
names = fieldnames(runtime);
for idx = 1:numel(names)
    name = names{idx};
    if isfield(hooks, name) && ~isempty(hooks.(name))
        if ~isa(hooks.(name), 'function_handle')
            error('runFlimAnalysis:InvalidHook', '%s must be a function handle.', name);
        end
        runtime.(name) = hooks.(name);
    end
end
end
