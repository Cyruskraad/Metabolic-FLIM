%GENERATE_VALIDATION_DATASETS Generate high-res + low-res validation
%datasets for FLIM_Pipeline.
%
%   Running this script (not calling it as a function) generates both a
%   high-resolution and a low-resolution synthetic FLIM dataset - each
%   with a designed Control-vs-Treated effect, known QC-flaggable
%   outliers, real-format raw TIFFs, a ground-truth manifest, and a
%   human-readable DOCUMENTATION.md - matching FLIM_Pipeline's exact
%   folder/token/file-format contract closely enough to run
%   run_flim_analysis.m against the output directly.
%
%   This tool is deliberately standalone: it does not modify, import, or
%   depend on anything inside FLIM_Pipeline to GENERATE data (only the
%   optional self-check step below calls into FLIM_Pipeline's own
%   functions, to prove the generated contract is actually readable).
%
%   USAGE
%       Just run this script. Output goes to
%           Project data/Synthetic_FLIM/HighRes/run_<timestamp>/
%           Project data/Synthetic_FLIM/LowRes/run_<timestamp>/
%       a sibling of this project's real HighRes_FLIM/LowRes_FLIM
%       folders. To customize, define any of these in the base workspace
%       BEFORE running this script:
%
%           outputBaseDir      - override the default output location.
%           branchesToGenerate - subset of {'highres','lowres'} (default:
%                                both).
%           runSelfCheck       - true/false, whether to round-trip each
%                                generated dataset through
%                                FLIM_Pipeline's real I/O functions
%                                afterward (default: true).
%           highresConfigFcn / lowresConfigFcn - function handles
%                                @(config) config that receive
%                                GETSYNTHETICCONFIG's default struct and
%                                return a modified one (e.g. to change
%                                numReplicatesPerCondition, randomSeed,
%                                the designed effect size, etc.) before
%                                generation.
%
%   See also GETSYNTHETICCONFIG, GENERATESYNTHETICDATASET,
%   SELFCHECKAGAINSTPIPELINE.

thisFile = mfilename('fullpath');
toolDir = fileparts(thisFile);
projectDataDir = fileparts(toolDir);

addpath(genpath(fullfile(toolDir, 'src')));
addpath(fullfile(toolDir, 'config'));

if ~exist('outputBaseDir', 'var') || isempty(outputBaseDir)
    outputBaseDir = fullfile(projectDataDir, 'Synthetic_FLIM');
end
if ~exist('branchesToGenerate', 'var') || isempty(branchesToGenerate)
    branchesToGenerate = {'highres', 'lowres'};
end
if ~exist('runSelfCheck', 'var') || isempty(runSelfCheck)
    runSelfCheck = true;
end
if ~exist('highresConfigFcn', 'var')
    highresConfigFcn = [];
end
if ~exist('lowresConfigFcn', 'var')
    lowresConfigFcn = [];
end

branchFolderNames = containers.Map({'highres', 'lowres'}, {'HighRes', 'LowRes'});
configFcns = containers.Map({'highres', 'lowres'}, {highresConfigFcn, lowresConfigFcn});

timestamp = datestr(now, 'yyyymmdd_HHMMSS'); %#ok<TNOW1,DATST>

results = struct();
for i = 1:numel(branchesToGenerate)
    branch = branchesToGenerate{i};

    config = getSyntheticConfig(branch);
    fcn = configFcns(branch);
    if ~isempty(fcn)
        config = fcn(config);
    end

    runDir = fullfile(outputBaseDir, branchFolderNames(branch), sprintf('run_%s', timestamp));
    config.outputRoot = runDir;

    fprintf('Generating %s synthetic dataset -> %s\n', branch, runDir);
    summary = generateSyntheticDataset(config);
    results.(branch) = summary;

    if runSelfCheck
        try
            report = selfCheckAgainstPipeline(fullfile(runDir, 'RawData'), branch);
            results.([branch 'SelfCheck']) = report;
        catch selfCheckError
            warning('generate_synthetic_datasets:SelfCheckFailed', ...
                'Self-check against FLIM_Pipeline failed for %s: %s', ...
                branch, selfCheckError.message);
        end
    end
end

fprintf('Done. Results left in the base workspace as "results".\n');
