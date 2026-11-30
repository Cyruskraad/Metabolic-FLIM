%SELFTEST Clean-checkout dependency/setup check for the FLIM pipeline.
%
%   Run this script (not as a function) after cloning/checking out this
%   repository on a new machine, before attempting a real analysis run.
%   See REQUIREMENTS.md for the full context on why this exists (external
%   review engineering risk: "no CI, MATLAB project/environment lock,
%   clean-machine installation test").
%
%   Does NOT run a real segmentation or process real data - purely a
%   dependency/setup check, safe and fast to run anywhere. Prints a clear
%   PASS/FAIL summary; does not call EXIT() (this is meant to be run
%   interactively) - read the printed summary, not an OS exit code.

pipelineDir = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(pipelineDir, 'functions')));

fprintf('=== FLIM Pipeline self-test ===\n\n');

checks = struct('name', {}, 'passed', {}, 'detail', {});

%% --- Required toolboxes -----------------------------------------------
requiredToolboxes = { ...
    'Deep Learning Toolbox', ...
    'Image Processing Toolbox', ...
    'Medical Imaging Toolbox', ...
    'Statistics and Machine Learning Toolbox', ...
    'Wavelet Toolbox'};
installed = ver;
installedNames = {installed.Name};
for i = 1:numel(requiredToolboxes)
    isInstalled = ismember(requiredToolboxes{i}, installedNames);
    checks(end+1) = struct('name', sprintf('Toolbox: %s', requiredToolboxes{i}), ...
        'passed', isInstalled, ...
        'detail', tern(isInstalled, 'installed', 'NOT INSTALLED - see REQUIREMENTS.md')); %#ok<SAGROW>
end

%% --- Required toolbox functions actually resolve on the path ----------
% BUG FIX (found via real execution against this exact selfTest.m script,
% not assumed): `cellpose`/`segmentCells2D` and `dlnetwork`/`predict` are
% invoked in this codebase as OBJECT METHODS (e.g.
% `cp=cellpose(...); cp.segmentCells2D(...)` in SEGMENTLOWRESCELLS.m) -
% `exist('segmentCells2D','file')`/`exist('predict','file')` correctly
% return 0 for a class method that isn't ALSO a separately-registered
% top-level function, which is not the same thing as "not installed."
% Checked via `exist(..., 'class')` instead, which is what actually
% matters here (a working class implies its methods resolve).
requiredFunctions = { ...
    'bwskel',       'Image Processing Toolbox'; ...
    'fibermetric',  'Image Processing Toolbox'; ...
    'graythresh',   'Image Processing Toolbox'; ...
    'regionprops',  'Image Processing Toolbox'; ...
    'vartestn',     'Statistics and Machine Learning Toolbox'; ...
    'ttest2',       'Statistics and Machine Learning Toolbox'; ...
    'ranksum',      'Statistics and Machine Learning Toolbox'; ...
    'wdenoise2',    'Wavelet Toolbox'};
for i = 1:size(requiredFunctions, 1)
    fcnName = requiredFunctions{i, 1};
    toolboxName = requiredFunctions{i, 2};
    resolves = exist(fcnName, 'file') > 0 || exist(fcnName, 'builtin') > 0;
    checks(end+1) = struct('name', sprintf('Function: %s (%s)', fcnName, toolboxName), ...
        'passed', resolves, ...
        'detail', tern(resolves, 'resolves on path', 'NOT FOUND - check toolbox install/license')); %#ok<SAGROW>
end

requiredClasses = { ...
    'dlnetwork', 'Deep Learning Toolbox (used via its predict() method)'; ...
    'cellpose',  'Medical Imaging Toolbox (used via its segmentCells2D() method)'};
for i = 1:size(requiredClasses, 1)
    className = requiredClasses{i, 1};
    toolboxNote = requiredClasses{i, 2};
    resolves = exist(className, 'class') > 0;
    checks(end+1) = struct('name', sprintf('Class: %s (%s)', className, toolboxNote), ...
        'passed', resolves, ...
        'detail', tern(resolves, 'resolves on path', 'NOT FOUND - check toolbox install/license')); %#ok<SAGROW>
end

%% --- Segmentation dependency folder -------------------------------------
% Use the same complete-dependency resolver as the real entry point. The
% optimized repository is currently a moved tree and the validated U-Net
% dependency resides in the read-only Original_FLIM_Codes tree; checking
% only a former sibling path made this self-test fail while real strict-AI
% execution succeeded.
try
    dependencyConfig = getDefaultConfig();
    segDepDir = resolveHighResSegmentationDependency(dependencyConfig, pipelineDir);
catch ME
    segDepDir = '';
    dependencyError = ME.message;
end
segDepExists = ~isempty(segDepDir) && isfolder(segDepDir);
if exist('dependencyError', 'var')
    dependencyDetail = dependencyError;
else
    dependencyDetail = ['NOT FOUND by the production resolver - set ' ...
        'config.segmentationDependencyDir explicitly'];
end
checks(end+1) = struct('name', 'Segmentation dependency folder', ...
    'passed', segDepExists, ...
    'detail', tern(segDepExists, segDepDir, dependencyDetail));
if segDepExists
    addpath(segDepDir);
    resolves = exist('segmentFLIMImagesPro', 'file') > 0;
    checks(end+1) = struct('name', 'Function: segmentFLIMImagesPro (high-res U-Net dependency)', ...
        'passed', resolves, ...
        'detail', tern(resolves, 'resolves on path', 'NOT FOUND inside the dependency folder'));
end

%% --- Config build + validation ------------------------------------------
try
    config = getDefaultConfig();
    config.datasetRoot = tempdir;  % any existing folder - just needs to pass isfolder()
    validateConfiguration(config);
    checks(end+1) = struct('name', 'getDefaultConfig() + validateConfiguration()', ...
        'passed', true, 'detail', 'default config is valid');
catch ME
    checks(end+1) = struct('name', 'getDefaultConfig() + validateConfiguration()', ...
        'passed', false, 'detail', ME.message);
end

%% --- Summary --------------------------------------------------------------
fprintf('%-70s %s\n', 'CHECK', 'RESULT');
fprintf('%s\n', repmat('-', 1, 90));
nPassed = 0;
for i = 1:numel(checks)
    if checks(i).passed
        nPassed = nPassed + 1;
        statusStr = 'PASS';
    else
        statusStr = 'FAIL';
    end
    fprintf('%-70s %-6s %s\n', checks(i).name, statusStr, checks(i).detail);
end
fprintf('%s\n', repmat('-', 1, 90));
fprintf('\n%d/%d checks passed.\n', nPassed, numel(checks));
if nPassed == numel(checks)
    fprintf('Environment looks ready. See README.md to run a real analysis.\n');
else
    fprintf('Some checks FAILED - resolve them (see REQUIREMENTS.md) before running a real analysis.\n');
end

function out = tern(cond, a, b)
if cond
    out = a;
else
    out = b;
end
end
