function report = selfCheckAgainstPipeline(rawDataRoot, expectedBranch, flimPipelineDir)
%SELFCHECKAGAINSTPIPELINE Round-trip a generated dataset through
%FLIM_Pipeline's real I/O contract functions.
%
%   REPORT = SELFCHECKAGAINSTPIPELINE(RAWDATAROOT, EXPECTEDBRANCH,
%   FLIMPIPELINEDIR) is the closest thing to an integration test this
%   standalone generator can run without the ML segmentation toolboxes:
%   it temporarily adds FLIM_Pipeline's functions/ folder to the MATLAB
%   path and calls its REAL discoverDataset/detectSpatialScale/
%   detectResolutionMode/loadChannelImages/validateInputData against
%   RAWDATAROOT - proving the generated folder/token/TIFF-tag contract is
%   actually readable by the pipeline it's meant to validate, rather than
%   re-implementing (and potentially re-getting-wrong) the same checks
%   here. The path is restored to its prior state on exit (including on
%   error), via ONCLEANUP - this call never permanently changes the
%   caller's MATLAB path.
%
%   INPUTS
%       rawDataRoot     - path to a generated run's RawData/ folder (i.e.
%                        the folder directly containing NADH/ and FAD/).
%       expectedBranch  - 'highres' | 'lowres' - the branch this dataset
%                        was generated as, to check auto-detection agrees.
%       flimPipelineDir - (optional) path to the FLIM_Pipeline folder. If
%                        omitted, assumed to be the sibling
%                        "Project data/FLIM_Pipeline" of this generator's
%                        own "Project data/SyntheticDataGenerator" folder
%                        (this repository's actual layout).
%
%   OUTPUT REPORT fields:
%       ok                     - true iff every check below passed.
%       numSamples             - dataset.labels count from discoverDataset.
%       detectedPixelSize_um   - from detectSpatialScale on a reference TIFF.
%       detectedBranch         - from detectResolutionMode.
%       branchMatchesExpected  - detectedBranch == expectedBranch.
%       loadedTokens           - fieldnames loaded by loadChannelImages for
%                                the first sample.
%       validationOk           - validateInputData(...).ok.
%       validationIssues       - validateInputData(...).issues.
%       messages               - cellstr, human-readable pass/fail lines
%                                (also printed to the console).
%
%   See also GENERATESYNTHETICDATASET, DISCOVERDATASET,
%   DETECTSPATIALSCALE, DETECTRESOLUTIONMODE, LOADCHANNELIMAGES,
%   VALIDATEINPUTDATA (all in FLIM_Pipeline).

if nargin < 3 || isempty(flimPipelineDir)
    thisFile = mfilename('fullpath');
    srcDir = fileparts(thisFile);
    toolDir = fileparts(srcDir);
    projectDataDir = fileparts(toolDir);
    flimPipelineDir = fullfile(projectDataDir, 'FLIM_Pipeline');
end

if ~isfolder(fullfile(flimPipelineDir, 'functions'))
    error('selfCheckAgainstPipeline:PipelineNotFound', ...
        'FLIM_Pipeline functions/ folder not found at:\n  %s', ...
        fullfile(flimPipelineDir, 'functions'));
end

oldPath = path();
cleanupObj = onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(genpath(fullfile(flimPipelineDir, 'functions')));

messages = {};
ok = true;

dataset = discoverDataset(rawDataRoot);
messages{end+1} = sprintf('discoverDataset: found %d sample label(s).', numel(dataset.labels)); %#ok<AGROW>

refDir = dataset.labelDirs(1).nadhPath;
refEntries = dir(fullfile(refDir, '*Events*.tiff'));
if isempty(refEntries)
    error('selfCheckAgainstPipeline:NoReferenceTiff', ...
        'No Events TIFF found in:\n  %s', refDir);
end
refTiffPath = fullfile(refDir, refEntries(1).name);

scaleInfo = detectSpatialScale(refTiffPath);
messages{end+1} = sprintf('detectSpatialScale: %.4f um/px (source: %s).', ...
    scaleInfo.pixelSize_um, scaleInfo.source); %#ok<AGROW>

modeInfo = detectResolutionMode(scaleInfo.pixelSize_um);
branchMatchesExpected = strcmp(modeInfo.mode, expectedBranch);
ok = ok && branchMatchesExpected;
messages{end+1} = sprintf('detectResolutionMode: detected "%s" (expected "%s") - %s.', ...
    modeInfo.mode, expectedBranch, passFail(branchMatchesExpected)); %#ok<AGROW>

channelData = loadChannelImages(refDir, modeInfo.mode);
loadedTokens = fieldnames(channelData);
messages{end+1} = sprintf('loadChannelImages: loaded %d token(s): %s.', ...
    numel(loadedTokens), strjoin(loadedTokens, ', ')); %#ok<AGROW>

validation = validateInputData(dataset, modeInfo.mode);
ok = ok && validation.ok;
messages{end+1} = sprintf('validateInputData: %s%s', passFail(validation.ok), ...
    ternary(validation.ok, '.', sprintf(' - %d issue(s), see report.validationIssues.', numel(validation.issues)))); %#ok<AGROW>

report = struct();
report.ok = ok;
report.numSamples = numel(dataset.labels);
report.detectedPixelSize_um = scaleInfo.pixelSize_um;
report.detectedBranch = modeInfo.mode;
report.branchMatchesExpected = branchMatchesExpected;
report.loadedTokens = loadedTokens;
report.validationOk = validation.ok;
report.validationIssues = validation.issues;
report.messages = messages;

fprintf('%s\n', messages{:});
fprintf('Overall: %s\n', passFail(ok));

end

function s = passFail(tf)
if tf
    s = 'PASS';
else
    s = 'FAIL';
end
end

function v = ternary(cond, a, b)
if cond
    v = a;
else
    v = b;
end
end
