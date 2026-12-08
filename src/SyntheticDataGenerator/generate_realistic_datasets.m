function report = generate_realistic_datasets(outputDir, pythonExe, seed, fields, decays, runSelfCheck, meanPhotons)
%GENERATE_REALISTIC_DATASETS Generate experimental-style HUVEC FLIM exports.
%   REPORT = GENERATE_REALISTIC_DATASETS(OUTPUTDIR) calls the adjacent
%   realistic/generate.py script to create a new output folder containing
%   high- and low-resolution fitted-map datasets for the four HUVEC
%   conditions. The Python generator is separate from the fitted-map
%   validation fixtures in this folder and can optionally add simulated
%   decay data.
%
%   REPORT = GENERATE_REALISTIC_DATASETS(OUTPUTDIR, PYTHONEXE, SEED, FIELDS,
%   DECAYS, RUNSELFCHECK, MEANPHOTONS) configures the Python executable, reproducibility
%   seed, number of fields per arm per condition, whether to include decays,
%   and whether to round-trip the generated fitted maps through the existing
%   FLIM_Pipeline import and validation functions. MEANPHOTONS is the target
%   mean photons per pixel over the whole image, including background, for
%   each channel. The observed mean varies with Poisson sampling.
%
%   OUTPUTDIR must name a new folder. The default Python executable is
%   /opt/anaconda3/bin/python3, SEED defaults to 20261208, FIELDS to 1,
%   DECAYS to false, RUNSELFCHECK to true, and MEANPHOTONS to 800. If
%   OUTPUTDIR is omitted, a unique destination under TEMPDIR is selected.
%
%   Example:
%       result = generate_realistic_datasets(fullfile(tempdir, ...
%           'HUVEC_FLIM_realistic_seed42'), ...
%           '/opt/anaconda3/bin/python3', 42, 2, true, true, 800);
%
%   The output tree is:
%       HighRes_FLIM/Sample_Datasets/P6_<confluency>_<time>/{NADH,FAD}/<label>
%       LowRes_FLIM/Sample_Datasets/{NADH,FAD}/<label>
%
%   Round-trip validation visits every discovered label in both channels.
%   It checks channel/token and image dimensions, branch detection, calibrated
%   pixel size, and dataset-wide lifetime units. It does not run segmentation
%   or biological/statistical analyses. The destination is never overwritten.

arguments
    outputDir (1,1) string = string([tempname '_HUVEC_FLIM_realistic'])
    pythonExe (1,1) string = "/opt/anaconda3/bin/python3"
    seed (1,1) double {mustBeFinite, mustBeNonnegative, mustBeInteger} = 20261208
    fields (1,1) double {mustBeFinite, mustBePositive, mustBeInteger} = 1
    decays (1,1) logical = false
    runSelfCheck (1,1) logical = true
    meanPhotons (1,1) {mustBeNumeric, mustBeReal, mustBeFinite, mustBePositive} = 800
end

outputDir = char(outputDir);
pythonExe = char(pythonExe);
meanPhotons = double(meanPhotons);
if isempty(strtrim(outputDir))
    error('generate_realistic_datasets:EmptyOutputDir', ...
        'outputDir must name a new destination folder.');
end
if isempty(strtrim(pythonExe))
    error('generate_realistic_datasets:EmptyPythonExecutable', ...
        'pythonExe must name a Python executable.');
end
if seed > flintmax || fields > flintmax
    error('generate_realistic_datasets:IntegerOutOfRange', ...
        'seed and fields must be exactly representable as MATLAB doubles.');
end
if ispc
    error('generate_realistic_datasets:UnsupportedShell', ...
        ['This wrapper uses POSIX-safe argument quoting for macOS/Linux. ' ...
         'Run it on a POSIX host.']);
end

if ~isAbsolutePosixPath(outputDir)
    outputDir = fullfile(pwd, outputDir);
end
if isfolder(outputDir) || isfile(outputDir)
    error('generate_realistic_datasets:OutputExists', ...
        'Refusing to overwrite the existing output path: %s', outputDir);
end

toolDir = fileparts(mfilename('fullpath'));
generatorPath = fullfile(toolDir, 'realistic', 'generate.py');
if ~isfile(generatorPath)
    error('generate_realistic_datasets:GeneratorNotFound', ...
        'Expected the Python generator at: %s', generatorPath);
end
if ~isfile(pythonExe)
    error('generate_realistic_datasets:PythonNotFound', ...
        'Python executable was not found at: %s', pythonExe);
end

args = {shellQuote(pythonExe), shellQuote(generatorPath), '--output', ...
    shellQuote(outputDir), '--seed', sprintf('%.0f', seed), ...
    '--fields', sprintf('%.0f', fields), ...
    '--mean-photons', sprintf('%.17g', meanPhotons)};
if decays
    args{end + 1} = '--decays';
end
command = strjoin(args, ' ');
[status, commandOutput] = system(command);
if status ~= 0
    error('generate_realistic_datasets:PythonFailed', ...
        'Python generator exited with status %d. Output:\n%s', ...
        status, commandOutput);
end

report = struct();
report.outputDir = string(outputDir);
report.generatorPath = string(generatorPath);
report.pythonExecutable = string(pythonExe);
report.seed = seed;
report.fieldsPerArmPerCondition = fields;
report.meanPhotons = meanPhotons;
report.decaysIncluded = decays;
report.commandOutput = string(commandOutput);
report.selfCheckRequested = runSelfCheck;
report.roundTrip = struct([]);

if runSelfCheck
    report.roundTrip = roundTripEverySample(outputDir, fields);
end
end

function checks = roundTripEverySample(outputDir, fields)
toolDir = fileparts(mfilename('fullpath'));
srcDir = fileparts(toolDir);
pipelineDir = fullfile(srcDir, 'FLIM_Pipeline');
functionsDir = fullfile(pipelineDir, 'functions');
if ~isfolder(functionsDir)
    error('generate_realistic_datasets:PipelineNotFound', ...
        'FLIM_Pipeline functions were not found at: %s', functionsDir);
end

oldPath = path();
restorePath = onCleanup(@() path(oldPath));
addpath(genpath(functionsDir));

conditionNames = {'P6_50P_00h', 'P6_50P_18h', 'P6_90P_00h', 'P6_90P_18h'};
datasetRoots = cell(1, numel(conditionNames) + 1);
branches = cell(size(datasetRoots));
expectedCounts = zeros(size(datasetRoots));
expectedScales_um = zeros(size(datasetRoots));
for i = 1:numel(conditionNames)
    datasetRoots{i} = fullfile(outputDir, 'HighRes_FLIM', ...
        'Sample_Datasets', conditionNames{i});
    branches{i} = 'highres';
    expectedCounts(i) = 2 * fields;
    expectedScales_um(i) = 0.4;
end
datasetRoots{end} = fullfile(outputDir, 'LowRes_FLIM', 'Sample_Datasets');
branches{end} = 'lowres';
expectedCounts(end) = 8 * fields;
expectedScales_um(end) = 100 / 30;

template = struct('datasetRoot', '', 'branch', '', 'labels', {{}}, ...
    'numLabels', 0, 'numChannelsLoaded', 0, 'tokensPerChannel', {{}}, ...
    'pixelSizes_um', [], 'lifetimeInputUnit', '', 'lifetimeFilesChecked', 0);
checks = repmat(template, 1, numel(datasetRoots));

for rootIndex = 1:numel(datasetRoots)
    root = datasetRoots{rootIndex};
    branch = branches{rootIndex};
    expectedScale = expectedScales_um(rootIndex);
    dataset = discoverDataset(root);
    if numel(dataset.labels) ~= expectedCounts(rootIndex)
        error('generate_realistic_datasets:UnexpectedLabelCount', ...
            ['Expected %d labels under %s, found %d. Verify --fields and ' ...
             'the generator output layout.'], ...
            expectedCounts(rootIndex), root, numel(dataset.labels));
    end

    inputReport = validateInputData(dataset, branch);
    if ~inputReport.ok
        issueText = arrayfun(@(x) sprintf('%s/%s: %s', ...
            x.label, x.channel, x.problem), inputReport.issues, ...
            'UniformOutput', false);
        error('generate_realistic_datasets:InvalidInputData', ...
            'Input validation failed under %s:\n%s', ...
            root, strjoin(issueText, newline));
    end

    unitReport = validateDatasetLifetimeUnits(dataset, branch, 'auto');
    if ~unitReport.consistent || ~strcmp(unitReport.resolvedInputUnit, 'seconds')
        error('generate_realistic_datasets:UnexpectedLifetimeUnits', ...
            ['Expected one consistent lifetime unit of seconds under %s; ' ...
             'found %s.'], root, unitReport.resolvedInputUnit);
    end

    pixelSizes = zeros(numel(dataset.labels), 2);
    channelCount = 0;
    tokenList = getTokenList(branch);
    tokenMap = getFlimTokenMap();
    expectedFields = cell(size(tokenList));
    for tokenIndex = 1:numel(tokenList)
        expectedFields{tokenIndex} = tokenMap(tokenList{tokenIndex});
    end
    for sampleIndex = 1:numel(dataset.labelDirs)
        entry = dataset.labelDirs(sampleIndex);
        channelPaths = {entry.nadhPath, entry.fadPath};
        for channelIndex = 1:2
            channelPath = channelPaths{channelIndex};
            images = loadChannelImages(channelPath, branch);
            if ~isequal(sort(fieldnames(images)), sort(expectedFields(:)))
                error('generate_realistic_datasets:TokenRoundTripFailed', ...
                    'Loaded token set differs from the %s contract at %s.', ...
                    branch, channelPath);
            end
            eventPath = resolveFlimTokenFile(channelPath, 'Events');
            scaleInfo = detectSpatialScale(eventPath);
            modeInfo = detectResolutionMode(scaleInfo.pixelSize_um);
            if ~strcmp(modeInfo.mode, branch) || ...
                    abs(scaleInfo.pixelSize_um - expectedScale) > 1e-6
                error('generate_realistic_datasets:ScaleOrBranchMismatch', ...
                    ['Expected %s at %.9g um/pixel; %s resolved to %s at ' ...
                     '%.9g um/pixel.'], ...
                    branch, expectedScale, eventPath, modeInfo.mode, ...
                    scaleInfo.pixelSize_um);
            end
            pixelSizes(sampleIndex, channelIndex) = scaleInfo.pixelSize_um;
            channelCount = channelCount + 1;
        end
    end

    checks(rootIndex).datasetRoot = root;
    checks(rootIndex).branch = branch;
    checks(rootIndex).labels = dataset.labels;
    checks(rootIndex).numLabels = numel(dataset.labels);
    checks(rootIndex).numChannelsLoaded = channelCount;
    checks(rootIndex).tokensPerChannel = tokenList;
    checks(rootIndex).pixelSizes_um = pixelSizes;
    checks(rootIndex).lifetimeInputUnit = unitReport.resolvedInputUnit;
    checks(rootIndex).lifetimeFilesChecked = unitReport.nFilesChecked;
    fprintf('Round-trip PASS: %s, %d labels, %d channels, %s, %.9g um/pixel.\n', ...
        branch, numel(dataset.labels), channelCount, ...
        unitReport.resolvedInputUnit, expectedScale);
end
end

function quoted = shellQuote(value)
value = char(value);
if any(value == char(0)) || contains(value, newline) || contains(value, char(13))
    error('generate_realistic_datasets:UnsafeArgument', ...
        'Paths cannot contain NUL or newline characters.');
end
quoteBreak = [char(39), '"', char(39), '"', char(39)];
quoted = [char(39), strrep(value, char(39), quoteBreak), char(39)];
end

function tf = isAbsolutePosixPath(value)
tf = startsWith(value, filesep);
end
