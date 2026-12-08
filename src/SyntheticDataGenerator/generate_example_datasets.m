function summaries = generate_example_datasets(outputBase, variant, branches)
%GENERATE_EXAMPLE_DATASETS Generate paired Poisson maps, or explicit benchmarks.
%   REPORT = GENERATE_EXAMPLE_DATASETS() creates both scales in a new
%   temporary folder. Supply a new OUTPUTBASE to choose the destination.
%   Use GENERATE_SYNTHETIC_DATASETS for exposure and decay controls.
%
%   GENERATE_EXAMPLE_DATASETS(OUTPUTBASE, VARIANT, BRANCHES) selects the
%   MATLAB regression fixtures. VARIANT is 'example', 'dishDesign' or
%   'signalSweep'. BRANCHES defaults to {'highres', 'lowres'}. Explicit
%   benchmark generation replaces RawData and GroundTruth in that output.
%   See also GENERATE_SYNTHETIC_DATASETS, VERIFY_EXAMPLE_DATASETS.

if nargin < 1 || isempty(outputBase)
    outputBase = tempname;
end
if nargin < 2 || (nargin == 2 && isempty(variant))
    summaries = generate_synthetic_datasets(outputBase);
    return
end
toolDir = fileparts(mfilename('fullpath'));
addpath(fullfile(toolDir, 'src'), fullfile(toolDir, 'config'));
if isempty(variant)
    variant = 'example';
end
if nargin < 3 || isempty(branches)
    branches = {'highres', 'lowres'};
end
names = containers.Map({'highres', 'lowres'}, {'Synthetic_HighRes', 'Synthetic_LargeFOV'});
summaries = struct();
for i = 1:numel(branches)
    config = getSyntheticExampleConfig(branches{i}, variant);
    folderName = names(branches{i});
    if ~strcmp(variant, 'example')
        folderName = sprintf('%s_%s', folderName, variant);
    end
    config.outputRoot = fullfile(outputBase, folderName);
    if isfolder(fullfile(config.outputRoot, 'RawData'))
        rmdir(fullfile(config.outputRoot, 'RawData'), 's');
    end
    if isfolder(fullfile(config.outputRoot, 'GroundTruth'))
        rmdir(fullfile(config.outputRoot, 'GroundTruth'), 's');
    end
    fprintf('Generating %s (%s) -> %s\n', branches{i}, variant, config.outputRoot);
    summaries.(branches{i}) = generateExampleDataset(config);
    fprintf('  %d fields, %d reference cells\n', height(summaries.(branches{i}).fields), ...
        height(summaries.(branches{i}).cells));
end
end
