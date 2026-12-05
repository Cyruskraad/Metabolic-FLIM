function summaries = generate_example_datasets(outputBase, variant, branches)
%GENERATE_EXAMPLE_DATASETS Regenerate the synthetic example datasets.
%
%   GENERATE_EXAMPLE_DATASETS() rewrites the two shipped datasets
%       examples/Synthetic_HighRes   (200 x 200 pixels, 0.4 um/pixel, 4 fields)
%       examples/Synthetic_LargeFOV  (300 x 300 pixels, 3.33 um/pixel, 2 fields)
%   next to this file. With the fixed seeds in GETSYNTHETICEXAMPLECONFIG the
%   TIFFs are byte-identical to the shipped ones; compare their SHA-256
%   digests with GroundTruth/ground_truth.json.
%
%   GENERATE_EXAMPLE_DATASETS(OUTPUTBASE, VARIANT, BRANCHES) writes VARIANT
%   ('example', 'dishDesign' or 'signalSweep') for BRANCHES (cellstr of
%   'highres'/'lowres') under OUTPUTBASE. The dishDesign and signalSweep
%   variants are generated on demand by VERIFY_EXAMPLE_DATASETS and are not
%   shipped.
%
%   Example (from the repository root, MATLAB R2025b with Image Processing
%   and Statistics and Machine Learning Toolboxes):
%       addpath('src/SyntheticDataGenerator');
%       generate_example_datasets();
%
%   See also GETSYNTHETICEXAMPLECONFIG, GENERATEEXAMPLEDATASET,
%   VERIFY_EXAMPLE_DATASETS.

toolDir = fileparts(mfilename('fullpath'));
addpath(fullfile(toolDir, 'src'), fullfile(toolDir, 'config'));
if nargin < 1 || isempty(outputBase)
    outputBase = fullfile(toolDir, 'examples');
end
if nargin < 2 || isempty(variant)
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
