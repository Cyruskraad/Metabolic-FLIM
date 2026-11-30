function dependencyDir = resolveHighResSegmentationDependency(config, pipelineDir)
%RESOLVEHIGHRESSEGMENTATIONDEPENDENCY Decide whether the U-Net path is needed.
%
% Classical and custom segmentation never require the historical U-Net
% directory. Auto mode returns an empty path when it is absent so the
% adapter can execute its documented, provenance-recorded classical
% fallback. Forced AI mode fails closed.

segConfig = config.highRes;
if ~isempty(segConfig.segmentationFcn) || ...
        (isfield(segConfig, 'segmentationAdapter') && ~isempty(segConfig.segmentationAdapter)) || ...
        strcmp(segConfig.segmentationMethod, 'classical')
    dependencyDir = '';
    return;
end

if ~isempty(config.segmentationDependencyDir)
    candidates = {char(config.segmentationDependencyDir)};
else
    optimizedRoot = fileparts(pipelineDir);
    projectRoot = fileparts(optimizedRoot);
    candidates = { ...
        fullfile(optimizedRoot, 'Matlab Segmentation models and codes'), ...
        fullfile(projectRoot, 'Original_FLIM_Codes', ...
            'Matlab Segmentation model and functions')};
end

isUsable = cellfun(@isUsableDependencyDirectory, candidates);
firstUsable = find(isUsable, 1);
if ~isempty(firstUsable)
    dependencyDir = candidates{firstUsable};
elseif strcmp(segConfig.segmentationMethod, 'ai')
    error('resolveHighResSegmentationDependency:MissingDependency', ...
        ['High-resolution segmentationMethod=''ai'' requires the U-Net dependency, ' ...
         'but no complete dependency was found. Checked:\n  %s\nSet ' ...
         'config.segmentationDependencyDir to the validated model/code directory.'], ...
        strjoin(candidates, '\n  '));
else
    dependencyDir = '';
end
end

function tf = isUsableDependencyDirectory(candidate)
requiredCode = {'segmentFLIMImagesPro.m', 'segmentCellsEnhanced.m', 'segmentUnet.m'};
tf = isfolder(candidate) && all(cellfun(@(name) isfile(fullfile(candidate, name)), ...
    requiredCode));
if ~tf
    return;
end
modelFiles = dir(fullfile(candidate, 'trained_*unet*.mat'));
tf = any(~[modelFiles.isdir]);
end
