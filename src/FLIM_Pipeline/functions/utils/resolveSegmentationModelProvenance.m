function modelInfo = resolveSegmentationModelProvenance(dependencyDir)
%RESOLVESEGMENTATIONMODELPROVENANCE Identify and fingerprint a U-Net MAT file.
%
%   MODELINFO = RESOLVESEGMENTATIONMODELPROVENANCE(DEPENDENCYDIR) records
%   a segmentation-model path and SHA-256 only when a single plausible
%   MAT-file model can be resolved beneath DEPENDENCYDIR.  It never hashes
%   an entire external dependency tree or historical outputs.  Ambiguous
%   candidates remain explicitly unresolved rather than guessing which
%   model an external adapter will load.

modelInfo = emptyModelInfo();
if nargin == 0 || isempty(dependencyDir)
    modelInfo.reason = 'no_dependency_directory_resolved';
    return;
end
dependencyDir = char(dependencyDir);
if ~isfolder(dependencyDir)
    modelInfo.reason = 'dependency_directory_not_found';
    return;
end

entries = [dir(fullfile(dependencyDir, '*.mat')); ...
           dir(fullfile(dependencyDir, '**', '*.mat'))];
entries = entries(~[entries.isdir]);
if isempty(entries)
    modelInfo.reason = 'no_mat_model_file_found';
    return;
end

fullPaths = fullfile({entries.folder}, {entries.name});
[uniquePaths, uniqueIndices] = unique(fullPaths, 'stable');
entries = entries(uniqueIndices);

names = lower({entries.name});
isStrongCandidate = startsWith(names, 'trained_') & contains(names, 'unet');
if nnz(isStrongCandidate) == 1
    chosen = entries(isStrongCandidate);
elseif isscalar(entries)
    chosen = entries;
else
    modelInfo.reason = 'ambiguous_model_files';
    modelInfo.candidatePaths = uniquePaths;
    return;
end

modelPath = fullfile(chosen.folder, chosen.name);
[sha256, sha256Available, sha256Error] = computeFileSHA256(modelPath);
modelInfo = struct( ...
    'resolved', true, ...
    'reason', 'single_model_file_resolved', ...
    'path', modelPath, ...
    'relativePath', relativeToDependencyRoot(modelPath, dependencyDir), ...
    'bytes', double(chosen.bytes), ...
    'modifiedTime', formatModifiedTime(chosen.datenum), ...
    'modifiedTimePosixSeconds', datenumToPosixSeconds(chosen.datenum), ...
    'sha256', sha256, ...
    'sha256Available', sha256Available, ...
    'sha256Error', sha256Error, ...
    'candidatePaths', {{modelPath}});
end

function modelInfo = emptyModelInfo()
modelInfo = struct( ...
    'resolved', false, ...
    'reason', '', ...
    'path', '', ...
    'relativePath', '', ...
    'bytes', NaN, ...
    'modifiedTime', '', ...
    'modifiedTimePosixSeconds', NaN, ...
    'sha256', '', ...
    'sha256Available', false, ...
    'sha256Error', '', ...
    'candidatePaths', {{}});
end

function relativePath = relativeToDependencyRoot(filePath, dependencyDir)
prefix = [char(dependencyDir), filesep];
if startsWith(filePath, prefix)
    relativePath = filePath((numel(prefix) + 1):end);
else
    relativePath = filePath;
end
end

function textValue = formatModifiedTime(fileDatenum)
timestamp = datetime(fileDatenum, 'ConvertFrom', 'datenum', ...
    'Format', "yyyy-MM-dd'T'HH:mm:ss.SSS");
textValue = char(timestamp);
end

function secondsValue = datenumToPosixSeconds(fileDatenum)
timestamp = datetime(fileDatenum, 'ConvertFrom', 'datenum');
secondsValue = seconds(timestamp - datetime(1970, 1, 1));
end
