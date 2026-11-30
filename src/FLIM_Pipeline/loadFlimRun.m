function [runResult, manifest] = loadFlimRun(outputRoot, options)
%LOADFLIMRUN Validate a run manifest and load its canonical MAT artifacts.

arguments
    outputRoot {mustBeTextScalar}
    options.AllowIncomplete (1,1) logical = false
    options.AllowLegacy (1,1) logical = false
end

outputRoot = char(outputRoot);
manifestPath = fullfile(outputRoot, 'RunManifest.json');
if ~isfile(manifestPath)
    error('loadFlimRun:MissingManifest', ...
        'RunManifest.json was not found in: %s', outputRoot);
end
try
    manifest = jsondecode(fileread(manifestPath));
catch cause
    error('loadFlimRun:InvalidManifest', ...
        'RunManifest.json could not be decoded: %s', cause.message);
end

requireField(manifest, 'schemaVersion');
supported = getFlimPipelineCapabilities().supportedManifestSchemaVersions;
if ~ismember(double(manifest.schemaVersion), supported)
    error('loadFlimRun:UnsupportedManifestSchema', ...
        'Manifest schema %g is unsupported. Supported schemas: %s.', ...
        double(manifest.schemaVersion), mat2str(supported));
end
requireField(manifest, 'status');
status = char(manifest.status);
if ~strcmp(status, 'completed') && ~options.AllowIncomplete
    detail = '';
    if isfield(manifest, 'error') && isstruct(manifest.error) && ...
            isfield(manifest.error, 'message')
        detail = [' Backend detail: ', char(manifest.error.message)];
    end
    error('loadFlimRun:RunNotCompleted', ...
        'The run state is "%s", not completed.%s', status, detail);
end

if double(manifest.schemaVersion) < 3
    if ~options.AllowLegacy
        error('loadFlimRun:LegacyManifestNotAllowed', ...
            ['Manifest schema %g predates the artifact index. Pass ' ...
             'AllowLegacy=true only for an explicitly trusted legacy run.'], ...
            double(manifest.schemaVersion));
    end
    artifacts = inferLegacyArtifacts(outputRoot, manifest);
else
    requireField(manifest, 'artifacts');
    artifacts = manifest.artifacts;
end

runResult = struct();
runResult.schemaVersion = 1;
runResult.status = status;
runResult.cancelled = strcmp(status, 'cancelled');
runResult.outputRoot = outputRoot;
runResult.manifestPath = manifestPath;
runResult.manifest = manifest;
if isfield(manifest, 'resolutionMode')
    runResult.mode = char(manifest.resolutionMode);
else
    runResult.mode = '';
end
if isfield(manifest, 'config')
    runResult.config = manifest.config;
end

for idx = 1:numel(artifacts)
    artifact = artifacts(idx);
    if ~isfield(artifact, 'state') || ~strcmp(char(artifact.state), 'completed')
        if isfield(artifact, 'required') && logical(artifact.required) && ...
                strcmp(status, 'completed')
            error('loadFlimRun:RequiredArtifactUnavailable', ...
                'Required artifact "%s" is not completed.', artifactIdentifier(artifact));
        end
        continue;
    end
    if ~isfield(artifact, 'file') || isempty(artifact.file)
        continue;
    end
    artifactFile = char(artifact.file);
    if contains(artifactFile, '..') || startsWith(artifactFile, filesep)
        error('loadFlimRun:UnsafeArtifactPath', ...
            'Manifest artifact paths must remain inside the run directory: %s', artifactFile);
    end
    artifactPath = fullfile(outputRoot, artifactFile);
    canonicalRoot = char(javaObject('java.io.File', outputRoot).getCanonicalPath());
    canonicalArtifactPath = char(javaObject('java.io.File', artifactPath).getCanonicalPath());
    if endsWith(canonicalRoot, filesep)
        canonicalRootPrefix = canonicalRoot;
    else
        canonicalRootPrefix = [canonicalRoot, filesep];
    end
    if ~startsWith(canonicalArtifactPath, canonicalRootPrefix)
        error('loadFlimRun:UnsafeArtifactPath', ...
            'Manifest artifact path resolves outside the run directory: %s', artifactFile);
    end
    if ~isfile(artifactPath)
        error('loadFlimRun:MissingArtifact', ...
            'Manifest artifact is missing: %s', artifactPath);
    end
    [~, ~, extension] = fileparts(artifactPath);
    if ~strcmpi(extension, '.mat')
        continue;
    end
    loaded = load(artifactPath);
    variableName = '';
    if isfield(artifact, 'variable')
        variableName = char(artifact.variable);
    end
    id = matlab.lang.makeValidName(artifactIdentifier(artifact));
    if isempty(variableName)
        runResult.(id) = loaded;
        continue;
    end
    if ~isfield(loaded, variableName)
        error('loadFlimRun:MissingArtifactVariable', ...
            'Artifact %s does not contain the declared variable "%s".', ...
            artifactFile, variableName);
    end
    runResult.(id) = loaded.(variableName);
end
end

function requireField(value, name)
if ~isstruct(value) || ~isfield(value, name)
    error('loadFlimRun:InvalidManifest', ...
        'RunManifest.json is missing required field "%s".', name);
end
end

function id = artifactIdentifier(artifact)
if isfield(artifact, 'id') && ~isempty(artifact.id)
    id = char(artifact.id);
elseif isfield(artifact, 'file')
    [~, id] = fileparts(char(artifact.file));
else
    id = 'unnamedArtifact';
end
end

function artifacts = inferLegacyArtifacts(outputRoot, manifest)
if isfield(manifest, 'resolutionMode') && strcmp(char(manifest.resolutionMode), 'highres')
    candidates = { ...
        'cellNetworkTable', 'CellNetworkTable.mat', 'cellNetworkTable', true; ...
        'imageToCellMap', 'ImageToCellMap.mat', 'imageToCellMap', true; ...
        'groupedTable', 'GroupedCellTable.mat', 'groupedTable', false; ...
        'meanGroupedTable', 'GroupedCellTable.mat', 'meanGroupedTable', false; ...
        'statsResults', 'StatisticalResults.mat', 'statsResults', false};
else
    candidates = { ...
        'mainTable', 'MainTable.mat', 'MainTable', true; ...
        'groupedTable', 'GroupedTable.mat', 'groupedTable', false; ...
        'meanGroupedTable', 'GroupedTable.mat', 'meanGroupedTable', false; ...
        'statsResults', 'StatisticalResults.mat', 'statsResults', false};
end
artifacts = struct('id', {}, 'file', {}, 'variable', {}, 'required', {}, 'state', {});
for idx = 1:size(candidates, 1)
    fileName = candidates{idx, 2};
    state = 'missing';
    if isfile(fullfile(outputRoot, fileName))
        state = 'completed';
    end
    artifacts(end + 1) = struct( ... %#ok<AGROW>
        'id', candidates{idx, 1}, 'file', fileName, ...
        'variable', candidates{idx, 3}, 'required', logical(candidates{idx, 4}), ...
        'state', state);
end
end
