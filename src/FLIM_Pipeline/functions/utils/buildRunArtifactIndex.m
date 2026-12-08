function artifacts = buildRunArtifactIndex(outputRoot, mode, config, sampleLabels)
%BUILDRUNARTIFACTINDEX Describe canonical and optional run artifacts.

if nargin < 4
    sampleLabels = strings(0, 1);
end
% Normalize the supported scalar string path before concatenating filesep.
% Otherwise [outputRoot, filesep] forms a two-element string array.
outputRoot = char(outputRoot);
sampleLabels = string(sampleLabels(:));

entries = {};
if strcmp(mode, 'lowres')
    entries = [entries; {
        'mainTable', 'MainTable.mat', 'MainTable', true, true, 'required-artifact-missing', '';
        'groupedTable', 'GroupedTable.mat', 'groupedTable', false, true, 'insufficient-groups', '';
        'meanGroupedTable', 'GroupedTable.mat', 'meanGroupedTable', false, true, 'insufficient-groups', '';
        'sampleLevelGroupedTable', 'GroupedTable_SampleLevel.mat', 'groupedTable', false, strcmp(config.stats.statisticalUnit, 'sample'), 'insufficient-groups', 'not-selected';
        }];
else
    entries = [entries; {
        'cellNetworkTable', 'CellNetworkTable.mat', 'cellNetworkTable', true, true, 'required-artifact-missing', '';
        'imageToCellMap', 'ImageToCellMap.mat', 'imageToCellMap', true, true, 'required-artifact-missing', '';
        'groupedTable', 'GroupedCellTable.mat', 'groupedTable', false, true, 'no-valid-cells-or-groups', '';
        'meanGroupedTable', 'GroupedCellTable.mat', 'meanGroupedTable', false, true, 'no-valid-cells-or-groups', '';
        'sampleLevelGroupedTable', 'GroupedCellTable_SampleLevel.mat', 'groupedTable', false, strcmp(config.stats.statisticalUnit, 'sample'), 'no-valid-cells-or-groups', 'not-selected';
        }];
end
entries = [entries; {
    'groupAssignments', 'GroupAssignments.mat', 'groupAssignments', true, true, 'required-artifact-missing', '';
    'statsResults', 'StatisticalResults.mat', 'statsResults', false, true, 'insufficient-groups-or-variables', '';
    'qcSummary', 'QCReport.mat', 'qcSummary', false, logical(config.qc.enabled), 'no-valid-qc-data', 'disabled-by-config';
    'phasorCoordinates', 'PhasorCoordinates.mat', '', false, logical(config.phasor.enabled), 'no-valid-phasor-coordinates', 'disabled-by-config';
    'clusterAssignments', 'ClusterAssignments.mat', '', false, logical(config.clustering.enabled), 'insufficient-cells-or-metrics', 'disabled-by-config';
    'metricModules', 'MetricModules.mat', '', false, logical(config.clustering.enabled), 'insufficient-cells-or-metrics', 'disabled-by-config';
    'classificationReport', 'ClassificationReport.mat', '', false, logical(config.classification.enabled), 'insufficient-cells-or-classes', 'disabled-by-config';
    }];

artifacts = struct('id', {}, 'file', {}, 'variable', {}, 'required', {}, ...
    'state', {}, 'reason', {}, 'kind', {}, 'sampleLabel', {});
for idx = 1:size(entries, 1)
    enabled = logical(entries{idx, 5});
    fileName = entries{idx, 2};
    if isfile(fullfile(outputRoot, fileName))
        state = 'completed';
        reason = '';
    elseif enabled
        state = 'skipped';
        reason = entries{idx, 6};
    else
        state = 'disabled';
        reason = entries{idx, 7};
    end
    artifacts(end + 1) = struct( ... %#ok<AGROW>
        'id', entries{idx, 1}, 'file', fileName, 'variable', entries{idx, 3}, ...
        'required', logical(entries{idx, 4}), 'state', state, 'reason', reason, ...
        'kind', 'data', 'sampleLabel', '');
end

% Record every additional produced file (figures, XLSX, reports, and
% per-sample overlays) without making the GUI infer scientific meaning
% from directory contents. Nested relative paths are part of the public
% artifact contract so presentation clients never have to guess MATLAB's
% sanitized sample-directory names or enumerate untrusted output folders.
% dir() can report folders with symbolic links resolved (for example when
% an intermediate component of OUTPUTROOT is a link, such as /tmp on
% macOS). Compare canonical paths so that such files are not dropped.
produced = dir(fullfile(outputRoot, '**', '*'));
knownFiles = string({artifacts.file});
rootPrefix = [canonicalFolder(outputRoot), filesep];
folderCache = containers.Map('KeyType', 'char', 'ValueType', 'char');
for idx = 1:numel(produced)
    if produced(idx).isdir
        continue;
    end
    folder = produced(idx).folder;
    if ~isKey(folderCache, folder)
        folderCache(folder) = canonicalFolder(folder);
    end
    absolutePath = fullfile(folderCache(folder), produced(idx).name);
    if ~startsWith(absolutePath, rootPrefix)
        continue;
    end
    relativePath = char(extractAfter(string(absolutePath), strlength(rootPrefix)));
    if strcmp(relativePath, 'RunManifest.json') || ...
            ismember(string(relativePath), knownFiles)
        continue;
    end
    [relativeFolder, stem, extension] = fileparts(relativePath);
    idStem = fullfile(relativeFolder, [stem, '_', erase(extension, '.')]);
    id = matlab.lang.makeValidName(idStem);
    kind = 'file';
    sampleLabel = '';
    if any(strcmpi(extension, {'.tif', '.tiff'}))
        if isempty(relativeFolder)
            kind = 'figure';
        else
            kind = 'overlay';
            sanitized = arrayfun(@(value) matlab.lang.makeValidName(char(value)), ...
                sampleLabels, 'UniformOutput', false);
            matches = strcmp(sanitized, relativeFolder);
            if nnz(matches) == 1
                sampleLabel = char(sampleLabels(matches));
            end
        end
    end
    artifacts(end + 1) = struct( ... %#ok<AGROW>
        'id', id, 'file', relativePath, 'variable', '', ...
        'required', false, 'state', 'completed', 'reason', '', ...
        'kind', kind, 'sampleLabel', sampleLabel);
end
end

function canonical = canonicalFolder(folder)
% Resolve symbolic links as loadFlimRun does when it checks artifact paths.
canonical = char(javaObject('java.io.File', char(folder)).getCanonicalPath());
end
