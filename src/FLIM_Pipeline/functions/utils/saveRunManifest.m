function saveRunManifest(outputDir, manifest)
%SAVERUNMANIFEST Atomically write JSON run provenance into an output folder.
%
%   SAVERUNMANIFEST(OUTPUTDIR, MANIFEST) encodes MANIFEST completely,
%   writes it to a uniquely named temporary file beside RunManifest.json,
%   closes that file, then replaces RunManifest.json. Thus a failed
%   encoding/write cannot leave a truncated JSON manifest or overwrite a
%   previous valid one. The temporary file is deliberately in OUTPUTDIR
%   so the final replacement stays on one filesystem.
%
%   Function handles are represented by FUNC2STR. Other object values
%   are rejected rather than silently serializing a lossy representation;
%   an incomplete manifest is safer than ambiguous provenance.

if ~(ischar(outputDir) || (isstring(outputDir) && isscalar(outputDir))) || isempty(outputDir)
    error('saveRunManifest:InvalidOutputDir', ...
        'outputDir must be a nonempty character vector or scalar string.');
end
outputDir = char(outputDir);
if ~isfolder(outputDir)
    [madeDirectory, mkdirMessage] = mkdir(outputDir);
    if ~madeDirectory && ~isfolder(outputDir)
        error('saveRunManifest:CannotCreateOutputDir', ...
            'Could not create manifest output directory:\n  %s\n%s', outputDir, mkdirMessage);
    end
end

% Encode before creating a temporary file. This is the key state-safety
% property for a previous completed manifest: a malformed manifest never
% reaches either the temporary or final path.
try
    manifest = replaceFunctionHandles(manifest);
    jsonText = jsonencode(manifest, 'PrettyPrint', true);
catch ME
    error('saveRunManifest:JsonEncodingFailed', ...
        'Could not JSON-encode RunManifest.json: %s', ME.message);
end

finalPath = fullfile(outputDir, 'RunManifest.json');
[~, temporaryStem] = fileparts(tempname(outputDir));
temporaryPath = fullfile(outputDir, ['RunManifest.json.tmp-', temporaryStem]);

try
    writeUtf8TextFile(temporaryPath, jsonText);

    % On supported local filesystems, movefile within one directory maps
    % to a same-filesystem replacement. The final path is never opened
    % for writing, so it cannot contain a half-written JSON document.
    [didMove, moveMessage] = movefile(temporaryPath, finalPath, 'f');
    if ~didMove
        error('saveRunManifest:AtomicReplaceFailed', ...
            'Could not replace RunManifest.json in:\n  %s\n%s', outputDir, moveMessage);
    end
catch ME
    deleteIfOrdinaryFile(temporaryPath);
    rethrow(ME);
end
end

function writeUtf8TextFile(filePath, textValue)
fileId = fopen(filePath, 'w', 'n', 'UTF-8');
if fileId == -1
    error('saveRunManifest:CannotOpenTemporaryFile', ...
        'Could not open temporary manifest file for writing:\n  %s', filePath);
end

try
    bytesWritten = fprintf(fileId, '%s', textValue);
    if bytesWritten < strlength(string(textValue))
        error('saveRunManifest:IncompleteTemporaryWrite', ...
            'Temporary manifest write was incomplete:\n  %s', filePath);
    end
    closeStatus = fclose(fileId);
    fileId = -1;
    if closeStatus ~= 0
        error('saveRunManifest:CannotCloseTemporaryFile', ...
            'Could not close temporary manifest file:\n  %s', filePath);
    end
catch ME
    if fileId ~= -1
        fclose(fileId);
    end
    rethrow(ME);
end
end

function deleteIfOrdinaryFile(filePath)
if isfile(filePath)
    try
        delete(filePath);
    catch
        % Preserve the original error. A later run can identify a stale
        % temp file by its explicit RunManifest.json.tmp-* name.
    end
end
end

function value = replaceFunctionHandles(value)
%REPLACEFUNCTIONHANDLES Make configured analysis callables reproducible.
if isa(value, 'function_handle')
    value = func2str(value);
elseif isstring(value)
    % JSONENCODE supports MATLAB strings, but they are objects according
    % to ISOBJECT. Normalize them first so the object fail-closed guard
    % below protects only genuinely lossy/custom object values.
    if isscalar(value)
        value = char(value);
    else
        value = cellstr(value);
    end
elseif isstruct(value)
    fields = fieldnames(value);
    for index = 1:numel(value)
        for fieldIndex = 1:numel(fields)
            fieldName = fields{fieldIndex};
            value(index).(fieldName) = replaceFunctionHandles(value(index).(fieldName));
        end
    end
elseif iscell(value)
    for index = 1:numel(value)
        value{index} = replaceFunctionHandles(value{index});
    end
elseif isobject(value)
    error('saveRunManifest:UnsupportedObject', ...
        ['Run manifests may not contain object values of class "%s". Convert it to a ' ...
         'plain struct, numeric value, character vector, logical, or cell array first.'], class(value));
end
end
